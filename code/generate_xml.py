import argparse
from glob import glob
import os
from pathlib import Path
import re
from tkinter.font import names
from Bio import SeqIO
from xml.sax.saxutils import escape, quoteattr

def generate_xml(fasta_file: Path, xml_file: Path, out_dir: Path) -> None:
    fasta_file = Path(fasta_file)
    recs = list(SeqIO.parse(fasta_file, "fasta"))
    names = [r.id for r in recs]
    xml = xml_file.read_text()

    if len(names) < 150:
            raise ValueError(f"Fasta file {fasta_file} has fewer than 150 sequences.")

    if len(set(names)) != len(names):
        raise ValueError("Duplicate sequence names found in the fasta file.")

    dates = {n: n.split("|")[2] for n in names}
    locs  = {n: n.split("|")[1] for n in names}

    for n, d in dates.items():
        float(d) # fails on bad date

    # Rename partitions
    old_name = "DATA_NAME"
    new_name = fasta_file.stem
    xml = xml.replace(old_name, new_name)

    # Rebuild <data> block
    m = re.search(r'(<data\b[^>]*>)(.*?)(</data>)', xml, re.S)
    first = re.search(r'<sequence\b[^>]*/>', m.group(2), re.S).group(0)
    def seq_el(name, seq):
        s = re.sub(r'(\sid=")[^"]*"', lambda x: f'{x.group(1)}seq_{name}"', first, count=1)
        s = re.sub(r'(\staxon=")[^"]*"', lambda x: f'{x.group(1)}{name}"', s, count=1)
        s = re.sub(r'(\svalue=")[^"]*"', lambda x: f'{x.group(1)}{seq}"', s, count=1)
        return s
    body = "\n".join(seq_el(r.id, str(r.seq)) for r in recs)
    xml = xml[:m.start()] + m.group(1) + "\n" + body + "\n" + m.group(3) + xml[m.end():]

    # Rebuild date and type (location) blocks
    date_val = ",".join(f"{n}={dates[n]}" for n in names)
    loc_val  = ",".join(f"{n}={locs[n]}" for n in names)
    for trait, val in (("date", date_val), ("type", loc_val)):
        xml, k = re.subn(rf'(traitname="{trait}"\s+value=")[^"]*(")',
                         lambda x: x.group(1) + val + x.group(2), xml)
        if k != 1:
            raise ValueError(f"expected 1 '{trait}' trait, found {k}")

    # Check if old name is left behind
    if old_name not in new_name and old_name in xml:
        raise ValueError("old partition name still present")

    # Drop the mutation-rate operator when the rate is fixed
    # An operator acting on a parameter outside <state> desynchronises the likelihood cache
    state = re.search(r'<state\b.*?</state>', xml, re.S).group(0)
    if 'id="mutationRate.' not in state:
        xml, k = re.subn(r'\s*<operator id="mutationRateScaler\.[^"]*".*?</operator>',
                         '', xml, flags=re.S)
        if k != 1:
            raise ValueError(f"expected 1 mutationRateScaler block, found {k}")
        if 'mutationRateScaler' in xml or re.search(r'idref="mutationRate\.', xml):
            raise ValueError("mutationRate operator or reference left behind")

    Path(out_dir).write_text(xml)
    print(f"{out_dir}: {len(names)} taxa, {len(set(locs))} locations")

def generate_xml_dta(fasta_file: Path, xml_file: Path, out_dir: Path) -> None:
    # Sections to change: alignment <aligment id="alignment" ... > 
    #                     <taxa id="taxa" ... > This is the location block, based on the metadata file
    # Metadata file not strictly nessecary, all information is in the fasta. Easier to skip metadata file and just use fasta for now.
    fasta_file = Path(fasta_file)
    recs = list(SeqIO.parse(fasta_file, "fasta"))
    names = [r.id for r in recs]
    xml = Path(xml_file).read_text()

    if len(names) < 150:
        raise ValueError(f"Fasta file {fasta_file} has fewer than 150 sequences.")

    print(f"Processing {fasta_file}...")

    if len(set(names)) != len(names):
        raise ValueError("Duplicate sequence names found in the fasta file.")
    if len({len(r.seq) for r in recs}) != 1:
        raise ValueError("Sequences differ in length.")

    # names look like  H-802219|Belgium|1.2895
    dates = {n: n.split("|")[2] for n in names}
    locs  = {n: n.split("|")[1] for n in names}
    for d in dates.values():
        float(d)  # fails on bad date

    # Optional: rename placeholder if the template uses one
    old_name, new_name = "TEMPLATE", fasta_file.stem
    xml = xml.replace(old_name, new_name)

    # --- Rebuild <taxa id="taxa"> block (taxon, date, location) ---
    m = re.search(r'(<taxa\s+id="taxa"[^>]*>)(.*?)(</taxa>)', xml, re.S)
    if m is None:
        raise ValueError('no <taxa id="taxa"> block found')

    # reuse direction/units from the template's first <date>, replace only value
    d = re.search(r'<date\b([^>]*)/>', m.group(2))
    if d is None:
        raise ValueError("no <date .../> found in template taxa block")
    date_attrs = re.sub(r'\svalue="[^"]*"', '', d.group(1)).rstrip()

    def taxon_el(n):
        return (f'<taxon id={quoteattr(n)}>\n'
                f'<date value="{dates[n]}"{date_attrs}/>\n'
                f'<attr name="location"> {escape(locs[n])} </attr>\n'
                f'</taxon>')

    taxa_body = "\n".join(taxon_el(n) for n in names)
    xml = xml[:m.start()] + m.group(1) + "\n" + taxa_body + "\n" + m.group(3) + xml[m.end():]

    # --- Rebuild <alignment id="alignment"> block ---
    m = re.search(r'(<alignment\s+id="alignment"[^>]*>)(.*?)(</alignment>)', xml, re.S)
    if m is None:
        raise ValueError('no <alignment id="alignment"> block found')

    def seq_el(n, seq):
        return (f'<sequence>\n'
                f'<taxon idref={quoteattr(n)}/>\n'
                f'{seq}\n'
                f'</sequence>')

    aln_body = "\n".join(seq_el(r.id, str(r.seq)) for r in recs)
    xml = xml[:m.start()] + m.group(1) + "\n" + aln_body + "\n" + m.group(3) + xml[m.end():]

    # --- Sanity checks ---
    if old_name not in new_name and old_name in xml:
        raise ValueError("old partition name still present")
    if xml.count("<taxon id=") != len(names):
        raise ValueError("taxon count in output doesn't match fasta "
                         "(template may declare taxa elsewhere)")

    Path(out_dir).write_text(xml)
    print(f"{out_dir}: {len(names)} taxa, {len(set(locs.values()))} locations")
    

def main() -> None:
    parser = argparse.ArgumentParser(description="Generate XML files.")
    parser.add_argument("sim_dir", type=Path, help="Simulation input directory")
    parser.add_argument("out_dir", type=Path, help="Output directory")
    parser.add_argument("xml_path", type=Path, help="Path to the XML template")
    parser.add_argument("XML_type", type=str, help="Type of XML to generate (mascot, basta, or DTA)")
    args = parser.parse_args()

    sim_dir = args.sim_dir
    out_dir = args.out_dir / "mascot"
    xml_path = args.xml_path

    # Read each fasta
    if args.XML_type not in ["mascot", "basta", "DTA"]:
        raise ValueError("Invalid XML type. Must be one of: mascot, basta, DTA")

    if args.XML_type == "mascot":
        out_dir = args.out_dir / "mascot"
        os.makedirs(out_dir, exist_ok=True)

        print(f"Generating mascot XML files in {out_dir}...")

        for fasta_file in glob(os.path.join(sim_dir, "sample_seqs", "*.fasta")):
            print(f"Processing {fasta_file}...")
            generate_xml(fasta_file, xml_path, out_dir / f"{Path(fasta_file).stem}_mascot.xml")
    elif args.XML_type == "DTA":
        out_dir = args.out_dir / "DTA"
        os.makedirs(out_dir, exist_ok=True)

        print(f"Generating DTA XML files in {out_dir}...")
        
        # Change prop_*.fasta to *.fasta to run script on all fasta files, not just prop ones
        for fasta_file in glob(os.path.join(sim_dir, "sample_seqs", "prop_*.fasta")):
            print(f"Processing {fasta_file}...")
            generate_xml_dta(fasta_file, xml_path, out_dir / f"{Path(fasta_file).stem}_DTA.xml")

if __name__ == "__main__":
    main()
