import argparse
from glob import glob
import os
from pathlib import Path
import re
from tkinter.font import names
from Bio import SeqIO
from matplotlib import dates

old_name = "DATA_NAME"

def generate_xml(fasta_file: Path, xml_file: Path, out_dir: Path) -> None:
    fasta_file = Path(fasta_file)
    recs = list(SeqIO.parse(fasta_file, "fasta"))
    names = [r.id for r in recs]
    xml = xml_file.read_text()

    if len(set(names)) != len(names):
        raise ValueError("Duplicate sequence names found in the fasta file.")

    dates = {n: n.split("|")[2] for n in names}
    locs  = {n: n.split("|")[1] for n in names}

    for n, d in dates.items():
        float(d) # fails on bad date

    # Rename partitions 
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
    pass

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

    os.makedirs(out_dir, exist_ok=True)

    # Read each fasta

    if args.XML_type not in ["mascot", "basta", "DTA"]:
        raise ValueError("Invalid XML type. Must be one of: mascot, basta, DTA")

    if args.XML_type == "mascot":
        for fasta_file in glob(os.path.join(sim_dir, "sample_seqs", "*.fasta")):
            print(f"Processing {fasta_file}...")
            generate_xml(fasta_file, xml_path, out_dir / f"{Path(fasta_file).stem}_mascot.xml")
    elif args.XML_type == "DTA":
        for fasta_file in glob(os.path.join(sim_dir, "sample_seqs", "*.fasta")):
            print(f"Processing {fasta_file}...")
            generate_xml_dta(fasta_file, xml_path, out_dir / f"{Path(fasta_file).stem}_DTA.xml")

if __name__ == "__main__":
    main()
