import phylotreelib as pt
from Bio import SeqIO  

def extract_host_ids(fasta_path: str):
    return [
        record.id.split("|")[0]
        for record in SeqIO.parse(fasta_path, "fasta")
    ]

host_ids = extract_host_ids(
    "output/simulation/sim_10y_5s/1/sample_seqs/biased_2.fasta"
)

tree = pt.Newicktreefile("output/simulation/sim_10y_5s/1/reduced_tree.nwk")
tree = tree.readtree()

# Get all tip names in the tree
tree_ids = tree.leaves

# IDs to retain
keep_ids = set(host_ids)

# Identify tips to remove
remove_ids = tree_ids - keep_ids

# Remove unwanted tips
tree.remove_leaves(remove_ids)

print("Remaining tips:", len(tree.leaves))