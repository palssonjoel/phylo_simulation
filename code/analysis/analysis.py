import phylotreelib as pt
from Bio import SeqIO  

def extract_host_ids(fasta_path: str):
    return [
        record.id.split("|")[0]
        for record in SeqIO.parse(fasta_path, "fasta")
    ]

host_ids = extract_host_ids(
    "output/simulation/sim_10y_5s/1/sample_seqs/biased_1.fasta"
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

# Compare tip labels
sim_ids = set(tree.leaves)

print("Simulation tips:", len(sim_ids))
print("Missing from simulation:", keep_ids - sim_ids)
print("Extra tips in simulation:", sim_ids - keep_ids)

with open("test_pruned_tree.nwk", "w") as out:
    out.write(tree.newick(tree))
    
    
# contree
mascot_tree = pt.Nexustreefile("consensus_tree.tree").readtree()

mascot_ids = {
    tip.split("|")[0]
    for tip in mascot_tree.leaves
}
print("MASCOT tips:", len(mascot_ids))
print("Missing from MASCOT:", sim_ids - mascot_ids)
print("Extra tips in MASCOT:", mascot_ids - sim_ids)


# Extract IDs from FASTA
host_ids = {
    record.id.split("|")[0]
    for record in SeqIO.parse(
        "output/simulation/sim_10y_5s/1/sample_seqs/biased_1.fasta",
        "fasta"
    )
}

# Extract IDs from pruned tree
pruned_ids = set(tree.leaves)

print("FASTA examples:", list(host_ids)[:10])
print("Tree examples:", list(pruned_ids)[:10])

print("IDs only in FASTA:", host_ids - pruned_ids)
print("IDs only in tree:", pruned_ids - host_ids)