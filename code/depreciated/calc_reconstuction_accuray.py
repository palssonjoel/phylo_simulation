# -*- coding: utf-8 -*-
"""
Created on Sun Nov 29 13:42:32 2026

@author: Joel Pålsson

Purpose: Calculate absolute and relative state reconstruction accuracy, based
on the approach described here: https://journals.plos.org/globalpublichealth/article?id=10.1371/journal.pgph.0000577

The MASCOT/CTMC/BASTA outputs have state probabilities stored in each node. In the transmission tree, the nodes descibe which
host infected who in a infector_infectee syntax. I can use the state tables to look up the state of the infector, and check what
the probability of that state is from the phylogeographic tools. This will correspond to the score.

"""

import phylotreelib as pt
import pandas as pd
import csv

# 1. Load the inferred tree (contree) and true tree
with pt.Nexustreefile("consensus_tree.tree", parse_meta=True) as tf:
    contree = tf.readtree()
    #print(contree)
    
with pt.Newicktreefile("output/simulation/sim_10y_5s/1/reduced_tree.nwk", parse_meta=True) as tf:
    true_tree = tf.readtree()

# 2. Validate that the required tip labels are present in both trees
contree_tips = {
    tip.split("|", 1)[0]
    for tip in contree.leaves
}

true_tree_tips = set(true_tree.leaves)

# Compare tip labels
missing_from_true = contree_tips - true_tree_tips

print(f"Tips in contree: {len(contree_tips)}")
print(f"Tips in true tree: {len(true_tree_tips)}")

print(f"Missing from true tree: {len(missing_from_true)}")

if missing_from_true:
    print("Examples missing from true tree:", list(missing_from_true)[:10])

if not missing_from_true:
    print("All tip labels match!")
    
# 3. Build a state lookup for true sampled hosts
with open(
    "output/simulation/sim_10y_5s/1/sim_data/host_table_full.csv",
    newline="",
    encoding="utf-8",
) as f:
    reader = csv.DictReader(f)

    true_tip_states = {
        row["hosts.ID"].strip(): row["inf.in"].strip()
        for row in reader
    }

# Get the unique states
states = set()
for val in true_tip_states.values():
    states.add(val)
    
print(f"Simulation states: {states}")
print(f"Number of host states: {len(true_tip_states)}")
print(f"First entries: {list(true_tip_states.items())[:5]}")

# 4. For every internal node in the inferred tree:
#    a. Get descendant tip labels
#    b. Find the corresponding MRCA in the true tree
#    c. Read the true state of that MRCA
#    d. Read the inferred probability for that state
#    e. Store the score

def get_internal_label(tree, node):
    if node == tree.root:
        return tree.root_suffix.label if tree.root_suffix else ""

    parent = tree.parent(node)
    return tree.child_dict[parent][node].label

# Match inferred internal nodes to true-tree MRCAs
matches = []
for int_node in contree.sorted_intnodes():

    desc_tips = {
        tip.split("|", 1)[0]
        for tip in contree.remote_children(int_node)
    }

    true_node = true_tree.find_mrca(desc_tips)


    # Convert node labels to only keep the infector, i.e. before the _    
    true_label = get_internal_label(true_tree, true_node)
    true_infector = true_label.split("_", 1)[0]

    if true_infector not in true_tip_states:
        print(f"Missing host state for {true_infector}")
        continue

    true_state = true_tip_states[true_infector]
    inferred_data = contree.nodedict[int_node]
    meta = inferred_data.extra_meta or {}
    
    # Build list of data dicts
    matches.append(
    {
        "inferred_node": int_node,
        "true_node": true_node,
        "descendant_tips": desc_tips,
        "true_label": true_label,
        "true_infector": true_infector,
        "true_state": true_state,
        "inferred_state": meta.get("max"),

        "p_denmark": meta.get("Denmark", pd.NA),
        "p_france": meta.get("France", pd.NA),
        "p_germany": meta.get("Germany", pd.NA),
        "p_netherlands": meta.get("Netherlands", pd.NA),
        "p_spain": meta.get("Spain", pd.NA),
        "p_poland": meta.get("Poland", pd.NA),
        "p_belgium": meta.get("Belgium", pd.NA),
        "p_italy": meta.get("Italy", pd.NA),
        "p_hungary": meta.get("Hungary", pd.NA),
        "p_romania": meta.get("Romania", pd.NA),

        "inferred_meta": meta,
    }
)

# 5. Calculate:
#    - probability-based absolute accuracy
#    - hard classification accuracy
#    - null-model expected accuracy
#    - relative accuracy

results_df = pd.DataFrame(matches)

# if true state = inferred state, then is_correct = 1, else 0
results_df["is_correct"] = (
    results_df["inferred_state"]
    .eq(results_df["true_state"])
    .astype(int)
)

def get_true_state_probability(row):
    # Gets the predicted probability of the true state
    if pd.isna(row["true_state"]):
        return pd.NA

    probability_column = f'p_{str(row["true_state"]).lower()}'
    return row.get(probability_column, pd.NA)

# Absolute accuracy = probability of correct state, regardless of if it was the highest prob
results_df["abs_accuracy"] = results_df.apply(
    get_true_state_probability,
    axis=1,
)

# Null-model expected frequency equals the state frequencies at the contree tips
state_counts = {}

for tip in contree.leaves:
    tip_state = tip.split("|", 2)[1]

    state_counts[tip_state] = (
        state_counts.get(tip_state, 0) + 1
    )

total_tips = sum(state_counts.values())

state_frequencies = {
    state: count / total_tips
    for state, count in state_counts.items()
}

# Add to results dataframe
results_df["null_expected"] = results_df["true_state"].map(
    state_frequencies
)

# Calculate relative accuracy: absolute accuracy - expected accuracy
results_df["rel_accuracy"] = (
    results_df["abs_accuracy"]
    - results_df["null_expected"]
)

# Calculate mean accuracy across all internal nodes
aS = results_df["abs_accuracy"].mean()
eS = results_df["null_expected"].mean()
rS = aS - eS

print(f"Absolute accuracy: {aS:.4f}")
print(f"Expected accuracy: {eS:.4f}")
print(f"Relative accuracy: {rS:.4f}")

# 6. Construct output and save
# Write code to construct the final output here

###############################################################################
#                   PROXIMAL MIGRATION CORRECTNESS

'''
This is a measurement of how well the tools reconstruct migration paths. The idea
is to compare whether deme transitions between nodes

'''

matches_by_inf_node = {
    match["inferred_node"]: match
    for match in matches
}

matches_by_true_node = {
    match["true_node"]: match
    for match in matches
}

proximal_migration = []

for n in matches:

    inf_node = n["inferred_node"]
    inf_parent = contree.parent(inf_node)

    true_node = n["true_node"]
    true_parent = true_tree.parent(true_node)

    inf_node_loc = n["inferred_state"]
    true_node_loc = n["true_state"]

    inf_parent_match = matches_by_inf_node.get(inf_parent)
    true_parent_match = matches_by_true_node.get(true_parent)

    inf_parent_loc = (
        inf_parent_match["inferred_state"]
        if inf_parent_match is not None
        else pd.NA
    )

    true_parent_loc = (
        true_parent_match["true_state"]
        if true_parent_match is not None
        else pd.NA
    )

    states_available = not any(
        pd.isna(value)
        for value in [
            inf_parent_loc,
            inf_node_loc,
            true_parent_loc,
            true_node_loc,
        ]
    )

    if states_available:
        inferred_transition = (
            inf_parent_loc,
            inf_node_loc,
        )

        true_transition = (
            true_parent_loc,
            true_node_loc,
        )

        migration_correct = int(
            inferred_transition == true_transition
        )
    else:
        inferred_transition = pd.NA
        true_transition = pd.NA
        migration_correct = pd.NA

    proximal_migration.append(
        {
            "inferred_node": inf_node,
            "inf_node_state": inf_node_loc,
            "inferred_parent": inf_parent,
            "inf_parent_state": inf_parent_loc,
            "true_node": true_node,
            "true_node_state": true_node_loc,
            "true_parent": true_parent,
            "true_parent_state": true_parent_loc,
            "inferred_transition": inferred_transition,
            "true_transition": true_transition,
            "migration_correct": migration_correct,
        }
    )

matches[2]["inferred_node"]

