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

# contree
#tree = pt.Nexustreefile("consensus_tree.tree").readtree()

with pt.Nexustreefile("consensus_tree.tree", parse_meta=True) as tf:
    contree = tf.readtree()
    print(contree)

with pt.Newicktreefile("output/simulation/sim_10y_5s/1/reduced_tree.nwk", parse_meta=True) as tf:
    true_tree = tf.readtree()

# For each internal node of the consensus tree, extract the MRCA from the true tree
for node in contree.intnodes:
    tips = true_tree.remote_children(node)
    
    if "H-2243987" in tips:
        print("H-2243987 found!")
