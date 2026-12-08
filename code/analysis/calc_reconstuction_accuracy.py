# -*- coding: utf-8 -*-
"""

Purpose: Calculate absolute and relative state reconstruction accuracy, based
on the approach described here: https://journals.plos.org/globalpublichealth/article?id=10.1371/journal.pgph.0000577

The MASCOT/CTMC/BASTA outputs have state probabilities stored in each node. In the transmission tree, the nodes descibe which
host infected who in a infector_infectee syntax. I can use the state tables to look up the state of the infector, and check what
the probability of that state is from the phylogeographic tools. This will correspond to the score.

This script calculates state-reconstruction accuracy for one consensus tree, and should be called per consensus tree.

It writes:
    <output_dir>/<analysis_id>_node_results.csv
    <output_dir>/<analysis_id>_summary.csv

node_results.csv holds the node-level data for each tree, while summary holds
the tree-level summary. 
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import pandas as pd
import phylotreelib as pt


def normalize_tip_id(label):
    """
    Normalize a tip or host label.

    Examples:
        'H-123|Germany|7.5 -> H-123
        H-123|Germany|7.5  -> H-123
        H-123              -> H-123
    """
    label = str(label).strip()
    label = label.strip("'\"")
    label = label.split("|", 1)[0]
    return label.strip("'\"")


def get_internal_label(tree, node):
    """Return the Newick label associated with an internal tree node."""

    if node == tree.root:
        if tree.root_suffix is None:
            return ""

        return tree.root_suffix.label or ""

    parent = tree.parent(node)

    return tree.child_dict[parent][node].label or ""


def state_column_name(state):
    """Convert a state name into a safe probability-column name."""

    cleaned = re.sub(
        r"[^0-9A-Za-z]+",
        "_",
        str(state).strip().lower(),
    )

    return f"p_{cleaned.strip('_')}"


def read_host_states(host_table_path):
    """Read host IDs and true states from the full host table."""

    with Path(host_table_path).open(
        newline="",
        encoding="utf-8",
    ) as handle:

        reader = csv.DictReader(handle)

        required_columns = {"hosts.ID", "inf.in"}

        missing_columns = (
            required_columns
            - set(reader.fieldnames or [])
        )

        if missing_columns:
            raise ValueError(
                "Missing required host-table columns: "
                f"{sorted(missing_columns)}"
            )

        host_states = {}

        for row in reader:
            host_id = normalize_tip_id(row["hosts.ID"])
            state = (row["inf.in"] or "").strip()

            if host_id and state:
                host_states[host_id] = state

    if not host_states:
        raise ValueError(
            f"No host states were read from {host_table_path}"
        )

    return host_states


def read_trees(consensus_tree_path, true_tree_path):
    """Read the inferred and true trees."""

    with pt.Nexustreefile(
        str(consensus_tree_path),
    ) as tree_file:

        contree = tree_file.readtree(parse_meta=True)

    with pt.Newicktreefile(
        str(true_tree_path),
    ) as tree_file:

        true_tree = tree_file.readtree(parse_meta=True)

    # Ensure every inferred-tree node has a Nodestruct.
    contree.ensure_nodedict()

    return contree, true_tree


def infer_metadata(consensus_tree_path):
    """Infer metadata from the consensus-tree path and filename."""

    path = Path(consensus_tree_path)
    stem = path.stem

    match = re.search(
        r"^(?P<tool>[^_]+)_"
        r"(?P<scheme>[^_]+)_"
        r"(?P<repeat>\d+)_consensus$",
        stem,
    )

    tool = match.group("tool") if match else None

    sampling_scheme = (
        match.group("scheme")
        if match
        else None
    )

    sampling_repeat = (
        int(match.group("repeat"))
        if match
        else None
    )

    simulation_id = None

    for part in reversed(path.parts):
        if part.isdigit():
            simulation_id = int(part)
            break

    if (
        simulation_id is not None
        and tool is not None
        and sampling_scheme is not None
        and sampling_repeat is not None
    ):
        analysis_id = (
            f"sim{simulation_id:02d}_{tool}_"
            f"{sampling_scheme}_{sampling_repeat}"
        )
    else:
        analysis_id = stem.removesuffix("_consensus")

    return {
        "simulation_id": simulation_id,
        "tool": tool,
        "sampling_scheme": sampling_scheme,
        "sampling_repeat": sampling_repeat,
        "analysis_id": analysis_id,
    }


def first_not_none(value, fallback):
    return fallback if value is None else value


def analyze_dataset(
    consensus_tree_path,
    true_tree_path,
    host_table_path,
    output_dir=None,
    simulation_id=None,
    tool=None,
    sampling_scheme=None,
    sampling_repeat=None,
    analysis_id=None,
):
    """Analyze one consensus tree and save result files."""

    consensus_tree_path = Path(consensus_tree_path)
    true_tree_path = Path(true_tree_path)
    host_table_path = Path(host_table_path)

    inferred_metadata = infer_metadata(consensus_tree_path)

    simulation_id = first_not_none(
        simulation_id,
        inferred_metadata["simulation_id"],
    )

    tool = first_not_none(
        tool,
        inferred_metadata["tool"],
    )

    sampling_scheme = first_not_none(
        sampling_scheme,
        inferred_metadata["sampling_scheme"],
    )

    sampling_repeat = first_not_none(
        sampling_repeat,
        inferred_metadata["sampling_repeat"],
    )

    analysis_id = first_not_none(
        analysis_id,
        inferred_metadata["analysis_id"],
    )

    if output_dir is None:
        output_dir = consensus_tree_path.parent / "accuracy"
    else:
        output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    contree, true_tree = read_trees(
        consensus_tree_path,
        true_tree_path,
    )

    true_tip_states = read_host_states(host_table_path)

    # Map normalized host IDs to the exact labels used by true_tree.
    true_leaf_lookup = {
        normalize_tip_id(tip): tip
        for tip in true_tree.leaves
    }

    true_tree_tips = set(true_leaf_lookup)

    contree_tips = {
        normalize_tip_id(tip)
        for tip in contree.leaves
    }

    missing_from_true = contree_tips - true_tree_tips

    if missing_from_true:
        print(
            "Warning: tips missing from true tree, examples: "
            f"{sorted(missing_from_true)[:10]}"
        )

    # Calculate state frequencies among consensus-tree tips.
    state_counts = {}
    malformed_tips = 0

    for tip in contree.leaves:
        clean_tip = str(tip).strip().strip("'\"")
        fields = clean_tip.split("|", 2)

        if len(fields) < 2:
            malformed_tips += 1
            continue

        tip_state = fields[1].strip().strip("'\"")

        state_counts[tip_state] = (
            state_counts.get(tip_state, 0) + 1
        )

    total_tips = sum(state_counts.values())

    if total_tips == 0:
        raise ValueError(
            "No tip states could be extracted from the consensus tree"
        )

    state_frequencies = {
        state: count / total_tips
        for state, count in state_counts.items()
    }

    # Use the union of states observed in the host table and consensus tips.
    all_states = sorted(
        set(true_tip_states.values())
        | set(state_frequencies)
    )

    matches = []

    internal_nodes = list(
        contree.sorted_intnodes()
    )

    n_missing_tips = 0
    n_missing_true_labels = 0
    n_missing_host_states = 0

    for inferred_node in internal_nodes:

        raw_desc_tips = contree.remote_children(
            inferred_node
        )

        # Normalize consensus labels, removing quotes and fields after '|'.
        desc_tip_ids = {
            normalize_tip_id(tip)
            for tip in raw_desc_tips
        }

        missing_tips = desc_tip_ids - true_tree_tips

        if missing_tips or len(desc_tip_ids) < 2:
            n_missing_tips += 1
            continue

        # Convert normalized IDs back to exact true-tree leaf labels.
        true_tree_desc_tips = {
            true_leaf_lookup[tip_id]
            for tip_id in desc_tip_ids
        }

        true_node = true_tree.find_mrca(
            true_tree_desc_tips
        )

        true_label = get_internal_label(
            true_tree,
            true_node,
        )

        if not true_label:
            n_missing_true_labels += 1
            continue

        # Extract the infector from infector_infectee.
        true_infector = normalize_tip_id(
            true_label.split("_", 1)[0]
        )

        if true_infector not in true_tip_states:
            n_missing_host_states += 1
            continue

        true_state = true_tip_states[true_infector]

        inferred_data = contree.nodedict[inferred_node]

        meta = inferred_data.extra_meta or {}

        inferred_state = meta.get(
            "max",
            meta.get("max.set"),
        )

        p_true_state = meta.get(
            true_state,
            pd.NA,
        )

        null_expected = state_frequencies.get(
            true_state,
            pd.NA,
        )

        if pd.isna(p_true_state) or pd.isna(null_expected):
            relative_score = pd.NA
        else:
            relative_score = (
                p_true_state
                - null_expected
            )

        if (
            inferred_state is None
            or pd.isna(inferred_state)
        ):
            is_correct = pd.NA
        else:
            is_correct = int(
                inferred_state == true_state
            )

        record = {
            "simulation_id": simulation_id,
            "tool": tool,
            "sampling_scheme": sampling_scheme,
            "sampling_repeat": sampling_repeat,
            "analysis_id": analysis_id,
            "inferred_node": inferred_node,
            "true_node": true_node,
            "n_descendant_tips": len(desc_tip_ids),
            "descendant_tips": sorted(desc_tip_ids),
            "true_label": true_label,
            "true_infector": true_infector,
            "true_state": true_state,
            "inferred_state": inferred_state,
            "is_correct": is_correct,
            "p_true_state": p_true_state,
            "null_expected": null_expected,
            "relative_score": relative_score,
            "max_probability": meta.get(
                "max.prob",
                pd.NA,
            ),
        }

        for state in all_states:
            record[state_column_name(state)] = meta.get(
                state,
                pd.NA,
            )

        matches.append(record)

    results_df = pd.DataFrame(matches)

    if results_df.empty:
        raise ValueError(
            "No internal nodes produced valid results. "
            f"Total internal nodes: {len(internal_nodes)}; "
            f"missing tips: {n_missing_tips}; "
            f"missing true labels: {n_missing_true_labels}; "
            f"missing host states: {n_missing_host_states}"
        )

    metric_columns = [
        "is_correct",
        "p_true_state",
        "null_expected",
        "relative_score",
        "max_probability",
    ]

    for column in metric_columns:
        results_df[column] = pd.to_numeric(
            results_df[column],
            errors="coerce",
        )

    hard_accuracy = results_df["is_correct"].mean()

    absolute_accuracy = (
        results_df["p_true_state"].mean()
    )

    expected_accuracy = (
        results_df["null_expected"].mean()
    )

    relative_accuracy = (
        results_df["relative_score"].mean()
    )

    # Calculate proximal migration accuracy.
    matches_by_inf_node = {
        match["inferred_node"]: match
        for match in matches
    }

    matches_by_true_node = {
        match["true_node"]: match
        for match in matches
    }

    proximal_migration = []

    for match in matches:

        inf_node = match["inferred_node"]
        inf_parent = contree.parent(inf_node)

        true_node = match["true_node"]
        true_parent = true_tree.parent(true_node)

        inf_node_loc = match["inferred_state"]
        true_node_loc = match["true_state"]

        inf_parent_match = matches_by_inf_node.get(
            inf_parent
        )

        true_parent_match = matches_by_true_node.get(
            true_parent
        )

        if inf_parent_match is None:
            inf_parent_loc = pd.NA
        else:
            inf_parent_loc = inf_parent_match[
                "inferred_state"
            ]

        if true_parent_match is None:
            true_parent_loc = pd.NA
        else:
            true_parent_loc = true_parent_match[
                "true_state"
            ]

        state_values = [
            inf_parent_loc,
            inf_node_loc,
            true_parent_loc,
            true_node_loc,
        ]

        states_available = not any(
            pd.isna(value)
            for value in state_values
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
                "simulation_id": simulation_id,
                "tool": tool,
                "sampling_scheme": sampling_scheme,
                "sampling_repeat": sampling_repeat,
                "analysis_id": analysis_id,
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

    proximal_results = pd.DataFrame(
        proximal_migration
    )

    proximal_results["migration_correct"] = pd.to_numeric(
        proximal_results["migration_correct"],
        errors="coerce",
    )

    proximal_accuracy = (
        proximal_results["migration_correct"].mean()
    )

    n_proximal_scored = (
        proximal_results["migration_correct"]
        .notna()
        .sum()
    )

    # Generate summary.
    summary = {
        "simulation_id": simulation_id,
        "tool": tool,
        "sampling_scheme": sampling_scheme,
        "sampling_repeat": sampling_repeat,
        "analysis_id": analysis_id,
        "consensus_tree": str(consensus_tree_path),
        "true_tree": str(true_tree_path),
        "host_table": str(host_table_path),
        "n_tips": len(contree.leaves),
        "n_internal_nodes": len(internal_nodes),
        "n_scored_nodes": len(results_df),
        "n_nodes_missing_tips": n_missing_tips,
        "n_nodes_missing_true_labels": n_missing_true_labels,
        "n_nodes_missing_host_states": n_missing_host_states,
        "n_malformed_tips": malformed_tips,
        "n_states": len(all_states),
        "hard_accuracy": hard_accuracy,
        "absolute_accuracy": absolute_accuracy,
        "expected_accuracy": expected_accuracy,
        "relative_accuracy": relative_accuracy,
        "n_proximal_scored": n_proximal_scored,
        "proximal_accuracy": proximal_accuracy,
    }

    for state, frequency in state_frequencies.items():
        summary[
            f"tip_frequency_{state_column_name(state)[2:]}"
        ] = frequency

    summary_df = pd.DataFrame([summary])

    node_results_path = (
        output_dir
        / f"{analysis_id}_node_results.csv"
    )

    proximal_results_path = (
        output_dir
        / f"{analysis_id}_prox_results.csv"
    )

    summary_path = (
        output_dir
        / f"{analysis_id}_summary.csv"
    )

    results_df.to_csv(
        node_results_path,
        index=False,
    )

    proximal_results.to_csv(
        proximal_results_path,
        index=False,
    )

    summary_df.to_csv(
        summary_path,
        index=False,
    )

    print(
        f"Node results written to: {node_results_path}"
    )

    print(
        f"Proximal results written to: {proximal_results_path}"
    )

    print(
        f"Summary written to: {summary_path}"
    )

    print(
        f"Hard accuracy: {hard_accuracy:.4f}"
    )

    print(
        f"Absolute accuracy: {absolute_accuracy:.4f}"
    )

    print(
        f"Expected accuracy: {expected_accuracy:.4f}"
    )

    print(
        f"Relative accuracy: {relative_accuracy:.4f}"
    )

    print(
        f"Proximal accuracy: {proximal_accuracy:.4f}"
    )

    return results_df, proximal_results, summary_df


def build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate reconstruction accuracy "
            "for one consensus tree."
        )
    )

    parser.add_argument(
        "--consensus-tree",
        required=True,
    )

    parser.add_argument(
        "--true-tree",
        required=True,
    )

    parser.add_argument(
        "--host-table",
        required=True,
    )

    parser.add_argument(
        "--output-dir",
        default=None,
        help=(
            "Defaults to "
            "<consensus-tree-directory>/accuracy."
        ),
    )

    parser.add_argument(
        "--simulation-id",
        type=int,
        default=None,
    )

    parser.add_argument(
        "--tool",
        default=None,
    )

    parser.add_argument(
        "--sampling-scheme",
        default=None,
    )

    parser.add_argument(
        "--sampling-repeat",
        type=int,
        default=None,
    )

    parser.add_argument(
        "--analysis-id",
        default=None,
    )

    return parser


def main():
    args = build_parser().parse_args()

    analyze_dataset(
        consensus_tree_path=args.consensus_tree,
        true_tree_path=args.true_tree,
        host_table_path=args.host_table,
        output_dir=args.output_dir,
        simulation_id=args.simulation_id,
        tool=args.tool,
        sampling_scheme=args.sampling_scheme,
        sampling_repeat=args.sampling_repeat,
        analysis_id=args.analysis_id,
    )


if __name__ == "__main__":
    main()

2

