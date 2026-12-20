#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Recover MASCOT ancestral-state probabilities from posterior NEXUS trees,
annotate a HIPSTR summary tree by exact descendant-tip clade matching, and
run the existing reconstruction-accuracy analysis.

Run this script from the simulation directory (the directory containing
reduced_tree.nwk and sim_data/), for example:

python code/analysis/reconstruct_mascot_probabilities.py \
  --posterior-trees mascot_results/combined/biased_2_biased_2_mascot.biased_2_combined.trees \
  --hipstr-tree mascot_results/biased_2_HIPSTR_test.tree \
  --true-tree reduced_tree.nwk \
  --host-table sim_data/host_table_full.csv \
  --output-dir mascot_results/accuracy \
  --simulation-id 1 \
  --tool mascot \
  --analysis-id biased_2

The posterior NEXUS file is parsed directly. The original files are never
modified. Output:
  <analysis_id>_HIPSTR_annotated.tree
  <analysis_id>_clade_matching.csv
  <analysis_id>_node_results.csv
  <analysis_id>_prox_results.csv
  <analysis_id>_summary.csv
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional


STATES = ("Denmark", "France", "Germany", "Netherlands", "Spain")


@dataclass
class Node:
    children: list["Node"] = field(default_factory=list)
    label: str = ""
    comments: list[str] = field(default_factory=list)
    branch_length: str = ""
    # Original text between a closing parenthesis and the next delimiter,
    # including internal-node labels, is represented by label/comments.
    probabilities: dict[str, float] = field(default_factory=dict)


class NewickParser:
    """Small Newick parser supporting quoted labels and BEAST [&...] comments."""

    def __init__(self, text: str):
        self.text = text.strip()
        self.i = 0

    def _skip_ws(self):
        while self.i < len(self.text) and self.text[self.i].isspace():
            self.i += 1

    def _read_comment(self) -> str:
        # Called with current character '['. Preserve the complete comment.
        start = self.i
        depth = 0
        quote = None
        while self.i < len(self.text):
            ch = self.text[self.i]
            if quote:
                if ch == quote:
                    # NEXUS/Newick escaped quote by doubling it.
                    if self.i + 1 < len(self.text) and self.text[self.i + 1] == quote:
                        self.i += 2
                        continue
                    quote = None
            else:
                if ch in ("'", '"'):
                    quote = ch
                elif ch == "[":
                    depth += 1
                elif ch == "]":
                    depth -= 1
                    if depth == 0:
                        self.i += 1
                        return self.text[start:self.i]
            self.i += 1
        raise ValueError("Unterminated square-bracket comment in Newick tree")

    def _read_label(self) -> str:
        self._skip_ws()
        if self.i >= len(self.text) or self.text[self.i] in "(),:;[]":
            return ""
        if self.text[self.i] in ("'", '"'):
            quote = self.text[self.i]
            self.i += 1
            chars = []
            while self.i < len(self.text):
                ch = self.text[self.i]
                if ch == quote:
                    if self.i + 1 < len(self.text) and self.text[self.i + 1] == quote:
                        chars.append(quote)
                        self.i += 2
                        continue
                    self.i += 1
                    return "".join(chars)
                chars.append(ch)
                self.i += 1
            raise ValueError("Unterminated quoted Newick label")
        start = self.i
        while self.i < len(self.text) and self.text[self.i] not in "(),:;[] \t\r\n":
            self.i += 1
        return self.text[start:self.i]

    def _parse_suffix(self, node: Node):
        self._skip_ws()
        # A node can have a label followed by one or more comments.
        node.label = self._read_label()
        while True:
            self._skip_ws()
            if self.i < len(self.text) and self.text[self.i] == "[":
                node.comments.append(self._read_comment())
            else:
                break
        self._skip_ws()
        if self.i < len(self.text) and self.text[self.i] == ":":
            self.i += 1
            self._skip_ws()
            start = self.i
            while self.i < len(self.text) and self.text[self.i] not in ",);[":
                self.i += 1
            node.branch_length = self.text[start:self.i].strip()
            while True:
                self._skip_ws()
                if self.i < len(self.text) and self.text[self.i] == "[":
                    node.comments.append(self._read_comment())
                else:
                    break

    def _parse_node(self) -> Node:
        self._skip_ws()
        if self.i >= len(self.text):
            raise ValueError("Unexpected end of Newick tree")
        if self.text[self.i] == "(":
            self.i += 1
            node = Node()
            while True:
                node.children.append(self._parse_node())
                self._skip_ws()
                if self.i >= len(self.text):
                    raise ValueError("Unterminated internal node")
                ch = self.text[self.i]
                if ch == ",":
                    self.i += 1
                    continue
                if ch == ")":
                    self.i += 1
                    break
                raise ValueError(f"Expected ',' or ')' at character {self.i}: {self.text[self.i:self.i+30]!r}")
            self._parse_suffix(node)
            return node
        node = Node()
        self._parse_suffix(node)
        if not node.label:
            raise ValueError(f"Leaf without a label at character {self.i}")
        return node

    def parse(self) -> Node:
        # Strip a leading [&R] / [&U] tree-root comment; it is not node metadata.
        self._skip_ws()
        if self.i < len(self.text) and self.text[self.i] == "[":
            comment = self._read_comment()
            if not re.match(r"\[&[RU]\]", comment, flags=re.I):
                self.i = 0
        root = self._parse_node()
        self._skip_ws()
        if self.i < len(self.text) and self.text[self.i] == ";":
            self.i += 1
        self._skip_ws()
        if self.i != len(self.text):
            raise ValueError(f"Unexpected text after Newick tree: {self.text[self.i:self.i+80]!r}")
        return root


def split_metadata_fields(text: str) -> list[str]:
    """Split annotation contents on commas outside quotes/braces."""
    fields, start = [], 0
    brace_depth = 0
    quote = None
    i = 0
    while i < len(text):
        ch = text[i]
        if quote:
            if ch == quote:
                if i + 1 < len(text) and text[i + 1] == quote:
                    i += 2
                    continue
                quote = None
        else:
            if ch in ("'", '"'):
                quote = ch
            elif ch == "{":
                brace_depth += 1
            elif ch == "}":
                brace_depth = max(0, brace_depth - 1)
            elif ch == "," and brace_depth == 0:
                fields.append(text[start:i].strip())
                start = i + 1
        i += 1
    if text[start:].strip():
        fields.append(text[start:].strip())
    return fields


def parse_node_probabilities(node: Node) -> dict[str, float]:
    values = {}
    for comment in node.comments:
        if not comment.startswith("[&"):
            continue
        body = comment[2:-1]
        for item in split_metadata_fields(body):
            if "=" not in item:
                continue
            key, raw = item.split("=", 1)
            key = key.strip().strip("'\"")
            raw = raw.strip().strip("'\"")
            if key in STATES:
                try:
                    value = float(raw)
                except ValueError:
                    continue
                if math.isfinite(value):
                    values[key] = value
    node.probabilities = values
    return values


def quote_newick_label(label: str) -> str:
    if label and not re.search(r"[\s(),:;\[\]']", label):
        return label
    return "'" + label.replace("'", "''") + "'"


def serialize_node(node: Node) -> str:
    if node.children:
        body = "(" + ",".join(serialize_node(child) for child in node.children) + ")"
    else:
        body = quote_newick_label(node.label)
    if node.label and node.children:
        body += quote_newick_label(node.label)
    body += "".join(node.comments)
    if node.branch_length:
        body += ":" + node.branch_length
    return body


def iter_nodes(root: Node):
    yield root
    for child in root.children:
        yield from iter_nodes(child)


def tip_label_map(root: Node, translate: dict[str, str]) -> dict[int, str]:
    """Assign translated tip labels to leaves and reject duplicate taxa."""
    leaves = [node for node in iter_nodes(root) if not node.children]
    seen = set()
    for node in leaves:
        node.label = translate.get(node.label, node.label)
        if node.label in seen:
            raise ValueError(f"Duplicate tip label after TRANSLATE expansion: {node.label!r}")
        seen.add(node.label)
    return {id(node): node.label for node in leaves}


def descendant_clades(root: Node) -> dict[frozenset[str], Node]:
    """Return exact descendant-tip sets for all internal nodes."""
    result = {}

    def visit(node):
        if not node.children:
            return {node.label}
        descendants = set()
        for child in node.children:
            descendants.update(visit(child))
        key = frozenset(descendants)
        if key in result:
            raise ValueError("Tree contains duplicate internal clades; cannot map unambiguously")
        result[key] = node
        return descendants

    visit(root)
    return result


def parse_translate_block(text: str) -> dict[str, str]:
    match = re.search(r"\btranslate\b(.*?);", text, flags=re.I | re.S)
    if not match:
        return {}
    block = match.group(1)
    mapping = {}
    # Labels in this MASCOT file are unquoted and may contain pipes.
    for item in split_metadata_fields(block):
        item = item.strip()
        m = re.match(r"^(\d+)\s+(.+?)\s*$", item, flags=re.S)
        if not m:
            continue
        key, value = m.groups()
        value = value.strip()
        if len(value) >= 2 and value[0] == value[-1] and value[0] in ("'", '"'):
            value = value[1:-1]
        mapping[key] = value
    if not mapping:
        raise ValueError("Found a TRANSLATE block but could not parse any entries")
    return mapping


def extract_tree_statements(text: str):
    """Yield (tree-name, Newick-expression) from NEXUS tree statements."""
    # MASCOT tree statements are semicolon-terminated; comments and Newick
    # annotations are retained. The non-greedy match handles one tree at a time.
    pattern = re.compile(
        r"(?im)^\s*tree\s+([^=\s]+)\s*=\s*(.*?;)",
        flags=re.S,
    )
    for match in pattern.finditer(text):
        yield match.group(1), match.group(2).strip()


def load_single_nexus_tree(path: Path) -> tuple[Node, str, dict[str, str]]:
    text = path.read_text(encoding="utf-8")
    translate = parse_translate_block(text)
    statements = list(extract_tree_statements(text))
    if not statements:
        raise ValueError(f"No TREE statement found in {path}")
    if len(statements) > 1:
        print(f"Warning: {path} contains {len(statements)} trees; using the first.")
    tree_name, newick = statements[0]
    root = NewickParser(newick).parse()
    tip_label_map(root, translate)
    return root, tree_name, translate


def collect_posterior_probabilities(path: Path):
    text = path.read_text(encoding="utf-8")
    translate = parse_translate_block(text)
    if not translate:
        raise ValueError(f"No usable TRANSLATE block found in {path}")

    clade_sums = defaultdict(lambda: {state: 0.0 for state in STATES})
    clade_counts = defaultdict(int)
    clade_tree_counts = defaultdict(int)
    n_trees = 0
    n_internal_nodes = 0
    n_nodes_with_all_probabilities = 0
    n_nodes_missing_probabilities = 0
    expected_tips = None

    for tree_name, newick in extract_tree_statements(text):
        n_trees += 1
        try:
            root = NewickParser(newick).parse()
            tip_label_map(root, translate)
            tip_set = frozenset(node.label for node in iter_nodes(root) if not node.children)
            if expected_tips is None:
                expected_tips = tip_set
            elif tip_set != expected_tips:
                raise ValueError(
                    f"Tip set differs in posterior tree {tree_name}; "
                    f"missing={len(expected_tips-tip_set)}, extra={len(tip_set-expected_tips)}"
                )

            clades = descendant_clades(root)
            # Clade frequency counts every occurrence, even if that node's
            # state annotation is incomplete. Probability means use only
            # occurrences with all five state probabilities.
            for clade, node in clades.items():
                n_internal_nodes += 1
                clade_tree_counts[clade] += 1
                probs = parse_node_probabilities(node)
                if not all(state in probs for state in STATES):
                    n_nodes_missing_probabilities += 1
                    continue
                n_nodes_with_all_probabilities += 1
                clade_counts[clade] += 1
                for state in STATES:
                    clade_sums[clade][state] += probs[state]

        except Exception as exc:
            raise RuntimeError(f"Failed parsing posterior tree {tree_name}: {exc}") from exc

        if n_trees % 1000 == 0:
            print(f"Parsed {n_trees:,} posterior trees...", flush=True)

    if n_trees == 0:
        raise ValueError(f"No posterior TREE statements found in {path}")

    print(
        f"Posterior parsing complete: {n_trees:,} trees; "
        f"{n_nodes_with_all_probabilities:,} internal nodes with all state probabilities; "
        f"{n_nodes_missing_probabilities:,} without all five."
    )
    return {
        "n_trees": n_trees,
        "tip_set": expected_tips or frozenset(),
        "sums": clade_sums,
        "counts": clade_counts,
        "tree_counts": clade_tree_counts,
        "n_internal_nodes": n_internal_nodes,
        "n_nodes_with_all_probabilities": n_nodes_with_all_probabilities,
        "n_nodes_missing_probabilities": n_nodes_missing_probabilities,
    }


def append_annotation(node: Node, annotation: str):
    """Merge recovered fields into BEAST metadata, replacing stale duplicates."""
    replacement_keys = set(STATES) | {
        "max", "max.prob", "clade.frequency", "clade.count"
    }
    new_fields = split_metadata_fields(annotation)
    new_keys = {
        field.split("=", 1)[0].strip()
        for field in new_fields if "=" in field
    }
    # Remove old values for fields being replaced, but retain unrelated
    # TreeAnnotator summaries such as height_mean and HPD intervals.
    for i, comment in enumerate(node.comments):
        if not (comment.startswith("[&") and comment.endswith("]")):
            continue
        kept = []
        for field in split_metadata_fields(comment[2:-1]):
            key = field.split("=", 1)[0].strip() if "=" in field else ""
            if key not in (replacement_keys | new_keys):
                kept.append(field)
        if kept:
            node.comments[i] = "[&" + ",".join(kept) + "]"
        else:
            node.comments[i] = ""
    node.comments = [comment for comment in node.comments if comment]
    # Add the recovered values to the first existing BEAST metadata block,
    # or create one if the node previously had no annotation.
    for i, comment in enumerate(node.comments):
        if comment.startswith("[&") and comment.endswith("]"):
            existing = comment[2:-1].strip()
            node.comments[i] = "[&" + (existing + "," if existing else "") + annotation + "]"
            return
    node.comments.append("[&" + annotation + "]")


def annotate_hipstr_tree(root: Node, posterior, output_path: Path, diagnostics_path: Path):
    hipstr_clades = descendant_clades(root)
    posterior_tip_set = posterior["tip_set"]
    hipstr_tip_set = frozenset(
        node.label for node in iter_nodes(root) if not node.children
    )
    if hipstr_tip_set != posterior_tip_set:
        raise ValueError(
            "HIPSTR and posterior trees do not have identical tip sets. "
            f"HIPSTR tips={len(hipstr_tip_set)}, posterior tips={len(posterior_tip_set)}, "
            f"missing from posterior={len(hipstr_tip_set-posterior_tip_set)}, "
            f"missing from HIPSTR={len(posterior_tip_set-hipstr_tip_set)}. "
            "Check TRANSLATE handling and taxon labels."
        )

    rows = []
    matched = 0
    for clade, node in hipstr_clades.items():
        count = posterior["counts"].get(clade, 0)
        tree_count = posterior["tree_counts"].get(clade, 0)
        if count:
            probs = {
                state: posterior["sums"][clade][state] / count
                for state in STATES
            }
            # Normalize tiny rounding/serialization deviations so the values
            # form a probability distribution.
            total = sum(probs.values())
            if total > 0:
                probs = {state: value / total for state, value in probs.items()}
            max_state = max(STATES, key=lambda state: probs[state])
            max_prob = probs[max_state]
            fields = [
                *(f"{state}={probs[state]:.10g}" for state in STATES),
                f"max={max_state}",
                f"max.prob={max_prob:.10g}",
                f"clade.frequency={tree_count / posterior['n_trees']:.10g}",
                f"clade.count={count}",
            ]
            append_annotation(node, ",".join(fields))
            matched += 1
        else:
            probs = {state: None for state in STATES}
            max_state = None
            max_prob = None

        row = {
            "n_descendant_tips": len(clade),
            "clade_frequency": tree_count / posterior["n_trees"],
            "n_posterior_trees_with_clade": tree_count,
            "n_posterior_nodes_with_probabilities": count,
            "matched": bool(count),
            "max_state": max_state,
            "max_probability": max_prob,
        }
        row.update({f"p_{state.lower()}": probs[state] for state in STATES})
        # Store a deterministic representation of the clade for auditing.
        row["descendant_tips"] = "|".join(sorted(clade))
        rows.append(row)

    output_path.write_text("#NEXUS\n\nBegin trees;\n  tree HIPSTR_annotated = [&R] "
                           + serialize_node(root) + ";\nEnd;\n", encoding="utf-8")
    with diagnostics_path.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = [
            "n_descendant_tips", "clade_frequency",
            "n_posterior_trees_with_clade",
            "n_posterior_nodes_with_probabilities", "matched",
            "max_state", "max_probability",
            *(f"p_{state.lower()}" for state in STATES),
            "descendant_tips",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(
        f"HIPSTR internal nodes: {len(hipstr_clades)}; "
        f"matched with posterior probabilities: {matched}; "
        f"unmatched: {len(hipstr_clades)-matched}"
    )
    return len(hipstr_clades), matched


def build_parser():
    parser = argparse.ArgumentParser(
        description="Recover MASCOT posterior state probabilities and score a HIPSTR tree."
    )
    parser.add_argument("--posterior-trees", required=True,
                        help="Original MASCOT posterior NEXUS .trees file.")
    parser.add_argument("--hipstr-tree", required=True,
                        help="HIPSTR summary tree produced by TreeAnnotator.")
    parser.add_argument("--true-tree", required=True)
    parser.add_argument("--host-table", required=True)
    parser.add_argument("--output-dir", default=None)
    parser.add_argument("--simulation-id", type=int, default=None)
    parser.add_argument("--tool", default="mascot")
    parser.add_argument("--sampling-scheme", default=None)
    parser.add_argument("--sampling-repeat", type=int, default=None)
    parser.add_argument("--analysis-id", default="mascot_HIPSTR")
    return parser


def main():
    args = build_parser().parse_args()
    posterior_path = Path(args.posterior_trees)
    hipstr_path = Path(args.hipstr_tree)
    true_tree_path = Path(args.true_tree)
    host_table_path = Path(args.host_table)
    output_dir = Path(args.output_dir) if args.output_dir else hipstr_path.parent / "accuracy"
    output_dir.mkdir(parents=True, exist_ok=True)

    for path in (posterior_path, hipstr_path, true_tree_path, host_table_path):
        if not path.is_file():
            raise FileNotFoundError(path)

    annotated_path = output_dir / f"{args.analysis_id}_HIPSTR_annotated.tree"
    diagnostics_path = output_dir / f"{args.analysis_id}_clade_matching.csv"

    posterior = collect_posterior_probabilities(posterior_path)
    hipstr_root, _, _ = load_single_nexus_tree(hipstr_path)
    n_internal, n_matched = annotate_hipstr_tree(
        hipstr_root, posterior, annotated_path, diagnostics_path
    )

    if n_matched == 0:
        raise RuntimeError(
            "No HIPSTR internal nodes matched posterior clades. "
            "The annotated tree was not scored."
        )

    # Import the existing analysis function from the sibling script. This
    # preserves the established DTA/MASCOT CSV schema and accuracy metrics.
    script_dir = Path(__file__).resolve().parent
    if str(script_dir) not in sys.path:
        sys.path.insert(0, str(script_dir))
    from calc_reconstuction_accuracy import analyze_dataset

    analyze_dataset(
        consensus_tree_path=annotated_path,
        true_tree_path=true_tree_path,
        host_table_path=host_table_path,
        output_dir=output_dir,
        simulation_id=args.simulation_id,
        tool=args.tool,
        sampling_scheme=args.sampling_scheme,
        sampling_repeat=args.sampling_repeat,
        analysis_id=args.analysis_id,
    )

    print("\nFinished.")
    print(f"Annotated tree: {annotated_path}")
    print(f"Clade diagnostics: {diagnostics_path}")
    print(f"Accuracy outputs: {output_dir}")
    print(
        "Note: clade.frequency is the fraction of all posterior trees "
        "containing that exact clade. State probabilities are averaged over "
        "posterior trees where the clade has all five state probabilities."
    )


if __name__ == "__main__":
    main()
