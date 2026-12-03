"""
Phase 8: Neighbor-Joining phylogenetic analysis of cytochrome c.

Inputs (read only):
    results/alignments/cytochrome_c_5species.aln   Clustal Omega 1.2.2 alignment
    results/tables/pairwise_identity.csv           used as a consistency check
    data/processed/cytochrome_c_5species.fasta     species names for labels

Outputs:
    results/tables/nj_distance_matrix.csv          p-distance and Poisson distance
    results/trees/cytochrome_c_5species_nj.nwk     unrooted NJ tree + bootstrap %
    results/figures/cytochrome_c_nj_tree.png       zebrafish-rooted display, 300 dpi

Methods:
    - Pairwise p-distance with pairwise gap deletion (positions where either
      sequence has a gap are excluded), matching pairwise_identity.csv.
    - Poisson correction: d = -ln(1 - p).
    - Neighbor-Joining (Saitou & Nei 1987) via Bio.Phylo.TreeConstruction.
    - Non-parametric bootstrap: 1,000 replicates of alignment-column
      resampling with a fixed seed; support = % of replicate NJ trees that
      contain each split (bipartition) of the primary tree.
    - The NJ tree is unrooted. Zebrafish is used as an ASSUMED outgroup, based
      on known vertebrate relationships, for the figure only.
    - Negative branch lengths, if any, are preserved and reported.
"""

import math
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import AlignIO, Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
ALIGNMENT_FILE = Path("results/alignments/cytochrome_c_5species.aln")
PAIRWISE_FILE = Path("results/tables/pairwise_identity.csv")
FASTA_FILE = Path("data/processed/cytochrome_c_5species.fasta")

DISTANCE_OUT = Path("results/tables/nj_distance_matrix.csv")
TREE_OUT = Path("results/trees/cytochrome_c_5species_nj.nwk")
FIGURE_OUT = Path("results/figures/cytochrome_c_nj_tree.png")

OUTGROUP = "zebrafish"          # assumed outgroup (display only)
N_BOOTSTRAP = 1000
RANDOM_SEED = 20261130
GAP = "-"


# ---------------------------------------------------------------------------
# Distance functions
# ---------------------------------------------------------------------------
def compare_pair(seq1, seq2):
    """Return (identical, compared) using pairwise gap deletion."""
    identical = 0
    compared = 0
    for a, b in zip(seq1, seq2):
        if a == GAP or b == GAP:
            continue
        compared += 1
        if a == b:
            identical += 1
    return identical, compared


def p_distance(identical, compared):
    if compared == 0:
        raise ValueError("No comparable positions for a sequence pair.")
    return 1.0 - identical / compared


def poisson_distance(p):
    if p >= 1.0:
        raise ValueError(f"Poisson correction undefined for p = {p}.")
    # "+ 0.0" turns IEEE negative zero (-0.0, from p = 0) into 0.0; it does
    # not alter any non-zero value.
    return -math.log(1.0 - p) + 0.0


def build_distance_matrix(names, sequences):
    """Poisson-corrected distance matrix for Biopython's NJ."""
    dm = DistanceMatrix(list(names))
    for a, b in combinations(names, 2):
        identical, compared = compare_pair(sequences[a], sequences[b])
        dm[a, b] = poisson_distance(p_distance(identical, compared))
    return dm


# ---------------------------------------------------------------------------
# Tree helpers
# ---------------------------------------------------------------------------
def split_key(clade_taxa, all_taxa, reference):
    """Canonical bipartition: the side that does NOT contain `reference`."""
    side = frozenset(clade_taxa)
    if reference in side:
        side = frozenset(all_taxa) - side
    return side


def nontrivial_splits(tree, all_taxa, reference):
    """All bipartitions with at least two taxa on each side."""
    splits = set()
    n = len(all_taxa)
    for clade in tree.find_clades():
        if clade is tree.root or clade.is_terminal():
            continue
        key = split_key([t.name for t in clade.get_terminals()], all_taxa, reference)
        if 2 <= len(key) <= n - 2:
            splits.add(key)
    return splits


def describe_edge(clade, all_taxa, reference):
    if clade.is_terminal():
        return clade.name
    key = split_key([t.name for t in clade.get_terminals()], all_taxa, reference)
    rest = frozenset(all_taxa) - key
    return "{" + ", ".join(sorted(key)) + "} | {" + ", ".join(sorted(rest)) + "}"


def fmt_split(key):
    return "{" + ", ".join(sorted(key)) + "}"


# ---------------------------------------------------------------------------
# 1. Load alignment
# ---------------------------------------------------------------------------
alignment = AlignIO.read(ALIGNMENT_FILE, "clustal")
names = [record.id for record in alignment]
sequences = {record.id: str(record.seq).upper() for record in alignment}
alignment_length = alignment.get_alignment_length()

if OUTGROUP not in names:
    raise SystemExit(f"ERROR: outgroup '{OUTGROUP}' not found in alignment.")

print("=" * 64)
print("PHASE 8: NEIGHBOR-JOINING PHYLOGENETIC ANALYSIS")
print("=" * 64)
print(f"Alignment: {ALIGNMENT_FILE}")
print(f"Sequences: {len(names)} ({', '.join(names)})")
print(f"Alignment length: {alignment_length}")

# ---------------------------------------------------------------------------
# 2. Pairwise distances + verification against pairwise_identity.csv
# ---------------------------------------------------------------------------
rows = []
for a, b in combinations(names, 2):
    identical, compared = compare_pair(sequences[a], sequences[b])
    p = p_distance(identical, compared)
    rows.append({
        "species_1": a,
        "species_2": b,
        "identical_positions": identical,
        "compared_positions": compared,
        "percent_identity": round(identical / compared * 100, 2),
        "p_distance": round(p, 6),
        "poisson_distance": round(poisson_distance(p), 6),
    })
distance_df = pd.DataFrame(rows)

reference = pd.read_csv(PAIRWISE_FILE)
reference_lookup = {
    frozenset((r.species_1, r.species_2)): r for r in reference.itertuples()
}

print("\nVerification against", PAIRWISE_FILE)
mismatches = []
if len(reference_lookup) != len(distance_df):
    mismatches.append(
        f"pair count differs: calculated {len(distance_df)}, "
        f"reference {len(reference_lookup)}"
    )
for row in distance_df.itertuples():
    ref = reference_lookup.get(frozenset((row.species_1, row.species_2)))
    if ref is None:
        mismatches.append(f"{row.species_1}-{row.species_2}: missing in reference")
        continue
    ok = (
        row.identical_positions == ref.identical_positions
        and row.compared_positions == ref.compared_positions
        and abs(row.percent_identity - ref.percent_identity) < 1e-6
    )
    status = "OK" if ok else "MISMATCH"
    print(
        f"  {row.species_1:>10} - {row.species_2:<10} "
        f"{row.identical_positions:>3}/{row.compared_positions:<3} "
        f"{row.percent_identity:>6.2f}% (ref {ref.percent_identity:>6.2f}%)  {status}"
    )
    if not ok:
        mismatches.append(f"{row.species_1}-{row.species_2}")

if mismatches:
    raise SystemExit(
        "ERROR: calculated identities do not reproduce pairwise_identity.csv: "
        + "; ".join(mismatches)
        + "\nNo outputs were written."
    )
print("All pairwise identities reproduced exactly.")

# ---------------------------------------------------------------------------
# 3. Primary NJ tree (Poisson-corrected distances)
# ---------------------------------------------------------------------------
constructor = DistanceTreeConstructor()
primary_dm = build_distance_matrix(names, sequences)
nj_tree = constructor.nj(primary_dm)
nj_tree.rooted = False

primary_splits = nontrivial_splits(nj_tree, names, OUTGROUP)

# Branch lengths of the unrooted tree (every edge = one non-root clade)
edges = []
for clade in nj_tree.find_clades():
    if clade is nj_tree.root:
        continue
    edges.append((describe_edge(clade, names, OUTGROUP), clade.branch_length))

negative_edges = [(label, bl) for label, bl in edges if bl < 0]
zero_edges = [(label, bl) for label, bl in edges if bl == 0]

# ---------------------------------------------------------------------------
# 4. Bootstrap (column resampling, fixed seed)
# ---------------------------------------------------------------------------
rng = np.random.default_rng(RANDOM_SEED)
split_counts = {}
for _ in range(N_BOOTSTRAP):
    columns = rng.integers(0, alignment_length, size=alignment_length)
    replicate = {
        name: "".join(sequences[name][c] for c in columns) for name in names
    }
    replicate_tree = constructor.nj(build_distance_matrix(names, replicate))
    for key in nontrivial_splits(replicate_tree, names, OUTGROUP):
        split_counts[key] = split_counts.get(key, 0) + 1

support = {
    key: 100.0 * split_counts.get(key, 0) / N_BOOTSTRAP for key in primary_splits
}

# ---------------------------------------------------------------------------
# 5. Export Newick (unrooted NJ tree, bootstrap % on internal branches)
# ---------------------------------------------------------------------------
export_tree = nj_tree

# Orient the unrooted tree around the internal node adjacent to the
# outgroup (still a trifurcating, i.e. unrooted, representation).
outgroup_path = export_tree.get_path(OUTGROUP)
outgroup_parent = outgroup_path[-2] if len(outgroup_path) > 1 else export_tree.root
if outgroup_parent is not export_tree.root:
    export_tree.root_with_outgroup(outgroup_parent)
export_tree.rooted = False

for clade in export_tree.find_clades():
    if clade.is_terminal():
        continue
    clade.name = None
    clade.confidence = None
    if clade is export_tree.root:
        continue
    key = split_key([t.name for t in clade.get_terminals()], names, OUTGROUP)
    if key in support:
        clade.confidence = support[key]

TREE_OUT.parent.mkdir(parents=True, exist_ok=True)
Phylo.write(export_tree, TREE_OUT, "newick", format_confidence="%.1f")

# ---------------------------------------------------------------------------
# 6. Distance matrix CSV
# ---------------------------------------------------------------------------
DISTANCE_OUT.parent.mkdir(parents=True, exist_ok=True)
distance_df.to_csv(DISTANCE_OUT, index=False)

# ---------------------------------------------------------------------------
# 7. Figure: zebrafish-rooted display tree
# ---------------------------------------------------------------------------
species_labels = {}
for record in SeqIO.parse(FASTA_FILE, "fasta"):
    parts = [part.strip() for part in record.description.split("|")]
    common = parts[0].split(maxsplit=1)[1] if " " in parts[0] else record.id
    latin = parts[1] if len(parts) > 1 else ""
    species_labels[record.id] = (common, latin)

display_tree = Phylo.read(TREE_OUT, "newick")
outgroup_clade = next(display_tree.find_clades(name=OUTGROUP))
half = (outgroup_clade.branch_length or 0.0) / 2.0
# Root at the midpoint of the zebrafish branch so both halves stay visible.
display_tree.root_with_outgroup(outgroup_clade, outgroup_branch_length=half)
display_tree.rooted = True
display_tree.ladderize(reverse=True)

# Re-rooting moves node objects, so re-assign support by split (edge),
# not by node, to keep each value on the correct branch.
for clade in display_tree.find_clades():
    if clade.is_terminal():
        continue
    clade.confidence = None
    if clade is display_tree.root:
        continue
    key = split_key([t.name for t in clade.get_terminals()], names, OUTGROUP)
    clade.confidence = support.get(key)


def label_func(clade):
    if not clade.is_terminal():
        return None
    common, latin = species_labels.get(clade.name, (clade.name, ""))
    if latin:
        latin_tex = latin.replace(" ", r"\ ")
        return f"  {common} ($\\it{{{latin_tex}}}$)"
    return f"  {common}"


def branch_label_func(clade):
    if clade.is_terminal() or clade.confidence is None:
        return None
    return f"{clade.confidence:.0f}%"


with plt.rc_context({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 10.5,
}):
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    Phylo.draw(
        display_tree,
        axes=ax,
        do_show=False,
        label_func=label_func,
        branch_labels=branch_label_func,
        show_confidence=False,
    )
    for text in ax.texts:
        if text.get_text().endswith("%"):
            text.set_fontsize(9)
            text.set_color("#0072B2")

    ax.set_title(
        "Neighbor-Joining tree of cytochrome c across five vertebrate species",
        pad=12,
    )
    ax.set_xlabel("Poisson-corrected distance (substitutions per site)")
    ax.set_ylabel("")
    ax.set_yticks([])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    x_max = max(display_tree.depths().values())
    ax.set_xlim(-0.003, x_max * 1.65)

    fig.text(
        0.01, 0.01,
        f"Rooted on zebrafish as an assumed outgroup (known vertebrate relationships); "
        f"NJ tree itself is unrooted.\n"
        f"Branch values: bootstrap support (%) from {N_BOOTSTRAP:,} "
        f"alignment-column replicates (seed {RANDOM_SEED}). "
        f"Alignment: Clustal Omega 1.2.2, {alignment_length} positions.",
        fontsize=7.5, color="0.35", ha="left", va="bottom",
    )
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(FIGURE_OUT, dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------------------------------------------------------------------
# 8. Report
# ---------------------------------------------------------------------------
print("\nDistance matrix (lower: p-distance, upper: Poisson distance)")
lookup = {
    frozenset((r.species_1, r.species_2)): r for r in distance_df.itertuples()
}
print(" " * 11 + "".join(f"{n:>11}" for n in names))
for i, a in enumerate(names):
    cells = []
    for j, b in enumerate(names):
        if i == j:
            cells.append(f"{'-':>11}")
        else:
            r = lookup[frozenset((a, b))]
            value = r.p_distance if j < i else r.poisson_distance
            cells.append(f"{value:>11.4f}")
    print(f"{a:>11}" + "".join(cells))

print("\nUnrooted NJ tree (Newick):")
print("  " + TREE_OUT.read_text().strip())

print("\nBranch lengths (Poisson distance, unrooted tree):")
for label, bl in edges:
    print(f"  {bl:>10.6f}  {label}")

print(f"\nBootstrap support ({N_BOOTSTRAP} replicates, seed {RANDOM_SEED}):")
for key in sorted(primary_splits, key=lambda k: (-support[k], sorted(k))):
    rest = frozenset(names) - key
    print(f"  {support[key]:>5.1f}%  {fmt_split(key)} | {fmt_split(rest)}")

print("\nAll non-trivial splits seen in bootstrap replicates:")
for key, count in sorted(split_counts.items(), key=lambda kv: -kv[1]):
    marker = "  (in primary tree)" if key in primary_splits else ""
    print(f"  {100 * count / N_BOOTSTRAP:>5.1f}%  {fmt_split(key)}{marker}")

print("\nWarnings:")
warnings_found = False
if negative_edges:
    warnings_found = True
    for label, bl in negative_edges:
        print(f"  NEGATIVE branch length preserved: {bl:.6f} on {label}")
if zero_edges:
    warnings_found = True
    for label, bl in zero_edges:
        print(f"  Zero-length branch: {label}")
identical_pairs = distance_df[distance_df["p_distance"] == 0]
for r in identical_pairs.itertuples():
    warnings_found = True
    print(f"  Identical sequences: {r.species_1} and {r.species_2} "
          f"cannot be resolved from each other.")
if not warnings_found:
    print("  None")

print("\nOutputs written:")
for path in (DISTANCE_OUT, TREE_OUT, FIGURE_OUT):
    print(f"  - {path}")
