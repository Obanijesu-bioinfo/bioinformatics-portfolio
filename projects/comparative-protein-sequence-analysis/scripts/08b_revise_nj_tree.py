"""
Phase 8b: Revision and audit of the Phase 8 Neighbor-Joining analysis.

This script does NOT modify any Phase 8 output. It:
  1. Validates all inputs (alphabet, alignment structure, agreement with the
     curated FASTA, pairwise identities, the Phase 8 distance matrix).
  2. Recomputes the Phase 8 NJ tree and bootstrap with the same seed and
     confirms that the existing Newick file and the original (standard)
     bootstrap values are reproduced exactly.
  3. Audits the bootstrap: for every replicate and every relevant split,
     records whether the split is present and the sign of its internal
     branch length (positive / zero / negative).
  4. Draws a corrected zebrafish-rooted display tree. Biopython's
     root_with_outgroup() gives the ingroup basal branch the full original
     zebrafish branch length when the outgroup is attached to the base node;
     here both root branches are set explicitly to half of the original
     zebrafish branch, and all ten pairwise path lengths are checked against
     the unrooted tree.
  5. Writes new files only, after every check has passed:
       results/figures/cytochrome_c_nj_tree_revised.png
       results/tables/nj_bootstrap_support.csv
       results/tables/nj_bootstrap_replicates.csv
       reports/phase8_nj_tree_report.md

Definitions
  Standard (conventional) bootstrap support:
      % of all replicates whose NJ tree contains the split.
  Positive-branch-only support (supplementary sensitivity measure):
      % of ALL replicates whose NJ tree contains the split with an internal
      branch length > EPS. It does not replace conventional support.
  Branch classes (|length| compared with EPS = 1e-9):
      positive > EPS; zero within +/- EPS; negative < -EPS.
"""

import hashlib
import io
import math
import platform
import sys
import textwrap
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import Bio
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import AlignIO, Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

# ---------------------------------------------------------------------------
# Settings (must match scripts/08_build_nj_tree.py)
# ---------------------------------------------------------------------------
ALIGNMENT_FILE = Path("results/alignments/cytochrome_c_5species.aln")
FASTA_FILE = Path("data/processed/cytochrome_c_5species.fasta")
PAIRWISE_FILE = Path("results/tables/pairwise_identity.csv")
PHASE8_DISTANCE_FILE = Path("results/tables/nj_distance_matrix.csv")
PHASE8_TREE_FILE = Path("results/trees/cytochrome_c_5species_nj.nwk")

FIGURE_OUT = Path("results/figures/cytochrome_c_nj_tree_revised.png")
SUPPORT_OUT = Path("results/tables/nj_bootstrap_support.csv")
REPLICATES_OUT = Path("results/tables/nj_bootstrap_replicates.csv")
REPORT_OUT = Path("reports/phase8_nj_tree_report.md")
OUTPUTS = (FIGURE_OUT, SUPPORT_OUT, REPLICATES_OUT, REPORT_OUT)

OUTGROUP = "zebrafish"
N_BOOTSTRAP = 1000
RANDOM_SEED = 20261130
GAP = "-"
EPS = 1e-9
PATH_TOLERANCE = 1e-9
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
FLAGGED_SYMBOLS = {
    "X": "ambiguous residue",
    "B": "ambiguous D/N",
    "Z": "ambiguous E/Q",
    "J": "ambiguous I/L",
    "U": "selenocysteine",
    "O": "pyrrolysine",
    "*": "stop symbol",
    ".": "non-standard gap/placeholder",
    "?": "unknown",
}

validation_log = []   # (check, result) pairs for the report


class ValidationError(Exception):
    pass


def check(condition, name, detail=""):
    """Record a validation result; stop on failure."""
    validation_log.append((name, "PASS" if condition else "FAIL", detail))
    status = "PASS" if condition else "FAIL"
    print(f"  [{status}] {name}" + (f" - {detail}" if detail else ""))
    if not condition:
        raise ValidationError(f"{name}: {detail}")


# ---------------------------------------------------------------------------
# Distance and tree helpers (identical in method to Phase 8)
# ---------------------------------------------------------------------------
def compare_pair(seq1, seq2):
    identical = compared = 0
    for a, b in zip(seq1, seq2):
        if a == GAP or b == GAP:
            continue
        compared += 1
        identical += a == b
    return identical, compared


def p_distance(identical, compared):
    if compared == 0:
        raise ValueError("No comparable positions for a sequence pair.")
    return 1.0 - identical / compared


def poisson_distance(p):
    if p >= 1.0:
        raise ValueError(f"Poisson correction undefined for p = {p}.")
    return -math.log(1.0 - p) + 0.0


def build_distance_matrix(names, sequences):
    dm = DistanceMatrix(list(names))
    for a, b in combinations(names, 2):
        identical, compared = compare_pair(sequences[a], sequences[b])
        dm[a, b] = poisson_distance(p_distance(identical, compared))
    return dm


def split_key(clade_taxa, all_taxa, reference=OUTGROUP):
    side = frozenset(clade_taxa)
    if reference in side:
        side = frozenset(all_taxa) - side
    return side


def internal_edges(tree, all_taxa):
    """{split: branch length} for every non-trivial internal edge."""
    edges = {}
    n = len(all_taxa)
    for clade in tree.find_clades():
        if clade is tree.root or clade.is_terminal():
            continue
        key = split_key([t.name for t in clade.get_terminals()], all_taxa)
        if 2 <= len(key) <= n - 2:
            edges[key] = clade.branch_length
    return edges


def classify(length):
    if length is None:
        return "absent"
    if length > EPS:
        return "positive"
    if length < -EPS:
        return "negative"
    return "zero"


def fmt_split(key, all_taxa):
    rest = frozenset(all_taxa) - key
    return "{" + ", ".join(sorted(key)) + "} | {" + ", ".join(sorted(rest)) + "}"


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Display tree and figure (no bootstrap or distance calculation here)
# ---------------------------------------------------------------------------
FIGURE_TITLE = ("Neighbor-Joining tree of cytochrome c across five "
                "vertebrate species")
CAPTION_WRAP = 135      # characters per caption line at 7.5 pt on 8.5 in


def support_from_newick(newick_text, names):
    """{split: support %} read from the internal labels of a Newick tree."""
    tree = Phylo.read(io.StringIO(newick_text), "newick")
    support = {}
    for clade in tree.find_clades():
        if clade is tree.root or clade.is_terminal():
            continue
        key = split_key([t.name for t in clade.get_terminals()], names)
        support[key] = clade.confidence
    return support


def build_display_tree(newick_text, names, support, reference_edges):
    """Zebrafish-rooted display tree with both root branches = z / 2.

    Every tip-to-tip path, split, internal branch length and support value
    is checked against the unrooted tree; any failure stops the run.
    """
    unrooted = Phylo.read(io.StringIO(newick_text), "newick")
    display = Phylo.read(io.StringIO(newick_text), "newick")
    outgroup_clade = next(display.find_clades(name=OUTGROUP))
    z = outgroup_clade.branch_length
    half = z / 2.0
    display.root_with_outgroup(outgroup_clade, outgroup_branch_length=half)
    ingroup = [c for c in display.root.clades if c is not outgroup_clade]
    check(len(display.root.clades) == 2 and len(ingroup) == 1,
          "Display root is bifurcating (zebrafish | ingroup)")
    uncorrected_ingroup_bl = ingroup[0].branch_length
    ingroup[0].branch_length = z - half
    display.rooted = True

    check(abs(outgroup_clade.branch_length + ingroup[0].branch_length - z)
          <= PATH_TOLERANCE,
          "Root halves sum to the original zebrafish branch",
          f"{outgroup_clade.branch_length:.6f} + "
          f"{ingroup[0].branch_length:.6f} = {z:.6f} "
          f"(Biopython had set ingroup to {uncorrected_ingroup_bl:.6f})")

    worst = max(abs(unrooted.distance(a, b) - display.distance(a, b))
                for a, b in combinations(names, 2))
    check(worst <= PATH_TOLERANCE,
          "All 10 tip-to-tip path lengths in display tree equal unrooted tree",
          f"max |difference| = {worst:.2e}")

    display_edges = internal_edges(display, names)
    check(set(display_edges) == set(reference_edges),
          "Display tree has the same non-trivial splits as the NJ tree")
    check(all(abs(display_edges[k] - reference_edges[k]) <= PATH_TOLERANCE
              for k in reference_edges),
          "Internal branch lengths unchanged in display tree")

    # Support assigned by split (edge), not by node object
    for clade in display.find_clades():
        if clade.is_terminal():
            continue
        clade.confidence = None
        if clade is display.root:
            continue
        key = split_key([t.name for t in clade.get_terminals()], names)
        clade.confidence = support.get(key)
    display_support = {
        split_key([t.name for t in c.get_terminals()], names): c.confidence
        for c in display.find_clades()
        if c is not display.root and not c.is_terminal()
        and c.confidence is not None}
    check(display_support == support,
          "Support values on display tree match the Newick file")
    display.ladderize(reverse=True)
    return display, z, half, uncorrected_ingroup_bl, worst


def species_labels_from_fasta(records):
    labels = {}
    for record in records:
        parts = [p.strip() for p in record.description.split("|")]
        common = parts[0].split(maxsplit=1)[1] if " " in parts[0] else record.id
        latin = parts[1] if len(parts) > 1 else ""
        labels[record.id] = (common, latin)
    return labels


def format_sensitivity(entries):
    """entries: iterable of (split label, positive-branch %, conventional %)."""
    return "; ".join(f"{label}: {pos:.1f}% (conventional {std:.1f}%)"
                     for label, pos, std in entries)


def render_figure(display, species_labels, sensitivity_text):
    """Render the display tree to PNG bytes (300 dpi)."""
    def label_func(clade):
        if not clade.is_terminal():
            return None
        common, latin = species_labels.get(clade.name, (clade.name, ""))
        latin_tex = latin.replace(" ", r"\ ")
        return f"  {common} ($\\it{{{latin_tex}}}$)" if latin else f"  {common}"

    def branch_label_func(clade):
        if clade.is_terminal() or clade.confidence is None:
            return None
        return f"{clade.confidence:.0f}%"

    paragraphs = [
        "Rooted on zebrafish as an assumed outgroup (from known vertebrate "
        "relationships); the NJ tree itself is unrooted. The root is placed at "
        "the midpoint of the zebrafish branch; its position along that branch "
        "is arbitrary.",
        f"Branch values: conventional bootstrap support (%) from "
        f"{N_BOOTSTRAP:,} alignment-column replicates (seed {RANDOM_SEED}). "
        f"Supplementary sensitivity measure (replicates with a positive "
        f"internal branch, of all {N_BOOTSTRAP:,}): {sensitivity_text}.",
        "Human and chimpanzee cytochrome c sequences are identical; their 100% "
        "support is therefore expected and is not independent evidence of the "
        "grouping.",
    ]
    caption = "\n".join(textwrap.fill(p, CAPTION_WRAP) for p in paragraphs)

    with plt.rc_context({"font.family": "sans-serif", "font.size": 10,
                         "axes.titlesize": 12, "axes.labelsize": 10.5}):
        # Fixed layout (no bbox_inches="tight"), so the title stays centred
        # on the page and the caption stays inside the figure width.
        fig = plt.figure(figsize=(8.5, 5.9))
        ax = fig.add_axes((0.05, 0.33, 0.90, 0.57))
        Phylo.draw(display, axes=ax, do_show=False, label_func=label_func,
                   branch_labels=branch_label_func, show_confidence=False)
        for text in ax.texts:
            if text.get_text().endswith("%"):
                text.set_fontsize(9)
                text.set_color("#0072B2")
        ax.set_title("")
        fig.suptitle(FIGURE_TITLE, x=0.5, y=0.965, ha="center", fontsize=12)
        ax.set_xlabel("Poisson-corrected distance (substitutions per site)")
        ax.set_ylabel("")
        ax.set_yticks([])
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        x_max = max(display.depths().values())
        ax.set_xlim(-0.003, x_max * 1.75)
        fig.text(0.05, 0.025, caption, fontsize=7.5, color="0.3",
                 ha="left", va="bottom", linespacing=1.45)
        png = io.BytesIO()
        fig.savefig(png, format="png", dpi=300)
        plt.close(fig)
    return png.getvalue()


# ---------------------------------------------------------------------------
# Main analysis (everything is held in memory until all checks pass)
# ---------------------------------------------------------------------------
def main():
    print("=" * 68)
    print("PHASE 8b: NJ TREE REVISION AND BOOTSTRAP AUDIT")
    print("=" * 68)

    versions = {
        "Python": sys.version.split()[0],
        "Biopython": Bio.__version__,
        "NumPy": np.__version__,
        "pandas": pd.__version__,
        "matplotlib": matplotlib.__version__,
        "Platform": platform.platform(),
    }
    for k, v in versions.items():
        print(f"  {k}: {v}")

    print("\nValidation")

    # --- Output safety -----------------------------------------------------
    existing = [str(p) for p in OUTPUTS if p.exists()]
    check(not existing, "No output file already exists (no overwriting)",
          ", ".join(existing) if existing else "all 4 output paths are new")
    for folder in dict.fromkeys(p.parent for p in OUTPUTS):
        check(folder.is_dir(), f"Output folder exists: {folder}")

    # --- Alignment structure ----------------------------------------------
    alignment = AlignIO.read(ALIGNMENT_FILE, "clustal")
    names = [r.id for r in alignment]
    sequences = {r.id: str(r.seq) for r in alignment}
    length = alignment.get_alignment_length()

    check(len(names) == len(set(names)), "Sequence IDs are unique",
          ", ".join(names))
    check(len(names) == 5, "Five sequences present", str(len(names)))
    check(OUTGROUP in names, "Outgroup present", OUTGROUP)
    check(all(len(s) == length for s in sequences.values()),
          "All aligned sequences have equal length", f"{length} columns")

    # --- Alphabet ----------------------------------------------------------
    problems = []
    for name, seq in sequences.items():
        for pos, ch in enumerate(seq, start=1):
            if ch == GAP or ch in STANDARD_AA:
                continue
            if ch in FLAGGED_SYMBOLS:
                reason = FLAGGED_SYMBOLS[ch]
            elif ch.islower():
                reason = "lowercase residue"
            else:
                reason = "unrecognised symbol"
            problems.append(f"{name} pos {pos} '{ch}' ({reason})")
    check(not problems,
          "Only the 20 standard amino acids and '-' present "
          "(no X/B/Z/J/U/O, '*', '.', '?', lowercase)",
          "; ".join(problems) if problems else "none found")

    gap_cells = [(n, i + 1) for n, s in sequences.items()
                 for i, ch in enumerate(s) if ch == GAP]
    gap_detail = ", ".join(f"{n} pos {i}" for n, i in gap_cells) or "none"

    # --- Alignment matches curated FASTA ----------------------------------
    fasta = {r.id: r for r in SeqIO.parse(FASTA_FILE, "fasta")}
    check(set(fasta) == set(names), "FASTA and alignment contain the same IDs")
    mismatched = [n for n in names
                  if sequences[n].replace(GAP, "") != str(fasta[n].seq)]
    check(not mismatched,
          "Ungapped aligned sequences equal curated FASTA sequences",
          ", ".join(mismatched) if mismatched else "5/5 identical")

    # --- Pairwise identities + Phase 8 distance matrix ---------------------
    rows = []
    for a, b in combinations(names, 2):
        identical, compared = compare_pair(sequences[a], sequences[b])
        p = p_distance(identical, compared)
        rows.append({
            "pair": frozenset((a, b)), "species_1": a, "species_2": b,
            "identical": identical, "compared": compared,
            "pct": round(identical / compared * 100, 2),
            "p": p, "d": poisson_distance(p),
        })

    pairwise = {frozenset((r.species_1, r.species_2)): r
                for r in pd.read_csv(PAIRWISE_FILE).itertuples()}
    bad = [f"{r['species_1']}-{r['species_2']}" for r in rows
           if r["pair"] not in pairwise
           or pairwise[r["pair"]].identical_positions != r["identical"]
           or pairwise[r["pair"]].compared_positions != r["compared"]
           or abs(pairwise[r["pair"]].percent_identity - r["pct"]) > 1e-6]
    check(not bad and len(pairwise) == len(rows),
          "Pairwise identities reproduce pairwise_identity.csv",
          ", ".join(bad) if bad else "10/10 pairs exact")

    phase8_dm = {frozenset((r.species_1, r.species_2)): r
                 for r in pd.read_csv(PHASE8_DISTANCE_FILE).itertuples()}
    bad = [f"{r['species_1']}-{r['species_2']}" for r in rows
           if r["pair"] not in phase8_dm
           or abs(phase8_dm[r["pair"]].p_distance - round(r["p"], 6)) > 1e-12
           or abs(phase8_dm[r["pair"]].poisson_distance - round(r["d"], 6)) > 1e-12]
    check(not bad and len(phase8_dm) == len(rows),
          "p and Poisson distances reproduce nj_distance_matrix.csv",
          ", ".join(bad) if bad else "10/10 pairs exact (6 d.p.)")

    # --- Primary NJ tree ---------------------------------------------------
    constructor = DistanceTreeConstructor()
    primary_tree = constructor.nj(build_distance_matrix(names, sequences))
    primary_edges = internal_edges(primary_tree, names)
    primary_branch_lengths = []
    for clade in primary_tree.find_clades():
        if clade is primary_tree.root:
            continue
        label = (clade.name if clade.is_terminal() else
                 fmt_split(split_key([t.name for t in clade.get_terminals()],
                                     names), names))
        primary_branch_lengths.append((label, clade.branch_length))

    # --- Bootstrap with audit ---------------------------------------------
    rng = np.random.default_rng(RANDOM_SEED)
    replicate_edges = []
    min_abs_positive = math.inf
    for _ in range(N_BOOTSTRAP):
        columns = rng.integers(0, length, size=length)
        replicate = {n: "".join(sequences[n][c] for c in columns)
                     for n in names}
        edges = internal_edges(
            constructor.nj(build_distance_matrix(names, replicate)), names)
        replicate_edges.append(edges)
        for bl in edges.values():
            if bl > EPS:
                min_abs_positive = min(min_abs_positive, bl)

    relevant = list(primary_edges)
    for edges in replicate_edges:
        for key in edges:
            if key not in relevant:
                relevant.append(key)

    summary = {}
    replicate_rows = []
    for key in relevant:
        counts = {"positive": 0, "zero": 0, "negative": 0, "absent": 0}
        for i, edges in enumerate(replicate_edges, start=1):
            bl = edges.get(key)
            cls = classify(bl)
            counts[cls] += 1
            replicate_rows.append({
                "replicate": i,
                "split": "{" + ", ".join(sorted(key)) + "}",
                "complement": "{" + ", ".join(sorted(set(names) - key)) + "}",
                "in_primary_tree": key in primary_edges,
                "present_in_replicate": bl is not None,
                "internal_branch_length": "" if bl is None else f"{bl:.12g}",
                "branch_class": cls,
                "counts_toward_standard_support": bl is not None,
                "counts_toward_positive_branch_support": cls == "positive",
            })
        present = counts["positive"] + counts["zero"] + counts["negative"]
        summary[key] = {
            "split": "{" + ", ".join(sorted(key)) + "}",
            "complement": "{" + ", ".join(sorted(set(names) - key)) + "}",
            "in_primary_tree": key in primary_edges,
            "primary_internal_branch_length": (
                f"{primary_edges[key]:.9f}" if key in primary_edges else ""),
            "replicates_total": N_BOOTSTRAP,
            "replicates_present": present,
            "replicates_positive_branch": counts["positive"],
            "replicates_zero_branch": counts["zero"],
            "replicates_negative_branch": counts["negative"],
            "replicates_absent": counts["absent"],
            "standard_support_pct": round(100 * present / N_BOOTSTRAP, 1),
            "positive_branch_support_pct": round(
                100 * counts["positive"] / N_BOOTSTRAP, 1),
        }

    total_internal = sum(len(e) for e in replicate_edges)
    n_zero_edges = sum(classify(bl) == "zero"
                       for e in replicate_edges for bl in e.values())
    n_negative_edges = sum(classify(bl) == "negative"
                           for e in replicate_edges for bl in e.values())
    check(all(len(e) == 2 for e in replicate_edges),
          "Every replicate tree has exactly 2 non-trivial internal edges",
          f"{total_internal} edges in {N_BOOTSTRAP} replicates")

    # --- Reproduce Phase 8 Newick and standard support exactly -------------
    export_tree = constructor.nj(build_distance_matrix(names, sequences))
    export_tree.rooted = False
    path = export_tree.get_path(OUTGROUP)
    parent = path[-2] if len(path) > 1 else export_tree.root
    if parent is not export_tree.root:
        export_tree.root_with_outgroup(parent)
    export_tree.rooted = False
    for clade in export_tree.find_clades():
        if clade.is_terminal():
            continue
        clade.name = None
        clade.confidence = None
        if clade is export_tree.root:
            continue
        key = split_key([t.name for t in clade.get_terminals()], names)
        if key in summary and key in primary_edges:
            clade.confidence = summary[key]["standard_support_pct"]
    buffer = io.StringIO()
    Phylo.write(export_tree, buffer, "newick", format_confidence="%.1f")
    newick_text = PHASE8_TREE_FILE.read_text()
    check(buffer.getvalue().strip() == newick_text.strip(),
          "Recomputed tree reproduces the Phase 8 Newick file exactly",
          "topology, branch lengths and support identical")

    original_support = support_from_newick(newick_text, names)
    reproduced = all(
        key in summary
        and round(original_support[key] * N_BOOTSTRAP / 100)
        == summary[key]["replicates_present"]
        for key in original_support)
    check(reproduced and set(original_support) == set(primary_edges),
          "Original standard bootstrap values reproduce exactly",
          "; ".join(f"{fmt_split(k, names)} = {v:.1f}%"
                    for k, v in original_support.items()))

    # --- Corrected display rooting ------------------------------------------
    display, z, half, uncorrected_ingroup_bl, worst = build_display_tree(
        newick_text, names, original_support, primary_edges)

    print("\nAll validation checks passed. Preparing outputs in memory.")

    # --- Figure (rendered to memory) ---------------------------------------
    species_labels = species_labels_from_fasta(fasta.values())
    hcm = [k for k in primary_edges if len(k) == 3]
    hc = [k for k in primary_edges if len(k) == 2]
    sens_text = format_sensitivity(
        ("{" + ", ".join(sorted(k)) + "}",
         summary[k]["positive_branch_support_pct"],
         summary[k]["standard_support_pct"])
        for k in hc + hcm)
    png_bytes = render_figure(display, species_labels, sens_text)

    # --- Tables (in memory) -------------------------------------------------
    support_df = pd.DataFrame(list(summary.values()))
    replicates_df = pd.DataFrame(replicate_rows)
    support_csv = support_df.to_csv(index=False, lineterminator="\n")
    replicates_csv = replicates_df.to_csv(index=False, lineterminator="\n")

    # --- Report (in memory) -------------------------------------------------
    k72 = hcm[0]
    s72 = summary[k72]
    diff = s72["standard_support_pct"] - s72["positive_branch_support_pct"]
    if s72["replicates_zero_branch"] == 0 and s72["replicates_negative_branch"] == 0:
        sensitivity_sentence = (
            "Every replicate that recovered this split did so with a positive "
            "internal branch, so the positive-branch-only value equals the "
            "conventional value and the concern raised in the audit does not "
            "change this result.")
    else:
        sensitivity_sentence = (
            f"{s72['replicates_zero_branch']} replicate(s) recovered this split "
            f"with a zero-length and {s72['replicates_negative_branch']} with a "
            "negative internal branch, i.e. without positive resolution; "
            f"excluding them lowers support by {diff:.1f} percentage points.")

    def md_table(header, body):
        def cell(value):
            # Escape literal pipes so they do not split Markdown table cells
            return str(value).replace("|", "\\|")
        out = ["| " + " | ".join(cell(h) for h in header) + " |",
               "|" + "---|" * len(header)]
        out += ["| " + " | ".join(cell(c) for c in row) + " |" for row in body]
        return "\n".join(out)

    inputs = [ALIGNMENT_FILE, FASTA_FILE, PAIRWISE_FILE,
              PHASE8_DISTANCE_FILE, PHASE8_TREE_FILE]
    lookup = {r["pair"]: r for r in rows}
    matrix_rows = []
    for a in names:
        cells = [a]
        for b in names:
            if a == b:
                cells.append("–")
            else:
                r = lookup[frozenset((a, b))]
                cells.append(f"{r['p']:.4f} / {r['d']:.4f}")
        matrix_rows.append(cells)

    report = f"""# Phase 8: Neighbor-Joining Phylogenetic Analysis — Report

Generated by `scripts/08b_revise_nj_tree.py` on {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}.
This report accompanies the Phase 8 outputs and the Phase 8b revision. No
Phase 8 output was modified.

## 1. Software

{md_table(["Component", "Version"], versions.items())}

Bootstrap resampling uses `numpy.random.default_rng({RANDOM_SEED})`. NumPy
does not guarantee identical random streams across major versions, so exact
reproduction of replicate trees requires the NumPy version above.

## 2. Inputs (SHA-256)

{md_table(["File", "SHA-256"], [(f"`{p.as_posix()}`", f"`{sha256(p)}`") for p in inputs])}

## 3. Validation

{md_table(["Check", "Result", "Detail"], validation_log)}

Gap cells in the alignment: {gap_detail}.

## 4. Methods

- **Alignment:** Clustal Omega 1.2.2, {len(names)} sequences, {length} columns.
- **Distance:** pairwise p-distance with pairwise gap deletion (a column is
  skipped for a pair if either sequence has a gap), Poisson-corrected as
  d = −ln(1 − p). Assumes equal rates across sites and equal substitution
  probabilities among amino acids.
- **Tree:** Neighbor-Joining (Saitou & Nei 1987), Biopython
  `DistanceTreeConstructor.nj`.
- **Bootstrap:** {N_BOOTSTRAP:,} replicates; each resamples {length} alignment
  columns with replacement and repeats the full distance + NJ procedure.
- **Rooting:** see Section 6.

## 5. Distance matrix (p-distance / Poisson distance)

{md_table([""] + names, matrix_rows)}

## 6. Tree and rooting

The Newick file `{PHASE8_TREE_FILE.as_posix()}` contains the **unrooted** NJ
tree, written in the standard trifurcating-base form. Plain Newick has no
field to mark a tree as unrooted, so this is stated here.

```
{newick_text.strip()}
```

Zebrafish rooting in the figures is a **display choice informed by external
knowledge of vertebrate relationships** (ray-finned fish as outgroup to
tetrapods); it is not inferred from these data. In the revised figure the root
sits at the midpoint of the zebrafish branch
({half:.6f} + {z - half:.6f} = {z:.6f}); its position along that branch is
arbitrary.

**Correction to the original figure** (`results/figures/cytochrome_c_nj_tree.png`):
Biopython's `root_with_outgroup` set the ingroup basal branch to
{uncorrected_ingroup_bl:.6f} instead of {z - half:.6f}, so every path between
zebrafish and another species was drawn {uncorrected_ingroup_bl - (z - half):.6f}
too long. Topology and support values were not affected. The revised figure
`{FIGURE_OUT.as_posix()}` corrects this; all ten tip-to-tip path lengths
were verified against the unrooted tree (max difference {worst:.1e}).

Branch lengths (unrooted tree):

{md_table(["Branch", "Length"], [(lbl, f"{bl:.6f}") for lbl, bl in primary_branch_lengths])}

No negative branch lengths occur in the primary tree. Human and chimpanzee
have zero-length terminal branches because their sequences are identical.

## 7. Bootstrap support

**Conventional support** = replicates containing the split ÷ {N_BOOTSTRAP:,}.
**Positive-branch-only support** = replicates containing the split with an
internal branch > {EPS:g} ÷ all {N_BOOTSTRAP:,} replicates. This is a
*supplementary sensitivity measure*; it does not replace conventional
bootstrap support, which remains the reported value.

{md_table(["Split", "In NJ tree", "Present", "Positive", "Zero", "Negative", "Conventional %", "Positive-branch-only %"],
          [(f"{s['split']} | {s['complement']}", "yes" if s["in_primary_tree"] else "no",
            s["replicates_present"], s["replicates_positive_branch"],
            s["replicates_zero_branch"], s["replicates_negative_branch"],
            f"{s['standard_support_pct']:.1f}", f"{s['positive_branch_support_pct']:.1f}")
           for s in summary.values()])}

Across all replicates: {total_internal} non-trivial internal edges, of which
{n_zero_edges} zero-length and {n_negative_edges} negative-length. Smallest
positive internal branch observed: {min_abs_positive:.6f} (tolerance
{EPS:g}).

Per-replicate classifications: `{REPLICATES_OUT.as_posix()}`
(one row per replicate × relevant split).

## 8. Interpretation

- **{{human, chimpanzee}} (conventional {summary[hc[0]]['standard_support_pct']:.1f}%):**
  the two sequences are identical, so this support is expected and is not
  independent evidence of the grouping.
- **{fmt_split(k72, names)} (conventional {s72['standard_support_pct']:.1f}%;
  positive-branch-only {s72['positive_branch_support_pct']:.1f}%):**
  {sensitivity_sentence} The alternative grouping
  {{chicken, chimpanzee, human}} | {{mouse, zebrafish}} appears in
  {next((s['standard_support_pct'] for k, s in summary.items() if k == frozenset({'chicken', 'chimpanzee', 'human'})), 0.0):.1f}% of replicates.
  Values such as 70% and 95% are often used as rough guides, but they are not
  absolute cut-offs; here the split is recovered in most, but far from all,
  replicates, and the result should be described as moderately supported and
  exploratory.
- **Gene tree vs species tree:** When the unrooted NJ tree is displayed with
  zebrafish as an externally selected outgroup, the resulting arrangement places
  the human–chimpanzee pair with mouse, followed by chicken. This arrangement is
  broadly consistent with accepted vertebrate relationships, but the rooting is
  informed by external knowledge rather than inferred from these sequence data.
  Five sequences with only 19 variable alignment positions cannot independently
  establish species relationships; the data directly support only the unrooted
  splits reported above.
- **Primate-associated split:** The unrooted tree contains an edge separating
  the human–chimpanzee pair from the other three taxa, with a branch length of
  approximately {primary_edges[hc[0]]:.3f} substitutions per site. This is a model-based distance
  estimate for that edge. It cannot be interpreted as evidence of accelerated
  primate evolution because branch length reflects both evolutionary rate and
  time, and no relative-rate test or time calibration was performed.
- **Bootstrap scope:** bootstrap measures stability under column resampling,
  not the probability that a split is correct; it assumes independent sites
  and does not detect model misspecification. NJ ties are broken by taxon
  order in Biopython; this matters mainly for the identical human/chimpanzee
  pair.

## 9. Outputs

Phase 8 (unchanged): `scripts/08_build_nj_tree.py`,
`{PHASE8_DISTANCE_FILE.as_posix()}`, `{PHASE8_TREE_FILE.as_posix()}`,
`results/figures/cytochrome_c_nj_tree.png` (contains the root-branch drawing
error described in Section 6).

Phase 8b (new):
{chr(10).join(f"- `{p.as_posix()}`" for p in OUTPUTS)}
"""

    # --- Write all outputs (only reached if every check passed) ------------
    existing = [str(p) for p in OUTPUTS if p.exists()]
    if existing:
        raise ValidationError("Output appeared during run: " + ", ".join(existing))
    FIGURE_OUT.write_bytes(png_bytes)
    SUPPORT_OUT.write_text(support_csv, encoding="utf-8")
    REPLICATES_OUT.write_text(replicates_csv, encoding="utf-8")
    REPORT_OUT.write_text(report, encoding="utf-8")

    # --- Console summary ----------------------------------------------------
    print("\nBootstrap support (conventional | positive-branch-only):")
    for s in summary.values():
        flag = "  [NJ tree]" if s["in_primary_tree"] else ""
        print(f"  {s['split']:<32} {s['standard_support_pct']:>5.1f}% | "
              f"{s['positive_branch_support_pct']:>5.1f}%   "
              f"(present {s['replicates_present']}, +{s['replicates_positive_branch']}, "
              f"0:{s['replicates_zero_branch']}, -:{s['replicates_negative_branch']}){flag}")
    print(f"\nInternal edges across replicates: {total_internal}; "
          f"zero-length {n_zero_edges}; negative {n_negative_edges}; "
          f"smallest positive {min_abs_positive:.6f}")
    print("\nOutputs written:")
    for p in OUTPUTS:
        print(f"  - {p}")


if __name__ == "__main__":
    try:
        main()
    except ValidationError as exc:
        print(f"\nSTOPPED: validation failed - {exc}")
        print("No output files were written.")
        sys.exit(1)
