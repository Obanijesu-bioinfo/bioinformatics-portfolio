# Comparative Sequence Analysis of Cytochrome c Across Selected Vertebrate Species: Sequence Conservation and Evolutionary Relationships

**Author:** Adeyemi Obanijesu
**Contact:** adeyemidave6@gmail.com
**Project type:** Independent computational research case study using public NCBI RefSeq protein records
**Status:** Analysis complete (exploratory)

![Python](https://img.shields.io/badge/Python-3.15-blue) ![Biopython](https://img.shields.io/badge/Biopython-1.88-green) ![Code licence: MIT](https://img.shields.io/badge/code%20licence-MIT-lightgrey)

**Contents:** [Overview](#1-research-overview) · [Research question](#2-research-question-and-objectives) · [Background](#3-biological-background-and-rationale) · [Dataset](#4-dataset-and-sequence-accessions) · [Sequence curation](#5-species-selection-and-sequence-curation) · [Zebrafish gene selection](#zebrafish-gene-selection-cycsa-vs-cycsb) · [Workflow](#6-computational-workflow) · [Tools](#7-tools-and-software-versions) · [Alignment](#8-multiple-sequence-alignment) · [Conservation](#9-conservation-analysis) · [Pairwise identity](#10-pairwise-sequence-identity) · [Phylogenetic analysis](#11-phylogenetic-analysis) · [Bootstrap](#12-bootstrap-analysis) · [Key findings](#13-key-findings) · [Interpretation](#14-scientific-interpretation) · [Limitations](#15-limitations-and-caveats) · [Correction history](#correction-and-audit-history) · [Reproducibility](#16-reproducibility) · [Project structure](#17-project-structure) · [Licences](#18-licences-and-data-use) · [References](#19-references) · [How to cite](#how-to-cite-this-project)

---

## 1. Research overview

This project compares the mitochondrial protein cytochrome c across five vertebrate
species (human, chimpanzee, mouse, chicken and zebrafish) using publicly available
protein sequences from the NCBI Reference Sequence (RefSeq) database [1]. No
sequences were generated experimentally; all work is computational.

The workflow retrieves and audits candidate records, builds a curated five-species
dataset, aligns it with Clustal Omega [2], quantifies per-position conservation and
pairwise identity, and constructs an exploratory Neighbor-Joining (NJ) gene tree [3]
with bootstrap resampling [4] to assess the stability of its groupings.

Every reported number can be traced to a file in this project folder, and the
project includes a documented correction and audit history.

## 2. Research question and objectives

**Research question:** How conserved is cytochrome c across five selected
vertebrates, and what relationships does a distance-based gene tree of this
protein suggest?

**Objectives**

1. Retrieve, audit and curate one cytochrome c RefSeq protein per species.
2. Produce a multiple sequence alignment and quantify per-position conservation.
3. Calculate pairwise sequence identity for all species pairs.
4. Construct a Poisson-corrected Neighbor-Joining tree and assess its stability with bootstrap resampling.
5. Interpret the results cautiously and document limitations.

## 3. Biological background and rationale

Cytochrome c is a small haem protein that is essential for mitochondrial electron
transport and also has a central role in the intrinsic pathway of apoptosis [5]. Its
haem group is covalently attached through thioether bonds to the cysteines of a CXXCH
motif [6]. Comparative analyses of cytochrome c sequences across many species identify
a small set of highly conserved "key residues", including Cys14, Cys17, His18 and
Met80, that contribute to the protein's structure, function and stability [7].

Cytochrome c has a long history in molecular evolution and was used in one of the
earliest distance-based phylogenetic studies [8]. Earlier studies have reported a
short period of rapid evolution of the functional cytochrome c gene in primates [9]
and increased non-synonymous substitution rates in anthropoid-primate
electron-transport-chain genes, including cytochrome c [10]. These findings are
background from the published literature; **this project does not test or measure
evolutionary rates.**

Because cytochrome c is short, highly conserved and well characterised, it is a
suitable small-scale case study for sequence comparison. The same high conservation
limits how much phylogenetic resolution it can provide (see Limitations).

## 4. Dataset and sequence accessions

All sequences are NCBI RefSeq protein records retrieved on **30 November 2026**
through NCBI Entrez using Biopython [11]. The complete GenBank records used in the
analysis are archived in `data/raw/candidate_records/genbank/`.

| Species | Common name | RefSeq protein | Gene | RefSeq status | Length (aa) |
|---|---|---|---|---|---|
| *Homo sapiens* | Human | [NP_061820.1](https://www.ncbi.nlm.nih.gov/protein/NP_061820.1) | CYCS | Reviewed | 105 |
| *Pan troglodytes* | Chimpanzee | [NP_001065289.1](https://www.ncbi.nlm.nih.gov/protein/NP_001065289.1) | CYCS | Provisional | 105 |
| *Mus musculus* | Mouse | [NP_031834.1](https://www.ncbi.nlm.nih.gov/protein/NP_031834.1) | Cycs (somatic) | Validated | 105 |
| *Gallus gallus* | Chicken | [NP_001072946.1](https://www.ncbi.nlm.nih.gov/protein/NP_001072946.1) | CYCS | Validated | 105 |
| *Danio rerio* | Zebrafish | [NP_001002068.1](https://www.ncbi.nlm.nih.gov/protein/NP_001002068.1) | cycsb | Provisional | 104 |

## 5. Species selection and sequence curation

Eight candidate RefSeq records were downloaded (`scripts/03`) and audited
(`scripts/04`) for gene and product annotation, database cross-references and an
SHA-256 checksum of each amino-acid sequence (`results/tables/candidate_sequence_audit.csv`).

| Decision | Reason |
|---|---|
| Chimpanzee: **NP_001065289.1** kept; **XP_009429932.1** excluded | XP_009429932.1 is a computationally predicted (MODEL) record from a different locus (LOC104002760, 110 aa). |
| Chicken: **NP_001072946.1** kept | Three chicken RefSeq records (NP_001072946.1, NP_001385227.1, NP_001385228.1) have identical sequences (same SHA-256); the first was used. |
| Mouse: somatic **Cycs** | The somatic form was used for comparison with human somatic CYCS. |
| Human and chimpanzee | Their sequences are identical (same SHA-256); both were retained to represent the two species. |

`scripts/05` verifies each accession and organism name before writing the curated
dataset (`data/processed/cytochrome_c_5species.fasta`); selection reasons are
recorded in `data/processed/sequence_selection.csv`.

### Zebrafish gene selection (cycsa vs cycsb)

Zebrafish has two cytochrome c genes, *cycsa* and *cycsb*. *cycsb* was selected
because NCBI lists it as the ortholog of human *CYCS*, and eight of ten methods in
the Alliance of Genome Resources support this relationship. It has a full-length
104-aa RefSeq protein (NP_001002068.1). *cycsa* has no NCBI RefSeq protein, and its
available Ensembl protein model is 75 aa. It was therefore excluded from the main
comparison. These conclusions are specific to the selected *cycsb* sequence.

| | *cycsb* (selected) | *cycsa* (not used) |
|---|---|---|
| NCBI Gene | [415158](https://www.ncbi.nlm.nih.gov/gene/415158) | [100034500](https://www.ncbi.nlm.nih.gov/gene/100034500) |
| ZFIN | [ZDB-GENE-040625-38](https://zfin.org/ZDB-GENE-040625-38) | [ZDB-GENE-060503-627](https://zfin.org/ZDB-GENE-060503-627) |
| NCBI RefSeq protein | NP_001002068.1 (104 aa) | None |
| Ensembl gene (protein model) | [ENSDARG00000044562](https://www.ensembl.org/Danio_rerio/Gene/Summary?g=ENSDARG00000044562) (104 aa) | [ENSDARG00000095636](https://www.ensembl.org/Danio_rerio/Gene/Summary?g=ENSDARG00000095636) (75 aa) |
| Listed by NCBI as ortholog of human CYCS ([ortholog table](https://www.ncbi.nlm.nih.gov/gene/54205/ortholog/)) | Yes | No |
| Alliance of Genome Resources orthology methods in agreement ([human CYCS page](https://www.alliancegenome.org/gene/HGNC:19986)) | 8 of 10 | 1 of 10 (ZFIN curation only) |

Ensembl Compara does not report a zebrafish ortholog of human CYCS (Ensembl gene
ENSG00000172115) in this comparison, for either *cycsa* or *cycsb*; in the Alliance
summary it is one of the two methods that do not support the *cycsb* relationship.
This disagreement between resources is noted rather than resolved here, and no
evolutionary explanation for the two zebrafish genes is proposed.
*All sources accessed 30 November 2026.*

## 6. Computational workflow

```
NCBI RefSeq ──► 01 retrieve human reference
            ──► 02 search RefSeq candidates per species (printed to console)
            ──► 03 download 8 candidates (FASTA + GenBank, manifest, error log)
            ──► 04 audit annotations and sequence checksums
            ──► 05 build curated 5-species FASTA
            ──► Clustal Omega alignment (command below)
            ──► 06 conservation + pairwise identity tables
            ──► 07 conservation figures
            ──► 08 distances, NJ tree, bootstrap, Newick
            ──► 08b validation, bootstrap audit, corrected tree figure, report
```

| Step | Script | Main outputs |
|---|---|---|
| 1 | `01_retrieve_human_cytochrome_c.py` | `data/raw/human_cytochrome_c.fasta` |
| 2 | `02_find_cytochrome_c_candidates.py` | Console listing only (no file saved) |
| 3 | `03_download_candidate_sequences.py` | `data/raw/candidate_records/` |
| 4 | `04_audit_candidate_sequences.py` | `results/tables/candidate_sequence_audit.csv` |
| 5 | `05_build_curated_dataset.py` | `data/processed/cytochrome_c_5species.fasta`, `sequence_selection.csv` |
| 6 | Clustal Omega (command line) | `results/alignments/cytochrome_c_5species.aln` |
| 7 | `06_analyse_alignment.py` | `alignment_conservation.csv`, `pairwise_identity.csv` |
| 8 | `07_visualise_conservation.py` | Two conservation figures |
| 9 | `08_build_nj_tree.py` | `nj_distance_matrix.csv`, `cytochrome_c_5species_nj.nwk`, original tree figure |
| 10 | `08b_revise_nj_tree.py` | Bootstrap audit tables, **final tree figure**, `reports/phase8_nj_tree_report.md` |

**Alignment command** (Clustal Omega default parameters, Clustal output format):

```bash
clustalo -i data/processed/cytochrome_c_5species.fasta \
         -o results/alignments/cytochrome_c_5species.aln \
         --outfmt=clu
```

Re-running this command with the Clustal Omega 1.2.2 Windows 64-bit build used in
this analysis reproduces `results/alignments/cytochrome_c_5species.aln`
byte-for-byte.

## 7. Tools and software versions

| Tool | Version | Use |
|---|---|---|
| Python | 3.15.2 | All scripts |
| Biopython [11] | 1.88 | NCBI Entrez access, sequence I/O, NJ tree construction |
| NumPy [12] | 2.5.5 | Bootstrap resampling (`default_rng`, seed 20261130) |
| pandas [13] | 3.1.1 | Tables |
| matplotlib [14] | 3.11.2 | Figures |
| Clustal Omega [2] | 1.2.2 (Windows 64-bit build) | Multiple sequence alignment |

All analyses were run on Windows 10 (64-bit).

**Clustal Omega provenance.** Version 1.2.2 was retained because it is the version
that generated, and reproduces, this project's alignment; it is the Windows 64-bit
build used here, not necessarily the newest Clustal Omega release overall. The
official clustal.org file (`clustal-omega-1.2.2-win64.zip`) was obtained from its
Internet Archive copy, because the clustal.org download was not available at the time:
`https://web.archive.org/web/20170704001253id_/http://clustal.org/omega/clustal-omega-1.2.2-win64.zip`

- Zip SHA-1: `a845e865f38ca8997e367ce03fdfb62906ebb48d` (matches the Internet Archive record of the clustal.org file)
- Zip SHA-256: `ad347f21b9445686d32f61a9aae12b280d16fccd01449fedfba8f2586ef8dd4a`
- `clustalo.exe` SHA-256: `2b5199d2a5e9e8df9ca3a2be7135e9743071e4bc0743bc85410063ead1b7cba1`

The executable and its DLLs are not included in this repository (see Licences).

## 8. Multiple sequence alignment

- 5 sequences, **105 alignment positions**.
- One gap only: zebrafish at the final position (105), because its protein is one residue shorter at the C-terminus.
- **Position numbering:** alignment positions include the initiator methionine and are therefore **one higher than the conventional cytochrome c residue numbering**. For example, alignment positions 15, 18, 19 and 81 correspond to Cys14, Cys17, His18 and Met80.

## 9. Conservation analysis

| Measure | Value |
|---|---|
| Fully conserved positions (same residue in all five sequences) | **86 / 105 (81.9%)** |
| Variable positions | **19 / 105 (18.1%)** |
| Variable positions that are parsimony-informative* | 10 |
| Positions containing a gap | 1 (position 105) |
| Longest run of fully conserved positions | Alignment positions 60–83 (24 positions) |

\*At least two different residues, each present in at least two sequences.

Variable alignment positions: 4, 10, 12, 13, 16, 23, 29, 34, 45, 47, 51, 55, 59,
84, 90, 93, 101, 104, 105.

All 15 "key residues" listed by Zaidi et al. [7] (Cys14, Cys17, His18, Gly29,
Pro30, Gly41, Asn52, Trp59, Tyr67, Leu68, Pro71, Pro76, Thr78, Met80 and Phe82;
alignment positions 15, 18, 19, 30, 31, 42, 53, 60, 68, 69, 72, 77, 79, 81 and 83)
are fully conserved in these five sequences. This is an observation about this
dataset; function was not tested.

![Per-position conservation](results/figures/cytochrome_c_conservation_by_position.png)
*Figure 1. Conservation status at each of the 105 alignment positions.*

![Rolling conservation](results/figures/cytochrome_c_rolling_conservation.png)
*Figure 2. Percentage of fully conserved positions in a trailing 10-position window (positions 1–9 use partial windows).*

## 10. Pairwise sequence identity

Identity = identical positions ÷ positions compared, excluding any position where
either sequence has a gap (`results/tables/pairwise_identity.csv`).

| | Human | Chimpanzee | Mouse | Chicken | Zebrafish |
|---|---|---|---|---|---|
| **Human** | – | 100.00 | 91.43 | 87.62 | 84.62 |
| **Chimpanzee** | 100.00 | – | 91.43 | 87.62 | 84.62 |
| **Mouse** | 91.43 | 91.43 | – | 92.38 | 91.35 |
| **Chicken** | 87.62 | 87.62 | 92.38 | – | 89.42 |
| **Zebrafish** | 84.62 | 84.62 | 91.35 | 89.42 | – |

Values are percent identity. Pairs involving zebrafish are compared over 104
positions; all other pairs over 105.

Observed pattern: the highest identity between different sequences is
human–chimpanzee (100%, identical sequences), followed by mouse–chicken (92.38%).
Mouse shares higher identity with chicken (92.38%) and with zebrafish (91.35%) than
human does (87.62% and 84.62%). These values describe sequence similarity only.

## 11. Phylogenetic analysis

**Distance:** pairwise p-distance (proportion of differing amino acids, with
pairwise gap deletion), Poisson-corrected as *d* = −ln(1 − *p*) [15].
**Tree method:** Neighbor-Joining [3], implemented with Biopython's
`DistanceTreeConstructor` [11]. NJ does not assume a constant rate of evolution
across lineages.

| Pair | p-distance | Poisson distance |
|---|---|---|
| Human–Chimpanzee | 0.0000 | 0.0000 |
| Human–Mouse | 0.0857 | 0.0896 |
| Human–Chicken | 0.1238 | 0.1322 |
| Human–Zebrafish | 0.1538 | 0.1671 |
| Mouse–Chicken | 0.0762 | 0.0792 |
| Mouse–Zebrafish | 0.0865 | 0.0905 |
| Chicken–Zebrafish | 0.1058 | 0.1118 |

(Chimpanzee values equal human values. Full table: `results/tables/nj_distance_matrix.csv`.)

**Unrooted NJ tree** (`results/trees/cytochrome_c_5species_nj.nwk`; bootstrap % as internal labels):

```
(((human:0,chimpanzee:0)100.0:0.077171699,mouse:0.01244046)72.4:0.016545527,zebrafish:0.06743244,chicken:0.044358966):0;
```

- The result is an **exploratory, unrooted, distance-based gene tree**. Apart from the identical human/chimpanzee pair, its only internal grouping separates {human, chimpanzee, mouse} from {chicken, zebrafish}.
- No negative branch lengths occurred. Human and chimpanzee have zero-length branches because their sequences are identical. Branch lengths are model-based distance estimates; they were not used to infer evolutionary rates.
- **Rooting is an assumed display choice.** For the figure, the tree is rooted on zebrafish based on established vertebrate relationships, not on anything inferred from these five sequences. The root is placed at the midpoint of the zebrafish branch; its position along that branch is arbitrary.

![Final NJ tree](results/figures/cytochrome_c_nj_tree_revised.png)
*Figure 3 (final figure). Neighbor-Joining tree of cytochrome c from Poisson-corrected distances, rooted on zebrafish for display. Branch values are conventional bootstrap support from 1,000 replicates.*

## 12. Bootstrap analysis

1,000 non-parametric bootstrap replicates [4] were generated by resampling the 105
alignment positions with replacement (NumPy `default_rng`, seed 20261130) and
repeating the full distance and NJ procedure for each replicate.

**Conventional support** is the percentage of all replicates whose tree contains a
grouping. As a supplementary sensitivity measure, **positive-branch-only support**
counts only replicates in which that grouping's internal branch is longer than zero,
divided by all 1,000 replicates. It does not replace conventional support.

| Grouping | Conventional | Positive-branch-only (sensitivity) | Zero-length | Negative |
|---|---|---|---|---|
| {human, chimpanzee} | 100.0% | 100.0% | 0 | 0 |
| {human, chimpanzee, mouse} \| {chicken, zebrafish} | **72.4%** | **72.3%** | 1 | 0 |
| *Alternative:* {human, chimpanzee, chicken} \| {mouse, zebrafish} | 26.2% | 26.2% | 0 | 0 |
| *Alternative:* {mouse, chicken} \| {human, chimpanzee, zebrafish} | 1.4% | 1.4% | 0 | 0 |

- **The 100% for human + chimpanzee is expected:** the two sequences are identical, so this is not independent evidence for the grouping.
- **72.4% is moderate support:** the grouping appears in most, but far from all, replicates; about a quarter support an alternative arrangement.
- **The positive-branch-only value differs by one replicate**, so zero-length branches do not materially affect the conventional value.
- **Bootstrap measures stability under resampling of alignment positions**; it is not the probability that a grouping is correct.

Replicate-level data: `results/tables/nj_bootstrap_replicates.csv`; summary:
`results/tables/nj_bootstrap_support.csv`.

## 13. Key findings

1. Cytochrome c is highly conserved across the five sequences: 86 of 105 alignment positions (81.9%) are identical in all five, including all 15 previously described key residues.
2. Pairwise identity ranges from 84.62% (human or chimpanzee vs zebrafish) to 100% (human vs chimpanzee, whose sequences are identical).
3. The exploratory, unrooted NJ gene tree separates {human, chimpanzee, mouse} from {chicken, zebrafish}, with moderate bootstrap support (72.4% conventional; 72.3% positive-branch-only).
4. When rooted on zebrafish for display, the tree's arrangement is consistent with accepted vertebrate relationships; these five sequences do not independently establish those relationships.

## 14. Scientific interpretation

- **Gene tree, not species tree.** This is a tree of one short, highly conserved protein. Agreement between its zebrafish-rooted display and accepted vertebrate relationships is weak evidence: the data support one unrooted grouping at 72.4%, and the rooting itself is assumed.
- **Branch lengths** are Poisson-corrected distance estimates under a simple model. They are not direct counts of observed amino-acid differences, and they were not used to infer evolutionary rates for any lineage.
- **Published primate findings** (Section 3) are background from the literature; they were not tested here.
- **Conservation** of the key residues agrees with their described structural and functional importance [7], but this analysis records conservation only and does not test function.

## 15. Limitations and caveats

- **Small dataset:** five sequences and 19 variable positions, of which 10 are parsimony-informative; phylogenetic resolution is inherently limited.
- **Identical sequences:** human and chimpanzee cannot be distinguished, and their 100% support is guaranteed.
- **Poisson model assumptions:** all sites evolve at the same rate (no among-site rate variation) and all amino-acid substitutions are equally likely. Neither is biologically realistic. At these low divergences the correction is small, but alternative substitution models were not compared.
- **Single method:** Neighbor-Joining only; no maximum-likelihood or Bayesian analysis, and model fit was not tested.
- **Rooting:** zebrafish is an assumed outgroup for display; the inferred tree is unrooted.
- **Bootstrap scope:** assumes independent sites and does not detect model misspecification; NJ ties are broken by taxon order in Biopython.
- **Zebrafish gene choice:** results apply to the selected *cycsb* sequence. Orthology resources do not fully agree (Section 5), and a different zebrafish sequence could give different distances.
- **Record provenance:** RefSeq records can be revised. Accession versions and the retrieval date are recorded, but the candidate search (`scripts/02`) printed its results without saving them.
- **Alignment step:** run from the command line rather than a script; the exact command is documented and verified.

### Correction and audit history

- The original tree figure, `results/figures/cytochrome_c_nj_tree.png` (produced by `scripts/08_build_nj_tree.py`), contains a **display error in its branch lengths**. Biopython's `root_with_outgroup` gave the ingroup's basal branch the full zebrafish branch length (0.067432) instead of half (0.033716), so every path between zebrafish and another species was drawn 0.033716 too long.
- **The correction fixed display branch lengths only.** The tree topology, Newick file, distance matrix and bootstrap results were not affected.
- `scripts/08b_revise_nj_tree.py` produces the **final figure**, `results/figures/cytochrome_c_nj_tree_revised.png`. Before writing any output, it verifies all ten tip-to-tip path lengths against the unrooted tree (maximum difference 1.4 × 10⁻¹⁷) and reproduces the Phase 8 Newick file and original bootstrap values exactly.
- A review asked whether conventional support could include replicates with zero or negative internal branches. The audit found one zero-length and no negative branches among 2,000 internal branches.
- The original figure is retained as an audit trail. Full details: [`reports/phase8_nj_tree_report.md`](reports/phase8_nj_tree_report.md).

## 16. Reproducibility

**Working directory.** All commands below must be run from this project's
directory, `projects/comparative-protein-sequence-analysis/` inside the portfolio
repository, not from the portfolio root. All script paths are relative to it.

```bash
cd projects/comparative-protein-sequence-analysis
```

**Python environment** (Python 3.15):

```bash
pip install -r requirements.txt
```

**Clustal Omega 1.2.2.** On Windows, obtain `clustal-omega-1.2.2-win64.zip`
(Section 7), verify its checksum, extract it to `tools/clustal-omega/` inside this
project directory and call `tools/clustal-omega/clustalo.exe`; the executable is not
included in this repository. On Linux/macOS, install `clustalo` through a package
manager or Bioconda; other versions or builds may produce a different alignment
(byte-for-byte reproduction has been verified only with the Windows 1.2.2 build).

**NCBI contact email.** NCBI Entrez requires a contact email address. Scripts 01–03
read it from the `NCBI_EMAIL` environment variable and stop with an error message if
it is not set. Set your own address before running them:

```bash
export NCBI_EMAIL="your.name@example.org"        # macOS/Linux
$env:NCBI_EMAIL = "your.name@example.org"        # Windows PowerShell
```

**Run order:**

```bash
python scripts/01_retrieve_human_cytochrome_c.py
python scripts/02_find_cytochrome_c_candidates.py      # exploratory search; prints only
python scripts/03_download_candidate_sequences.py
python scripts/04_audit_candidate_sequences.py
python scripts/05_build_curated_dataset.py
clustalo -i data/processed/cytochrome_c_5species.fasta -o results/alignments/cytochrome_c_5species.aln --outfmt=clu
python scripts/06_analyse_alignment.py
python scripts/07_visualise_conservation.py
python scripts/08_build_nj_tree.py
python scripts/08b_revise_nj_tree.py
```

Notes:

- Re-downloading from NCBI may retrieve revised records. The archived GenBank files in `data/raw/` are the exact inputs used; to reproduce from them without contacting NCBI, start at step 4 (no `NCBI_EMAIL` needed).
- `scripts/08b_revise_nj_tree.py` validates against the outputs of script 08 and will not overwrite its own outputs. To re-run it, first move or delete `results/figures/cytochrome_c_nj_tree_revised.png`, `results/tables/nj_bootstrap_support.csv`, `results/tables/nj_bootstrap_replicates.csv` and `reports/phase8_nj_tree_report.md`.
- Bootstrap results are reproducible with seed 20261130 on NumPy 2.5.5; NumPy does not guarantee identical random streams across major versions.
- Script 08 writes the original tree figure, including its documented display error; use the figure produced by script 08b.

## 17. Project structure

This project is Project 2 of the
[bioinformatics portfolio](https://github.com/Obanijesu-bioinfo/bioinformatics-portfolio)
and is self-contained in `projects/comparative-protein-sequence-analysis/`:

```
comparative-protein-sequence-analysis/
├── data/
│   ├── raw/                       # NCBI downloads: GenBank + FASTA records, manifest, error log
│   └── processed/                 # Curated 5-species FASTA and selection table
├── scripts/                       # Analysis pipeline (01–08b)
├── results/
│   ├── alignments/                # Clustal Omega alignment
│   ├── tables/                    # Audit, conservation, identity, distances, bootstrap
│   ├── figures/                   # Conservation plots; final (revised) and original NJ trees
│   └── trees/                     # Unrooted NJ tree (Newick)
├── reports/
│   └── phase8_nj_tree_report.md   # Phylogenetic methods, validation and bootstrap audit
├── LICENSE                        # MIT (code)
├── LICENSE-docs.md                # CC BY 4.0 (documentation, figures, tables)
├── requirements.txt
├── .gitignore
└── README.md
```

`tools/` (a local Clustal Omega executable and DLLs) is excluded from version control.

## 18. Licences and data use

| Content | Licence |
|---|---|
| Original code (`scripts/`) | MIT — see [`LICENSE`](LICENSE) |
| Original documentation, figures and tables (`README.md`, `reports/`, `results/figures/`, `results/tables/`) | Creative Commons Attribution 4.0 International (CC BY 4.0) — see [`LICENSE-docs.md`](LICENSE-docs.md) |
| NCBI sequence records and files that reproduce them (`data/`, `results/alignments/`) | Not covered by the project's MIT or CC BY licences; subject to [NCBI's policies](https://www.ncbi.nlm.nih.gov/home/about/policies/) |
| Clustal Omega | GNU GPL v2; not included in this repository |
| Biopython, NumPy, pandas, matplotlib | Installed separately under their own licences |

## 19. References

1. O'Leary NA, Wright MW, Brister JR, et al. (2016). Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation. *Nucleic Acids Research* 44(D1):D733–D745. https://doi.org/10.1093/nar/gkv1189
2. Sievers F, Wilm A, Dineen D, et al. (2011). Fast, scalable generation of high-quality protein multiple sequence alignments using Clustal Omega. *Molecular Systems Biology* 7:539. https://doi.org/10.1038/msb.2011.75
3. Saitou N, Nei M (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. *Molecular Biology and Evolution* 4(4):406–425. https://doi.org/10.1093/oxfordjournals.molbev.a040454
4. Felsenstein J (1985). Confidence limits on phylogenies: an approach using the bootstrap. *Evolution* 39(4):783–791. https://doi.org/10.1111/j.1558-5646.1985.tb00420.x
5. Hüttemann M, Pecina P, Rainbolt M, et al. (2011). The multiple functions of cytochrome c and their regulation in life and death decisions of the mammalian cell: from respiration to apoptosis. *Mitochondrion* 11(3):369–381. https://doi.org/10.1016/j.mito.2011.01.010
6. Kranz RG, Richard-Fogal C, Taylor JS, Frawley ER (2009). Cytochrome c biogenesis: mechanisms for covalent modifications and trafficking of heme and for heme-iron redox control. *Microbiology and Molecular Biology Reviews* 73(3):510–528. https://doi.org/10.1128/MMBR.00001-09
7. Zaidi S, Hassan MI, Islam A, Ahmad F (2014). The role of key residues in structure, function, and stability of cytochrome-c. *Cellular and Molecular Life Sciences* 71(2):229–255. https://doi.org/10.1007/s00018-013-1341-1
8. Fitch WM, Margoliash E (1967). Construction of phylogenetic trees. *Science* 155(3760):279–284. https://doi.org/10.1126/science.155.3760.279
9. Evans MJ, Scarpulla RC (1988). The human somatic cytochrome c gene: two classes of processed pseudogenes demarcate a period of rapid molecular evolution. *Proceedings of the National Academy of Sciences USA* 85(24):9625–9629. https://doi.org/10.1073/pnas.85.24.9625
10. Grossman LI, Wildman DE, Schmidt TR, Goodman M (2004). Accelerated evolution of the electron transport chain in anthropoid primates. *Trends in Genetics* 20(11):578–585. https://doi.org/10.1016/j.tig.2004.09.002
11. Cock PJA, Antao T, Chang JT, et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25(11):1422–1423. https://doi.org/10.1093/bioinformatics/btp163
12. Harris CR, Millman KJ, van der Walt SJ, et al. (2020). Array programming with NumPy. *Nature* 585(7825):357–362. https://doi.org/10.1038/s41586-020-2649-2
13. McKinney W (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61. https://doi.org/10.25080/Majora-92bf1922-00a
14. Hunter JD (2007). Matplotlib: a 2D graphics environment. *Computing in Science & Engineering* 9(3):90–95. https://doi.org/10.1109/MCSE.2007.55
15. Nei M, Kumar S (2000). *Molecular Evolution and Phylogenetics.* Oxford University Press. https://doi.org/10.1093/oso/9780195135848.001.0001

### Data sources and online resources (accessed 30 November 2026)

- NCBI Protein and Gene: https://www.ncbi.nlm.nih.gov/ — human CYCS [Gene 54205](https://www.ncbi.nlm.nih.gov/gene/54205) and its [ortholog table](https://www.ncbi.nlm.nih.gov/gene/54205/ortholog/); zebrafish *cycsb* [Gene 415158](https://www.ncbi.nlm.nih.gov/gene/415158) and *cycsa* [Gene 100034500](https://www.ncbi.nlm.nih.gov/gene/100034500)
- Alliance of Genome Resources: [human CYCS (HGNC:19986) gene page, orthology section](https://www.alliancegenome.org/gene/HGNC:19986)
- Ensembl: [ENSDARG00000044562](https://www.ensembl.org/Danio_rerio/Gene/Summary?g=ENSDARG00000044562) (*cycsb*), [ENSDARG00000095636](https://www.ensembl.org/Danio_rerio/Gene/Summary?g=ENSDARG00000095636) (*cycsa*); Ensembl Compara orthologues of human [ENSG00000172115](https://www.ensembl.org/Homo_sapiens/Gene/Compara_Ortholog?g=ENSG00000172115)
- ZFIN: [ZDB-GENE-040625-38](https://zfin.org/ZDB-GENE-040625-38) (*cycsb*), [ZDB-GENE-060503-627](https://zfin.org/ZDB-GENE-060503-627) (*cycsa*)
- Clustal Omega: http://www.clustal.org/omega/ ; archived Windows 1.2.2 build used here (Section 7); source code (GPL-2.0): https://github.com/GSLBiotech/clustal-omega
- Biopython: https://biopython.org

## How to cite this project

Obanijesu A. (2026). *Comparative Sequence Analysis of Cytochrome c Across Selected
Vertebrate Species: Sequence Conservation and Evolutionary Relationships.*
Bioinformatics portfolio, Project 2.
https://github.com/Obanijesu-bioinfo/bioinformatics-portfolio/tree/main/projects/comparative-protein-sequence-analysis
