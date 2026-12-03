# Projects

This section contains the practical bioinformatics projects in this portfolio. Each project has its own folder and README, which set out the research question, data sources, methods, results and limitations, together with the scripts, tables and figures needed to check the work.

The projects are educational analyses carried out to develop research skills. They use publicly available datasets and database records: the original experiments and data generation were performed by others (the original study's authors or the database submitters), and each project documents a new analysis of those data.

## Featured projects

### RNA-seq analysis of 5-OXO-ETE and Calcitriol treatment effects in human stem cell models (GSE213410)

**[Read the full case study →](rnaseq-gse213410-case-study/README.md)**

An independent reanalysis of a publicly available RNA-seq dataset, investigating which gene-expression changes are associated with two treatments in two human stem cell models.

| | |
|---|---|
| **Project type** | Independent educational reanalysis of public data |
| **Dataset** | [GSE213410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213410) (NCBI GEO): 12 samples, transcript-level read-count estimates supplied by the data submitters |
| **Organism** | *Homo sapiens* |
| **Comparison C1** | H9 human embryonic stem cells: 5-OXO-ETE vs ethanol control (3 replicates per group) |
| **Comparison C2** | Trisomy 21 induced pluripotent stem cells: Calcitriol vs DMSO control (3 replicates per group) |
| **Main tools** | R (DESeq2, clusterProfiler, ReactomePA, fgsea); Python (pandas, Matplotlib, scikit-learn); Git |
| **Reference resources** | Ensembl release 97 gene models; UniProtKB release 2026_04 protein annotation |

**Research focus.** The case study asks two questions:

- What gene-expression changes are associated with 5-OXO-ETE treatment in H9 human embryonic stem cells?
- What gene-expression changes are associated with Calcitriol treatment in trisomy 21 induced pluripotent stem cells?

The two comparisons use different cell models, treatments and controls, so they were analysed independently and their results are never combined or compared.

**Analytical stages.** The case study was completed in eight phases:

1. Project setup and documentation.
2. Dataset exploration and structural validation.
3. RNA-seq quality control and exploratory data analysis, including investigation of an outlier control sample (A3).
4. Sample metadata validation and experimental-design assessment.
5. Transcript-to-gene aggregation and gene-level quality control.
6. Differential expression analysis with DESeq2, with an exploratory sensitivity analysis excluding sample A3.
7. Functional enrichment analysis using GO, KEGG and Reactome, alongside gene set enrichment analysis (GSEA).
8. Gene annotation, functional annotation and cautious biological interpretation of eight selected genes.

**Methodological emphasis.**

- **Scope stated clearly.** The analysis starts from the count estimates provided with the dataset. No raw sequencing reads were aligned or quantified in this project.
- **Quality control and transparency.** Sample A3 was a quality-control outlier whose cause could not be determined. It was kept in the primary analysis, and its influence was assessed in a separate, explicitly exploratory analysis.
- **Provenance and versioning.** Annotation sources are version-fixed (Ensembl release 97, UniProtKB 2026_04), with retrieval and validation records.
- **Reproducibility.** The scripts for every phase are in the repository, with result tables from Phase 3 onwards and validation reports from Phase 4 onwards. A validation script checks most numerical claims in the case-study README against the machine-readable results.
- **Cautious interpretation.** Results are reported as statistical associations and treated as hypothesis-generating. RNA-level changes are not presented as evidence of protein or functional changes, and the study's limitations are documented.

**Where to start.**

- [Key findings](rnaseq-gse213410-case-study/README.md#6-key-findings)
- [Challenges and limitations](rnaseq-gse213410-case-study/README.md#7-challenges-and-limitations)
- [Reproducibility and evidence map](rnaseq-gse213410-case-study/README.md#9-reproducibility-and-evidence-map)
- [Visual results](rnaseq-gse213410-case-study/README.md#10-visual-results)

### Comparative sequence analysis of cytochrome c across selected vertebrate species: sequence conservation and evolutionary relationships

**[Read the full case study](comparative-protein-sequence-analysis/README.md)**

An independent computational case study using public NCBI RefSeq protein records, examining how conserved cytochrome c is across five vertebrate species and what relationships a distance-based gene tree of this protein suggests.

| Field | Details |
|---|---|
| **Project type** | Independent computational research case study using public NCBI RefSeq protein records |
| **Data** | Five selected NCBI RefSeq protein records (NP_061820.1, NP_001065289.1, NP_031834.1, NP_001072946.1, NP_001002068.1), retrieved 30 November 2026; their RefSeq review status varies by record (reviewed, validated or provisional), as documented in the case study |
| **Species** | Human, chimpanzee, mouse, chicken and zebrafish |
| **Main tools** | Python (Biopython, NumPy, pandas, Matplotlib); Clustal Omega 1.2.2; Git |
| **Methods** | Multiple sequence alignment; per-position conservation; pairwise identity; Poisson-corrected Neighbor-Joining tree with 1,000 bootstrap replicates |
| **Status** | Analysis complete (exploratory) |

**Research question.** How conserved is cytochrome c across five selected vertebrates, and what relationships does a distance-based gene tree of this protein suggest?

**Observations.**

- 86 of 105 alignment positions (81.9%) are fully conserved; 19 are variable, of which 10 are parsimony-informative.
- All 15 previously described key residues of cytochrome c (Zaidi et al., 2014) are conserved in the five sequences.
- The human and chimpanzee sequences are identical.
- The unrooted Neighbor-Joining tree separates human, chimpanzee and mouse from chicken and zebrafish, with moderate bootstrap support (72.4%).

**Interpretation and limits.**

- This is an exploratory gene-level analysis of five selected sequences with 19 variable alignment positions, not a definitive species phylogeny.
- The 100% bootstrap grouping of human and chimpanzee follows from their identical sequences and is not independent evolutionary evidence.
- Rooting the tree on zebrafish is a display choice informed by external knowledge, not a result inferred from these data.
- The analysis does not test or establish differences in evolutionary rates.
- Zebrafish *cycsb* was selected after a documented orthology investigation; disagreement among database resources is recorded as a limitation.

**Methodological emphasis.**

- **Curation and provenance.** Eight candidate records were audited (annotation, RefSeq status and sequence checksums) before one record per species was selected; accession versions and the retrieval date are recorded.
- **Reproducibility.** Scripts for the analysis steps, archived GenBank input records, the exact Clustal Omega alignment command (verified to reproduce the alignment byte-for-byte), and pinned software versions are included.
- **Transparency.** A display error in the original tree figure was identified, corrected and documented; the original figure is retained as an audit trail, alongside a bootstrap sensitivity audit.

**Where to start.**

- [Key findings](comparative-protein-sequence-analysis/README.md#13-key-findings)
- [Limitations and caveats](comparative-protein-sequence-analysis/README.md#15-limitations-and-caveats)
- [Correction and audit history](comparative-protein-sequence-analysis/README.md#correction-and-audit-history)
- [Reproducibility](comparative-protein-sequence-analysis/README.md#16-reproducibility)
- [Final tree figure](comparative-protein-sequence-analysis/results/figures/cytochrome_c_nj_tree_revised.png)

## Where to Find the Analysis and Results

The RNA-seq case study keeps its documentation, code and outputs in four places:

| What | Where |
|---|---|
| Project overview and presentation figures | [`projects/rnaseq-gse213410-case-study/`](rnaseq-gse213410-case-study/) |
| Analysis scripts for all eight phases | [`data/raw/notebooks/`](../data/raw/notebooks/) |
| Result tables, figures and phase reports | [`results/`](../results/) |
| Dataset, sample metadata and reference annotation | [`data/`](../data/) |

The case study's [evidence map](rnaseq-gse213410-case-study/README.md#9-reproducibility-and-evidence-map) links each phase to its script, report, key tables and validation output.

The cytochrome c case study is self-contained: its documentation, scripts, data, results and phylogenetic analysis report are all in [`projects/comparative-protein-sequence-analysis/`](comparative-protein-sequence-analysis/).

## Project index

Each project follows the same structure: a dedicated folder with a README describing the research question, data sources, methods, results and limitations, and the code and outputs needed to reproduce the analysis. Further bioinformatics projects will be added as they are completed.

| Project | Focus | Status |
|---|---|---|
| [GSE213410 RNA-seq case study](rnaseq-gse213410-case-study/README.md) | Bulk RNA-seq reanalysis: differential expression, functional enrichment and gene annotation | Complete (eight phases; final scientific review 2026-11-27) |
| [Cytochrome c comparative sequence analysis](comparative-protein-sequence-analysis/README.md) | Protein sequence analysis: record curation, multiple sequence alignment, conservation, pairwise identity and an exploratory Neighbor-Joining gene tree | Analysis complete (exploratory) |
