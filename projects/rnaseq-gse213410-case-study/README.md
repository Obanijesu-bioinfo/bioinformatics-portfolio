# RNA-seq Analysis of 5-OXO-ETE and Calcitriol Treatment Effects in Human Stem Cell Models

**Dataset:** [GSE213410 – NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213410)

**Project type:** Public-dataset reanalysis  
**Field:** Bioinformatics | Computational Biology | Transcriptomics  
**Organism:** *Homo sapiens*

**Contents:** [Overview](#1-project-overview) · [Design](#3-dataset-and-experimental-design) · [Where the counts came from](#31-where-the-counts-came-from) · [Workflow](#5-analytical-workflow) · [Key findings](#6-key-findings) · [Phase 8 gene annotation](#65-phase-8-annotation-and-interpretation-of-selected-genes) · [Limitations](#7-challenges-and-limitations) · [Evidence map](#9-reproducibility-and-evidence-map) · [Regenerating figures](#91-regenerating-the-case-study-figures-and-validating-this-readme) · [Figures](#10-visual-results) · [Supplementary figures](#108-supplementary-figures) · [References](#11-references)

## 1. Project Overview

This project investigates gene-expression patterns associated with 5-OXO-ETE and Calcitriol treatments in two human stem cell models using publicly available RNA-sequencing data.

The analysis was conducted using the GSE213410 dataset from the NCBI Gene Expression Omnibus (GEO) [1, 2]. It started from the transcript-level read-count estimates supplied with the dataset, not from raw sequencing reads (see [Section 3.1](#31-where-the-counts-came-from)). It involved data exploration, quality control, experimental-design validation, transcript-to-gene aggregation, differential expression analysis, functional enrichment, and annotation and cautious interpretation of selected genes.

The objective was to develop practical skills in RNA-seq data analysis and understand how computational methods can be used to investigate gene-expression changes in biological experiments.

## 2. Research Questions

The project explored two independent comparisons:

- What gene-expression changes are associated with 5-OXO-ETE treatment in H9 human embryonic stem cells?
- What gene-expression changes are associated with Calcitriol treatment in trisomy 21 induced pluripotent stem cells?

These comparisons were analysed independently because they involved different cell models and experimental controls. Their results are never combined or compared with each other.

## 3. Dataset and Experimental Design

The project used the GSE213410 transcript read-count dataset, containing 12 samples. GEO links the series to the original study by Liu et al. (2024) [3].

| Comparison | Control | Treatment | Replicates |
|---|---|---|---|
| C1 – H9 hESCs | Ethanol | 5-OXO-ETE | 3 per group |
| C2 – Trisomy 21 hiPSCs | DMSO | Calcitriol | 3 per group |

The C1 control group included samples A1, A2 and A3. A3 was identified as a significant quality-control outlier and was retained in the primary analysis, with a separate exploratory sensitivity analysis excluding it.

### 3.1 Where the counts came from

This project did **not** run a raw-read-to-count pipeline. No reads were aligned, assembled or quantified here. The starting point was the transcript count matrix supplied on GEO.

| Step | Performed by | What it did |
|---|---|---|
| Alignment and transcript quantification | Data submitters | Reads were aligned with HISAT2 [4], and transcript-level coverage was estimated with StringTie 1.3.3b [5]. |
| Count estimation | Data submitters | Integer counts follow StringTie's `prepDE.py` formula: coverage × transcript length / read length, rounded up, for each transcript. They are **coverage-derived estimates**, not unique-read counts. |
| Transcript-to-gene aggregation | This project (Phase 5) | The 226,788 Ensembl transcripts (ENST) were summed into Ensembl release 97 [6] genes. Every ENST mapped to exactly one gene, so this is a plain sum that allocates nothing between genes. The 27,832 novel StringTie transcripts (TCONS), holding 6.5% of counts, have no gene annotation and were excluded. |
| Differential expression | This project (Phase 6) | DESeq2 [7] on the gene-level sums. |

Because the counts are estimates, any ambiguity between transcripts from overlapping gene models arises in StringTie's transcript-level estimation. That step was not examined in this project. Details: [PHASE6_REPORT.md, Section 1](../../results/PHASE6_REPORT.md) and [PHASE5_REPORT.md](../../results/PHASE5_REPORT.md).

**Gene-level estimates that may not be independent.** Because gene counts are sums of StringTie transcript estimates, results for some kinds of gene are harder to interpret than others:
- **pseudogenes**, which resemble the gene they derive from, so reads from the parent gene or similar sequences may contribute;
- **multicopy gene families**, such as the replication-dependent histone genes, whose copies are very similar;
- **overlapping gene models**, such as the two MATR3 records ([Section 6.6](#66-the-two-matr3-gene-models)), whose transcripts can be compatible with the same reads;
- **readthrough models**, which span two or more neighbouring genes.

For these genes, a significant result may partly reflect how StringTie estimated similar or overlapping transcripts, not only a change in that gene's expression. Such results are therefore not treated as independent signals. Read assignment was not examined in this project, and none of these results has been shown to be an artefact. Re-quantifying the raw reads (BioProject PRJNA880672, Sequence Read Archive [8]) was outside this project's scope and would be a possible future validation step.

## 4. Tools and Technologies

- **R [9]:** Statistical analysis and data visualisation.
- **DESeq2 [7]:** Differential expression analysis, with apeglm [10] log2 fold-change shrinkage.
- **clusterProfiler [11, 12]:** Functional enrichment analysis.
- **ReactomePA [13]:** Reactome pathway enrichment.
- **fgsea [14]:** Gene Set Enrichment Analysis [15] (run through clusterProfiler).
- **Python:** Dataset exploration, quality-control workflows and Phase 8 annotation retrieval.
- **Pandas [16], Matplotlib [17] and scikit-learn [18]:** Data handling, visualisation and principal component analysis.
- **Bioconductor [19] annotation packages:** Ensembl-to-Entrez gene ID mapping in Phase 7 (ensembldb [20], with the Ensembl 97 EnsDb record AH73881 from AnnotationHub) and gene-set annotation for enrichment (org.Hs.eg.db, GO.db and reactome.db; KEGGREST recorded the KEGG release information). Versions are listed in [PHASE7_REPORT.md](../../results/PHASE7_REPORT.md) and [phase7_database_versions.csv](../../results/tables/phase7_database_versions.csv).
- **Git and GitHub:** Version control and project documentation.
- **NCBI GEO [1, 2], Ensembl [6] and UniProtKB [21]:** Public data and reference annotation resources. Ensembl release 97 provided the gene models, and UniProtKB release 2026_04 provided protein function annotation in Phase 8.

## 5. Analytical Workflow

The project was completed in eight phases:

1. Project setup and documentation.
2. Dataset exploration and structural validation.
3. RNA-seq quality control and exploratory data analysis.
4. Sample metadata validation and experimental-design assessment.
5. Transcript-to-gene aggregation and gene-level quality control.
6. Differential expression analysis using DESeq2.
7. Functional enrichment analysis using GO [22, 23], KEGG [24, 25] and Reactome [26], alongside GSEA [15].
8. Gene annotation, functional annotation and biological interpretation of eight selected genes (nine Ensembl gene records).

## 6. Key Findings

### 6.1 Quality Control

The dataset contained 254,620 transcript rows and 12 sample columns.

Sample A3 showed unusually low assigned transcript counts and substantially different expression patterns from the other samples. Further investigation showed that its sequencing depth was comparable to the other samples: approximately 50.4 million read pairs were sequenced for A3, but only approximately 11.5 million counts were assigned to transcripts. A3's low assigned count total therefore does not reflect low sequencing depth.

The underlying cause could not be established from the available GEO data, which include no alignment statistics. It remains unknown.

### 6.2 Differential Expression Analysis

Using a Benjamini–Hochberg [27] adjusted p-value threshold of 0.05:

| Comparison | Genes retained after prefiltering | Genes with valid p-values | Genes with adjusted p-values | Significant genes (adjusted p-value < 0.05) |
|---|---:|---:|---:|---:|
| C1 - 5-OXO-ETE vs Ethanol, A3 included | 19,594 | 19,500 | 19,500 | 26 |
| C1 - 5-OXO-ETE vs Ethanol, excluding A3 | 20,582 | 20,575 | 20,175 | 215 |
| C2 - Calcitriol vs DMSO | 19,736 | 19,706 | 19,706 | 62 |

How to read the columns:
- **Genes retained after prefiltering:** genes that passed the count filter and entered DESeq2. The filter required at least 10 raw counts in at least as many samples as the smallest group: 3 samples, or 2 in the analysis without A3. The smaller threshold is one reason that analysis retained more genes.
- **Genes with valid p-values:** DESeq2 sets the p-value to missing for genes flagged as count outliers by Cook's distance. There were 94, 7 and 30 such genes in the three analyses.
- **Genes with adjusted p-values:** DESeq2's independent filtering also removed 400 low-mean genes from multiple-testing adjustment in the analysis without A3.

Source: [phase6_de_summary.csv](../../results/tables/phase6_de_summary.csv).

The C1 analysis excluding A3 was treated as exploratory because it retained only two control replicates and the exclusion was informed by the observed QC results.

### 6.3 A3 Sensitivity Analysis (C1)

The two C1 analyses were compared gene by gene. Source: [C1_A3_sensitivity_summary.csv](../../results/tables/C1_A3_sensitivity_summary.csv).

- **Denominator of the comparison:** 19,594 genes were retained after prefiltering in **both** analyses. The Phase 6 summary table labels these "genes tested in both". All 19,594 have an MLE log2 fold change in both analyses, and 19,462 have an adjusted p-value in both. The 988 genes retained only in the analysis without A3 have no estimate with A3.
- **Significant genes:**
  - 26 with A3 included;
  - 215 with A3 excluded;
  - 25 in both;
  - 1 with A3 included only;
  - 190 with A3 excluded only, of which 181 are among the 19,594 shared genes and 9 were retained only without A3.
- **Agreement of fold changes:** the Pearson correlation of unshrunken (MLE) log2 fold changes across the 19,594 shared genes was **0.548**. This gene-level correlation is separate from the Phase 7 GSEA sensitivity comparison, which correlated gene-set enrichment scores (Pearson r = 0.515 across 9,434 shared gene sets; [PHASE7_REPORT.md](../../results/PHASE7_REPORT.md)).
- **Agreement of direction:** all 25 genes significant in both analyses changed in the same direction.

Removing A3 changes the C1 results substantially. The primary analysis keeps A3, and the analysis without it is exploratory.

**C1 remains unresolved.**
- **The two analyses disagree.** With A3 included, 26 genes reach adjusted p < 0.05; with A3 excluded, 215 do. Only 25 genes are significant in both. The Jaccard similarity of the two significant sets is about 0.12 (0.116), and the fold-change correlation is about 0.55.
- **The analysis without A3 is less reliable.** It is exploratory and is not as reliable as the primary analysis, because it has only two control replicates and A3 was excluded after the QC results had been seen.
- **No definitive effect.** Neither analysis establishes a definitive transcriptional effect of 5-OXO-ETE in these cells.
- **The 25 shared genes.** They are the most stable C1 observations, all changing in the same direction, but they are not independently confirmed findings.

### 6.4 Functional Enrichment

Functional enrichment was performed independently for the three differential-expression analyses.

The GSEA analysis identified significant gene sets across Gene Ontology, KEGG and Reactome databases.

**C1: one overlapping histone signal.** Many of the C1 gene sets that are lower in the treatment group share the same histone genes in their leading edges. They include chromatin, nucleosome, DNA-methylation, rRNA-promoter and disease-named sets. Together they are one overlapping signal (lower histone-gene expression with 5-OXO-ETE), not many independent findings.

**Why the histone signal is uncertain.**
- Most replication-dependent histone mRNAs are not polyadenylated. How strongly they are measured therefore depends on the library protocol: poly(A) selection or rRNA depletion.
- The SRA run records in this repository list library selection only as "cDNA", so the protocol cannot be confirmed.
- As a result, the data do not separate a technical explanation from a biological one.

**C2.** In C2, histone-dominated sets are mostly *higher* with Calcitriol, alongside cell-cycle and DNA-repair sets. These also overlap through shared genes.

Sections 10.6 and 10.7 summarise all significant sets by theme.

These findings are hypothesis-generating. They do not establish that the treatments activate or inhibit these pathways.

### 6.5 Phase 8: Annotation and Interpretation of Selected Genes

Phase 8 annotated eight genes from the significant differential-expression results: four from C1 and four from C2. The project author chose these genes judgementally, as illustrative examples for biological interpretation. No formal selection criteria were recorded, so they should not be read as the "top" or most important genes. MATR3 has two Ensembl gene IDs, which are kept as separate records, giving nine records. Phase 8 had three parts:

- **Gene annotation:** official Ensembl release 97 [6] records, the same release as the gene models used in Phases 5–7. The archive website for that release has been retired, so the records were extracted from the release 97 database files, which were checked against Ensembl's published checksums. See the [provenance report](../../results/PHASE8_ANNOTATION_PROVENANCE.md).
- **Functional annotation:** UniProtKB release 2026_04 [21] (human only, reviewed records preferred). A protein record was used only when an explicit cross-reference existed and its sequence was identical to an Ensembl 97 protein of that gene. See the [provenance report](../../results/PHASE8_FUNCTIONAL_ANNOTATION_PROVENANCE.md).
- **Biological interpretation:** what is known, what the data show, what they may suggest, and what cannot be concluded, each kept separate. Every record has three rule-based confidence ratings. See the [interpretation report](../../results/PHASE8_BIOLOGICAL_INTERPRETATION.md).

| Comparison | Gene (Ensembl ID) | Annotation | log2FC | Adjusted p | Expression signal | Effect-size precision | Interpretation confidence |
|---|---|---|---:|---:|---|---|---|
| C1 | RPSAP15 (ENSG00000237506) | Processed pseudogene | 1.39 | 1.73e-10 | Moderate | Good | Very low |
| C1 | TUBBP1 (ENSG00000127589) | Transcribed processed pseudogene | 5.09 | 2.75e-08 | Moderate | Low | Very low |
| C1 | INHBE (ENSG00000139269) | Protein coding; reviewed UniProt record P58166 | −1.67 | 3.17e-08 | High | Good | Moderate |
| C1 | AC069288.1 (ENSG00000286192) | Novel readthrough gene model; no known function | −3.48 | 8.17e-08 | Moderate | Low | Very low |
| C2 | SFT2D2 (ENSG00000213064) | Protein coding; function by similarity only | 2.61 | 1.52e-46 | High | Good | Low |
| C2 | MATR3, primary record (ENSG00000280987) | Overlapping MATR3 gene model; unreviewed, automatic annotation only | 1.77 | 2.64e-26 | Moderate | Good | Low |
| C2 | MATR3, overlapping model (ENSG00000015479) | Overlapping MATR3 gene model; reviewed UniProt record P43243 | −0.59 | 3.26e-04 | Low | Good | Low |
| C2 | STEAP2 (ENSG00000157214) | Protein coding; enzyme function by similarity | 1.11 | 8.73e-23 | High | Good | Low |
| C2 | EOGT (ENSG00000163378) | Protein coding; experimentally supported function | −0.81 | 7.51e-15 | Moderate | Good | Low |

log2FC is the unshrunken DESeq2 estimate, treated vs control, within each comparison. All nine records are significant in their own comparison. Full values, intervals and evidence classes are in [phase8_gene_interpretation.csv](../../results/tables/phase8_gene_interpretation.csv).

**Interpretation cautions:**

- **Pseudogenes (RPSAP15, TUBBP1).** A change in signal assigned to a pseudogene is not evidence that a protein is made. Some reads may come from the related parent genes, so both are rated Moderate rather than High for expression signal. Sequence similarity was not assessed. TUBBP1's increase is well supported in direction, but its size is imprecise (approximate 95% interval 13- to 92-fold) because the control baseline is very low.
- **Readthrough and novel models (AC069288.1).** This model has no known function. Its only UniProt cross-reference is an unreviewed record that was not used. It overlaps MAD1L1 and MRM2, so its estimate may not be independent of theirs.
- **Unreviewed or similarity-based annotation.** The function annotation for SFT2D2, STEAP2 and the primary MATR3 record rests on similarity or automatic annotation, not on experiments on the protein.
- **RNA is not protein.** No record shows a change in protein, activity or function. No record is rated High for interpretation confidence.
- **A3.** All four C1 records stay significant in the same direction without A3. That analysis is exploratory, with only two controls, so this shows consistency, not independent confirmation.

### 6.6 The Two MATR3 Gene Models

Ensembl release 97 contains two overlapping gene records named MATR3 on chromosome 5. They share 14 identical exons. They were analysed as separate genes and gave opposite results in C2:

| Record | log2FC | Adjusted p | Direction with Calcitriol |
|---|---:|---:|---|
| ENSG00000280987 (primary record; 10 of 11 transcripts flagged as readthrough) | 1.77 | 2.64e-26 | Higher |
| ENSG00000015479 (overlapping model; reviewed UniProt record P43243) | −0.59 | 3.26e-04 | Lower |

Each record's count is a separate sum of StringTie estimates for its own transcripts. Because the models share sequence, the same reads can be compatible with transcripts of both, and the two estimates **may not be independent**. The opposite directions could reflect:
- a real change in the relative abundance of transcript structures at the locus;
- ambiguity in estimating overlapping transcripts;
- or both.

These data cannot distinguish between them. The two results should not be read as two independent biological changes. Neither result shows a change in MATR3 protein. The reviewed MATR3 annotation was not transferred to ENSG00000280987, because Ensembl 97 contains no cross-reference linking them. Resolving this would need a transcript-level analysis of the locus, which was not part of this project.

## 7. Challenges and Limitations

Important limitations encountered during this project included:

- A3 was a substantial technical outlier, but its underlying cause could not be confirmed.
- Each experimental group had only three biological replicates.
- Excluding A3 reduced the C1 control group to two replicates.
- The 27,832 novel StringTie transcripts (TCONS), holding 6.5% of counts, have no Ensembl annotation and were excluded from the gene-level matrix. All Ensembl (ENST) transcripts were mapped.
- Counts are StringTie coverage-derived estimates supplied by the submitters, not unique-read counts produced in this project. How StringTie handled reads shared by overlapping gene models was not examined.
- Gene-level estimates for pseudogenes, multicopy families, overlapping gene models and readthrough models may not be independent signals ([Section 3.1](#31-where-the-counts-came-from)). Raw-read re-quantification, which could test this, was outside the project's scope.
- Functional enrichment results depended on the available annotation databases and their versions.
- Some enriched pathways shared many of the same genes, creating redundancy.
- The experiments involved individual cell models and a single 24-hour treatment time point.
- Phase 8 annotation is time-stamped: gene models come from Ensembl 97 (2019) and protein annotation from UniProtKB 2026_04. Several documented functions rest on similarity or automatic annotation.
- The analysis identifies statistical associations, not biological causation. RNA changes do not demonstrate protein or functional changes.

These limitations were documented to ensure that the results are interpreted appropriately.

## 8. Skills Demonstrated

Through this project, I developed practical experience in:

- Working with public RNA-seq datasets.
- Exploring and validating high-dimensional biological data.
- Performing sample-level quality control.
- Investigating outlier samples.
- Understanding and validating experimental designs.
- Mapping transcript identifiers to gene identifiers.
- Performing differential expression analysis with DESeq2.
- Conducting GO, KEGG and Reactome enrichment analyses.
- Performing GSEA.
- Retrieving versioned gene and protein annotation with documented provenance.
- Interpreting biological results cautiously.
- Documenting reproducible computational workflows.
- Managing code and research outputs using Git and GitHub.

## 9. Reproducibility and Evidence Map

The analysis scripts, output tables, figures and technical reports are maintained in this GitHub repository. The original dataset is available through [NCBI GEO – GSE213410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213410).

| Phase | Script | Report | Key tables | Validation |
|---|---|---|---|---|
| 1–2. Setup and exploration | [01_dataset_inspection.py](../../data/raw/notebooks/01_dataset_inspection.py), [02_dataset_exploration.py](../../data/raw/notebooks/02_dataset_exploration.py) | – | – | – |
| 3. Quality control | [03_rnaseq_quality_control.py](../../data/raw/notebooks/03_rnaseq_quality_control.py) | – | [sample_qc_metrics.csv](../../results/tables/sample_qc_metrics.csv) | – |
| 4. Metadata and design | [04_sample_metadata.py](../../data/raw/notebooks/04_sample_metadata.py); input: curated [sample_metadata.csv](../../data/metadata/sample_metadata.csv) | – | [sample_metadata_annotated.csv](../../results/tables/sample_metadata_annotated.csv), [experimental_design_summary.csv](../../results/tables/experimental_design_summary.csv), [metadata_overview.csv](../../results/tables/metadata_overview.csv), [design_correlation_consistency.csv](../../results/tables/design_correlation_consistency.csv) | [metadata_validation_report.csv](../../results/tables/metadata_validation_report.csv) |
| 5. Gene aggregation | [05_transcript_to_gene_aggregation.py](../../data/raw/notebooks/05_transcript_to_gene_aggregation.py) | [PHASE5_REPORT.md](../../results/PHASE5_REPORT.md) | [transcript_mapping_summary.csv](../../results/tables/transcript_mapping_summary.csv), [gene_level_A3_sensitivity.csv](../../results/tables/gene_level_A3_sensitivity.csv) | [phase5_validation_report.csv](../../results/tables/phase5_validation_report.csv) |
| 6. Differential expression | [06_differential_expression_analysis.R](../../data/raw/notebooks/06_differential_expression_analysis.R) | [PHASE6_REPORT.md](../../results/PHASE6_REPORT.md) | [phase6_de_summary.csv](../../results/tables/phase6_de_summary.csv), [C1_differential_expression.csv](../../results/tables/C1_differential_expression.csv), [C2_differential_expression.csv](../../results/tables/C2_differential_expression.csv), [C1_A3_sensitivity_summary.csv](../../results/tables/C1_A3_sensitivity_summary.csv), [count_provenance_check.csv](../../results/tables/count_provenance_check.csv) | [phase6_validation_report.csv](../../results/tables/phase6_validation_report.csv) |
| 7. Enrichment | [07_functional_enrichment.R](../../data/raw/notebooks/07_functional_enrichment.R) | [PHASE7_REPORT.md](../../results/PHASE7_REPORT.md) | [phase7_enrichment_summary.csv](../../results/tables/phase7_enrichment_summary.csv), [phase7_database_versions.csv](../../results/tables/phase7_database_versions.csv) | [phase7_validation_report.csv](../../results/tables/phase7_validation_report.csv) |
| 8. Gene annotation | [08_gene_annotation_retrieval.py](../../data/raw/notebooks/08_gene_annotation_retrieval.py) | [PHASE8_ANNOTATION_PROVENANCE.md](../../results/PHASE8_ANNOTATION_PROVENANCE.md) | [phase8_target_gene_annotation.csv](../../results/tables/phase8_target_gene_annotation.csv) | [08_validate_gene_annotation.py](../../data/raw/notebooks/08_validate_gene_annotation.py) → [phase8_annotation_validation.csv](../../results/tables/phase8_annotation_validation.csv) |
| 8. Functional annotation | [08b_uniprot_functional_annotation.py](../../data/raw/notebooks/08b_uniprot_functional_annotation.py) | [PHASE8_FUNCTIONAL_ANNOTATION_PROVENANCE.md](../../results/PHASE8_FUNCTIONAL_ANNOTATION_PROVENANCE.md) | [phase8_functional_annotation.csv](../../results/tables/phase8_functional_annotation.csv), [phase8_uniprot_mapping.csv](../../results/tables/phase8_uniprot_mapping.csv) | [phase8_functional_validation.csv](../../results/tables/phase8_functional_validation.csv) |
| 8. Interpretation | [08c_biological_interpretation.py](../../data/raw/notebooks/08c_biological_interpretation.py) | [PHASE8_BIOLOGICAL_INTERPRETATION.md](../../results/PHASE8_BIOLOGICAL_INTERPRETATION.md) | [phase8_gene_interpretation.csv](../../results/tables/phase8_gene_interpretation.csv) | [phase8_gene_interpretation_validation.csv](../../results/tables/phase8_gene_interpretation_validation.csv) |
| Case-study figures | [make_figure_01_assigned_counts.py](scripts/make_figure_01_assigned_counts.py), [make_case_study_figures.py](scripts/make_case_study_figures.py) | This README | Outputs: [gsea_theme_summary.csv](tables/gsea_theme_summary.csv), [gsea_theme_assignments.csv](tables/gsea_theme_assignments.csv), [gsea_histone_threshold_sensitivity.csv](tables/gsea_histone_threshold_sensitivity.csv) and the figures in [figures/](figures/) | [validate_case_study_readme.py](scripts/validate_case_study_readme.py) |

**Inputs read by the case-study scripts** (read only; neither script modifies them):
- `make_figure_01_assigned_counts.py`: the raw GEO transcript count matrix [GSE213410_transcripts.readcount.txt.gz](../../data/raw/GSE213410_transcripts.readcount.txt.gz) and the Phase 6 table [count_provenance_check.csv](../../results/tables/count_provenance_check.csv).
- `make_case_study_figures.py`: the curated [sample_metadata.csv](../../data/metadata/sample_metadata.csv); from Phase 5, [gene_level_counts.csv](../../results/tables/gene_level_counts.csv) and [gene_level_A3_sensitivity.csv](../../results/tables/gene_level_A3_sensitivity.csv); from Phase 6, [C1_differential_expression.csv](../../results/tables/C1_differential_expression.csv), [C2_differential_expression.csv](../../results/tables/C2_differential_expression.csv), [phase6_de_summary.csv](../../results/tables/phase6_de_summary.csv), [C1_A3_sensitivity_comparison.csv](../../results/tables/C1_A3_sensitivity_comparison.csv) and [C1_A3_sensitivity_summary.csv](../../results/tables/C1_A3_sensitivity_summary.csv); from Phase 7, [phase7_C1_GSEA_results.csv](../../results/tables/phase7_C1_GSEA_results.csv) and [phase7_C2_GSEA_results.csv](../../results/tables/phase7_C2_GSEA_results.csv); from Phase 8, [phase8_gene_interpretation.csv](../../results/tables/phase8_gene_interpretation.csv). It does not read the raw GEO matrix.

The full set of phase figures is in [results/figures/](../../results/figures/). The case-study figures are in [figures/](figures/). Figures with a "b" suffix are improved presentation versions. The originals are kept unchanged.

Most numerical claims in this README are checked against machine-readable outputs by [`scripts/validate_case_study_readme.py`](scripts/validate_case_study_readme.py). Other figures and methodological details have been manually verified against their respective source files and analysis records. The script also checks that every relative link and image in this README points to a file in the repository.

### 9.1 Regenerating the case-study figures and validating this README

Steps 1 and 2 regenerate only selected presentation figures and summary tables in this folder. They do not reproduce the Phase 1–8 analysis, which is run by the phase scripts listed above. They read the inputs listed in Section 9 (the raw GEO matrix, the curated metadata and saved Phase 5–8 result tables) without changing them. Step 3 only runs checks.

**Environment used.** The outputs in this repository were produced with:
- Python 3.15.2, with pandas 3.1.1 [16], numpy 2.5.5 [28], matplotlib 3.11.2 [17] and scikit-learn 1.9.1 [18];
- Git 2.56.1;
- Windows, with the Segoe UI font.

No lock file pins these versions, and other versions have not been tested. On systems without Segoe UI, matplotlib falls back to Arial or DejaVu Sans, which can shift label positions slightly without changing any plotted value.

**Working directory.** Any directory. Each script finds the repository root from its own location. The commands below assume you are at the repository root.

**Order and commands:**

1. *(Optional)* Redraw figure 01:

   ```
   python projects/rnaseq-gse213410-case-study/scripts/make_figure_01_assigned_counts.py
   ```

   It reads `data/raw/GSE213410_transcripts.readcount.txt.gz` and stops if its totals differ from `results/tables/count_provenance_check.csv`. Otherwise it **overwrites** `figures/01_library_sizes.png` in this folder directly, without a backup. It does not write to the separate Phase 3 figure in `results/figures/`. Step 3 compares this file byte for byte with the version committed at `HEAD`. A different matplotlib version or font can change the PNG bytes without changing any plotted value, and step 3 then fails. If the redrawn file is not worth keeping and you have no other uncommitted changes to it, `git restore projects/rnaseq-gse213410-case-study/figures/01_library_sizes.png` brings back the committed version.

2. Regenerate the "b" figures and the theme tables. Write them to a separate folder first, to check them without touching the repository:

   ```
   python projects/rnaseq-gse213410-case-study/scripts/make_case_study_figures.py <output-folder>
   ```

   A relative `<output-folder>` is resolved against the current working directory, not the repository root. The folder is created if needed.

   Without an argument, the script writes into `figures/` and `tables/` here. It **refuses to run if any of its outputs already exist** in the target folder, and it creates each file in exclusive mode, so it never overwrites. To regenerate in place, delete only these exact files first:
   - `figures/11b_gene_level_pca_accessible.png`, `figures/13b_C1_volcano_phase8_targets.png`, `figures/14b_C2_volcano_phase8_targets.png`, `figures/25b_C1_A3_sensitivity_LFC_comparison_denominator.png`, `figures/27b_C1_GSEA_theme_summary.png` and `figures/30b_C2_GSEA_theme_summary.png`;
   - `tables/gsea_theme_assignments.csv`, `tables/gsea_theme_summary.csv` and `tables/gsea_histone_threshold_sensitivity.csv`.

   The script stops if any built-in data check fails. Files written by earlier steps remain after a failed run, so delete whichever of the files listed above exist before running it again. Never delete the original figures (names without "b") or anything under `results/`; this script cannot recreate them.

3. Validate the README:

   ```
   python projects/rnaseq-gse213410-case-study/scripts/validate_case_study_readme.py
   ```

   This writes nothing and exits with code 0 only if every check passes. It needs `git`, because it compares the original figures with the committed versions.

## 10. Visual Results

### 10.1 Assigned transcript counts per sample

![Bar chart of total assigned transcript counts per sample for the 12 GSE213410 samples, with sample A3 highlighted](figures/01_library_sizes.png)

Each bar is a sample's total assigned transcript count: the sum of its column in the GEO transcript count matrix. This is not sequencing depth. A3 had approximately 11.5 million assigned counts, 28% of the 40.6 million median; the other 11 samples range from roughly 38 to 55 million. A3 was sequenced to a similar depth to the other samples (approximately 50.4 million read pairs; range across all samples 39.6–53.3 million), so its low total reflects a low proportion of reads assigned to transcripts, not low sequencing depth. **The cause of that low assignment remains unknown.** GEO provides no alignment statistics, so it could not be investigated. This version of the figure was relabelled for the case study by [`scripts/make_figure_01_assigned_counts.py`](scripts/make_figure_01_assigned_counts.py); the plotted values are identical to the Phase 3 figure.

### 10.2 Gene-level PCA

![Principal component analysis plots of gene-level expression for the C1 and C2 comparisons; controls are circles, treated samples are triangles, and A3 is outlined](figures/11b_gene_level_pca_accessible.png)

These are principal component plots for each comparison. Each uses the 500 most variable genes after median-of-ratios normalisation and a log2(normalised count + 1) transform, the Phase 5 QC method. This is not the variance-stabilising transformation (VST) used for the Phase 6 PCA plots. Controls are drawn as circles and treated samples as triangles, so groups can be told apart without relying on colour.

In C1, sample A3 is far from the other five samples along PC1, which explains 73.2% of the variance. In C2, the DMSO and Calcitriol samples do not form clearly separate groups on the first two components, which explain 23.7% and 20.8% of the variance. Weak separation in a PCA plot does not by itself rule out treatment-associated differences in individual genes. The original figure is [Supplementary S1](#108-supplementary-figures).

### 10.3 Differential expression: 5-OXO-ETE vs ethanol control (C1)

![Volcano plot of differential expression for 5-OXO-ETE versus ethanol control in H9 hESCs, with A3 included and the four Phase 8 target genes labelled with their annotation and interpretation confidence](figures/13b_C1_volcano_phase8_targets.png)

The primary C1 analysis, with A3 included, found 26 genes with adjusted p < 0.05: 17 higher and 9 lower in the treatment group. The plot shows unshrunken (MLE) log2 fold changes. The vertical lines at |log2 fold change| = 1 are a visual guide only and were not a filtering threshold.

Only the four Phase 8 targets are labelled, each with its annotation and interpretation confidence:
- **Pseudogenes:** two of the four (RPSAP15, TUBBP1) are pseudogenes, so their signal cannot be read as protein production.
- **AC069288.1:** a novel readthrough gene model with no known function.
- **INHBE:** the only C1 target with experimentally supported function. In C2, EOGT and the overlapping MATR3 record (ENSG00000015479) also have experimental support.

With three replicates per group and A3 in the control group, these results should be read with the quality-control caveats in Section 6.1. C1 remains unresolved ([Section 6.3](#63-a3-sensitivity-analysis-c1)). The original figure, with the 12 most significant genes labelled, is [Supplementary S2](#108-supplementary-figures).

### 10.4 Differential expression: Calcitriol vs DMSO control (C2)

![Volcano plot of differential expression for Calcitriol versus DMSO control in trisomy 21 hiPSCs, with the Phase 8 target records labelled, including both MATR3 Ensembl gene IDs](figures/14b_C2_volcano_phase8_targets.png)

The C2 analysis found 62 genes with adjusted p < 0.05: 29 higher and 33 lower in the Calcitriol group. As in C1, the x-axis shows unshrunken log2 fold changes and the vertical lines are a visual guide only.

To reduce crowding, only the Phase 8 target records are labelled. The two overlapping MATR3 gene models keep their Ensembl IDs because they moved in opposite directions; see [Section 6.6](#66-the-two-matr3-gene-models) for why they should not be read as independent changes. The comparison rests on three replicates per group at a single time point. The original figure is [Supplementary S3](#108-supplementary-figures).

### 10.5 Sensitivity analysis: C1 with and without sample A3

![Scatter plot comparing C1 log2 fold changes with sample A3 included versus excluded for the 19,594 genes retained after prefiltering in both analyses](figures/25b_C1_A3_sensitivity_LFC_comparison_denominator.png)

Each point is one of the **19,594 genes retained after prefiltering in both C1 analyses** (labelled "genes tested in both" in the Phase 6 output). The plot compares each gene's MLE log2 fold change with A3 included and with A3 excluded. Across these genes the Pearson correlation was 0.548.

Of the significant genes, 25 were significant in both analyses, 1 only with A3 included and 190 only with A3 excluded. Of those 190, 181 are plotted. The other 9 passed prefiltering only in the analysis without A3, so they have no estimate with A3.

Removing A3 therefore changes the C1 results substantially. The A3-excluded analysis remains exploratory, because it has only two control replicates and the exclusion decision was informed by the QC results. It is not as reliable as the primary analysis, and neither analysis establishes a definitive C1 effect ([Section 6.3](#63-a3-sensitivity-analysis-c1)). The original figure's legend counted all 190 genes although only 181 are drawn. This version states the denominator explicitly. The original is [Supplementary S4](#108-supplementary-figures).

### 10.6 GSEA themes: C1 comparison

![Diverging bar chart counting all 248 significant C1 GSEA gene sets by theme and direction](figures/27b_C1_GSEA_theme_summary.png)

This chart summarises **all** 248 significant gene sets (BH-adjusted p < 0.05) from the primary C1 GSEA: 91 higher and 157 lower in the treatment group. Genes were ranked by the DESeq2 Wald statistic.

How the themes were assigned:
- A set counts as **histone-gene dominated** when at least 50% of its leading-edge genes are histone genes.
- Other sets were grouped by fixed keyword rules on the set name. Sets that matched no rule are counted as "Other".
- Sets named for a viral protein or a host–pathogen process are grouped with the infection-labelled sets. In C1 this applies to "Nuclear import of Rev protein" and "Interactions of Rev with host cellular proteins", where Rev is an HIV-1 protein, and "Transport of Ribonucleoproteins into the Host Nucleus", an influenza pathway. Their leading-edge genes are host nuclear-pore proteins, shared with their explicitly viral sibling pathways such as "Rev-mediated nuclear export of HIV RNA". The grouping therefore follows each pathway's viral context, not the identity of its leading-edge genes. Like every theme here, it is an approximate, keyword-based grouping.
- Sets whose names or leading-edge genes do not point clearly to one theme were left in "Other" rather than forced into one. These include helicase activity, which mixes RNA and DNA helicases, and septin and tubulin-folding sets.
- Every assignment is listed in [gsea_theme_assignments.csv](tables/gsea_theme_assignments.csv).

**These themes are approximate groupings for presentation, not definitive biological classifications.** The 50% histone threshold is a chosen cut-off. [gsea_histone_threshold_sensitivity.csv](tables/gsea_histone_threshold_sensitivity.csv) shows how many sets it captures: 108, 104 and 101 C1 sets at 40%, 50% and 60%, and 89, 78 and 69 C2 sets. Sets just below the cut-off can still contain many histone genes; for example, C2 "nucleosome organization" has 49% and is counted under chromatin and epigenetic regulation.

104 of the 157 "lower in treatment" sets are histone-gene dominated. These include nucleosome, chromatin, infection and disease sets that share the same histone genes, so they reflect one overlapping signal rather than many independent findings. Among the named themes, the most frequent "higher in treatment" themes were infection, immune and disease-labelled sets (23) and RNA processing, splicing and transport (18 sets). A further 41 "higher in treatment" sets matched no theme rule. The infection and disease labels come from the pathway databases and do not indicate infection in these cells.

These results are hypothesis-generating and do not show that 5-OXO-ETE activates or inhibits any pathway. The full plot of the top sets per database is [Supplementary S5](#108-supplementary-figures).

### 10.7 GSEA themes: C2 comparison

![Diverging bar chart counting all 347 significant C2 GSEA gene sets by theme and direction](figures/30b_C2_GSEA_theme_summary.png)

The same summary for C2, with the same theme rules: 347 significant gene sets, 261 higher and 86 lower in the Calcitriol group.

- **Higher in treatment:** histone-gene dominated sets (78), cell cycle, mitosis and chromosome organisation (62), and DNA replication and repair (40).
- **Lower in treatment:** membrane channels, transporters and receptors (40), and extracellular matrix, collagen and adhesion (15).

Many of these sets overlap through shared genes, so the counts overstate the number of distinct signals. These associations are hypothesis-generating and do not establish a causal effect of Calcitriol. Cell-cycle and DNA-repair enrichment, for example, does not by itself show a change in proliferation. The full plot is [Supplementary S6](#108-supplementary-figures).

### 10.8 Supplementary figures

The original versions are kept unchanged, for reference and for full detail.

| | Figure | Notes |
|---|---|---|
| S1 | [Gene-level PCA (original)](figures/11_gene_level_pca.png) | Same data as Section 10.2; groups distinguished by colour only. |
| S2 | [C1 volcano (original)](figures/13_C1_volcano.png) | Labels the 12 most significant genes. |
| S3 | [C2 volcano (original)](figures/14_C2_volcano.png) | Labels the 12 most significant genes; MATR3 ENSG00000280987 identified by ID. |
| S4 | [C1 A3 sensitivity (original)](figures/25_C1_A3_sensitivity_LFC_comparison.png) | Legend count of 190 "without A3 only" genes includes 9 that are not plotted (see Section 10.5). |
| S5 | [C1 GSEA, full lollipop plot](figures/27_C1_GSEA.png) | Up to six significant sets per database and direction, with normalised enrichment scores. |
| S6 | [C2 GSEA, full lollipop plot](figures/30_C2_GSEA.png) | As S5, for C2. |

## 11. References

1. Edgar R, Domrachev M, Lash AE (2002). Gene Expression Omnibus: NCBI gene expression and hybridization array data repository. *Nucleic Acids Research* 30(1):207–210. https://doi.org/10.1093/nar/30.1.207
2. Barrett T, Wilhite SE, Ledoux P, et al. (2013). NCBI GEO: archive for functional genomics data sets—update. *Nucleic Acids Research* 41(D1):D991–D995. https://doi.org/10.1093/nar/gks1193
3. Liu J, Chen S, Huang G, et al. (2024). Trisomy 21-driven metabolite alterations are linked to cellular injuries in Down syndrome. *Cellular and Molecular Life Sciences* 81(1):112. https://doi.org/10.1007/s00018-024-05127-0
4. Kim D, Paggi JM, Park C, et al. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology* 37(8):907–915. https://doi.org/10.1038/s41587-019-0201-4
5. Pertea M, Pertea GM, Antonescu CM, et al. (2015). StringTie enables improved reconstruction of a transcriptome from RNA-seq reads. *Nature Biotechnology* 33(3):290–295. https://doi.org/10.1038/nbt.3122
6. Cunningham F, Achuthan P, Akanni W, et al. (2019). Ensembl 2019. *Nucleic Acids Research* 47(D1):D745–D751. https://doi.org/10.1093/nar/gky1113
7. Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15(12):550. https://doi.org/10.1186/s13059-014-0550-8
8. Leinonen R, Sugawara H, Shumway M; International Nucleotide Sequence Database Collaboration (2011). The Sequence Read Archive. *Nucleic Acids Research* 39(Database issue):D19–D21. https://doi.org/10.1093/nar/gkq1019
9. R Core Team (2025). *R: A Language and Environment for Statistical Computing.* R Foundation for Statistical Computing, Vienna, Austria. https://www.R-project.org/
10. Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084–2092. https://doi.org/10.1093/bioinformatics/bty895
11. Yu G, Wang LG, Han Y, He QY (2012). clusterProfiler: an R package for comparing biological themes among gene clusters. *OMICS: A Journal of Integrative Biology* 16(5):284–287. https://doi.org/10.1089/omi.2011.0118
12. Wu T, Hu E, Xu S, et al. (2021). clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2(3):100141. https://doi.org/10.1016/j.xinn.2021.100141
13. Yu G, He QY (2016). ReactomePA: an R/Bioconductor package for reactome pathway analysis and visualization. *Molecular BioSystems* 12(2):477–479. https://doi.org/10.1039/C5MB00663E
14. Korotkevich G, Sukhov V, Budin N, et al. (2016). Fast gene set enrichment analysis. *bioRxiv* 060012 (preprint). https://doi.org/10.1101/060012
15. Subramanian A, Tamayo P, Mootha VK, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proceedings of the National Academy of Sciences USA* 102(43):15545–15550. https://doi.org/10.1073/pnas.0506580102
16. McKinney W (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61. https://doi.org/10.25080/Majora-92bf1922-00a
17. Hunter JD (2007). Matplotlib: a 2D graphics environment. *Computing in Science & Engineering* 9(3):90–95. https://doi.org/10.1109/MCSE.2007.55
18. Pedregosa F, Varoquaux G, Gramfort A, et al. (2011). Scikit-learn: machine learning in Python. *Journal of Machine Learning Research* 12:2825–2830. https://jmlr.org/papers/v12/pedregosa11a.html
19. Huber W, Carey VJ, Gentleman R, et al. (2015). Orchestrating high-throughput genomic analysis with Bioconductor. *Nature Methods* 12(2):115–121. https://doi.org/10.1038/nmeth.3252
20. Rainer J, Gatto L, Weichenberger CX (2019). ensembldb: an R package to create and use Ensembl-based annotation resources. *Bioinformatics* 35(17):3151–3153. https://doi.org/10.1093/bioinformatics/btz031
21. UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* 53(D1):D609–D617. https://doi.org/10.1093/nar/gkae1010
22. Ashburner M, Ball CA, Blake JA, et al. (2000). Gene Ontology: tool for the unification of biology. *Nature Genetics* 25(1):25–29. https://doi.org/10.1038/75556
23. Gene Ontology Consortium, Aleksander SA, Balhoff J, et al. (2023). The Gene Ontology knowledgebase in 2023. *Genetics* 224(1):iyad031. https://doi.org/10.1093/genetics/iyad031
24. Kanehisa M, Goto S (2000). KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic Acids Research* 28(1):27–30. https://doi.org/10.1093/nar/28.1.27
25. Kanehisa M, Furumichi M, Sato Y, et al. (2025). KEGG: biological systems database as a model of the real world. *Nucleic Acids Research* 53(D1):D672–D677. https://doi.org/10.1093/nar/gkae909
26. Milacic M, Beavers D, Conley P, et al. (2024). The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Research* 52(D1):D672–D678. https://doi.org/10.1093/nar/gkad1025
27. Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B (Methodological)* 57(1):289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
28. Harris CR, Millman KJ, van der Walt SJ, et al. (2020). Array programming with NumPy. *Nature* 585(7825):357–362. https://doi.org/10.1038/s41586-020-2649-2

### Data sources and online resources (links checked 3 December 2026)

- NCBI GEO: [GSE213410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213410), supplementary file `GSE213410_transcripts.readcount.txt.gz`; original study [PubMed 38433139](https://pubmed.ncbi.nlm.nih.gov/38433139/)
- NCBI BioProject and SRA: [PRJNA880672](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA880672); run metadata saved in [sra_runinfo_PRJNA880672.csv](../../data/metadata/sra_runinfo_PRJNA880672.csv)
- Ensembl release 97 (GRCh38.p12): https://ftp.ensembl.org/pub/release-97/ — GTF for Phases 5–6; core database and protein FASTA for Phase 8 (retrieved 26 November 2026); Ensembl 97 EnsDb (AnnotationHub AH73881) for Phase 7 ID mapping
- UniProtKB release 2026_04: https://www.uniprot.org/ — accessed through the UniProt REST API (https://www.uniprot.org/help/api) on 26 November 2026
- Gene Ontology: https://geneontology.org/ — through org.Hs.eg.db 3.22.0 and GO.db 3.22.0 (GO source date 22 July 2025)
- KEGG: https://www.kegg.jp/kegg/ — queried live through the KEGG REST service on 24 November 2026
- Reactome: https://reactome.org/ — through reactome.db 1.95.0
- Read alignment and quantification by the data submitters (not run in this project): HISAT2 https://daehwankimlab.github.io/hisat2/ ; StringTie https://github.com/gpertea/stringtie
- R 4.5.1 and Bioconductor 3.22 packages: [DESeq2](https://bioconductor.org/packages/DESeq2/) 1.50.2, [apeglm](https://bioconductor.org/packages/apeglm/) 1.32.0, [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/) 4.18.4, [ReactomePA](https://bioconductor.org/packages/ReactomePA/) 1.54.0, [fgsea](https://bioconductor.org/packages/fgsea/) 1.36.2, [enrichplot](https://bioconductor.org/packages/enrichplot/) 1.30.5, [EnhancedVolcano](https://bioconductor.org/packages/EnhancedVolcano/) 1.28.2, [ensembldb](https://bioconductor.org/packages/ensembldb/) 2.34.0, [AnnotationHub](https://bioconductor.org/packages/AnnotationHub/) 3.99.6, [org.Hs.eg.db](https://bioconductor.org/packages/org.Hs.eg.db/) 3.22.0, [GO.db](https://bioconductor.org/packages/GO.db/) 3.22.0, [reactome.db](https://bioconductor.org/packages/reactome.db/) 1.95.0, [KEGGREST](https://bioconductor.org/packages/KEGGREST/) 1.50.0
- CRAN packages used for Phase 6 figures: [ggplot2](https://CRAN.R-project.org/package=ggplot2) 4.0.4, [pheatmap](https://CRAN.R-project.org/package=pheatmap) 1.0.13

Versions are taken from [phase6_environment.csv](../../results/tables/phase6_environment.csv), [phase7_database_versions.csv](../../results/tables/phase7_database_versions.csv) and [PHASE7_REPORT.md](../../results/PHASE7_REPORT.md).

## 12. Conclusion

This project provided practical experience in the analysis of RNA-sequencing data, from the supplied transcript count estimates through quality control, differential expression and functional enrichment to the annotation and cautious interpretation of selected genes.

**Relative strength of the two comparisons.**
- **C2 is better supported than C1.** All six C2 samples passed quality control, and the C2 result does not depend on excluding a sample.
- **C2 still has limits.** It rests on three replicates per group at a single time point. Its groups do not separate on the first two principal components. No ORA term was significant. Some of its strongest results involve overlapping gene models, such as the two MATR3 records.
- **C1 remains unresolved,** because its results change substantially depending on whether the QC outlier A3 is included ([Section 6.3](#63-a3-sensitivity-analysis-c1)).

Both comparisons are hypothesis-generating.

It also demonstrated the importance of sample quality control, appropriate experimental comparisons, annotation consistency and provenance, reproducibility and cautious interpretation of computational results.

The work represents an independent educational reanalysis of publicly available data and forms part of my developing portfolio in bioinformatics and computational biology.

---

**Project status:** Eight analytical phases completed, including Phase 8 gene annotation, functional annotation and biological interpretation.<br>
**Next step:** Continue developing practical bioinformatics projects and research skills.
