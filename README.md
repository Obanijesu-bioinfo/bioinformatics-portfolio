# Adeyemi Obanijesu

### Bioinformatics | Computational Biology | Biochemistry

**Biochemistry Graduate | Developing Computational Research Skills**

I am a Biochemistry graduate from Ladoke Akintola University of Technology (LAUTECH), Nigeria, interested in applying computational approaches to biological research.

My academic and practical experience spans experimental biochemistry, molecular biology, biological sequence analysis and computational analysis of gene-expression data. My research interests include genomics, transcriptomics, functional genomics and protein bioinformatics.

This portfolio presents my research experience, practical bioinformatics training and computational research projects.

**Contents:** [Academic Background](#academic-background) · [Undergraduate Research](#undergraduate-research) · [Bioinformatics Training](#bioinformatics-training) · [Featured Computational Research](#featured-computational-research) · [Technical Skills](#technical-skills) · [Research Interests](#research-interests) · [Academic Direction](#academic-direction)

## Academic Background

**B.Tech. Biochemistry**<br>
Ladoke Akintola University of Technology (LAUTECH), Nigeria<br>
2022–2026

- **Class of degree:** Second Class Upper
- **Professional affiliation:** Institute of Chartered Chemists of Nigeria (ICCON)

## Undergraduate Research

**Comparative Evaluation of the In Vitro Anti-Inflammatory Potential of *Helianthus annuus* and *Ixora coccinea* Floret Extracts**

My undergraduate research investigated the in vitro anti-inflammatory potential of sunflower (*Helianthus annuus*) and *Ixora coccinea* floret extracts.

Practical research activities included:

- plant material preparation and methanolic extraction;
- spectrophotometric measurements;
- a protein denaturation inhibition assay;
- a proteinase inhibition assay using trypsin;
- biochemical and anti-nutritional-factor analysis;
- concentration-dependent experimental investigations.

Experimental data were analysed using GraphPad Prism 9, including IC50 estimation and statistical comparisons using ANOVA and Tukey's multiple-comparison test.

## Bioinformatics Training

**Genomac Institute Inc.**<br>
Industrial Training | April–September 2025

During my industrial training, I gained theoretical knowledge and hands-on practical experience in bioinformatics and biological sequence analysis.

Areas covered:

- DNA and protein sequence analysis;
- sequence retrieval and database exploration using NCBI;
- similarity searching using BLAST;
- FASTA sequence handling;
- sequence alignment;
- phylogenetic analysis;
- practical use of Geneious and VMD;
- an introduction to R for biological data analysis.

## Featured Computational Research

### RNA-seq Analysis of GSE213410: 5-OXO-ETE and Calcitriol

**Project type:** Educational reanalysis of publicly available transcriptomic data<br>
**Dataset:** NCBI Gene Expression Omnibus (GEO), [GSE213410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213410)

This project investigates gene-expression patterns in two separate experimental comparisons involving human stem-cell models.

The workflow covers:

- dataset exploration and quality assessment;
- sample metadata organisation;
- transcript-to-gene aggregation;
- differential gene-expression analysis;
- functional enrichment analysis;
- pathway investigation;
- biological interpretation and annotation review;
- reproducibility checks and documentation.

**Tools:** R, DESeq2, clusterProfiler, ReactomePA, fgsea, Python, pandas, Matplotlib and Git.

The analysis examines methodological limitations, sample quality concerns and the interpretation of uncertain findings. The C1 comparison remains unresolved. The exploratory analysis excluding sample A3 is a sensitivity analysis, not definitive evidence.

The project uses transcript-level count estimates supplied with the GEO dataset. Raw sequencing reads were not independently aligned or quantified.

- **[Full case study](projects/rnaseq-gse213410-case-study/README.md):** research questions, methods, findings, limitations and an evidence map.
- **[Projects index](projects/README.md):** a summary of the case study and its analytical stages.
- **[Case-study figures](projects/rnaseq-gse213410-case-study/figures/):** quality control, differential expression, sensitivity and enrichment figures.

### Cytochrome c Sequence Conservation Across Five Vertebrates

**Project type:** Independent computational research case study using public NCBI RefSeq protein records<br>
**Species:** Human, chimpanzee, mouse, chicken and zebrafish<br>
**Status:** Analysis complete (exploratory)

This project compares the mitochondrial protein cytochrome c across five vertebrate species to examine sequence conservation and the relationships suggested by a distance-based gene tree. No sequences were generated experimentally; the analysis uses five selected, publicly available NCBI RefSeq protein records.

The workflow covers:

- candidate retrieval from NCBI and record auditing (annotation, RefSeq status and sequence checksums);
- selection of one RefSeq protein per species, including a documented orthology investigation for zebrafish;
- multiple sequence alignment with Clustal Omega 1.2.2;
- per-position conservation and pairwise identity analysis;
- a Poisson-corrected Neighbor-Joining gene tree with 1,000 bootstrap replicates;
- validation, correction history and reproducibility documentation.

**Tools:** Python, Biopython, NumPy, pandas, Matplotlib, Clustal Omega and Git.

**Observations.** 86 of 105 alignment positions (81.9%) are fully conserved across the five sequences; 19 positions are variable, of which 10 are parsimony-informative. All 15 previously described key residues of cytochrome c are conserved, and the human and chimpanzee sequences are identical. The unrooted Neighbor-Joining tree separates human, chimpanzee and mouse from chicken and zebrafish, with moderate bootstrap support (72.4%).

**Interpretation and limits.** This is an exploratory gene-level analysis of five selected sequences, not a definitive species phylogeny. The 100% bootstrap grouping of human and chimpanzee follows from their identical sequences and is not independent evidence. The analysis does not test or establish differences in evolutionary rates. Zebrafish *cycsb* was selected after a documented orthology investigation, and disagreement among database resources is recorded as a limitation.

- **[Full case study](projects/comparative-protein-sequence-analysis/README.md):** research question, data provenance, methods, results, limitations and reproducibility instructions.
- **[Final Neighbor-Joining tree](projects/comparative-protein-sequence-analysis/results/figures/cytochrome_c_nj_tree_revised.png):** zebrafish-rooted display of the unrooted gene tree with bootstrap support.
- **[Phylogenetic analysis report](projects/comparative-protein-sequence-analysis/reports/phase8_nj_tree_report.md):** validation checks, bootstrap audit and correction history.

## Technical Skills

Experience varies by area. Some skills come from practical training, some from computational project work in this portfolio, and some from undergraduate laboratory research. The table identifies the main source of experience for each area; practical proficiency varies by tool and workflow.

| Area | Tools and methods | Main source of experience |
|---|---|---|
| Biological databases | NCBI, Ensembl, UniProtKB | Practical training (NCBI); RNA-seq case study (Ensembl, UniProtKB); cytochrome c case study (NCBI RefSeq and Gene, Ensembl) |
| Sequence analysis | BLAST, FASTA, multiple sequence alignment (Clustal Omega) | Practical training; cytochrome c case study |
| Phylogenetic analysis | Distance-based Neighbor-Joining, bootstrap resampling (Biopython) | Practical training; cytochrome c case study |
| Bioinformatics software | Geneious, VMD | Practical training |
| Programming and data analysis | R, Python | Practical training (introductory R); RNA-seq case study; cytochrome c case study |
| RNA-seq analysis | DESeq2 | RNA-seq case study |
| Functional enrichment | clusterProfiler, ReactomePA, fgsea | RNA-seq case study |
| Data handling and visualisation | pandas, NumPy, Matplotlib | RNA-seq case study; cytochrome c case study |
| Version control | Git, GitHub | This portfolio |
| Experimental biochemistry | Spectrophotometry; protein denaturation and proteinase inhibition assays | Undergraduate research |

## Research Interests

1. Transcriptomics and Functional Genomics
2. Protein Bioinformatics and Structural Biology
3. Computational Drug Discovery
4. Immunoinformatics

## Academic Direction

I intend to pursue postgraduate research in Bioinformatics, Computational Biology or a closely related discipline, particularly in genomics, transcriptomics and molecular-level investigation of biological systems.

I am interested in research environments that combine biological knowledge, computational methods and rigorous scientific investigation.

---

This portfolio documents research work with transparent methodology and attention to reproducibility.
