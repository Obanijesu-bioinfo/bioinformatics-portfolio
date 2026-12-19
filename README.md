# Adeyemi Obanijesu

### Bioinformatics | Computational Biology | Biochemistry

**Biochemistry Graduate | Developing Computational Research Skills**

I am a Biochemistry graduate from Ladoke Akintola University of Technology (LAUTECH), Nigeria, with a strong interest in bioinformatics and computational biology.

My interests span the application of computational, statistical and data-driven approaches to biological and biomedical research. I am particularly interested in understanding complex biological systems through the analysis of genomic, transcriptomic, proteomic and other molecular datasets.

This portfolio documents my academic background, practical bioinformatics training and independent computational research projects using publicly available biological datasets. It reflects my ongoing development in computational biology, scientific investigation and reproducible research.

## Academic Background

**B.Tech. Biochemistry**  
Ladoke Akintola University of Technology (LAUTECH), Nigeria  
2022–2026

- **Class of degree:** Second Class Upper
- **Professional affiliation:** Institute of Chartered Chemists of Nigeria (ICCON)

## Undergraduate Research

**Comparative Evaluation of the In Vitro Anti-Inflammatory Potential of *Helianthus annuus* and *Ixora coccinea* Floret Extracts**

My undergraduate research investigated the in vitro anti-inflammatory potential of sunflower (*Helianthus annuus*) and *Ixora coccinea* floret extracts.

Practical research activities included:

- Plant material preparation and methanolic extraction.
- Spectrophotometric measurements.
- Protein denaturation inhibition assay.
- Proteinase inhibition assay using trypsin.
- Biochemical and anti-nutritional-factor analysis.
- Concentration-dependent experimental investigations.

Experimental data were analysed using GraphPad Prism 9, including IC50 estimation and statistical comparisons using ANOVA and Tukey's multiple-comparison test.

## Bioinformatics Training

**Genomac Institute Inc.**  
Industrial Training | April–September 2025

My industrial training introduced me to bioinformatics methods and biological sequence analysis.

Areas covered included:

- DNA and protein sequence analysis.
- Sequence retrieval and database exploration using NCBI.
- Similarity searching using BLAST.
- FASTA sequence handling.
- Sequence alignment.
- Phylogenetic analysis.
- Practical use of Geneious and VMD.
- Introduction to R for biological data analysis.

## Featured Computational Research

### Selected Research Outputs

**RNA-seq Differential Expression — GSE213410 (C2 comparison)**

![C2 differential expression volcano plot](projects/rnaseq-gse213410-case-study/figures/14b_C2_volcano_phase8_targets.png)

**Comparative Cytochrome c Sequence Analysis — Neighbor-Joining Tree**

![Cytochrome c Neighbor-Joining phylogenetic tree](projects/comparative-protein-sequence-analysis/results/figures/cytochrome_c_nj_tree_revised.png)

---

### 1. RNA-seq Analysis of GSE213410: 5-OXO-ETE and Calcitriol

**Project type:** Independent educational computational reanalysis of public RNA-seq data from GEO dataset GSE213410.  
**Dataset:** NCBI Gene Expression Omnibus — [GSE213410](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213410)

This case study investigates gene-expression patterns in two separate experimental comparisons involving human stem-cell models.

**Methods and workflow**

- Dataset exploration and quality assessment.
- Sample metadata organisation.
- Transcript-to-gene aggregation.
- Differential gene-expression analysis.
- Functional enrichment and pathway investigation.
- Biological interpretation and annotation review.
- Reproducibility checks and documentation.

**Tools:** R, DESeq2, clusterProfiler, ReactomePA, fgsea, Python, pandas, Matplotlib and Git.

**Key findings and interpretation:** The analysis identified differences in the strength and interpretability of the two experimental comparisons. The C1 comparison remains unresolved, and the exploratory analysis excluding sample A3 is treated as a sensitivity analysis rather than definitive evidence. The work also examines technical and annotation-related limitations that affect biological interpretation.

**Important scope limitation:** The project uses transcript-level count estimates supplied with the GEO dataset. Raw sequencing reads were not independently aligned or quantified.

- [Full case study](projects/rnaseq-gse213410-case-study/README.md)
- [Projects index](projects/README.md)
- [Case-study figures](projects/rnaseq-gse213410-case-study/figures/)

### 2. Comparative Sequence Analysis of Cytochrome c Across Five Vertebrates

**Project type:** Independent computational research case study using public NCBI RefSeq protein records  
**Species:** Human, chimpanzee, mouse, chicken and zebrafish  
**Status:** Analysis complete (exploratory)

This project examines cytochrome c sequence conservation across five vertebrate species and explores the evolutionary relationships suggested by a distance-based gene tree.

**Methods and workflow**

- Candidate protein retrieval and record curation.
- RefSeq annotation and sequence-checksum assessment.
- Zebrafish orthology investigation.
- Multiple sequence alignment using Clustal Omega 1.2.2.
- Per-position conservation and pairwise identity analysis.
- Poisson-corrected Neighbor-Joining analysis with 1,000 bootstrap replicates.
- Validation, correction history and reproducibility documentation.

**Tools:** Python, Biopython, NumPy, pandas, Matplotlib, Clustal Omega and Git.

**Key findings:** 86 of 105 alignment positions (81.9%) were fully conserved across the five sequences, while 19 positions were variable. Of the 19 variable alignment positions, 10 were parsimony-informative. All 15 key residues listed by [Zaidi et al. (2014)](projects/comparative-protein-sequence-analysis/README.md#9-conservation-analysis) were conserved across the five selected sequences. The human and chimpanzee sequences were identical. The unrooted Neighbor-Joining tree separated human, chimpanzee and mouse from chicken and zebrafish, with moderate bootstrap support (72.4%).

**Interpretation and limitations:** This is an exploratory gene-level analysis of five selected sequences, not a definitive species phylogeny. The identical human and chimpanzee sequences explain their 100% bootstrap grouping; this is not independent evidence. The analysis does not test or establish differences in evolutionary rates. Database disagreement concerning zebrafish orthology is documented as a limitation.

- [Full case study](projects/comparative-protein-sequence-analysis/README.md)
- [Final Neighbor-Joining tree](projects/comparative-protein-sequence-analysis/results/figures/cytochrome_c_nj_tree_revised.png)
- [Phylogenetic analysis report](projects/comparative-protein-sequence-analysis/reports/phase8_nj_tree_report.md)

## Technical Skills

My experience comes from a combination of undergraduate laboratory research, practical bioinformatics training and independent computational projects. Proficiency varies across tools and methods.

| Area | Tools and methods | Source of experience |
|---|---|---|
| Biological databases | NCBI, Ensembl, UniProtKB | Training and computational projects |
| Sequence analysis | BLAST, FASTA, Clustal Omega | Training and Project 2 |
| Phylogenetic analysis | Neighbor-Joining, bootstrap resampling, Biopython | Training and Project 2 |
| Bioinformatics software | Geneious, VMD | Practical training |
| Programming and data analysis | R, Python | Training and computational projects |
| RNA-seq analysis | DESeq2 | Project 1 |
| Functional enrichment | clusterProfiler, ReactomePA, fgsea | Project 1 |
| Data handling and visualisation | pandas, NumPy, Matplotlib | Projects 1 and 2 |
| Version control | Git, GitHub | Portfolio projects |
| Experimental biochemistry | Spectrophotometry, protein denaturation and proteinase inhibition assays | Undergraduate research |

## Research Interests

My research interests span bioinformatics, computational biology and the application of computational methods to biological and biomedical research. Areas of interest include:

- **Genomics and Functional Genomics:** Genome analysis, gene regulation, gene expression and functional interpretation of genomic data.
- **Transcriptomics and RNA Biology:** RNA-seq analysis, differential gene expression, transcript regulation and biological pathway analysis.
- **Computational and Structural Biology:** Protein sequence analysis, molecular structure, protein function, molecular interactions and evolutionary conservation.
- **Systems Biology and Network Biology:** Biological pathway analysis, molecular interaction networks and integration of multi-omics data.
- **Evolutionary Bioinformatics:** Comparative sequence analysis, molecular evolution, phylogenetics and evolutionary relationships.
- **Biomedical and Cancer Bioinformatics:** Computational investigation of disease-associated molecular changes, cancer genomics and potential molecular biomarkers.
- **Computational Drug Discovery:** Molecular docking, virtual screening, structure-based drug discovery and computational evaluation of potential therapeutic compounds.
- **Immunoinformatics:** Computational analysis of immune-related proteins, antigen prediction and immune-response modelling.
- **Single-Cell and Multi-Omics Analysis:** Computational analysis and integration of complex biological datasets to investigate cellular heterogeneity and molecular mechanisms.

I am open to interdisciplinary research opportunities where computational approaches can help answer important questions in molecular biology, biotechnology and biomedical science.

## Academic Direction

I intend to pursue postgraduate research in Bioinformatics, Computational Biology or a closely related discipline.

I am interested in interdisciplinary research that combines biological knowledge, computational methods, statistical analysis and data-driven approaches to investigate complex biological and biomedical questions.

My goal is to continue developing the technical, analytical and research skills required to contribute meaningfully to computational and interdisciplinary life-science research.

## Contact

- **Email:** adeyemidave6@gmail.com
- **GitHub:** [Obanijesu-bioinfo](https://github.com/Obanijesu-bioinfo)
- **Research portfolio:** [bioinformatics-portfolio](https://github.com/Obanijesu-bioinfo/bioinformatics-portfolio)

---

This portfolio documents my development in computational biology through practical analysis, transparent methodology, scientific interpretation and reproducible research.
