# Comparative In Silico Investigation of Potential Anti-Inflammatory Phytochemicals from *Helianthus annuus* and *Ixora coccinea*

**Author:** Adeyemi Obanijesu  
**Project type:** Independent computational research case study using published phytochemical literature  
**Status:** Phase 1 (literature review and phytochemical evidence curation): initial curation complete. Later phases not started.

**Contents:** [Research question](#1-research-question) · [Objectives](#2-objectives) · [Scope](#3-scope) · [Phases](#4-project-phases) · [Candidate compounds](#5-phase-1-candidate-compounds) · [Evidence strength](#6-evidence-strength-scale) · [Limitations](#7-limitations) · [Project structure](#8-project-structure) · [References](#9-references)

---

## 1. Research question

Which phytochemicals reported in the **flowers** of *Helianthus annuus* (sunflower) and
*Ixora coccinea* (jungle geranium) are suitable candidates for an in silico assessment of
potential anti-inflammatory interactions, how strong is the evidence that each compound
occurs in those flowers, and how do the two species' candidate sets compare?

This project generates **hypotheses**. Computational predictions in later phases will
not be treated as evidence of anti-inflammatory activity.

## 2. Objectives

1. Curate literature-reported phytochemicals from the flowers of both species, recording
   for each compound the plant part, extraction solvent, identification method and
   source (**Phase 1**).
2. Grade how reliably each compound's presence has been established, and keep evidence
   of presence separate from evidence of biological activity (**Phase 1**).
3. Distinguish direct experimental evidence from hypotheses (**Phase 1**).
4. In later phases, prepare chemical structures of the curated compounds and assess
   predicted interactions with justified inflammation-related protein targets.
5. Interpret any computational results cautiously and document their limitations.

## 3. Scope

**In scope for Phase 1**

- Flower material only (sunflower florets and flower heads; *Ixora* flowers), with each
  plant part recorded separately.
- Compounds named in three specified primary sources (see [References](#9-references)).
- Evidence grading and documentation of gaps.

**Out of scope for Phase 1**

- Molecular docking, structure retrieval, target selection and ADMET prediction.
- Leaf, stem, root, seed and fruit evidence.
- A systematic literature search. The candidate set is a small, deliberate starting
  point.
- Any laboratory analysis. The listed compounds are **literature reports** and have
  **not** been detected in any extract prepared by the author.

## 4. Project phases

| Phase | Content | Status |
|---|---|---|
| 1 | Literature review and phytochemical evidence curation | Initial curation complete |
| 2+ | Structure preparation, target selection, in silico interaction analysis, interpretation | Not started; to be planned once Phase 1 is reviewed |

The detailed Phase 1 review is in [`docs/phase_1_literature_review.md`](docs/phase_1_literature_review.md).

## 5. Phase 1 candidate compounds

Full records, with 21 fields per compound, are in
[`data/processed/phytochemical_evidence_table.csv`](data/processed/phytochemical_evidence_table.csv).

| ID | Species | Plant part | Compound | Extract | Identification | Evidence grade | Source |
|---|---|---|---|---|---|---|---|
| HA01 | *H. annuus* | Florets | 1,5-di-O-caffeoylquinic acid | Not reported in abstract or Supporting Information | RP-HPLC-DAD/ESI-TOF-MS | B | Liang et al. 2013 |
| HA02 | *H. annuus* | Flower heads | Annuolide A-15-O-β-D-glucopyranoside | Water | Isolation; spectroscopic structure elucidation | A | Bai et al. 2023 |
| IC01 | *I. coccinea* | Flowers | Myricetin | Methanol | HPLC (254 nm) | D | Sumathy et al. 2011 |
| IC02 | *I. coccinea* | Flowers | Quercetin | Methanol | HPLC (254 nm) | D | Sumathy et al. 2011 |
| IC03 | *I. coccinea* | Flowers | Rutin | Methanol | HPLC (254 nm) | D | Sumathy et al. 2011 |
| IC04 | *I. coccinea* | Flowers | Biochanin A | Methanol | HPLC (254 nm) | D | Sumathy et al. 2011 |
| IC05 | *I. coccinea* | Flowers | Daidzein | Methanol | HPLC (254 nm) | D | Sumathy et al. 2011 |
| IC06 | *I. coccinea* | Flowers | Formononetin | Methanol | HPLC (254 nm) | D | Sumathy et al. 2011 |
| IC07 | *I. coccinea* | Flowers | Ursolic acid | Methanol | HPTLC with reference standard | C | Sumathy et al. 2011 |

Among the source material reviewed so far, only one candidate (HA02) has an
inflammation-related measurement in its source: in vitro inhibition of NO secretion in
MH-S cells. For every other candidate,
anti-inflammatory potential is a **hypothesis** to be examined, not a finding.

## 6. Evidence-strength scale

The grade describes how reliably the compound's **presence in the stated plant part**
was established in the curated source. It does not grade biological activity.

| Grade | Definition |
|---|---|
| A | Isolated from the stated plant part; structure elucidated spectroscopically |
| B | Identified in an extract by LC with mass spectrometry, without isolation |
| C | Chromatographic match to a co-analysed reference standard, without spectral confirmation |
| D | Chromatographic peak assignment with no reference standard described and no spectral confirmation |

## 7. Limitations

- **Unequal evidence between species.** Both sunflower candidates have MS-based or
  spectroscopic evidence. All seven *Ixora* candidates come from one chromatographic
  fingerprinting study without MS or NMR confirmation, and six of them depend on HPLC
  retention time alone. Comparisons between the species must take this into account.
- **Partial source review for sunflower.** The abstracts of Liang et al. (2013) and
  Bai et al. (2023) were reviewed. The Supporting Information for Liang et al. was
  reviewed in part; it contains figures only and is not the full article. Neither full
  article was reviewed, because both are closed access. Fields marked "not reported in
  abstract" (or "...or Supporting Information") have not been checked against the full
  articles and may be reported there.
- **Single sources.** Each compound is currently supported by one source. HA02 was first
  described in 2023 and has not been independently confirmed.
- **Different extracts.** The candidates come from water (HA02), methanol (IC01–IC07) and
  unreviewed (HA01) extracts, which recover different compounds. Their presence cannot be
  generalised to other extraction methods.
- **Unreliable amounts.** The *Ixora* HPLC percentages are internally inconsistent and are
  not used.
- **Not a systematic review.** Many other reported constituents of both species are not
  included.
- **No link to the author's own extracts.** No compound in this table has been detected
  in an extract prepared by the author.
- **In silico predictions are not proof.** Any later docking can suggest possible binding
  only. It cannot establish anti-inflammatory activity.

## 8. Project structure

```
plant-phytochemical-analysis/
├── README.md
├── data/
│   ├── raw/                                 # Empty in Phase 1 (no datasets downloaded)
│   └── processed/
│       └── phytochemical_evidence_table.csv # Curated Phase 1 candidates
├── docs/
│   └── phase_1_literature_review.md         # Rationale, evidence grading, evidence vs hypotheses
├── references/
│   └── literature_sources.md                # Full citations and access record
├── results/                                 # Empty in Phase 1
└── scripts/                                 # Empty in Phase 1 (no code needed for curation)
```

The empty folders contain a `.gitkeep` placeholder so that Git tracks them.

## 9. References

1. Liang Q, Cui J, Li H, Liu J, Zhao G (2013). Florets of sunflower (*Helianthus annuus* L.): potential new sources of dietary fiber and phenolic acids. *Journal of Agricultural and Food Chemistry* 61(14):3435–3442. https://doi.org/10.1021/jf400569a (PMID [23510166](https://pubmed.ncbi.nlm.nih.gov/23510166/))
2. Bai J, Piao X, Wang Y, et al. (2023). Seven undescribed compounds from the flower heads of *Helianthus annuus* L. *Phytochemistry* 211:113712. https://doi.org/10.1016/j.phytochem.2023.113712 (PMID [37160194](https://pubmed.ncbi.nlm.nih.gov/37160194/))
3. Sumathy H, Sangeetha J, Vijayalakshmi K (2011). Chromatographic fingerprint analysis of *Ixora coccinea* methanolic flower extract. *International Journal of Pharmaceutical Sciences and Drug Research* 3(4):327–330. [Full text (PDF)](https://ijpsdronline.com/index.php/journal/article/download/483/442)

Access details for each source are in [`references/literature_sources.md`](references/literature_sources.md).
