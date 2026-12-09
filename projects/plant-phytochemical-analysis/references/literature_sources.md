# Literature sources: Phase 1

This file lists the primary sources used to curate the Phase 1 phytochemical evidence
table (`data/processed/phytochemical_evidence_table.csv`). For each source it records
what was actually read, so that every entry in the table can be traced to a source and
an access level.

All sources were retrieved on **9 December 2026**.

| ID | Source | Plant / part | Compounds curated | Text reviewed |
|---|---|---|---|---|
| S1 | Liang et al. (2013) | *Helianthus annuus*, ray and disc florets | HA01 | Abstract reviewed; Supporting Information reviewed in part; full text unavailable |
| S2 | Bai et al. (2023) | *Helianthus annuus*, flower heads | HA02 | Abstract reviewed; full text unavailable |
| S3 | Sumathy et al. (2011) | *Ixora coccinea*, flowers | IC01–IC07 | Full text |

## S1. Liang et al. (2013): sunflower florets

Liang Q, Cui J, Li H, Liu J, Zhao G. (2013). Florets of sunflower (*Helianthus annuus*
L.): potential new sources of dietary fiber and phenolic acids. *Journal of Agricultural
and Food Chemistry* 61(14):3435–3442.

- DOI: [10.1021/jf400569a](https://doi.org/10.1021/jf400569a)
- PMID: [23510166](https://pubmed.ncbi.nlm.nih.gov/23510166/)
- **Access:** abstract reviewed (retrieved through the NCBI E-utilities API). The full
  text is unavailable: the article is closed access, and OpenAlex and Europe PMC list no
  open-access or author-manuscript copy (checked 9 December 2026).
- **What the abstract reports:** ray florets and disc florets were analysed separately.
  Sixteen phenolic compounds (nine free, eight bound) were identified by
  RP-HPLC-DAD/ESI-TOF-MS. 1,5-di-O-caffeoylquinic acid was the predominant free
  phenolic compound in both floret types.
- **Supporting Information (reviewed in part; not the full article):** an 18-page
  scanned PDF of figures, freely available from ACS's Figshare repository under
  CC BY-NC 4.0: [doi:10.1021/jf400569a.s019](https://doi.org/10.1021/jf400569a.s019)
  (file `jf400569a_si_019.pdf`, MD5 `8ed1b8e32d0d9be92b5362327bc39572`). The ACS
  website itself could not be accessed by automated means. Eight pages were reviewed:
  Figure S1 (structures), Figures S2-1, S2-9 to S2-12 and S2-16 (UV and MS spectra),
  and Figure S3 (chromatograms). The remaining spectra pages (compounds 2–8 and 13–15)
  were not reviewed.
  - Figure S1 lists 1,5-di-O-caffeoylquinic acid as **compound 10**, alongside
    3,4-, 3,5- and 4,5-di-O-caffeoylquinic acid (compounds 9, 11 and 12).
  - Figure S3 shows compound 10 in the **free** phenolic chromatograms of both ray
    florets (A) and disc florets (B), but not in the bound-phenolic chromatograms (C, D).
    Compound 8 is labelled in both the free and the bound chromatograms. This explains
    how nine free and eight bound compounds add up to sixteen.
  - Figure S2-10 (compound 10) shows a UV maximum at 328 nm and a negative-mode
    full-scan ion at m/z 515.1295. Compounds 9, 11 and 12 show the same nominal ion
    (m/z 515.1289–515.1302) and similar UV spectra (maxima 323–326 nm).
  - The Supporting Information refers compound assignments to Tables 6 and 7 of the
    main article.
- **Not available from the abstract or Supporting Information:** extraction solvent and
  procedure, reference standards, quantities, and how the 1,5-isomer was distinguished
  from the other dicaffeoylquinic acid isomers. These would require the full text.

## S2. Bai et al. (2023): sunflower flower heads

Bai J, Piao X, Wang Y, Cheng X, Feng M, Wang Y, Fu R, Zhao J, Yu S, Li Z, Wang L,
Huang J, Wang J. (2023). Seven undescribed compounds from the flower heads of
*Helianthus annuus* L. *Phytochemistry* 211:113712.

- DOI: [10.1016/j.phytochem.2023.113712](https://doi.org/10.1016/j.phytochem.2023.113712)
- PMID: [37160194](https://pubmed.ncbi.nlm.nih.gov/37160194/)
- **Access:** abstract reviewed (retrieved through the NCBI E-utilities API). The full
  text is unavailable: the article is closed access, and OpenAlex and Europe PMC list no
  open-access or author-manuscript copy (checked 9 December 2026).
- **What the abstract reports:** seven previously undescribed compounds, including
  annuolide A-15-O-β-D-glucopyranoside (compound 6), and eighteen known compounds were
  obtained from a water extract of the flower heads. Their structures were elucidated
  from spectroscopic analyses. Sixteen of these compounds were tested for their effect
  on NO release in MH-S cells. Compound 6 significantly inhibited NO secretion at
  12.5 µM (P < 0.05) and 25 µM (P < 0.01), dose-dependently. Compound 18 inhibited NO
  secretion at 25 µM (P < 0.05). The abstract does not name compound 18, so it is not
  curated.
- **Not available from the abstract:** the specific spectroscopic techniques, the
  cell-stimulation conditions, IC50 values and cell-viability controls.

## S3. Sumathy et al. (2011): *Ixora coccinea* flowers

Sumathy H, Sangeetha J, Vijayalakshmi K. (2011). Chromatographic fingerprint analysis
of *Ixora coccinea* methanolic flower extract. *International Journal of Pharmaceutical
Sciences and Drug Research* 3(4):327–330. ISSN 0975-248X.

- DOI: not printed in the article. PMID: not reported.
- Full text (PDF): https://ijpsdronline.com/index.php/journal/article/download/483/442
- **Access:** full text (four pages) reviewed.
- **Plant material:** flowers from a local commercial source in Chennai, India,
  authenticated by a named botanist. A herbarium specimen was prepared, but no voucher
  number is given.
- **Extraction:** the flowers were shade-dried, powdered and extracted successively with
  petroleum ether, ethyl acetate and methanol (hot continuous, Soxhlet). The curated
  compounds come from the **methanol** extract.
- **HPLC:** C18 (ODS) column (250 × 4.6 mm), mobile phase reported as "0.5% aqueous
  solution of methanol" at 1 mL/min, UV detection at 254 nm. Peaks were assigned to
  biochanin A (printed "Biochin A"), myricetin, quercetin, rutin, daidzein (printed
  "Diadzein" in the abstract) and formononetin. The use of reference standards for HPLC
  is not described.
- **HPTLC:** silica gel 60 F254, chloroform:methanol (95:5), scanned at 535 nm, run
  alongside an ursolic acid standard (Rf 0.53; extract peak Rf 0.54; reported content
  1.45%).
- **GC-MS:** 24 compounds were listed from library matching. They were **not** carried
  into the evidence table (see the Phase 1 review, Section 5.3).
- **Bioassays:** none were performed.
- **Points noted during review:**
  - The reported HPLC percentages do not follow the peak areas.
  - The purity of the ursolic acid standard is reported inconsistently (99.09% in the
    text, 89.2% in Table 2).
  - The introduction's statement that *I. coccinea* has anti-inflammatory activity cites
    reference [2], which is a study of *Lagenaria siceraria* fruit. That statement is
    therefore not used as evidence here.

## Notes on use

- Article PDFs and abstracts are **not** redistributed in this repository. Retrieve them
  from the links above.
- These compounds are reported in the **published** studies. They have not been
  detected in any extract prepared by the author of this project.
