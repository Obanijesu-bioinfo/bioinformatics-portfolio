# Phase 1: Literature review and phytochemical evidence curation

**Project:** Comparative In Silico Investigation of Potential Anti-Inflammatory
Phytochemicals from *Helianthus annuus* and *Ixora coccinea*
**Phase status:** Initial curation complete (9 December 2026)
**Output:** `data/processed/phytochemical_evidence_table.csv` (9 candidates)

---

## 1. Purpose

Phase 1 builds a traceable list of candidate compounds for later in silico work. For
each candidate it records **where the evidence comes from**, **how the compound was
identified**, and **how strong that evidence is**. Every entry depends on published
literature. No laboratory work, structure retrieval or molecular docking was carried
out in this phase.

## 2. Sources and how they were read

The three primary sources were specified at the start of the project and checked
individually (full citations in [`../references/literature_sources.md`](../references/literature_sources.md)):

| Source | Plant part | Text reviewed |
|---|---|---|
| Liang et al. (2013), *J Agric Food Chem* | *H. annuus* ray and disc florets | Abstract reviewed; Supporting Information reviewed in part; full text unavailable (closed access) |
| Bai et al. (2023), *Phytochemistry* | *H. annuus* flower heads | Abstract reviewed; full text unavailable (closed access) |
| Sumathy et al. (2011), *Int J Pharm Sci Drug Res* | *I. coccinea* flowers | Full text |

Both sunflower articles are closed access, and OpenAlex and Europe PMC list no
open-access copy (checked 9 December 2026). Their full texts were therefore unavailable,
and only the abstracts were reviewed. For Liang et al. (2013), the freely available
Supporting Information was also reviewed in part (Section 5.1). It contains figures
only and is not the full article. Where a detail is absent from the material reviewed,
the table says **"not reported in abstract"** (or "...or Supporting Information"),
followed by "(full text not reviewed)". This means the detail has not been checked; it
does not mean the paper omits it. For the *Ixora*
study, which was read in full, **"not reported"** means the article does not give the
detail.

This was **not** a systematic literature search. The candidate list is a deliberately
small starting set, so it cannot represent the full phytochemistry of either species.

## 3. Curation rules

1. **Only compounds named in the source are recorded.** No identification is inferred,
   added or "corrected" beyond what the source reports. Where the source misspells a
   name ("Biochin A", "Diadzein"), the printed form is kept in a separate column next to
   the standard name.
2. **Plant parts are kept separate.** Only flower material is used in this phase:
   sunflower florets (HA01) and sunflower flower heads (HA02) are recorded as separate
   evidence. No leaf, stem, root, seed or fruit evidence is included.
3. **The extraction solvent is recorded with each compound.** Water, methanol and other
   extracts are not treated as interchangeable.
4. **Identification is distinguished from structural confirmation.** Chromatographic
   peak assignment, LC-MS identification and spectroscopic structure elucidation are
   recorded as different levels of evidence (Section 4).
5. **Evidence that a compound is present is kept separate from evidence of activity.**
   The table records any bioassay done *in the same source* separately from the
   identification itself.
6. **Missing information is marked as missing.** Nothing is estimated or filled in from
   other sources.
7. **Literature reports are not the author's results.** None of these compounds has been
   detected in any extract prepared by the author of this project (Section 8).

## 4. Evidence-strength scale

The scale grades how reliably each compound's **presence in the stated plant part** has
been established. It does not grade biological activity.

| Grade | Definition | Candidates |
|---|---|---|
| **A** | Compound isolated from the stated plant part and its structure elucidated spectroscopically | HA02 |
| **B** | Compound identified in an extract by hyphenated LC with mass spectrometry, without isolation | HA01 |
| **C** | Chromatographic match to a reference standard analysed alongside the extract, without spectral confirmation | IC07 |
| **D** | Chromatographic peak assignment with no reference standard described and no spectral confirmation | IC01–IC06 |

The grades describe the evidence in **the specific source curated here**. A grade-D
compound may still have been identified more rigorously in another study, which would
need to be curated before its grade could change.

## 5. Source-by-source review

### 5.1 *Helianthus annuus* florets: Liang et al. (2013)

According to its abstract, this food-chemistry study examined sunflower ray florets and
disc florets (by-products of sunflower seed production) separately. It identified
sixteen phenolic compounds (nine free, eight bound) by RP-HPLC-DAD/ESI-TOF-MS and
reported **1,5-di-O-caffeoylquinic acid** as the predominant free phenolic compound in
both floret types.

**Supporting Information (reviewed in part).** The Supporting Information contains
figures only. It is not the full article; access details are in the references file.

- 1,5-di-O-caffeoylquinic acid is **compound 10** (Figure S1).
- It appears in the free-phenolic base-peak chromatograms of **both** ray florets and
  disc florets, and not in the bound fractions (Figure S3).
- Its spectra (Figure S2-10) show a UV maximum at 328 nm and a negative-mode full-scan
  ion at m/z 515.1295.
- Compound 8 is labelled in both the free and the bound chromatograms. This accounts for
  nine free plus eight bound compounds giving sixteen in total.

Ray-floret and disc-floret evidence remain distinct. HA01 records that the compound was
reported in each type, not in a generic "flower" sample.

- **Why selected:** it is the predominant free phenolic compound reported in sunflower
  florets, identified by LC-DAD-MS in a peer-reviewed, indexed journal.
- **Cautions:**
  - **The isomer assignment cannot be checked from the material available.**
    3,4-, 3,5- and 4,5-di-O-caffeoylquinic acid (compounds 9, 11 and 12) were detected
    in the same extracts. In the Supporting Information they show the same ion as
    compound 10 (m/z 515.1289–515.1302) and similar UV spectra (maxima 323–328 nm). The
    figures reviewed show full-scan spectra only, so the basis for assigning the
    1,5-isomer is not shown. The Supporting Information refers assignments to Tables 6
    and 7 of the closed-access main article.
  - **Mass accuracy (curator's calculation, not stated in the source).** The
    theoretical [M−H]⁻ m/z for a dicaffeoylquinic acid (C₂₅H₂₄O₁₂) is 515.1195. The
    observed values are about 18–21 ppm higher. The main article may report the
    instrument's calibration or accepted tolerance, but this was not checked.
  - **Isolation and NMR confirmation** are not reported in the abstract or the
    Supporting Information.
  - **Extraction solvent, reference standards and amounts** would all require the full
    text.
- **Activity in this source:** none reported in the abstract. It describes a
  nutritional composition study.

### 5.2 *Helianthus annuus* flower heads: Bai et al. (2023)

This phytochemical study isolated seven previously undescribed compounds and eighteen
known compounds from a **water** extract of sunflower flower heads, with structures
elucidated spectroscopically. Sixteen of the 25 compounds were tested for their effect
on NO release in MH-S cells. **Annuolide A-15-O-β-D-glucopyranoside** (compound 6)
significantly inhibited NO secretion at 12.5 µM (P < 0.05) and 25 µM (P < 0.01),
dose-dependently. Compound 18 also inhibited NO secretion, at 25 µM (P < 0.05). The
abstract does not name compound 18, so it is not added as a candidate.

This study used **whole flower heads**. Its evidence is kept separate from floret
evidence (HA01, and the florets used in the author's undergraduate study). It is not
transferred to florets or to any other extract.

- **Why selected:** it is the only candidate in this set with an inflammation-related
  measurement made on the compound itself, from the target plant part, and it has the
  strongest structural evidence (grade A).
- **Cautions:**
  - It was described for the first time in this study and has not been independently
    confirmed.
  - The abstract does not give an IC50, the stimulation conditions or cell-viability
    controls.
  - A reduction in NO release in one cell line is preliminary in vitro evidence, not a
    demonstration of anti-inflammatory efficacy.
  - Because the compound is new, a curated public 3D structure may not exist. This must
    be checked before any in silico work.

### 5.3 *Ixora coccinea* flowers: Sumathy et al. (2011)

This chromatographic fingerprinting study analysed a methanol extract of *I. coccinea*
flowers, prepared by successive Soxhlet extraction after petroleum ether and ethyl
acetate. It reported **myricetin, quercetin, rutin, biochanin A, daidzein and
formononetin** by HPLC and **ursolic acid** by HPTLC. No bioassays were performed.

- **Why selected:** this is the flower-specific source for *I. coccinea* that names
  individual compounds with a stated analytical method, and the candidates cover
  several compound classes (flavonols, a flavonol glycoside, isoflavones and a
  triterpenoid acid).
- **HPLC cautions (IC01–IC06, grade D):**
  - Peaks were assigned using one isocratic mobile phase and one UV wavelength
    (254 nm).
  - The article does not describe the use of reference standards for HPLC.
  - There was no MS or NMR confirmation, so co-elution cannot be excluded.
  - Quercetin is reported to elute *before* its glycoside rutin, which is unusual on a
    reversed-phase C18 column and adds uncertainty to both assignments.
  - The reported percentages do not follow the peak areas (formononetin has the largest
    peak area but the smallest percentage), so the amounts are not used.
  - Isoflavones (biochanin A, daidzein and formononetin) are mainly associated with
    legumes (Fabaceae). Their report in a Rubiaceae flower based on retention time alone
    needs independent confirmation.
- **HPTLC cautions (IC07, grade C):** ursolic acid was compared with a reference standard
  (Rf 0.53 for the standard, 0.54 for the extract peak), which is stronger evidence than
  the HPLC assignments. However:
  - Only one solvent system was used.
  - Closely related triterpenoid acids can migrate similarly. The source's own
    introduction reports oleanolic acid from *I. coccinea* flowers, but co-migration was
    not ruled out.
  - The derivatisation reagent is not reported.
  - The standard's purity is reported inconsistently (99.09% in the text, 89.2% in
    Table 2).
- **Not carried forward:**
  - The 24 GC-MS compounds were not added. They come from library matching alone, and
    many are common primary metabolites or likely artefacts of heating or derivatisation,
    such as glycerin, furfural and hydroxymethylfurfural.
  - The introduction's claim of anti-inflammatory activity for *I. coccinea* cites a
    study of a different plant (*Lagenaria siceraria*), so it is not used.

## 6. Why these compounds form the initial candidate set

The nine candidates were chosen because each one:

1. is **named in a primary source** as present in **flower material** of one of the two
   target species;
2. comes with a **stated identification method**, so its evidence can be graded; and
3. can later be represented as a defined chemical structure for in silico work.

They were **not** chosen because they have been shown to be anti-inflammatory in these
plants. With one exception (HA02), no anti-inflammatory measurement for any candidate is
reported in the material reviewed (for HA01 and HA02, the abstracts, plus the Supporting
Information for HA01).

## 7. Direct experimental evidence versus hypotheses

| Candidate | Presence in flower material | Inflammation-related evidence in the curated source | Status for this project |
|---|---|---|---|
| HA01 1,5-di-O-caffeoylquinic acid | Reported in ray and disc florets (LC-DAD-MS; grade B) | None reported in abstract | Hypothesis |
| HA02 Annuolide A-15-O-β-D-glucopyranoside | Reported (isolated, spectroscopic; grade A) | In vitro NO inhibition in MH-S cells | Preliminary in vitro evidence |
| IC01 Myricetin | Reported (HPLC; grade D) | None | Hypothesis |
| IC02 Quercetin | Reported (HPLC; grade D) | None | Hypothesis |
| IC03 Rutin | Reported (HPLC; grade D) | None | Hypothesis |
| IC04 Biochanin A | Reported (HPLC; grade D) | None | Hypothesis |
| IC05 Daidzein | Reported (HPLC; grade D) | None | Hypothesis |
| IC06 Formononetin | Reported (HPLC; grade D) | None | Hypothesis |
| IC07 Ursolic acid | Reported (HPTLC with standard; grade C) | None | Hypothesis |

**Direct experimental evidence** in this phase is limited to two kinds of claim:

1. the compound was reported in the stated flower material by the stated method; and
2. for HA02 only, one in vitro NO-release experiment.

**Hypotheses** include:

- that any candidate contributes to an anti-inflammatory effect of either plant;
- that any candidate acts on a particular inflammation-related protein;
- that the two species differ in anti-inflammatory potential.

Published anti-inflammatory studies of individual compounds from *other* sources (for
example, purified commercial quercetin) have **not yet been curated**. When they are,
they will be recorded as evidence about the compound in general, not about these
plants.

Molecular docking, planned for a later phase, can only **predict** whether a compound
might bind a protein target. It cannot show anti-inflammatory activity. Docking results
will be treated as hypothesis-generating.

## 8. Relationship to the author's undergraduate extracts

The compounds in this table were reported by other researchers, in their own plant
material, extraction procedures and analyses. They **have not been detected in any
extract prepared during the author's undergraduate work**, and nothing in this project
should be read as describing what such extracts contain. Showing that any of these
compounds is present in a given extract would require separate chemical analysis
(ideally LC-MS/MS or NMR against authentic standards).

## 9. Open issues for the next phase

1. Obtain and review the full texts of Liang et al. (2013) and Bai et al. (2023), for
   example through an author request or library access, to fill the "not reported in
   abstract" fields. For Liang et al., check in particular Tables 6 and 7 for the basis
   of the 1,5-di-O-caffeoylquinic acid assignment.
2. Search for independent, preferably MS- or NMR-based, reports of the *I. coccinea*
   flower compounds, especially the isoflavones.
3. For each candidate, check for a public structure record (for example PubChem or
   ChEBI) and record its identifier and stereochemistry. HA02 may need manual
   structure preparation from the published data.
4. Select inflammation-related protein targets, with documented justification, before
   any docking.
5. Curate compound-level anti-inflammatory literature separately from plant-level
   evidence.

## 10. References

See [`../references/literature_sources.md`](../references/literature_sources.md).
