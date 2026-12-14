# Audit of `chronic-granulomatous-disease/cgd_references.md` (v1, auto-generated)

v1 was produced by `mkrefs.py`, which ran one PubMed `esearch&sort=relevance` free-text
query per *intent* and kept the single top hit. Every PMID therefore matches the title
printed next to it (the file passes a title/PMID check), but a large fraction of the
papers do not support the role the file claims for them.

File contains **102 bullets**: 95 with a PMID (the "95 entries" of the header) and
7 `*(no PubMed hit)*` placeholders.

## Counts

| Class | n (of 95 PMID entries) |
|---|---|
| ON-TOPIC — paper genuinely supports its stated role | **64** |
| OFF-TOPIC — real paper, wrong for its role | **25** |
| DUPLICATE — PMID already used for a different intent | **6** |
| *(plus)* NO-HIT placeholders, no PMID at all | **7** (not in the 95) |

So **31 of 95 (33 %)** cited entries are unusable as cited, and 7 intents are unsourced.

## Duplicates (same PMID re-used for a second, different intent)

| # | PMID | first use | duplicate use |
|---|---|---|---|
| 11 | 36534309 | CYBA/p22phox | NCF4/p40phox colitis phenotype |
| 20 | 32730409 | DHR-123 assay | carrier vs hypomorph DHR histograms |
| 35 | 25236747 | phagosomal chloride | protein chlorination footprint |
| 56 | 37764077 | Burkholderia in CGD | Nocardia in CGD |
| 73 | 3625401 | obstructive granulomas | corticosteroids for granulomas |
| 76 | 37764077 | (3rd use) | TMP-SMX prophylaxis trial |

## Worst off-topic examples

1. **#1** — *Diagnosis and management of ANCA-associated vasculitis* (Kronbichler, Lancet 2024,
   PMID 38368016) cited as the overview of CGD. Different disease entirely.
2. **#6** — StatPearls *Neutropenia* (PMID 29939524) cited for "discovery that the defect is an
   absent respiratory burst". Should be Holmes/Quie 1967.
3. **#76** — a generic 2023 CGD pathogens review cited as the TMP-SMX prophylaxis trial
   (should be Margolis 1990 J Infect Dis). The actual trial is absent from v1.
4. **#2** — the Winkelstein 368-patient registry, the model's Section B scoring target, is a
   `(no PubMed hit)` placeholder, although the same paper *is* retrieved at #5 for a different
   intent — the free-text query simply failed.
5. **#85** — *Pharmacokinetics of the bispecific antibody MDX-H210 ... combined with interferon
   gamma-1b in advanced cancer* (PMID 11976831) used as the IFN-γ-1b PK source.
6. **#86** — *Anakinra — An Interleukin-1 Receptor Antagonist for COVID-19* (Am J Ther 2023) used
   as the anakinra PK source.
7. **#37** — Segal 1980 *J Cell Biol*, granule–vacuole **fusion kinetics**, cited for the vacuolar
   **pH rise**; the intended paper is Segal 1981 *Nature* 290:406–9.
8. **#29** — Kettle 2011, superoxide + MPO **compound I**, cited for the compound I + Cl⁻ → HOCl
   rate constant (a different reaction).
9. **#42** — an Hv1 proton-channel paper cited for "the V-ATPase in the phagosome".
10. **#70** — *Adaptive Immunity in Pulmonary Sarcoidosis and Chronic Beryllium Disease* cited for
    IL-17/Th17 skewing in CGD.
11. **#51** — H₂O₂ detection in **vaginal lactobacilli** cited in the bacterial-H₂O₂ section.
12. **#49** — *Aspergillus niger* catalase steady-state kinetics cited for "bacterial catalase
    turnover number".
13. **#99** — a heart-failure QSP/machine-learning review cited for "QSP scope and good practice".
14. **#24** — *Thalidomide enhances superoxide anion release...* cited as the source of the
    whole-cell superoxide production rate used to cross-check `R_ox`.
15. **#7/#9/#10** — single-country mutation case series (Pakistan, Turkey) and a general review
    used as the defining references for CYBB, NCF2 and CYBA.

Other off-topic entries: #13 (p47phox priming cited for RAC2), #27 (a Methods-in-Mol-Biol
degranulation protocol cited for MPO granule concentration), #36 (taurine bromamine/nitrite
cited for the HOCl yield per O₂ consumed), #48 (A. fumigatus virulence-gene review cited for
catalase-mutant attenuation experiments), #55 (generic review for Burkholderia),
#61 (evasive hyphal branching cited for NETs), #69 (NOX2 inflammation review cited for Nrf2),
#82 (an HPLC assay paper cited for itraconazole PK), #84 (azoles in CF lung transplant cited
for azole DDI/hepatotoxicity), #88 (p47phox HSCT series cited for myeloid-chimerism thresholds).

## NO-HIT entries (7, intent unsourced in v1)

Winkelstein 368-patient registry (organism/site spectrum) · MPO compound II reduction by
superoxide · critique of the protease hypothesis · the catalase hypothesis stated and tested ·
mulch pneumonitis · mixed chimerism threshold · gamma-retroviral gene therapy and MECOM/EVI1
clonal expansion.

## Conclusion

The file is rebuilt from scratch rather than patched: the retrieval strategy (top relevance hit
for a free-text intent string) is the defect, so each entry in v2 is pinned to a specific paper
identified by author/year/title and generated from its PubMed esummary record.
