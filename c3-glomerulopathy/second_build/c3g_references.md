# C3 Glomerulopathy QSP model — references (v2)
# C3 신병증 QSP 모델 — 참고문헌 (v2)

Every PMID below was fetched from PubMed E-utilities on 2026-12-13 and its title checked (`python3 scripts/validate_refs.py c3-glomerulopathy/c3g_references.md`).
The v1 list had 32 entries: 20 PMIDs matched their cited titles, 8 pointed at unrelated papers (for example a stool-DNA colorectal screening trial, a hybridoma glycosylation study, a circadian-clock review) and 4 had no PMID (one of them, "Wiebe 2023", has no traceable source). It was replaced. Corrected v1 entries are kept where the paper is real (Hillmen 2021 → PMID 33730455; Le Quintrec 2018 → 29429752; Ruggenenti 2019 → 30929851; Peffault de Latour 2024 → 38477987; Duvall-Young 1989 → 2713310; the 1990 lipodystrophy paper is by Power et al., not West). Notes say where a source enters the model (parameter, fitted target C1-C5, or held-out check).

Not PubMed-indexed and therefore not used as calibration sources: iptacopan prescribing information (Fabhalta; CL/F 7.96 L/h, Vss 288 L, Cmax,ss 4.02 µg/mL, AUCtau 25,500 ng·h/mL at 200 mg BID), eculizumab and ravulizumab prescribing information (V, CL, therapeutic trough thresholds 35 and 175 µg/mL), avacopan prescribing information (V/F 345 L). These are labelled [LIT label] in the model.

## Definition, classification and natural history

1. Pickering MC et al. C3 glomerulopathy: consensus report. *Kidney Int*. 2013. [PMID 24172683](https://pubmed.ncbi.nlm.nih.gov/24172683/) — Consensus definition of C3G (C3-dominant IF, C3GN vs DDD)
2. Fakhouri F et al. C3 glomerulopathy: a new classification. *Nat Rev Nephrol*. 2010. [PMID 20606628](https://pubmed.ncbi.nlm.nih.gov/20606628/) — C3 glomerulopathy as a new classification
3. Smith RJH et al. C3 glomerulopathy - understanding a rare complement-driven renal disease. *Nat Rev Nephrol*. 2019. [PMID 30692664](https://pubmed.ncbi.nlm.nih.gov/30692664/) — Review of C3G pathogenesis and treatment
4. Goodship TH et al. Atypical hemolytic uremic syndrome and C3 glomerulopathy: conclusions from a "Kidney Disease: Improving Global Outcomes" (KDIGO) Controversies Conference. *Kidney Int*. 2017. [PMID 27989322](https://pubmed.ncbi.nlm.nih.gov/27989322/) — KDIGO 2017 controversies conference on aHUS and C3G
5. Vivarelli M et al. The role of complement in kidney disease: conclusions from a Kidney Disease: Improving Global Outcomes (KDIGO) Controversies Conference. *Kidney Int*. 2024. [PMID 38844295](https://pubmed.ncbi.nlm.nih.gov/38844295/) — KDIGO 2024 controversies conference on complement in kidney disease
6. Servais A et al. Acquired and genetic complement abnormalities play a critical role in dense deposit disease and other C3 glomerulopathies. *Kidney Int*. 2012. [PMID 22456601](https://pubmed.ncbi.nlm.nih.gov/22456601/) — 134 patients: low C3 in 53 (40 %), C3NeF in 65 (49 %); check targets for D distribution (C1) and P_NEF
7. Sethi S et al. C3 glomerulonephritis: clinicopathological findings, complement abnormalities, glomerular proteomic profile, treatment, and follow-up. *Kidney Int*. 2012. [PMID 22673887](https://pubmed.ncbi.nlm.nih.gov/22673887/) — C3GN case series: AP abnormalities, proteomics, follow-up
8. Medjeral-Thomas NR et al. C3 glomerulopathy: clinicopathologic features and predictors of outcome. *Clin J Am Soc Nephrol*. 2014. [PMID 24178974](https://pubmed.ncbi.nlm.nih.gov/24178974/) — UK/Ireland cohort: 29 % ESKD after median 28 months (held-out)
9. Bomback AS et al. C3 glomerulonephritis and dense deposit disease share a similar disease course in a large United States cohort of patients with C3 glomerulopathy. *Kidney Int*. 2018. [PMID 29310824](https://pubmed.ncbi.nlm.nih.gov/29310824/) — US cohort, n = 111: late CKD/ESKD in 39 % (C3GN) and 42 % (DDD) over 72 months (target C2); remission 38 %/25 %
10. Iatropoulos P et al. Complement gene variants determine the risk of immunoglobulin-associated MPGN and C3 glomerulopathy and predict long-term renal outcome. *Mol Immunol*. 2016. [PMID 26895476](https://pubmed.ncbi.nlm.nih.gov/26895476/) — Complement gene variants and long-term renal outcome in MPGN/C3G
11. Levey AS et al. A new equation to estimate glomerular filtration rate. *Ann Intern Med*. 2009. [PMID 19414839](https://pubmed.ncbi.nlm.nih.gov/19414839/) — CKD-EPI eGFR equation

## Complement alternative pathway, C3 turnover and nephritic factors

12. Schreiber RD et al. Initiation of the alternative pathway of complement: recognition of activators by bound C3b and assembly of the entire pathway from six isolated proteins. *Proc Natl Acad Sci U S A*. 1978. [PMID 279011](https://pubmed.ncbi.nlm.nih.gov/279011/) — AP assembly from six purified proteins
13. Ricklin D et al. Complement: a key system for immune surveillance and homeostasis. *Nat Immunol*. 2010. [PMID 20720586](https://pubmed.ncbi.nlm.nih.gov/20720586/) — Complement in immune surveillance and homeostasis
14. Charlesworth JA et al. Metabolism of the third component of complement (C3) in normal human subjects. *Clin Sci Mol Med*. 1974. [PMID 4817274](https://pubmed.ncbi.nlm.nih.gov/4817274/) — C3 metabolism in normal subjects: fractional catabolic rate (K3)
15. Charlesworth JA et al. Metabolic studies of the third component of complement and the glycine-rich beta glycoprotein in patients with hypocomplementemia. *J Clin Invest*. 1974. [PMID 4830223](https://pubmed.ncbi.nlm.nih.gov/4830223/) — C3 hypercatabolism in hypocomplementaemia (KA3 structure)
16. Daha MR et al. C3 nephritic factor (C3NeF): stabilization of fluid phase and cell-bound alternative pathway convertase. *J Immunol*. 1976. [PMID 1245733](https://pubmed.ncbi.nlm.nih.gov/1245733/) — C3NeF stabilises fluid-phase and cell-bound C3 convertase
17. Daha MR et al. The incorporation of C3 nephritic factor (C3NeF) into a stabilized C3 convertase, C3bBb(C3NeF), and its release after decay of convertase function. *J Immunol*. 1977. [PMID 894027](https://pubmed.ncbi.nlm.nih.gov/894027/) — C3NeF incorporation into a stabilised C3bBb(C3NeF) convertase
18. Zhang Y et al. Causes of alternative pathway dysregulation in dense deposit disease. *Clin J Am Soc Nephrol*. 2012. [PMID 22223606](https://pubmed.ncbi.nlm.nih.gov/22223606/) — Causes of AP dysregulation in DDD
19. Marinozzi MC et al. C5 nephritic factors drive the biological phenotype of C3 glomerulopathies. *Kidney Int*. 2017. [PMID 28712854](https://pubmed.ncbi.nlm.nih.gov/28712854/) — C5 nephritic factors drive the biological phenotype (C5N, sC5b-9)

## Genetics and extrarenal disease

20. Gale DP et al. Identification of a mutation in complement factor H-related protein 5 in patients of Cypriot origin with glomerulonephritis. *Lancet*. 2010. [PMID 20800271](https://pubmed.ncbi.nlm.nih.gov/20800271/) — CFHR5 mutation (CFHR5 nephropathy)
21. Athanasiou Y et al. Familial C3 glomerulopathy associated with CFHR5 mutations: clinical characteristics of 91 patients in 16 pedigrees. *Clin J Am Soc Nephrol*. 2011. [PMID 21566112](https://pubmed.ncbi.nlm.nih.gov/21566112/) — Familial CFHR5 C3G, 91 patients
22. Sethi S et al. Membranoproliferative glomerulonephritis--a new look at an old entity. *N Engl J Med*. 2012. [PMID 22435371](https://pubmed.ncbi.nlm.nih.gov/22435371/) — MPGN reclassification (IC-MPGN vs C3G)
23. Mullins RF et al. Drusen associated with aging and age-related macular degeneration contain proteins common to extracellular deposits associated with atherosclerosis, elastosis, amyloidosis, and dense deposit disease. *FASEB J*. 2000. [PMID 10783137](https://pubmed.ncbi.nlm.nih.gov/10783137/) — Drusen share proteins with DDD deposits
24. Power DA et al. Familial incidence of C3 nephritic factor, partial lipodystrophy and membranoproliferative glomerulonephritis. *Q J Med*. 1990. [PMID 2385743](https://pubmed.ncbi.nlm.nih.gov/2385743/) — C3NeF, partial lipodystrophy and MPGN
25. Duvall-Young J et al. Fundus changes in (type II) mesangiocapillary glomerulonephritis simulating drusen: a histopathological report. *Br J Ophthalmol*. 1989. [PMID 2713310](https://pubmed.ncbi.nlm.nih.gov/2713310/) — Fundus changes in type II MPGN

## Kidney transplantation

26. Zand L et al. Clinical findings, pathology, and outcomes of C3GN after kidney transplantation. *J Am Soc Nephrol*. 2014. [PMID 24357668](https://pubmed.ncbi.nlm.nih.gov/24357668/) — C3GN recurs in 66.7 % of grafts, median 28 months; graft failure in 50 % of recurrences (held-out)
27. Regunathan-Shenk R et al. Kidney Transplantation in C3 Glomerulopathy: A Case Series. *Am J Kidney Dis*. 2019. [PMID 30413277](https://pubmed.ncbi.nlm.nih.gov/30413277/) — Recurrence 10/12 C3GN and 6/7 DDD; graft failure 3/12 vs 6/7 (held-out)
28. Bomback AS et al. Efficacy and Safety of Pegcetacoplan in Kidney Transplant Recipients With Recurrent Complement 3 Glomerulopathy or Primary Immune Complex Membranoproliferative Glomerulonephritis. *Kidney Int Rep*. 2025. [PMID 39810766](https://pubmed.ncbi.nlm.nih.gov/39810766/) — Pegcetacoplan in recurrent C3G/IC-MPGN after transplantation (NOBLE)

## Supportive care and immunosuppression

29. KDIGO Glomerular Diseases Work Group. KDIGO 2021 Clinical Practice Guideline for the Management of Glomerular Diseases. *Kidney Int*. 2021. [PMID 34556256](https://pubmed.ncbi.nlm.nih.gov/34556256/) — KDIGO 2021 glomerular disease guideline: RAAS blockade, MMF + steroids for C3G
30. Kunz R et al. Meta-analysis: effect of monotherapy and combination therapy with inhibitors of the renin angiotensin system on proteinuria in renal disease. *Ann Intern Med*. 2008. [PMID 17984482](https://pubmed.ncbi.nlm.nih.gov/17984482/) — RAAS inhibition lowers proteinuria ~30-40 % (ERAAS)
31. Rabasco C et al. Effectiveness of mycophenolate mofetil in C3 glomerulonephritis. *Kidney Int*. 2015. [PMID 26221755](https://pubmed.ncbi.nlm.nih.gov/26221755/) — MMF in C3GN, Spanish cohort
32. Avasare RS et al. Mycophenolate Mofetil in Combination with Steroids for Treatment of C3 Glomerulopathy: A Case Series. *Clin J Am Soc Nephrol*. 2018. [PMID 29326307](https://pubmed.ncbi.nlm.nih.gov/29326307/) — MMF + steroids in C3G, Columbia case series
33. Caravaca-Fontán F et al. Mycophenolate Mofetil in C3 Glomerulopathy and Pathogenic Drivers of the Disease. *Clin J Am Soc Nephrol*. 2020. [PMID 32816888](https://pubmed.ncbi.nlm.nih.gov/32816888/) — Steroids + MMF: remission 79 % vs 18 % conservative; kidney failure 14 % vs 65 % (held-out)

## Iptacopan (factor B inhibitor)

34. Schubart A et al. Small-molecule factor B inhibitor for the treatment of complement-mediated diseases. *Proc Natl Acad Sci U S A*. 2019. [PMID 30926668](https://pubmed.ncbi.nlm.nih.gov/30926668/) — Discovery of iptacopan (LNP023)
35. Burmeister Getz E et al. Effect of Target-Mediated Disposition on Iptacopan Clinical Pharmacokinetics in Participants with Normal or Impaired Hepatic Function. *Clin Pharmacol Ther*. 2025. [PMID 39856537](https://pubmed.ncbi.nlm.nih.gov/39856537/) — Iptacopan target-mediated disposition on factor B (EC50_I structure)
36. Baltcheva I et al. Randomised, phase 1 evaluation of the safety, tolerability, pharmacokinetics and pharmacodynamics of iptacopan in healthy volunteers. *Br J Pharmacol*. 2026. [PMID 41701988](https://pubmed.ncbi.nlm.nih.gov/41701988/) — Phase 1 PK/PD in healthy volunteers
37. Wong E et al. Efficacy and Safety of Iptacopan in Patients With C3 Glomerulopathy. *Kidney Int Rep*. 2023. [PMID 38106570](https://pubmed.ncbi.nlm.nih.gov/38106570/) — Phase 2 C3G: UPCR -45 % at week 12; deposit score -2.5 in grafts (held-out)
38. Nester CM et al. Iptacopan Reduces Proteinuria and Stabilizes Kidney Function in C3 Glomerulopathy. *Kidney Int Rep*. 2025. [PMID 39990880](https://pubmed.ncbi.nlm.nih.gov/39990880/) — Phase 2 extension: UPCR -57 %, eGFR +6.83, C3 GMR 3.53 at 12 months; deposit score -7 (held-out)
39. Kavanagh D et al. Oral iptacopan therapy in patients with C3 glomerulopathy: a randomised, double-blind, parallel group, multicentre, placebo-controlled, phase 3 study. *Lancet*. 2025. [PMID 41016405](https://pubmed.ncbi.nlm.nih.gov/41016405/) — APPEAR-C3G: UPCR -30.2 % vs +7.6 %, relative reduction 35.1 % at 6 months (target C3, C5)
40. Peffault de Latour R et al. Oral Iptacopan Monotherapy in Paroxysmal Nocturnal Hemoglobinuria. *N Engl J Med*. 2024. [PMID 38477987](https://pubmed.ncbi.nlm.nih.gov/38477987/) — Iptacopan monotherapy in PNH (APPLY/APPOINT)

## Pegcetacoplan (C3/C3b inhibitor)

41. Crass RL et al. Population Pharmacokinetic and Pharmacokinetic/Pharmacodynamic Analyses of Pegcetacoplan in Patients with Paroxysmal Nocturnal Hemoglobinuria. *Drugs R D*. 2024. [PMID 39612158](https://pubmed.ncbi.nlm.nih.gov/39612158/) — Pegcetacoplan popPK/PD: Css >= 600 mg/L, effective t1/2 8.6 d (PK parameters)
42. Hillmen P et al. Pegcetacoplan versus Eculizumab in Paroxysmal Nocturnal Hemoglobinuria. *N Engl J Med*. 2021. [PMID 33730455](https://pubmed.ncbi.nlm.nih.gov/33730455/) — PEGASUS: pegcetacoplan vs eculizumab in PNH
43. Dixon BP et al. Clinical Safety and Efficacy of Pegcetacoplan in a Phase 2 Study of Patients with C3 Glomerulopathy and Other Complement-Mediated Glomerular Diseases. *Kidney Int Rep*. 2023. [PMID 38025230](https://pubmed.ncbi.nlm.nih.gov/38025230/) — Phase 2 C3G: UPCR -50.9 %, C3 x6, sC5b-9 -57 % at 48 weeks (held-out)
44. Fakhouri F et al. Trial of Pegcetacoplan in C3 Glomerulopathy and Immune-Complex MPGN. *N Engl J Med*. 2025. [PMID 41337715](https://pubmed.ncbi.nlm.nih.gov/41337715/) — VALIANT: UPCR -67.2 % vs +2.9 %, relative reduction 68.1 %; >=50 % fall 60 % vs 5 % (target C4)
45. Nester CM et al. Pegcetacoplan in C3 Glomerulopathy and Primary Immune-Complex MPGN. *J Am Soc Nephrol*. 2026. [PMID 43024395](https://pubmed.ncbi.nlm.nih.gov/43024395/) — VALIANT open-label: week 52 -67.2 %; placebo-to-pegcetacoplan -53.9 %; eGFR -1.2 vs -7.9 at week 26 (held-out)
46. Vivarelli M et al. Pegcetacoplan for Adolescents with C3 Glomerulopathy or Primary Immune Complex Membranoproliferative GN: Phase 3 VALIANT Subgroup Analysis. *Clin J Am Soc Nephrol*. 2026. [PMID 42133432](https://pubmed.ncbi.nlm.nih.gov/42133432/) — VALIANT adolescent subgroup

## C5 and C5aR1 blockade; other proximal inhibitors

47. Bomback AS et al. Eculizumab for dense deposit disease and C3 glomerulonephritis. *Clin J Am Soc Nephrol*. 2012. [PMID 22403278](https://pubmed.ncbi.nlm.nih.gov/22403278/) — Eculizumab in DDD and C3GN, open-label
48. Le Quintrec M et al. Patterns of Clinical Response to Eculizumab in Patients With C3 Glomerulopathy. *Am J Kidney Dis*. 2018. [PMID 29429752](https://pubmed.ncbi.nlm.nih.gov/29429752/) — Eculizumab: global response 23 %, partial 23 %, none 54 % (held-out)
49. Ruggenenti P et al. C5 Convertase Blockade in Membranoproliferative Glomerulonephritis: A Single-Arm Clinical Trial. *Am J Kidney Dis*. 2019. [PMID 30929851](https://pubmed.ncbi.nlm.nih.gov/30929851/) — EAGLE: eculizumab in MPGN/C3G single-arm trial
50. Legendre CM et al. Terminal complement inhibitor eculizumab in atypical hemolytic-uremic syndrome. *N Engl J Med*. 2013. [PMID 23738544](https://pubmed.ncbi.nlm.nih.gov/23738544/) — Eculizumab in aHUS (dosing; complete C5 blockade)
51. Bomback AS et al. Safety and Efficacy of Avacopan in Patients with Complement 3 Glomerulopathy: Randomized, Double-Blind Clinical Trial. *J Am Soc Nephrol*. 2025. [PMID 39392695](https://pubmed.ncbi.nlm.nih.gov/39392695/) — ACCOLADE: avacopan did not change histologic activity, UPCR or eGFR (held-out falsifier)
52. Jayne DRW et al. Avacopan for the Treatment of ANCA-Associated Vasculitis. *N Engl J Med*. 2021. [PMID 33596356](https://pubmed.ncbi.nlm.nih.gov/33596356/) — ADVOCATE: avacopan in ANCA vasculitis (dose, PK)
53. Nester C et al. Clinical Outcomes of Patients with C3G or IC-MPGN Treated with the Factor D Inhibitor Danicopan: Final Results from Two Phase 2 Studies. *Am J Nephrol*. 2022. [PMID 36423588](https://pubmed.ncbi.nlm.nih.gov/36423588/) — Danicopan in C3G/IC-MPGN: incomplete AP inhibition, no meaningful benefit (not modelled)
54. Podos SD et al. Baseline Clinical Characteristics and Complement Biomarkers of Patients with C3 Glomerulopathy Enrolled in Two Phase 2 Studies Investigating the Factor D Inhibitor Danicopan. *Am J Nephrol*. 2022. [PMID 36404708](https://pubmed.ncbi.nlm.nih.gov/36404708/) — Baseline complement biomarkers in danicopan phase 2 C3G cohorts
