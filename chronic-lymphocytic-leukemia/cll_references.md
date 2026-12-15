# CLL QSP Model — References (v2, verified 2026-12-15)

Every PMID below was checked against PubMed E-utilities with
`python3 ../scripts/validate_refs.py cll_references.md`.
Tags: **[fit]** = target used to fit a parameter, **[held-out]** = used only to test
the model, **[input]** = measured value used directly as a parameter.
The anchor-by-anchor list is in `cll_validation_anchors.csv`.

## 1. Disease biology, staging and response criteria

1. Hallek M, et al. **iwCLL guidelines for diagnosis, indications for treatment, response assessment, and supportive management of CLL.** *Blood.* 2018;131(25):2745-2760. https://pubmed.ncbi.nlm.nih.gov/29540348/ — progression and response definitions used in `ttp()`.
2. Kipps TJ, et al. **Chronic lymphocytic leukaemia.** *Nat Rev Dis Primers.* 2017;3:16096. https://pubmed.ncbi.nlm.nih.gov/28102226/
3. Burger JA, Gribben JG. **The microenvironment in chronic lymphocytic leukemia (CLL) and other B cell malignancies: insight into disease biology and new targeted therapies.** *Semin Cancer Biol.* 2014;24:71-81. https://pubmed.ncbi.nlm.nih.gov/24018164/
4. Stevenson FK, et al. **B-cell receptor signaling in chronic lymphocytic leukemia.** *Blood.* 2011;118(16):4313-4320. https://pubmed.ncbi.nlm.nih.gov/21816833/
5. Herishanu Y, et al. **The lymph node microenvironment promotes B-cell receptor signaling, NF-kappaB activation, and tumor proliferation in chronic lymphocytic leukemia.** *Blood.* 2011;117(2):563-574. https://pubmed.ncbi.nlm.nih.gov/20940416/ — proliferation placed in tissue compartments.
6. Binet JL, et al. **A new prognostic classification of chronic lymphocytic leukemia derived from a multivariate survival analysis.** *Cancer.* 1981;48(1):198-206. https://pubmed.ncbi.nlm.nih.gov/7237385/
7. Döhner H, et al. **Genomic aberrations and survival in chronic lymphocytic leukemia.** *N Engl J Med.* 2000;343(26):1910-1916. https://pubmed.ncbi.nlm.nih.gov/11136261/
8. International CLL-IPI working group. **An international prognostic index for patients with chronic lymphocytic leukaemia (CLL-IPI): a meta-analysis of individual patient data.** *Lancet Oncol.* 2016;17(6):779-790. https://pubmed.ncbi.nlm.nih.gov/27185642/
9. Landau DA, et al. **Evolution and impact of subclonal mutations in chronic lymphocytic leukemia.** *Cell.* 2013;152(4):714-726. https://pubmed.ncbi.nlm.nih.gov/23415222/

## 2. In-vivo CLL cell kinetics (deuterium labelling)

10. Messmer BT, et al. **In vivo measurements document the dynamic cellular kinetics of chronic lymphocytic leukemia B cells.** *J Clin Invest.* 2005;115(3):755-764. https://pubmed.ncbi.nlm.nih.gov/15711642/ — birth rates 0.1-1.76 %/day.
11. Burger JA, et al. **Leukemia cell proliferation and death in chronic lymphocytic leukemia patients on therapy with the BTK inhibitor ibrutinib.** *JCI Insight.* 2017;2(2):e89904. https://pubmed.ncbi.nlm.nih.gov/28138560/ — **[input]** birth 0.39 → 0.05 %/day, blood death 0.18 → 1.5 %/day.
12. Wodarz D, et al. **Kinetics of CLL cells in tissues and blood during therapy with the BTK inhibitor ibrutinib.** *Blood.* 2014;123(26):4132-4135. https://pubmed.ncbi.nlm.nih.gov/24829205/ — **[input]** egress 0.8 %/day, tissue death 2.7 %/day; **[fit]** redistribution 23 % of tissue burden.
13. Kim E, et al. **Deuterated water labeling in ibrutinib-treated patients with CLL: leukemia cell kinetics correlate with IGHV, ZAP-70, and MRD.** *Blood.* 2024. https://pubmed.ncbi.nlm.nih.gov/39441901/

## 3. BCR signalling, BTK and BTK inhibitors

14. Honigberg LA, et al. **The Bruton tyrosine kinase inhibitor PCI-32765 blocks B-cell activation and is efficacious in models of autoimmune disease and B-cell malignancy.** *Proc Natl Acad Sci U S A.* 2010;107(29):13075-13080. https://pubmed.ncbi.nlm.nih.gov/20615965/
15. de Rooij MF, et al. **The clinically active BTK inhibitor PCI-32765 targets B-cell receptor- and chemokine-controlled adhesion and migration in chronic lymphocytic leukemia.** *Blood.* 2012;119(11):2590-2594. https://pubmed.ncbi.nlm.nih.gov/22279054/ — loss of homing (HI_BTK).
16. Advani RH, et al. **Bruton tyrosine kinase inhibitor ibrutinib (PCI-32765) has significant activity in patients with relapsed/refractory B-cell malignancies.** *J Clin Oncol.* 2013;31(1):88-94. https://pubmed.ncbi.nlm.nih.gov/23045577/ — **[held-out]** BTK occupancy at trough.
17. Marostica E, et al. **Population pharmacokinetic model of ibrutinib, a Bruton tyrosine kinase inhibitor, in patients with B cell malignancies.** *Cancer Chemother Pharmacol.* 2015;75(1):111-121. https://pubmed.ncbi.nlm.nih.gov/25381051/
18. Woyach JA, et al. **Prolonged lymphocytosis during ibrutinib therapy is associated with distinct molecular characteristics and does not indicate a suboptimal response to therapy.** *Blood.* 2014;123(12):1810-1817. https://pubmed.ncbi.nlm.nih.gov/24415539/ — **[held-out]** lymphocytosis resolution.
19. Woyach JA, et al. **Resistance mechanisms for the Bruton's tyrosine kinase inhibitor ibrutinib.** *N Engl J Med.* 2014;370(24):2286-2294. https://pubmed.ncbi.nlm.nih.gov/24869598/ — BTK C481S / PLCG2 subclone (R_*).
20. Burger JA, et al. **Clonal evolution in patients with chronic lymphocytic leukaemia developing resistance to BTK inhibition.** *Nat Commun.* 2016;7:11589. https://pubmed.ncbi.nlm.nih.gov/27199251/
21. Byrd JC, et al. **Acalabrutinib (ACP-196) in relapsed chronic lymphocytic leukemia.** *N Engl J Med.* 2016;374(4):323-332. https://pubmed.ncbi.nlm.nih.gov/26641137/

## 4. BTK-inhibitor clinical trials

22. Byrd JC, et al. **Targeting BTK with ibrutinib in relapsed chronic lymphocytic leukemia.** *N Engl J Med.* 2013;369(1):32-42. https://pubmed.ncbi.nlm.nih.gov/23782158/ — **[held-out]** lymphocytosis peak timing.
23. Burger JA, et al. **Ibrutinib as initial therapy for patients with chronic lymphocytic leukemia.** *N Engl J Med.* 2015;373(25):2425-2437. https://pubmed.ncbi.nlm.nih.gov/26639149/ — **[held-out]** nodal response (ORR 86 %).
24. Burger JA, et al. **Long-term efficacy and safety of first-line ibrutinib treatment for patients with CLL/SLL: 5 years of follow-up from the phase 3 RESONATE-2 study.** *Leukemia.* 2020;34(3):787-798. https://pubmed.ncbi.nlm.nih.gov/31628428/ — **[fit]** 5-year PFS 70 %.
25. Barr PM, et al. **Up to 8-year follow-up from RESONATE-2: first-line ibrutinib treatment for patients with chronic lymphocytic leukemia.** *Blood Adv.* 2022;6(11):3440-3450. https://pubmed.ncbi.nlm.nih.gov/35377947/ — **[fit]** 7-year PFS 59 %; **[held-out]** median PFS 8.9 years.
26. Ahn IE, et al. **Depth and durability of response to ibrutinib in CLL: 5-year follow-up of a phase 2 study.** *Blood.* 2018;131(21):2357-2366. https://pubmed.ncbi.nlm.nih.gov/29483101/ — **[fit]** median blood MRD 3.8×10⁻² at 4 years (KAD).
27. Moreno C, et al. **Ibrutinib plus obinutuzumab versus chlorambucil plus obinutuzumab in first-line treatment of chronic lymphocytic leukaemia (iLLUMINATE).** *Lancet Oncol.* 2019;20(1):43-56. https://pubmed.ncbi.nlm.nih.gov/30522969/
28. Sharman JP, et al. **Acalabrutinib with or without obinutuzumab versus chlorambucil and obinutuzumab for treatment-naive chronic lymphocytic leukaemia (ELEVATE TN).** *Lancet.* 2020;395(10232):1278-1291. https://pubmed.ncbi.nlm.nih.gov/32305093/
29. Tam CS, et al. **Zanubrutinib versus bendamustine and rituximab in untreated chronic lymphocytic leukaemia and small lymphocytic lymphoma (SEQUOIA).** *Lancet Oncol.* 2022;23(8):1031-1043. https://pubmed.ncbi.nlm.nih.gov/35810754/
30. Brown JR, et al. **Zanubrutinib or ibrutinib in relapsed or refractory chronic lymphocytic leukemia.** *N Engl J Med.* 2023;388(4):319-332. https://pubmed.ncbi.nlm.nih.gov/36511784/

## 5. BCL-2 and venetoclax

31. Cimmino A, et al. **miR-15 and miR-16 induce apoptosis by targeting BCL2.** *Proc Natl Acad Sci U S A.* 2005;102(39):13944-13949. https://pubmed.ncbi.nlm.nih.gov/16166262/
32. Souers AJ, et al. **ABT-199, a potent and selective BCL-2 inhibitor, achieves antitumor activity while sparing platelets.** *Nat Med.* 2013;19(2):202-208. https://pubmed.ncbi.nlm.nih.gov/23291630/
33. Anderson MA, et al. **The BCL2 selective inhibitor venetoclax induces rapid onset apoptosis of CLL cells in patients via a TP53-independent mechanism.** *Blood.* 2016;127(25):3215-3224. https://pubmed.ncbi.nlm.nih.gov/27069256/ — **[fit]** rapid blood kill (KV, ramp week 1).
34. Roberts AW, et al. **Targeting BCL2 with venetoclax in relapsed chronic lymphocytic leukemia.** *N Engl J Med.* 2016;374(4):311-322. https://pubmed.ncbi.nlm.nih.gov/26639348/ — **[fit]** grade 3-4 neutropenia 41 % (SLV); TLS and the ramp-up.
35. Jones AK, et al. **Clinical predictors of venetoclax pharmacokinetics in chronic lymphocytic leukemia and non-Hodgkin's lymphoma patients: a pooled population pharmacokinetic analysis.** *AAPS J.* 2016;18(5):1192-1202. https://pubmed.ncbi.nlm.nih.gov/27233802/
36. Birkinshaw RW, et al. **Structures of BCL-2 in complex with venetoclax reveal the molecular basis of resistance mutations.** *Nat Commun.* 2019;10(1):2385. https://pubmed.ncbi.nlm.nih.gov/31160589/
37. Howard SC, Jones DP, Pui CH. **The tumor lysis syndrome.** *N Engl J Med.* 2011;364(19):1844-1854. https://pubmed.ncbi.nlm.nih.gov/21561350/

## 6. Venetoclax-based combination trials

38. Fischer K, et al. **Venetoclax and obinutuzumab in patients with CLL and coexisting conditions.** *N Engl J Med.* 2019;380(23):2225-2236. https://pubmed.ncbi.nlm.nih.gov/31166681/ — **[fit]** blood uMRD 76 %; **[held-out]** marrow uMRD 57 %, grade 3-4 neutropenia 53 %.
39. Fischer K, et al. **Venetoclax and obinutuzumab in chronic lymphocytic leukemia.** *Blood.* 2017;129(19):2702-2705. https://pubmed.ncbi.nlm.nih.gov/28325865/ — **[fit, qualitative]** rapid lymphocyte fall in cycle 1 of obinutuzumab (KO).
40. Al-Sawaf O, et al. **Venetoclax plus obinutuzumab versus chlorambucil plus obinutuzumab for previously untreated chronic lymphocytic leukaemia (CLL14): follow-up results from a multicentre, open-label, randomised, phase 3 trial.** *Lancet Oncol.* 2020;21(9):1188-1200. https://pubmed.ncbi.nlm.nih.gov/32888452/
41. Al-Sawaf O, et al. **Minimal residual disease dynamics after venetoclax-obinutuzumab treatment: extended off-treatment follow-up from the randomized CLL14 study.** *J Clin Oncol.* 2021;39(36):4049-4060. https://pubmed.ncbi.nlm.nih.gov/34709929/ — **[fit]** uMRD <10⁻⁶ 40 %; MRD doubling time 80 days (GA).
42. Al-Sawaf O, et al. **Transcriptomic profiles and 5-year results from the randomized CLL14 study of venetoclax plus obinutuzumab versus chlorambucil plus obinutuzumab in chronic lymphocytic leukemia.** *Nat Commun.* 2023;14(1):2147. https://pubmed.ncbi.nlm.nih.gov/37072421/ — **[held-out]** 5-year PFS 62.6 %.
43. Al-Sawaf O, et al. **Venetoclax-obinutuzumab for previously untreated chronic lymphocytic leukemia: 6-year results of the randomized phase 3 CLL14 study.** *Blood.* 2024;144(18):1924-1935. https://pubmed.ncbi.nlm.nih.gov/39082668/ — **[held-out]** 6-year PFS 53.1 %.
44. Seymour JF, et al. **Venetoclax-rituximab in relapsed or refractory chronic lymphocytic leukemia.** *N Engl J Med.* 2018;378(12):1107-1120. https://pubmed.ncbi.nlm.nih.gov/29562156/
45. Kater AP, et al. **Fixed duration of venetoclax-rituximab in relapsed/refractory chronic lymphocytic leukemia eradicates minimal residual disease and prolongs survival: post-treatment follow-up of the MURANO phase III study.** *J Clin Oncol.* 2019;37(4):269-277. https://pubmed.ncbi.nlm.nih.gov/30523712/
46. Hillmen P, et al. **Ibrutinib plus venetoclax in relapsed/refractory chronic lymphocytic leukemia: the CLARITY study.** *J Clin Oncol.* 2019;37(30):2722-2729. https://pubmed.ncbi.nlm.nih.gov/31295041/
47. Wierda WG, et al. **Ibrutinib plus venetoclax for first-line treatment of chronic lymphocytic leukemia: primary analysis results from the minimal residual disease cohort of the randomized phase II CAPTIVATE study.** *J Clin Oncol.* 2021;39(34):3853-3865. https://pubmed.ncbi.nlm.nih.gov/34618601/ — **[held-out]** uMRD 75 % blood / 68 % marrow.
48. Tam CS, et al. **Fixed-duration ibrutinib plus venetoclax for first-line treatment of CLL: primary analysis of the CAPTIVATE FD cohort.** *Blood.* 2022;139(22):3278-3289. https://pubmed.ncbi.nlm.nih.gov/35196370/
49. Barr PM, et al. **Effective tumor debulking with ibrutinib before initiation of venetoclax: results from the CAPTIVATE minimal residual disease and fixed-duration cohorts.** *Clin Cancer Res.* 2022;28(20):4385-4391. https://pubmed.ncbi.nlm.nih.gov/35939599/
50. Kater AP, et al. **Fixed-duration ibrutinib-venetoclax in patients with chronic lymphocytic leukemia and comorbidities.** *NEJM Evid.* 2022;1(7):EVIDoa2200006. https://pubmed.ncbi.nlm.nih.gov/38319255/

## 7. Anti-CD20 antibodies (obinutuzumab)

51. Mössner E, et al. **Increasing the efficacy of CD20 antibody therapy through the engineering of a new type II anti-CD20 antibody with enhanced direct and immune effector cell-mediated B-cell cytotoxicity.** *Blood.* 2010;115(22):4393-4402. https://pubmed.ncbi.nlm.nih.gov/20194898/
52. Goede V, et al. **Obinutuzumab plus chlorambucil in patients with CLL and coexisting conditions.** *N Engl J Med.* 2014;370(12):1101-1110. https://pubmed.ncbi.nlm.nih.gov/24401022/ — **[held-out]** prolonged B-cell depletion.
53. Gibiansky E, et al. **Population pharmacokinetics of obinutuzumab (GA101) in chronic lymphocytic leukemia (CLL) and non-Hodgkin's lymphoma and exposure-response in CLL.** *CPT Pharmacometrics Syst Pharmacol.* 2014;3:e144. https://pubmed.ncbi.nlm.nih.gov/25353187/ — linear + time-varying (target-mediated) clearance.
54. Cartron G, et al. **Obinutuzumab (GA101) in relapsed/refractory chronic lymphocytic leukemia: final data from the phase 1/2 GAUGUIN study.** *Blood.* 2014;124(14):2196-2202. https://pubmed.ncbi.nlm.nih.gov/25143487/
55. Byrd JC, et al. **Randomized phase 2 study of obinutuzumab monotherapy in symptomatic, previously untreated chronic lymphocytic leukemia.** *Blood.* 2016;127(1):79-86. https://pubmed.ncbi.nlm.nih.gov/26472752/ — **[held-out]** GAGE 1000 vs 2000 mg.
56. van Meerten T, Hagenbeek A. **CD20-targeted therapy: the next generation of antibodies.** *Semin Hematol.* 2010;47(2):199-210. https://pubmed.ncbi.nlm.nih.gov/20350667/

## 8. MRD and response assessment

57. Böttcher S, et al. **Minimal residual disease quantification is an independent predictor of progression-free and overall survival in chronic lymphocytic leukemia: a multivariate analysis from the randomized GCLLSG CLL8 trial.** *J Clin Oncol.* 2012;30(9):980-988. https://pubmed.ncbi.nlm.nih.gov/22331940/
58. Thompson PA, et al. **Minimal residual disease undetectable by next-generation sequencing predicts improved outcome in CLL after chemoimmunotherapy.** *Blood.* 2019;134(22):1951-1959. https://pubmed.ncbi.nlm.nih.gov/31537528/

## 9. Modelling methods

59. Friberg LE, et al. **Model of chemotherapy-induced myelosuppression with parameter consistency across drugs.** *J Clin Oncol.* 2002;20(24):4713-4721. https://pubmed.ncbi.nlm.nih.gov/12488418/ — neutrophil transit model (MTT, γ).
60. Mager DE, Jusko WJ. **General pharmacokinetic model for drugs exhibiting target-mediated drug disposition.** *J Pharmacokinet Pharmacodyn.* 2001;28(6):507-532. https://pubmed.ncbi.nlm.nih.gov/11999290/

## Product labels (no PMID)

- IMBRUVICA (ibrutinib) US prescribing information, section 12.3 — AUC24,ss 708 ng·h/mL at 420 mg, t½ 4-6 h. **[input]**
- VENCLEXTA (venetoclax) US prescribing information, section 12.3 — 400 mg Cmax,ss 2.1 µg/mL, AUC24 32.8 µg·h/mL, tmax 5-8 h. **[input]**
- GAZYVA (obinutuzumab) prescribing information — CLL popPK: C6 Cmax 466 µg/mL, AUC 8961 µg·d/mL, CL ≈ 0.085-0.11 L/d, t½ 26-30 d. **[input / held-out]**
