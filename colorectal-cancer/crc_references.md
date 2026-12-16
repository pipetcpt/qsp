# Colorectal cancer QSP model — references

Verified 2026-12-16 against PubMed E-utilities (`python3 scripts/validate_refs.py colorectal-cancer/crc_references.md`). Citation text is generated from the PubMed record. "Calibration use" marks sources whose numbers set or test model parameters (see `crc_validation_output.txt`).

## 1. Epidemiology, molecular pathogenesis and subtypes

1. Sung H, Ferlay J, Siegel RL et al. **Global Cancer Statistics 2020: GLOBOCAN Estimates of Incidence and Mortality Worldwide for 36 Cancers in 185 Countries.** *CA Cancer J Clin*. 2021;71:209-249. [PMID 33538338](https://pubmed.ncbi.nlm.nih.gov/33538338/)
2. Fearon ER, Vogelstein B. **A genetic model for colorectal tumorigenesis.** *Cell*. 1990;61:759-67. [PMID 2188735](https://pubmed.ncbi.nlm.nih.gov/2188735/)
3. Cancer Genome Atlas Network. **Comprehensive molecular characterization of human colon and rectal cancer.** *Nature*. 2012;487:330-7. [PMID 22810696](https://pubmed.ncbi.nlm.nih.gov/22810696/)
4. Guinney J, Dienstmann R, Wang X et al. **The consensus molecular subtypes of colorectal cancer.** *Nat Med*. 2015;21:1350-6. [PMID 26457759](https://pubmed.ncbi.nlm.nih.gov/26457759/)
5. Le DT, Uram JN, Wang H et al. **PD-1 Blockade in Tumors with Mismatch-Repair Deficiency.** *N Engl J Med*. 2015;372:2509-20. [PMID 26028255](https://pubmed.ncbi.nlm.nih.gov/26028255/)  
   Rationale for MSI-H antigenicity (AG_MSI >> AG_MSS).

## 2. Guidelines

6. Cervantes A, Adam R, Roselló S et al. **Metastatic colorectal cancer: ESMO Clinical Practice Guideline for diagnosis, treatment and follow-up.** *Ann Oncol*. 2023;34:10-32. [PMID 36307056](https://pubmed.ncbi.nlm.nih.gov/36307056/)
7. Benson AB, Venook AP, Al-Hawary MM et al. **Colon Cancer, Version 2.2021, NCCN Clinical Practice Guidelines in Oncology.** *J Natl Compr Canc Netw*. 2021;19:329-359. [PMID 33724754](https://pubmed.ncbi.nlm.nih.gov/33724754/)
8. Locker GY, Hamilton S, Harris J et al. **ASCO 2006 update of recommendations for the use of tumor markers in gastrointestinal cancer.** *J Clin Oncol*. 2006;24:5313-27. [PMID 17060676](https://pubmed.ncbi.nlm.nih.gov/17060676/)  
   CEA monitoring during therapy for metastatic disease.

## 3. First-line cytotoxic chemotherapy (calibration)

9. de Gramont A, Figer A, Seymour M et al. **Leucovorin and fluorouracil with or without oxaliplatin as first-line treatment in advanced colorectal cancer.** *J Clin Oncol*. 2000;18:2938-47. [PMID 10944126](https://pubmed.ncbi.nlm.nih.gov/10944126/)  
   Calibration use: LV5FU2 ORR 22.3 %, PFS 6.2 mo, grade 3-4 neutropenia 5.3 %; FOLFOX4 ORR 50.7 %, PFS 9.0 mo, neutropenia 41.7 %.
10. Tournigand C, André T, Achille E et al. **FOLFIRI followed by FOLFOX6 or the reverse sequence in advanced colorectal cancer: a randomized GERCOR study.** *J Clin Oncol*. 2004;22:229-37. [PMID 14657227](https://pubmed.ncbi.nlm.nih.gov/14657227/)  
   Calibration use: FOLFIRI ORR 56 %, PFS 8.5 mo, neutropenia 24 %; FOLFOX6 ORR 54 %, PFS 8.0 mo, neutropenia 44 %, grade 3 neuropathy 34 %.
11. Tournigand C, Cervantes A, Figer A et al. **OPTIMOX1: a randomized study of FOLFOX4 or FOLFOX7 with oxaliplatin in a stop-and-Go fashion in advanced colorectal cancer--a GERCOR study.** *J Clin Oncol*. 2006;24:394-400. [PMID 16421419](https://pubmed.ncbi.nlm.nih.gov/16421419/)  
   Stop-and-go oxaliplatin; motivates the oxaliplatin-cycle cap input.
12. André T, Boni C, Mounedji-Boudiaf L et al. **Oxaliplatin, fluorouracil, and leucovorin as adjuvant treatment for colon cancer.** *N Engl J Med*. 2004;350:2343-51. [PMID 15175436](https://pubmed.ncbi.nlm.nih.gov/15175436/)  
   Calibration use: grade 3 sensory neuropathy 12.4 % during 12 cycles of FOLFOX4.
13. Falcone A, Ricci S, Brunetti I et al. **Phase III trial of infusional fluorouracil, leucovorin, oxaliplatin, and irinotecan (FOLFOXIRI) compared with infusional fluorouracil, leucovorin, and irinotecan (FOLFIRI) as first-line treatment for metastatic colorectal cancer: the Gruppo Oncologico Nord Ovest.** *J Clin Oncol*. 2007;25:1670-6. [PMID 17470860](https://pubmed.ncbi.nlm.nih.gov/17470860/)  
   Context: FOLFOXIRI intensification (not simulated).
14. Cassidy J, Clarke S, Díaz-Rubio E et al. **Randomized phase III study of capecitabine plus oxaliplatin compared with fluorouracil/folinic acid plus oxaliplatin as first-line therapy for metastatic colorectal cancer.** *J Clin Oncol*. 2008;26:2006-12. [PMID 18421053](https://pubmed.ncbi.nlm.nih.gov/18421053/)  
   NO16966 chemotherapy backbone (XELOX vs FOLFOX4).

## 4. Anti-VEGF therapy

15. Saltz LB, Clarke S, Díaz-Rubio E et al. **Bevacizumab in combination with oxaliplatin-based chemotherapy as first-line therapy in metastatic colorectal cancer: a randomized phase III study.** *J Clin Oncol*. 2008;26:2013-9. [PMID 18421054](https://pubmed.ncbi.nlm.nih.gov/18421054/)  
   Calibration use: PFS 9.4 vs 8.0 mo (HR 0.83), ORR 47 vs 49 %; fixes EMAX_BEV.
16. Hurwitz H, Fehrenbacher L, Novotny W et al. **Bevacizumab plus irinotecan, fluorouracil, and leucovorin for metastatic colorectal cancer.** *N Engl J Med*. 2004;350:2335-42. [PMID 15175435](https://pubmed.ncbi.nlm.nih.gov/15175435/)  
   Validation target: IFL+bevacizumab PFS 10.6 vs 6.2 mo (recorded miss, different backbone).
17. Lu JF, Bruno R, Eppler S et al. **Clinical pharmacokinetics of bevacizumab in patients with solid tumors.** *Cancer Chemother Pharmacol*. 2008;62:779-86. [PMID 18205003](https://pubmed.ncbi.nlm.nih.gov/18205003/)  
   Bevacizumab population PK (CL, Vc, t1/2 ~20 d).
18. Presta LG, Chen H, O'Connor SJ et al. **Humanization of an anti-vascular endothelial growth factor monoclonal antibody for the therapy of solid tumors and other disorders.** *Cancer Res*. 1997;57:4593-9. [PMID 9377574](https://pubmed.ncbi.nlm.nih.gov/9377574/)  
   Bevacizumab VEGF-A affinity (KD_BEV).

## 5. Anti-EGFR therapy and RAS

19. Van Cutsem E, Köhne CH, Hitre E et al. **Cetuximab and chemotherapy as initial treatment for metastatic colorectal cancer.** *N Engl J Med*. 2009;360:1408-17. [PMID 19339720](https://pubmed.ncbi.nlm.nih.gov/19339720/)  
   CRYSTAL primary report.
20. Van Cutsem E, Lenz HJ, Köhne CH et al. **Fluorouracil, leucovorin, and irinotecan plus cetuximab treatment and RAS mutations in colorectal cancer.** *J Clin Oncol*. 2015;33:692-700. [PMID 25605843](https://pubmed.ncbi.nlm.nih.gov/25605843/)  
   Calibration use: RAS-WT FOLFIRI+cetuximab ORR 66.3 vs 38.6 %, PFS 11.4 vs 8.4 mo; no benefit in RAS-mutant.
21. Karapetis CS, Khambata-Ford S, Jonker DJ et al. **K-ras mutations and benefit from cetuximab in advanced colorectal cancer.** *N Engl J Med*. 2008;359:1757-65. [PMID 18946061](https://pubmed.ncbi.nlm.nih.gov/18946061/)  
   Validation target: cetuximab monotherapy KRAS-WT ORR 12.8 %, PFS 3.7 vs 1.9 mo, OS 9.5 vs 4.8 mo (recorded miss).
22. Douillard JY, Oliner KS, Siena S et al. **Panitumumab-FOLFOX4 treatment and RAS mutations in colorectal cancer.** *N Engl J Med*. 2013;369:1023-34. [PMID 24024839](https://pubmed.ncbi.nlm.nih.gov/24024839/)  
   PRIME: RAS-mutant harm/no-benefit of anti-EGFR.
23. Heinemann V, von Weikersthal LF, Decker T et al. **FOLFIRI plus cetuximab versus FOLFIRI plus bevacizumab as first-line treatment for patients with metastatic colorectal cancer (FIRE-3): a randomised, open-label, phase 3 trial.** *Lancet Oncol*. 2014;15:1065-75. [PMID 25088940](https://pubmed.ncbi.nlm.nih.gov/25088940/)  
   FIRE-3: FOLFIRI+cetuximab vs FOLFIRI+bevacizumab.
24. Diaz LA Jr, Williams RT, Wu J et al. **The molecular evolution of acquired resistance to targeted EGFR blockade in colorectal cancers.** *Nature*. 2012;486:537-40. [PMID 22722843](https://pubmed.ncbi.nlm.nih.gov/22722843/)  
   Emergence of RAS-mutant subclones under EGFR blockade (X clone).
25. Misale S, Di Nicolantonio F, Sartore-Bianchi A et al. **Resistance to anti-EGFR therapy in colorectal cancer: from heterogeneity to convergent evolution.** *Cancer Discov*. 2014;4:1269-80. [PMID 25293556](https://pubmed.ncbi.nlm.nih.gov/25293556/)  
   Convergent evolution of anti-EGFR resistance (X clone).
26. Fracasso PM, Burris H 3rd, Arquette MA et al. **A phase 1 escalating single-dose and weekly fixed-dose study of cetuximab: pharmacokinetic and pharmacodynamic rationale for dosing.** *Clin Cancer Res*. 2007;13:986-93. [PMID 17289894](https://pubmed.ncbi.nlm.nih.gov/17289894/)  
   Cetuximab PK/PD, saturable clearance.
27. Dirks NL, Nolting A, Kovar A et al. **Population pharmacokinetics of cetuximab in patients with squamous cell carcinoma of the head and neck.** *J Clin Pharmacol*. 2008;48:267-78. [PMID 18218786](https://pubmed.ncbi.nlm.nih.gov/18218786/)  
   Cetuximab population PK (linear + Michaelis-Menten clearance).
28. Li S, Schmitz KR, Jeffrey PD et al. **Structural basis for inhibition of the epidermal growth factor receptor by cetuximab.** *Cancer Cell*. 2005;7:301-11. [PMID 15837620](https://pubmed.ncbi.nlm.nih.gov/15837620/)  
   Cetuximab-EGFR binding mode.

## 6. Immunotherapy in MSI-H / dMMR

29. André T, Shiu KK, Kim TW et al. **Pembrolizumab in Microsatellite-Instability-High Advanced Colorectal Cancer.** *N Engl J Med*. 2020;383:2207-2218. [PMID 33264544](https://pubmed.ncbi.nlm.nih.gov/33264544/)  
   Calibration use: pembrolizumab ORR 43.8 %, CR 11.1 %, PD 29.4 %, PFS 16.5 vs 8.2 mo, chemotherapy ORR 33.1 %.
30. Diaz LA Jr, Shiu KK, Kim TW et al. **Pembrolizumab versus chemotherapy for microsatellite instability-high or mismatch repair-deficient metastatic colorectal cancer (KEYNOTE-177): final analysis of a randomised, open-label, phase 3 study.** *Lancet Oncol*. 2022;23:659-670. [PMID 35427471](https://pubmed.ncbi.nlm.nih.gov/35427471/)  
   KEYNOTE-177 final OS analysis.
31. Le DT, Diaz LA Jr, Kim TW et al. **Pembrolizumab for previously treated, microsatellite instability-high/mismatch repair-deficient advanced colorectal cancer: final analysis of KEYNOTE-164.** *Eur J Cancer*. 2023;186:185-195. [PMID 37141828](https://pubmed.ncbi.nlm.nih.gov/37141828/)  
   KEYNOTE-164 previously treated MSI-H mCRC.
32. Ahamadi M, Freshwater T, Prohn M et al. **Model-Based Characterization of the Pharmacokinetics of Pembrolizumab: A Humanized Anti-PD-1 Monoclonal Antibody in Advanced Solid Tumors.** *CPT Pharmacometrics Syst Pharmacol*. 2017;6:49-57. [PMID 27863186](https://pubmed.ncbi.nlm.nih.gov/27863186/)  
   Pembrolizumab population PK (CL 0.22 L/d, Vc 3.48 L).

## 7. Refractory disease

33. Grothey A, Van Cutsem E, Sobrero A et al. **Regorafenib monotherapy for previously treated metastatic colorectal cancer (CORRECT): an international, multicentre, randomised, placebo-controlled, phase 3 trial.** *Lancet*. 2013;381:303-12. [PMID 23177514](https://pubmed.ncbi.nlm.nih.gov/23177514/)  
   Calibration use: regorafenib OS 6.4 vs 5.0 mo (HR 0.77), PFS 1.9 vs 1.7 mo, disease control 41 vs 15 %; fixes CRC_H0, CRC_GH, EMAX_REG.
34. Strumberg D, Scheulen ME, Schultheis B et al. **Regorafenib (BAY 73-4506) in advanced colorectal cancer: a phase I study.** *Br J Cancer*. 2012;106:1722-7. [PMID 22568966](https://pubmed.ncbi.nlm.nih.gov/22568966/)  
   Regorafenib phase I PK.
35. Mayer RJ, Van Cutsem E, Falcone A et al. **Randomized trial of TAS-102 for refractory metastatic colorectal cancer.** *N Engl J Med*. 2015;372:1909-19. [PMID 25970050](https://pubmed.ncbi.nlm.nih.gov/25970050/)  
   RECOURSE (trifluridine/tipiracil); context, not simulated.
36. Kopetz S, Grothey A, Yaeger R et al. **Encorafenib, Binimetinib, and Cetuximab in BRAF V600E-Mutated Colorectal Cancer.** *N Engl J Med*. 2019;381:1632-1643. [PMID 31566309](https://pubmed.ncbi.nlm.nih.gov/31566309/)  
   Context only; the BRAF V600E triplet is not simulated.

## 8. Cytotoxic pharmacokinetics and pharmacogenetics

37. Kaldate RR, Haregewoin A, Grier CE et al. **Modeling the 5-fluorouracil area under the curve versus dose relationship to develop a pharmacokinetic dosing algorithm for colorectal cancer patients receiving FOLFOX6.** *Oncologist*. 2012;17:296-302. [PMID 22382460](https://pubmed.ncbi.nlm.nih.gov/22382460/)  
   5-FU AUC vs dose; calibration of VM_FU (infusion AUC ~20 mg*h/L).
38. Saam J, Critchfield GC, Hamilton SA et al. **Body surface area-based dosing of 5-fluoruracil results in extensive interindividual variability in 5-fluorouracil exposure in colorectal cancer patients on FOLFOX regimens.** *Clin Colorectal Cancer*. 2011;10:203-6. [PMID 21855044](https://pubmed.ncbi.nlm.nih.gov/21855044/)  
   Between-patient spread of 5-FU AUC under BSA dosing (vpop VM_FU w 0.35).
39. Gamelin E, Delva R, Jacob J et al. **Individual fluorouracil dose adjustment based on pharmacokinetic follow-up compared with conventional dosage: results of a multicenter randomized trial of patients with metastatic colorectal cancer.** *J Clin Oncol*. 2008;26:2099-105. [PMID 18445839](https://pubmed.ncbi.nlm.nih.gov/18445839/)  
   5-FU PK-guided dosing; AUC target 20-30 mg*h/L.
40. Gamelin E, Boisdron-Celle M, Delva R et al. **Long-term weekly treatment of colorectal metastatic cancer with fluorouracil and leucovorin: results of a multicentric prospective trial of fluorouracil dosage optimization by pharmacokinetic monitoring in 152 patients.** *J Clin Oncol*. 1998;16:1470-8. [PMID 9552054](https://pubmed.ncbi.nlm.nih.gov/9552054/)  
   5-FU PK-guided weekly dosing.
41. Graham MA, Lockwood GF, Greenslade D et al. **Clinical pharmacokinetics of oxaliplatin: a critical review.** *Clin Cancer Res*. 2000;6:1205-18. [PMID 10778943](https://pubmed.ncbi.nlm.nih.gov/10778943/)  
   Oxaliplatin ultrafilterable platinum PK.
42. Delord JP, Umlil A, Guimbaud R et al. **Population pharmacokinetics of oxaliplatin.** *Cancer Chemother Pharmacol*. 2003;51:127-31. [PMID 12647013](https://pubmed.ncbi.nlm.nih.gov/12647013/)  
   Oxaliplatin population PK.
43. Mathijssen RH, van Alphen RJ, Verweij J et al. **Clinical pharmacokinetics and metabolism of irinotecan (CPT-11).** *Clin Cancer Res*. 2001;7:2182-94. [PMID 11489791](https://pubmed.ncbi.nlm.nih.gov/11489791/)  
   Irinotecan and SN-38 PK and metabolism.
44. Klein CE, Gupta E, Reid JM et al. **Population pharmacokinetic model for irinotecan and two of its metabolites, SN-38 and SN-38 glucuronide.** *Clin Pharmacol Ther*. 2002;72:638-47. [PMID 12496745](https://pubmed.ncbi.nlm.nih.gov/12496745/)  
   Irinotecan/SN-38/SN-38G population PK structure.
45. Innocenti F, Undevia SD, Iyer L et al. **Genetic variants in the UDP-glucuronosyltransferase 1A1 gene predict the risk of severe neutropenia of irinotecan.** *J Clin Oncol*. 2004;22:1382-8. [PMID 15007088](https://pubmed.ncbi.nlm.nih.gov/15007088/)  
   UGT1A1*28 and irinotecan neutropenia (UGT_RED, SN-38 AUC ~2-fold).

## 9. Tumour dynamics, biomarkers and modelling methods

46. Claret L, Girard P, Hoff PM et al. **Model-based prediction of phase III overall survival in colorectal cancer on the basis of phase II tumor dynamics.** *J Clin Oncol*. 2009;27:4103-8. [PMID 19636014](https://pubmed.ncbi.nlm.nih.gov/19636014/)  
   Claret tumour-size model; growth rate KL 0.021/week (G0 prior).
47. Claret L, Gupta M, Han K et al. **Evaluation of tumor-size response metrics to predict overall survival in Western and Chinese patients with first-line metastatic colorectal cancer.** *J Clin Oncol*. 2013;31:2110-4. [PMID 23650411](https://pubmed.ncbi.nlm.nih.gov/23650411/)  
   Tumour-size metrics and OS in first-line mCRC.
48. Maitland ML, Wilkerson J, Karovic S et al. **Enhanced Detection of Treatment Effects on Metastatic Colorectal Cancer with Volumetric CT Measurements for Tumor Burden Growth Rate Evaluation.** *Clin Cancer Res*. 2020;26:6464-6474. [PMID 32988968](https://pubmed.ncbi.nlm.nih.gov/32988968/)  
   Volumetric tumour-burden growth rate in mCRC.
49. Bruno R, Bottino D, de Alwis DP et al. **Progress and Opportunities to Advance Clinical Cancer Therapeutics Using Tumor Dynamic Models.** *Clin Cancer Res*. 2020;26:1787-1795. [PMID 31871299](https://pubmed.ncbi.nlm.nih.gov/31871299/)  
   Tumour dynamic models in oncology drug development.
50. Simeoni M, Magni P, Cammia C et al. **Predictive pharmacokinetic-pharmacodynamic modeling of tumor growth kinetics in xenograft models after administration of anticancer agents.** *Cancer Res*. 2004;64:1094-101. [PMID 14871843](https://pubmed.ncbi.nlm.nih.gov/14871843/)  
   Damaged-cell transit compartments (K1, K2).
51. Friberg LE, Henningsson A, Maas H et al. **Model of chemotherapy-induced myelosuppression with parameter consistency across drugs.** *J Clin Oncol*. 2002;20:4713-21. [PMID 12488418](https://pubmed.ncbi.nlm.nih.gov/12488418/)  
   Semi-mechanistic neutropenia model (PROL, T1-T3, CIRC).
52. Diehl F, Schmidt K, Choti MA et al. **Circulating mutant DNA to assess tumor dynamics.** *Nat Med*. 2008;14:985-90. [PMID 18670422](https://pubmed.ncbi.nlm.nih.gov/18670422/)  
   ctDNA half-life 114 min (KCT).
53. Garlan F, Laurent-Puig P, Sefrioui D et al. **Early Evaluation of Circulating Tumor DNA as Marker of Therapeutic Efficacy in Metastatic Colorectal Cancer Patients (PLACOL Study).** *Clin Cancer Res*. 2017;23:5416-5425. [PMID 28576867](https://pubmed.ncbi.nlm.nih.gov/28576867/)  
   Early ctDNA change predicts response in mCRC (biomarker check).
54. Tie J, Wang Y, Tomasetti C et al. **Circulating tumor DNA analysis detects minimal residual disease and predicts recurrence in patients with stage II colon cancer.** *Sci Transl Med*. 2016;8:346ra92. [PMID 27384348](https://pubmed.ncbi.nlm.nih.gov/27384348/)  
   ctDNA minimal residual disease in colon cancer.
55. Nagai Y, Beppu T, Sakamoto Y et al. **Carcinoembryonic antigen half-life is an early predictor of therapeutic effects in induction chemotherapy for liver metastases from colorectal cancer.** *Anticancer Res*. 2014;34:5529-35. [PMID 25275051](https://pubmed.ncbi.nlm.nih.gov/25275051/)  
   CEA half-life during induction chemotherapy (KCEA).
56. Sturgeon CM, Duffy MJ, Stenman UH et al. **National Academy of Clinical Biochemistry laboratory medicine practice guidelines for use of tumor markers in testicular, prostate, colorectal, breast, and ovarian cancers.** *Clin Chem*. 2008;54:e11-79. [PMID 19042984](https://pubmed.ncbi.nlm.nih.gov/19042984/)  
   Tumour-marker practice guidelines (CEA).

## 10. Product labels (no PMID)

- Eloxatin (oxaliplatin) US prescribing information — ultrafilterable Pt Cmax 0.814 µg/mL, AUC0-48 4.25 µg·h/mL, CL 10-17 L/h.
- Camptosar (irinotecan) US prescribing information — 125 mg/m²: irinotecan Cmax 1.66 µg/mL; SN-38 Cmax 26.3 ng/mL, AUC 229 ng·h/mL; CL 13.3 L/h/m².
- Avastin (bevacizumab) US prescribing information — CL 0.23 L/d, Vc 2.9 L, t½ ~20 d.
- Erbitux (cetuximab) US prescribing information — steady-state peak 168-235 µg/mL, trough 41-85 µg/mL.
- Keytruda (pembrolizumab) US prescribing information — PD-1 KD 29 pM; accumulation 2.1-fold with q3w dosing.
- Stivarga (regorafenib) US prescribing information — steady-state Cmax 3.9 µg/mL, AUC 70.4 µg·h/mL, t½ 28 h.
- Fluorouracil injection US prescribing information — plasma elimination half-life after bolus ~16 min.
