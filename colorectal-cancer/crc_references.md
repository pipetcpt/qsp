# Colorectal Cancer (CRC) — QSP Model References

Validated 2026-12-16 (v2.0). Every PMID below was fetched from PubMed E-utilities and its title checked with
`python3 scripts/validate_refs.py colorectal-cancer/crc_references.md`. Citation text (authors, year, journal,
volume, pages) was generated from the PubMed record itself, not written by hand.

The v1.0 (2026-06-23) reference list carried **no PubMed links at all** — only DOIs — and two of its 40 entries
(numbers 39 and 40, attributed to "Würth R, et al. *NPJ Syst Biol Appl* 2023" and "Miao X, et al.
*J Pharmacokinet Pharmacodyn* 2022") could not be found in PubMed and appear to have been fabricated. Several
others carried the wrong volume or year. The list below replaces it entirely.

Entries marked **Calibration use** are used numerically by `crc_mrgsolve_model.R` or are a target in
`crc_validation.R`; the check identifiers refer to that script.

---

## 1. Epidemiology, molecular pathogenesis and natural history

1. Sung H, Ferlay J, Siegel RL, et al. Global Cancer Statistics 2020: GLOBOCAN Estimates of Incidence and Mortality Worldwide for 36 Cancers in 185 Countries. *CA Cancer J Clin*. 2021;71(3):209-249. [PMID 33538338](https://pubmed.ncbi.nlm.nih.gov/33538338/)
2. Fearon ER, Vogelstein B. A genetic model for colorectal tumorigenesis. *Cell*. 1990;61(5):759-67. [PMID 2188735](https://pubmed.ncbi.nlm.nih.gov/2188735/)
3. Cancer Genome Atlas Network. Comprehensive molecular characterization of human colon and rectal cancer. *Nature*. 2012;487(7407):330-7. [PMID 22810696](https://pubmed.ncbi.nlm.nih.gov/22810696/)
4. Guinney J, Dienstmann R, Wang X, et al. The consensus molecular subtypes of colorectal cancer. *Nat Med*. 2015;21(11):1350-6. [PMID 26457759](https://pubmed.ncbi.nlm.nih.gov/26457759/)
5. Clevers H, Nusse R. Wnt/β-catenin signaling and disease. *Cell*. 2012;149(6):1192-205. [PMID 22682243](https://pubmed.ncbi.nlm.nih.gov/22682243/)
6. Nusse R, Clevers H. Wnt/β-Catenin Signaling, Disease, and Emerging Therapeutic Modalities. *Cell*. 2017;169(6):985-999. [PMID 28575679](https://pubmed.ncbi.nlm.nih.gov/28575679/)
7. Scheithauer W, Rosen H, Kornek GV, et al. Randomised comparison of combination chemotherapy plus supportive care with supportive care alone in patients with metastatic colorectal cancer. *BMJ*. 1993;306(6880):752-5. [PMID 7683942](https://pubmed.ncbi.nlm.nih.gov/7683942/)
   - Calibration use: best-supportive-care arm anchors the untreated natural history (check D17)

## 2. Tumour growth kinetics

8. Seyal AR, Parekh K, Arslanoglu A, et al. Performance of tumor growth kinetics as an imaging biomarker for response assessment in colorectal liver metastases: correlation with FDG PET. *Abdom Imaging*. 2015;40(8):3043-51. [PMID 26353898](https://pubmed.ncbi.nlm.nih.gov/26353898/)
   - Calibration use: tumour volume doubling time of colorectal liver metastases (`TVDT` = 110 d; check C6)
9. Burns S, Vella M, Paciorek A, et al. Characteristics and Growth Rate of Lung Metastases in Patients With Primary Gastrointestinal Malignancies and Lung-dominant Metastatic Disease: A Retrospective Cohort Analysis. *Am J Clin Oncol*. 2022;45(1):22-27. [PMID 34864778](https://pubmed.ncbi.nlm.nih.gov/34864778/)
   - Calibration use: independent doubling-time estimate for GI-origin metastases (check C6)
10. Simeoni M, Magni P, Cammia C, et al. Predictive pharmacokinetic-pharmacodynamic modeling of tumor growth kinetics in xenograft models after administration of anticancer agents. *Cancer Res*. 2004;64(3):1094-101. [PMID 14871843](https://pubmed.ncbi.nlm.nih.gov/14871843/)
    - Calibration use: structure of the growth-plus-kill tumour model
11. Claret L, Girard P, Hoff PM, et al. Model-based prediction of phase III overall survival in colorectal cancer on the basis of phase II tumor dynamics. *J Clin Oncol*. 2009;27(25):4103-8. [PMID 19636014](https://pubmed.ncbi.nlm.nih.gov/19636014/)
    - Calibration use: resistance-driven regrowth after an initial response in mCRC (`KMUT`, `RRES`)
12. Claret L, Gupta M, Han K, et al. Evaluation of tumor-size response metrics to predict overall survival in Western and Chinese patients with first-line metastatic colorectal cancer. *J Clin Oncol*. 2013;31(17):2110-4. [PMID 23650411](https://pubmed.ncbi.nlm.nih.gov/23650411/)
13. Claret L, Bruno R. Assessment of tumor growth inhibition metrics to predict overall survival. *Clin Pharmacol Ther*. 2014;96(2):135-7. [PMID 25056390](https://pubmed.ncbi.nlm.nih.gov/25056390/)
14. An MW, Mandrekar SJ, Branda ME, et al. Comparison of continuous versus categorical tumor measurement-based metrics to predict overall survival in cancer treatment trials. *Clin Cancer Res*. 2011;17(20):6592-9. [PMID 21880789](https://pubmed.ncbi.nlm.nih.gov/21880789/)
15. Cremolini C, Loupakis F, Antoniotti C, et al. Early tumor shrinkage and depth of response predict long-term outcome in metastatic colorectal cancer patients treated with first-line chemotherapy plus bevacizumab: results from phase III TRIBE trial by the Gruppo Oncologico del Nord Ovest. *Ann Oncol*. 2015;26(6):1188-1194. [PMID 25712456](https://pubmed.ncbi.nlm.nih.gov/25712456/)
    - Calibration use: depth of response on FOLFOXIRI/bevacizumab (deterministic scenario 7)
16. Eisenhauer EA, Therasse P, Bogaerts J, et al. New response evaluation criteria in solid tumours: revised RECIST guideline (version 1.1). *Eur J Cancer*. 2009;45(2):228-47. [PMID 19097774](https://pubmed.ncbi.nlm.nih.gov/19097774/)
    - Calibration use: the −30 % / +20 %-above-nadir / ≥5 mm rules coded in `crc_recist()`

## 3. RAS/EGFR biology and acquired resistance

17. Misale S, Yaeger R, Hobor S, et al. Emergence of KRAS mutations and acquired resistance to anti-EGFR therapy in colorectal cancer. *Nature*. 2012;486(7404):532-6. [PMID 22722830](https://pubmed.ncbi.nlm.nih.gov/22722830/)
    - Calibration use: resistant-clone outgrowth under anti-EGFR pressure (check F6)
18. Diaz LA Jr, Williams RT, Wu J, et al. The molecular evolution of acquired resistance to targeted EGFR blockade in colorectal cancers. *Nature*. 2012;486(7404):537-40. [PMID 22722843](https://pubmed.ncbi.nlm.nih.gov/22722843/)
    - Calibration use: pre-existing resistant fraction of order 1e-3 (`FR0`)
19. Misale S, Di Nicolantonio F, Sartore-Bianchi A, et al. Resistance to anti-EGFR therapy in colorectal cancer: from heterogeneity to convergent evolution. *Cancer Discov*. 2014;4(11):1269-80. [PMID 25293556](https://pubmed.ncbi.nlm.nih.gov/25293556/)
20. Amado RG, Wolf M, Peeters M, et al. Wild-type KRAS is required for panitumumab efficacy in patients with metastatic colorectal cancer. *J Clin Oncol*. 2008;26(10):1626-34. [PMID 18316791](https://pubmed.ncbi.nlm.nih.gov/18316791/)
    - Calibration use: anti-EGFR therapy is null in RAS-mutant disease (`RASWT` gate; checks D10, F1)
21. Douillard JY, Oliner KS, Siena S, et al. Panitumumab-FOLFOX4 treatment and RAS mutations in colorectal cancer. *N Engl J Med*. 2013;369(11):1023-34. [PMID 24024839](https://pubmed.ncbi.nlm.nih.gov/24024839/)
    - Calibration use: extended RAS testing; confirms the null in mutant RAS (check D10)
22. Bokemeyer C, Bondarenko I, Makhson A, et al. Fluorouracil, leucovorin, and oxaliplatin with and without cetuximab in the first-line treatment of metastatic colorectal cancer. *J Clin Oncol*. 2009;27(5):663-71. [PMID 19114683](https://pubmed.ncbi.nlm.nih.gov/19114683/)

## 4. Microsatellite instability and checkpoint blockade

23. Le DT, Uram JN, Wang H, et al. PD-1 Blockade in Tumors with Mismatch-Repair Deficiency. *N Engl J Med*. 2015;372(26):2509-20. [PMID 26028255](https://pubmed.ncbi.nlm.nih.gov/26028255/)
    - Calibration use: 0/18 responses in mismatch-repair-proficient CRC — the MSS null (check D16)
24. Le DT, Durham JN, Smith KN, et al. Mismatch repair deficiency predicts response of solid tumors to PD-1 blockade. *Science*. 2017;357(6349):409-413. [PMID 28596308](https://pubmed.ncbi.nlm.nih.gov/28596308/)
    - Calibration use: antigenicity, not tissue of origin, governs the response (`ANTIG` vs `ANTIG_H`)
25. Overman MJ, McDermott R, Leach JL, et al. Nivolumab in patients with metastatic DNA mismatch repair-deficient or microsatellite instability-high colorectal cancer (CheckMate 142): an open-label, multicentre, phase 2 study. *Lancet Oncol*. 2017;18(9):1182-1191. [PMID 28734759](https://pubmed.ncbi.nlm.nih.gov/28734759/)
26. André T, Shiu KK, Kim TW, et al. Pembrolizumab in Microsatellite-Instability-High Advanced Colorectal Cancer. *N Engl J Med*. 2020;383(23):2207-2218. [PMID 33264544](https://pubmed.ncbi.nlm.nih.gov/33264544/)
    - Calibration use: KEYNOTE-177 ORR 43.8 %, median PFS 16.5 mo, 29.4 % PD as best response (checks D13-D15)
27. Galon J, Costes A, Sanchez-Cabo F, et al. Type, density, and location of immune cells within human colorectal tumors predict clinical outcome. *Science*. 2006;313(5795):1960-4. [PMID 17008531](https://pubmed.ncbi.nlm.nih.gov/17008531/)
    - Calibration use: CD8 effector density controls tumour control (`TEFF`, `KMAX_IMM`)
28. Pagès F, Berger A, Camus M, et al. Effector memory T cells, early metastasis, and survival in colorectal cancer. *N Engl J Med*. 2005;353(25):2654-66. [PMID 16371631](https://pubmed.ncbi.nlm.nih.gov/16371631/)
29. Patnaik A, Kang SP, Rasco D, et al. Phase I Study of Pembrolizumab (MK-3475; Anti-PD-1 Monoclonal Antibody) in Patients with Advanced Solid Tumors. *Clin Cancer Res*. 2015;21(19):4286-93. [PMID 25977344](https://pubmed.ncbi.nlm.nih.gov/25977344/)
    - Calibration use: near-complete PD-1 occupancy at clinical doses (check B12)
30. Anbari S, Wang H, Zhang Y, et al. Using quantitative systems pharmacology modeling to optimize combination therapy of anti-PD-L1 checkpoint inhibitor and T cell engager. *Front Pharmacol*. 2023;14:1163432. [PMID 37408756](https://pubmed.ncbi.nlm.nih.gov/37408756/)

## 5. Angiogenesis and VEGF blockade

31. Folkman J. Tumor angiogenesis: therapeutic implications. *N Engl J Med*. 1971;285(21):1182-6. [PMID 4938153](https://pubmed.ncbi.nlm.nih.gov/4938153/)
32. Jain RK. Normalization of tumor vasculature: an emerging concept in antiangiogenic therapy. *Science*. 2005;307(5706):58-62. [PMID 15637262](https://pubmed.ncbi.nlm.nih.gov/15637262/)
    - Calibration use: rationale for the perfusion state `PERF` and its floor `VFLOOR`
33. Bergers G, Hanahan D. Modes of resistance to anti-angiogenic therapy. *Nat Rev Cancer*. 2008;8(8):592-603. [PMID 18650835](https://pubmed.ncbi.nlm.nih.gov/18650835/)
    - Calibration use: VEGF-independent angiogenesis sets a floor below which bevacizumab cannot push (`VFLOOR` = 0.78)
34. Gordon MS, Margolin K, Talpaz M, et al. Phase I safety and pharmacokinetic study of recombinant human anti-vascular endothelial growth factor in patients with advanced cancer. *J Clin Oncol*. 2001;19(3):843-50. [PMID 11157038](https://pubmed.ncbi.nlm.nih.gov/11157038/)
    - Calibration use: free VEGF becomes undetectable during bevacizumab therapy (check B14)
35. Hurwitz H, Fehrenbacher L, Novotny W, et al. Bevacizumab plus irinotecan, fluorouracil, and leucovorin for metastatic colorectal cancer. *N Engl J Med*. 2004;350(23):2335-42. [PMID 15175435](https://pubmed.ncbi.nlm.nih.gov/15175435/)

## 6. Cytotoxic mechanism of action

36. Longley DB, Harkin DP, Johnston PG. 5-fluorouracil: mechanisms of action and clinical strategies. *Nat Rev Cancer*. 2003;3(5):330-8. [PMID 12724731](https://pubmed.ncbi.nlm.nih.gov/12724731/)
    - Calibration use: FdUMP–thymidylate-synthase inhibition motivates the 5-FU effect compartment `FUE`
37. Chaney SG, Campbell SL, Bassett E, et al. Recognition and processing of cisplatin- and oxaliplatin-DNA adducts. *Crit Rev Oncol Hematol*. 2005;53(1):3-11. [PMID 15607931](https://pubmed.ncbi.nlm.nih.gov/15607931/)
    - Calibration use: adduct formation and nucleotide-excision repair (`KADD`, `KREP`)
38. Mathijssen RH, Verweij J, Loos WJ, et al. Irinotecan pharmacokinetics-pharmacodynamics: the clinical relevance of prolonged exposure to SN-38. *Br J Cancer*. 2002;87(2):144-50. [PMID 12107833](https://pubmed.ncbi.nlm.nih.gov/12107833/)
    - Calibration use: time above threshold, not peak, drives SN-38 effect (`KE0_SN`)
39. Meyer CT, Wooten DJ, Paudel BB, et al. Quantifying Drug Combination Synergy along Potency and Efficacy Axes. *Cell Syst*. 2019;8(2):97-108.e16. [PMID 30797775](https://pubmed.ncbi.nlm.nih.gov/30797775/)
    - Calibration use: justification for the sub-additive combination term `EKAP`

## 7. Pharmacokinetics

40. Briki M, Thoueille P, Joerger M, et al. Model-based meta-analysis of individual patient data for the characterization of intravenous 5-fluorouracil population pharmacokinetics. *Cancer Chemother Pharmacol*. 2026;96(1). [PMID 42283826](https://pubmed.ncbi.nlm.nih.gov/42283826/)
    - Calibration use: 5-FU clearance and volume (`CL_FU` = 170 L/h, `V1_FU` = 25 L; checks B1, B2)
41. Gamelin E, Delva R, Jacob J, et al. Individual fluorouracil dose adjustment based on pharmacokinetic follow-up compared with conventional dosage: results of a multicenter randomized trial of patients with metastatic colorectal cancer. *J Clin Oncol*. 2008;26(13):2099-105. [PMID 18445839](https://pubmed.ncbi.nlm.nih.gov/18445839/)
    - Calibration use: target 5-FU AUC band for infusional regimens (checks B1, B2)
42. Milano G, Etienne MC, Renée N, et al. Relationship between fluorouracil systemic exposure and tumor response and patient survival. *J Clin Oncol*. 1994;12(6):1291-5. [PMID 8201391](https://pubmed.ncbi.nlm.nih.gov/8201391/)
43. Graham MA, Lockwood GF, Greenslade D, et al. Clinical pharmacokinetics of oxaliplatin: a critical review. *Clin Cancer Res*. 2000;6(4):1205-18. [PMID 10778943](https://pubmed.ncbi.nlm.nih.gov/10778943/)
    - Calibration use: ultrafiltrable-platinum Cmax and disposition (`CL_OX`, `V1_OX`, `V2_OX`; check B3)
44. Mathijssen RH, van Alphen RJ, Verweij J, et al. Clinical pharmacokinetics and metabolism of irinotecan (CPT-11). *Clin Cancer Res*. 2001;7(8):2182-94. [PMID 11489791](https://pubmed.ncbi.nlm.nih.gov/11489791/)
    - Calibration use: irinotecan and SN-38 Cmax and AUC (`CL_IRI`, `FM_SN`, `V_SN`; checks B4-B6)
45. Lu JF, Bruno R, Eppler S, et al. Clinical pharmacokinetics of bevacizumab in patients with solid tumors. *Cancer Chemother Pharmacol*. 2008;62(5):779-86. [PMID 18205003](https://pubmed.ncbi.nlm.nih.gov/18205003/)
    - Calibration use: bevacizumab clearance 0.2 L/day and ~20-day half-life (`CL_BEV`; checks B8, B9).
      v1 entered this as 0.197 L per hour, a 24-fold error that left no accumulation at all.
46. Tan AR, Moore DF, Hidalgo M, et al. Pharmacokinetics of cetuximab after administration of escalating single dosing and weekly fixed dosing in patients with solid tumors. *Clin Cancer Res*. 2006;12(21):6517-22. [PMID 17065274](https://pubmed.ncbi.nlm.nih.gov/17065274/)
    - Calibration use: cetuximab trough on 250 mg/m² weekly (`CL_CTX`; check B10)
47. Ahamadi M, Freshwater T, Prohn M, et al. Model-Based Characterization of the Pharmacokinetics of Pembrolizumab: A Humanized Anti-PD-1 Monoclonal Antibody in Advanced Solid Tumors. *CPT Pharmacometrics Syst Pharmacol*. 2017;6(1):49-57. [PMID 27863186](https://pubmed.ncbi.nlm.nih.gov/27863186/)
    - Calibration use: pembrolizumab clearance 0.21 L/day, ~22-day half-life (`CL_PEM`; check B11)

## 8. Pharmacogenetics

48. Innocenti F, Undevia SD, Iyer L, et al. Genetic variants in the UDP-glucuronosyltransferase 1A1 gene predict the risk of severe neutropenia of irinotecan. *J Clin Oncol*. 2004;22(8):1382-8. [PMID 15007088](https://pubmed.ncbi.nlm.nih.gov/15007088/)
    - Calibration use: `UGTPM` raises SN-38 exposure and neutropenia (checks B7, F10)
49. Zhang X, Yin JF, Zhang J, et al. UGT1A1*6 polymorphisms are correlated with irinotecan-induced neutropenia: a systematic review and meta-analysis. *Cancer Chemother Pharmacol*. 2017;80(1):135-149. [PMID 28585035](https://pubmed.ncbi.nlm.nih.gov/28585035/)
50. Deenen MJ, Meulendijks D, Cats A, et al. Upfront Genotyping of DPYD*2A to Individualize Fluoropyrimidine Therapy: A Safety and Cost Analysis. *J Clin Oncol*. 2016;34(3):227-34. [PMID 26573078](https://pubmed.ncbi.nlm.nih.gov/26573078/)
    - Calibration use: partial DPD deficiency roughly halves 5-FU clearance (`DPDdef`; check F9)

## 9. Myelosuppression

51. Friberg LE, Henningsson A, Maas H, et al. Model of chemotherapy-induced myelosuppression with parameter consistency across drugs. *J Clin Oncol*. 2002;20(24):4713-21. [PMID 12488418](https://pubmed.ncbi.nlm.nih.gov/12488418/)
    - Calibration use: the five-compartment transit chain, `MTT` = 125 h, `GAM` = 0.17 (checks E5, E6)

## 10. Pivotal clinical trials used as calibration targets

52. André T, Boni C, Mounedji-Boudiaf L, et al. Oxaliplatin, fluorouracil, and leucovorin as adjuvant treatment for colon cancer. *N Engl J Med*. 2004;350(23):2343-51. [PMID 15175436](https://pubmed.ncbi.nlm.nih.gov/15175436/)
    - Calibration use: MOSAIC — 41 % grade 3/4 neutropenia on FOLFOX4 (check E1)
53. Tournigand C, André T, Achille E, et al. FOLFIRI followed by FOLFOX6 or the reverse sequence in advanced colorectal cancer: a randomized GERCOR study. *J Clin Oncol*. 2004;22(2):229-37. [PMID 14657227](https://pubmed.ncbi.nlm.nih.gov/14657227/)
    - Calibration use: FOLFIRI median PFS 8.5 mo, FOLFOX 8.0 mo (checks D2, D4)
54. Saltz LB, Clarke S, Díaz-Rubio E, et al. Bevacizumab in combination with oxaliplatin-based chemotherapy as first-line therapy in metastatic colorectal cancer: a randomized phase III study. *J Clin Oncol*. 2008;26(12):2013-9. [PMID 18421054](https://pubmed.ncbi.nlm.nih.gov/18421054/)
    - Calibration use: NO16966 — PFS 9.4 vs 8.0 mo with ORR 47 vs 49 %, the result that forces bevacizumab to be
      cytostatic rather than cytotoxic (checks D5-D7, F5)
55. Van Cutsem E, Köhne CH, Hitre E, et al. Cetuximab and chemotherapy as initial treatment for metastatic colorectal cancer. *N Engl J Med*. 2009;360(14):1408-17. [PMID 19339720](https://pubmed.ncbi.nlm.nih.gov/19339720/)
    - Calibration use: CRYSTAL — FOLFIRI ORR 38.7 %, PFS 8.0 mo overall (checks D3, D4)
56. Van Cutsem E, Köhne CH, Láng I, et al. Cetuximab plus irinotecan, fluorouracil, and leucovorin as first-line treatment for metastatic colorectal cancer: updated analysis of overall survival according to tumor KRAS and BRAF mutation status. *J Clin Oncol*. 2011;29(15):2011-9. [PMID 21502544](https://pubmed.ncbi.nlm.nih.gov/21502544/)
    - Calibration use: KRAS wild type ORR 57.3 % and PFS 9.9 mo vs 39.7 % / 8.4 mo (checks D8, D9)
57. Loupakis F, Cremolini C, Masi G, et al. Initial therapy with FOLFOXIRI and bevacizumab for metastatic colorectal cancer. *N Engl J Med*. 2014;371(17):1609-18. [PMID 25337750](https://pubmed.ncbi.nlm.nih.gov/25337750/)
    - Calibration use: TRIBE — ORR 65 %, PFS 12.1 mo, 50 % grade 3/4 neutropenia (checks D11, D12, E3)
58. Grothey A, Van Cutsem E, Sobrero A, et al. Regorafenib monotherapy for previously treated metastatic colorectal cancer (CORRECT): an international, multicentre, randomised, placebo-controlled, phase 3 trial. *Lancet*. 2013;381(9863):303-12. [PMID 23177514](https://pubmed.ncbi.nlm.nih.gov/23177514/)
    - Calibration use: ORR 1.0 %, PFS 1.9 vs 1.7 mo — the near-null benchmark (checks D18-D20)
59. Mayer RJ, Van Cutsem E, Falcone A, et al. Randomized trial of TAS-102 for refractory metastatic colorectal cancer. *N Engl J Med*. 2015;372(20):1909-19. [PMID 25970050](https://pubmed.ncbi.nlm.nih.gov/25970050/)
60. Tabernero J, Grothey A, Van Cutsem E, et al. Encorafenib Plus Cetuximab as a New Standard of Care for Previously Treated BRAF V600E-Mutant Metastatic Colorectal Cancer: Updated Survival Results and Subgroup Analyses from the BEACON Study. *J Clin Oncol*. 2021;39(4):273-284. [PMID 33503393](https://pubmed.ncbi.nlm.nih.gov/33503393/)

## 11. Biomarkers (CEA and circulating tumour DNA)

61. Locker GY, Hamilton S, Harris J, et al. ASCO 2006 update of recommendations for the use of tumor markers in gastrointestinal cancer. *J Clin Oncol*. 2006;24(33):5313-27. [PMID 17060676](https://pubmed.ncbi.nlm.nih.gov/17060676/)
    - Calibration use: CEA turnover and its lag behind the tumour (`KOUT_CEA`; check F7)
62. Moretto R, Rossini D, Conca V, et al. CEA increase as a marker of disease progression after first-line induction therapy in metastatic colorectal cancer patients. A pooled analysis of TRIBE and TRIBE2 studies. *Br J Cancer*. 2021;125(6):839-845. [PMID 34253871](https://pubmed.ncbi.nlm.nih.gov/34253871/)
63. Salfati D, Huot M, Aparicio T, et al. Carcinoembryonic antigen kinetics predict response to first-line treatment in metastatic colorectal cancer: Analysis from PRODIGE 9 trial. *Dig Liver Dis*. 2023;55(6):791-798. [PMID 36725401](https://pubmed.ncbi.nlm.nih.gov/36725401/)
64. Diehl F, Schmidt K, Choti MA, et al. Circulating mutant DNA to assess tumor dynamics. *Nat Med*. 2008;14(9):985-90. [PMID 18670422](https://pubmed.ncbi.nlm.nih.gov/18670422/)
    - Calibration use: ctDNA half-life of about 2 h and its post-treatment surge (`KOUT_CT`; checks F8, F8b)
65. Tie J, Wang Y, Tomasetti C, et al. Circulating tumor DNA analysis detects minimal residual disease and predicts recurrence in patients with stage II colon cancer. *Sci Transl Med*. 2016;8(346):346ra92. [PMID 27384348](https://pubmed.ncbi.nlm.nih.gov/27384348/)
66. Tie J, Cohen JD, Wang Y, et al. Circulating Tumor DNA Analyses as Markers of Recurrence Risk and Benefit of Adjuvant Therapy for Stage III Colon Cancer. *JAMA Oncol*. 2019;5(12):1710-1717. [PMID 31621801](https://pubmed.ncbi.nlm.nih.gov/31621801/)
