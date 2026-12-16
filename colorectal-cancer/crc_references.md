# Colorectal Cancer (CRC) — QSP Model References

> CRC QSP model v2.0 references, revalidated 2026-12-15.
>
> Every entry below was resolved against PubMed with NCBI E-utilities (esearch/esummary); the
> citation text (authors, title, journal, year, volume, pages) is reproduced from the PubMed record
> itself, and each PMID link is checked by
> `python3 scripts/validate_refs.py colorectal-cancer/crc_references.md`.
> Entries carrying a "Model use" / "Trial" / "Drug" line are used numerically in
> `crc_mrgsolve_model.R` (parameters, calibration targets or scenario definitions).

---

## 1. Disease biology, epidemiology and the adenoma-carcinoma sequence

1. Sung H, Ferlay J, Siegel RL, et al. Global Cancer Statistics 2020: GLOBOCAN Estimates of Incidence and Mortality Worldwide for 36 Cancers in 185 Countries. *CA Cancer J Clin*. 2021;71(3):209-249. [PMID 33538338](https://pubmed.ncbi.nlm.nih.gov/33538338/)
   - Model use: incidence/mortality context for the virtual-population generator.
2. Siegel RL, Miller KD, Wagle NS, et al. Cancer statistics, 2023. *CA Cancer J Clin*. 2023;73(1):17-48. [PMID 36633525](https://pubmed.ncbi.nlm.nih.gov/36633525/)
3. Siegel RL, Wagle NS, Cercek A, et al. Colorectal cancer statistics, 2023. *CA Cancer J Clin*. 2023;73(3):233-254. [PMID 36856579](https://pubmed.ncbi.nlm.nih.gov/36856579/)
   - Model use: stage distribution and 5-year survival by stage used to anchor the untreated/adjuvant arms.
4. Dekker E, Tanis PJ, Vleugels JLA, et al. Colorectal cancer. *Lancet*. 2019;394(10207):1467-1480. [PMID 31631858](https://pubmed.ncbi.nlm.nih.gov/31631858/)
5. Keum N, Giovannucci E. Global burden of colorectal cancer: emerging trends, risk factors and prevention strategies. *Nat Rev Gastroenterol Hepatol*. 2019;16(12):713-732. [PMID 31455888](https://pubmed.ncbi.nlm.nih.gov/31455888/)
6. Fearon ER, Vogelstein B. A genetic model for colorectal tumorigenesis. *Cell*. 1990;61(5):759-67. [PMID 2188735](https://pubmed.ncbi.nlm.nih.gov/2188735/)
   - Model use: APC -> KRAS -> TP53 ordering behind the sequential-hit structure of the mechanistic map.
7. Vogelstein B, Fearon ER, Hamilton SR, et al. Genetic alterations during colorectal-tumor development. *N Engl J Med*. 1988;319(9):525-32. [PMID 2841597](https://pubmed.ncbi.nlm.nih.gov/2841597/)
8. Markowitz SD, Bertagnolli MM. Molecular origins of cancer: Molecular basis of colorectal cancer. *N Engl J Med*. 2009;361(25):2449-60. [PMID 20018966](https://pubmed.ncbi.nlm.nih.gov/20018966/)
9. Winawer SJ, Zauber AG, Ho MN, et al. Prevention of colorectal cancer by colonoscopic polypectomy. The National Polyp Study Workgroup. *N Engl J Med*. 1993;329(27):1977-81. [PMID 8247072](https://pubmed.ncbi.nlm.nih.gov/8247072/)
   - Model use: adenoma dwell time supporting the slow pre-malignant growth compartment.
10. Jones S, Chen WD, Parmigiani G, et al. Comparative lesion sequencing provides insights into tumor evolution. *Proc Natl Acad Sci U S A*. 2008;105(11):4283-8. [PMID 18337506](https://pubmed.ncbi.nlm.nih.gov/18337506/)
   - Model use: timing of driver acquisition and metastatic seeding in the natural-history module.
11. Guinney J, Dienstmann R, Wang X, et al. The consensus molecular subtypes of colorectal cancer. *Nat Med*. 2015;21(11):1350-6. [PMID 26457759](https://pubmed.ncbi.nlm.nih.gov/26457759/)
   - Model use: CMS1-CMS4 define the four virtual-patient subtypes (immune, canonical, metabolic, mesenchymal).
12. Ogino S, Chan AT, Fuchs CS, et al. Molecular pathological epidemiology of colorectal neoplasia: an emerging transdisciplinary and interdisciplinary field. *Gut*. 2011;60(3):397-411. [PMID 21036793](https://pubmed.ncbi.nlm.nih.gov/21036793/)

## 2. Driver pathways, molecular subtypes and predictive genotypes

13. Clevers H, Nusse R. Wnt/β-catenin signaling and disease. *Cell*. 2012;149(6):1192-205. [PMID 22682243](https://pubmed.ncbi.nlm.nih.gov/22682243/)
   - Model use: APC/beta-catenin/TCF module of the mechanistic map.
14. Cancer Genome Atlas Network. Comprehensive molecular characterization of human colon and rectal cancer. *Nature*. 2012;487(7407):330-7. [PMID 22810696](https://pubmed.ncbi.nlm.nih.gov/22810696/)
   - Model use: mutation frequencies (APC, KRAS, TP53, PIK3CA, SMAD4) used to sample virtual-patient genotypes.
15. Dow LE, O'Rourke KP, Simon J, et al. Apc Restoration Promotes Cellular Differentiation and Reestablishes Crypt Homeostasis in Colorectal Cancer. *Cell*. 2015;161(7):1539-1552. [PMID 26091037](https://pubmed.ncbi.nlm.nih.gov/26091037/)
   - Model use: reversibility of Wnt-driven proliferation supports the Wnt-output -> proliferation-rate link.
16. Simanshu DK, Nissley DV, McCormick F. RAS Proteins and Their Regulators in Human Disease. *Cell*. 2017;170(1):17-33. [PMID 28666118](https://pubmed.ncbi.nlm.nih.gov/28666118/)
17. Misale S, Yaeger R, Hobor S, et al. Emergence of KRAS mutations and acquired resistance to anti-EGFR therapy in colorectal cancer. *Nature*. 2012;486(7404):532-6. [PMID 22722830](https://pubmed.ncbi.nlm.nih.gov/22722830/)
   - Model use: exponential outgrowth of pre-existing KRAS-mutant clones under anti-EGFR pressure (resistant-clone ODE).
18. Diaz LA Jr, Williams RT, Wu J, et al. The molecular evolution of acquired resistance to targeted EGFR blockade in colorectal cancers. *Nature*. 2012;486(7404):537-40. [PMID 22722843](https://pubmed.ncbi.nlm.nih.gov/22722843/)
   - Model use: ctDNA-derived timing of acquired resistance, used to set the resistant-clone growth rate.
19. Amado RG, Wolf M, Peeters M, et al. Wild-type KRAS is required for panitumumab efficacy in patients with metastatic colorectal cancer. *J Clin Oncol*. 2008;26(10):1626-34. [PMID 18316791](https://pubmed.ncbi.nlm.nih.gov/18316791/)
   - Model use: KRAS wild-type restriction on anti-EGFR efficacy.
20. Karapetis CS, Khambata-Ford S, Jonker DJ, et al. K-ras mutations and benefit from cetuximab in advanced colorectal cancer. *N Engl J Med*. 2008;359(17):1757-65. [PMID 18946061](https://pubmed.ncbi.nlm.nih.gov/18946061/)
   - Model use: KRAS-mutant patients derive no cetuximab benefit; switches off the EGFR effect in the mutant virtual population.
21. Samuels Y, Wang Z, Bardelli A, et al. High frequency of mutations of the PIK3CA gene in human cancers. *Science*. 2004;304(5670):554. [PMID 15016963](https://pubmed.ncbi.nlm.nih.gov/15016963/)
22. Fruman DA, Chiu H, Hopkins BD, et al. The PI3K Pathway in Human Disease. *Cell*. 2017;170(4):605-635. [PMID 28802037](https://pubmed.ncbi.nlm.nih.gov/28802037/)
23. Freed-Pastor WA, Prives C. Mutant p53: one name, many proteins. *Genes Dev*. 2012;26(12):1268-86. [PMID 22713868](https://pubmed.ncbi.nlm.nih.gov/22713868/)
24. Markowitz S, Wang J, Myeroff L, et al. Inactivation of the type II TGF-beta receptor in colon cancer cells with microsatellite instability. *Science*. 1995;268(5215):1336-8. [PMID 7761852](https://pubmed.ncbi.nlm.nih.gov/7761852/)
   - Model use: TGF-beta pathway escape in MSI tumours (TGFBR2 frameshift).
25. Boland CR, Goel A. Microsatellite instability in colorectal cancer. *Gastroenterology*. 2010;138(6):2073-2087.e3. [PMID 20420947](https://pubmed.ncbi.nlm.nih.gov/20420947/)
   - Model use: MSI/dMMR prevalence and biology underlying the immunotherapy-sensitive subtype.
26. Davies H, Bignell GR, Cox C, et al. Mutations of the BRAF gene in human cancer. *Nature*. 2002;417(6892):949-54. [PMID 12068308](https://pubmed.ncbi.nlm.nih.gov/12068308/)
27. Prahallad A, Sun C, Huang S, et al. Unresponsiveness of colon cancer to BRAF(V600E) inhibition through feedback activation of EGFR. *Nature*. 2012;483(7387):100-3. [PMID 22281684](https://pubmed.ncbi.nlm.nih.gov/22281684/)
   - Model use: EGFR feedback reactivation after BRAF inhibition; basis of the encorafenib+cetuximab combination term.
28. Sartore-Bianchi A, Trusolino L, Martino C, et al. Dual-targeted therapy with trastuzumab and lapatinib in treatment-refractory, KRAS codon 12/13 wild-type, HER2-positive metastatic colorectal cancer (HERACLES): a proof-of-concept, multicentre, open-label, phase 2 trial. *Lancet Oncol*. 2016;17(6):738-746. [PMID 27108243](https://pubmed.ncbi.nlm.nih.gov/27108243/)
   - Model use: HER2-amplified subgroup and HER2-directed efficacy.
29. Tejpar S, Stintzing S, Ciardiello F, et al. Prognostic and Predictive Relevance of Primary Tumor Location in Patients With RAS Wild-Type Metastatic Colorectal Cancer: Retrospective Analyses of the CRYSTAL and FIRE-3 Trials. *JAMA Oncol*. 2017;3(2):194-201. [PMID 27722750](https://pubmed.ncbi.nlm.nih.gov/27722750/)
   - Model use: left- vs right-sided efficacy modifier on the anti-EGFR effect.
30. Arnold D, Lueza B, Douillard JY, et al. Prognostic and predictive value of primary tumour side in patients with RAS wild-type metastatic colorectal cancer treated with chemotherapy and EGFR directed antibodies in six randomized trials. *Ann Oncol*. 2017;28(8):1713-1729. [PMID 28407110](https://pubmed.ncbi.nlm.nih.gov/28407110/)
   - Model use: pooled sidedness effect sizes applied to the EGFR/VEGF arm comparison.

## 3. Angiogenesis and VEGF biology

31. Ferrara N, Gerber HP, LeCouter J. The biology of VEGF and its receptors. *Nat Med*. 2003;9(6):669-76. [PMID 12778165](https://pubmed.ncbi.nlm.nih.gov/12778165/)
   - Model use: VEGF-A/VEGFR2 binding and signalling structure of the angiogenesis module.
32. Carmeliet P, Jain RK. Molecular mechanisms and clinical applications of angiogenesis. *Nature*. 2011;473(7347):298-307. [PMID 21593862](https://pubmed.ncbi.nlm.nih.gov/21593862/)
33. Jain RK. Normalizing tumor vasculature with anti-angiogenic therapy: a new paradigm for combination therapy. *Nat Med*. 2001;7(9):987-9. [PMID 11533692](https://pubmed.ncbi.nlm.nih.gov/11533692/)
   - Model use: vascular normalisation window that modulates chemotherapy delivery after bevacizumab.
34. Hanahan D, Folkman J. Patterns and emerging mechanisms of the angiogenic switch during tumorigenesis. *Cell*. 1996;86(3):353-64. [PMID 8756718](https://pubmed.ncbi.nlm.nih.gov/8756718/)
35. Bergers G, Hanahan D. Modes of resistance to anti-angiogenic therapy. *Nat Rev Cancer*. 2008;8(8):592-603. [PMID 18650835](https://pubmed.ncbi.nlm.nih.gov/18650835/)
   - Model use: escape pathways driving loss of anti-VEGF effect over time.
36. Willett CG, Boucher Y, di Tomaso E, et al. Direct evidence that the VEGF-specific antibody bevacizumab has antivascular effects in human rectal cancer. *Nat Med*. 2004;10(2):145-7. [PMID 14745444](https://pubmed.ncbi.nlm.nih.gov/14745444/)
   - Model use: human in vivo evidence for bevacizumab-induced perfusion and interstitial-pressure change.
37. Ferrara N, Hillan KJ, Gerber HP, et al. Discovery and development of bevacizumab, an anti-VEGF antibody for treating cancer. *Nat Rev Drug Discov*. 2004;3(5):391-400. [PMID 15136787](https://pubmed.ncbi.nlm.nih.gov/15136787/)
   - Model use: bevacizumab target-binding parameters and development history.
38. Van Cutsem E, Tabernero J, Lakomy R, et al. Addition of aflibercept to fluorouracil, leucovorin, and irinotecan improves survival in a phase III randomized trial in patients with metastatic colorectal cancer previously treated with an oxaliplatin-based regimen. *J Clin Oncol*. 2012;30(28):3499-506. [PMID 22949147](https://pubmed.ncbi.nlm.nih.gov/22949147/)
39. Tabernero J, Yoshino T, Cohn AL, et al. Ramucirumab versus placebo in combination with second-line FOLFIRI in patients with metastatic colorectal carcinoma that progressed during or after first-line therapy with bevacizumab, oxaliplatin, and a fluoropyrimidine (RAISE): a randomised, double-blind, multicentre, phase 3 study. *Lancet Oncol*. 2015;16(5):499-508. [PMID 25877855](https://pubmed.ncbi.nlm.nih.gov/25877855/)

## 4. Tumour immunology in colorectal cancer

40. Galon J, Costes A, Sanchez-Cabo F, et al. Type, density, and location of immune cells within human colorectal tumors predict clinical outcome. *Science*. 2006;313(5795):1960-4. [PMID 17008531](https://pubmed.ncbi.nlm.nih.gov/17008531/)
   - Model use: Immunoscore-type CD3/CD8 density as the effector-infiltration state variable.
41. Pagès F, Berger A, Camus M, et al. Effector memory T cells, early metastasis, and survival in colorectal cancer. *N Engl J Med*. 2005;353(25):2654-66. [PMID 16371631](https://pubmed.ncbi.nlm.nih.gov/16371631/)
42. Pagès F, Mlecnik B, Marliot F, et al. International validation of the consensus Immunoscore for the classification of colon cancer: a prognostic and accuracy study. *Lancet*. 2018;391(10135):2128-2139. [PMID 29754777](https://pubmed.ncbi.nlm.nih.gov/29754777/)
   - Model use: validated Immunoscore risk strata mapped onto the immune-infiltration covariate.
43. Tosolini M, Kirilovsky A, Mlecnik B, et al. Clinical impact of different classes of infiltrating T cytotoxic and helper cells (Th1, th2, treg, th17) in patients with colorectal cancer. *Cancer Res*. 2011;71(4):1263-71. [PMID 21303976](https://pubmed.ncbi.nlm.nih.gov/21303976/)
44. Llosa NJ, Cruise M, Tam A, et al. The vigorous immune microenvironment of microsatellite instable colon cancer is balanced by multiple counter-inhibitory checkpoints. *Cancer Discov*. 2015;5(1):43-51. [PMID 25358689](https://pubmed.ncbi.nlm.nih.gov/25358689/)
   - Model use: counter-inhibitory checkpoint load in MSI tumours (PD-1/PD-L1/LAG-3 term).
45. Le DT, Uram JN, Wang H, et al. PD-1 Blockade in Tumors with Mismatch-Repair Deficiency. *N Engl J Med*. 2015;372(26):2509-20. [PMID 26028255](https://pubmed.ncbi.nlm.nih.gov/26028255/)
   - Model use: dMMR vs pMMR response dichotomy used to calibrate the checkpoint-blockade effect.
46. Le DT, Durham JN, Smith KN, et al. Mismatch repair deficiency predicts response of solid tumors to PD-1 blockade. *Science*. 2017;357(6349):409-413. [PMID 28596308](https://pubmed.ncbi.nlm.nih.gov/28596308/)
   - Model use: tissue-agnostic dMMR response rate and durability.
47. Schumacher TN, Schreiber RD. Neoantigens in cancer immunotherapy. *Science*. 2015;348(6230):69-74. [PMID 25838375](https://pubmed.ncbi.nlm.nih.gov/25838375/)
   - Model use: neoantigen load scaling of T-cell priming in the MSI-H virtual population.
48. Pardoll DM. The blockade of immune checkpoints in cancer immunotherapy. *Nat Rev Cancer*. 2012;12(4):252-64. [PMID 22437870](https://pubmed.ncbi.nlm.nih.gov/22437870/)

## 5. Biomarkers: CEA kinetics, ctDNA and radiological response

49. Locker GY, Hamilton S, Harris J, et al. ASCO 2006 update of recommendations for the use of tumor markers in gastrointestinal cancer. *J Clin Oncol*. 2006;24(33):5313-27. [PMID 17060676](https://pubmed.ncbi.nlm.nih.gov/17060676/)
   - Model use: CEA monitoring intervals and clinically meaningful change.
50. Duffy MJ. Carcinoembryonic antigen as a marker for colorectal cancer: is it clinically useful? *Clin Chem*. 2001;47(4):624-30. [PMID 11274010](https://pubmed.ncbi.nlm.nih.gov/11274010/)
   - Model use: CEA production rate and elimination half-life for the CEA compartment.
51. Diehl F, Schmidt K, Choti MA, et al. Circulating mutant DNA to assess tumor dynamics. *Nat Med*. 2008;14(9):985-90. [PMID 18670422](https://pubmed.ncbi.nlm.nih.gov/18670422/)
   - Model use: ctDNA half-life of roughly two hours; sets the ctDNA elimination rate constant.
52. Bettegowda C, Sausen M, Leary RJ, et al. Detection of circulating tumor DNA in early- and late-stage human malignancies. *Sci Transl Med*. 2014;6(224):224ra24. [PMID 24553385](https://pubmed.ncbi.nlm.nih.gov/24553385/)
   - Model use: ctDNA detection frequency by stage; scales the tumour-burden-to-ctDNA transfer term.
53. Tie J, Wang Y, Tomasetti C, et al. Circulating tumor DNA analysis detects minimal residual disease and predicts recurrence in patients with stage II colon cancer. *Sci Transl Med*. 2016;8(346):346ra92. [PMID 27384348](https://pubmed.ncbi.nlm.nih.gov/27384348/)
   - Model use: post-operative ctDNA as minimal-residual-disease readout in the adjuvant scenario.
54. Tie J, Cohen JD, Lahouel K, et al. Circulating Tumor DNA Analysis Guiding Adjuvant Therapy in Stage II Colon Cancer. *N Engl J Med*. 2022;386(24):2261-2272. [PMID 35657320](https://pubmed.ncbi.nlm.nih.gov/35657320/)
   - Model use: DYNAMIC ctDNA-guided adjuvant strategy; calibration target for the ctDNA-guided scenario.
55. Reinert T, Henriksen TV, Christensen E, et al. Analysis of Plasma Cell-Free DNA by Ultradeep Sequencing in Patients With Stages I to III Colorectal Cancer. *JAMA Oncol*. 2019;5(8):1124-1131. [PMID 31070691](https://pubmed.ncbi.nlm.nih.gov/31070691/)
56. Eisenhauer EA, Therasse P, Bogaerts J, et al. New response evaluation criteria in solid tumours: revised RECIST guideline (version 1.1). *Eur J Cancer*. 2009;45(2):228-47. [PMID 19097774](https://pubmed.ncbi.nlm.nih.gov/19097774/)
   - Model use: RECIST 1.1 thresholds (-30 % PR, +20 % PD) applied to the simulated sum of diameters.
57. Piessevaux H, Buyse M, Schlichting M, et al. Use of early tumor shrinkage to predict long-term outcome in metastatic colorectal cancer treated with cetuximab. *J Clin Oncol*. 2013;31(30):3764-75. [PMID 24043732](https://pubmed.ncbi.nlm.nih.gov/24043732/)
   - Model use: early tumour shrinkage at week 6-8 as an efficacy surrogate.
58. Cremolini C, Loupakis F, Antoniotti C, et al. Early tumor shrinkage and depth of response predict long-term outcome in metastatic colorectal cancer patients treated with first-line chemotherapy plus bevacizumab: results from phase III TRIBE trial by the Gruppo Oncologico del Nord Ovest. *Ann Oncol*. 2015;26(6):1188-1194. [PMID 25712456](https://pubmed.ncbi.nlm.nih.gov/25712456/)
   - Model use: depth-of-response definition and its link to post-progression survival.
59. Heinemann V, Stintzing S, Modest DP, et al. Early tumour shrinkage (ETS) and depth of response (DpR) in the treatment of patients with metastatic colorectal cancer (mCRC). *Eur J Cancer*. 2015;51(14):1927-36. [PMID 26188850](https://pubmed.ncbi.nlm.nih.gov/26188850/)
60. Stintzing S, Modest DP, Rossius L, et al. FOLFIRI plus cetuximab versus FOLFIRI plus bevacizumab for metastatic colorectal cancer (FIRE-3): a post-hoc analysis of tumour dynamics in the final RAS wild-type subgroup of this randomised open-label phase 3 trial. *Lancet Oncol*. 2016;17(10):1426-1434. [PMID 27575024](https://pubmed.ncbi.nlm.nih.gov/27575024/)

## 6. Clinical pharmacokinetics of the modelled drugs

61. Diasio RB, Harris BE. Clinical pharmacology of 5-fluorouracil. *Clin Pharmacokinet*. 1989;16(4):215-37. [PMID 2656050](https://pubmed.ncbi.nlm.nih.gov/2656050/)
   - Drug: 5-fluorouracil. Model use: non-linear saturable elimination and short terminal half-life.
62. Gamelin E, Delva R, Jacob J, et al. Individual fluorouracil dose adjustment based on pharmacokinetic follow-up compared with conventional dosage: results of a multicenter randomized trial of patients with metastatic colorectal cancer. *J Clin Oncol*. 2008;26(13):2099-105. [PMID 18445839](https://pubmed.ncbi.nlm.nih.gov/18445839/)
   - Drug: 5-fluorouracil. Model use: AUC target window of 20-30 mg.h/L for the TDM-guided dosing scenario.
63. Kaldate RR, Haregewoin A, Grier CE, et al. Modeling the 5-fluorouracil area under the curve versus dose relationship to develop a pharmacokinetic dosing algorithm for colorectal cancer patients receiving FOLFOX6. *Oncologist*. 2012;17(3):296-302. [PMID 22382460](https://pubmed.ncbi.nlm.nih.gov/22382460/)
   - Drug: 5-fluorouracil. Model use: AUC-versus-dose relationship for FOLFOX6 infusional dosing.
64. Beumer JH, Chu E, Allegra C, et al. Therapeutic Drug Monitoring in Oncology: International Association of Therapeutic Drug Monitoring and Clinical Toxicology Recommendations for 5-Fluorouracil Therapy. *Clin Pharmacol Ther*. 2019;105(3):598-613. [PMID 29923599](https://pubmed.ncbi.nlm.nih.gov/29923599/)
   - Drug: 5-fluorouracil. Model use: therapeutic-drug-monitoring targets and sampling scheme.
65. Amstutz U, Henricks LM, Offer SM, et al. Clinical Pharmacogenetics Implementation Consortium (CPIC) Guideline for Dihydropyrimidine Dehydrogenase Genotype and Fluoropyrimidine Dosing: 2017 Update. *Clin Pharmacol Ther*. 2018;103(2):210-216. [PMID 29152729](https://pubmed.ncbi.nlm.nih.gov/29152729/)
   - Drug: 5-fluorouracil / capecitabine. Model use: DPYD genotype-based clearance reduction in the virtual population.
66. Meulendijks D, Henricks LM, Sonke GS, et al. Clinical relevance of DPYD variants c.1679T>G, c.1236G>A/HapB3, and c.1601G>A as predictors of severe fluoropyrimidine-associated toxicity: a systematic review and meta-analysis of individual patient data. *Lancet Oncol*. 2015;16(16):1639-50. [PMID 26603945](https://pubmed.ncbi.nlm.nih.gov/26603945/)
   - Drug: 5-fluorouracil. Model use: effect sizes for the four DPYD risk variants on toxicity.
67. Henricks LM, Lunenburg CATC, de Man FM, et al. DPYD genotype-guided dose individualisation of fluoropyrimidine therapy in patients with cancer: a prospective safety analysis. *Lancet Oncol*. 2018;19(11):1459-1467. [PMID 30348537](https://pubmed.ncbi.nlm.nih.gov/30348537/)
   - Drug: 5-fluorouracil / capecitabine. Model use: prospective genotype-guided dose reductions (50 % / 25 %).
68. Reigner B, Blesch K, Weidekamm E. Clinical pharmacokinetics of capecitabine. *Clin Pharmacokinet*. 2001;40(2):85-104. [PMID 11286326](https://pubmed.ncbi.nlm.nih.gov/11286326/)
   - Drug: capecitabine. Model use: three-step activation cascade and oral absorption parameters.
69. Miwa M, Ura M, Nishida M, et al. Design of a novel oral fluoropyrimidine carbamate, capecitabine, which generates 5-fluorouracil selectively in tumours by enzymes concentrated in human liver and cancer tissue. *Eur J Cancer*. 1998;34(8):1274-81. [PMID 9849491](https://pubmed.ncbi.nlm.nih.gov/9849491/)
   - Drug: capecitabine. Model use: thymidine-phosphorylase-dependent tumour-selective 5-FU generation.
70. Gieschke R, Burger HU, Reigner B, et al. Population pharmacokinetics and concentration-effect relationships of capecitabine metabolites in colorectal cancer patients. *Br J Clin Pharmacol*. 2003;55(3):252-63. [PMID 12630975](https://pubmed.ncbi.nlm.nih.gov/12630975/)
   - Drug: capecitabine. Model use: population PK of capecitabine metabolites in colorectal cancer patients.
71. Graham MA, Lockwood GF, Greenslade D, et al. Clinical pharmacokinetics of oxaliplatin: a critical review. *Clin Cancer Res*. 2000;6(4):1205-18. [PMID 10778943](https://pubmed.ncbi.nlm.nih.gov/10778943/)
   - Drug: oxaliplatin. Model use: ultrafilterable platinum PK, three-compartment disposition and long terminal half-life.
72. Pendyala L, Creaven PJ. In vitro cytotoxicity, protein binding, red blood cell partitioning, and biotransformation of oxaliplatin. *Cancer Res*. 1993;53(24):5970-6. [PMID 8261411](https://pubmed.ncbi.nlm.nih.gov/8261411/)
   - Drug: oxaliplatin. Model use: plasma protein binding and red-cell partitioning of platinum species.
73. Nikanjam M, Stewart CF, Takimoto CH, et al. Population pharmacokinetic analysis of oxaliplatin in adults and children identifies important covariates for dosing. *Cancer Chemother Pharmacol*. 2015;75(3):495-503. [PMID 25557868](https://pubmed.ncbi.nlm.nih.gov/25557868/)
   - Drug: oxaliplatin. Model use: population clearance and covariates for the platinum compartment.
74. Mathijssen RH, van Alphen RJ, Verweij J, et al. Clinical pharmacokinetics and metabolism of irinotecan (CPT-11). *Clin Cancer Res*. 2001;7(8):2182-94. [PMID 11489791](https://pubmed.ncbi.nlm.nih.gov/11489791/)
   - Drug: irinotecan. Model use: CPT-11 to SN-38 conversion, biliary excretion and SN-38G hydrolysis.
75. Xie R, Mathijssen RH, Sparreboom A, et al. Clinical pharmacokinetics of irinotecan and its metabolites: a population analysis. *J Clin Oncol*. 2002;20(15):3293-301. [PMID 12149304](https://pubmed.ncbi.nlm.nih.gov/12149304/)
   - Drug: irinotecan. Model use: population PK structure for irinotecan, SN-38 and SN-38G.
76. Rivory LP, Bowles MR, Robert J, et al. Conversion of irinotecan (CPT-11) to its active metabolite, 7-ethyl-10-hydroxycamptothecin (SN-38), by human liver carboxylesterase. *Biochem Pharmacol*. 1996;52(7):1103-11. [PMID 8831730](https://pubmed.ncbi.nlm.nih.gov/8831730/)
   - Drug: irinotecan. Model use: carboxylesterase-mediated activation rate.
77. Lu JF, Bruno R, Eppler S, et al. Clinical pharmacokinetics of bevacizumab in patients with solid tumors. *Cancer Chemother Pharmacol*. 2008;62(5):779-86. [PMID 18205003](https://pubmed.ncbi.nlm.nih.gov/18205003/)
   - Drug: bevacizumab. Model use: linear two-compartment PK, clearance and half-life of about 20 days.
78. Han K, Peyret T, Marchand M, et al. Population pharmacokinetics of bevacizumab in cancer patients with external validation. *Cancer Chemother Pharmacol*. 2016;78(2):341-51. [PMID 27329360](https://pubmed.ncbi.nlm.nih.gov/27329360/)
   - Drug: bevacizumab. Model use: population PK parameters with external validation; weight and albumin covariates.
79. Tan AR, Moore DF, Hidalgo M, et al. Pharmacokinetics of cetuximab after administration of escalating single dosing and weekly fixed dosing in patients with solid tumors. *Clin Cancer Res*. 2006;12(21):6517-22. [PMID 17065274](https://pubmed.ncbi.nlm.nih.gov/17065274/)
   - Drug: cetuximab. Model use: non-linear target-mediated disposition and saturation above 200-400 mg/m2.
80. Azzopardi N, Lecomte T, Ternant D, et al. Cetuximab pharmacokinetics influences progression-free survival of metastatic colorectal cancer patients. *Clin Cancer Res*. 2011;17(19):6329-37. [PMID 21953502](https://pubmed.ncbi.nlm.nih.gov/21953502/)
   - Drug: cetuximab. Model use: exposure-PFS relationship used for the cetuximab PK/PD link.
81. Ma P, Yang BB, Wang YM, et al. Population pharmacokinetic analysis of panitumumab in patients with advanced solid tumors. *J Clin Pharmacol*. 2009;49(10):1142-56. [PMID 19723673](https://pubmed.ncbi.nlm.nih.gov/19723673/)
   - Drug: panitumumab. Model use: population PK with target-mediated elimination.
82. Ahamadi M, Freshwater T, Prohn M, et al. Model-Based Characterization of the Pharmacokinetics of Pembrolizumab: A Humanized Anti-PD-1 Monoclonal Antibody in Advanced Solid Tumors. *CPT Pharmacometrics Syst Pharmacol*. 2017;6(1):49-57. [PMID 27863186](https://pubmed.ncbi.nlm.nih.gov/27863186/)
   - Drug: pembrolizumab. Model use: two-compartment PK, clearance about 0.2 L/day, half-life about 22 days.
83. Elassaiss-Schaap J, Rossenu S, Lindauer A, et al. Using Model-Based "Learn and Confirm" to Reveal the Pharmacokinetics-Pharmacodynamics Relationship of Pembrolizumab in the KEYNOTE-001 Trial. *CPT Pharmacometrics Syst Pharmacol*. 2017;6(1):21-28. [PMID 27863143](https://pubmed.ncbi.nlm.nih.gov/27863143/)
   - Drug: pembrolizumab. Model use: exposure-response flatness supporting fixed dosing in the simulation.
84. Mross K, Frost A, Steinbild S, et al. A phase I dose-escalation study of regorafenib (BAY 73-4506), an inhibitor of oncogenic, angiogenic, and stromal kinases, in patients with advanced solid tumors. *Clin Cancer Res*. 2012;18(9):2658-67. [PMID 22421192](https://pubmed.ncbi.nlm.nih.gov/22421192/)
   - Drug: regorafenib. Model use: oral PK with enterohepatic recirculation and active M-2/M-5 metabolites.
85. Keunecke A, Hoefman S, Drenth HJ, et al. Population pharmacokinetics of regorafenib in solid tumours: Exposure in clinical practice considering enterohepatic circulation and food intake. *Br J Clin Pharmacol*. 2020;86(12):2362-2376. [PMID 32358822](https://pubmed.ncbi.nlm.nih.gov/32358822/)
   - Drug: regorafenib. Model use: population PK in routine practice including food effect.
86. Cleary JM, Rosen LS, Yoshida K, et al. A phase 1 study of the pharmacokinetics of nucleoside analog trifluridine and thymidine phosphorylase inhibitor tipiracil (components of TAS-102) vs trifluridine alone. *Invest New Drugs*. 2017;35(2):189-197. [PMID 28111727](https://pubmed.ncbi.nlm.nih.gov/28111727/)
   - Drug: trifluridine/tipiracil. Model use: tipiracil-dependent increase in trifluridine exposure.

## 7. Pharmacodynamics and mechanism of action

87. Longley DB, Harkin DP, Johnston PG. 5-fluorouracil: mechanisms of action and clinical strategies. *Nat Rev Cancer*. 2003;3(5):330-8. [PMID 12724731](https://pubmed.ncbi.nlm.nih.gov/12724731/)
   - Drug: 5-fluorouracil. Mechanism: thymidylate synthase inhibition plus RNA/DNA incorporation.
88. Peters GJ, van der Wilt CL, van Groeningen CJ, et al. Thymidylate synthase inhibition after administration of fluorouracil with or without leucovorin in colon cancer patients: implications for treatment with fluorouracil. *J Clin Oncol*. 1994;12(10):2035-42. [PMID 7931471](https://pubmed.ncbi.nlm.nih.gov/7931471/)
   - Drug: 5-fluorouracil. Mechanism: in-patient measurement of thymidylate synthase inhibition with and without leucovorin.
89. Pommier Y. Topoisomerase I inhibitors: camptothecins and beyond. *Nat Rev Cancer*. 2006;6(10):789-802. [PMID 16990856](https://pubmed.ncbi.nlm.nih.gov/16990856/)
   - Drug: irinotecan/SN-38. Mechanism: topoisomerase I cleavable-complex stabilisation.
90. Hsiang YH, Hertzberg R, Hecht S, et al. Camptothecin induces protein-linked DNA breaks via mammalian DNA topoisomerase I. *J Biol Chem*. 1985;260(27):14873-8. [PMID 2997227](https://pubmed.ncbi.nlm.nih.gov/2997227/)
   - Drug: irinotecan/SN-38. Mechanism: replication-fork collision generating double-strand breaks.
91. Raymond E, Faivre S, Woynarowski JM, et al. Oxaliplatin: mechanism of action and antineoplastic activity. *Semin Oncol*. 1998;25(2 Suppl 5):4-12. [PMID 9609103](https://pubmed.ncbi.nlm.nih.gov/9609103/)
   - Drug: oxaliplatin. Mechanism: DACH-platinum adduct formation and antineoplastic spectrum.
92. Chaney SG, Campbell SL, Bassett E, et al. Recognition and processing of cisplatin- and oxaliplatin-DNA adducts. *Crit Rev Oncol Hematol*. 2005;53(1):3-11. [PMID 15607931](https://pubmed.ncbi.nlm.nih.gov/15607931/)
   - Drug: oxaliplatin. Mechanism: nucleotide-excision-repair handling of platinum-DNA adducts.
93. Woynarowski JM, Chapman WG, Napier C, et al. Sequence- and region-specificity of oxaliplatin adducts in naked and cellular DNA. *Mol Pharmacol*. 1998;54(5):770-7. [PMID 9804612](https://pubmed.ncbi.nlm.nih.gov/9804612/)
   - Drug: oxaliplatin. Mechanism: sequence specificity and persistence of Pt-DNA adducts.
94. Martinez-Balibrea E, Martínez-Cardús A, Ginés A, et al. Tumor-Related Molecular Mechanisms of Oxaliplatin Resistance. *Mol Cancer Ther*. 2015;14(8):1767-76. [PMID 26184483](https://pubmed.ncbi.nlm.nih.gov/26184483/)
   - Drug: oxaliplatin. Mechanism: resistance routes feeding the adduct-repair and efflux terms.
95. Ciardiello F, Tortora G. EGFR antagonists in cancer treatment. *N Engl J Med*. 2008;358(11):1160-74. [PMID 18337605](https://pubmed.ncbi.nlm.nih.gov/18337605/)
   - Drug: cetuximab/panitumumab. Mechanism: EGFR blockade and downstream MAPK/PI3K output.
96. Normanno N, Tejpar S, Morgillo F, et al. Implications for KRAS status and EGFR-targeted therapies in metastatic CRC. *Nat Rev Clin Oncol*. 2009;6(9):519-27. [PMID 19636327](https://pubmed.ncbi.nlm.nih.gov/19636327/)
   - Drug: cetuximab/panitumumab. Mechanism: RAS-mutant uncoupling of EGFR blockade from downstream signalling.
97. Emura T, Suzuki N, Yamaguchi M, et al. A novel combination antimetabolite, TAS-102, exhibits antitumor activity in FU-resistant human cancer cells through a mechanism involving FTD incorporation in DNA. *Int J Oncol*. 2004;25(3):571-8. [PMID 15289858](https://pubmed.ncbi.nlm.nih.gov/15289858/)
   - Drug: trifluridine/tipiracil. Mechanism: FTD incorporation into DNA, active in fluoropyrimidine-resistant cells.
98. Wilhelm SM, Dumas J, Adnane L, et al. Regorafenib (BAY 73-4506): a new oral multikinase inhibitor of angiogenic, stromal and oncogenic receptor tyrosine kinases with potent preclinical antitumor activity. *Int J Cancer*. 2011;129(1):245-55. [PMID 21170960](https://pubmed.ncbi.nlm.nih.gov/21170960/)
   - Drug: regorafenib. Mechanism: multikinase inhibition of VEGFR1-3, TIE2, PDGFR-beta, FGFR, KIT, RET and BRAF.

## 8. Toxicity: myelosuppression, neuropathy and diarrhoea

99. Friberg LE, Henningsson A, Maas H, et al. Model of chemotherapy-induced myelosuppression with parameter consistency across drugs. *J Clin Oncol*. 2002;20(24):4713-21. [PMID 12488418](https://pubmed.ncbi.nlm.nih.gov/12488418/)
   - Model use: the five-compartment semi-mechanistic myelosuppression model (MTT, gamma, slope) used for the ANC/platelet ODEs.
100. Friberg LE, Karlsson MO. Mechanistic models for myelosuppression. *Invest New Drugs*. 2003;21(2):183-94. [PMID 12889739](https://pubmed.ncbi.nlm.nih.gov/12889739/)
   - Model use: parameter ranges and transit-compartment rationale for the myelosuppression submodel.
101. Grothey A. Clinical management of oxaliplatin-associated neurotoxicity. *Clin Colorectal Cancer*. 2005;5 Suppl 1:S38-46. [PMID 15871765](https://pubmed.ncbi.nlm.nih.gov/15871765/)
   - Model use: acute versus cumulative oxaliplatin neuropathy and stop-and-go scheduling.
102. Pasetto LM, D'Andrea MR, Rossi E, et al. Oxaliplatin-related neurotoxicity: how and why? *Crit Rev Oncol Hematol*. 2006;59(2):159-68. [PMID 16806962](https://pubmed.ncbi.nlm.nih.gov/16806962/)
   - Model use: cumulative-dose dependence of grade 3 neuropathy in the neurotoxicity compartment.
103. Park SB, Lin CS, Krishnan AV, et al. Oxaliplatin-induced neurotoxicity: changes in axonal excitability precede development of neuropathy. *Brain*. 2009;132(Pt 10):2712-23. [PMID 19745023](https://pubmed.ncbi.nlm.nih.gov/19745023/)
   - Model use: axonal excitability changes preceding clinical neuropathy; supports a latent-damage state variable.
104. Innocenti F, Undevia SD, Iyer L, et al. Genetic variants in the UDP-glucuronosyltransferase 1A1 gene predict the risk of severe neutropenia of irinotecan. *J Clin Oncol*. 2004;22(8):1382-8. [PMID 15007088](https://pubmed.ncbi.nlm.nih.gov/15007088/)
   - Model use: UGT1A1*28 homozygotes have markedly higher grade 4 neutropenia risk; genotype covariate on SN-38 clearance.
105. Iyer L, King CD, Whitington PF, et al. Genetic predisposition to the metabolism of irinotecan (CPT-11). Role of uridine diphosphate glucuronosyltransferase isoform 1A1 in the glucuronidation of its active metabolite (SN-38) in human liver microsomes. *J Clin Invest*. 1998;101(4):847-54. [PMID 9466980](https://pubmed.ncbi.nlm.nih.gov/9466980/)
   - Model use: UGT1A1-dependent SN-38 glucuronidation rate.
106. Hoskins JM, Goldberg RM, Qu P, et al. UGT1A1*28 genotype and irinotecan-induced neutropenia: dose matters. *J Natl Cancer Inst*. 2007;99(17):1290-5. [PMID 17728214](https://pubmed.ncbi.nlm.nih.gov/17728214/)
   - Model use: dose dependence of the UGT1A1*28 neutropenia effect.
107. Takasuna K, Hagiwara T, Hirohashi M, et al. Involvement of beta-glucuronidase in intestinal microflora in the intestinal toxicity of the antitumor camptothecin derivative irinotecan hydrochloride (CPT-11) in rats. *Cancer Res*. 1996;56(16):3752-7. [PMID 8706020](https://pubmed.ncbi.nlm.nih.gov/8706020/)
   - Model use: beta-glucuronidase-mediated intestinal SN-38 regeneration driving late diarrhoea.
108. Stein A, Voigt W, Jordan K. Chemotherapy-induced diarrhea: pathophysiology, frequency and guideline-based management. *Ther Adv Med Oncol*. 2010;2(1):51-63. [PMID 21789126](https://pubmed.ncbi.nlm.nih.gov/21789126/)
   - Model use: incidence and grading of chemotherapy-induced diarrhoea for the toxicity endpoint.
109. Etienne-Grimaldi MC, Boyer JC, Thomas F, et al. UGT1A1 genotype and irinotecan therapy: general review and implementation in routine practice. *Fundam Clin Pharmacol*. 2015;29(3):219-37. [PMID 25817555](https://pubmed.ncbi.nlm.nih.gov/25817555/)
   - Model use: UGT1A1 genotype frequencies and dosing implications in routine practice.
110. Ranpura V, Hapani S, Wu S. Treatment-related mortality with bevacizumab in cancer patients: a meta-analysis. *JAMA*. 2011;305(5):487-94. [PMID 21285426](https://pubmed.ncbi.nlm.nih.gov/21285426/)
   - Model use: bevacizumab-associated fatal-adverse-event rate in the safety scenario.

## 9. Key clinical trials (calibration anchors)

111. André T, Boni C, Mounedji-Boudiaf L, et al. Oxaliplatin, fluorouracil, and leucovorin as adjuvant treatment for colon cancer. *N Engl J Med*. 2004;350(23):2343-51. [PMID 15175436](https://pubmed.ncbi.nlm.nih.gov/15175436/)
   - Trial: MOSAIC. Model use: adjuvant FOLFOX4 versus 5-FU/LV, 3-year disease-free survival; primary adjuvant calibration target.
112. André T, Boni C, Navarro M, et al. Improved overall survival with oxaliplatin, fluorouracil, and leucovorin as adjuvant treatment in stage II or III colon cancer in the MOSAIC trial. *J Clin Oncol*. 2009;27(19):3109-16. [PMID 19451431](https://pubmed.ncbi.nlm.nih.gov/19451431/)
   - Trial: MOSAIC (6-year update). Model use: overall-survival benefit in stage III.
113. André T, de Gramont A, Vernerey D, et al. Adjuvant Fluorouracil, Leucovorin, and Oxaliplatin in Stage II to III Colon Cancer: Updated 10-Year Survival and Outcomes According to BRAF Mutation and Mismatch Repair Status of the MOSAIC Study. *J Clin Oncol*. 2015;33(35):4176-87. [PMID 26527776](https://pubmed.ncbi.nlm.nih.gov/26527776/)
   - Trial: MOSAIC (10-year update). Model use: long-term survival and BRAF/MMR subgroup effects.
114. Grothey A, Sobrero AF, Shields AF, et al. Duration of Adjuvant Chemotherapy for Stage III Colon Cancer. *N Engl J Med*. 2018;378(13):1177-1188. [PMID 29590544](https://pubmed.ncbi.nlm.nih.gov/29590544/)
   - Trial: IDEA collaboration. Model use: 3 versus 6 months of adjuvant doublet; duration-response calibration.
115. André T, Meyerhardt J, Iveson T, et al. Effect of duration of adjuvant chemotherapy for patients with stage III colon cancer (IDEA collaboration): final results from a prospective, pooled analysis of six randomised, phase 3 trials. *Lancet Oncol*. 2020;21(12):1620-1629. [PMID 33271092](https://pubmed.ncbi.nlm.nih.gov/33271092/)
   - Trial: IDEA collaboration (final). Model use: final DFS/OS by regimen and risk group.
116. de Gramont A, Figer A, Seymour M, et al. Leucovorin and fluorouracil with or without oxaliplatin as first-line treatment in advanced colorectal cancer. *J Clin Oncol*. 2000;18(16):2938-47. [PMID 10944126](https://pubmed.ncbi.nlm.nih.gov/10944126/)
   - Trial: de Gramont. Model use: FOLFOX versus LV5FU2 first line; response rate and PFS anchor.
117. Douillard JY, Cunningham D, Roth AD, et al. Irinotecan combined with fluorouracil compared with fluorouracil alone as first-line treatment for metastatic colorectal cancer: a multicentre randomised trial. *Lancet*. 2000;355(9209):1041-7. [PMID 10744089](https://pubmed.ncbi.nlm.nih.gov/10744089/)
   - Trial: Douillard. Model use: irinotecan plus 5-FU/LV first line; FOLFIRI efficacy anchor.
118. Saltz LB, Cox JV, Blanke C, et al. Irinotecan plus fluorouracil and leucovorin for metastatic colorectal cancer. Irinotecan Study Group. *N Engl J Med*. 2000;343(13):905-14. [PMID 11006366](https://pubmed.ncbi.nlm.nih.gov/11006366/)
   - Trial: Saltz (IFL). Model use: irinotecan-containing first-line survival anchor.
119. Tournigand C, André T, Achille E, et al. FOLFIRI followed by FOLFOX6 or the reverse sequence in advanced colorectal cancer: a randomized GERCOR study. *J Clin Oncol*. 2004;22(2):229-37. [PMID 14657227](https://pubmed.ncbi.nlm.nih.gov/14657227/)
   - Trial: GERCOR C96.1. Model use: FOLFOX-then-FOLFIRI versus the reverse; sequencing scenario.
120. Hurwitz H, Fehrenbacher L, Novotny W, et al. Bevacizumab plus irinotecan, fluorouracil, and leucovorin for metastatic colorectal cancer. *N Engl J Med*. 2004;350(23):2335-42. [PMID 15175435](https://pubmed.ncbi.nlm.nih.gov/15175435/)
   - Trial: AVF2107g. Model use: IFL plus bevacizumab, median OS 20.3 versus 15.6 months; anti-VEGF calibration anchor.
121. Saltz LB, Clarke S, Díaz-Rubio E, et al. Bevacizumab in combination with oxaliplatin-based chemotherapy as first-line therapy in metastatic colorectal cancer: a randomized phase III study. *J Clin Oncol*. 2008;26(12):2013-9. [PMID 18421054](https://pubmed.ncbi.nlm.nih.gov/18421054/)
   - Trial: NO16966. Model use: XELOX/FOLFOX plus bevacizumab; PFS benefit with modest response-rate change.
122. Van Cutsem E, Köhne CH, Hitre E, et al. Cetuximab and chemotherapy as initial treatment for metastatic colorectal cancer. *N Engl J Med*. 2009;360(14):1408-17. [PMID 19339720](https://pubmed.ncbi.nlm.nih.gov/19339720/)
   - Trial: CRYSTAL. Model use: FOLFIRI plus cetuximab first line; anti-EGFR calibration anchor.
123. Van Cutsem E, Köhne CH, Láng I, et al. Cetuximab plus irinotecan, fluorouracil, and leucovorin as first-line treatment for metastatic colorectal cancer: updated analysis of overall survival according to tumor KRAS and BRAF mutation status. *J Clin Oncol*. 2011;29(15):2011-9. [PMID 21502544](https://pubmed.ncbi.nlm.nih.gov/21502544/)
   - Trial: CRYSTAL (KRAS/BRAF update). Model use: efficacy restricted to KRAS wild-type.
124. Van Cutsem E, Lenz HJ, Köhne CH, et al. Fluorouracil, leucovorin, and irinotecan plus cetuximab treatment and RAS mutations in colorectal cancer. *J Clin Oncol*. 2015;33(7):692-700. [PMID 25605843](https://pubmed.ncbi.nlm.nih.gov/25605843/)
   - Trial: CRYSTAL (extended RAS). Model use: RAS wild-type effect sizes used for the anti-EGFR virtual population.
125. Douillard JY, Siena S, Cassidy J, et al. Randomized, phase III trial of panitumumab with infusional fluorouracil, leucovorin, and oxaliplatin (FOLFOX4) versus FOLFOX4 alone as first-line treatment in patients with previously untreated metastatic colorectal cancer: the PRIME study. *J Clin Oncol*. 2010;28(31):4697-705. [PMID 20921465](https://pubmed.ncbi.nlm.nih.gov/20921465/)
   - Trial: PRIME. Model use: panitumumab plus FOLFOX4 first line.
126. Douillard JY, Oliner KS, Siena S, et al. Panitumumab-FOLFOX4 treatment and RAS mutations in colorectal cancer. *N Engl J Med*. 2013;369(11):1023-34. [PMID 24024839](https://pubmed.ncbi.nlm.nih.gov/24024839/)
   - Trial: PRIME (RAS analysis). Model use: harm in RAS-mutant patients; sets the negative effect in that subgroup.
127. Heinemann V, von Weikersthal LF, Decker T, et al. FOLFIRI plus cetuximab versus FOLFIRI plus bevacizumab as first-line treatment for patients with metastatic colorectal cancer (FIRE-3): a randomised, open-label, phase 3 trial. *Lancet Oncol*. 2014;15(10):1065-75. [PMID 25088940](https://pubmed.ncbi.nlm.nih.gov/25088940/)
   - Trial: FIRE-3. Model use: cetuximab versus bevacizumab with FOLFIRI; OS difference without PFS difference.
128. Venook AP, Niedzwiecki D, Lenz HJ, et al. Effect of First-Line Chemotherapy Combined With Cetuximab or Bevacizumab on Overall Survival in Patients With KRAS Wild-Type Advanced or Metastatic Colorectal Cancer: A Randomized Clinical Trial. *JAMA*. 2017;317(23):2392-2401. [PMID 28632865](https://pubmed.ncbi.nlm.nih.gov/28632865/)
   - Trial: CALGB/SWOG 80405. Model use: equivalence of cetuximab and bevacizumab with chemotherapy backbone.
129. Falcone A, Ricci S, Brunetti I, et al. Phase III trial of infusional fluorouracil, leucovorin, oxaliplatin, and irinotecan (FOLFOXIRI) compared with infusional fluorouracil, leucovorin, and irinotecan (FOLFIRI) as first-line treatment for metastatic colorectal cancer: the Gruppo Oncologico Nord Ovest. *J Clin Oncol*. 2007;25(13):1670-6. [PMID 17470860](https://pubmed.ncbi.nlm.nih.gov/17470860/)
   - Trial: GONO FOLFOXIRI. Model use: triplet response rate and PFS without bevacizumab.
130. Loupakis F, Cremolini C, Masi G, et al. Initial therapy with FOLFOXIRI and bevacizumab for metastatic colorectal cancer. *N Engl J Med*. 2014;371(17):1609-18. [PMID 25337750](https://pubmed.ncbi.nlm.nih.gov/25337750/)
   - Trial: TRIBE. Model use: FOLFOXIRI plus bevacizumab versus FOLFIRI plus bevacizumab; triplet calibration anchor.
131. Cremolini C, Loupakis F, Antoniotti C, et al. FOLFOXIRI plus bevacizumab versus FOLFIRI plus bevacizumab as first-line treatment of patients with metastatic colorectal cancer: updated overall survival and molecular subgroup analyses of the open-label, phase 3 TRIBE study. *Lancet Oncol*. 2015;16(13):1306-15. [PMID 26338525](https://pubmed.ncbi.nlm.nih.gov/26338525/)
   - Trial: TRIBE (updated). Model use: final OS and molecular subgroup effects.
132. Cremolini C, Antoniotti C, Rossini D, et al. Upfront FOLFOXIRI plus bevacizumab and reintroduction after progression versus mFOLFOX6 plus bevacizumab followed by FOLFIRI plus bevacizumab in the treatment of patients with metastatic colorectal cancer (TRIBE2): a multicentre, open-label, phase 3, randomised, controlled trial. *Lancet Oncol*. 2020;21(4):497-507. [PMID 32164906](https://pubmed.ncbi.nlm.nih.gov/32164906/)
   - Trial: TRIBE2. Model use: upfront triplet with reintroduction versus sequential doublets; PFS2 endpoint.
133. André T, Shiu KK, Kim TW, et al. Pembrolizumab in Microsatellite-Instability-High Advanced Colorectal Cancer. *N Engl J Med*. 2020;383(23):2207-2218. [PMID 33264544](https://pubmed.ncbi.nlm.nih.gov/33264544/)
   - Trial: KEYNOTE-177. Model use: first-line pembrolizumab in MSI-H disease; PFS 16.5 versus 8.2 months.
134. Diaz LA Jr, Shiu KK, Kim TW, et al. Pembrolizumab versus chemotherapy for microsatellite instability-high or mismatch repair-deficient metastatic colorectal cancer (KEYNOTE-177): final analysis of a randomised, open-label, phase 3 study. *Lancet Oncol*. 2022;23(5):659-670. [PMID 35427471](https://pubmed.ncbi.nlm.nih.gov/35427471/)
   - Trial: KEYNOTE-177 (final). Model use: final overall-survival analysis with crossover adjustment.
135. Overman MJ, McDermott R, Leach JL, et al. Nivolumab in patients with metastatic DNA mismatch repair-deficient or microsatellite instability-high colorectal cancer (CheckMate 142): an open-label, multicentre, phase 2 study. *Lancet Oncol*. 2017;18(9):1182-1191. [PMID 28734759](https://pubmed.ncbi.nlm.nih.gov/28734759/)
   - Trial: CheckMate 142 (nivolumab). Model use: single-agent PD-1 blockade response in dMMR/MSI-H disease.
136. Overman MJ, Lonardi S, Wong KYM, et al. Durable Clinical Benefit With Nivolumab Plus Ipilimumab in DNA Mismatch Repair-Deficient/Microsatellite Instability-High Metastatic Colorectal Cancer. *J Clin Oncol*. 2018;36(8):773-779. [PMID 29355075](https://pubmed.ncbi.nlm.nih.gov/29355075/)
   - Trial: CheckMate 142 (nivolumab plus ipilimumab). Model use: dual checkpoint blockade response and durability.
137. Lenz HJ, Van Cutsem E, Luisa Limon M, et al. First-Line Nivolumab Plus Low-Dose Ipilimumab for Microsatellite Instability-High/Mismatch Repair-Deficient Metastatic Colorectal Cancer: The Phase II CheckMate 142 Study. *J Clin Oncol*. 2022;40(2):161-170. [PMID 34637336](https://pubmed.ncbi.nlm.nih.gov/34637336/)
   - Trial: CheckMate 142 (first-line nivolumab plus low-dose ipilimumab). Model use: treatment-naive dMMR efficacy.
138. Grothey A, Van Cutsem E, Sobrero A, et al. Regorafenib monotherapy for previously treated metastatic colorectal cancer (CORRECT): an international, multicentre, randomised, placebo-controlled, phase 3 trial. *Lancet*. 2013;381(9863):303-12. [PMID 23177514](https://pubmed.ncbi.nlm.nih.gov/23177514/)
   - Trial: CORRECT. Model use: regorafenib versus placebo in refractory disease; OS 6.4 versus 5.0 months.
139. Mayer RJ, Van Cutsem E, Falcone A, et al. Randomized trial of TAS-102 for refractory metastatic colorectal cancer. *N Engl J Med*. 2015;372(20):1909-19. [PMID 25970050](https://pubmed.ncbi.nlm.nih.gov/25970050/)
   - Trial: RECOURSE. Model use: trifluridine/tipiracil versus placebo; OS 7.1 versus 5.3 months.
140. Prager GW, Taieb J, Fakih M, et al. Trifluridine-Tipiracil and Bevacizumab in Refractory Metastatic Colorectal Cancer. *N Engl J Med*. 2023;388(18):1657-1667. [PMID 37133585](https://pubmed.ncbi.nlm.nih.gov/37133585/)
   - Trial: SUNLIGHT. Model use: trifluridine/tipiracil plus bevacizumab; OS 10.8 versus 7.5 months.
141. Kopetz S, Grothey A, Yaeger R, et al. Encorafenib, Binimetinib, and Cetuximab in BRAF V600E-Mutated Colorectal Cancer. *N Engl J Med*. 2019;381(17):1632-1643. [PMID 31566309](https://pubmed.ncbi.nlm.nih.gov/31566309/)
142. Tabernero J, Grothey A, Van Cutsem E, et al. Encorafenib Plus Cetuximab as a New Standard of Care for Previously Treated BRAF V600E-Mutant Metastatic Colorectal Cancer: Updated Survival Results and Subgroup Analyses from the BEACON Study. *J Clin Oncol*. 2021;39(4):273-284. [PMID 33503393](https://pubmed.ncbi.nlm.nih.gov/33503393/)
   - Trial: BEACON CRC (updated). Model use: updated survival and subgroup analyses for the doublet.
143. Siena S, Di Bartolomeo M, Raghav K, et al. Trastuzumab deruxtecan (DS-8201) in patients with HER2-expressing metastatic colorectal cancer (DESTINY-CRC01): a multicentre, open-label, phase 2 trial. *Lancet Oncol*. 2021;22(6):779-789. [PMID 33961795](https://pubmed.ncbi.nlm.nih.gov/33961795/)
   - Trial: DESTINY-CRC01. Model use: trastuzumab deruxtecan in HER2-expressing disease.
144. Cunningham D, Humblet Y, Siena S, et al. Cetuximab monotherapy and cetuximab plus irinotecan in irinotecan-refractory metastatic colorectal cancer. *N Engl J Med*. 2004;351(4):337-45. [PMID 15269313](https://pubmed.ncbi.nlm.nih.gov/15269313/)
   - Trial: BOND. Model use: cetuximab monotherapy versus cetuximab plus irinotecan after irinotecan failure.
145. Jonker DJ, O'Callaghan CJ, Karapetis CS, et al. Cetuximab for the treatment of colorectal cancer. *N Engl J Med*. 2007;357(20):2040-8. [PMID 18003960](https://pubmed.ncbi.nlm.nih.gov/18003960/)
   - Trial: NCIC CO.17. Model use: cetuximab versus best supportive care; isolates the anti-EGFR survival effect.
146. Giantonio BJ, Catalano PJ, Meropol NJ, et al. Bevacizumab in combination with oxaliplatin, fluorouracil, and leucovorin (FOLFOX4) for previously treated metastatic colorectal cancer: results from the Eastern Cooperative Oncology Group Study E3200. *J Clin Oncol*. 2007;25(12):1539-44. [PMID 17442997](https://pubmed.ncbi.nlm.nih.gov/17442997/)
   - Trial: ECOG E3200. Model use: second-line FOLFOX4 plus bevacizumab.
147. Bennouna J, Sastre J, Arnold D, et al. Continuation of bevacizumab after first progression in metastatic colorectal cancer (ML18147): a randomised phase 3 trial. *Lancet Oncol*. 2013;14(1):29-37. [PMID 23168366](https://pubmed.ncbi.nlm.nih.gov/23168366/)
   - Trial: ML18147. Model use: bevacizumab continuation beyond progression; supports the sustained anti-VEGF term.
148. Scheithauer W, Rosen H, Kornek GV, et al. Randomised comparison of combination chemotherapy plus supportive care with supportive care alone in patients with metastatic colorectal cancer. *BMJ*. 1993;306(6880):752-5. [PMID 7683942](https://pubmed.ncbi.nlm.nih.gov/7683942/)
   - Model use: untreated/best-supportive-care survival in metastatic disease; the no-treatment arm of the simulation.
149. Nordic Gastrointestinal Tumor Adjuvant Therapy Group. Expectancy or primary chemotherapy in patients with advanced asymptomatic colorectal cancer: a randomized trial. *J Clin Oncol*. 1992;10(6):904-11. [PMID 1588370](https://pubmed.ncbi.nlm.nih.gov/1588370/)
   - Model use: survival without immediate chemotherapy in asymptomatic metastatic disease.
150. Simmonds PC. Palliative chemotherapy for advanced colorectal cancer: systematic review and meta-analysis. Colorectal Cancer Collaborative Group. *BMJ*. 2000;321(7260):531-5. [PMID 10968812](https://pubmed.ncbi.nlm.nih.gov/10968812/)
   - Model use: pooled palliative-chemotherapy survival benefit versus supportive care.

## 10. Tumour-growth-inhibition and QSP modelling methodology

151. Simeoni M, Magni P, Cammia C, et al. Predictive pharmacokinetic-pharmacodynamic modeling of tumor growth kinetics in xenograft models after administration of anticancer agents. *Cancer Res*. 2004;64(3):1094-101. [PMID 14871843](https://pubmed.ncbi.nlm.nih.gov/14871843/)
   - Model use: the Simeoni transit-compartment tumour-growth-inhibition structure underlying the tumour ODEs.
152. Rocchetti M, Simeoni M, Pesenti E, et al. Predicting the active doses in humans from animal studies: a novel approach in oncology. *Eur J Cancer*. 2007;43(12):1862-8. [PMID 17604156](https://pubmed.ncbi.nlm.nih.gov/17604156/)
   - Model use: the concentration-threshold translation of preclinical TGI parameters to clinical doses.
153. Claret L, Girard P, Hoff PM, et al. Model-based prediction of phase III overall survival in colorectal cancer on the basis of phase II tumor dynamics. *J Clin Oncol*. 2009;27(25):4103-8. [PMID 19636014](https://pubmed.ncbi.nlm.nih.gov/19636014/)
   - Model use: the Claret tumour-size/overall-survival link, developed in colorectal cancer; basis of the simulated OS.
154. Claret L, Gupta M, Han K, et al. Evaluation of tumor-size response metrics to predict overall survival in Western and Chinese patients with first-line metastatic colorectal cancer. *J Clin Oncol*. 2013;31(17):2110-4. [PMID 23650411](https://pubmed.ncbi.nlm.nih.gov/23650411/)
   - Model use: comparison of tumour-size response metrics as OS predictors in first-line metastatic colorectal cancer.
155. Bruno R, Bottino D, de Alwis DP, et al. Progress and Opportunities to Advance Clinical Cancer Therapeutics Using Tumor Dynamic Models. *Clin Cancer Res*. 2020;26(8):1787-1795. [PMID 31871299](https://pubmed.ncbi.nlm.nih.gov/31871299/)
   - Model use: review of tumour-dynamic model-based endpoints used to frame the OS predictions.
156. Norton L. A Gompertzian model of human breast cancer growth. *Cancer Res*. 1988;48(24 Pt 1):7067-71. [PMID 3191483](https://pubmed.ncbi.nlm.nih.gov/3191483/)
   - Model use: Gompertzian growth parameterisation of the untreated tumour.
157. Norton L, Simon R. Tumor size, sensitivity to therapy, and design of treatment schedules. *Cancer Treat Rep*. 1977;61(7):1307-17. [PMID 589597](https://pubmed.ncbi.nlm.nih.gov/589597/)
   - Model use: the Norton-Simon hypothesis linking growth rate to fractional kill; drives the dose-density scenario.
158. Benzekry S, Lamont C, Beheshti A, et al. Classical mathematical models for description and prediction of experimental tumor growth. *PLoS Comput Biol*. 2014;10(8):e1003800. [PMID 25167199](https://pubmed.ncbi.nlm.nih.gov/25167199/)
   - Model use: comparison of exponential, logistic and Gompertz growth laws for parameter selection.
159. Ribba B, Holford NH, Magni P, et al. A review of mixed-effects models of tumor growth and effects of anticancer drug treatment used in population analysis. *CPT Pharmacometrics Syst Pharmacol*. 2014;3(5):e113. [PMID 24806032](https://pubmed.ncbi.nlm.nih.gov/24806032/)
   - Model use: review of mixed-effects tumour-growth models used for the inter-individual variability structure.
160. Milberg O, Gong C, Jafarnejad M, et al. A QSP Model for Predicting Clinical Responses to Monotherapy, Combination and Sequential Therapy Following CTLA-4, PD-1, and PD-L1 Checkpoint Blockade. *Sci Rep*. 2019;9(1):11286. [PMID 31375756](https://pubmed.ncbi.nlm.nih.gov/31375756/)
   - Model use: immuno-oncology QSP structure for checkpoint blockade (T-cell priming, trafficking, killing).
161. Jafarnejad M, Gong C, Gabrielson E, et al. A Computational Model of Neoadjuvant PD-1 Inhibition in Non-Small Cell Lung Cancer. *AAPS J*. 2019;21(5):79. [PMID 31236847](https://pubmed.ncbi.nlm.nih.gov/31236847/)
   - Model use: computational model of PD-1 inhibition used as a template for the immune module.
162. Sové RJ, Jafarnejad M, Zhao C, et al. QSP-IO: A Quantitative Systems Pharmacology Toolbox for Mechanistic Multiscale Modeling for Immuno-Oncology Applications. *CPT Pharmacometrics Syst Pharmacol*. 2020;9(9):484-497. [PMID 32618119](https://pubmed.ncbi.nlm.nih.gov/32618119/)
   - Model use: the QSP-IO toolbox structure for multiscale immuno-oncology models.
163. Chelliah V, Lazarou G, Bhatnagar S, et al. Quantitative Systems Pharmacology Approaches for Immuno-Oncology: Adding Virtual Patients to the Development Paradigm. *Clin Pharmacol Ther*. 2021;109(3):605-618. [PMID 32686076](https://pubmed.ncbi.nlm.nih.gov/32686076/)
   - Model use: virtual-patient generation and plausible-parameter acceptance criteria.
164. Kosinsky Y, Dovedi SJ, Peskov K, et al. Radiation and PD-(L)1 treatment combinations: immune response and dose optimization via a predictive systems model. *J Immunother Cancer*. 2018;6(1):17. [PMID 29486799](https://pubmed.ncbi.nlm.nih.gov/29486799/)
   - Model use: predictive systems model of immune response and dose optimisation.
165. Anbari S, Wang H, Zhang Y, et al. Using quantitative systems pharmacology modeling to optimize combination therapy of anti-PD-L1 checkpoint inhibitor and T cell engager. *Front Pharmacol*. 2023;14:1163432. [PMID 37408756](https://pubmed.ncbi.nlm.nih.gov/37408756/)
   - Model use: QSP optimisation of checkpoint-inhibitor combination schedules.
166. Li C, Wei Y, Lei J. Quantitative cancer-immunity cycle modeling for predicting disease progression in advanced metastatic colorectal cancer. *NPJ Syst Biol Appl*. 2025;11(1):33. [PMID 40221414](https://pubmed.ncbi.nlm.nih.gov/40221414/)
   - Model use: a published cancer-immunity-cycle QSP model of advanced metastatic colorectal cancer; closest published analogue to the immune module here.
167. Gebhart AR, Berns MMM, Snoeys J, et al. Network modeling of sporadic colorectal cancer reveals the importance of off-target effects of Cyclooxygenase inhibitors. *NPJ Syst Biol Appl*. 2026;12(1). [PMID 41760639](https://pubmed.ncbi.nlm.nih.gov/41760639/)
   - Model use: network model of sporadic colorectal cancer; adenoma-carcinoma signalling topology cross-check.
168. Elmokadem A, Riggs MM, Baron KT. Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial. *CPT Pharmacometrics Syst Pharmacol*. 2019;8(12):883-893. [PMID 31652028](https://pubmed.ncbi.nlm.nih.gov/31652028/)
   - Model use: mrgsolve implementation patterns for QSP and PBPK models; the simulation engine of this model.

---

Total: 168 references, all PubMed-verified on 2026-12-15.
