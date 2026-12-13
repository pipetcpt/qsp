# 방광암 (Bladder Cancer / Urothelial Carcinoma) QSP Model — 참고문헌 (References)

Rebuilt 2026-12-13 during validation. Every entry below was generated from its PubMed record (E-utilities), so the author, title, journal and year match the PMID; `python3 scripts/validate_refs.py bladder-cancer/blca_references.md` checks this. The note after each entry says what the model uses it for (calibration target, parameter source or mechanistic link).

## 1. 역학·질환 개요·진료지침 (Epidemiology, overview and guidelines)

1. Sung H et al. **Global Cancer Statistics 2020: GLOBOCAN Estimates of Incidence and Mortality Worldwide for 36 Cancers in 185 Countries.** *CA Cancer J Clin* 2021. <https://pubmed.ncbi.nlm.nih.gov/33538338/> — global incidence/mortality context

2. Siegel RL et al. **Cancer statistics, 2023.** *CA Cancer J Clin* 2023. <https://pubmed.ncbi.nlm.nih.gov/36633525/> — US incidence and survival context

3. Antoni S et al. **Bladder Cancer Incidence and Mortality: A Global Overview and Recent Trends.** *Eur Urol* 2017. <https://pubmed.ncbi.nlm.nih.gov/27370177/> — bladder cancer incidence/mortality trends

4. Sanli O et al. **Bladder cancer.** *Nat Rev Dis Primers* 2017. <https://pubmed.ncbi.nlm.nih.gov/28406148/> — disease overview: NMIBC vs MIBC natural history (map structure)

5. Babjuk M et al. **European Association of Urology Guidelines on Non-muscle-invasive Bladder Cancer (Ta, T1, and Carcinoma in Situ).** *Eur Urol* 2022. <https://pubmed.ncbi.nlm.nih.gov/34511303/> — EAU NMIBC guideline: risk groups, BCG induction + maintenance schedule (NMIBC scenarios)

6. Witjes JA et al. **European Association of Urology Guidelines on Muscle-invasive and Metastatic Bladder Cancer: Summary of the 2020 Guidelines.** *Eur Urol* 2021. <https://pubmed.ncbi.nlm.nih.gov/32360052/> — EAU MIBC/metastatic guideline: cisplatin eligibility, first-line choices (patient profile tab)

7. Flaig TW et al. **Bladder Cancer, Version 3.2020, NCCN Clinical Practice Guidelines in Oncology.** *J Natl Compr Canc Netw* 2020. <https://pubmed.ncbi.nlm.nih.gov/32135513/> — NCCN 2020: treatment sequencing used in scenario definitions

## 2. 분자생물학·위험인자 (Molecular biology and risk factors)

8. Knowles MA et al. **Molecular biology of bladder cancer: new insights into pathogenesis and clinical diversity.** *Nat Rev Cancer* 2015. <https://pubmed.ncbi.nlm.nih.gov/25533674/> — two-pathway model (FGFR3/papillary vs TP53/invasive) behind map clusters

9. Robertson AG et al. **Comprehensive Molecular Characterization of Muscle-Invasive Bladder Cancer.** *Cell* 2017. <https://pubmed.ncbi.nlm.nih.gov/28988769/> — TCGA MIBC: mutation frequencies (FGFR3 ~15% in MIBC), luminal/basal subtypes (patient profile)

10. Sjödahl G et al. **A molecular taxonomy for urothelial carcinoma.** *Clin Cancer Res* 2012. <https://pubmed.ncbi.nlm.nih.gov/22553347/> — Lund molecular taxonomy: subtype labels

11. van Rhijn BW et al. **The fibroblast growth factor receptor 3 (FGFR3) mutation is a strong indicator of superficial bladder cancer with low recurrence rate.** *Cancer Res* 2001. <https://pubmed.ncbi.nlm.nih.gov/11245416/> — FGFR3 mutation marks low-recurrence superficial tumours (NMIBC FGFR3 branch)

12. Tomlinson DC et al. **FGFR3 protein expression and its relationship to mutation status and prognostic variables in bladder cancer.** *J Pathol* 2007. <https://pubmed.ncbi.nlm.nih.gov/17668422/> — FGFR3 protein expression vs mutation and prognosis (FGFR3 signalling node)

13. Freedman ND et al. **Association between smoking and risk of bladder cancer among men and women.** *JAMA* 2011. <https://pubmed.ncbi.nlm.nih.gov/21846855/> — smoking risk (PAR ~50%) for the risk-factor cluster

## 3. 종양 면역학 (Tumour immunology)

14. Sharma P et al. **CD8 tumor-infiltrating lymphocytes are predictive of survival in muscle-invasive urothelial carcinoma.** *Proc Natl Acad Sci U S A* 2007. <https://pubmed.ncbi.nlm.nih.gov/17360461/> — CD8 TIL density predicts survival in MIBC (effector T-cell compartment)

15. Mariathasan S et al. **TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells.** *Nature* 2018. <https://pubmed.ncbi.nlm.nih.gov/29443960/> — IMvigor210 biomarker: TGF-beta/CAF-driven T-cell exclusion attenuates anti-PD-L1 response (TGF-beta exclusion term)

16. Powles T et al. **MPDL3280A (anti-PD-L1) treatment leads to clinical activity in metastatic bladder cancer.** *Nature* 2014. <https://pubmed.ncbi.nlm.nih.gov/25428503/> — first anti-PD-L1 activity in bladder cancer; response tied to immune-cell PD-L1 (PD-L1 IC node)

## 4. NMIBC·BCG 면역요법 (NMIBC and intravesical BCG)

17. Morales A et al. **Intracavitary Bacillus Calmette-Guerin in the treatment of superficial bladder tumors.** *J Urol* 1976. <https://pubmed.ncbi.nlm.nih.gov/820877/> — original intravesical BCG regimen (6 weekly instillations; dosing schedule)

18. Lamm DL et al. **A randomized trial of intravesical doxorubicin and immunotherapy with bacille Calmette-Guérin for transitional-cell carcinoma of the bladder.** *N Engl J Med* 1991. <https://pubmed.ncbi.nlm.nih.gov/1922207/> — BCG vs doxorubicin: recurrence benefit of BCG (NMIBC recurrence calibration)

19. Lamm DL et al. **Maintenance bacillus Calmette-Guerin immunotherapy for recurrent TA, T1 and carcinoma in situ transitional cell carcinoma of the bladder: a randomized Southwest Oncology Group Study.** *J Urol* 2000. <https://pubmed.ncbi.nlm.nih.gov/10737480/> — SWOG 8507 maintenance BCG: median RFS 76.8 vs 35.7 mo (maintenance scenario calibration)

20. Sylvester RJ et al. **Intravesical bacillus Calmette-Guerin reduces the risk of progression in patients with superficial bladder cancer: a meta-analysis of the published results of randomized clinical trials.** *J Urol* 2002. <https://pubmed.ncbi.nlm.nih.gov/12394686/> — meta-analysis: BCG reduces progression by 27% (progression-hazard check)

21. Sylvester RJ et al. **Predicting recurrence and progression in individual patients with stage Ta T1 bladder cancer using EORTC risk tables: a combined analysis of 2596 patients from seven EORTC trials.** *Eur Urol* 2006. <https://pubmed.ncbi.nlm.nih.gov/16442208/> — EORTC risk tables: 1- and 5-year recurrence/progression by risk score (NMIBC baseline hazards)

22. Böhle A et al. **Intravesical bacille Calmette-Guérin versus mitomycin C in superficial bladder cancer: formal meta-analysis of comparative studies on tumor progression.** *Urology* 2004. <https://pubmed.ncbi.nlm.nih.gov/15072879/> — BCG vs mitomycin C on progression (comparator check)

23. Redelman-Sidi G et al. **The mechanism of action of BCG therapy for bladder cancer--a current perspective.** *Nat Rev Urol* 2014. <https://pubmed.ncbi.nlm.nih.gov/24492433/> — BCG mechanism: urothelial internalisation, innate then Th1 response (BCG PD module)

24. Suttmann H et al. **Neutrophil granulocytes are required for effective Bacillus Calmette-Guérin immunotherapy of bladder cancer and orchestrate local immune responses.** *Cancer Res* 2006. <https://pubmed.ncbi.nlm.nih.gov/16912205/> — neutrophils required for BCG efficacy (innate-cell node)

## 5. 요중 바이오마커 (Urine markers)

25. Soloway MS et al. **Use of a new tumor marker, urinary NMP22, in the detection of occult or rapidly recurring transitional cell carcinoma of the urinary tract following surgical treatment.** *J Urol* 1996. <https://pubmed.ncbi.nlm.nih.gov/8683680/> — urinary NMP22 detects recurrent TCC (urine NMP22 biomarker output)

26. Grossman HB et al. **Detection of bladder cancer using a point-of-care proteomic assay.** *JAMA* 2005. <https://pubmed.ncbi.nlm.nih.gov/15713770/> — point-of-care NMP22: sensitivity ~56%, specificity ~86% (biomarker tab thresholds)

27. Wang Z et al. **Evaluation of the NMP22 BladderChek test for detecting bladder cancer: a systematic review and meta-analysis.** *Oncotarget* 2017. <https://pubmed.ncbi.nlm.nih.gov/29246009/> — NMP22 BladderChek meta-analysis: pooled sensitivity/specificity

## 6. 세포독성 항암화학요법 (Cytotoxic chemotherapy)

28. von der Maase H et al. **Gemcitabine and cisplatin versus methotrexate, vinblastine, doxorubicin, and cisplatin in advanced or metastatic bladder cancer: results of a large, randomized, multinational, multicenter, phase III study.** *J Clin Oncol* 2000. <https://pubmed.ncbi.nlm.nih.gov/11001674/> — GC vs MVAC: ORR 49% vs 46%, mOS 13.8 vs 14.8 mo (GC scenario calibration)

29. von der Maase H et al. **Long-term survival results of a randomized trial comparing gemcitabine plus cisplatin, with methotrexate, vinblastine, doxorubicin, plus cisplatin in patients with bladder cancer.** *J Clin Oncol* 2005. <https://pubmed.ncbi.nlm.nih.gov/16034041/> — GC vs MVAC 5-year OS 13.0% vs 15.3% (long-term survival check)

## 7. 면역관문억제제 (Immune checkpoint inhibitors)

30. Rosenberg JE et al. **Atezolizumab in patients with locally advanced and metastatic urothelial carcinoma who have progressed following treatment with platinum-based chemotherapy: a single-arm, multicentre, phase 2 trial.** *Lancet* 2016. <https://pubmed.ncbi.nlm.nih.gov/26952546/> — IMvigor210 cohort 2: atezolizumab after platinum, ORR 15% (2L atezolizumab check)

31. Balar AV et al. **Atezolizumab as first-line treatment in cisplatin-ineligible patients with locally advanced and metastatic urothelial carcinoma: a single-arm, multicentre, phase 2 trial.** *Lancet* 2017. <https://pubmed.ncbi.nlm.nih.gov/27939400/> — IMvigor210 cohort 1: cisplatin-ineligible first line, ORR 23%

32. Bellmunt J et al. **Pembrolizumab as Second-Line Therapy for Advanced Urothelial Carcinoma.** *N Engl J Med* 2017. <https://pubmed.ncbi.nlm.nih.gov/28212060/> — KEYNOTE-045: pembrolizumab vs chemo, ORR 21.1% vs 11.4%, OS HR 0.73 (2L pembrolizumab calibration)

33. Powles T et al. **Atezolizumab versus chemotherapy in patients with platinum-treated locally advanced or metastatic urothelial carcinoma (IMvigor211): a multicentre, open-label, phase 3 randomised controlled trial.** *Lancet* 2018. <https://pubmed.ncbi.nlm.nih.gov/29268948/> — IMvigor211: atezolizumab vs chemo after platinum (OS check)

34. Balar AV et al. **First-line pembrolizumab in cisplatin-ineligible patients with locally advanced and unresectable or metastatic urothelial cancer (KEYNOTE-052): a multicentre, single-arm, phase 2 study.** *Lancet Oncol* 2017. <https://pubmed.ncbi.nlm.nih.gov/28967485/> — KEYNOTE-052: first-line pembrolizumab in cisplatin-ineligible, ORR 24%

35. Vuky J et al. **Long-Term Outcomes in KEYNOTE-052: Phase II Study Investigating First-Line Pembrolizumab in Cisplatin-Ineligible Patients With Locally Advanced or Metastatic Urothelial Cancer.** *J Clin Oncol* 2020. <https://pubmed.ncbi.nlm.nih.gov/32552471/> — KEYNOTE-052 long-term outcomes (durability of response)

36. Galsky MD et al. **Atezolizumab with or without chemotherapy in metastatic urothelial cancer (IMvigor130): a multicentre, randomised, placebo-controlled phase 3 trial.** *Lancet* 2020. <https://pubmed.ncbi.nlm.nih.gov/32416780/> — IMvigor130: atezolizumab +/- platinum chemo first line

37. Powles T et al. **Avelumab Maintenance Therapy for Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med* 2020. <https://pubmed.ncbi.nlm.nih.gov/32945632/> — JAVELIN Bladder 100: avelumab maintenance OS HR 0.69 (maintenance scenario)

38. Bajorin DF et al. **Adjuvant Nivolumab versus Placebo in Muscle-Invasive Urothelial Carcinoma.** *N Engl J Med* 2021. <https://pubmed.ncbi.nlm.nih.gov/34077643/> — CheckMate 274: adjuvant nivolumab DFS (perioperative context)

## 8. FGFR 억제제 (FGFR inhibition)

39. Perera TPS et al. **Discovery and Pharmacological Characterization of JNJ-42756493 (Erdafitinib), a Functionally Selective Small-Molecule FGFR Family Inhibitor.** *Mol Cancer Ther* 2017. <https://pubmed.ncbi.nlm.nih.gov/28341788/> — erdafitinib potency and selectivity across FGFR1-4 (IC50 for FGFR signalling inhibition)

40. Loriot Y et al. **Erdafitinib in Locally Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med* 2019. <https://pubmed.ncbi.nlm.nih.gov/31340094/> — BLC2001: erdafitinib ORR 40% in FGFR-altered UC (erdafitinib scenario calibration)

41. Loriot Y et al. **Erdafitinib or Chemotherapy in Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med* 2023. <https://pubmed.ncbi.nlm.nih.gov/37870920/> — THOR: erdafitinib vs chemo, OS HR 0.64 (erdafitinib comparative check)

## 9. 항체-약물 접합체 (Antibody-drug conjugates)

42. Challita-Eid PM et al. **Enfortumab Vedotin Antibody-Drug Conjugate Targeting Nectin-4 Is a Highly Potent Therapeutic Agent in Multiple Preclinical Cancer Models.** *Cancer Res* 2016. <https://pubmed.ncbi.nlm.nih.gov/27013195/> — Nectin-4 expression in UC and EV preclinical potency (Nectin-4 target node)

43. Rosenberg JE et al. **Pivotal Trial of Enfortumab Vedotin in Urothelial Carcinoma After Platinum and Anti-Programmed Death 1/Programmed Death Ligand 1 Therapy.** *J Clin Oncol* 2019. <https://pubmed.ncbi.nlm.nih.gov/31356140/> — EV-201: EV after platinum and PD-1/L1, ORR 44%

44. Powles T et al. **Enfortumab Vedotin in Previously Treated Advanced Urothelial Carcinoma.** *N Engl J Med* 2021. <https://pubmed.ncbi.nlm.nih.gov/33577729/> — EV-301: EV vs chemo, ORR 40.6% vs 17.9%, OS HR 0.70 (EV scenario calibration)

45. Hoimes CJ et al. **Enfortumab Vedotin Plus Pembrolizumab in Previously Untreated Advanced Urothelial Cancer.** *J Clin Oncol* 2023. <https://pubmed.ncbi.nlm.nih.gov/36041086/> — EV-103 cohort: EV + pembrolizumab first line, ORR 73%

46. Powles T et al. **Enfortumab Vedotin and Pembrolizumab in Untreated Advanced Urothelial Cancer.** *N Engl J Med* 2024. <https://pubmed.ncbi.nlm.nih.gov/38446675/> — EV-302: EV + pembrolizumab vs GC, ORR 67.7%, PFS HR 0.45, OS HR 0.47 (combination scenario calibration)

47. Tagawa ST et al. **TROPHY-U-01: A Phase II Open-Label Study of Sacituzumab Govitecan in Patients With Metastatic Urothelial Carcinoma Progressing After Platinum-Based Chemotherapy and Checkpoint Inhibitors.** *J Clin Oncol* 2021. <https://pubmed.ncbi.nlm.nih.gov/33929895/> — TROPHY-U-01: sacituzumab govitecan ORR 27% (Trop-2 ADC scenario)

## 10. 약동학 (Pharmacokinetics)

48. Ahamadi M et al. **Model-Based Characterization of the Pharmacokinetics of Pembrolizumab: A Humanized Anti-PD-1 Monoclonal Antibody in Advanced Solid Tumors.** *CPT Pharmacometrics Syst Pharmacol* 2017. <https://pubmed.ncbi.nlm.nih.gov/27863186/> — pembrolizumab popPK: 2-compartment, CL ~0.22 L/day, t1/2 ~27 days (pembrolizumab PK)

49. Stroh M et al. **Clinical Pharmacokinetics and Pharmacodynamics of Atezolizumab in Metastatic Urothelial Carcinoma.** *Clin Pharmacol Ther* 2017. <https://pubmed.ncbi.nlm.nih.gov/27981577/> — atezolizumab PK/PD in mUC: CL ~0.20 L/day, t1/2 ~27 days (atezolizumab PK)

50. Dosne AG et al. **Erdafitinib's effect on serum phosphate justifies its pharmacodynamically guided dosing in patients with cancer.** *CPT Pharmacometrics Syst Pharmacol* 2022. <https://pubmed.ncbi.nlm.nih.gov/34755484/> — erdafitinib popPK and serum phosphate PD driving uptitration 8 -> 9 mg (erdafitinib PK + phosphate)

51. Dosne AG et al. **Exposure-response analyses of erdafitinib in patients with locally advanced or metastatic urothelial carcinoma.** *Cancer Chemother Pharmacol* 2022. <https://pubmed.ncbi.nlm.nih.gov/34977972/> — erdafitinib exposure-response for ORR and hyperphosphatemia

52. Zuo P et al. **Population Pharmacokinetic Modeling and Exposure-Response Analysis for the Antibody-Drug Conjugate Enfortumab Vedotin in Locally Advanced or Metastatic Urothelial Carcinoma.** *Clin Pharmacol Ther* 2024. <https://pubmed.ncbi.nlm.nih.gov/39039635/> — EV popPK (ADC + free MMAE) and exposure-response (EV/MMAE PK)

53. Tang M et al. **Clinical Pharmacology of the Antibody-Drug Conjugate Enfortumab Vedotin in Advanced Urothelial Carcinoma and Other Malignant Solid Tumors.** *Clin Pharmacokinet* 2024. <https://pubmed.ncbi.nlm.nih.gov/38609704/> — EV clinical pharmacology review: ADC/MMAE half-lives, Nectin-4 TMDD

54. Abbruzzese JL et al. **A phase I clinical, plasma, and cellular pharmacology study of gemcitabine.** *J Clin Oncol* 1991. <https://pubmed.ncbi.nlm.nih.gov/1999720/> — gemcitabine phase I plasma/cellular PK: short plasma t1/2, dFdCTP accumulation (gemcitabine PK)

55. Urien S et al. **Population pharmacokinetics of total and unbound plasma cisplatin in adult patients.** *Br J Clin Pharmacol* 2004. <https://pubmed.ncbi.nlm.nih.gov/15151521/> — cisplatin popPK of total and unbound platinum (cisplatin PK)

## 11. 종양 성장 모델링 (Tumour growth inhibition and modelling)

56. Claret L et al. **Model-based prediction of phase III overall survival in colorectal cancer on the basis of phase II tumor dynamics.** *J Clin Oncol* 2009. <https://pubmed.ncbi.nlm.nih.gov/19636014/> — TGI model linking tumour-size change to OS (tumour compartment structure)

57. Stein WD et al. **Tumor regression and growth rates determined in five intramural NCI prostate cancer trials: the growth rate constant as an indicator of therapeutic efficacy.** *Clin Cancer Res* 2011. <https://pubmed.ncbi.nlm.nih.gov/21106727/> — regression/growth rate constants from trial data (g and d parameter ranges)

58. Wang Y et al. **Elucidation of relationship between tumor size and survival in non-small-cell lung cancer patients can aid early decision making in clinical drug development.** *Clin Pharmacol Ther* 2009. <https://pubmed.ncbi.nlm.nih.gov/19440187/> — tumour-size-to-survival model in NSCLC (OS link)

59. Bruno R et al. **Progress and Opportunities to Advance Clinical Cancer Therapeutics Using Tumor Dynamic Models.** *Clin Cancer Res* 2020. <https://pubmed.ncbi.nlm.nih.gov/31871299/> — tumour dynamic modelling review (modelling framework)

60. Kerioui M et al. **Assessing the impact of organ-specific lesion dynamics on survival in patients with recurrent urothelial carcinoma treated with atezolizumab or chemotherapy.** *ESMO Open* 2022. <https://pubmed.ncbi.nlm.nih.gov/34954496/> — urothelial lesion dynamics under atezolizumab and survival (UC-specific TGI check)

61. Chudasama VL et al. **Evaluating the Impact of Enfortumab Vedotin Dose Modifications on Clinical Efficacy Using Tumor Growth Inhibition Modeling in Patients With Advanced Urothelial Cancer.** *J Clin Pharmacol* 2026. <https://pubmed.ncbi.nlm.nih.gov/42466532/> — EV TGI model in UC: dose modifications vs efficacy (UC-specific TGI for EV)

62. Gibiansky L et al. **Target-mediated drug disposition model: approximations, identifiability of model parameters and applications to the population pharmacokinetic-pharmacodynamic modeling of biologics.** *Expert Opin Drug Metab Toxicol* 2009. <https://pubmed.ncbi.nlm.nih.gov/19505189/> — TMDD approximations for antibody PK (mAb/ADC target binding)

63. Friberg LE et al. **Model of chemotherapy-induced myelosuppression with parameter consistency across drugs.** *J Clin Oncol* 2002. <https://pubmed.ncbi.nlm.nih.gov/12488418/> — Friberg neutrophil model structure (MTT, feedback γ) used for GC neutropenia (C9)

64. Patnaik A et al. **Phase I Study of Pembrolizumab (MK-3475; Anti-PD-1 Monoclonal Antibody) in Patients with Advanced Solid Tumors.** *Clin Cancer Res* 2015. <https://pubmed.ncbi.nlm.nih.gov/25977344/> — PD-1 target saturation at >= 1 mg/kg (EC50PEM assumption; P14, F3)

65. Shelley MD et al. **Intravesical Bacillus Calmette-Guerin in Ta and T1 Bladder Cancer.** *Cochrane Database Syst Rev* 2000. <https://pubmed.ncbi.nlm.nih.gov/11034738/> — BCG vs TURBT alone: recurrence reduction (H24)

Total: 65 references, all PMIDs verified against PubMed on 2026-12-13.
