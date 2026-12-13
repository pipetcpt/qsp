# Bladder Cancer (Urothelial Carcinoma) QSP Model — References

Rebuilt 2026-12-13 during validation (see `blca_validation_report.md`). Every entry below was generated from its PubMed record (E-utilities), so author, title, journal and year match the PMID; `python3 scripts/validate_refs.py bladder-cancer/blca_references.md` checks this. The note after each entry says what the model uses it for; check IDs (C, H, P, S, F) refer to `blca_calibration.csv`.

## 1. Epidemiology, molecular biology and guidelines

1. Sung H et al. **Global Cancer Statistics 2020: GLOBOCAN Estimates of Incidence and Mortality Worldwide for 36 Cancers in 185 Countries.** *CA Cancer J Clin* 2021. <https://pubmed.ncbi.nlm.nih.gov/33538338/> — global incidence context

2. Siegel RL et al. **Cancer statistics, 2023.** *CA Cancer J Clin* 2023. <https://pubmed.ncbi.nlm.nih.gov/36633525/> — US incidence/mortality context

3. Freedman ND et al. **Association between smoking and risk of bladder cancer among men and women.** *JAMA* 2011. <https://pubmed.ncbi.nlm.nih.gov/21846855/> — smoking as the dominant risk factor (map: carcinogen cluster)

4. Knowles MA et al. **Molecular biology of bladder cancer: new insights into pathogenesis and clinical diversity.** *Nat Rev Cancer* 2015. <https://pubmed.ncbi.nlm.nih.gov/25533674/> — two-pathway model (FGFR3/papillary vs TP53/RB1 invasive) used for the map

5. Cancer Genome Atlas Research Network. **Comprehensive molecular characterization of urothelial bladder carcinoma.** *Nature* 2014. <https://pubmed.ncbi.nlm.nih.gov/24476821/> — TCGA 2014: FGFR3, PI3K, chromatin-remodelling alterations (map)

6. Robertson AG et al. **Comprehensive Molecular Characterization of Muscle-Invasive Bladder Cancer.** *Cell* 2017. <https://pubmed.ncbi.nlm.nih.gov/28988769/> — TCGA 2017 mRNA subtypes; luminal-papillary FGFR3-high subtype (FFG > 0 subgroup)

7. Sjödahl G et al. **A molecular taxonomy for urothelial carcinoma.** *Clin Cancer Res* 2012. <https://pubmed.ncbi.nlm.nih.gov/22553347/> — Lund molecular taxonomy (map)

8. Witjes JA et al. **European Association of Urology Guidelines on Muscle-invasive and Metastatic Bladder Cancer: Summary of the 2020 Guidelines.** *Eur Urol* 2021. <https://pubmed.ncbi.nlm.nih.gov/32360052/> — EAU MIBC/metastatic guideline: regimens and schedules in blca_regimen()

9. Flaig TW et al. **Bladder Cancer, Version 3.2020, NCCN Clinical Practice Guidelines in Oncology.** *J Natl Compr Canc Netw* 2020. <https://pubmed.ncbi.nlm.nih.gov/32135513/> — NCCN guideline: regimens and schedules

## 2. Natural history and NMIBC risk

10. Sylvester RJ et al. **Predicting recurrence and progression in individual patients with stage Ta T1 bladder cancer using EORTC risk tables: a combined analysis of 2596 patients from seven EORTC trials.** *Eur Urol* 2006. <https://pubmed.ncbi.nlm.nih.gov/16442208/> — EORTC risk tables: 1-year recurrence 15-61 % after TURBT without BCG (C10)

11. Bellmunt J et al. **Phase III trial of vinflunine plus best supportive care compared with best supportive care alone after a platinum-containing regimen in patients with advanced transitional cell carcinoma of the urothelial tract.** *J Clin Oncol* 2009. <https://pubmed.ncbi.nlm.nih.gov/19687335/> — vinflunine vs best supportive care: BSC median OS 4.6 months (C1, untreated hazard H0)

12. Bellmunt J et al. **Long-term survival results of a randomized phase III trial of vinflunine plus best supportive care versus best supportive care alone in advanced urothelial carcinoma patients after failure of platinum-based chemotherapy.** *Ann Oncol* 2013. <https://pubmed.ncbi.nlm.nih.gov/23419284/> — long-term BSC-arm survival (context for C1)

13. Grossman HB et al. **Surveillance for recurrent bladder cancer using a point-of-care proteomic assay.** *JAMA* 2006. <https://pubmed.ncbi.nlm.nih.gov/16418465/> — NMP22 point-of-care assay in surveillance (NMP22 readout, 10 U/mL cut-off)

## 3. Intravesical BCG

14. Morales A et al. **Intracavitary Bacillus Calmette-Guerin in the treatment of superficial bladder tumors.** *J Urol* 1976. <https://pubmed.ncbi.nlm.nih.gov/820877/> — first intravesical BCG report (Morales 6-week induction schedule)

15. Lamm DL et al. **Maintenance bacillus Calmette-Guerin immunotherapy for recurrent TA, T1 and carcinoma in situ transitional cell carcinoma of the bladder: a randomized Southwest Oncology Group Study.** *J Urol* 2000. <https://pubmed.ncbi.nlm.nih.gov/10737480/> — SWOG 8507: maintenance schedule in blca_regimen(); median RFS 35.7 vs 76.8 months (C11, H-NM2)

16. Sylvester RJ et al. **Intravesical bacillus Calmette-Guerin reduces the risk of progression in patients with superficial bladder cancer: a meta-analysis of the published results of randomized clinical trials.** *J Urol* 2002. <https://pubmed.ncbi.nlm.nih.gov/12394686/> — BCG reduces progression: meta-analysis (context)

17. Böhle A et al. **Intravesical bacille Calmette-Guérin versus mitomycin C in superficial bladder cancer: formal meta-analysis of comparative studies on tumor progression.** *Urology* 2004. <https://pubmed.ncbi.nlm.nih.gov/15072879/> — BCG vs mitomycin C meta-analysis (context)

18. Ratliff TL et al. **Intravesical Bacillus Calmette-Guérin therapy for murine bladder tumors: initiation of the response by fibronectin-mediated attachment of Bacillus Calmette-Guérin.** *Cancer Res* 1987. <https://pubmed.ncbi.nlm.nih.gov/3545453/> — fibronectin-mediated BCG attachment initiates the response (K_ATT, BCG_W state)

19. Redelman-Sidi G et al. **The mechanism of action of BCG therapy for bladder cancer--a current perspective.** *Nat Rev Urol* 2014. <https://pubmed.ncbi.nlm.nih.gov/24492433/> — BCG mechanism: attachment, internalisation, Th1 inflammation, innate killing (LIMM)

20. de Reijke TM et al. **Urinary interleukin-2 monitoring during prolonged bacillus Calmette-Guerin treatment: can it predict the optimal number of instillations?** *J Urol* 1999. <https://pubmed.ncbi.nlm.nih.gov/10037371/> — urinary IL-2 rises over successive instillations (sensitisation state SENS; check S8)

21. Saint F et al. **Urinary IL-2 assay for monitoring intravesical bacillus Calmette-Guérin response of superficial bladder cancer during induction course and maintenance therapy.** *Int J Cancer* 2003. <https://pubmed.ncbi.nlm.nih.gov/14506744/> — urinary IL-2 during induction and maintenance (SENS / LIMM shape)

## 4. Chemotherapy: trials and pharmacology

22. von der Maase H et al. **Gemcitabine and cisplatin versus methotrexate, vinblastine, doxorubicin, and cisplatin in advanced or metastatic bladder cancer: results of a large, randomized, multinational, multicenter, phase III study.** *J Clin Oncol* 2000. <https://pubmed.ncbi.nlm.nih.gov/11001674/> — von der Maase 2000: GC schedule (gem d1,8,15 + cis d2 q28d); ORR 49 % (C4)

23. von der Maase H et al. **Long-term survival results of a randomized trial comparing gemcitabine plus cisplatin, with methotrexate, vinblastine, doxorubicin, plus cisplatin in patients with bladder cancer.** *J Clin Oncol* 2005. <https://pubmed.ncbi.nlm.nih.gov/16034041/> — GC long-term: median PFS 7.7, OS 14.0 months, 5-year OS 13.0 % (C8, H-GC1, H-GC2)

24. Urien S et al. **Population pharmacokinetics of total and unbound plasma cisplatin in adult patients.** *Br J Clin Pharmacol* 2004. <https://pubmed.ncbi.nlm.nih.gov/15151521/> — unbound cisplatin population PK: CL 35.5 L/h, V1 23.4 L (CL_CIS, V_CIS)

25. Abbruzzese JL et al. **A phase I clinical, plasma, and cellular pharmacology study of gemcitabine.** *J Clin Oncol* 1991. <https://pubmed.ncbi.nlm.nih.gov/1999720/> — gemcitabine plasma and cellular (dFdCTP) pharmacology (GEM, TP)

26. Grunewald R et al. **Saturation of 2',2'-difluorodeoxycytidine 5'-triphosphate accumulation by mononuclear cells during a phase I trial of gemcitabine.** *Cancer Chemother Pharmacol* 1991. <https://pubmed.ncbi.nlm.nih.gov/1998982/> — saturation of dFdCTP accumulation at high plasma gemcitabine (KM_TP)

27. Bruno R et al. **A population pharmacokinetic model for docetaxel (Taxotere): model building and validation.** *J Pharmacokinet Biopharm* 1996. <https://pubmed.ncbi.nlm.nih.gov/8875345/> — docetaxel population PK (CL_DOC)

28. Powles T et al. **Pembrolizumab alone or combined with chemotherapy versus chemotherapy as first-line therapy for advanced urothelial carcinoma (KEYNOTE-361): a randomised, open-label, phase 3 trial.** *Lancet Oncol* 2021. <https://pubmed.ncbi.nlm.nih.gov/34051178/> — KEYNOTE-361: pembrolizumab + chemotherapy vs chemotherapy, PFS 8.3 vs 7.1, OS 17.0 vs 14.3 months (falsifier H-GCP)

## 5. PD-1 / PD-L1 blockade

29. Bellmunt J et al. **Pembrolizumab as Second-Line Therapy for Advanced Urothelial Carcinoma.** *N Engl J Med* 2017. <https://pubmed.ncbi.nlm.nih.gov/28212060/> — KEYNOTE-045: ORR 21.1 % vs 11.4 % (C5, C3); OS 10.3 vs 7.4 months, PFS HR 0.98 (H-KN1-4)

30. Fradet Y et al. **Randomized phase III KEYNOTE-045 trial of pembrolizumab versus paclitaxel, docetaxel, or vinflunine in recurrent advanced urothelial cancer: results of >2 years of follow-up.** *Ann Oncol* 2019. <https://pubmed.ncbi.nlm.nih.gov/31050707/> — KEYNOTE-045 2-year update (context)

31. Balar AV et al. **First-line pembrolizumab in cisplatin-ineligible patients with locally advanced and unresectable or metastatic urothelial cancer (KEYNOTE-052): a multicentre, single-arm, phase 2 study.** *Lancet Oncol* 2017. <https://pubmed.ncbi.nlm.nih.gov/28967485/> — KEYNOTE-052 first-line pembrolizumab in cisplatin-ineligible patients (context)

32. Rosenberg JE et al. **Atezolizumab in patients with locally advanced and metastatic urothelial carcinoma who have progressed following treatment with platinum-based chemotherapy: a single-arm, multicentre, phase 2 trial.** *Lancet* 2016. <https://pubmed.ncbi.nlm.nih.gov/26952546/> — IMvigor210 cohort 2: atezolizumab ORR 15 % (H-ATZ1)

33. Powles T et al. **Atezolizumab versus chemotherapy in patients with platinum-treated locally advanced or metastatic urothelial carcinoma (IMvigor211): a multicentre, open-label, phase 3 randomised controlled trial.** *Lancet* 2018. <https://pubmed.ncbi.nlm.nih.gov/29268948/> — IMvigor211: atezolizumab vs chemotherapy (H-ATZ2)

34. Powles T et al. **MPDL3280A (anti-PD-L1) treatment leads to clinical activity in metastatic bladder cancer.** *Nature* 2014. <https://pubmed.ncbi.nlm.nih.gov/25428503/> — anti-PD-L1 activity in bladder cancer; responses linked to immune-cell PD-L1

35. Ahamadi M et al. **Model-Based Characterization of the Pharmacokinetics of Pembrolizumab: A Humanized Anti-PD-1 Monoclonal Antibody in Advanced Solid Tumors.** *CPT Pharmacometrics Syst Pharmacol* 2017. <https://pubmed.ncbi.nlm.nih.gov/27863186/> — pembrolizumab population PK: CL 0.22 L/d, Vc 3.48 L (PEM PK, P1-P2)

36. Stroh M et al. **Clinical Pharmacokinetics and Pharmacodynamics of Atezolizumab in Metastatic Urothelial Carcinoma.** *Clin Pharmacol Ther* 2017. <https://pubmed.ncbi.nlm.nih.gov/27981577/> — atezolizumab PK in mUC: CL 0.200 L/d, Vd 6.91 L, t1/2 27 d; no exposure-response (P3-P4)

37. Latchman Y et al. **PD-L2 is a second ligand for PD-1 and inhibits T cell activation.** *Nat Immunol* 2001. <https://pubmed.ncbi.nlm.nih.gov/11224527/> — PD-L2 is a second PD-1 ligand (F_PDL2; anti-PD-L1 leaves PD-L2 signalling)

38. Dong H et al. **Tumor-associated B7-H1 promotes T-cell apoptosis: a potential mechanism of immune evasion.** *Nat Med* 2002. <https://pubmed.ncbi.nlm.nih.gov/12091876/> — tumour B7-H1 (PD-L1) promotes T-cell apoptosis (exhaustion term K_EX)

39. Taube JM et al. **Colocalization of inflammatory response with B7-h1 expression in human melanocytic lesions supports an adaptive resistance mechanism of immune escape.** *Sci Transl Med* 2012. <https://pubmed.ncbi.nlm.nih.gov/22461641/> — IFN-gamma-driven adaptive PD-L1 expression (IFNG -> PDL1)

40. Wherry EJ et al. **Molecular and cellular insights into T cell exhaustion.** *Nat Rev Immunol* 2015. <https://pubmed.ncbi.nlm.nih.gov/26205583/> — T-cell exhaustion biology (TEX state)

41. Pauken KE et al. **Epigenetic stability of exhausted T cells limits durability of reinvigoration by PD-1 blockade.** *Science* 2016. <https://pubmed.ncbi.nlm.nih.gov/27789795/> — limited durability of reinvigoration of exhausted T cells (K_REV, KD_X)

42. Huang AC et al. **T-cell invigoration to tumour burden ratio associated with anti-PD-1 response.** *Nature* 2017. <https://pubmed.ncbi.nlm.nih.gov/28397821/> — reinvigoration-to-tumour-burden ratio predicts anti-PD-1 response (antigen term ANT)

43. Mariathasan S et al. **TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells.** *Nature* 2018. <https://pubmed.ncbi.nlm.nih.gov/29443960/> — TGF-beta / T-cell exclusion limits response to PD-L1 blockade in mUC (Treg/suppression, KIMM IIV)

## 6. Enfortumab vedotin

44. Challita-Eid PM et al. **Enfortumab Vedotin Antibody-Drug Conjugate Targeting Nectin-4 Is a Highly Potent Therapeutic Agent in Multiple Preclinical Cancer Models.** *Cancer Res* 2016. <https://pubmed.ncbi.nlm.nih.gov/27013195/> — Nectin-4 target biology, MMAE payload (EV kill via ADC concentration x EVS)

45. Rosenberg JE et al. **Pivotal Trial of Enfortumab Vedotin in Urothelial Carcinoma After Platinum and Anti-Programmed Death 1/Programmed Death Ligand 1 Therapy.** *J Clin Oncol* 2019. <https://pubmed.ncbi.nlm.nih.gov/31356140/> — EV-201: single-arm activity after platinum and PD-1/L1 (context)

46. Powles T et al. **Enfortumab Vedotin in Previously Treated Advanced Urothelial Carcinoma.** *N Engl J Med* 2021. <https://pubmed.ncbi.nlm.nih.gov/33577729/> — EV-301: ORR 40.6 % (C6); OS 12.88 vs 8.97, PFS 5.55 vs 3.71 months (H-EV1-4)

47. Powles T et al. **Enfortumab Vedotin and Pembrolizumab in Untreated Advanced Urothelial Cancer.** *N Engl J Med* 2024. <https://pubmed.ncbi.nlm.nih.gov/38446675/> — EV-302: EV + pembrolizumab PFS 12.5 vs 6.3, OS 31.5 vs 16.1 months (H-EVP1-4)

48. Tang M et al. **Clinical Pharmacology of the Antibody-Drug Conjugate Enfortumab Vedotin in Advanced Urothelial Carcinoma and Other Malignant Solid Tumors.** *Clin Pharmacokinet* 2024. <https://pubmed.ncbi.nlm.nih.gov/38609704/> — EV clinical pharmacology review: ADC and MMAE PK (EV PK, P5-P6)

49. Chudasama VL et al. **Evaluating the Impact of Enfortumab Vedotin Dose Modifications on Clinical Efficacy Using Tumor Growth Inhibition Modeling in Patients With Advanced Urothelial Cancer.** *J Clin Pharmacol* 2026. <https://pubmed.ncbi.nlm.nih.gov/42466532/> — EV population PK-TGI model: early dose intensity drives response (dose-response check)

50. Olson DJ et al. **Enfortumab vedotin induces immunogenic cell death and shows enhanced preclinical antitumor activity when combined with a PD-1 inhibitor.** *Cell Rep Med* 2026. <https://pubmed.ncbi.nlm.nih.gov/42685702/> — EV induces immunogenic cell death, synergy with PD-1 blockade (A_ICD)

## 7. Erdafitinib and FGFR

51. Perera TPS et al. **Discovery and Pharmacological Characterization of JNJ-42756493 (Erdafitinib), a Functionally Selective Small-Molecule FGFR Family Inhibitor.** *Mol Cancer Ther* 2017. <https://pubmed.ncbi.nlm.nih.gov/28341788/> — erdafitinib FGFR1-4 potency (IC50_FGFR)

52. Loriot Y et al. **Erdafitinib in Locally Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med* 2019. <https://pubmed.ncbi.nlm.nih.gov/31340094/> — BLC2001: ORR 40 % (C7), PFS 5.5, OS 13.8 months (H-ERD1-2)

53. Siefker-Radtke AO et al. **Efficacy and safety of erdafitinib in patients with locally advanced or metastatic urothelial carcinoma: long-term follow-up of a phase 2 study.** *Lancet Oncol* 2022. <https://pubmed.ncbi.nlm.nih.gov/35030333/> — BLC2001 long-term follow-up (context)

54. Loriot Y et al. **Erdafitinib or Chemotherapy in Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med* 2023. <https://pubmed.ncbi.nlm.nih.gov/37870920/> — THOR cohort 1: OS 12.1 vs 7.8, PFS 5.6 vs 2.7 months (H-ERD3-5)

55. Dosne AG et al. **Erdafitinib's effect on serum phosphate justifies its pharmacodynamically guided dosing in patients with cancer.** *CPT Pharmacometrics Syst Pharmacol* 2022. <https://pubmed.ncbi.nlm.nih.gov/34755484/> — erdafitinib PK-PD on serum phosphate: near-linear, near-maximal by day 14, 5.5 mg/dL up-titration rule (EC50_PI, C9, P8)

## 8. Tumour-dynamics and survival modelling

56. Simeoni M et al. **Predictive pharmacokinetic-pharmacodynamic modeling of tumor growth kinetics in xenograft models after administration of anticancer agents.** *Cancer Res* 2004. <https://pubmed.ncbi.nlm.nih.gov/14871843/> — Simeoni transit model of drug-damaged cells (TD1-TD3, KTR)

57. Claret L et al. **Model-based prediction of phase III overall survival in colorectal cancer on the basis of phase II tumor dynamics.** *J Clin Oncol* 2009. <https://pubmed.ncbi.nlm.nih.gov/19636014/> — tumour-size-driven survival model (TGI-OS structure)

58. Kerioui M et al. **Assessing the impact of organ-specific lesion dynamics on survival in patients with recurrent urothelial carcinoma treated with atezolizumab or chemotherapy.** *ESMO Open* 2022. <https://pubmed.ncbi.nlm.nih.gov/34954496/> — mUC lesion dynamics vs survival: +10 mm -> +5-12 % hazard (BETA_OS)

## Non-PubMed sources

- US prescribing information (Padcev, Balversa, Keytruda, Tecentriq): ADC Cmax ~28 µg/mL and MMAE Cmax ~5.5 ng/mL after 1.25 mg/kg; erdafitinib CL/F 0.362 L/h, t½ ~59 h, 99.8 % protein bound; pembrolizumab and atezolizumab steady-state troughs. Used for P-checks only.
