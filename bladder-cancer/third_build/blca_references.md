# Bladder Cancer (Urothelial Carcinoma) QSP Model — References

> **Rebuilt at validation 2026-12-13; v1 had 16/41 correct PMIDs.** Every entry below was regenerated from its PubMed record (E-utilities), so author, title, journal, year, volume and pages match the PMID; `python3 scripts/validate_refs.py bladder-cancer/blca_references.md` checks this. Each entry ends with a "Model use" note saying which model element, parameter or validation check it supports.

### What was wrong in v1

`validate_refs.py` flagged 25 of 41 v1 entries. One (#16 Lamm 2000, PMID 10737480) had the correct PMID and only a paraphrased title; the other 24 pointed to unrelated papers.

Corrected (paper exists, PMID fixed or replaced by the real paper):

- v1 #4 Antoni 2017 Eur Urol: 27447461 -> 27370177
- v1 #7 Lindgren 2012 PLoS One: 22761718 -> 22685613
- v1 #13 Tomlinson 2007 (cited title does not exist): 17069963 -> 17668422 (Tomlinson 2007 J Pathol, FGFR3 expression and prognosis)
- v1 #15 Siefker-Radtke 2023 J Clin Oncol (does not exist as cited): 37683134 -> 35030333 (Siefker-Radtke 2022 Lancet Oncol, BLC2001 long-term)
- v1 #16 Lamm 2000 J Urol: PMID 10737480 correct; title restored to the PubMed title
- v1 #19 Suttmann 2006 (cited title/journal do not exist): 16414129 -> 16912205 (Suttmann 2006 Cancer Res, neutrophils in BCG therapy)
- v1 #20 von der Maase 2000 J Clin Oncol: 11002408 -> 11001674
- v1 #28 Hoimes 2023 J Clin Oncol (EV-103): 36332134 -> 36041086
- v1 #29 Tagawa 2021 J Clin Oncol (TROPHY-U-01): 34010059 -> 33929895
- v1 #36 Necchi 2018 J Clin Oncol (PURE-01): 30199292 -> 30343614
- v1 #38 Gibiansky 2009 Expert Opin Drug Metab Toxicol: 19545210 -> 19505189
- v1 #40 Witjes 2021 Eur Urol (EAU MIBC): 33223099 -> 32360052
- v1 #41 Flaig 2020 JNCCN (NCCN): 32135421 -> 32135513

Removed (no matching paper found in PubMed; treated as fabricated or unrecoverable):

- v1 #9 Al-Ahmadie & Iyer 2020 J Clin Oncol "Genomics of bladder cancer" (PMID 32442058 is a psychiatry-teaching paper)
- v1 #11 Baris 2009 JNCI "Occupational exposure to chemicals ... by histologic subtype" (PMID 19141774 unrelated)
- v1 #12 Kellen 2007 Eur J Cancer Prev "Bladder cancer risk and the metabolic syndrome" (PMID 17297389 unrelated)
- v1 #22 Bajorin 2021 J Clin Oncol "dose-dense ... prior to nephroureterectomy" (PMID 34010046 unrelated)
- v1 #30 Rouanne 2018 Crit Rev Oncol Hematol (PMID 30097237 unrelated)
- v1 #31 Sfakianos 2021 JCI Insight (PMID 33836168 unrelated)
- v1 #32 Galsky 2020 JNCI tumour-immune microenvironment (PMID 31313816 unrelated)
- v1 #33 Garje 2020 J Oncol (PMID 32411196 unrelated)
- v1 #34 van Rhijn 2021 Nat Rev Dis Primers (PMID 34795274 unrelated)
- v1 #35 Lotan 2021 Eur Urol Oncol urinary biomarkers (PMID 33582113 unrelated)
- v1 #37 Lindauer 2010 enzastaurin PK-PD (PMID 19543898 unrelated)
- v1 #39 Aaronson 2003 BJU Int "Mathematical models in urological research" (PMID 12887480 unrelated)

The v1 entries that validated (Sung, Bray, Siegel, Knowles, Robertson, Sjödahl, Freedman, Loriot 2019, Böhle, Morales, von der Maase 2005, Bellmunt, Balar 2017, Powles 2018, Vuky, Powles 2021) are kept below.

---

## 1. Epidemiology and clinical overview (역학 및 임상 개요)

1. Sung H et al. **Global Cancer Statistics 2020: GLOBOCAN Estimates of Incidence and Mortality Worldwide for 36 Cancers in 185 Countries.** *CA Cancer J Clin.* 2021;71(3):209-249. [PMID: 33538338](https://pubmed.ncbi.nlm.nih.gov/33538338/)  
    Model use: GLOBOCAN 2020 incidence/mortality; patient-profile tab background.

2. Bray F et al. **Global cancer statistics 2018: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries.** *CA Cancer J Clin.* 2018;68(6):394-424. [PMID: 30207593](https://pubmed.ncbi.nlm.nih.gov/30207593/)  
    Model use: GLOBOCAN 2018 comparison of incidence trends (v1 entry retained).

3. Siegel RL et al. **Cancer statistics, 2023.** *CA Cancer J Clin.* 2023;73(1):17-48. [PMID: 36633525](https://pubmed.ncbi.nlm.nih.gov/36633525/)  
    Model use: US incidence and 5-year survival by stage; endpoint context (v1 retained).

4. Antoni S et al. **Bladder Cancer Incidence and Mortality: A Global Overview and Recent Trends.** *Eur Urol.* 2017;71(1):96-108. [PMID: 27370177](https://pubmed.ncbi.nlm.nih.gov/27370177/)  
    Model use: global incidence/mortality trends and male:female ratio used in the patient-profile defaults.

5. Kamat AM et al. **Bladder cancer.** *Lancet.* 2016;388(10061):2796-2810. [PMID: 27345655](https://pubmed.ncbi.nlm.nih.gov/27345655/)  
    Model use: disease overview (NMIBC vs MIBC split ~75/25, recurrence/progression) for the mechanistic-map clinical cluster.

6. Freedman ND et al. **Association between smoking and risk of bladder cancer among men and women.** *JAMA.* 2011;306(7):737-45. [PMID: 21846855](https://pubmed.ncbi.nlm.nih.gov/21846855/)  
    Model use: smoking attributable fraction; smoking-status covariate on baseline mutational/immune load.

---

## 2. Molecular pathogenesis and subtypes (분자 병태생리)

7. Knowles MA et al. **Molecular biology of bladder cancer: new insights into pathogenesis and clinical diversity.** *Nat Rev Cancer.* 2015;15(1):25-41. [PMID: 25533674](https://pubmed.ncbi.nlm.nih.gov/25533674/)  
    Model use: two-pathway model (FGFR3-driven papillary vs TP53/RB1-driven invasive) structuring the tumour-biology cluster.

8. Robertson AG et al. **Comprehensive Molecular Characterization of Muscle-Invasive Bladder Cancer.** *Cell.* 2017;171(3):540-556.e25. [PMID: 28988769](https://pubmed.ncbi.nlm.nih.gov/28988769/)  
    Model use: TCGA MIBC: FGFR3 alteration ~15% in MIBC, luminal-papillary subtype; FGFR3+ patient fraction.

9. Lindgren D et al. **Integrated genomic and gene expression profiling identifies two major genomic circuits in urothelial carcinoma.** *PLoS One.* 2012;7(6):e38863. [PMID: 22685613](https://pubmed.ncbi.nlm.nih.gov/22685613/)  
    Model use: FGFR3/CCND1 vs E2F3/RB1 genomic circuits; branch logic of the oncogenic signalling nodes.

10. Sjödahl G et al. **A molecular taxonomy for urothelial carcinoma.** *Clin Cancer Res.* 2012;18(12):3377-86. [PMID: 22553347](https://pubmed.ncbi.nlm.nih.gov/22553347/)  
    Model use: Lund molecular taxonomy (urobasal/genomically unstable); subtype labels on the map.

---

## 3. FGFR3 signalling (FGFR3 신호 전달)

11. Tomlinson DC et al. **FGFR3 protein expression and its relationship to mutation status and prognostic variables in bladder cancer.** *J Pathol.* 2007;213(1):91-8. [PMID: 17668422](https://pubmed.ncbi.nlm.nih.gov/17668422/)  
    Model use: FGFR3 protein overexpression in both NMIBC and MIBC and its link to mutation status, stage and grade; FGFR3-driven proliferation term.

12. Perera TPS et al. **Discovery and Pharmacological Characterization of JNJ-42756493 (Erdafitinib), a Functionally Selective Small-Molecule FGFR Family Inhibitor.** *Mol Cancer Ther.* 2017;16(6):1010-1020. [PMID: 28341788](https://pubmed.ncbi.nlm.nih.gov/28341788/)  
    Model use: erdafitinib pan-FGFR IC50 (low nM) and selectivity; FGFR inhibition Emax/IC50 prior.

---

## 4. Tumour immunology and the PD-1/PD-L1 axis (종양 면역 및 PD-1/PD-L1)

13. Chen DS et al. **Oncology meets immunology: the cancer-immunity cycle.** *Immunity.* 2013;39(1):1-10. [PMID: 23890059](https://pubmed.ncbi.nlm.nih.gov/23890059/)  
    Model use: cancer-immunity cycle: antigen release -> DC priming -> T-cell infiltration -> killing; skeleton of the immune ODE chain.

14. Keir ME et al. **PD-1 and its ligands in tolerance and immunity.** *Annu Rev Immunol.* 2008;26:677-704. [PMID: 18173375](https://pubmed.ncbi.nlm.nih.gov/18173375/)  
    Model use: PD-1/PD-L1 inhibitory signalling on effector T cells; PD-1 engagement suppresses T-cell kill rate.

15. Garcia-Diaz A et al. **Interferon Receptor Signaling Pathways Regulating PD-L1 and PD-L2 Expression.** *Cell Rep.* 2017;19(6):1189-1201. [PMID: 28494868](https://pubmed.ncbi.nlm.nih.gov/28494868/)  
    Model use: IFN-gamma -> JAK1/2 -> STAT1/IRF1 -> PD-L1 induction; adaptive PD-L1 upregulation term driven by effector T cells.

16. Mariathasan S et al. **TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells.** *Nature.* 2018;554(7693):544-548. [PMID: 29443960](https://pubmed.ncbi.nlm.nih.gov/29443960/)  
    Model use: IMvigor210 biomarker study: TGF-beta/stromal signature excludes CD8 T cells and lowers response; TGF-beta exclusion term and immune-phenotype covariates.

---

## 5. Chemotherapy and ADC immunomodulation (항암화학요법·ADC 면역조절)

17. Suzuki E et al. **Gemcitabine selectively eliminates splenic Gr-1+/CD11b+ myeloid suppressor cells in tumor-bearing animals and enhances antitumor immune activity.** *Clin Cancer Res.* 2005;11(18):6713-21. [PMID: 16166452](https://pubmed.ncbi.nlm.nih.gov/16166452/)  
    Model use: gemcitabine selectively depletes MDSCs; MDSC kill term driven by gemcitabine concentration.

18. Müller P et al. **Microtubule-depolymerizing agents used in antibody-drug conjugates induce antitumor immunity by stimulation of dendritic cells.** *Cancer Immunol Res.* 2014;2(8):741-55. [PMID: 24916470](https://pubmed.ncbi.nlm.nih.gov/24916470/)  
    Model use: MMAE/auristatin payloads activate dendritic cells (immunogenic cell death); EV-induced DC activation term supporting EV+pembrolizumab synergy.

---

## 6. BCG immunotherapy and NMIBC (BCG 면역요법)

19. Morales A et al. **Intracavitary Bacillus Calmette-Guerin in the treatment of superficial bladder tumors.** *J Urol.* 1976;116(2):180-3. [PMID: 820877](https://pubmed.ncbi.nlm.nih.gov/820877/)  
    Model use: original intravesical BCG regimen (6 weekly instillations); BCG induction schedule.

20. Redelman-Sidi G et al. **The mechanism of action of BCG therapy for bladder cancer--a current perspective.** *Nat Rev Urol.* 2014;11(3):153-62. [PMID: 24492433](https://pubmed.ncbi.nlm.nih.gov/24492433/)  
    Model use: BCG attachment via fibronectin, internalisation, cytokine/neutrophil/T-cell cascade; BCG module structure.

21. Biot C et al. **Preexisting BCG-specific T cells improve intravesical immunotherapy for bladder cancer.** *Sci Transl Med.* 2012;4(137):137ra72. [PMID: 22674550](https://pubmed.ncbi.nlm.nih.gov/22674550/)  
    Model use: pre-existing BCG-specific T cells (PPD positivity) enhance response; BCG-immunity covariate.

22. Suttmann H et al. **Neutrophil granulocytes are required for effective Bacillus Calmette-Guérin immunotherapy of bladder cancer and orchestrate local immune responses.** *Cancer Res.* 2006;66(16):8250-7. [PMID: 16912205](https://pubmed.ncbi.nlm.nih.gov/16912205/)  
    Model use: neutrophils (TRAIL) required for BCG efficacy and recruit T cells; neutrophil compartment in BCG cascade (corrected v1 #19).

23. Lamm DL et al. **Maintenance bacillus Calmette-Guerin immunotherapy for recurrent TA, T1 and carcinoma in situ transitional cell carcinoma of the bladder: a randomized Southwest Oncology Group Study.** *J Urol.* 2000;163(4):1124-9. [PMID: 10737480](https://pubmed.ncbi.nlm.nih.gov/10737480/)  
    Model use: SWOG 8507 maintenance BCG: median RFS 76.8 vs 35.7 months; NMIBC recurrence calibration target.

24. Sylvester RJ et al. **Intravesical bacillus Calmette-Guerin reduces the risk of progression in patients with superficial bladder cancer: a meta-analysis of the published results of randomized clinical trials.** *J Urol.* 2002;168(5):1964-70. [PMID: 12394686](https://pubmed.ncbi.nlm.nih.gov/12394686/)  
    Model use: EORTC meta-analysis: BCG reduces progression by 27% (37% with maintenance); progression hazard calibration.

25. Böhle A et al. **Intravesical bacille Calmette-Guérin versus mitomycin C in superficial bladder cancer: formal meta-analysis of comparative studies on tumor progression.** *Urology.* 2004;63(4):682-6; discussion 686-7. [PMID: 15072879](https://pubmed.ncbi.nlm.nih.gov/15072879/)  
    Model use: BCG vs mitomycin C progression meta-analysis; comparator scenario (v1 retained).

---

## 7. Cytotoxic chemotherapy trials (항암화학요법 임상시험)

26. von der Maase H et al. **Gemcitabine and cisplatin versus methotrexate, vinblastine, doxorubicin, and cisplatin in advanced or metastatic bladder cancer: results of a large, randomized, multinational, multicenter, phase III study.** *J Clin Oncol.* 2000;18(17):3068-77. [PMID: 11001674](https://pubmed.ncbi.nlm.nih.gov/11001674/)  
    Model use: GC vs MVAC: median OS 13.8 vs 14.8 months, ORR 49% vs 46%; first-line GC scenario calibration (corrected v1 #20).

27. von der Maase H et al. **Long-term survival results of a randomized trial comparing gemcitabine plus cisplatin, with methotrexate, vinblastine, doxorubicin, plus cisplatin in patients with bladder cancer.** *J Clin Oncol.* 2005;23(21):4602-8. [PMID: 16034041](https://pubmed.ncbi.nlm.nih.gov/16034041/)  
    Model use: 5-year OS 13.0% (GC) vs 15.3% (MVAC); long-term tail of the OS model (v1 retained).

28. De Santis M et al. **Randomized phase II/III trial assessing gemcitabine/carboplatin and methotrexate/carboplatin/vinblastine in patients with advanced urothelial cancer who are unfit for cisplatin-based chemotherapy: EORTC study 30986.** *J Clin Oncol.* 2012;30(2):191-9. [PMID: 22162575](https://pubmed.ncbi.nlm.nih.gov/22162575/)  
    Model use: EORTC 30986 gemcitabine/carboplatin in cisplatin-unfit: ORR 41%, median OS 9.3 months; carboplatin scenario calibration.

29. Galsky MD et al. **A consensus definition of patients with metastatic urothelial carcinoma who are unfit for cisplatin-based chemotherapy.** *Lancet Oncol.* 2011;12(3):211-4. [PMID: 21376284](https://pubmed.ncbi.nlm.nih.gov/21376284/)  
    Model use: consensus criteria for cisplatin-ineligibility (ECOG 2, CrCl <60 mL/min, etc.); patient-profile eligibility switch.

---

## 8. Checkpoint inhibitors after platinum (2차 면역관문억제제)

30. Rosenberg JE et al. **Atezolizumab in patients with locally advanced and metastatic urothelial carcinoma who have progressed following treatment with platinum-based chemotherapy: a single-arm, multicentre, phase 2 trial.** *Lancet.* 2016;387(10031):1909-20. [PMID: 26952546](https://pubmed.ncbi.nlm.nih.gov/26952546/)  
    Model use: IMvigor210 cohort 2: ORR 15% overall, 26% IC2/3; second-line atezolizumab calibration and PD-L1 IC strata.

31. Bellmunt J et al. **Pembrolizumab as Second-Line Therapy for Advanced Urothelial Carcinoma.** *N Engl J Med.* 2017;376(11):1015-1026. [PMID: 28212060](https://pubmed.ncbi.nlm.nih.gov/28212060/)  
    Model use: KEYNOTE-045: median OS 10.3 vs 7.4 months, ORR 21.1%; second-line pembrolizumab calibration.

32. Powles T et al. **Atezolizumab versus chemotherapy in patients with platinum-treated locally advanced or metastatic urothelial carcinoma (IMvigor211): a multicentre, open-label, phase 3 randomised controlled trial.** *Lancet.* 2018;391(10122):748-757. [PMID: 29268948](https://pubmed.ncbi.nlm.nih.gov/29268948/)  
    Model use: IMvigor211: atezolizumab vs chemotherapy, median OS 11.1 vs 10.6 months in IC2/3; negative-trial validation check.

---

## 9. First-line and maintenance immunotherapy (1차·유지 면역요법)

33. Balar AV et al. **Atezolizumab as first-line treatment in cisplatin-ineligible patients with locally advanced and metastatic urothelial carcinoma: a single-arm, multicentre, phase 2 trial.** *Lancet.* 2017;389(10064):67-76. [PMID: 27939400](https://pubmed.ncbi.nlm.nih.gov/27939400/)  
    Model use: IMvigor210 cohort 1 (cisplatin-ineligible): ORR 23%, median OS 15.9 months; first-line atezolizumab calibration.

34. Balar AV et al. **First-line pembrolizumab in cisplatin-ineligible patients with locally advanced and unresectable or metastatic urothelial cancer (KEYNOTE-052): a multicentre, single-arm, phase 2 study.** *Lancet Oncol.* 2017;18(11):1483-1492. [PMID: 28967485](https://pubmed.ncbi.nlm.nih.gov/28967485/)  
    Model use: KEYNOTE-052: ORR 24%, 38% in CPS>=10; first-line pembrolizumab calibration.

35. Vuky J et al. **Long-Term Outcomes in KEYNOTE-052: Phase II Study Investigating First-Line Pembrolizumab in Cisplatin-Ineligible Patients With Locally Advanced or Metastatic Urothelial Cancer.** *J Clin Oncol.* 2020;38(23):2658-2666. [PMID: 32552471](https://pubmed.ncbi.nlm.nih.gov/32552471/)  
    Model use: KEYNOTE-052 long-term: ORR 28.6%, median DOR 30.1 months; durable-response tail (v1 retained).

36. Powles T et al. **Avelumab Maintenance Therapy for Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med.* 2020;383(13):1218-1230. [PMID: 32945632](https://pubmed.ncbi.nlm.nih.gov/32945632/)  
    Model use: JAVELIN Bladder 100: median OS 21.4 vs 14.3 months (HR 0.69); avelumab maintenance scenario calibration.

37. Galsky MD et al. **Atezolizumab with or without chemotherapy in metastatic urothelial cancer (IMvigor130): a multicentre, randomised, placebo-controlled phase 3 trial.** *Lancet.* 2020;395(10236):1547-1557. [PMID: 32416780](https://pubmed.ncbi.nlm.nih.gov/32416780/)  
    Model use: IMvigor130: atezolizumab + platinum/gemcitabine PFS 8.2 vs 6.3 months; chemo-IO combination validation.

38. Powles T et al. **Pembrolizumab alone or combined with chemotherapy versus chemotherapy as first-line therapy for advanced urothelial carcinoma (KEYNOTE-361): a randomised, open-label, phase 3 trial.** *Lancet Oncol.* 2021;22(7):931-945. [PMID: 34051178](https://pubmed.ncbi.nlm.nih.gov/34051178/)  
    Model use: KEYNOTE-361: pembrolizumab + chemotherapy did not improve OS; negative combination validation check.

39. van der Heijden MS et al. **Nivolumab plus Gemcitabine-Cisplatin in Advanced Urothelial Carcinoma.** *N Engl J Med.* 2023;389(19):1778-1789. [PMID: 37870949](https://pubmed.ncbi.nlm.nih.gov/37870949/)  
    Model use: CheckMate 901: nivolumab + GC median OS 21.7 vs 18.9 months; cisplatin-IO combination validation.

40. Necchi A et al. **Pembrolizumab as Neoadjuvant Therapy Before Radical Cystectomy in Patients With Muscle-Invasive Urothelial Bladder Carcinoma (PURE-01): An Open-Label, Single-Arm, Phase II Study.** *J Clin Oncol.* 2018;36(34):3353-3360. [PMID: 30343614](https://pubmed.ncbi.nlm.nih.gov/30343614/)  
    Model use: PURE-01 neoadjuvant pembrolizumab: pCR 42%; perioperative scenario and PD-L1/TMB biomarker link (corrected v1 #36).

---

## 10. Antibody-drug conjugates (항체-약물 복합체)

41. Challita-Eid PM et al. **Enfortumab Vedotin Antibody-Drug Conjugate Targeting Nectin-4 Is a Highly Potent Therapeutic Agent in Multiple Preclinical Cancer Models.** *Cancer Res.* 2016;76(10):3003-13. [PMID: 27013195](https://pubmed.ncbi.nlm.nih.gov/27013195/)  
    Model use: Nectin-4 expression in ~83% of urothelial tumours; EV binding, internalisation and MMAE release parameters.

42. Rosenberg JE et al. **Pivotal Trial of Enfortumab Vedotin in Urothelial Carcinoma After Platinum and Anti-Programmed Death 1/Programmed Death Ligand 1 Therapy.** *J Clin Oncol.* 2019;37(29):2592-2600. [PMID: 31356140](https://pubmed.ncbi.nlm.nih.gov/31356140/)  
    Model use: EV-201 cohort 1: ORR 44%, CR 12% after platinum and PD-1/L1; EV single-agent calibration.

43. Powles T et al. **Enfortumab Vedotin in Previously Treated Advanced Urothelial Carcinoma.** *N Engl J Med.* 2021;384(12):1125-1135. [PMID: 33577729](https://pubmed.ncbi.nlm.nih.gov/33577729/)  
    Model use: EV-301: median OS 12.88 vs 8.97 months (HR 0.70); EV vs chemotherapy scenario calibration.

44. Hoimes CJ et al. **Enfortumab Vedotin Plus Pembrolizumab in Previously Untreated Advanced Urothelial Cancer.** *J Clin Oncol.* 2023;41(1):22-31. [PMID: 36041086](https://pubmed.ncbi.nlm.nih.gov/36041086/)  
    Model use: EV-103 dose escalation/cohort A: EV + pembrolizumab ORR 73%; combination calibration (corrected v1 #28).

45. Powles T et al. **Enfortumab Vedotin and Pembrolizumab in Untreated Advanced Urothelial Cancer.** *N Engl J Med.* 2024;390(10):875-888. [PMID: 38446675](https://pubmed.ncbi.nlm.nih.gov/38446675/)  
    Model use: EV-302: EV + pembrolizumab median OS 31.5 vs 16.1 months, PFS 12.5 vs 6.3; primary first-line combination calibration.

46. Tagawa ST et al. **TROPHY-U-01: A Phase II Open-Label Study of Sacituzumab Govitecan in Patients With Metastatic Urothelial Carcinoma Progressing After Platinum-Based Chemotherapy and Checkpoint Inhibitors.** *J Clin Oncol.* 2021;39(22):2474-2485. [PMID: 33929895](https://pubmed.ncbi.nlm.nih.gov/33929895/)  
    Model use: TROPHY-U-01 cohort 1: sacituzumab govitecan ORR 27%; TROP2-ADC alternative scenario (corrected v1 #29).

---

## 11. FGFR inhibitor trials (FGFR 억제제 임상시험)

47. Loriot Y et al. **Erdafitinib in Locally Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med.* 2019;381(4):338-348. [PMID: 31340094](https://pubmed.ncbi.nlm.nih.gov/31340094/)  
    Model use: BLC2001: erdafitinib ORR 40%, median PFS 5.5 months; FGFR-altered scenario calibration.

48. Siefker-Radtke AO et al. **Efficacy and safety of erdafitinib in patients with locally advanced or metastatic urothelial carcinoma: long-term follow-up of a phase 2 study.** *Lancet Oncol.* 2022;23(2):248-258. [PMID: 35030333](https://pubmed.ncbi.nlm.nih.gov/35030333/)  
    Model use: BLC2001 long-term follow-up: ORR 40%, median OS 11.3 months at 8 mg/day with uptitration; long-term FGFR scenario check.

49. Loriot Y et al. **Erdafitinib or Chemotherapy in Advanced or Metastatic Urothelial Carcinoma.** *N Engl J Med.* 2023;389(21):1961-1971. [PMID: 37870920](https://pubmed.ncbi.nlm.nih.gov/37870920/)  
    Model use: THOR cohort 1: erdafitinib vs chemotherapy median OS 12.1 vs 7.8 months; FGFR scenario validation.

---

## 12. Pharmacokinetics (약동학)

50. Abbruzzese JL et al. **A phase I clinical, plasma, and cellular pharmacology study of gemcitabine.** *J Clin Oncol.* 1991;9(3):491-8. [PMID: 1999720](https://pubmed.ncbi.nlm.nih.gov/1999720/)  
    Model use: gemcitabine plasma half-life (short, ~8-17 min) and intracellular dFdCTP accumulation; gemcitabine PK and active-metabolite compartments.

51. Urien S et al. **Population pharmacokinetics of total and unbound plasma cisplatin in adult patients.** *Br J Clin Pharmacol.* 2004;57(6):756-63. [PMID: 15151521](https://pubmed.ncbi.nlm.nih.gov/15151521/)  
    Model use: population PK of total and unbound plasma cisplatin; ultrafilterable cisplatin clearance and protein-binding rate.

52. Calvert AH et al. **Carboplatin dosage: prospective evaluation of a simple formula based on renal function.** *J Clin Oncol.* 1989;7(11):1748-56. [PMID: 2681557](https://pubmed.ncbi.nlm.nih.gov/2681557/)  
    Model use: Calvert formula dose = AUC x (GFR + 25); carboplatin dosing from the patient-profile GFR.

53. Bruno R et al. **A population pharmacokinetic model for docetaxel (Taxotere): model building and validation.** *J Pharmacokinet Biopharm.* 1996;24(2):153-72. [PMID: 8875345](https://pubmed.ncbi.nlm.nih.gov/8875345/)  
    Model use: docetaxel 3-compartment population PK with covariates (AAG, albumin, hepatic function); second-line taxane PK.

54. Patnaik A et al. **Phase I Study of Pembrolizumab (MK-3475; Anti-PD-1 Monoclonal Antibody) in Patients with Advanced Solid Tumors.** *Clin Cancer Res.* 2015;21(19):4286-93. [PMID: 25977344](https://pubmed.ncbi.nlm.nih.gov/25977344/)  
    Model use: pembrolizumab phase 1: dose-independent PK and PD-1 receptor occupancy saturation above 1 mg/kg; occupancy EC50 prior.

55. Ahamadi M et al. **Model-Based Characterization of the Pharmacokinetics of Pembrolizumab: A Humanized Anti-PD-1 Monoclonal Antibody in Advanced Solid Tumors.** *CPT Pharmacometrics Syst Pharmacol.* 2017;6(1):49-57. [PMID: 27863186](https://pubmed.ncbi.nlm.nih.gov/27863186/)  
    Model use: pembrolizumab 2-compartment popPK with time-varying CL (CL ~0.2 L/day, Vc ~3.5 L, t1/2 ~26 days); pembrolizumab PK compartments.

56. Stroh M et al. **Clinical Pharmacokinetics and Pharmacodynamics of Atezolizumab in Metastatic Urothelial Carcinoma.** *Clin Pharmacol Ther.* 2017;102(2):305-312. [PMID: 27981577](https://pubmed.ncbi.nlm.nih.gov/27981577/)  
    Model use: atezolizumab PK/PD in mUC: linear 2-compartment PK, no exposure-response for ORR/OS; atezolizumab PK compartments.

57. Wilkins JJ et al. **Time-Varying Clearance and Impact of Disease State on the Pharmacokinetics of Avelumab in Merkel Cell Carcinoma and Urothelial Carcinoma.** *CPT Pharmacometrics Syst Pharmacol.* 2019;8(6):415-427. [PMID: 30980481](https://pubmed.ncbi.nlm.nih.gov/30980481/)  
    Model use: avelumab time-varying CL and disease-state effect in UC; avelumab maintenance PK.

58. Dosne AG et al. **Erdafitinib's effect on serum phosphate justifies its pharmacodynamically guided dosing in patients with cancer.** *CPT Pharmacometrics Syst Pharmacol.* 2022;11(5):569-580. [PMID: 34755484](https://pubmed.ncbi.nlm.nih.gov/34755484/)  
    Model use: erdafitinib PK and serum phosphate PD (uptitration to 9 mg if phosphate <5.5 mg/dL); erdafitinib PK and hyperphosphataemia biomarker.

59. Zuo P et al. **Population Pharmacokinetic Modeling and Exposure-Response Analysis for the Antibody-Drug Conjugate Enfortumab Vedotin in Locally Advanced or Metastatic Urothelial Carcinoma.** *Clin Pharmacol Ther.* 2024;116(5):1278-1288. [PMID: 39039635](https://pubmed.ncbi.nlm.nih.gov/39039635/)  
    Model use: enfortumab vedotin ADC and free-MMAE popPK, exposure-response for ORR/PFS and toxicity; EV/MMAE PK compartments.

60. Gibiansky L et al. **Target-mediated drug disposition model: approximations, identifiability of model parameters and applications to the population pharmacokinetic-pharmacodynamic modeling of biologics.** *Expert Opin Drug Metab Toxicol.* 2009;5(7):803-12. [PMID: 19505189](https://pubmed.ncbi.nlm.nih.gov/19505189/)  
    Model use: TMDD approximations (QSS/Michaelis-Menten) used for the antibody-target binding equations (corrected v1 #38).

---

## 13. Pharmacometric PD: myelosuppression and tumour dynamics (약력학·종양 동역학 모델)

61. Friberg LE et al. **Model of chemotherapy-induced myelosuppression with parameter consistency across drugs.** *J Clin Oncol.* 2002;20(24):4713-21. [PMID: 12488418](https://pubmed.ncbi.nlm.nih.gov/12488418/)  
    Model use: semi-physiological myelosuppression model (prolif -> 3 transit -> circulating, MTT ~125 h, gamma feedback); neutrophil compartments.

62. Claret L et al. **Model-based prediction of phase III overall survival in colorectal cancer on the basis of phase II tumor dynamics.** *J Clin Oncol.* 2009;27(25):4103-8. [PMID: 19636014](https://pubmed.ncbi.nlm.nih.gov/19636014/)  
    Model use: tumour-size (TGI) model linked to OS; structure of the tumour-size-to-survival link.

63. Stein WD et al. **Tumor regression and growth rates determined in five intramural NCI prostate cancer trials: the growth rate constant as an indicator of therapeutic efficacy.** *Clin Cancer Res.* 2011;17(4):907-17. [PMID: 21106727](https://pubmed.ncbi.nlm.nih.gov/21106727/)  
    Model use: growth-rate constant (g) and regression (d) from tumour measurements; tumour-kinetics parameterisation.

64. Bruno R et al. **Progress and Opportunities to Advance Clinical Cancer Therapeutics Using Tumor Dynamic Models.** *Clin Cancer Res.* 2020;26(8):1787-1795. [PMID: 31871299](https://pubmed.ncbi.nlm.nih.gov/31871299/)  
    Model use: review of tumour dynamic models (TGI-OS) for clinical development; overall TGI-OS framework.

65. Chan P et al. **Prediction of overall survival in patients across solid tumors following atezolizumab treatments: A tumor growth inhibition-overall survival modeling framework.** *CPT Pharmacometrics Syst Pharmacol.* 2021;10(10):1171-1182. [PMID: 34270868](https://pubmed.ncbi.nlm.nih.gov/34270868/)  
    Model use: atezolizumab TGI-OS across solid tumours incl. urothelial (IMvigor210/211); TGI-OS link calibration for checkpoint scenarios.

---

## 14. Response criteria and clinical guidelines (반응평가·진료지침)

66. Eisenhauer EA et al. **New response evaluation criteria in solid tumours: revised RECIST guideline (version 1.1).** *Eur J Cancer.* 2009;45(2):228-47. [PMID: 19097774](https://pubmed.ncbi.nlm.nih.gov/19097774/)  
    Model use: RECIST 1.1 thresholds (PR -30%, PD +20%); response classification in the clinical-endpoint tab.

67. Witjes JA et al. **European Association of Urology Guidelines on Muscle-invasive and Metastatic Bladder Cancer: Summary of the 2020 Guidelines.** *Eur Urol.* 2021;79(1):82-104. [PMID: 32360052](https://pubmed.ncbi.nlm.nih.gov/32360052/)  
    Model use: EAU MIBC/metastatic guideline 2020: treatment sequencing for scenarios (corrected v1 #40).

68. Babjuk M et al. **European Association of Urology Guidelines on Non-muscle-invasive Bladder Cancer (Ta, T1, and Carcinoma in Situ).** *Eur Urol.* 2022;81(1):75-94. [PMID: 34511303](https://pubmed.ncbi.nlm.nih.gov/34511303/)  
    Model use: EAU NMIBC guideline: risk groups and BCG schedules for the NMIBC scenario.

69. Flaig TW et al. **Bladder Cancer, Version 3.2020, NCCN Clinical Practice Guidelines in Oncology.** *J Natl Compr Canc Netw.* 2020;18(3):329-354. [PMID: 32135513](https://pubmed.ncbi.nlm.nih.gov/32135513/)  
    Model use: NCCN bladder cancer v3.2020: systemic-therapy options and cisplatin-eligibility (corrected v1 #41).

## 15. Calibration sources added during model fitting (보정 근거 추가)

70. Sylvester RJ et al. **Predicting recurrence and progression in individual patients with stage Ta T1 bladder cancer using EORTC risk tables: a combined analysis of 2596 patients from seven EORTC trials.** *Eur Urol.* 2006;49(3):466-5. [PMID: 16442208](https://pubmed.ncbi.nlm.nih.gov/16442208/)  
    Model use: no-BCG high-risk recurrence 61 % at 1 y (fitted HR0) and 78 % at 5 y (held-out check H41).

71. Stadler WM et al. **Phase II study of single-agent gemcitabine in previously untreated patients with metastatic urothelial cancer.** *J Clin Oncol.* 1997;15(11):3394-8. [PMID: 9363871](https://pubmed.ncbi.nlm.nih.gov/9363871/)  
    Model use: single-agent gemcitabine ORR 28 % (fitted kGEM); median PFS 20 weeks and OS 54 weeks (held-out H42-H43).

### Prescribing information (not in PubMed; PK checks only)

- PADCEV (enfortumab vedotin-ejfv) US prescribing information, section 12.3: ADC Cmax 28 µg/mL, CL 0.11 L/h, t½ 3.6 d; MMAE Cmax 5.5 ng/mL, CL 2.11 L/h (checks P7-P9). <https://dailymed.nlm.nih.gov/dailymed/search.cfm?query=padcev>
- BALVERSA (erdafitinib) US prescribing information, section 12.3: 8 mg QD steady state Cmax 1,399 ng/mL, Cmin 936 ng/mL, AUC24 29,268 ng·h/mL, t½ 59 h (checks P10-P11). <https://dailymed.nlm.nih.gov/dailymed/search.cfm?query=balversa>
- BAVENCIO (avelumab) US prescribing information, section 12.3: CL 0.59 L/day, Vss 4.72 L, t½ 6.1 d (check P6). <https://dailymed.nlm.nih.gov/dailymed/search.cfm?query=bavencio>
- GEMZAR (gemcitabine) US prescribing information, section 12.3: Vd 50 L/m², t½ 42-94 min for short infusions (check P15). <https://dailymed.nlm.nih.gov/dailymed/search.cfm?query=gemzar>
