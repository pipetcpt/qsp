# Chronic Hepatitis B (CHB) — QSP model references

> Rebuilt 2026-12-14 during validation (v2). Every author/title/journal/year field below was generated from the PubMed
> `esummary` record of the linked PMID; `python3 scripts/validate_refs.py chronic-hepatitis-b/chb_references.md` verifies all of them.
> Role: **Calibration** = used to fit a parameter (chb_calibrate.R); **Test anchor** = held-out comparison in chb_validate.R;
> **PK** = PK parameter source; **Background** = structure/narrative. v1's list (55 entries) had 46 wrong or missing PMIDs — see the validation report.

## 1. Epidemiology, natural history and guidelines

1. Polaris Observatory Collaborators. Global prevalence, treatment, and prevention of hepatitis B virus infection in 2016: a modelling study. *Lancet Gastroenterol Hepatol*. 2018. [PMID: 29599078](https://pubmed.ncbi.nlm.nih.gov/29599078/)  
   **Background** — Global prevalence and treatment coverage of HBV

2. Terrault NA et al. Update on prevention, diagnosis, and treatment of chronic hepatitis B: AASLD 2018 hepatitis B guidance. *Hepatology*. 2018. [PMID: 29405329](https://pubmed.ncbi.nlm.nih.gov/29405329/)  
   **Background** — AASLD 2018 guidance: treatment indications, NUC/Peg-IFN endpoints

3. European Association for the Study of the Liver. EASL 2017 Clinical Practice Guidelines on the management of hepatitis B virus infection. *J Hepatol*. 2017. [PMID: 28427875](https://pubmed.ncbi.nlm.nih.gov/28427875/)  
   **Background** — EASL 2017 guideline: phases of infection, endpoints, HBsAg loss <0.05 IU/mL

4. Chen CJ et al. Hepatitis B virus DNA levels and outcomes in chronic hepatitis B. *Hepatology*. 2009. [PMID: 19399801](https://pubmed.ncbi.nlm.nih.gov/19399801/)  
   **Background** — HBV DNA level as a driver of outcomes (REVEAL synthesis)

5. Revill PA et al. A global scientific strategy to cure hepatitis B. *Lancet Gastroenterol Hepatol*. 2019. [PMID: 30981686](https://pubmed.ncbi.nlm.nih.gov/30981686/)  
   **Background** — Functional-cure definitions and the cure strategy

## 2. HBV virology: entry, cccDNA, integration, HBV RNA

6. Yan H et al. Sodium taurocholate cotransporting polypeptide is a functional receptor for human hepatitis B and D virus. *Elife*. 2012. [PMID: 23150796](https://pubmed.ncbi.nlm.nih.gov/23150796/)  
   **Background** — NTCP is the entry receptor (map: entry cluster)

7. Seeger C et al. Molecular biology of hepatitis B virus infection. *Virology*. 2015. [PMID: 25759099](https://pubmed.ncbi.nlm.nih.gov/25759099/)  
   **Background** — HBV life cycle: cccDNA, pgRNA, reverse transcription, capsid recycling

8. Nassal M. HBV cccDNA: viral persistence reservoir and key obstacle for a cure of chronic hepatitis B. *Gut*. 2015. [PMID: 26048673](https://pubmed.ncbi.nlm.nih.gov/26048673/)  
   **Background** — cccDNA as the persistence reservoir

9. Lucifora J et al. Specific and nonhepatotoxic degradation of nuclear hepatitis B virus cccDNA. *Science*. 2014. [PMID: 24557838](https://pubmed.ncbi.nlm.nih.gov/24557838/)  
   **Background** — Non-cytolytic cccDNA degradation by IFN-a/LTbR (map: IFN effect on cccDNA)

10. Allweiss L et al. Proliferation of primary human hepatocytes and prevention of hepatitis B virus reinfection efficiently deplete nuclear cccDNA in vivo. *Gut*. 2018. [PMID: 28428345](https://pubmed.ncbi.nlm.nih.gov/28428345/)  
   **Background** — Hepatocyte proliferation depletes cccDNA (structure: per-cell cccDNA loss)

11. Wooddell CI et al. RNAi-based treatment of chronically infected patients and chimpanzees reveals that integrated hepatitis B virus DNA is a source of HBsAg. *Sci Transl Med*. 2017. [PMID: 28954926](https://pubmed.ncbi.nlm.nih.gov/28954926/)  
   **Calibration** — Integrated HBV DNA is a major HBsAg source, esp. HBeAg-negative (FC split; FC=0.10 for HBeAg-)

12. Volz T et al. Impaired intrahepatic hepatitis B virus productivity contributes to low viremia in most HBeAg-negative patients. *Gastroenterology*. 2007. [PMID: 17854594](https://pubmed.ncbi.nlm.nih.gov/17854594/)  
   **Background** — Lower intrahepatic productivity in HBeAg-negative CHB (cohort I0, LV0)

13. Wang J et al. Serum hepatitis B virus RNA is encapsidated pregenome RNA that may be associated with persistence of viral infection and rebound. *J Hepatol*. 2016. [PMID: 27245431](https://pubmed.ncbi.nlm.nih.gov/27245431/)  
   **Background** — Serum HBV RNA is encapsidated pgRNA; persists on NUC (output LOGRNA)

14. Werle-Lapostolle B et al. Persistence of cccDNA during the natural history of chronic hepatitis B and decline during adefovir dipivoxil therapy. *Gastroenterology*. 2004. [PMID: 15188170](https://pubmed.ncbi.nlm.nih.gov/15188170/)  
   **Test anchor** — cccDNA declines ~0.8 log in 48 wk of adefovir (qualitative check)

15. Wong DK et al. Reduction of hepatitis B surface antigen and covalently closed circular DNA by nucleos(t)ide analogues of different potency. *Clin Gastroenterol Hepatol*. 2013. [PMID: 23376799](https://pubmed.ncbi.nlm.nih.gov/23376799/)  
   **Calibration** — 1 y NUC: serum HBV DNA -5 log, cccDNA -1 log, HBsAg -0.2 log (KC, FC)

## 3. Viral kinetics and modelling

16. Nowak MA et al. Viral dynamics in hepatitis B virus infection. *Proc Natl Acad Sci U S A*. 1996. [PMID: 8633078](https://pubmed.ncbi.nlm.nih.gov/8633078/)  
   **Background** — Basic HBV viral-dynamics model (target cells, infected cells, virions)

17. Tsiang M et al. Biphasic clearance kinetics of hepatitis B virus from patients during adefovir dipivoxil therapy. *Hepatology*. 1999. [PMID: 10347131](https://pubmed.ncbi.nlm.nih.gov/10347131/)  
   **Calibration** — Adefovir biphasic kinetics: virion t1/2 ~1 d, second phase t1/2 18 d (KR2)

18. Lewin SR et al. Analysis of hepatitis B viral load decline under potent therapy: complex decay profiles observed. *Hepatology*. 2001. [PMID: 11679973](https://pubmed.ncbi.nlm.nih.gov/11679973/)  
   **Background** — Multiphasic/staircase HBV DNA decline under potent therapy (two replicative pools)

19. Murray JM et al. The half-life of hepatitis B virions. *Hepatology*. 2006. [PMID: 17058221](https://pubmed.ncbi.nlm.nih.gov/17058221/)  
   **Calibration** — Virion t1/2 ~4 h; export from preformed intracellular capsids (CV, KR1)

20. Ciupe SM et al. The role of cells refractory to productive infection in acute hepatitis B viral dynamics. *Proc Natl Acad Sci U S A*. 2007. [PMID: 17360406](https://pubmed.ncbi.nlm.nih.gov/17360406/)  
   **Background** — Refractory/cured cells and non-cytolytic clearance in HBV dynamics

## 4. Immunology

21. Guidotti LG et al. Viral clearance without destruction of infected cells during acute HBV infection. *Science*. 1999. [PMID: 10221919](https://pubmed.ncbi.nlm.nih.gov/10221919/)  
   **Background** — Non-cytolytic viral clearance by cytokines (PHI term)

22. Thimme R et al. CD8(+) T cells mediate viral clearance and disease pathogenesis during acute hepatitis B virus infection. *J Virol*. 2003. [PMID: 12477811](https://pubmed.ncbi.nlm.nih.gov/12477811/)  
   **Background** — CD8 T cells mediate clearance and liver injury (killing -> ALT)

23. Boni C et al. Lamivudine treatment can overcome cytotoxic T-cell hyporesponsiveness in chronic hepatitis B: new perspectives for immune therapy. *Hepatology*. 2001. [PMID: 11283861](https://pubmed.ncbi.nlm.nih.gov/11283861/)  
   **Background** — NUC-induced viral suppression restores CD8 T-cell function (exhaustion X relaxes with antigen)

24. Boni C et al. Characterization of hepatitis B virus (HBV)-specific T-cell dysfunction in chronic HBV infection. *J Virol*. 2007. [PMID: 17287266](https://pubmed.ncbi.nlm.nih.gov/17287266/)  
   **Background** — HBV-specific T-cell dysfunction/PD-1 in chronic infection (X state)

25. Bertoletti A et al. Adaptive immunity in HBV infection. *J Hepatol*. 2016. [PMID: 27084039](https://pubmed.ncbi.nlm.nih.gov/27084039/)  
   **Background** — Adaptive immunity in HBV: review

## 5. Nucleos(t)ide analogue trials

26. Chang TT et al. A comparison of entecavir and lamivudine for HBeAg-positive chronic hepatitis B. *N Engl J Med*. 2006. [PMID: 16525137](https://pubmed.ncbi.nlm.nih.gov/16525137/)  
   **Calibration** — ETV HBeAg+ wk 48: 67% <300 copies (LSMU), 21% HBeAg seroconversion (KAPMED); test: mean -6.9 log, ALT normalisation 68%

27. Lai CL et al. Entecavir versus lamivudine for patients with HBeAg-negative chronic hepatitis B. *N Engl J Med*. 2006. [PMID: 16525138](https://pubmed.ncbi.nlm.nih.gov/16525138/)  
   **Test anchor** — ETV HBeAg- wk 48: 90% <300 copies, mean -5.0 log copies/mL

28. Marcellin P et al. Tenofovir disoproxil fumarate versus adefovir dipivoxil for chronic hepatitis B. *N Engl J Med*. 2008. [PMID: 19052126](https://pubmed.ncbi.nlm.nih.gov/19052126/)  
   **Test anchor** — TDF wk 48: 76% (HBeAg+) and 93% (HBeAg-) <400 copies; HBsAg loss 3% HBeAg+

29. Gish RG et al. Entecavir therapy for up to 96 weeks in patients with HBeAg-positive chronic hepatitis B. *Gastroenterology*. 2007. [PMID: 17983800](https://pubmed.ncbi.nlm.nih.gov/17983800/)  
   **Background** — ETV HBeAg+ to 96 weeks

30. Zoutendijk R et al. Serum HBsAg decline during long-term potent nucleos(t)ide analogue therapy for chronic hepatitis B and prediction of HBsAg loss. *J Infect Dis*. 2011. [PMID: 21742840](https://pubmed.ncbi.nlm.nih.gov/21742840/)  
   **Test anchor** — HBsAg decline on ETV/TDF: predicted median time to HBsAg loss 36 y (HBeAg+) / 39 y (HBeAg-)

31. Chang TT et al. Long-term entecavir therapy results in the reversal of fibrosis/cirrhosis and continued histological improvement in patients with chronic hepatitis B. *Hepatology*. 2010. [PMID: 20683932](https://pubmed.ncbi.nlm.nih.gov/20683932/)  
   **Calibration** — Long-term ETV: >=1-point Ishak improvement in 88% at median 6 y (KFR)

32. Marcellin P et al. Regression of cirrhosis during treatment with tenofovir disoproxil fumarate for chronic hepatitis B: a 5-year open-label follow-up study. *Lancet*. 2013. [PMID: 23234725](https://pubmed.ncbi.nlm.nih.gov/23234725/)  
   **Test anchor** — TDF 5 y: 74% of cirrhotic patients no longer cirrhotic

33. Hadziyannis SJ et al. Long-term therapy with adefovir dipivoxil for HBeAg-negative chronic hepatitis B for up to 5 years. *Gastroenterology*. 2006. [PMID: 17087951](https://pubmed.ncbi.nlm.nih.gov/17087951/)  
   **Background** — Long-term NUC (adefovir) in HBeAg-negative CHB

## 6. Interferon

34. Lau GK et al. Peginterferon Alfa-2a, lamivudine, and the combination for HBeAg-positive chronic hepatitis B. *N Engl J Med*. 2005. [PMID: 15987917](https://pubmed.ncbi.nlm.nih.gov/15987917/)  
   **Calibration** — Peg-IFN HBeAg+: 32% HBeAg seroconversion wk 72 (GIFN); test: 32% <1e5 copies, ~3% HBsAg seroconversion

35. Marcellin P et al. Peginterferon alfa-2a alone, lamivudine alone, and the two in combination in patients with HBeAg-negative chronic hepatitis B. *N Engl J Med*. 2004. [PMID: 15371578](https://pubmed.ncbi.nlm.nih.gov/15371578/)  
   **Test anchor** — Peg-IFN HBeAg-: 43% <20,000 copies and 19% <400 copies at wk 72; HBsAg loss 12/356

36. Brennan BJ et al. Evaluation of the absolute bioavailability of pegylated interferon alfa-2a after subcutaneous administration to healthy male volunteers: an open-label, randomized, parallel-group study. *Clin Ther*. 2012. [PMID: 22858176](https://pubmed.ncbi.nlm.nih.gov/22858176/)  
   **PK** — Peg-IFN-a2a SC absolute bioavailability / PK in healthy volunteers

## 7. Novel agents (functional cure)

37. Yuen MF et al. Efficacy and Safety of Bepirovirsen in Chronic Hepatitis B Infection. *N Engl J Med*. 2022. [PMID: 36346079](https://pubmed.ncbi.nlm.nih.gov/36346079/)  
   **Test anchor** — Bepirovirsen 300 mg 24 wk on NA: sustained HBsAg + HBV DNA loss 9%

38. Hou J et al. Xalnesiran with or without an Immunomodulator in Chronic Hepatitis B. *N Engl J Med*. 2024. [PMID: 39774313](https://pubmed.ncbi.nlm.nih.gov/39774313/)  
   **Background** — Xalnesiran +/- immunomodulator: HBsAg loss 7-23%, only if HBsAg <1000 IU/mL

39. Fanning GC et al. Therapeutic strategies for hepatitis B virus infection: towards a cure. *Nat Rev Drug Discov*. 2019. [PMID: 31455905](https://pubmed.ncbi.nlm.nih.gov/31455905/)  
   **Background** — Therapeutic strategies towards an HBV cure (map: novel-agent cluster)

## 8. Fibrosis, cirrhosis and HCC

40. Chen CJ et al. Risk of hepatocellular carcinoma across a biological gradient of serum hepatitis B virus DNA level. *JAMA*. 2006. [PMID: 16391218](https://pubmed.ncbi.nlm.nih.gov/16391218/)  
   **Calibration** — REVEAL: HCC 108 to 1152 per 1e5 py across HBV DNA strata (H0HCC, AV, LV50, SV)

41. Iloeje UH et al. Predicting cirrhosis risk based on the level of circulating hepatitis B viral load. *Gastroenterology*. 2006. [PMID: 16530509](https://pubmed.ncbi.nlm.nih.gov/16530509/)  
   **Calibration** — REVEAL: cirrhosis 4.5% to 36.2% over 11 y across HBV DNA strata (KFP)

42. Liaw YF et al. Lamivudine for patients with chronic hepatitis B and advanced liver disease. *N Engl J Med*. 2004. [PMID: 15470215](https://pubmed.ncbi.nlm.nih.gov/15470215/)  
   **Calibration** — Lamivudine in advanced fibrosis: HCC 7.4% placebo vs 3.9% (BF from placebo; HR 0.49 as test)

43. Hosaka T et al. Long-term entecavir treatment reduces hepatocellular carcinoma incidence in patients with hepatitis B virus infection. *Hepatology*. 2013. [PMID: 23213040](https://pubmed.ncbi.nlm.nih.gov/23213040/)  
   **Test anchor** — ETV vs untreated: 5-y HCC 3.7% vs 13.7%, HR 0.37

44. Papatheodoridis GV et al. Incidence of hepatocellular carcinoma in chronic hepatitis B patients receiving nucleos(t)ide therapy: a systematic review. *J Hepatol*. 2010. [PMID: 20483498](https://pubmed.ncbi.nlm.nih.gov/20483498/)  
   **Background** — HCC incidence on NUC therapy: systematic review

## 9. Pharmacokinetics

45. Yan JH et al. Entecavir pharmacokinetics, safety, and tolerability after multiple ascending doses in healthy subjects. *J Clin Pharmacol*. 2006. [PMID: 17050790](https://pubmed.ncbi.nlm.nih.gov/17050790/)  
   **PK** — ETV multiple-dose PK: Tmax <1 h, effective t1/2 ~24 h, terminal 128-149 h

46. Kearney BP et al. Tenofovir disoproxil fumarate: clinical pharmacology and pharmacokinetics. *Clin Pharmacokinet*. 2004. [PMID: 15217303](https://pubmed.ncbi.nlm.nih.gov/15217303/)  
   **PK** — TDF clinical pharmacology/PK (TFV Cmax, AUC, t1/2)
