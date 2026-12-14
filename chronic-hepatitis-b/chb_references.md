# Chronic hepatitis B — QSP model references
# 만성 B형 간염 QSP 모델 참고문헌

Rebuilt for the v2 validation on 2026-12-14. Every entry was generated from its PubMed record (E-utilities) and checked with `python3 scripts/validate_refs.py`. Entries marked **Calibration** were used to fit a parameter in `chb_calibrate.R`; entries marked **Test anchor** were held out and compared in `chb_validate.R` (see `chb_validation_output.txt`).

v2 검증(2026-12-14)에서 PubMed 기록으로부터 전부 재작성했습니다. **Calibration**은 파라미터 적합에, **Test anchor**는 적합에 쓰지 않은 검증 비교에 사용했습니다.

## 1. Disease burden, natural history and guidelines · 질병 부담·자연경과·진료지침

1. **Polaris Observatory Collaborators.** *Global prevalence, cascade of care, and prophylaxis coverage of hepatitis B in 2022: a modelling study.* Lancet Gastroenterol Hepatol. 2023;8(10):879-907.
   PMID: [37517414](https://pubmed.ncbi.nlm.nih.gov/37517414/)
   > Global HBsAg prevalence (~257 million in 2022) and treatment coverage; scope of the model.

2. **Ganem D, Prince AM.** *Hepatitis B virus infection--natural history and clinical consequences.* N Engl J Med. 2004;350(11):1118-29.
   PMID: [15014185](https://pubmed.ncbi.nlm.nih.gov/15014185/)
   > Natural history phases (immune-tolerant, immune-active, inactive, HBeAg-negative hepatitis); structure of the two phenotypes.

3. **Yim HJ, Lok AS.** *Natural history of chronic hepatitis B virus infection: what we knew in 1981 and what we know in 2005.* Hepatology. 2006;43(2 Suppl 1):S173-81.
   PMID: [16447285](https://pubmed.ncbi.nlm.nih.gov/16447285/)
   > Natural history review: spontaneous HBeAg seroconversion and HBsAg clearance rates; untreated arm behaviour.

4. **Fattovich G, Bortolotti F, Donato F.** *Natural history of chronic hepatitis B: special emphasis on disease progression and prognostic factors.* J Hepatol. 2008;48(2):335-52.
   PMID: [18096267](https://pubmed.ncbi.nlm.nih.gov/18096267/)
   > Disease progression and prognostic factors (viral load, ALT, age) used for the fibrosis drive and HCC hazard covariates.

5. **Chen YC, Chu CM, Liaw YF.** *Age-specific prognosis following spontaneous hepatitis B e antigen seroconversion in chronic hepatitis B.* Hepatology. 2010;51(2):435-44.
   PMID: [19918971](https://pubmed.ncbi.nlm.nih.gov/19918971/)
   > Age-specific prognosis after spontaneous HBeAg seroconversion; HBeAg loss is a clinically meaningful but not curative endpoint.

6. **European Association for the Study of the Liver.** *EASL 2017 Clinical Practice Guidelines on the management of hepatitis B virus infection.* J Hepatol. 2017;67(2):370-398.
   PMID: [28427875](https://pubmed.ncbi.nlm.nih.gov/28427875/)
   > EASL 2017 guideline: endpoints (HBV DNA <LLOQ, HBeAg seroconversion, HBsAg loss <0.05 IU/mL) used for model readouts.

7. **Terrault NA, Lok ASF, McMahon BJ, et al.** *Update on prevention, diagnosis, and treatment of chronic hepatitis B: AASLD 2018 hepatitis B guidance.* Hepatology. 2018;67(4):1560-1599.
   PMID: [29405329](https://pubmed.ncbi.nlm.nih.gov/29405329/)
   > AASLD 2018 guidance: ALT ULN, treatment indications, NUC and Peg-IFN regimens simulated.

8. **Lok AS, Zoulim F, Dusheiko G, et al.** *Hepatitis B cure: From discovery to regulatory approval.* J Hepatol. 2017;67(4):847-861.
   PMID: [28778687](https://pubmed.ncbi.nlm.nih.gov/28778687/)
   > Functional cure definition (sustained HBsAg loss with undetectable HBV DNA off treatment) for the knock-down scenarios.

## 2. Virology: entry, cccDNA, integration · 바이러스학

9. **Yan H, Zhong G, Xu G, et al.** *Sodium taurocholate cotransporting polypeptide is a functional receptor for human hepatitis B and D virus.* Elife. 2012;1:e00049.
   PMID: [23150796](https://pubmed.ncbi.nlm.nih.gov/23150796/)
   > NTCP is the HBV entry receptor; infection term BETA*V*H.

10. **Nassal M.** *HBV cccDNA: viral persistence reservoir and key obstacle for a cure of chronic hepatitis B.* Gut. 2015;64(12):1972-84.
   PMID: [26048673](https://pubmed.ncbi.nlm.nih.gov/26048673/)
   > cccDNA as the persistence reservoir; recycling of capsid rcDNA (KAMP) and slow decay (LAMC).

11. **Werle-Lapostolle B, Bowden S, Locarnini S, et al.** *Persistence of cccDNA during the natural history of chronic hepatitis B and decline during adefovir dipivoxil therapy.* Gastroenterology. 2004;126(7):1750-8.
   PMID: [15188170](https://pubmed.ncbi.nlm.nih.gov/15188170/)
   > Intrahepatic cccDNA persists and declines only ~1 log during a year of NUC therapy; calibration of cccDNA decay. 

12. **Allweiss L, Volz T, Giersch K, et al.** *Proliferation of primary human hepatocytes and prevention of hepatitis B virus reinfection efficiently deplete nuclear cccDNA in vivo.* Gut. 2018;67(3):542-552.
   PMID: [28428345](https://pubmed.ncbi.nlm.nih.gov/28428345/)
   > Hepatocyte proliferation dilutes cccDNA (PSI per division).

13. **Lucifora J, Xia Y, Reisinger F, et al.** *Specific and nonhepatotoxic degradation of nuclear hepatitis B virus cccDNA.* Science. 2014;343(6176):1221-8.
   PMID: [24557838](https://pubmed.ncbi.nlm.nih.gov/24557838/)
   > Interferon-alpha/LTbR-induced APOBEC3 deamination degrades cccDNA non-cytolytically (PEG_DG).

14. **Xia Y, Stadler D, Lucifora J, et al.** *Interferon-γ and Tumor Necrosis Factor-α Produced by T Cells Reduce the HBV Persistence Form, cccDNA, Without Cytolysis.* Gastroenterology. 2016;150(1):194-205.
   PMID: [26416327](https://pubmed.ncbi.nlm.nih.gov/26416327/)
   > IFN-gamma and TNF-alpha from T cells reduce cccDNA without cell death; non-cytolytic cure term KC.

15. **Decorsière A, Mueller H, van Breugel PC, et al.** *Hepatitis B virus X protein identifies the Smc5/6 complex as a host restriction factor.* Nature. 2016;531(7594):386-9.
   PMID: [26983541](https://pubmed.ncbi.nlm.nih.gov/26983541/)
   > HBx/Smc5/6 restriction: cccDNA transcription as a separable target (PEG_TX, knock-down).

16. **Wooddell CI, Yuen MF, Chan HL, et al.** *RNAi-based treatment of chronically infected patients and chimpanzees reveals that integrated hepatitis B virus DNA is a source of HBsAg.* Sci Transl Med. 2017;9(409).
   PMID: [28954926](https://pubmed.ncbi.nlm.nih.gov/28954926/)
   > In HBeAg-negative patients most HBsAg comes from integrated HBV DNA (FZ ~0.6 vs ~0.1 in HBeAg-positive).

17. **Mason WS, Liu C, Aldrich CE, et al.** *Clonal expansion of normal-appearing human hepatocytes during chronic hepatitis B virus infection.* J Virol. 2010;84(16):8308-15.
   PMID: [20519397](https://pubmed.ncbi.nlm.nih.gov/20519397/)
   > Clonal expansion of hepatocytes in chronic HBV; integrant-bearing hepatocyte pool Z.

## 3. Viral kinetics and mathematical models · 바이러스 동역학·수리모델

18. **Nowak MA, Bonhoeffer S, Hill AM, et al.** *Viral dynamics in hepatitis B virus infection.* Proc Natl Acad Sci U S A. 1996;93(9):4398-402.
   PMID: [8633078](https://pubmed.ncbi.nlm.nih.gov/8633078/)
   > Basic HBV dynamics model (target cells, infected cells, virions); model skeleton.

19. **Tsiang M, Rooney JF, Toole JJ, et al.** *Biphasic clearance kinetics of hepatitis B virus from patients during adefovir dipivoxil therapy.* Hepatology. 1999;29(6):1863-9.
   PMID: [10347131](https://pubmed.ncbi.nlm.nih.gov/10347131/)
   > Adefovir kinetics: virion t1/2 1.1 d (CV = 0.63/d), infected-cell t1/2 18 d, efficacy 0.993.

20. **Lewin SR, Ribeiro RM, Walters T, et al.** *Analysis of hepatitis B viral load decline under potent therapy: complex decay profiles observed.* Hepatology. 2001;34(5):1012-20.
   PMID: [11679973](https://pubmed.ncbi.nlm.nih.gov/11679973/)
   > Delay of 1.6 d and multiphasic decay under potent therapy; capsid rcDNA pool R (KRO).

21. **Ciupe SM, Ribeiro RM, Nelson PW, et al.** *The role of cells refractory to productive infection in acute hepatitis B viral dynamics.* Proc Natl Acad Sci U S A. 2007;104(12):5050-5.
   PMID: [17360406](https://pubmed.ncbi.nlm.nih.gov/17360406/)
   > Refractory/cured cells and non-cytolytic loss in HBV dynamics; KAP term returning infected cells to H.

22. **Ribeiro RM, Germanidis G, Powers KA, et al.** *Hepatitis B virus kinetics under antiviral therapy sheds light on differences in hepatitis B e antigen positive and negative infections.* J Infect Dis. 2010;202(9):1309-18.
   PMID: [20874517](https://pubmed.ncbi.nlm.nih.gov/20874517/)
   > Faster virion and infected-cell turnover in HBeAg-negative infection; phenotype-specific set points.

## 4. Immunology: T-cell control and exhaustion · 면역학

23. **Guidotti LG, Rochford R, Chung J, et al.** *Viral clearance without destruction of infected cells during acute HBV infection.* Science. 1999;284(5415):825-9.
   PMID: [10221919](https://pubmed.ncbi.nlm.nih.gov/10221919/)
   > Non-cytolytic viral clearance by T-cell cytokines in acute HBV (KC).

24. **Thimme R, Wieland S, Steiger C, et al.** *CD8(+) T cells mediate viral clearance and disease pathogenesis during acute hepatitis B virus infection.* J Virol. 2003;77(1):68-76.
   PMID: [12477811](https://pubmed.ncbi.nlm.nih.gov/12477811/)
   > CD8 T cells mediate both viral clearance and liver injury; cytolysis term KK drives ALT.

25. **Maini MK, Boni C, Lee CK, et al.** *The role of virus-specific CD8(+) cells in liver damage and viral control during persistent hepatitis B virus infection.* J Exp Med. 2000;191(8):1269-80.
   PMID: [10770795](https://pubmed.ncbi.nlm.nih.gov/10770795/)
   > HBV-specific CD8 response and liver damage in persistent infection; ALT link AALT*KK*FE*I.

26. **Boni C, Fisicaro P, Valdatta C, et al.** *Characterization of hepatitis B virus (HBV)-specific T-cell dysfunction in chronic HBV infection.* J Virol. 2007;81(8):4215-25.
   PMID: [17287266](https://pubmed.ncbi.nlm.nih.gov/17287266/)
   > HBV-specific T-cell dysfunction in chronic infection, worse with high antigen load; exhaustion X driven by HBsAg.

27. **Fisicaro P, Valdatta C, Massari M, et al.** *Antiviral intrahepatic T-cell responses can be restored by blocking programmed death-1 pathway in chronic hepatitis B.* Gastroenterology. 2010;138(2):682-93, 693.e1-4.
   PMID: [19800335](https://pubmed.ncbi.nlm.nih.gov/19800335/)
   > PD-1 blockade restores intrahepatic T-cell function; exhaustion is reversible (RX).

28. **Rehermann B, Nascimbeni M.** *Immunology of hepatitis B virus and hepatitis C virus infection.* Nat Rev Immunol. 2005;5(3):215-29.
   PMID: [15738952](https://pubmed.ncbi.nlm.nih.gov/15738952/)
   > Immunology of HBV vs HCV infection; antigen-driven effector expansion and contraction (KPE, DE).

## 5. Drug pharmacology · 약물 약리

29. **Yan JH, Bifano M, Olsen S, et al.** *Entecavir pharmacokinetics, safety, and tolerability after multiple ascending doses in healthy subjects.* J Clin Pharmacol. 2006;46(11):1250-8.
   PMID: [17050790](https://pubmed.ncbi.nlm.nih.gov/17050790/)
   > Entecavir PK: Tmax <1 h, terminal t1/2 128-149 h, effective t1/2 ~24 h, renal; ETV two-compartment PK.

30. **Lai CL, Rosmawati M, Lao J, et al.** *Entecavir is superior to lamivudine in reducing hepatitis B virus DNA in patients with chronic hepatitis B infection.* Gastroenterology. 2002;123(6):1831-8.
   PMID: [12454840](https://pubmed.ncbi.nlm.nih.gov/12454840/)
   > Entecavir dose-ranging vs lamivudine (0.1 vs 0.5 mg); held-out check of the ETV exposure-response.

31. **Kearney BP, Flaherty JF, Shah J.** *Tenofovir disoproxil fumarate: clinical pharmacology and pharmacokinetics.* Clin Pharmacokinet. 2004;43(9):595-612.
   PMID: [15217303](https://pubmed.ncbi.nlm.nih.gov/15217303/)
   > Tenofovir DF clinical PK: serum t1/2 17 h, intracellular TFV-DP t1/2 >=60 h; TFV PK and TFV_KE0.

32. **Agarwal K, Fung SK, Nguyen TT, et al.** *Twenty-eight day safety, antiviral activity, and pharmacokinetics of tenofovir alafenamide for treatment of chronic hepatitis B infection.* J Hepatol. 2015;62(3):533-40.
   PMID: [25450717](https://pubmed.ncbi.nlm.nih.gov/25450717/)
   > Tenofovir alafenamide 28-day study: similar antiviral activity at much lower plasma TFV; TAF hepatic loading (TAF_GL, TAF_FP).

33. **Bruno R, Sacchi P, Cima S, et al.** *Comparison of peginterferon pharmacokinetic and pharmacodynamic profiles.* J Viral Hepat. 2012;19 Suppl 1:33-6.
   PMID: [22233411](https://pubmed.ncbi.nlm.nih.gov/22233411/)
   > Peginterferon alfa-2a vs alfa-2b PK/PD: long absorption-limited half-life, sustained weekly troughs; PEG PK.

## 6. Treatment trials — nucleos(t)ide analogues · 핵산유사체 임상시험

34. **Chang TT, Gish RG, de Man R, et al.** *A comparison of entecavir and lamivudine for HBeAg-positive chronic hepatitis B.* N Engl J Med. 2006;354(10):1001-10.
   PMID: [16525137](https://pubmed.ncbi.nlm.nih.gov/16525137/)
   > **Calibration:** ETV vs lamivudine, HBeAg-positive, wk48 (<300 copies 67 %, ALT normal 68 %, HBeAg seroconversion 21 %, -6.9 log).

35. **Lai CL, Shouval D, Lok AS, et al.** *Entecavir versus lamivudine for patients with HBeAg-negative chronic hepatitis B.* N Engl J Med. 2006;354(10):1011-20.
   PMID: [16525138](https://pubmed.ncbi.nlm.nih.gov/16525138/)
   > **Calibration:** ETV vs lamivudine, HBeAg-negative, wk48 (<300 copies 90 %, ALT normal 78 %, -5.0 log).

36. **Marcellin P, Heathcote EJ, Buti M, et al.** *Tenofovir disoproxil fumarate versus adefovir dipivoxil for chronic hepatitis B.* N Engl J Med. 2008;359(23):2442-55.
   PMID: [19052126](https://pubmed.ncbi.nlm.nih.gov/19052126/)
   > **Test anchor:** TDF vs adefovir (studies 102/103): <400 copies 76 % (HBeAg+) / 93 % (HBeAg-), ALT normal 68 %, HBsAg loss 3 %.

37. **Chan HL, Fung S, Seto WK, et al.** *Tenofovir alafenamide versus tenofovir disoproxil fumarate for the treatment of HBeAg-positive chronic hepatitis B virus infection: a randomised, double-blind, phase 3, non-inferiority trial.* Lancet Gastroenterol Hepatol. 2016;1(3):185-195.
   PMID: [28404091](https://pubmed.ncbi.nlm.nih.gov/28404091/)
   > **Test anchor:** TAF vs TDF, HBeAg-positive: HBV DNA <29 IU/mL 64 % vs 67 % at wk48.

38. **Buti M, Gane E, Seto WK, et al.** *Tenofovir alafenamide versus tenofovir disoproxil fumarate for the treatment of patients with HBeAg-negative chronic hepatitis B virus infection: a randomised, double-blind, phase 3, non-inferiority trial.* Lancet Gastroenterol Hepatol. 2016;1(3):196-206.
   PMID: [28404092](https://pubmed.ncbi.nlm.nih.gov/28404092/)
   > **Test anchor:** TAF vs TDF, HBeAg-negative: HBV DNA <29 IU/mL 94 % vs 93 % at wk48.

39. **Lai CL, Chien RN, Leung NW, et al.** *A one-year trial of lamivudine for chronic hepatitis B. Asia Hepatitis Lamivudine Study Group.* N Engl J Med. 1998;339(2):61-8.
   PMID: [9654535](https://pubmed.ncbi.nlm.nih.gov/9654535/)
   > Lamivudine one-year trial with placebo arm; untreated HBeAg seroconversion is rare over one year.

40. **Zoutendijk R, Hansen BE, van Vuuren AJ, et al.** *Serum HBsAg decline during long-term potent nucleos(t)ide analogue therapy for chronic hepatitis B and prediction of HBsAg loss.* J Infect Dis. 2011;204(3):415-8.
   PMID: [21742840](https://pubmed.ncbi.nlm.nih.gov/21742840/)
   > **Calibration:** HBsAg decline on ETV/TDF; median predicted time to HBsAg loss 36-39 y.

41. **Hadziyannis SJ, Sevastianos V, Rapti I, et al.** *Sustained responses and loss of HBsAg in HBeAg-negative patients with chronic hepatitis B who stop long-term treatment with adefovir.* Gastroenterology. 2012;143(3):629-636.e1.
   PMID: [22659218](https://pubmed.ncbi.nlm.nih.gov/22659218/)
   > Stopping long-term NUC in HBeAg-negative patients: universal virological relapse; context for off-treatment scenarios.

## 7. Treatment trials — interferon and finite therapy · 인터페론·유한치료

42. **Lau GK, Piratvisuth T, Luo KX, et al.** *Peginterferon Alfa-2a, lamivudine, and the combination for HBeAg-positive chronic hepatitis B.* N Engl J Med. 2005;352(26):2682-95.
   PMID: [15987917](https://pubmed.ncbi.nlm.nih.gov/15987917/)
   > **Calibration:** Peg-IFN alfa-2a 48 wk, HBeAg-positive: HBeAg seroconversion 32 % and HBV DNA <1e5 copies 32 % at wk72.

43. **Marcellin P, Lau GK, Bonino F, et al.** *Peginterferon alfa-2a alone, lamivudine alone, and the two in combination in patients with HBeAg-negative chronic hepatitis B.* N Engl J Med. 2004;351(12):1206-17.
   PMID: [15371578](https://pubmed.ncbi.nlm.nih.gov/15371578/)
   > **Test anchor:** Peg-IFN alfa-2a 48 wk, HBeAg-negative: ALT normal 59 %, <20,000 copies 43 %, <400 copies 19 % at wk72.

44. **Marcellin P, Ahn SH, Ma X, et al.** *Combination of Tenofovir Disoproxil Fumarate and Peginterferon α-2a Increases Loss of Hepatitis B Surface Antigen in Patients With Chronic Hepatitis B.* Gastroenterology. 2016;150(1):134-144.e10.
   PMID: [26453773](https://pubmed.ncbi.nlm.nih.gov/26453773/)
   > **Test anchor:** TDF + Peg-IFN 48 wk HBsAg loss 9.1 % vs TDF 0 % vs Peg-IFN 2.8 % at wk72.

## 8. Transcript knock-down (siRNA / ASO) · 전사체 억제제

45. **Hou J, Zhang W, Xie Q, et al.** *Xalnesiran with or without an Immunomodulator in Chronic Hepatitis B.* N Engl J Med. 2024;391(22):2098-2109.
   PMID: [39774313](https://pubmed.ncbi.nlm.nih.gov/39774313/)
   > **Calibration / Test anchor:** xalnesiran 48 wk on NA; HBsAg loss 24 wk after EOT 7 % (100 mg), 3 % (200 mg), 23 % (+Peg-IFN), 0 % NA alone.

46. **Yuen MF, Locarnini S, Lim TH, et al.** *Combination treatments including the small-interfering RNA JNJ-3989 induce rapid and sometimes prolonged viral responses in patients with CHB.* J Hepatol. 2022;77(5):1287-1298.
   PMID: [35870702](https://pubmed.ncbi.nlm.nih.gov/35870702/)
   > **Test anchor:** JNJ-3989 (GalNAc-siRNA) q4w: HBsAg reduction >=1 log at nadir in 97.5 %; persisting in 38 % 336 d after last dose.

47. **Yuen MF, Lim SG, Plesniak R, et al.** *Efficacy and Safety of Bepirovirsen in Chronic Hepatitis B Infection.* N Engl J Med. 2022;387(21):1957-1968.
   PMID: [36346079](https://pubmed.ncbi.nlm.nih.gov/36346079/)
   > **Test anchor:** bepirovirsen (ASO) 300 mg weekly 24 wk on NA: sustained HBsAg and HBV DNA loss 9-10 %.

48. **Hou J, Lim SG, Buti M, et al.** *Phase 3 Results of Bepirovirsen Treatment for Chronic Hepatitis B Virus Infection.* N Engl J Med. 2026;394(24):2395-2406.
   PMID: [42206582](https://pubmed.ncbi.nlm.nih.gov/42206582/)
   > **Test anchor:** bepirovirsen phase 3 (B-Well 1/2), HBsAg 100-3000 IU/mL, NA stopped at wk48: functional cure 19-20 % vs 0 % at wk72.

## 9. Fibrosis, cirrhosis and HCC · 섬유화·간경변·간세포암

49. **Bedossa P, Poynard T.** *An algorithm for the grading of activity in chronic hepatitis C. The METAVIR Cooperative Study Group.* Hepatology. 1996;24(2):289-93.
   PMID: [8690394](https://pubmed.ncbi.nlm.nih.gov/8690394/)
   > METAVIR scoring; continuous fibrosis state FIB 0-4, cirrhosis = F >= 3.5.

50. **Iloeje UH, Yang HI, Su J, et al.** *Predicting cirrhosis risk based on the level of circulating hepatitis B viral load.* Gastroenterology. 2006;130(3):678-86.
   PMID: [16530509](https://pubmed.ncbi.nlm.nih.gov/16530509/)
   > **Calibration:** REVEAL cirrhosis incidence 4.5 % (<300 copies) to 36.2 % (>=1e6) over ~11 y; RR gradient 2.5/5.6/6.5 held out.

51. **Chen CJ, Yang HI, Su J, et al.** *Risk of hepatocellular carcinoma across a biological gradient of serum hepatitis B virus DNA level.* JAMA. 2006;295(1):65-73.
   PMID: [16391218](https://pubmed.ncbi.nlm.nih.gov/16391218/)
   > **Calibration:** REVEAL HCC cumulative incidence 1.3 % (<300 copies) to 14.9 % (>=1e6) over 11.4 y.

52. **Tseng TC, Liu CJ, Yang HC, et al.** *High levels of hepatitis B surface antigen increase risk of hepatocellular carcinoma in patients with low HBV load.* Gastroenterology. 2012;142(5):1140-1149.e3; quiz e13-4.
   PMID: [22333950](https://pubmed.ncbi.nlm.nih.gov/22333950/)
   > HBsAg level adds HCC risk in low-viraemic patients; supports integrant/HBsAg-driven progression in the HBeAg-negative phenotype.

53. **Liaw YF, Sung JJ, Chow WC, et al.** *Lamivudine for patients with chronic hepatitis B and advanced liver disease.* N Engl J Med. 2004;351(15):1521-31.
   PMID: [15470215](https://pubmed.ncbi.nlm.nih.gov/15470215/)
   > **Test anchor:** lamivudine in advanced fibrosis, HCC 3.9 % vs 7.4 % (HR ~0.49) over ~32 months.

54. **Marcellin P, Gane E, Buti M, et al.** *Regression of cirrhosis during treatment with tenofovir disoproxil fumarate for chronic hepatitis B: a 5-year open-label follow-up study.* Lancet. 2013;381(9865):468-75.
   PMID: [23234725](https://pubmed.ncbi.nlm.nih.gov/23234725/)
   > **Test anchor:** TDF 5 y: fibrosis regression 51 %, cirrhosis no longer present in 74 % of cirrhotic patients.

55. **Chang TT, Liaw YF, Wu SS, et al.** *Long-term entecavir therapy results in the reversal of fibrosis/cirrhosis and continued histological improvement in patients with chronic hepatitis B.* Hepatology. 2010;52(3):886-93.
   PMID: [20683932](https://pubmed.ncbi.nlm.nih.gov/20683932/)
   > Long-term entecavir reverses fibrosis/cirrhosis (median 6 y biopsies); supports KREG under suppression.

56. **Hosaka T, Suzuki F, Kobayashi M, et al.** *Long-term entecavir treatment reduces hepatocellular carcinoma incidence in patients with hepatitis B virus infection.* Hepatology. 2013;58(1):98-107.
   PMID: [23213040](https://pubmed.ncbi.nlm.nih.gov/23213040/)
   > Long-term entecavir reduces HCC incidence vs untreated cohort; direction check of the NUC HCC effect.

57. **Papatheodoridis G, Dalekos G, Sypsa V, et al.** *PAGE-B predicts the risk of developing hepatocellular carcinoma in Caucasians with chronic hepatitis B on 5-year antiviral therapy.* J Hepatol. 2016;64(4):800-6.
   PMID: [26678008](https://pubmed.ncbi.nlm.nih.gov/26678008/)
   > PAGE-B: residual HCC risk on ETV/TDF driven by age and cirrhosis; HCC hazard covariates BAGE, BF.

---

57 references · 57개 문헌. v1 had 55 entries, of which 9 resolved to the cited paper (see `chb_validation_report.md`).
