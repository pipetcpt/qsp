# Chronic Hepatitis C — QSP Model References (v2)

> Rebuilt 2026-12-14 during validation. Every author, title, journal and year below was generated from the PubMed `esummary` record of the linked PMID, and the list passes `python3 scripts/validate_refs.py`. Each entry carries its role in the model: **Calibration** (a fitted target, C-numbers in `HCV_validation_anchors.csv`), **Test anchor** (held-out comparison), **Structure / Parameter / PK** (source of a model equation or value), or **Background** (map and context only).

> 62 references in 8 sections.

---

## 1. Epidemiology and natural history

1. Polaris Observatory HCV Collaborators. Global prevalence and genotype distribution of hepatitis C virus infection in 2015: a modelling study. *Lancet Gastroenterol Hepatol* 2017;2(3):161-176. https://pubmed.ncbi.nlm.nih.gov/28404132 — **Background.** Global prevalence and genotype mix

2. Stanaway JD et al. The global burden of viral hepatitis from 1990 to 2013: findings from the Global Burden of Disease Study 2013. *Lancet* 2016;388(10049):1081-1088. https://pubmed.ncbi.nlm.nih.gov/27394647 — **Background.** Burden of viral hepatitis

3. Poynard T et al. Natural history of liver fibrosis progression in patients with chronic hepatitis C. The OBSVIRC, METAVIR, CLINIVIR, and DOSVIRC groups. *Lancet* 1997;349(9055):825-32. https://pubmed.ncbi.nlm.nih.gov/9121257 — **Calibration.** C8: median fibrosis progression 0.133 Metavir units/y; test T: 33 % cirrhosis <20 y, median 30 y

4. Poynard T et al. Rates and risk factors of liver fibrosis progression in patients with chronic hepatitis c. *J Hepatol* 2001;34(5):730-9. https://pubmed.ncbi.nlm.nih.gov/11434620 — **Background.** Fibrosis progression rates and risk factors

5. Kandathil AJ et al. Use of laser capture microdissection to map hepatitis C virus-positive hepatocytes in human liver. *Gastroenterology* 2013;145(6):1404-13.e1-10. https://pubmed.ncbi.nlm.nih.gov/23973767 — **Parameter.** Infected hepatocyte fraction 21-45 %, 1-50 IU vRNA per cell (I0F, M0 priors)

6. Sohlenius-Sternbeck AK. Determination of the hepatocellularity number for human, dog, rabbit, rat and mouse livers from protein concentration measurements. *Toxicol In Vitro* 2006;20(8):1582-6. https://pubmed.ncbi.nlm.nih.gov/16930941 — **Parameter.** Hepatocellularity, basis for NHEP = 2e11

---

## 2. HCV virology and innate immune evasion

7. Moradpour D et al. Replication of hepatitis C virus. *Nat Rev Microbiol* 2007;5(6):453-63. https://pubmed.ncbi.nlm.nih.gov/17487147 — **Background.** Replication cycle

8. Lindenbach BD et al. The ins and outs of hepatitis C virus entry and assembly. *Nat Rev Microbiol* 2013;11(10):688-700. https://pubmed.ncbi.nlm.nih.gov/24018384 — **Background.** Entry and assembly

9. Penin F et al. Structural biology of hepatitis C virus. *Hepatology* 2004;39(1):5-19. https://pubmed.ncbi.nlm.nih.gov/14752815 — **Background.** Structural biology

10. Lohmann V et al. Replication of subgenomic hepatitis C virus RNAs in a hepatoma cell line. *Science* 1999;285(5424):110-3. https://pubmed.ncbi.nlm.nih.gov/10390360 — **Background.** Replicon system (EC50 source assays)

11. Foy E et al. Regulation of interferon regulatory factor-3 by the hepatitis C virus serine protease. *Science* 2003;300(5622):1145-8. https://pubmed.ncbi.nlm.nih.gov/12702807 — **Background.** NS3/4A blocks IRF-3 signalling (map)

12. Li K et al. Immune evasion by hepatitis C virus NS3/4A protease-mediated cleavage of the Toll-like receptor 3 adaptor protein TRIF. *Proc Natl Acad Sci U S A* 2005;102(8):2992-7. https://pubmed.ncbi.nlm.nih.gov/15710891 — **Background.** NS3/4A cleaves TRIF (map)

13. Meylan E et al. Cardif is an adaptor protein in the RIG-I antiviral pathway and is targeted by hepatitis C virus. *Nature* 2005;437(7062):1167-72. https://pubmed.ncbi.nlm.nih.gov/16177806 — **Background.** NS3/4A cleaves MAVS/Cardif (map)

14. Loo YM et al. Distinct RIG-I and MDA5 signaling by RNA viruses in innate immunity. *J Virol* 2008;82(1):335-45. https://pubmed.ncbi.nlm.nih.gov/17942531 — **Background.** RIG-I/MDA5 sensing (map)

15. Rehermann B. Hepatitis C virus versus innate and adaptive immune responses: a tale of coevolution and coexistence. *J Clin Invest* 2009;119(7):1745-54. https://pubmed.ncbi.nlm.nih.gov/19587449 — **Background.** Innate and adaptive immunity to HCV

16. Wherry EJ. T cell exhaustion. *Nat Immunol* 2011;12(6):492-9. https://pubmed.ncbi.nlm.nih.gov/21739672 — **Background.** T-cell exhaustion (map)

---

## 3. Viral kinetic modelling (model structure)

17. Neumann AU et al. Hepatitis C viral dynamics in vivo and the antiviral efficacy of interferon-alpha therapy. *Science* 1998;282(5386):103-7. https://pubmed.ncbi.nlm.nih.gov/9756471 — **Structure / test anchor.** Virion t1/2, infected-cell death 1.7-70 d (DEL prior), IFN production block 81-96 % (test T)

18. Guedj J et al. Modeling shows that the NS5A inhibitor daclatasvir has two modes of action and yields a shorter estimate of the hepatitis C virus half-life. *Proc Natl Acad Sci U S A* 2013;110(10):3991-6. https://pubmed.ncbi.nlm.nih.gov/23431163 — **Structure.** Multiscale model; NS5A blocks replication 99 % and secretion 99.8 %; virion t1/2 45 min

19. Rong L et al. Analysis of hepatitis C virus decline during treatment with the protease inhibitor danoprevir using a multiscale model. *PLoS Comput Biol* 2013;9(3):e1002959. https://pubmed.ncbi.nlm.nih.gov/23516348 — **Structure.** Multiscale model with replication-dependent intracellular RNA (danoprevir)

20. Snoeck E et al. A comprehensive hepatitis C viral kinetic model explaining cure. *Clin Pharmacol Ther* 2010;87(6):706-13. https://pubmed.ncbi.nlm.nih.gov/20463660 — **Structure.** Cure boundary: <1 infected cell

21. Nguyen THT et al. The paradox of highly effective sofosbuvir-based combination therapy despite slow viral decline: can we still rely on viral kinetics?. *Sci Rep* 2017;7(1):10233. https://pubmed.ncbi.nlm.nih.gov/28860456 — **Structure.** Slow viral kinetics despite rapid cure on DAA combinations

22. Dahari H et al. Modeling hepatitis C virus dynamics: liver regeneration and critical drug efficacy. *J Theor Biol* 2007;247(2):371-81. https://pubmed.ncbi.nlm.nih.gov/17451750 — **Structure.** Liver regeneration and critical drug efficacy

23. Adiwijaya BS et al. A multi-variant, viral dynamic model of genotype 1 HCV to assess the in vivo evolution of protease-inhibitor resistant variants. *PLoS Comput Biol* 2010;6(4):e1000745. https://pubmed.ncbi.nlm.nih.gov/20419154 — **Background.** Multi-variant resistance model

24. Rong L et al. Rapid emergence of protease inhibitor resistance in hepatitis C virus. *Sci Transl Med* 2010;2(30):30ra32. https://pubmed.ncbi.nlm.nih.gov/20445200 — **Background.** Rapid PI resistance emergence

25. Perelson AS et al. Decay characteristics of HIV-1-infected compartments during combination therapy. *Nature* 1997;387(6629):188-91. https://pubmed.ncbi.nlm.nih.gov/9144290 — **Background.** Original multiphasic decay analysis (HIV)

---

## 4. Pharmacokinetics

26. Kirby BJ et al. Pharmacokinetic, Pharmacodynamic, and Drug-Interaction Profile of the Hepatitis C Virus NS5B Polymerase Inhibitor Sofosbuvir. *Clin Pharmacokinet* 2015;54(7):677-90. https://pubmed.ncbi.nlm.nih.gov/25822283 — **PK.** Sofosbuvir and GS-331007 PK (t1/2 0.5 h / 27 h)

27. German P et al. Clinical Pharmacokinetics and Pharmacodynamics of Ledipasvir/Sofosbuvir, a Fixed-Dose Combination Tablet for the Treatment of Hepatitis C. *Clin Pharmacokinet* 2016;55(11):1337-1351. https://pubmed.ncbi.nlm.nih.gov/27193156 — **PK.** Ledipasvir PK (Tmax 4-4.5 h, t1/2 47 h)

28. Mogalian E et al. Pharmacokinetics and Safety of Velpatasvir and Sofosbuvir/Velpatasvir in Subjects with Hepatic Impairment. *Clin Pharmacokinet* 2018;57(11):1449-1457. https://pubmed.ncbi.nlm.nih.gov/29520729 — **PK.** Velpatasvir PK incl. ASTRAL exposures

29. Gane E et al. Safety and Pharmacokinetics of Glecaprevir/Pibrentasvir in Adults With Chronic Genotype 1-6 Hepatitis C Virus Infections and Compensated Liver Disease. *Clin Infect Dis* 2019;69(10):1657-1664. https://pubmed.ncbi.nlm.nih.gov/30923816 — **PK.** Glecaprevir/pibrentasvir steady-state PK

30. Jen JF et al. Population pharmacokinetic and pharmacodynamic analysis of ribavirin in patients with chronic hepatitis C. *Ther Drug Monit* 2000;22(5):555-65. https://pubmed.ncbi.nlm.nih.gov/11034261 — **PK.** Ribavirin CL/F 17.9-21.5 L/h

31. Zeuzem S et al. Pharmacokinetics of peginterferons. *Semin Liver Dis* 2003;23 Suppl 1:23-8. https://pubmed.ncbi.nlm.nih.gov/12934165 — **PK.** Peginterferon alfa-2a absorption t1/2 50 h

32. Sofia MJ et al. Discovery of a β-d-2'-deoxy-2'-α-fluoro-2'-β-C-methyluridine nucleotide prodrug (PSI-7977) for the treatment of hepatitis C virus. *J Med Chem* 2010;53(19):7202-18. https://pubmed.ncbi.nlm.nih.gov/20845908 — **Background.** Discovery of sofosbuvir (PSI-7977)

---

## 5. Monotherapy and dose ranging (PD tests)

33. Lawitz EJ et al. A phase 1, randomized, placebo-controlled, 3-day, dose-ranging study of GS-5885, an NS5A inhibitor, in patients with genotype 1 hepatitis C. *J Hepatol* 2012;57(1):24-31. https://pubmed.ncbi.nlm.nih.gov/22314425 — **Test anchor.** Ledipasvir 3-day: 2.3 log (1 mg) to 3.3 log (30 mg) declines

34. Lawitz EJ et al. Clinical Resistance to Velpatasvir (GS-5816), a Novel Pan-Genotypic Inhibitor of the Hepatitis C Virus NS5A Protein. *Antimicrob Agents Chemother* 2016;60(9):5368-78. https://pubmed.ncbi.nlm.nih.gov/27353271 — **Test anchor.** Velpatasvir 150 mg 3-day decline >= 3.3 log; baseline NS5A RAS

35. Sarrazin C et al. Prevalence of Resistance-Associated Substitutions in HCV NS5A, NS5B, or NS3 and Outcomes of Treatment With Ledipasvir and Sofosbuvir. *Gastroenterology* 2016;151(3):501-512.e1. https://pubmed.ncbi.nlm.nih.gov/27296509 — **Parameter.** Baseline NS5A RAS prevalence and effect on LDV/SOF

36. Hezode C et al. Resistance analysis in patients with genotype 1-6 HCV infection treated with sofosbuvir/velpatasvir in the phase III studies. *J Hepatol* 2018;68(5):895-903. https://pubmed.ncbi.nlm.nih.gov/29221887 — **Parameter / test.** NS5A RAS and SOF/VEL outcome (GT3 Y93H: 93 vs 98 %)

---

## 6. Interferon-free DAA trials

37. Kowdley KV et al. Ledipasvir and sofosbuvir for 8 or 12 weeks for chronic HCV without cirrhosis. *N Engl J Med* 2014;370(20):1879-88. https://pubmed.ncbi.nlm.nih.gov/24720702 — **Calibration / test.** C1: ION-3 LDV/SOF 8 wk 94 %; T: 12 wk 95 %

38. Afdhal N et al. Ledipasvir and sofosbuvir for untreated HCV genotype 1 infection. *N Engl J Med* 2014;370(20):1889-98. https://pubmed.ncbi.nlm.nih.gov/24725239 — **Test anchor.** ION-1 LDV/SOF 12 wk 99 %

39. Gane EJ et al. Efficacy of nucleotide polymerase inhibitor sofosbuvir plus the NS5A inhibitor ledipasvir or the NS5B non-nucleoside inhibitor GS-9669 against HCV genotype 1 infection. *Gastroenterology* 2014;146(3):736-743.e1. https://pubmed.ncbi.nlm.nih.gov/24262278 — **Calibration.** C2: ELECTRON LDV/SOF/RBV 6 wk 68 %; T: 12 wk 100 %

40. Feld JJ et al. Sofosbuvir and Velpatasvir for HCV Genotype 1, 2, 4, 5, and 6 Infection. *N Engl J Med* 2015;373(27):2599-607. https://pubmed.ncbi.nlm.nih.gov/26571066 — **Test anchor.** ASTRAL-1 SOF/VEL 12 wk 99 %

41. Foster GR et al. Sofosbuvir and Velpatasvir for HCV Genotype 2 and 3 Infection. *N Engl J Med* 2015;373(27):2608-17. https://pubmed.ncbi.nlm.nih.gov/26575258 — **Test anchor.** ASTRAL-2/3: SOF/VEL GT2 99 %, GT3 95 %; SOF+RBV GT2 94 %, GT3 24 wk 80 %

42. Zeuzem S et al. Glecaprevir-Pibrentasvir for 8 or 12 Weeks in HCV Genotype 1 or 3 Infection. *N Engl J Med* 2018;378(4):354-369. https://pubmed.ncbi.nlm.nih.gov/29365309 — **Test anchor.** ENDURANCE-1/3: G/P GT1 8 wk 99.1 %, GT3 12 wk 95 %, GT3 8 wk 95 %

43. Forns X et al. Glecaprevir plus pibrentasvir for chronic hepatitis C virus genotype 1, 2, 4, 5, or 6 infection in adults with compensated cirrhosis (EXPEDITION-1): a single-arm, open-label, multicentre phase 3 trial. *Lancet Infect Dis* 2017;17(10):1062-1068. https://pubmed.ncbi.nlm.nih.gov/28818546 — **Test anchor.** EXPEDITION-1: G/P 12 wk in compensated cirrhosis

44. Gane EJ et al. Efficacy of ledipasvir and sofosbuvir, with or without ribavirin, for 12 weeks in patients with HCV genotype 3 or 6 infection. *Gastroenterology* 2015;149(6):1454-1461.e1. https://pubmed.ncbi.nlm.nih.gov/26261007 — **Test anchor.** LDV/SOF 12 wk GT3 64 %; with RBV 100 %

45. Lawitz E et al. Sofosbuvir for previously untreated chronic hepatitis C infection. *N Engl J Med* 2013;368(20):1878-87. https://pubmed.ncbi.nlm.nih.gov/23607594 — **Calibration / test.** C3/C4: FISSION SOF+RBV 12 wk GT2 97 %, GT3 56 %; T: NEUTRINO SOF+PR 90 %, PR 24 wk 67 %

46. Gane EJ et al. Nucleotide polymerase inhibitor sofosbuvir plus ribavirin for hepatitis C. *N Engl J Med* 2013;368(1):34-44. https://pubmed.ncbi.nlm.nih.gov/23281974 — **Background.** ELECTRON SOF+RBV pilot

47. Bourlière M et al. Sofosbuvir, Velpatasvir, and Voxilaprevir for Previously Treated HCV Infection. *N Engl J Med* 2017;376(22):2134-2146. https://pubmed.ncbi.nlm.nih.gov/28564569 — **Background.** SOF/VEL/VOX retreatment

---

## 7. Interferon-based therapy and host genetics

48. Fried MW et al. Peginterferon alfa-2a plus ribavirin for chronic hepatitis C virus infection. *N Engl J Med* 2002;347(13):975-82. https://pubmed.ncbi.nlm.nih.gov/12324553 — **Calibration / test.** C5/C6: Peg-IFN-a2a+RBV GT1 46 %, Peg-IFN alone GT1 21 %; T: high-VL GT1 41 %

49. Manns MP et al. Peginterferon alfa-2b plus ribavirin compared with interferon alfa-2b plus ribavirin for initial treatment of chronic hepatitis C: a randomised trial. *Lancet* 2001;358(9286):958-65. https://pubmed.ncbi.nlm.nih.gov/11583749 — **Calibration / test.** C7: GT2/3 ~80 %; T: Peg-IFN-a2b+RBV GT1 42 %

50. Ge D et al. Genetic variation in IL28B predicts hepatitis C treatment-induced viral clearance. *Nature* 2009;461(7262):399-401. https://pubmed.ncbi.nlm.nih.gov/19684573 — **Background.** IL28B and treatment response (IFN Emax heterogeneity)

51. Thomas DL et al. Genetic variation in IL28B and spontaneous clearance of hepatitis C virus. *Nature* 2009;461(7265):798-801. https://pubmed.ncbi.nlm.nih.gov/19759533 — **Background.** IL28B and spontaneous clearance

52. Suppiah V et al. IL28B is associated with response to chronic hepatitis C interferon-alpha and ribavirin therapy. *Nat Genet* 2009;41(10):1100-4. https://pubmed.ncbi.nlm.nih.gov/19749758 — **Background.** IL28B GWAS

53. Tanaka Y et al. Genome-wide association of IL28B with response to pegylated interferon-alpha and ribavirin therapy for chronic hepatitis C. *Nat Genet* 2009;41(10):1105-9. https://pubmed.ncbi.nlm.nih.gov/19749757 — **Background.** IL28B GWAS

---

## 8. Fibrosis, HCC and outcomes after SVR

54. D'Ambrosio R et al. A morphometric and immunohistochemical study to assess the benefit of a sustained virological response in hepatitis C virus patients with cirrhosis. *Hepatology* 2012;56(2):532-43. https://pubmed.ncbi.nlm.nih.gov/22271347 — **Calibration.** C9: cirrhosis regression 61 % at 61 months after SVR

55. van der Meer AJ et al. Association between sustained virological response and all-cause mortality among patients with chronic hepatitis C and advanced hepatic fibrosis. *JAMA* 2012;308(24):2584-93. https://pubmed.ncbi.nlm.nih.gov/23268517 — **Calibration / test.** C10: 10-y HCC 21.8 % without SVR; T: 5.1 % with SVR

56. Morgan RL et al. Eradication of hepatitis C virus infection and the development of hepatocellular carcinoma: a meta-analysis of observational studies. *Ann Intern Med* 2013;158(5 Pt 1):329-37. https://pubmed.ncbi.nlm.nih.gov/23460056 — **Test anchor.** SVR and HCC: RR 0.24 (all), HR 0.23 (advanced)

57. Shiratori Y et al. Histologic improvement of fibrosis in patients with hepatitis C who have sustained response to interferon therapy. *Ann Intern Med* 2000;132(7):517-24. https://pubmed.ncbi.nlm.nih.gov/10744587 — **Background.** Fibrosis improvement after SVR

58. Backus LI et al. A sustained virologic response reduces risk of all-cause mortality in patients with hepatitis C. *Clin Gastroenterol Hepatol* 2011;9(6):509-516.e1. https://pubmed.ncbi.nlm.nih.gov/21397729 — **Background.** SVR and mortality

59. Friedman SL. Mechanisms of hepatic fibrogenesis. *Gastroenterology* 2008;134(6):1655-69. https://pubmed.ncbi.nlm.nih.gov/18471545 — **Background.** Hepatic fibrogenesis

60. Bataller R et al. Liver fibrosis. *J Clin Invest* 2005;115(2):209-18. https://pubmed.ncbi.nlm.nih.gov/15690074 — **Background.** Liver fibrosis

61. Singal A et al. Meta-analysis: surveillance with ultrasound for early-stage hepatocellular carcinoma in patients with cirrhosis. *Aliment Pharmacol Ther* 2009;30(1):37-47. https://pubmed.ncbi.nlm.nih.gov/19392863 — **Background.** HCC surveillance

62. Cacoub P et al. Extrahepatic manifestations of chronic hepatitis C virus infection. *Ther Adv Infect Dis* 2016;3(1):3-14. https://pubmed.ncbi.nlm.nih.gov/26862398 — **Background.** Extrahepatic manifestations
