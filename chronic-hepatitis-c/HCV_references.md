# Chronic Hepatitis C — QSP Model References

> v2 (validated 2026-12-14). Every PMID below was checked against PubMed E-utilities with
> `python3 scripts/validate_refs.py chronic-hepatitis-c/HCV_references.md`.
> v1 (2026-06-23) had 65 entries of which only 37 matched their PMID; 23 wrong PMIDs were corrected,
> 7 off-topic or unfindable entries were removed, and 19 calibration/validation sources were added.
> Entries marked **[C]** are calibration targets and **[T]** held-out validation targets in
> `HCV_validate.R`; **[P]** marks parameter sources.

---

## 1. Epidemiology, natural history & reviews

1. **Polaris Observatory HCV Collaborators.** Global prevalence and genotype distribution of hepatitis C virus infection in 2015: a modelling study. *Lancet Gastroenterol Hepatol* 2017;2:161–176. https://pubmed.ncbi.nlm.nih.gov/28404132
2. **GBD 2016 Causes of Death Collaborators.** Global, regional, and national age-sex specific mortality for 264 causes of death, 1980–2016. *Lancet* 2017;390:1151–1210. https://pubmed.ncbi.nlm.nih.gov/28919116
3. **Stanaway JD et al.** The global burden of viral hepatitis from 1990 to 2013. *Lancet* 2016;388:1081–1088. https://pubmed.ncbi.nlm.nih.gov/27394647
4. **Manns MP et al.** Hepatitis C virus infection. *Nat Rev Dis Primers* 2017;3:17006. https://pubmed.ncbi.nlm.nih.gov/28252637
5. **Westbrook RH, Dusheiko G.** Natural history of hepatitis C. *J Hepatol* 2014;61:S58–S68. https://pubmed.ncbi.nlm.nih.gov/25443346
6. **Grebely J, Dore GJ.** What is killing people with hepatitis C virus infection? *Semin Liver Dis* 2011;31:331–339. https://pubmed.ncbi.nlm.nih.gov/22189973

## 2. HCV virology

7. **Moradpour D et al.** Replication of hepatitis C virus. *Nat Rev Microbiol* 2007;5:453–463. https://pubmed.ncbi.nlm.nih.gov/17487147
8. **Lindenbach BD, Rice CM.** The ins and outs of hepatitis C virus entry and assembly. *Nat Rev Microbiol* 2013;11:688–700. https://pubmed.ncbi.nlm.nih.gov/24018384
9. **Penin F et al.** Structural biology of hepatitis C virus. *Hepatology* 2004;39:5–19. https://pubmed.ncbi.nlm.nih.gov/14752815
10. **Lohmann V et al.** Replication of subgenomic hepatitis C virus RNAs in a hepatoma cell line. *Science* 1999;285:110–113. https://pubmed.ncbi.nlm.nih.gov/10390360
11. **Kandathil AJ et al.** Use of laser capture microdissection to map hepatitis C virus-positive hepatocytes in human liver. *Gastroenterology* 2013;145:1404–1413. https://pubmed.ncbi.nlm.nih.gov/23973767 **[P]** infected-hepatocyte fraction
12. **Wieland S et al.** Simultaneous detection of hepatitis C virus and interferon stimulated gene expression in infected human liver. *Hepatology* 2014;59:2121–2130. https://pubmed.ncbi.nlm.nih.gov/24122862 **[P]** infected fraction scales with viral load

## 3. Viral kinetics & mathematical modelling

13. **Neumann AU et al.** Hepatitis C viral dynamics in vivo and the antiviral efficacy of interferon-alpha therapy. *Science* 1998;282:103–107. https://pubmed.ncbi.nlm.nih.gov/9756471 **[P]** c = 6.2/d, δ = 0.14/d
14. **Neumann AU et al.** Differences in viral dynamics between genotypes 1 and 2 of hepatitis C virus. *J Infect Dis* 2000;182:28–35. https://pubmed.ncbi.nlm.nih.gov/10882578 **[P]** genotype-specific IFN efficacy
15. **Dahari H et al.** Modeling hepatitis C virus dynamics: liver regeneration and critical drug efficacy. *J Theor Biol* 2007;247:371–381. https://pubmed.ncbi.nlm.nih.gov/17451750 **[P]** critical efficacy / refractory hepatocytes
16. **Guedj J, Neumann AU.** Understanding hepatitis C viral dynamics with direct-acting antiviral agents due to the interplay between intracellular replication and cellular infection dynamics. *J Theor Biol* 2010;267:330–340. https://pubmed.ncbi.nlm.nih.gov/20831874 **[P]** non-cytolytic cure of infected cells
17. **Guedj J et al.** Modeling shows that the NS5A inhibitor daclatasvir has two modes of action and yields a shorter estimate of the hepatitis C virus half-life. *Proc Natl Acad Sci USA* 2013;110:3991–3996. https://pubmed.ncbi.nlm.nih.gov/23431163 **[P]** release block 99–99.9 %
18. **Snoeck E et al.** A comprehensive hepatitis C viral kinetic model explaining cure. *Clin Pharmacol Ther* 2010;87:706–713. https://pubmed.ncbi.nlm.nih.gov/20463660 **[P]** cure boundary (< 1 infected cell)
19. **Adiwijaya BS et al.** A multi-variant, viral dynamic model of genotype 1 HCV to assess the in vivo evolution of protease-inhibitor resistant variants. *PLoS Comput Biol* 2010;6:e1000745. https://pubmed.ncbi.nlm.nih.gov/20419154
20. **Rong L et al.** Rapid emergence of protease inhibitor resistance in hepatitis C virus. *Sci Transl Med* 2010;2:30ra32. https://pubmed.ncbi.nlm.nih.gov/20445200
21. **Perelson AS, Guedj J.** Modelling hepatitis C therapy — predicting effects of treatment. *Nat Rev Gastroenterol Hepatol* 2015;12:437–445. https://pubmed.ncbi.nlm.nih.gov/26122475

## 4. Innate immunity & host genetics

22. **Loo YM et al.** Distinct RIG-I and MDA5 signaling by RNA viruses in innate immunity. *J Virol* 2008;82:335–345. https://pubmed.ncbi.nlm.nih.gov/17942531
23. **Li K et al.** Immune evasion by hepatitis C virus NS3/4A protease-mediated cleavage of the Toll-like receptor 3 adaptor protein TRIF. *Proc Natl Acad Sci USA* 2005;102:2992–2997. https://pubmed.ncbi.nlm.nih.gov/15710891
24. **Meylan E et al.** Cardif is an adaptor protein in the RIG-I antiviral pathway and is targeted by hepatitis C virus. *Nature* 2005;437:1167–1172. https://pubmed.ncbi.nlm.nih.gov/16177806
25. **Ge D et al.** Genetic variation in IL28B predicts hepatitis C treatment-induced viral clearance. *Nature* 2009;461:399–401. https://pubmed.ncbi.nlm.nih.gov/19684573 **[P]** IFN-sensitivity variability
26. **Thomas DL et al.** Genetic variation in IL28B and spontaneous clearance of hepatitis C virus. *Nature* 2009;461:798–801. https://pubmed.ncbi.nlm.nih.gov/19759533
27. **Suppiah V et al.** IL28B is associated with response to chronic hepatitis C interferon-alpha and ribavirin therapy. *Nat Genet* 2009;41:1100–1104. https://pubmed.ncbi.nlm.nih.gov/19749758
28. **Tanaka Y et al.** Genome-wide association of IL28B with response to pegylated interferon-alpha and ribavirin therapy for chronic hepatitis C. *Nat Genet* 2009;41:1105–1109. https://pubmed.ncbi.nlm.nih.gov/19749757
29. **Rauch A et al.** Genetic variation in IL28B is associated with chronic hepatitis C and treatment failure: a genome-wide association study. *Gastroenterology* 2010;138:1338–1345. https://pubmed.ncbi.nlm.nih.gov/20060832

## 5. Adaptive immunity

30. **Thimme R et al.** Determinants of viral clearance and persistence during acute hepatitis C virus infection. *J Exp Med* 2001;194:1395–1406. https://pubmed.ncbi.nlm.nih.gov/11714747
31. **Rehermann B.** Hepatitis C virus versus innate and adaptive immune responses: a tale of coevolution and coexistence. *J Clin Invest* 2009;119:1745–1754. https://pubmed.ncbi.nlm.nih.gov/19587449
32. **Wherry EJ.** T cell exhaustion. *Nat Immunol* 2011;12:492–499. https://pubmed.ncbi.nlm.nih.gov/21739672
33. **Dazert E et al.** Loss of viral fitness and cross-recognition by CD8+ T cells limit HCV escape from a protective HLA-B27-restricted human immune response. *J Clin Invest* 2009;119:376–386. https://pubmed.ncbi.nlm.nih.gov/19139562

## 6. Sofosbuvir (NS5B) — discovery, PK and trials

34. **Sofia MJ et al.** Discovery of a β-D-2′-deoxy-2′-α-fluoro-2′-β-C-methyluridine nucleotide prodrug (PSI-7977) for the treatment of hepatitis C virus. *J Med Chem* 2010;53:7202–7218. https://pubmed.ncbi.nlm.nih.gov/20845908
35. **Kirby BJ et al.** Pharmacokinetic, pharmacodynamic, and drug-interaction profile of the hepatitis C virus NS5B polymerase inhibitor sofosbuvir. *Clin Pharmacokinet* 2015;54:677–690. https://pubmed.ncbi.nlm.nih.gov/25822283 **[P]** GS-331007 PK
36. **Gane EJ et al.** Nucleotide polymerase inhibitor sofosbuvir plus ribavirin for hepatitis C. *N Engl J Med* 2013;368:34–44. https://pubmed.ncbi.nlm.nih.gov/23281974
37. **Lawitz E et al.** Sofosbuvir for previously untreated chronic hepatitis C infection (FISSION). *N Engl J Med* 2013;368:1878–1887. https://pubmed.ncbi.nlm.nih.gov/23607594 **[C]** SOF+RBV GT2 97 %, Peg-IFN/RBV GT2 78 % · **[T]** GT3 56 % / 63 %

## 7. NS5A inhibitors (ledipasvir, velpatasvir) — PK and trials

38. **Lawitz EJ et al.** A phase 1, randomized, placebo-controlled, 3-day, dose-ranging study of GS-5885, an NS5A inhibitor, in patients with genotype 1 hepatitis C. *J Hepatol* 2012;57:24–31. https://pubmed.ncbi.nlm.nih.gov/22314425 **[P]** NS5A monotherapy log decline
39. **German P et al.** Clinical pharmacokinetics and pharmacodynamics of ledipasvir/sofosbuvir, a fixed-dose combination tablet for the treatment of hepatitis C. *Clin Pharmacokinet* 2016;55:1337–1351. https://pubmed.ncbi.nlm.nih.gov/27193156 **[P]** LDV PK
40. **Afdhal N et al.** Ledipasvir and sofosbuvir for untreated HCV genotype 1 infection (ION-1). *N Engl J Med* 2014;370:1889–1898. https://pubmed.ncbi.nlm.nih.gov/24725239 **[T]** 12 wk 99 %
41. **Afdhal N et al.** Ledipasvir and sofosbuvir for previously treated HCV genotype 1 infection (ION-2). *N Engl J Med* 2014;370:1483–1493. https://pubmed.ncbi.nlm.nih.gov/24725238
42. **Kowdley KV et al.** Ledipasvir and sofosbuvir for 8 or 12 weeks for chronic HCV without cirrhosis (ION-3). *N Engl J Med* 2014;370:1879–1888. https://pubmed.ncbi.nlm.nih.gov/24720702 **[C]** 8 wk 94 % · **[T]** 12 wk 95 %, relapse by baseline RNA
43. **Feld JJ et al.** Sofosbuvir and velpatasvir for HCV genotype 1, 2, 4, 5, and 6 infection (ASTRAL-1). *N Engl J Med* 2015;373:2599–2607. https://pubmed.ncbi.nlm.nih.gov/26571066 **[T]** 99 %
44. **Foster GR et al.** Sofosbuvir and velpatasvir for HCV genotype 2 and 3 infection (ASTRAL-2/3). *N Engl J Med* 2015;373:2608–2617. https://pubmed.ncbi.nlm.nih.gov/26575258 **[C]** GT3 SOF/VEL 95 % · **[T]** SOF+RBV 24 wk 80 %
45. **Curry MP et al.** Sofosbuvir and velpatasvir for HCV in patients with decompensated cirrhosis (ASTRAL-4). *N Engl J Med* 2015;373:2618–2628. https://pubmed.ncbi.nlm.nih.gov/26569658 **[C]** 12 wk 83 % · **[T]** +RBV 94 %, 24 wk 86 %
46. **Forns X et al.** Sofosbuvir compassionate use program for patients with severe recurrent hepatitis C after liver transplantation. *Hepatology* 2015;61:1485–1494. https://pubmed.ncbi.nlm.nih.gov/25557906

## 8. Glecaprevir/pibrentasvir (NS3/4A + NS5A)

47. **Zeuzem S et al.** Glecaprevir–pibrentasvir for 8 or 12 weeks in HCV genotype 1 or 3 infection (ENDURANCE-1/-3). *N Engl J Med* 2018;378:354–369. https://pubmed.ncbi.nlm.nih.gov/29365309 **[T]** GT1 8 wk 99 %, GT3 8 wk 95 %
48. **Kwo PY et al.** Glecaprevir and pibrentasvir yield high response rates in patients with HCV genotype 1–6 without cirrhosis. *J Hepatol* 2017;67:263–271. https://pubmed.ncbi.nlm.nih.gov/28412293
49. **Forns X et al.** Glecaprevir plus pibrentasvir for chronic hepatitis C virus genotype 1, 2, 4, 5, or 6 infection in adults with compensated cirrhosis (EXPEDITION-1). *Lancet Infect Dis* 2017;17:1062–1068. https://pubmed.ncbi.nlm.nih.gov/28818546 **[T]** 99 %
50. **Asselah T et al.** Efficacy and safety of glecaprevir/pibrentasvir in patients with chronic hepatitis C virus genotype 5 or 6 infection (ENDURANCE-5,6). *Lancet Gastroenterol Hepatol* 2019;4:45–51. https://pubmed.ncbi.nlm.nih.gov/30393106

## 9. Salvage regimens & resistance-associated substitutions

51. **Bourlière M et al.** Sofosbuvir, velpatasvir, and voxilaprevir for previously treated HCV infection. *N Engl J Med* 2017;376:2134–2146. https://pubmed.ncbi.nlm.nih.gov/28564569
52. **Jacobson IM et al.** Efficacy of 8 weeks of sofosbuvir, velpatasvir, and voxilaprevir in patients with chronic HCV infection: 2 phase 3 randomized trials. *Gastroenterology* 2017;153:113–122. https://pubmed.ncbi.nlm.nih.gov/28390869
53. **Pawlotsky JM.** Hepatitis C virus resistance to direct-acting antiviral drugs in interferon-free regimens. *Gastroenterology* 2016;151:70–86. https://pubmed.ncbi.nlm.nih.gov/27080301
54. **Zeuzem S et al.** NS5A resistance-associated substitutions in patients with genotype 1 hepatitis C virus: prevalence and effect on treatment outcome. *J Hepatol* 2017;66:910–918. https://pubmed.ncbi.nlm.nih.gov/28108232 **[P]** baseline RAS prevalence ~12–16 %

## 10. Peginterferon + ribavirin (historical)

55. **Manns MP et al.** Peginterferon alfa-2b plus ribavirin compared with interferon alfa-2b plus ribavirin for initial treatment of chronic hepatitis C: a randomised trial. *Lancet* 2001;358:958–965. https://pubmed.ncbi.nlm.nih.gov/11583749
56. **Fried MW et al.** Peginterferon alfa-2a plus ribavirin for chronic hepatitis C virus infection. *N Engl J Med* 2002;347:975–982. https://pubmed.ncbi.nlm.nih.gov/12324553 **[C]** GT1 48 wk 46 % · **[T]** GT2/3 76 %
57. **Hadziyannis SJ et al.** Peginterferon-alpha2a and ribavirin combination therapy in chronic hepatitis C: a randomized study of treatment duration and ribavirin dose. *Ann Intern Med* 2004;140:346–355. https://pubmed.ncbi.nlm.nih.gov/14996676 **[T]** GT1 24 wk 42 %
58. **McHutchison JG et al.** Peginterferon alfa-2b or alfa-2a with ribavirin for treatment of hepatitis C infection (IDEAL). *N Engl J Med* 2009;361:580–593. https://pubmed.ncbi.nlm.nih.gov/19625712
59. **Shiffman ML et al.** Peginterferon alfa-2a and ribavirin for 16 or 24 weeks in HCV genotype 2 or 3. *N Engl J Med* 2007;357:124–134. https://pubmed.ncbi.nlm.nih.gov/17625124
60. **Pawlotsky JM et al.** Antiviral action of ribavirin in chronic hepatitis C. *Gastroenterology* 2004;126:703–714. https://pubmed.ncbi.nlm.nih.gov/14988824 **[P]** RBV monotherapy effect ≤ 0.5 log
61. **De Franceschi L et al.** Hemolytic anemia induced by ribavirin therapy in patients with chronic hepatitis C virus infection: role of membrane oxidative damage. *Hepatology* 2000;31:997–1004. https://pubmed.ncbi.nlm.nih.gov/10733558 **[P]** RBV haemolysis

## 11. Liver fibrosis

62. **Poynard T et al.** Natural history of liver fibrosis progression in patients with chronic hepatitis C. *Lancet* 1997;349:825–832. https://pubmed.ncbi.nlm.nih.gov/9121257 **[C]** median 0.133 Metavir units/y
63. **Poynard T et al.** Rates and risk factors of liver fibrosis progression in patients with chronic hepatitis C. *J Hepatol* 2001;34:730–739. https://pubmed.ncbi.nlm.nih.gov/11434620
64. **Thein HH et al.** Estimation of stage-specific fibrosis progression rates in chronic hepatitis C virus infection: a meta-analysis and meta-regression. *Hepatology* 2008;48:418–431. https://pubmed.ncbi.nlm.nih.gov/18563841 **[C]** 16 % cirrhosis at 20 y
65. **Friedman SL.** Mechanisms of hepatic fibrogenesis. *Gastroenterology* 2008;134:1655–1669. https://pubmed.ncbi.nlm.nih.gov/18471545
66. **Bataller R, Brenner DA.** Liver fibrosis. *J Clin Invest* 2005;115:209–218. https://pubmed.ncbi.nlm.nih.gov/15690074
67. **Shiratori Y et al.** Histologic improvement of fibrosis in patients with hepatitis C who have sustained response to interferon therapy. *Ann Intern Med* 2000;132:517–524. https://pubmed.ncbi.nlm.nih.gov/10744587
68. **D'Ambrosio R et al.** A morphometric and immunohistochemical study to assess the benefit of a sustained virological response in hepatitis C virus patients with cirrhosis. *Hepatology* 2012;56:532–543. https://pubmed.ncbi.nlm.nih.gov/22271347 **[C]** 61 % cirrhosis regression 5 y after SVR
69. **Mallet V et al.** Brief communication: the relationship of regression of cirrhosis to outcome in chronic hepatitis C. *Ann Intern Med* 2008;149:399–403. https://pubmed.ncbi.nlm.nih.gov/18794559

## 12. SVR and long-term outcomes

70. **van der Meer AJ et al.** Association between sustained virological response and all-cause mortality among patients with chronic hepatitis C and advanced hepatic fibrosis. *JAMA* 2012;308:2584–2593. https://pubmed.ncbi.nlm.nih.gov/23268517 **[C]** 10-y HCC 21.8 %, liver failure 29.9 % without SVR · **[T]** 5.1 % / 2.1 % with SVR
71. **Morgan TR et al.** Outcome of sustained virological responders with histologically advanced chronic hepatitis C. *Hepatology* 2010;52:833–844. https://pubmed.ncbi.nlm.nih.gov/20564351
72. **Backus LI et al.** A sustained virologic response reduces risk of all-cause mortality in patients with hepatitis C. *Clin Gastroenterol Hepatol* 2011;9:509–516. https://pubmed.ncbi.nlm.nih.gov/21397729
73. **Fattovich G et al.** Morbidity and mortality in compensated cirrhosis type C: a retrospective follow-up study of 384 patients. *Gastroenterology* 1997;112:463–472. https://pubmed.ncbi.nlm.nih.gov/9024300
74. **Singal AG et al.** Meta-analysis: surveillance with ultrasound for early-stage hepatocellular carcinoma in patients with cirrhosis. *Aliment Pharmacol Ther* 2009;30:37–47. https://pubmed.ncbi.nlm.nih.gov/19392863

## 13. Extrahepatic manifestations

75. **Cacoub P et al.** Extrahepatic manifestations of chronic hepatitis C virus infection. *Ther Adv Infect Dis* 2016;3:3–14. https://pubmed.ncbi.nlm.nih.gov/26862398
76. **Sène D et al.** Hepatitis C virus-associated B-cell proliferation — the role of serum B lymphocyte stimulator (BLyS/BAFF). *Rheumatology (Oxford)* 2007;46:65–69. https://pubmed.ncbi.nlm.nih.gov/16782735

---

Labels (not in PubMed): SOVALDI, HARVONI, EPCLUSA, MAVYRET, PEGASYS and COPEGUS US prescribing information (Gilead, AbbVie, Genentech) — source of the PK exposure targets (AUC24, Cmax, t½) used in `HCV_validate.R`.
