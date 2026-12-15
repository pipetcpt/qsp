# CML QSP Model — References (v2, verified 2026-12-15)

Every PMID below was checked against PubMed E-utilities with
`python3 ../scripts/validate_refs.py cml_references.md`.
Tags: **[fit]** = target used to fit a parameter, **[held-out]** = used only to test
the model, **[input]** = measured value used directly as a parameter.
The anchor-by-anchor list is in `cml_validation_anchors.csv`.

## 1. BCR-ABL1 biology

1. Rowley JD. **Letter: A new consistent chromosomal abnormality in chronic myelogenous leukaemia identified by quinacrine fluorescence and Giemsa staining.** *Nature.* 1973;243(5405):290-293. https://pubmed.ncbi.nlm.nih.gov/4126434/
2. de Klein A, et al. **A cellular oncogene is translocated to the Philadelphia chromosome in chronic myelocytic leukaemia.** *Nature.* 1982;300(5894):765-767. https://pubmed.ncbi.nlm.nih.gov/6960256/
3. Lugo TG, et al. **Tyrosine kinase activity and transformation potency of bcr-abl oncogene products.** *Science.* 1990;247(4946):1079-1082. https://pubmed.ncbi.nlm.nih.gov/2408149/
4. Daley GQ, et al. **Induction of chronic myelogenous leukemia in mice by the P210bcr/abl gene of the Philadelphia chromosome.** *Science.* 1990;247(4944):824-830. https://pubmed.ncbi.nlm.nih.gov/2406902/
5. Quintás-Cardama A, Cortes J. **Molecular biology of bcr-abl1-positive chronic myeloid leukemia.** *Blood.* 2009;113(8):1619-1630. https://pubmed.ncbi.nlm.nih.gov/18827185/
6. Druker BJ, et al. **Effects of a selective inhibitor of the Abl tyrosine kinase on the growth of Bcr-Abl positive cells.** *Nat Med.* 1996;2(5):561-566. https://pubmed.ncbi.nlm.nih.gov/8616716/
7. Nagar B, et al. **Crystal structures of the kinase domain of c-Abl in complex with the small molecule inhibitors PD173955 and imatinib (STI-571).** *Cancer Res.* 2002;62(15):4236-4243. https://pubmed.ncbi.nlm.nih.gov/12154025/
8. Huang X, et al. **Estimations of the increasing prevalence and plateau prevalence of chronic myeloid leukemia in the era of tyrosine kinase inhibitor therapy.** *Cancer.* 2012;118(12):3123-3127. https://pubmed.ncbi.nlm.nih.gov/22294282/

## 2. Leukaemic stem cells

9. Holyoake T, et al. **Isolation of a highly quiescent subpopulation of primitive leukemic cells in chronic myeloid leukemia.** *Blood.* 1999;94(6):2056-2064. https://pubmed.ncbi.nlm.nih.gov/10477735/ — quiescent LSC pool Q.
10. Corbin AS, et al. **Human chronic myeloid leukemia stem cells are insensitive to imatinib despite inhibition of BCR-ABL activity.** *J Clin Invest.* 2011;121(1):396-409. https://pubmed.ncbi.nlm.nih.gov/21157039/ — LSC persistence on TKI.
11. Hamilton A, et al. **Chronic myeloid leukemia stem cells are not dependent on Bcr-Abl kinase activity for their survival.** *Blood.* 2012;119(6):1501-1510. https://pubmed.ncbi.nlm.nih.gov/22184410/
12. Holyoake TL, Vetrie D. **The chronic myeloid leukemia stem cell: stemming the tide of persistence.** *Blood.* 2017;129(12):1595-1606. https://pubmed.ncbi.nlm.nih.gov/28159740/
13. Dierks C, et al. **Expansion of Bcr-Abl-positive leukemic stem cells is dependent on Hedgehog pathway activation.** *Cancer Cell.* 2008;14(3):238-249. https://pubmed.ncbi.nlm.nih.gov/18772113/

## 3. Mathematical models of CML

14. Michor F, et al. **Dynamics of chronic myeloid leukaemia.** *Nature.* 2005;435(7046):1267-1270. https://pubmed.ncbi.nlm.nih.gov/15988530/ — **[input]** hierarchy, d0 = 0.003, d2 = 0.05, d3 = 1 /day; first and second slopes.
15. Roeder I, et al. **Dynamic modeling of imatinib-treated chronic myeloid leukemia: functional insights and clinical implications.** *Nat Med.* 2006;12(10):1181-1184. https://pubmed.ncbi.nlm.nih.gov/17013383/ — quiescent/cycling LSC exchange.
16. Tang M, et al. **Dynamics of chronic myeloid leukemia response to long-term targeted therapy reveal treatment effects on leukemic stem cells.** *Blood.* 2011;118(6):1622-1631. https://pubmed.ncbi.nlm.nih.gov/21653938/ — **[held-out]** first slope 0.052, second slope 0.0057 /day (imatinib).
17. Stein AM, et al. **BCR-ABL transcript dynamics support the hypothesis that leukemic stem cells are reduced during imatinib treatment.** *Clin Cancer Res.* 2011;17(21):6812-6821. https://pubmed.ncbi.nlm.nih.gov/21903771/
18. Horn M, et al. **Model-based decision rules reduce the risk of molecular relapse after cessation of tyrosine kinase inhibitor therapy in chronic myeloid leukemia.** *Blood.* 2013;121(2):378-384. https://pubmed.ncbi.nlm.nih.gov/23175686/
19. Leder K, et al. **Fitness conferred by BCR-ABL kinase domain mutations determines the risk of pre-existing resistance in chronic myeloid leukemia.** *PLoS One.* 2011;6(11):e27682. https://pubmed.ncbi.nlm.nih.gov/22140458/ — T315I subclone with neutral fitness.
20. Foo J, Michor F. **Evolution of resistance to targeted anti-cancer therapies during continuous and pulsed administration strategies.** *PLoS Comput Biol.* 2009;5(11):e1000557. https://pubmed.ncbi.nlm.nih.gov/19893626/
21. Hähnel T, et al. **Model-based inference and classification of immunologic control mechanisms from TKI cessation and dose reduction in patients with CML.** *Cancer Res.* 2020;80(11):2394-2406. https://pubmed.ncbi.nlm.nih.gov/32041835/ — immune-window structure of E.
22. Clapp GD, et al. **Implication of the autologous immune system in BCR-ABL transcript variations in chronic myelogenous leukemia patients treated with imatinib.** *Cancer Res.* 2015;75(19):4053-4062. https://pubmed.ncbi.nlm.nih.gov/26359456/
23. Fassoni AC, et al. **Reduced tyrosine kinase inhibitor dose is predicted to be as effective as standard dose in chronic myeloid leukemia: a simulation study based on phase III trial data.** *Haematologica.* 2018;103(11):1825-1834. https://pubmed.ncbi.nlm.nih.gov/29954936/
24. Karg E, et al. **Modelling of immune response in chronic myeloid leukemia patients suggests potential for treatment reduction prior to cessation.** *Front Oncol.* 2022;12:1028871. https://pubmed.ncbi.nlm.nih.gov/36568156/

## 4. Natural history and prognosis

25. Hehlmann R, et al. **Randomized comparison of busulfan and hydroxyurea in chronic myelogenous leukemia: prolongation of survival by hydroxyurea.** *Blood.* 1993;82(2):398-407. https://pubmed.ncbi.nlm.nih.gov/8329700/ — **[fit]** median survival 58.2 months on hydroxyurea → HBC.
26. Sokal JE, et al. **Prognostic discrimination in "good-risk" chronic granulocytic leukemia.** *Blood.* 1984;63(4):789-799. https://pubmed.ncbi.nlm.nih.gov/6584184/
27. Hasford J, et al. **Predicting complete cytogenetic response and subsequent progression-free survival in 2060 patients with CML on imatinib treatment: the EUTOS score.** *Blood.* 2011;118(3):686-692. https://pubmed.ncbi.nlm.nih.gov/21536864/

## 5. Front-line TKI trials

28. Druker BJ, et al. **Efficacy and safety of a specific inhibitor of the BCR-ABL tyrosine kinase in chronic myeloid leukemia.** *N Engl J Med.* 2001;344(14):1031-1037. https://pubmed.ncbi.nlm.nih.gov/11287972/
29. O'Brien SG, et al. **Imatinib compared with interferon and low-dose cytarabine for newly diagnosed chronic-phase chronic myeloid leukemia.** *N Engl J Med.* 2003;348(11):994-1004. https://pubmed.ncbi.nlm.nih.gov/12637609/
30. Druker BJ, et al. **Five-year follow-up of patients receiving imatinib for chronic myeloid leukemia.** *N Engl J Med.* 2006;355(23):2408-2417. https://pubmed.ncbi.nlm.nih.gov/17151364/ — **[fit]** CCyR by 12 months 69 %; **[held-out]** 7 % progression to AP/BC by 5 years.
31. Hochhaus A, et al. **Long-term outcomes of imatinib treatment for chronic myeloid leukemia.** *N Engl J Med.* 2017;376(10):917-927. https://pubmed.ncbi.nlm.nih.gov/28273028/
32. Saglio G, et al. **Nilotinib versus imatinib for newly diagnosed chronic myeloid leukemia.** *N Engl J Med.* 2010;362(24):2251-2259. https://pubmed.ncbi.nlm.nih.gov/20525993/ — **[fit]** MMR at 12 months 22 % (imatinib) and 44 % (nilotinib 300 mg BID).
33. Hochhaus A, et al. **Long-term benefits and risks of frontline nilotinib vs imatinib for chronic myeloid leukemia in chronic phase: 5-year update of the randomized ENESTnd trial.** *Leukemia.* 2016;30(5):1044-1054. https://pubmed.ncbi.nlm.nih.gov/26837842/ — **[fit]** imatinib MMR 60 % and MR4.5 31 % by 5 y; **[held-out]** nilotinib MMR 77 % and MR4.5 54 % by 5 y.
34. Hughes TP, et al. **Early molecular response predicts outcomes in patients with chronic myeloid leukemia in chronic phase treated with frontline nilotinib or imatinib.** *Blood.* 2014;123(9):1353-1360. https://pubmed.ncbi.nlm.nih.gov/24335106/ — **[held-out]** EMR failure at 3 months 33 % imatinib vs 9-11 % nilotinib.
35. Kantarjian H, et al. **Dasatinib versus imatinib in newly diagnosed chronic-phase chronic myeloid leukemia.** *N Engl J Med.* 2010;362(24):2260-2270. https://pubmed.ncbi.nlm.nih.gov/20525995/ — **[fit]** dasatinib MMR by 12 months 46 %; **[held-out]** imatinib 28 %.
36. Cortes JE, et al. **Final 5-year study results of DASISION: the Dasatinib Versus Imatinib Study in Treatment-Naïve Chronic Myeloid Leukemia Patients trial.** *J Clin Oncol.* 2016;34(20):2333-2340. https://pubmed.ncbi.nlm.nih.gov/27217448/ — **[fit]** imatinib EMR 64 %; **[held-out]** dasatinib EMR 84 %, MMR 76 % and MR4.5 42 % by 5 y.
37. Cortes JE, et al. **Phase III, randomized, open-label study of daily imatinib mesylate 400 mg versus 800 mg in patients with newly diagnosed, previously untreated chronic myeloid leukemia in chronic phase using molecular end points: Tyrosine Kinase Inhibitor Optimization and Selectivity study.** *J Clin Oncol.* 2010;28(3):424-430. https://pubmed.ncbi.nlm.nih.gov/20008622/ — **[held-out]** MMR at 12 months 46 % (800 mg) vs 40 % (400 mg).
38. Cortes JE, et al. **Bosutinib versus imatinib in newly diagnosed chronic-phase chronic myeloid leukemia: results from the BELA trial.** *J Clin Oncol.* 2012;30(28):3486-3492. https://pubmed.ncbi.nlm.nih.gov/22949154/
39. Hochhaus A, et al. **Asciminib in newly diagnosed chronic myeloid leukemia.** *N Engl J Med.* 2024;391(10):885-898. https://pubmed.ncbi.nlm.nih.gov/38820078/ — **[fit]** asciminib MMR at week 48 67.7 %; **[held-out]** imatinib stratum 40.2 %.

## 6. Later-line therapy and resistance

40. Réa D, et al. **A phase 3, open-label, randomized study of asciminib, a STAMP inhibitor, vs bosutinib in CML after 2 or more prior TKIs.** *Blood.* 2021;138(21):2031-2041. https://pubmed.ncbi.nlm.nih.gov/34407542/
41. Hughes TP, et al. **Asciminib in chronic myeloid leukemia after ABL kinase inhibitor failure.** *N Engl J Med.* 2019;381(24):2315-2326. https://pubmed.ncbi.nlm.nih.gov/31826340/ — **[fit]** MMR by 12 months 28 % in T315I patients on 200 mg BID → FT315.
42. Cortes JE, et al. **A phase 2 trial of ponatinib in Philadelphia chromosome-positive leukemias.** *N Engl J Med.* 2013;369(19):1783-1796. https://pubmed.ncbi.nlm.nih.gov/24180494/
43. Gorre ME, et al. **Clinical resistance to STI-571 cancer therapy caused by BCR-ABL gene mutation or amplification.** *Science.* 2001;293(5531):876-880. https://pubmed.ncbi.nlm.nih.gov/11423618/
44. Shah NP, et al. **Multiple BCR-ABL kinase domain mutations confer polyclonal resistance to the tyrosine kinase inhibitor imatinib (STI571) in chronic phase and blast crisis chronic myeloid leukemia.** *Cancer Cell.* 2002;2(2):117-125. https://pubmed.ncbi.nlm.nih.gov/12204532/
45. Corbin AS, et al. **Several Bcr-Abl kinase domain mutants associated with imatinib mesylate resistance remain sensitive to imatinib.** *Blood.* 2003;101(11):4611-4614. https://pubmed.ncbi.nlm.nih.gov/12576318/
46. O'Hare T, et al. **In vitro activity of Bcr-Abl inhibitors AMN107 and BMS-354825 against clinically relevant imatinib-resistant Abl kinase domain mutants.** *Cancer Res.* 2005;65(11):4500-4505. https://pubmed.ncbi.nlm.nih.gov/15930265/ — potency ranking (nilotinib 20×, dasatinib 325× imatinib; all inactive on T315I).
47. Wylie AA, et al. **The allosteric inhibitor ABL001 enables dual targeting of BCR-ABL1.** *Nature.* 2017;543(7647):733-737. https://pubmed.ncbi.nlm.nih.gov/28329763/
48. Soverini S, et al. **BCR-ABL kinase domain mutation analysis in chronic myeloid leukemia patients treated with tyrosine kinase inhibitors: recommendations from an expert panel on behalf of European LeukemiaNet.** *Blood.* 2011;118(5):1208-1215. https://pubmed.ncbi.nlm.nih.gov/21562040/

## 7. Pharmacokinetics and exposure-response

49. Peng B, et al. **Pharmacokinetics and pharmacodynamics of imatinib in a phase I trial with chronic myeloid leukemia patients.** *J Clin Oncol.* 2004;22(5):935-942. https://pubmed.ncbi.nlm.nih.gov/14990650/ — **[input]** imatinib t½ ~18 h, tmax 2-4 h.
50. Larson RA, et al. **Imatinib pharmacokinetics and its correlation with response and safety in chronic-phase chronic myeloid leukemia: a subanalysis of the IRIS study.** *Blood.* 2008;111(8):4022-4028. https://pubmed.ncbi.nlm.nih.gov/18256322/ — **[held-out]** steady-state Cmin 979 ± 530 ng/mL.
51. Guilhot F, et al. **Plasma exposure of imatinib and its correlation with clinical response in the Tyrosine Kinase Inhibitor Optimization and Selectivity Trial.** *Haematologica.* 2012;97(5):731-738. https://pubmed.ncbi.nlm.nih.gov/22315495/ — **[held-out]** median Cmin 2690 ng/mL at 800 mg/day.
52. White DL, et al. **OCT-1-mediated influx is a key determinant of the intracellular uptake of imatinib but not nilotinib (AMN107): reduced OCT-1 activity is the cause of low in vitro sensitivity to imatinib.** *Blood.* 2006;108(2):697-704. https://pubmed.ncbi.nlm.nih.gov/16597591/ — rationale for patient potency POT.
53. White DL, et al. **Chronic phase chronic myeloid leukemia patients with low OCT-1 activity randomized to high-dose imatinib achieve better responses and have lower failure rates than those randomized to standard-dose imatinib.** *Haematologica.* 2012;97(6):907-914. https://pubmed.ncbi.nlm.nih.gov/22207690/
54. Tanaka C, et al. **Clinical pharmacokinetics of the BCR-ABL tyrosine kinase inhibitor nilotinib.** *Clin Pharmacol Ther.* 2010;87(2):197-203. https://pubmed.ncbi.nlm.nih.gov/19924121/ — **[input]** nilotinib t½; **[held-out]** 82 % WBC reduction after 15 days of 400 mg BID.
55. Larson RA, et al. **Population pharmacokinetic and exposure-response analysis of nilotinib in patients with newly diagnosed Ph+ chronic myeloid leukemia in chronic phase.** *Eur J Clin Pharmacol.* 2012;68(5):723-733. https://pubmed.ncbi.nlm.nih.gov/22207416/
56. Christopher LJ, et al. **Metabolism and disposition of dasatinib after oral administration to humans.** *Drug Metab Dispos.* 2008;36(7):1357-1364. https://pubmed.ncbi.nlm.nih.gov/18420784/
57. Darstein C, et al. **Population pharmacokinetic modeling of asciminib in support of exposure-response and ethnic sensitivity analyses in patients with chronic myeloid leukemia.** *Cancer Chemother Pharmacol.* 2025;95:39. https://pubmed.ncbi.nlm.nih.gov/40019625/ — **[input]** CL/F 6.84 L/h; **[held-out]** daily AUC 12,600 ng·h/mL at 40 mg BID.

## 8. Treatment-free remission and immunity

58. Mahon FX, et al. **Discontinuation of imatinib in patients with chronic myeloid leukaemia who have maintained complete molecular remission for at least 2 years: the prospective, multicentre Stop Imatinib (STIM) trial.** *Lancet Oncol.* 2010;11(11):1029-1035. https://pubmed.ncbi.nlm.nih.gov/20965785/ — 40 of 42 relapses before 6 months.
59. Etienne G, et al. **Long-term follow-up of the French Stop Imatinib (STIM1) study in patients with chronic myeloid leukemia.** *J Clin Oncol.* 2017;35(3):298-305. https://pubmed.ncbi.nlm.nih.gov/28095277/
60. Ross DM, et al. **Safety and efficacy of imatinib cessation for CML patients with stable undetectable minimal residual disease: results from the TWISTER study.** *Blood.* 2013;122(4):515-522. https://pubmed.ncbi.nlm.nih.gov/23704092/
61. Saussele S, et al. **Discontinuation of tyrosine kinase inhibitor therapy in chronic myeloid leukaemia (EURO-SKI): a prespecified interim analysis of a prospective, multicentre, non-randomised, trial.** *Lancet Oncol.* 2018;19(6):747-757. https://pubmed.ncbi.nlm.nih.gov/29735299/ — **[fit]** molecular relapse-free survival 61 % at 6 months; **[held-out]** 50 % at 24 months, longer treatment → better.
62. Hochhaus A, et al. **Treatment-free remission following frontline nilotinib in patients with chronic myeloid leukemia in chronic phase: results from the ENESTfreedom study.** *Leukemia.* 2017;31(7):1525-1531. https://pubmed.ncbi.nlm.nih.gov/28218239/ — **[held-out]** 51.6 % in MMR at 48 weeks; 98.8 % regained MMR on re-treatment.
63. Imagawa J, et al. **Discontinuation of dasatinib in patients with chronic myeloid leukaemia who have maintained deep molecular response for longer than 1 year (DADI trial): a multicentre phase 2 trial.** *Lancet Haematol.* 2015;2(12):e528-e535. https://pubmed.ncbi.nlm.nih.gov/26686407/
64. Ilander M, et al. **Increased proportion of mature NK cells is associated with successful imatinib discontinuation in chronic myeloid leukemia.** *Leukemia.* 2017;31(5):1108-1116. https://pubmed.ncbi.nlm.nih.gov/27890936/

## 9. Response definitions and guidelines

65. Hochhaus A, et al. **European LeukemiaNet 2020 recommendations for treating chronic myeloid leukemia.** *Leukemia.* 2020;34(4):966-984. https://pubmed.ncbi.nlm.nih.gov/32127639/ — EMR, MMR, MR4, MR4.5 definitions.
66. Baccarani M, et al. **European LeukemiaNet recommendations for the management of chronic myeloid leukemia: 2013.** *Blood.* 2013;122(6):872-884. https://pubmed.ncbi.nlm.nih.gov/23803709/
67. Cross NC, et al. **Laboratory recommendations for scoring deep molecular responses following treatment for chronic myeloid leukemia.** *Leukemia.* 2015;29(5):999-1003. https://pubmed.ncbi.nlm.nih.gov/25652737/
