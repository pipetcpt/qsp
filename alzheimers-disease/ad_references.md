# Alzheimer's disease QSP model — references

Rebuilt 2026-12-11 during scheduled validation (v2). Every entry below was generated from PubMed E-utilities metadata and checked with `scripts/validate_refs.py`. Entries marked *Calibration* or *Held-out check* are the sources of the numeric targets in `ad_mrgsolve_model.R` → `ad_validate()`. Values marked "full text" in the calibration table come from the paper body, not the abstract.

## 1. Amyloid cascade and APP processing

1. Hardy J, Selkoe DJ. The amyloid hypothesis of Alzheimer's disease: progress and problems on the road to therapeutics. Science. 2002;297(5580):353-6. [PMID: 12130773](https://pubmed.ncbi.nlm.nih.gov/12130773/)
2. Selkoe DJ, Hardy J. The amyloid hypothesis of Alzheimer's disease at 25 years. EMBO Mol Med. 2016;8(6):595-608. [PMID: 27025652](https://pubmed.ncbi.nlm.nih.gov/27025652/)
3. Holtzman DM, Morris JC, Goate AM. Alzheimer's disease: the challenge of the second century. Sci Transl Med. 2011;3(77):77sr1. [PMID: 21471435](https://pubmed.ncbi.nlm.nih.gov/21471435/)
4. Kayed R, Head E, Thompson JL, et al. Common structure of soluble amyloid oligomers implies common mechanism of pathogenesis. Science. 2003;300(5618):486-9. [PMID: 12702875](https://pubmed.ncbi.nlm.nih.gov/12702875/)
5. Walsh DM, Selkoe DJ. A beta oligomers - a decade of discovery. J Neurochem. 2007;101(5):1172-84. [PMID: 17286590](https://pubmed.ncbi.nlm.nih.gov/17286590/)
6. Vassar R, Bennett BD, Babu-Khan S, et al. Beta-secretase cleavage of Alzheimer's amyloid precursor protein by the transmembrane aspartic protease BACE. Science. 1999;286(5440):735-41. [PMID: 10531052](https://pubmed.ncbi.nlm.nih.gov/10531052/)

## 2. Abeta kinetics, ageing and APOE

7. Bateman RJ, Munsell LY, Morris JC, et al. Human amyloid-beta synthesis and clearance rates as measured in cerebrospinal fluid in vivo. Nat Med. 2006;12(7):856-61. [PMID: 16799555](https://pubmed.ncbi.nlm.nih.gov/16799555/) — *Calibration: Abeta FCR 8.3 %/h (KM30)*
8. Mawuenyega KG, Sigurdson W, Ovod V, et al. Decreased clearance of CNS beta-amyloid in Alzheimer's disease. Science. 2010;330(6012):1774. [PMID: 21148344](https://pubmed.ncbi.nlm.nih.gov/21148344/) — *Context: Abeta clearance reduced in AD*
9. Patterson BW, Elbert DL, Mawuenyega KG, et al. Age and amyloid effects on human central nervous system amyloid-beta kinetics. Ann Neurol. 2015;78(3):439-53. [PMID: 26040676](https://pubmed.ncbi.nlm.nih.gov/26040676/) — *Calibration: 2.5-fold slower Abeta turnover over five decades (AGE_FOLD, AGE_SPAN)*
10. Castellano JM, Kim J, Stewart FR, et al. Human apoE isoforms differentially regulate brain amyloid-β peptide clearance. Sci Transl Med. 2011;3(89):89ra57. [PMID: 21715678](https://pubmed.ncbi.nlm.nih.gov/21715678/) — *Basis of APOE e4 lowering Abeta clearance (APOE_CL1, APOE_CL2)*
11. Corder EH, Saunders AM, Strittmatter WJ, et al. Gene dose of apolipoprotein E type 4 allele and the risk of Alzheimer's disease in late onset families. Science. 1993;261(5123):921-3. [PMID: 8346443](https://pubmed.ncbi.nlm.nih.gov/8346443/)
12. Iliff JJ, Wang M, Liao Y, et al. A paravascular pathway facilitates CSF flow through the brain parenchyma and the clearance of interstitial solutes, including amyloid β. Sci Transl Med. 2012;4(147):147ra111. [PMID: 22896675](https://pubmed.ncbi.nlm.nih.gov/22896675/)
13. Nedergaard M, Goldman SA. Glymphatic failure as a final common pathway to dementia. Science. 2020;370(6512):50-56. [PMID: 33004510](https://pubmed.ncbi.nlm.nih.gov/33004510/)
14. Zlokovic BV. Neurovascular pathways to neurodegeneration in Alzheimer's disease and other disorders. Nat Rev Neurosci. 2011;12(12):723-38. [PMID: 22048062](https://pubmed.ncbi.nlm.nih.gov/22048062/)

## 3. Natural history, staging and biomarkers

15. Jansen WJ, Ossenkoppele R, Knol DL, et al. Prevalence of cerebral amyloid pathology in persons without dementia: a meta-analysis. JAMA. 2015;313(19):1924-38. [PMID: 25988462](https://pubmed.ncbi.nlm.nih.gov/25988462/) — *Calibration: amyloid prevalence by age and APOE genotype; 20-30 y to dementia (held out)*
16. Fortea J, Pegueroles J, Alcolea D, et al. APOE4 homozygozity represents a distinct genetic form of Alzheimer's disease. Nat Med. 2024;30(5):1284-1291. [PMID: 38710950](https://pubmed.ncbi.nlm.nih.gov/38710950/) — *Calibration: e4/e4 amyloid positivity by 65 y and symptom onset 65.1 y*
17. Villemagne VL, Burnham S, Bourgeat P, et al. Amyloid β deposition, neurodegeneration, and cognitive decline in sporadic Alzheimer's disease: a prospective cohort study. Lancet Neurol. 2013;12(4):357-67. [PMID: 23477989](https://pubmed.ncbi.nlm.nih.gov/23477989/) — *Calibration: accumulation rate (held out), positivity 17 y and memory impairment 3.3 y before dementia*
18. Jack CR Jr, Knopman DS, Jagust WJ, et al. Tracking pathophysiological processes in Alzheimer's disease: an updated hypothetical model of dynamic biomarkers. Lancet Neurol. 2013;12(2):207-16. [PMID: 23332364](https://pubmed.ncbi.nlm.nih.gov/23332364/)
19. Jack CR Jr, Bennett DA, Blennow K, et al. NIA-AA Research Framework: Toward a biological definition of Alzheimer's disease. Alzheimers Dement. 2018;14(4):535-562. [PMID: 29653606](https://pubmed.ncbi.nlm.nih.gov/29653606/)
20. Klunk WE, Koeppe RA, Price JC, et al. The Centiloid Project: standardizing quantitative amyloid plaque estimation by PET. Alzheimers Dement. 2015;11(1):1-15.e1-4. [PMID: 25443857](https://pubmed.ncbi.nlm.nih.gov/25443857/) — *Centiloid scale used for AB_P*
21. Blennow K, Zetterberg H. Biomarkers for Alzheimer's disease: current status and prospects for the future. J Intern Med. 2018;284(6):643-663. [PMID: 30051512](https://pubmed.ncbi.nlm.nih.gov/30051512/)
22. Shaw LM, Vanderstichele H, Knapik-Czajka M, et al. Cerebrospinal fluid biomarker signature in Alzheimer's disease neuroimaging initiative subjects. Ann Neurol. 2009;65(4):403-13. [PMID: 19296504](https://pubmed.ncbi.nlm.nih.gov/19296504/)
23. Palmqvist S, Janelidze S, Quiroz YT, et al. Discriminative Accuracy of Plasma Phospho-tau217 for Alzheimer Disease vs Other Neurodegenerative Disorders. JAMA. 2020;324(8):772-781. [PMID: 32722745](https://pubmed.ncbi.nlm.nih.gov/32722745/) — *Plasma p-tau217 as amyloid-linked tau marker (TAU_P)*
24. Mattsson-Carlgren N, Andersson E, Janelidze S, et al. Aβ deposition is associated with increases in soluble and phosphorylated tau that precede a positive Tau PET in Alzheimer's disease. Sci Adv. 2020;6(16):eaaz2387. [PMID: 32426454](https://pubmed.ncbi.nlm.nih.gov/32426454/) — *Soluble p-tau rises with Abeta before tau-PET (AB_O -> TAU_P -> TAU_T ordering)*

## 4. Tau pathology

25. Ballatore C, Lee VM, Trojanowski JQ. Tau-mediated neurodegeneration in Alzheimer's disease and related disorders. Nat Rev Neurosci. 2007;8(9):663-72. [PMID: 17684513](https://pubmed.ncbi.nlm.nih.gov/17684513/)
26. Iqbal K, Liu F, Gong CX, et al. Tau in Alzheimer disease and related tauopathies. Curr Alzheimer Res. 2010;7(8):656-64. [PMID: 20678074](https://pubmed.ncbi.nlm.nih.gov/20678074/)
27. Braak H, Braak E. Neuropathological stageing of Alzheimer-related changes. Acta Neuropathol. 1991;82(4):239-59. [PMID: 1759558](https://pubmed.ncbi.nlm.nih.gov/1759558/)
28. Goedert M, Spillantini MG. A century of Alzheimer's disease. Science. 2006;314(5800):777-81. [PMID: 17082447](https://pubmed.ncbi.nlm.nih.gov/17082447/)

## 5. Neuroinflammation, microglia and risk genes

29. Heneka MT, Carson MJ, El Khoury J, et al. Neuroinflammation in Alzheimer's disease. Lancet Neurol. 2015;14(4):388-405. [PMID: 25792098](https://pubmed.ncbi.nlm.nih.gov/25792098/)
30. Hickman S, Izzy S, Sen P, et al. Microglia in neurodegeneration. Nat Neurosci. 2018;21(10):1359-1369. [PMID: 30258234](https://pubmed.ncbi.nlm.nih.gov/30258234/)
31. Keren-Shaul H, Spinrad A, Weiner A, et al. A Unique Microglia Type Associated with Restricting Development of Alzheimer's Disease. Cell. 2017;169(7):1276-1290.e17. [PMID: 28602351](https://pubmed.ncbi.nlm.nih.gov/28602351/)
32. Ransohoff RM. How neuroinflammation contributes to neurodegeneration. Science. 2016;353(6301):777-83. [PMID: 27540165](https://pubmed.ncbi.nlm.nih.gov/27540165/)
33. Griciuc A, Serrano-Pozo A, Parrado AR, et al. Alzheimer's disease risk gene CD33 inhibits microglial uptake of amyloid beta. Neuron. 2013;78(4):631-43. [PMID: 23623698](https://pubmed.ncbi.nlm.nih.gov/23623698/)
34. Guerreiro R, Wojtas A, Bras J, et al. TREM2 variants in Alzheimer's disease. N Engl J Med. 2013;368(2):117-27. [PMID: 23150934](https://pubmed.ncbi.nlm.nih.gov/23150934/)
35. Lambert JC, Ibrahim-Verbaas CA, Harold D, et al. Meta-analysis of 74,046 individuals identifies 11 new susceptibility loci for Alzheimer's disease. Nat Genet. 2013;45(12):1452-8. [PMID: 24162737](https://pubmed.ncbi.nlm.nih.gov/24162737/)

## 6. Cholinergic system

36. Davies P, Maloney AJ. Selective loss of central cholinergic neurons in Alzheimer's disease. Lancet. 1976;2(8000):1403. [PMID: 63862](https://pubmed.ncbi.nlm.nih.gov/63862/)
37. Bartus RT, Dean RL 3rd, Beer B, et al. The cholinergic hypothesis of geriatric memory dysfunction. Science. 1982;217(4558):408-14. [PMID: 7046051](https://pubmed.ncbi.nlm.nih.gov/7046051/)
38. Whitehouse PJ, Price DL, Struble RG, et al. Alzheimer's disease and senile dementia: loss of neurons in the basal forebrain. Science. 1982;215(4537):1237-9. [PMID: 7058341](https://pubmed.ncbi.nlm.nih.gov/7058341/)

## 7. Symptomatic drugs: donepezil and memantine

39. Rogers SL, Cooper NM, Sukovaty R, et al. Pharmacokinetic and pharmacodynamic profile of donepezil HCl following multiple oral doses. Br J Clin Pharmacol. 1998;46 Suppl 1(Suppl 1):7-12. [PMID: 9839759](https://pubmed.ncbi.nlm.nih.gov/9839759/) — *Calibration: donepezil t1/2 79.5 h, Css 14.2 ng/mL at 5 mg*
40. Rogers SL, Farlow MR, Doody RS, et al. A 24-week, double-blind, placebo-controlled trial of donepezil in patients with Alzheimer's disease. Donepezil Study Group. Neurology. 1998;50(1):136-45. [PMID: 9443470](https://pubmed.ncbi.nlm.nih.gov/9443470/) — *Calibration: ADAS-cog 5 and 10 mg (full text), 6-week washout (held out)*
41. Periclou A, Ventura D, Rao N, et al. Pharmacokinetic study of memantine in healthy and renally impaired subjects. Clin Pharmacol Ther. 2006;79(1):134-43. [PMID: 16413248](https://pubmed.ncbi.nlm.nih.gov/16413248/) — *Calibration: memantine Cmax,ss 82 ng/mL at 10 mg bid*
42. Parsons CG, Stöffler A, Danysz W. Memantine: a NMDA receptor antagonist that improves memory by restoration of homeostasis in the glutamatergic system--too little activation is bad, too much is even worse. Neuropharmacology. 2007;53(6):699-723. [PMID: 17904591](https://pubmed.ncbi.nlm.nih.gov/17904591/)
43. Reisberg B, Doody R, Stöffler A, et al. Memantine in moderate-to-severe Alzheimer's disease. N Engl J Med. 2003;348(14):1333-41. [PMID: 12672860](https://pubmed.ncbi.nlm.nih.gov/12672860/)
44. Tariot PN, Farlow MR, Grossberg GT, et al. Memantine treatment in patients with moderate to severe Alzheimer disease already receiving donepezil: a randomized controlled trial. JAMA. 2004;291(3):317-24. [PMID: 14734594](https://pubmed.ncbi.nlm.nih.gov/14734594/) — *Held-out check: memantine adds benefit to donepezil in moderate-severe AD*
45. Schneider LS, Dagerman KS, Higgins JP, et al. Lack of evidence for the efficacy of memantine in mild Alzheimer disease. Arch Neurol. 2011;68(8):991-8. [PMID: 21482915](https://pubmed.ncbi.nlm.nih.gov/21482915/) — *Calibration: memantine ADAS-cog -1.33 in moderate AD; -0.17 in mild AD (held out)*
46. McShane R, Westby MJ, Roberts E, et al. Memantine for dementia. Cochrane Database Syst Rev. 2019;3(3):CD003154. [PMID: 30891742](https://pubmed.ncbi.nlm.nih.gov/30891742/)

## 8. Anti-amyloid antibodies: lecanemab, donanemab, aducanumab

47. Swanson CJ, Zhang Y, Dhadda S, et al. A randomized, double-blind, phase 2b proof-of-concept clinical trial in early Alzheimer's disease with lecanemab, an anti-Aβ protofibril antibody. Alzheimers Res Ther. 2021;13(1):80. [PMID: 33865446](https://pubmed.ncbi.nlm.nih.gov/33865446/)
48. van Dyck CH, Swanson CJ, Aisen P, et al. Lecanemab in Early Alzheimer's Disease. N Engl J Med. 2023;388(1):9-21. [PMID: 36449413](https://pubmed.ncbi.nlm.nih.gov/36449413/) — *Calibration: Clarity AD CDR-SB, centiloid and ARIA-E by APOE (full text); ADAS-Cog14 held out*
49. Hayato S, Takenaka O, Sreerama Reddy SH, et al. Population pharmacokinetic-pharmacodynamic analyses of amyloid positron emission tomography and plasma biomarkers for lecanemab in subjects with early Alzheimer's disease. CPT Pharmacometrics Syst Pharmacol. 2022;11(12):1578-1591. [PMID: 36165093](https://pubmed.ncbi.nlm.nih.gov/36165093/) — *Held-out check: lecanemab off-treatment amyloid recovery ~4 y; p-tau falls*
50. Majid O, Cao Y, Willis BA, et al. Population pharmacokinetics and exposure-response analyses of safety (ARIA-E and isolated ARIA-H) of lecanemab in subjects with early Alzheimer's disease. CPT Pharmacometrics Syst Pharmacol. 2024;13(12):2111-2123. [PMID: 39207112](https://pubmed.ncbi.nlm.nih.gov/39207112/) — *Lecanemab population PK (two-compartment)*
51. Mintun MA, Lo AC, Duggan Evans C, et al. Donanemab in Early Alzheimer's Disease. N Engl J Med. 2021;384(18):1691-1704. [PMID: 33720637](https://pubmed.ncbi.nlm.nih.gov/33720637/)
52. Sims JR, Zimmer JA, Evans CD, et al. Donanemab in Early Symptomatic Alzheimer Disease: The TRAILBLAZER-ALZ 2 Randomized Clinical Trial. JAMA. 2023;330(6):512-527. [PMID: 37459141](https://pubmed.ncbi.nlm.nih.gov/37459141/) — *Calibration: TRAILBLAZER-ALZ 2 CDR-SB, amyloid clearance and ARIA-E by APOE (full text); placebo and low/medium-tau results held out*
53. Shcherbinin S, Evans CD, Lu M, et al. Association of Amyloid Reduction After Donanemab Treatment With Tau Pathology and Clinical Outcomes: The TRAILBLAZER-ALZ Randomized Clinical Trial. JAMA Neurol. 2022;79(10):1015-1024. [PMID: 36094645](https://pubmed.ncbi.nlm.nih.gov/36094645/) — *Held-out check: 3.9 y to re-accumulate 24.1 CL after donanemab*
54. Pontecorvo MJ, Lu M, Burnham SC, et al. Association of Donanemab Treatment With Exploratory Plasma Biomarkers in Early Symptomatic Alzheimer Disease: A Secondary Analysis of the TRAILBLAZER-ALZ Randomized Clinical Trial. JAMA Neurol. 2022;79(12):1250-1259. [PMID: 36251300](https://pubmed.ncbi.nlm.nih.gov/36251300/) — *Held-out check: donanemab lowers plasma p-tau217 by week 12; NfL unchanged*
55. Gueorguieva I, Chow K, Chua L, et al. Donanemab exposure-response in early symptomatic Alzheimer's disease. Alzheimers Dement. 2025;21(7):e70491. [PMID: 40667684](https://pubmed.ncbi.nlm.nih.gov/40667684/) — *Calibration: donanemab t1/2 12.1 d; >15 ug/mL for amyloid reduction (held out)*
56. Gueorguieva I, Chow K, Chua L, et al. Donanemab exposure-response including TRAILBLAZER-ALZ 6 and long-term off-treatment data from TRAILBLAZER-ALZ 2. Alzheimers Dement. 2026;22(12). [PMID: 43150900](https://pubmed.ncbi.nlm.nih.gov/43150900/) — *Held-out check: post-treatment re-accumulation 2.4 CL/y (missed: model 4.4)*
57. Sevigny J, Chiao P, Bussière T, et al. The antibody aducanumab reduces Aβ plaques in Alzheimer's disease. Nature. 2016;537(7618):50-6. [PMID: 27582220](https://pubmed.ncbi.nlm.nih.gov/27582220/)

## 9. Amyloid-related imaging abnormalities (ARIA)

58. Sperling RA, Jack CR Jr, Black SE, et al. Amyloid-related imaging abnormalities in amyloid-modifying therapeutic trials: recommendations from the Alzheimer's Association Research Roundtable Workgroup. Alzheimers Dement. 2011;7(4):367-85. [PMID: 21784348](https://pubmed.ncbi.nlm.nih.gov/21784348/)
59. Hampel H, Elhage A, Cho M, et al. Amyloid-related imaging abnormalities (ARIA): radiological, biological and clinical characteristics. Brain. 2023;146(11):4414-4424. [PMID: 37280110](https://pubmed.ncbi.nlm.nih.gov/37280110/)
60. Salloway S, Chalkias S, Barkhof F, et al. Amyloid-Related Imaging Abnormalities in 2 Phase 3 Studies Evaluating Aducanumab in Patients With Early Alzheimer Disease. JAMA Neurol. 2022;79(1):13-21. [PMID: 34807243](https://pubmed.ncbi.nlm.nih.gov/34807243/)
61. Honig LS, Barakos J, Dhadda S, et al. ARIA in patients treated with lecanemab (BAN2401) in a phase 2 study in early Alzheimer's disease. Alzheimers Dement (N Y). 2023;9(1):e12377. [PMID: 36949897](https://pubmed.ncbi.nlm.nih.gov/36949897/)

## 10. BACE1 inhibition

62. Kennedy ME, Stamford AW, Chen X, et al. The BACE1 inhibitor verubecestat (MK-8931) reduces CNS β-amyloid in animal models and in Alzheimer's disease patients. Sci Transl Med. 2016;8(363):363ra150. [PMID: 27807285](https://pubmed.ncbi.nlm.nih.gov/27807285/) — *Calibration: verubecestat CSF Abeta reduction (full text 57 % / 79 %)*
63. Egan MF, Kost J, Tariot PN, et al. Randomized Trial of Verubecestat for Mild-to-Moderate Alzheimer's Disease. N Engl J Med. 2018;378(18):1691-1703. [PMID: 29719179](https://pubmed.ncbi.nlm.nih.gov/29719179/) — *Calibration: EPOCH placebo ADAS-cog +7.7; held-out: null verubecestat effect*
64. Egan MF, Kost J, Voss T, et al. Randomized Trial of Verubecestat for Prodromal Alzheimer's Disease. N Engl J Med. 2019;380(15):1408-1420. [PMID: 30970186](https://pubmed.ncbi.nlm.nih.gov/30970186/)
