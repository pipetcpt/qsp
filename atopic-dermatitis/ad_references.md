# Atopic Dermatitis QSP Model — References

Rebuilt on 2026-12-12 during model validation (v2). Every entry was generated from PubMed E-utilities metadata
for its PMID, so title, authors, journal and year match PubMed. Notes say how each source is used in
`ad_mrgsolve_model.R`. v1 had 52 entries of which 37 pointed to unrelated papers or were unverifiable.

## 1. Disease overview, epidemiology and guidelines

1. Langan SM, Irvine AD, Weidinger S. **Atopic dermatitis.** *Lancet. 2020;396(10247):345-360.* PMID: [32738956](https://pubmed.ncbi.nlm.nih.gov/32738956/)

2. Nutten S. **Atopic dermatitis: global epidemiology and risk factors.** *Ann Nutr Metab. 2015;66 Suppl 1:8-16.* PMID: [25925336](https://pubmed.ncbi.nlm.nih.gov/25925336/)

3. Drucker AM, Wang AR, Li WQ, et al. **The Burden of Atopic Dermatitis: Summary of a Report for the National Eczema Association.** *J Invest Dermatol. 2017;137(1):26-30.* PMID: [27616422](https://pubmed.ncbi.nlm.nih.gov/27616422/)

4. Wollenberg A, Barbarot S, Bieber T, et al. **Consensus-based European guidelines for treatment of atopic eczema (atopic dermatitis) in adults and children: part I.** *J Eur Acad Dermatol Venereol. 2018;32(5):657-682.* PMID: [29676534](https://pubmed.ncbi.nlm.nih.gov/29676534/)

5. Leung DY, Guttman-Yassky E. **Deciphering the complexities of atopic dermatitis: shifting paradigms in treatment approaches.** *J Allergy Clin Immunol. 2014;134(4):769-79.* PMID: [25282559](https://pubmed.ncbi.nlm.nih.gov/25282559/)

## 2. Epidermal barrier and filaggrin (barrier state B, TEWL, G2)

6. Palmer CN, Irvine AD, Terron-Kwiatkowski A, et al. **Common loss-of-function variants of the epidermal barrier protein filaggrin are a major predisposing factor for atopic dermatitis.** *Nat Genet. 2006;38(4):441-6.* PMID: [16550169](https://pubmed.ncbi.nlm.nih.gov/16550169/)

7. Brown SJ, McLean WH. **One remarkable molecule: filaggrin.** *J Invest Dermatol. 2012;132(3 Pt 2):751-62.* PMID: [22158554](https://pubmed.ncbi.nlm.nih.gov/22158554/)

8. Irvine AD, McLean WH, Leung DY. **Filaggrin mutations associated with skin and allergic diseases.** *N Engl J Med. 2011;365(14):1315-27.* PMID: [21991953](https://pubmed.ncbi.nlm.nih.gov/21991953/)

9. De Benedetto A, Rafaels NM, McGirt LY, et al. **Tight junction defects in patients with atopic dermatitis.** *J Allergy Clin Immunol. 2011;127(3):773-86.e1-7.* PMID: [21163515](https://pubmed.ncbi.nlm.nih.gov/21163515/)

10. Howell MD, Kim BE, Gao P, et al. **Cytokine modulation of atopic dermatitis filaggrin skin expression.** *J Allergy Clin Immunol. 2009;124(3 Suppl 2):R7-R12.* PMID: [19720210](https://pubmed.ncbi.nlm.nih.gov/19720210/)  
   _Use in model:_ IL-4/IL-13 down-regulate filaggrin (G2).

11. Howell MD, Fairchild HR, Kim BE, et al. **Th2 cytokines act on S100/A11 to downregulate keratinocyte differentiation.** *J Invest Dermatol. 2008;128(9):2248-58.* PMID: [18385759](https://pubmed.ncbi.nlm.nih.gov/18385759/)

## 3. Alarmins, ILC2 and S. aureus (ALM, ILC, SA states)

12. Kim BS, Siracusa MC, Saenz SA, et al. **TSLP elicits IL-33-independent innate lymphoid cell responses to promote skin inflammation.** *Sci Transl Med. 2013;5(170):170ra16.* PMID: [23363980](https://pubmed.ncbi.nlm.nih.gov/23363980/)

13. Cayrol C, Girard JP. **Interleukin-33 (IL-33): A nuclear cytokine from the IL-1 family.** *Immunol Rev. 2018;281(1):154-168.* PMID: [29247993](https://pubmed.ncbi.nlm.nih.gov/29247993/)

14. Moro K, Yamada T, Tanabe M, et al. **Innate production of T(H)2 cytokines by adipose tissue-associated c-Kit(+)Sca-1(+) lymphoid cells.** *Nature. 2010;463(7280):540-4.* PMID: [20023630](https://pubmed.ncbi.nlm.nih.gov/20023630/)

15. Noti M, Kim BS, Siracusa MC, et al. **Exposure to food allergens through inflamed skin promotes intestinal food allergy through the thymic stromal lymphopoietin-basophil axis.** *J Allergy Clin Immunol. 2014;133(5):1390-9, 1399.e1-6.* PMID: [24560412](https://pubmed.ncbi.nlm.nih.gov/24560412/)

16. Callewaert C, Nakatsuji T, Knight R, et al. **IL-4Rα Blockade by Dupilumab Decreases Staphylococcus aureus Colonization and Increases Microbial Diversity in Atopic Dermatitis.** *J Invest Dermatol. 2020;140(1):191-202.e7.* PMID: [31252032](https://pubmed.ncbi.nlm.nih.gov/31252032/)  
   _Use in model:_ Dupilumab lowers S. aureus abundance (SA state).

## 4. IL-4 / IL-13 signalling and IL-13 dominance (P4, S2, IgE)

17. Gour N, Wills-Karp M. **IL-4 and IL-13 signaling in allergic airway disease.** *Cytokine. 2015;75(1):68-78.* PMID: [26070934](https://pubmed.ncbi.nlm.nih.gov/26070934/)

18. Tsoi LC, Rodriguez E, Degenhardt F, et al. **Atopic Dermatitis Is an IL-13-Dominant Disease with Greater Molecular Heterogeneity Compared to Psoriasis.** *J Invest Dermatol. 2019;139(7):1480-1489.* PMID: [30641038](https://pubmed.ncbi.nlm.nih.gov/30641038/)  
   _Use in model:_ IL-13 dominates IL-4 in AD lesional skin (P4 = 0.10).

19. Guttman-Yassky E, Bissonnette R, Ungar B, et al. **Dupilumab progressively improves systemic and cutaneous abnormalities in patients with atopic dermatitis.** *J Allergy Clin Immunol. 2019;143(1):155-172.* PMID: [30194992](https://pubmed.ncbi.nlm.nih.gov/30194992/)

## 5. Itch: IL-31, neuronal IL-4Ra/JAK1 and nerve growth (ITCH state, W31, W31_4, EX_N)

20. Cevikbas F, Wang X, Akiyama T, et al. **A sensory neuron-expressed IL-31 receptor mediates T helper cell-dependent itch: Involvement of TRPV1 and TRPA1.** *J Allergy Clin Immunol. 2014;133(2):448-60.* PMID: [24373353](https://pubmed.ncbi.nlm.nih.gov/24373353/)

21. Trier AM, Kim BS. **Cytokine modulation of atopic itch.** *Curr Opin Immunol. 2018;54:7-12.* PMID: [29935376](https://pubmed.ncbi.nlm.nih.gov/29935376/)

22. Szegedi K, Kremer AE, Kezic S, et al. **Increased frequencies of IL-31-producing T cells are found in chronic atopic dermatitis skin.** *Exp Dermatol. 2012;21(6):431-6.* PMID: [22621183](https://pubmed.ncbi.nlm.nih.gov/22621183/)

23. Oetjen LK, Mack MR, Feng J, et al. **Sensory Neurons Co-opt Classical Immune Signaling Pathways to Mediate Chronic Itch.** *Cell. 2017;171(1):217-228.e13.* PMID: [28890086](https://pubmed.ncbi.nlm.nih.gov/28890086/)  
   _Use in model:_ Neuronal IL-4Ra/JAK1 signalling in chronic itch (W4N, JAK effect on EX_N).

24. Stott B, Lavender P, Lehmann S, et al. **Human IL-31 is induced by IL-4 and promotes TH2-driven inflammation.** *J Allergy Clin Immunol. 2013;132(2):446-54.e5.* PMID: [23694808](https://pubmed.ncbi.nlm.nih.gov/23694808/)  
   _Use in model:_ IL-4 induces IL-31 in human Th2 cells (W31_4).

25. Feld M, Garcia R, Buddenkotte J, et al. **The pruritus- and TH2-associated cytokine IL-31 promotes growth of sensory nerves.** *J Allergy Clin Immunol. 2016;138(2):500-508.e24.* PMID: [27212086](https://pubmed.ncbi.nlm.nih.gov/27212086/)  
   _Use in model:_ IL-31 promotes sensory nerve growth (persistent itch component).

## 6. Dupilumab: trials used for calibration and held-out checks

26. Beck LA, Thaçi D, Hamilton JD, et al. **Dupilumab treatment in adults with moderate-to-severe atopic dermatitis.** *N Engl J Med. 2014;371(2):130-9.* PMID: [25006719](https://pubmed.ncbi.nlm.nih.gov/25006719/)  
   _Use in model:_ Dupilumab phase 1/2: pruritus -55.7 vs -15.1 %; EASI-50 85 vs 35 %.

27. Thaçi D, Simpson EL, Beck LA, et al. **Efficacy and safety of dupilumab in adults with moderate-to-severe atopic dermatitis inadequately controlled by topical treatments: a randomised, placebo-controlled, dose-ranging phase 2b trial.** *Lancet. 2016;387(10013):40-52.* PMID: [26454361](https://pubmed.ncbi.nlm.nih.gov/26454361/)  
   _Use in model:_ Dose ranging: 100 mg Q4W -45 % EASI (fitted EC50_DUP); 300 mg Q4W, 200 mg Q2W, QW, placebo held out.

28. Simpson EL, Bieber T, Guttman-Yassky E, et al. **Two Phase 3 Trials of Dupilumab versus Placebo in Atopic Dermatitis.** *N Engl J Med. 2016;375(24):2335-2348.* PMID: [27690741](https://pubmed.ncbi.nlm.nih.gov/27690741/)  
   _Use in model:_ SOLO 1/2: EASI-75 51/44 % (Q2W), placebo 15/12 %; IGA 0/1 38/36 %; itch >=4 41/36 % — fitted and held-out targets.

29. Blauvelt A, de Bruin-Weller M, Gooderham M, et al. **Long-term management of moderate-to-severe atopic dermatitis with dupilumab and concomitant topical corticosteroids (LIBERTY AD CHRONOS): a 1-year, randomised, double-blinded, placebo-controlled, phase 3 trial.** *Lancet. 2017;389(10086):2287-2303.* PMID: [28478972](https://pubmed.ncbi.nlm.nih.gov/28478972/)  
   _Use in model:_ CHRONOS: placebo + TCS EASI-75 23 % (fitted TCSE); dupilumab Q2W + TCS 69 % (held out).

30. Worm M, Simpson EL, Thaçi D, et al. **Efficacy and Safety of Multiple Dupilumab Dose Regimens After Initial Successful Treatment in Patients With Atopic Dermatitis: A Randomized Clinical Trial.** *JAMA Dermatol. 2020;156(2):131-143.* PMID: [31876900](https://pubmed.ncbi.nlm.nih.gov/31876900/)  
   _Use in model:_ SOLO-CONTINUE: EASI-75 maintained 71.6 % (QW/Q2W), 54.9 % (Q8W), 30.4 % (placebo) — held out.

## 7. Dupilumab: pharmacokinetics and biomarkers

31. Kovalenko P, DiCioccio AT, Davis JD, et al. **Exploratory Population PK Analysis of Dupilumab, a Fully Human Monoclonal Antibody Against IL-4Rα, in Atopic Dermatitis Patients and Normal Volunteers.** *CPT Pharmacometrics Syst Pharmacol. 2016;5(11):617-624.* PMID: [27778477](https://pubmed.ncbi.nlm.nih.gov/27778477/)

32. Kovalenko P, Davis JD, Li M, et al. **Base and Covariate Population Pharmacokinetic Analyses of Dupilumab Using Phase 3 Data.** *Clin Pharmacol Drug Dev. 2020;9(6):756-767.* PMID: [32096596](https://pubmed.ncbi.nlm.nih.gov/32096596/)  
   _Use in model:_ 2-compartment model with linear + Michaelis-Menten elimination (model structure).

33. Kamal MA, Davis JD, Kovalenko P, et al. **Pharmacokinetics, pharmacodynamics, and exposure-efficacy of dupilumab in adults with atopic dermatitis.** *Clin Transl Sci. 2022;15(10):2342-2354.* PMID: [35986664](https://pubmed.ncbi.nlm.nih.gov/35986664/)

34. Hamilton JD, Harel S, Swanson BN, et al. **Dupilumab suppresses type 2 inflammatory biomarkers across multiple atopic, allergic diseases.** *Clin Exp Allergy. 2021;51(7):915-931.* PMID: [34037993](https://pubmed.ncbi.nlm.nih.gov/34037993/)  
   _Use in model:_ TARC, IgE and eosinophil changes on dupilumab — held-out biomarker checks.

35. Wechsler ME, Klion AD, Paggiaro P, et al. **Effect of Dupilumab on Blood Eosinophil Counts in Patients With Asthma, Chronic Rhinosinusitis With Nasal Polyps, Atopic Dermatitis, or Eosinophilic Esophagitis.** *J Allergy Clin Immunol Pract. 2022;10(10):2695-2709.* PMID: [35636689](https://pubmed.ncbi.nlm.nih.gov/35636689/)  
   _Use in model:_ Transient eosinophil rise at week 4 and decline by week 24 — held out.

## 8. IL-13 antibodies (tralokinumab, lebrikizumab)

36. Wollenberg A, Blauvelt A, Guttman-Yassky E, et al. **Tralokinumab for moderate-to-severe atopic dermatitis: results from two 52-week, randomized, double-blind, multicentre, placebo-controlled phase III trials (ECZTRA 1 and ECZTRA 2).** *Br J Dermatol. 2021;184(3):437-449.* PMID: [33000465](https://pubmed.ncbi.nlm.nih.gov/33000465/)  
   _Use in model:_ ECZTRA 1/2: EASI-75 25.0/33.2 % (fitted EC50_TRA); IGA 15.8/22.2 % held out.

37. Soehoel A, Larsen MS, Timmermann S. **Population Pharmacokinetics of Tralokinumab in Adult Subjects With Moderate to Severe Atopic Dermatitis.** *Clin Pharmacol Drug Dev. 2022;11(8):910-921.* PMID: [35671038](https://pubmed.ncbi.nlm.nih.gov/35671038/)

38. Silverberg JI, Guttman-Yassky E, Thaçi D, et al. **Two Phase 3 Trials of Lebrikizumab for Moderate-to-Severe Atopic Dermatitis.** *N Engl J Med. 2023;388(12):1080-1091.* PMID: [36920778](https://pubmed.ncbi.nlm.nih.gov/36920778/)  
   _Use in model:_ ADvocate 1/2: EASI-75 58.8/52.1 % — held out; under-predicted (see report).

39. Simpson EL, Gooderham M, Wollenberg A, et al. **Efficacy and Safety of Lebrikizumab in Combination With Topical Corticosteroids in Adolescents and Adults With Moderate-to-Severe Atopic Dermatitis: A Randomized Clinical Trial (ADhere).** *JAMA Dermatol. 2023;159(2):182-191.* PMID: [36630140](https://pubmed.ncbi.nlm.nih.gov/36630140/)

## 9. IL-31RA antibody (nemolizumab)

40. Ruzicka T, Hanifin JM, Furue M, et al. **Anti-Interleukin-31 Receptor A Antibody for Atopic Dermatitis.** *N Engl J Med. 2017;376(9):826-835.* PMID: [28249150](https://pubmed.ncbi.nlm.nih.gov/28249150/)  
   _Use in model:_ Phase 2: pruritus VAS -43.7/-59.8/-63.1 % at 0.1/0.5/2.0 mg/kg (0.1 and 0.5 fitted, 2.0 held out); EASI -42.3 %.

41. Kabashima K, Matsumura T, Komazaki H, et al. **Trial of Nemolizumab and Topical Agents for Atopic Dermatitis with Pruritus.** *N Engl J Med. 2020;383(2):141-150.* PMID: [32640132](https://pubmed.ncbi.nlm.nih.gov/32640132/)

42. Silverberg JI, Wollenberg A, Reich A, et al. **Nemolizumab with concomitant topical therapy in adolescents and adults with moderate-to-severe atopic dermatitis (ARCADIA 1 and ARCADIA 2): results from two replicate, double-blind, randomised controlled phase 3 trials.** *Lancet. 2024;404(10451):445-460.* PMID: [39067461](https://pubmed.ncbi.nlm.nih.gov/39067461/)  
   _Use in model:_ ARCADIA 1/2: EASI-75 44/42 % vs 29/30 % with TCS — held out.

43. Saito T, Iida S, Terao K, et al. **Dosage Optimization of Nemolizumab Using Population Pharmacokinetic and Pharmacokinetic-Pharmacodynamic Modeling and Simulation.** *J Clin Pharmacol. 2017;57(12):1564-1572.* PMID: [28703903](https://pubmed.ncbi.nlm.nih.gov/28703903/)

## 10. Oral JAK1 inhibitors (upadacitinib, abrocitinib)

44. Guttman-Yassky E, Teixeira HD, Simpson EL, et al. **Once-daily upadacitinib versus placebo in adolescents and adults with moderate-to-severe atopic dermatitis (Measure Up 1 and Measure Up 2): results from two replicate double-blind, randomised controlled phase 3 trials.** *Lancet. 2021;397(10290):2151-2168.* PMID: [34023008](https://pubmed.ncbi.nlm.nih.gov/34023008/)  
   _Use in model:_ Measure Up 1/2: EASI-75 70/60 % (15 mg, fitted IC50_UPA), 80/73 % (30 mg, held out).

45. Blauvelt A, Teixeira HD, Simpson EL, et al. **Efficacy and Safety of Upadacitinib vs Dupilumab in Adults With Moderate-to-Severe Atopic Dermatitis: A Randomized Clinical Trial.** *JAMA Dermatol. 2021;157(9):1047-1055.* PMID: [34347860](https://pubmed.ncbi.nlm.nih.gov/34347860/)  
   _Use in model:_ Heads Up: EASI-75 week 2 43.7 vs 17.4 %; itch week 1 -31.4 vs -8.8 % — held out.

46. Simpson EL, Sinclair R, Forman S, et al. **Efficacy and safety of abrocitinib in adults and adolescents with moderate-to-severe atopic dermatitis (JADE MONO-1): a multicentre, double-blind, randomised, placebo-controlled, phase 3 trial.** *Lancet. 2020;396(10246):255-266.* PMID: [32711801](https://pubmed.ncbi.nlm.nih.gov/32711801/)  
   _Use in model:_ JADE MONO-1: EASI-75 63 % (200 mg, fitted IC50_ABR) and 40 % (100 mg, held out).

47. Silverberg JI, Simpson EL, Thyssen JP, et al. **Efficacy and Safety of Abrocitinib in Patients With Moderate-to-Severe Atopic Dermatitis: A Randomized Clinical Trial.** *JAMA Dermatol. 2020;156(8):863-873.* PMID: [32492087](https://pubmed.ncbi.nlm.nih.gov/32492087/)  
   _Use in model:_ JADE MONO-2: EASI-75 61.0/44.5 %; PP-NRS >=4 55.3/45.2 % — held out.

48. Klünder B, Mittapalli RK, Mohamed MF, et al. **Population Pharmacokinetics of Upadacitinib Using the Immediate-Release and Extended-Release Formulations in Healthy Subjects and Subjects with Rheumatoid Arthritis: Analyses of Phase I-III Clinical Trials.** *Clin Pharmacokinet. 2019;58(8):1045-1058.* PMID: [30945116](https://pubmed.ncbi.nlm.nih.gov/30945116/)  
   _Use in model:_ Upadacitinib ER CL/F 53.7 L/h, Vss/F 294 L (PK parameters).

49. Ismail M, Doelger E, Eckert D, et al. **Population pharmacokinetic and exposure-response modelling to inform upadacitinib dose selection in adolescent and adult patients with atopic dermatitis.** *Br J Clin Pharmacol. 2023;89(10):3139-3151.* PMID: [37232215](https://pubmed.ncbi.nlm.nih.gov/37232215/)  
   _Use in model:_ 18 % higher upadacitinib AUC in AD than in healthy subjects (CL/F scaled).

50. Peeva E, Hodge MR, Kieras E, et al. **Evaluation of a Janus kinase 1 inhibitor, PF-04965842, in healthy subjects: A phase 1, randomized, placebo-controlled, dose-escalation study.** *Br J Clin Pharmacol. 2018;84(8):1776-1788.* PMID: [29672897](https://pubmed.ncbi.nlm.nih.gov/29672897/)  
   _Use in model:_ Abrocitinib Tmax <= 1 h, t1/2 2.8-5.2 h (PK parameters).

## 11. Topical therapy and comparative effectiveness

51. Lax SJ, Van Vogt E, Candy B, et al. **Topical anti-inflammatory treatments for eczema: network meta-analysis.** *Cochrane Database Syst Rev. 2024;8(8):CD015064.* PMID: [39105474](https://pubmed.ncbi.nlm.nih.gov/39105474/)

52. Drucker AM, Morra DE, Prieto-Merino D, et al. **Systemic Immunomodulatory Treatments for Atopic Dermatitis: Update of a Living Systematic Review and Network Meta-analysis.** *JAMA Dermatol. 2022;158(5):523-532.* PMID: [35293977](https://pubmed.ncbi.nlm.nih.gov/35293977/)

## 12. Biomarkers and outcome measures

53. Kakinuma T, Nakamura K, Wakugawa M, et al. **Thymus and activation-regulated chemokine in atopic dermatitis: Serum thymus and activation-regulated chemokine level is closely related with disease activity.** *J Allergy Clin Immunol. 2001;107(3):535-41.* PMID: [11240957](https://pubmed.ncbi.nlm.nih.gov/11240957/)

54. Hanifin JM, Thurston M, Omoto M, et al. **The eczema area and severity index (EASI): assessment of reliability in atopic dermatitis. EASI Evaluator Group.** *Exp Dermatol. 2001;10(1):11-8.* PMID: [11168575](https://pubmed.ncbi.nlm.nih.gov/11168575/)

55. . **Severity scoring of atopic dermatitis: the SCORAD index. Consensus Report of the European Task Force on Atopic Dermatitis.** *Dermatology. 1993;186(1):23-31.* PMID: [8435513](https://pubmed.ncbi.nlm.nih.gov/8435513/)

56. Chopra R, Vakharia PP, Sacotte R, et al. **Severity strata for Eczema Area and Severity Index (EASI), modified EASI, Scoring Atopic Dermatitis (SCORAD), objective SCORAD, Atopic Dermatitis Severity Index and body surface area in adolescents and adults with atopic dermatitis.** *Br J Dermatol. 2017;177(5):1316-1321.* PMID: [28485036](https://pubmed.ncbi.nlm.nih.gov/28485036/)

57. Schmitt J, Apfelbacher C, Spuls PI, et al. **The Harmonizing Outcome Measures for Eczema (HOME) roadmap: a methodological framework to develop core sets of outcome measurements in dermatology.** *J Invest Dermatol. 2015;135(1):24-30.* PMID: [25186228](https://pubmed.ncbi.nlm.nih.gov/25186228/)

## 13. Mathematical and QSP models of AD, tools

58. Domínguez-Hüttinger E, Christodoulides P, Miyauchi K, et al. **Mathematical modeling of atopic dermatitis reveals "double-switch" mechanisms underlying 4 common disease phenotypes.** *J Allergy Clin Immunol. 2017;139(6):1861-1872.e7.* PMID: [27931974](https://pubmed.ncbi.nlm.nih.gov/27931974/)

59. Miyano T, Irvine AD, Tanaka RJ. **A mathematical model to identify optimal combinations of drug targets for dupilumab poor responders in atopic dermatitis.** *Allergy. 2022;77(2):582-594.* PMID: [33894014](https://pubmed.ncbi.nlm.nih.gov/33894014/)

60. Leil TA, Bertz R. **Quantitative Systems Pharmacology can reduce attrition and improve productivity in pharmaceutical research and development.** *Front Pharmacol. 2014;5:247.* PMID: [25426074](https://pubmed.ncbi.nlm.nih.gov/25426074/)

61. Elmokadem A, Riggs MM, Baron KT. **Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial.** *CPT Pharmacometrics Syst Pharmacol. 2019;8(12):883-893.* PMID: [31652028](https://pubmed.ncbi.nlm.nih.gov/31652028/)

---

**Total: 61 references, all PMIDs verified against PubMed on 2026-12-12** (`python3 scripts/validate_refs.py atopic-dermatitis/ad_references.md`).

Label sources used without a PMID: Dupixent (dupilumab) USPI — F 64 %, Tmax 3-7 d, steady-state trough 73.3 ± 40.0 mg/L, 10-13 weeks to LLOQ;
Adbry (tralokinumab) USPI — CL 0.149 L/d, Vc 2.71 L, Vp 1.44 L, F 76 %, trough 98.0 ± 41.1 mg/L; Ebglyss (lebrikizumab) USPI — CL 0.156 L/d, V 5.14 L, F 86 %;
Nemluvio (nemolizumab) USPI — t1/2 ~19 d; Rinvoq (upadacitinib) and Cibinqo (abrocitinib) USPI — Tmax and half-life.
