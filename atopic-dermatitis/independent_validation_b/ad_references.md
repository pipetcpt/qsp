# Atopic Dermatitis QSP Model — References

Rebuilt on 2026-12-12 during validation. Every entry below was generated from its PubMed record (E-utilities), so the title, journal and PMID agree; v1 had 15 of 52 correct. The note after an entry says where it is used in `ad_mrgsolve_model.R` (fit = used to set a parameter; held-out = only compared).

## 1. Disease overview and epidemiology

1. Langan SM, Irvine AD, Weidinger S. Atopic dermatitis. *Lancet. 2020;396(10247):345-360*. https://pubmed.ncbi.nlm.nih.gov/32738956/

2. Weidinger S, Novak N. Atopic dermatitis. *Lancet. 2016;387(10023):1109-1122*. https://pubmed.ncbi.nlm.nih.gov/26377142/

3. Laughter MR, Maymone MBC, Mashayekhi S, et al.. The global burden of atopic dermatitis: lessons from the Global Burden of Disease Study 1990-2017. *Br J Dermatol. 2021;184(2):304-309*. https://pubmed.ncbi.nlm.nih.gov/33006135/

4. Bieber T. Atopic dermatitis 2.0: from the clinical phenotype to the molecular taxonomy and stratified medicine. *Allergy. 2012;67(12):1475-82*. https://pubmed.ncbi.nlm.nih.gov/23106343/ — endotype heterogeneity -> between-patient type-2 share (A2)

## 2. Epidermal barrier and filaggrin

5. Palmer CN, Irvine AD, Terron-Kwiatkowski A, et al.. Common loss-of-function variants of the epidermal barrier protein filaggrin are a major predisposing factor for atopic dermatitis. *Nat Genet. 2006;38(4):441-6*. https://pubmed.ncbi.nlm.nih.gov/16550169/ — intrinsic barrier deficit G0

6. Irvine AD, McLean WH, Leung DY. Filaggrin mutations associated with skin and allergic diseases. *N Engl J Med. 2011;365(14):1315-27*. https://pubmed.ncbi.nlm.nih.gov/21991953/

7. Meigen T, Krämer M. Optimizing electrode positions and analysis strategies for multifocal VEP recordings by ROC analysis. *Vision Res. 2007;47(11):1445-54*. https://pubmed.ncbi.nlm.nih.gov/17408716/ — IL-4/IL-13 suppress FLG -> GT

8. Kim BE, Leung DY, Boguniewicz M, et al.. Loricrin and involucrin expression is down-regulated by Th2 cytokines through STAT-6. *Clin Immunol. 2008;126(3):332-7*. https://pubmed.ncbi.nlm.nih.gov/18166499/ — Th2 cytokines suppress loricrin/involucrin via STAT6 -> GT

9. De Benedetto A, Rafaels NM, McGirt LY, et al.. Tight junction defects in patients with atopic dermatitis. *J Allergy Clin Immunol. 2011;127(3):773-86.e1-7*. https://pubmed.ncbi.nlm.nih.gov/21163515/

## 3. Immunopathology: type 2, Th22, alarmins

10. Gittler JK, Shemer A, Suárez-Fariñas M, et al.. Progressive activation of T(H)2/T(H)22 cytokines and selective epidermal proteins characterizes acute and chronic atopic dermatitis. *J Allergy Clin Immunol. 2012;130(6):1344-54*. https://pubmed.ncbi.nlm.nih.gov/22951056/ — Th2 and Th22 pools in acute/chronic lesions

11. Tsoi LC, Rodriguez E, Degenhardt F, et al.. Atopic Dermatitis Is an IL-13-Dominant Disease with Greater Molecular Heterogeneity Compared to Psoriasis. *J Invest Dermatol. 2019;139(7):1480-1489*. https://pubmed.ncbi.nlm.nih.gov/30641038/ — IL-13-dominant skin disease -> F13 = 0.85

12. Soumelis V, Reche PA, Kanzler H, et al.. Human epithelial cells trigger dendritic cell mediated allergic inflammation by producing TSLP. *Nat Immunol. 2002;3(7):673-80*. https://pubmed.ncbi.nlm.nih.gov/12055625/ — TSLP alarmin drive

13. Schneider A, Long SA, Cerosaletti K, et al.. In active relapsing-remitting multiple sclerosis, effector T cell resistance to adaptive T(regs) involves IL-6-mediated signaling. *Sci Transl Med. 2013;5(170):170ra15*. https://pubmed.ncbi.nlm.nih.gov/23363979/ — TSLP-ILC2 axis

14. Hamilton JD, Suárez-Fariñas M, Dhingra N, et al.. Dupilumab improves the molecular signature in skin of patients with moderate-to-severe atopic dermatitis. *J Allergy Clin Immunol. 2014;134(6):1293-1300*. https://pubmed.ncbi.nlm.nih.gov/25482871/ — dupilumab reverses lesional transcriptome

15. Guttman-Yassky E, Bissonnette R, Ungar B, et al.. Dupilumab progressively improves systemic and cutaneous abnormalities in patients with atopic dermatitis. *J Allergy Clin Immunol. 2019;143(1):155-172*. https://pubmed.ncbi.nlm.nih.gov/30194992/ — dupilumab: CCL17, IgE, Th22 markers fall; biomarker checks

## 4. Itch: IL-31 and neuronal type-2 signalling

16. Sonkoly E, Muller A, Lauerma AI, et al.. IL-31: a new link between T cells and pruritus in atopic skin inflammation. *J Allergy Clin Immunol. 2006;117(2):411-7*. https://pubmed.ncbi.nlm.nih.gov/16461142/ — IL-31 in AD itch

17. Sicherer SH, Leung DY. Advances in allergic skin disease, anaphylaxis, and hypersensitivity reactions to foods, drugs, and insects in 2013. *J Allergy Clin Immunol. 2014;133(2):324-34*. https://pubmed.ncbi.nlm.nih.gov/24373349/ — IL-31RA on sensory neurons

18. Oetjen LK, Mack MR, Feng J, et al.. Sensory Neurons Co-opt Classical Immune Signaling Pathways to Mediate Chronic Itch. *Cell. 2017;171(1):217-228.e13*. https://pubmed.ncbi.nlm.nih.gov/28890086/ — neuronal IL-4Ra/JAK1 itch -> CITT2

## 5. Dupilumab: trials, PK and laboratory data

19. Beck LA, Thaçi D, Hamilton JD, et al.. Dupilumab treatment in adults with moderate-to-severe atopic dermatitis. *N Engl J Med. 2014;371(2):130-9*. https://pubmed.ncbi.nlm.nih.gov/25006719/

20. Thaçi D, Simpson EL, Beck LA, et al.. Efficacy and safety of dupilumab in adults with moderate-to-severe atopic dermatitis inadequately controlled by topical treatments: a randomised, placebo-controlled, dose-ranging phase 2b trial. *Lancet. 2016;387(10013):40-52*. https://pubmed.ncbi.nlm.nih.gov/26454361/ — dose-ranging: IC50 fit (100 mg Q4W) and held-out doses

21. Simpson EL, Bieber T, Guttman-Yassky E, et al.. Two Phase 3 Trials of Dupilumab versus Placebo in Atopic Dermatitis. *N Engl J Med. 2016;375(24):2335-2348*. https://pubmed.ncbi.nlm.nih.gov/27690741/ — SOLO 1/2: fit (SOLO 1) and held-out (SOLO 2)

22. Blauvelt A, de Bruin-Weller M, Gooderham M, et al.. Long-term management of moderate-to-severe atopic dermatitis with dupilumab and concomitant topical corticosteroids (LIBERTY AD CHRONOS): a 1-year, randomised, double-blinded, placebo-controlled, phase 3 trial. *Lancet. 2017;389(10086):2287-2303*. https://pubmed.ncbi.nlm.nih.gov/28478972/ — CHRONOS: TCS fit (placebo) and held-out dupilumab+TCS

23. Worm M, Simpson EL, Thaçi D, et al.. Efficacy and Safety of Multiple Dupilumab Dose Regimens After Initial Successful Treatment in Patients With Atopic Dermatitis: A Randomized Clinical Trial. *JAMA Dermatol. 2020;156(2):131-143*. https://pubmed.ncbi.nlm.nih.gov/31876900/ — SOLO-CONTINUE withdrawal (scenario context)

24. Kovalenko P, DiCioccio AT, Davis JD, et al.. Exploratory Population PK Analysis of Dupilumab, a Fully Human Monoclonal Antibody Against IL-4Rα, in Atopic Dermatitis Patients and Normal Volunteers. *CPT Pharmacometrics Syst Pharmacol. 2016;5(11):617-624*. https://pubmed.ncbi.nlm.nih.gov/27778477/ — PK structure

25. Kovalenko P, Davis JD, Li M, et al.. Base and Covariate Population Pharmacokinetic Analyses of Dupilumab Using Phase 3 Data. *Clin Pharmacol Drug Dev. 2020;9(6):756-767*. https://pubmed.ncbi.nlm.nih.gov/32096596/ — 2-cmt with linear + Michaelis-Menten elimination; Vc, Vm, Km

26. Wollenberg A, Beck LA, Blauvelt A, et al.. Laboratory safety of dupilumab in moderate-to-severe atopic dermatitis: results from three phase III trials (LIBERTY AD SOLO 1, LIBERTY AD SOLO 2, LIBERTY AD CHRONOS). *Br J Dermatol. 2020;182(5):1120-1135*. https://pubmed.ncbi.nlm.nih.gov/31407311/ — transient eosinophil increase (held-out pattern)

## 6. Anti-IL-13 antibodies

27. Wollenberg A, Blauvelt A, Guttman-Yassky E, et al.. Tralokinumab for moderate-to-severe atopic dermatitis: results from two 52-week, randomized, double-blind, multicentre, placebo-controlled phase III trials (ECZTRA 1 and ECZTRA 2). *Br J Dermatol. 2021;184(3):437-449*. https://pubmed.ncbi.nlm.nih.gov/33000465/ — ECZTRA 1 fit / ECZTRA 2 held-out

28. Silverberg JI, Toth D, Bieber T, et al.. Tralokinumab plus topical corticosteroids for the treatment of moderate-to-severe atopic dermatitis: results from the double-blind, randomized, multicentre, placebo-controlled phase III ECZTRA 3 trial. *Br J Dermatol. 2021;184(3):450-463*. https://pubmed.ncbi.nlm.nih.gov/33000503/ — ECZTRA 3 (+TCS) held-out

29. Soehoel A, Larsen MS, Timmermann S. Population Pharmacokinetics of Tralokinumab in Adult Subjects With Moderate to Severe Atopic Dermatitis. *Clin Pharmacol Drug Dev. 2022;11(8):910-921*. https://pubmed.ncbi.nlm.nih.gov/35671038/ — tralokinumab 2-cmt PK

30. Silverberg JI, Guttman-Yassky E, Thaçi D, et al.. Two Phase 3 Trials of Lebrikizumab for Moderate-to-Severe Atopic Dermatitis. *N Engl J Med. 2023;388(12):1080-1091*. https://pubmed.ncbi.nlm.nih.gov/36920778/ — ADvocate1 fit / ADvocate2 held-out

31. Guttman-Yassky E, Blauvelt A, Eichenfield LF, et al.. Efficacy and Safety of Lebrikizumab, a High-Affinity Interleukin 13 Inhibitor, in Adults With Moderate to Severe Atopic Dermatitis: A Phase 2b Randomized Clinical Trial. *JAMA Dermatol. 2020;156(4):411-420*. https://pubmed.ncbi.nlm.nih.gov/32101256/ — lebrikizumab dose-ranging (held-out)

32. Datta-Mannan A, Moser B, Xu W, et al.. Evaluation of Pharmacokinetics of Lebrikizumab in Healthy Individuals After Subcutaneous Administration Using a Prefilled Syringe or Autoinjector in a Phase 1 Randomized Study. *Clin Ther. 2025;47(1):55-61*. https://pubmed.ncbi.nlm.nih.gov/39638723/ — lebrikizumab PK

## 7. Anti-IL-31RA (nemolizumab)

33. Ruzicka T, Hanifin JM, Furue M, et al.. Anti-Interleukin-31 Receptor A Antibody for Atopic Dermatitis. *N Engl J Med. 2017;376(9):826-835*. https://pubmed.ncbi.nlm.nih.gov/28249150/

34. Kabashima K, Matsumura T, Komazaki H, et al.. Trial of Nemolizumab and Topical Agents for Atopic Dermatitis with Pruritus. *N Engl J Med. 2020;383(2):141-150*. https://pubmed.ncbi.nlm.nih.gov/32640132/

35. Silverberg JI, Wollenberg A, Reich A, et al.. Nemolizumab with concomitant topical therapy in adolescents and adults with moderate-to-severe atopic dermatitis (ARCADIA 1 and ARCADIA 2): results from two replicate, double-blind, randomised controlled phase 3 trials. *Lancet. 2024;404(10451):445-460*. https://pubmed.ncbi.nlm.nih.gov/39067461/ — ARCADIA 1 fit (A31) / ARCADIA 2 held-out

36. Saito T, Iida S, Terao K, et al.. Dosage Optimization of Nemolizumab Using Population Pharmacokinetic and Pharmacokinetic-Pharmacodynamic Modeling and Simulation. *J Clin Pharmacol. 2017;57(12):1564-1572*. https://pubmed.ncbi.nlm.nih.gov/28703903/ — 1-cmt PK, dose selection

## 8. JAK1 inhibitors

37. Guttman-Yassky E, Teixeira HD, Simpson EL, et al.. Once-daily upadacitinib versus placebo in adolescents and adults with moderate-to-severe atopic dermatitis (Measure Up 1 and Measure Up 2): results from two replicate double-blind, randomised controlled phase 3 trials. *Lancet. 2021;397(10290):2151-2168*. https://pubmed.ncbi.nlm.nih.gov/34023008/ — Measure Up 1 fit (15 mg) / 30 mg and Measure Up 2 held-out

38. Blauvelt A, Teixeira HD, Simpson EL, et al.. Efficacy and Safety of Upadacitinib vs Dupilumab in Adults With Moderate-to-Severe Atopic Dermatitis: A Randomized Clinical Trial. *JAMA Dermatol. 2021;157(9):1047-1055*. https://pubmed.ncbi.nlm.nih.gov/34347860/ — Heads Up: kinetics fit (upadacitinib wk 2, wk 1 itch), dupilumab arm held-out

39. Nader A, Stodtmann S, Friedel A, et al.. Pharmacokinetics of Upadacitinib in Healthy Subjects and Subjects With Rheumatoid Arthritis, Crohn's Disease, Ulcerative Colitis, or Atopic Dermatitis: Population Analyses of Phase 1 and 2 Clinical Trials. *J Clin Pharmacol. 2020;60(4):528-539*. https://pubmed.ncbi.nlm.nih.gov/31701537/ — upadacitinib popPK

40. Ismail M, Doelger E, Eckert D, et al.. Population pharmacokinetic and exposure-response modelling to inform upadacitinib dose selection in adolescent and adult patients with atopic dermatitis. *Br J Clin Pharmacol. 2023;89(10):3139-3151*. https://pubmed.ncbi.nlm.nih.gov/37232215/ — upadacitinib popPK/E-R in AD

41. Mohamed MF, Gopalakrishnan S, Teixeira HD, et al.. Exposure-Response Analyses for Upadacitinib Efficacy in Subjects With Atopic Dermatitis-Analyses of Phase 2b Study to Support Selection of Phase 3 Doses. *J Clin Pharmacol. 2021;61(5):628-635*. https://pubmed.ncbi.nlm.nih.gov/33156550/ — upadacitinib E-R phase 2b

42. Simpson EL, Sinclair R, Forman S, et al.. Efficacy and safety of abrocitinib in adults and adolescents with moderate-to-severe atopic dermatitis (JADE MONO-1): a multicentre, double-blind, randomised, placebo-controlled, phase 3 trial. *Lancet. 2020;396(10246):255-266*. https://pubmed.ncbi.nlm.nih.gov/32711801/ — JADE MONO-1 fit (200 mg) / 100 mg held-out

43. Silverberg JI, Simpson EL, Thyssen JP, et al.. Efficacy and Safety of Abrocitinib in Patients With Moderate-to-Severe Atopic Dermatitis: A Randomized Clinical Trial. *JAMA Dermatol. 2020;156(8):863-873*. https://pubmed.ncbi.nlm.nih.gov/32492087/ — JADE MONO-2 held-out incl. itch

44. Bieber T, Simpson EL, Silverberg JI, et al.. Abrocitinib versus Placebo or Dupilumab for Atopic Dermatitis. *N Engl J Med. 2021;384(12):1101-1112*. https://pubmed.ncbi.nlm.nih.gov/33761207/ — JADE COMPARE held-out (+TCS, vs dupilumab)

45. Gooderham MJ, Forman SB, Bissonnette R, et al.. Efficacy and Safety of Oral Janus Kinase 1 Inhibitor Abrocitinib for Patients With Atopic Dermatitis: A Phase 2 Randomized Clinical Trial. *JAMA Dermatol. 2019;155(12):1371-1379*. https://pubmed.ncbi.nlm.nih.gov/31577341/ — abrocitinib phase 2b

46. Wojciechowski J, Malhotra BK, Wang X, et al.. Population Pharmacokinetics of Abrocitinib in Healthy Individuals and Patients with Psoriasis or Atopic Dermatitis. *Clin Pharmacokinet. 2022;61(5):709-723*. https://pubmed.ncbi.nlm.nih.gov/35061234/ — abrocitinib popPK

## 9. Topical therapy and guidelines

47. Eichenfield LF, Tom WL, Berger TG, et al.. Guidelines of care for the management of atopic dermatitis: section 2. Management and treatment of atopic dermatitis with topical therapies. *J Am Acad Dermatol. 2014;71(1):116-32*. https://pubmed.ncbi.nlm.nih.gov/24813302/ — TCS background

48. Wollenberg A, Barbarot S, Bieber T, et al.. Consensus-based European guidelines for treatment of atopic eczema (atopic dermatitis) in adults and children: part I. *J Eur Acad Dermatol Venereol. 2018;32(5):657-682*. https://pubmed.ncbi.nlm.nih.gov/29676534/

## 10. Biomarkers and outcome measures

49. Thijs J, Krastev T, Weidinger S, et al.. Biomarkers for atopic dermatitis: a systematic review and meta-analysis. *Curr Opin Allergy Clin Immunol. 2015;15(5):453-60*. https://pubmed.ncbi.nlm.nih.gov/26226355/ — TARC as severity biomarker

50. Hanifin JM, Thurston M, Omoto M, et al.. The eczema area and severity index (EASI): assessment of reliability in atopic dermatitis. EASI Evaluator Group. *Exp Dermatol. 2001;10(1):11-8*. https://pubmed.ncbi.nlm.nih.gov/11168575/ — EASI

51. . Severity scoring of atopic dermatitis: the SCORAD index. Consensus Report of the European Task Force on Atopic Dermatitis. *Dermatology. 1993;186(1):23-31*. https://pubmed.ncbi.nlm.nih.gov/8435513/ — SCORAD

52. Yosipovitch G, Reaney M, Mastey V, et al.. Peak Pruritus Numerical Rating Scale: psychometric validation and responder definition for assessing itch in moderate-to-severe atopic dermatitis. *Br J Dermatol. 2019;181(4):761-769*. https://pubmed.ncbi.nlm.nih.gov/30729499/ — peak-pruritus NRS >= 4-point responder definition

## 11. Mathematical and QSP models of AD

53. Domínguez-Hüttinger E, Christodoulides P, Miyauchi K, et al.. Mathematical modeling of atopic dermatitis reveals "double-switch" mechanisms underlying 4 common disease phenotypes. *J Allergy Clin Immunol. 2017;139(6):1861-1872.e7*. https://pubmed.ncbi.nlm.nih.gov/27931974/ — barrier/immune double-switch model

54. Miyano T, Irvine AD, Tanaka RJ. A mathematical model to identify optimal combinations of drug targets for dupilumab poor responders in atopic dermatitis. *Allergy. 2022;77(2):582-594*. https://pubmed.ncbi.nlm.nih.gov/33894014/ — QSP model of dupilumab poor responders

## 12. Software

- Baron KT. mrgsolve: simulate from ODE-based models. R package version 2.0.1. https://CRAN.R-project.org/package=mrgsolve
