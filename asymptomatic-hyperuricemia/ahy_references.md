# 무증상 고요산혈증 (Asymptomatic Hyperuricemia) — 참고문헌 (v2)

All PMIDs below were fetched from PubMed E-utilities on 2026-12-12 and the citation text was generated from the PubMed record (`python3 scripts/validate_refs.py` passes). Entries marked **calibration**, **PK** or *held-out check* are used numerically in `ahy_mrgsolve_model.R` / `ahy_validate()`; see `ahy_calibration.csv`.

v1 listed 45 references, of which 19 PMIDs pointed at unrelated papers (e.g. Wegener's granulomatosis, vancomycin troughs, COVID-19 mental health) and two cited papers that could not be found in PubMed; these were corrected or removed.

---

## 1. 역학 및 자연경과 (Epidemiology & natural history)

1. Zhu Y, Pandya BJ, Choi HK. Prevalence of gout and hyperuricemia in the US general population: the National Health and Nutrition Examination Survey 2007-2008. *Arthritis Rheum.* 2011;63(10):3136-41.
   - [PubMed 21800283](https://pubmed.ncbi.nlm.nih.gov/21800283/)

2. Campion EW, Glynn RJ, DeLabry LO. Asymptomatic hyperuricemia. Risks and consequences in the Normative Aging Study. *Am J Med.* 1987;82(3):421-6.
   - [PubMed 3826098](https://pubmed.ncbi.nlm.nih.gov/3826098/) — held-out check: annual gout incidence 0.1/0.5/4.9 %/y; 22 % at 5 y for SUA ≥9

3. Dalbeth N, Phipps-Green A, Frampton C, et al. Relationship between serum urate concentration and clinically evident incident gout: an individual participant data analysis. *Ann Rheum Dis.* 2018;77(7):1048-1052.
   - [PubMed 29463518](https://pubmed.ncbi.nlm.nih.gov/29463518/) — **calibration**: 15-y gout incidence by SUA band (1.1 % <6 → 49 % ≥10; HR 2.7/6.6/15/30/64)

4. Kuwabara M, Niwa K, Hisatome I, et al. Asymptomatic Hyperuricemia Without Comorbidities Predicts Cardiometabolic Diseases: Five-Year Japanese Cohort Study. *Hypertension.* 2017;69(6):1036-1044.
   - [PubMed 28396536](https://pubmed.ncbi.nlm.nih.gov/28396536/)

5. Kim SY, De Vera MA, Choi HK. Gout and mortality. *Clin Exp Rheumatol.* 2008;26(5 Suppl 51):S115-9.
   - [PubMed 19026153](https://pubmed.ncbi.nlm.nih.gov/19026153/)

6. Perez-Ruiz F, Dalbeth N, Urresola A, et al. Imaging of gout: findings and utility. *Arthritis Res Ther.* 2009;11(3):232.
   - [PubMed 19591633](https://pubmed.ncbi.nlm.nih.gov/19591633/)

7. Dalbeth N, House ME, Aati O, et al. Urate crystal deposition in asymptomatic hyperuricaemia and symptomatic gout: a dual energy CT study. *Ann Rheum Dis.* 2015;74(5):908-11.
   - [PubMed 25637002](https://pubmed.ncbi.nlm.nih.gov/25637002/) — DECT: urate deposits in ~24 % of asymptomatic hyperuricaemia (map; motivates the deposit state)

---

## 2. 요산 생리 및 수송 (Urate physiology & transport)

8. Dalbeth N, Merriman TR, Stamp LK. Gout. *Lancet.* 2016;388(10055):2039-2052.
   - [PubMed 27112094](https://pubmed.ncbi.nlm.nih.gov/27112094/)

9. Hediger MA, Johnson RJ, Miyazaki H, et al. Molecular physiology of urate transport. *Physiology (Bethesda).* 2005;20:125-33.
   - [PubMed 15772301](https://pubmed.ncbi.nlm.nih.gov/15772301/)

10. Mandal AK, Mount DB. The molecular physiology of uric acid homeostasis. *Annu Rev Physiol.* 2015;77:323-45.
   - [PubMed 25422986](https://pubmed.ncbi.nlm.nih.gov/25422986/)

11. Anzai N, Jutabha P, Amonpatumrat-Takahashi S, et al. Recent advances in renal urate transport: characterization of candidate transporters indicated by genome-wide association studies. *Clin Exp Nephrol.* 2012;16(1):89-95.
   - [PubMed 22038265](https://pubmed.ncbi.nlm.nih.gov/22038265/)

12. Ichida K, Matsuo H, Takada T, et al. Decreased extra-renal urate excretion is a common cause of hyperuricemia. *Nat Commun.* 2012;3:764.
   - [PubMed 22473008](https://pubmed.ncbi.nlm.nih.gov/22473008/) — held-out check: ABCG2 dysfunction raises urinary urate at equal SUA ('renal overload')

13. Perez-Ruiz F, Calabozo M, Erauskin GG, et al. Renal underexcretion of uric acid is present in patients with apparent high urinary uric acid output. *Arthritis Rheum.* 2002;47(6):610-3.
   - [PubMed 12522834](https://pubmed.ncbi.nlm.nih.gov/12522834/) — held-out check: FEUA in underexcretors

14. Benn CL, Dua P, Gurrell R, et al. Physiology of Hyperuricemia and Urate-Lowering Treatments. *Front Med (Lausanne).* 2018;5:160.
   - [PubMed 29904633](https://pubmed.ncbi.nlm.nih.gov/29904633/)

15. Álvarez-Lario B, Macarrón-Vicente J. Uric acid and evolution. *Rheumatology (Oxford).* 2010;49(11):2010-5.
   - [PubMed 20627967](https://pubmed.ncbi.nlm.nih.gov/20627967/)

16. Feig DI, Kang DH, Johnson RJ. Uric acid and cardiovascular risk. *N Engl J Med.* 2008;359(17):1811-21.
   - [PubMed 18946066](https://pubmed.ncbi.nlm.nih.gov/18946066/)

---

## 3. 유전학 (Genetics)

17. Matsuo H, Takada T, Ichida K, et al. Common defects of ABCG2, a high-capacity urate exporter, cause gout: a function-based genetic analysis in a Japanese population. *Sci Transl Med.* 2009;1(5):5ra11.
   - [PubMed 20368174](https://pubmed.ncbi.nlm.nih.gov/20368174/)

18. Stiburkova B, Pavelcova K, Pavlikova M, et al. The impact of dysfunctional variants of ABCG2 on hyperuricemia and gout in pediatric-onset patients. *Arthritis Res Ther.* 2019;21(1):77.
   - [PubMed 30894219](https://pubmed.ncbi.nlm.nih.gov/30894219/)

19. Köttgen A, Albrecht E, Teumer A, et al. Genome-wide association analyses identify 18 new loci associated with serum urate concentrations. *Nat Genet.* 2013;45(2):145-54.
   - [PubMed 23263486](https://pubmed.ncbi.nlm.nih.gov/23263486/)

20. Tin A, Marten J, Halperin Kuhns VL, et al. Target genes, variants, tissues and transcriptional pathways influencing human serum urate levels. *Nat Genet.* 2019;51(10):1459-1474.
   - [PubMed 31578528](https://pubmed.ncbi.nlm.nih.gov/31578528/)

21. Merriman TR. An update on the genetic architecture of hyperuricemia and gout. *Arthritis Res Ther.* 2015;17(1):98.
   - [PubMed 25889045](https://pubmed.ncbi.nlm.nih.gov/25889045/)

22. Reginato AM, Mount DB, Yang I, et al. The genetics of hyperuricaemia and gout. *Nat Rev Rheumatol.* 2012;8(10):610-21.
   - [PubMed 22945592](https://pubmed.ncbi.nlm.nih.gov/22945592/)

---

## 4. 생활습관 (Diet & alcohol)

23. Choi HK, Atkinson K, Karlson EW, et al. Alcohol intake and risk of incident gout in men: a prospective study. *Lancet.* 2004;363(9417):1277-81.
   - [PubMed 15094272](https://pubmed.ncbi.nlm.nih.gov/15094272/)

24. Choi HK, Atkinson K, Karlson EW, et al. Purine-rich foods, dairy and protein intake, and the risk of gout in men. *N Engl J Med.* 2004;350(11):1093-103.
   - [PubMed 15014182](https://pubmed.ncbi.nlm.nih.gov/15014182/)

25. Wang DD, Sievenpiper JL, de Souza RJ, et al. The effects of fructose intake on serum uric acid vary among controlled dietary trials. *J Nutr.* 2012;142(5):916-23.
   - [PubMed 22457397](https://pubmed.ncbi.nlm.nih.gov/22457397/) — **calibration** K_FRU: +31 µmol/L with ~215 g/d hypercaloric fructose; isocaloric fructose no effect

26. Fukui S, Okada M, Shinozaki T, et al. Changes in alcohol intake and serum urate changes: longitudinal analyses of annual medical examination database. *Ann Rheum Dis.* 2024;83(8):1072-1081.
   - [PubMed 38418204](https://pubmed.ncbi.nlm.nih.gov/38418204/) — **calibration** K_ALC: −0.110 mg/dL on stopping ~1 drink/day in hyperuricaemic adults

27. Juraschek SP, Yokose C, McCormick N, et al. Effects of Dietary Patterns on Serum Urate: Results From a Randomized Trial of the Effects of Diet on Hypertension. *Arthritis Rheumatol.* 2021;73(6):1014-1020.
   - [PubMed 33615722](https://pubmed.ncbi.nlm.nih.gov/33615722/)

---

## 5. 심혈관·신장 연관성과 인과성 (Association vs causality)

28. Grayson PC, Kim SY, LaValley M, et al. Hyperuricemia and incident hypertension: a systematic review and meta-analysis. *Arthritis Care Res (Hoboken).* 2011;63(1):102-10.
   - [PubMed 20824805](https://pubmed.ncbi.nlm.nih.gov/20824805/) — observational RR 1.13 per mg/dL for incident hypertension (map)

29. Kim SY, Guevara JP, Kim KM, et al. Hyperuricemia and coronary heart disease: a systematic review and meta-analysis. *Arthritis Care Res (Hoboken).* 2010;62(2):170-80.
   - [PubMed 20191515](https://pubmed.ncbi.nlm.nih.gov/20191515/) — HR_UA: CHD mortality RR 1.12 per mg/dL (observational association)

30. Borghi C, Rosei EA, Bardin T, et al. Serum uric acid and the risk of cardiovascular and renal disease. *J Hypertens.* 2015;33(9):1729-41; discussion 1741.
   - [PubMed 26136207](https://pubmed.ncbi.nlm.nih.gov/26136207/)

31. Ndrepepa G. Uric acid and cardiovascular disease. *Clin Chim Acta.* 2018;484:150-163.
   - [PubMed 29803897](https://pubmed.ncbi.nlm.nih.gov/29803897/)

32. Keenan T, Zhao W, Rasheed A, et al. Causal Assessment of Serum Urate Levels in Cardiometabolic Diseases Through a Mendelian Randomization Study. *J Am Coll Cardiol.* 2016;67(4):407-416.
   - [PubMed 26821629](https://pubmed.ncbi.nlm.nih.gov/26821629/) — PHI_CV = 0: genetically raised urate not associated with CHD, stroke, HF, T2DM (gout OR 5.84)

33. Li X, Meng X, Timofeeva M, et al. Serum uric acid levels and multiple health outcomes: umbrella review of evidence from observational studies, randomised controlled trials, and Mendelian randomisation studies. *BMJ.* 2017;357:j2376.
   - [PubMed 28592419](https://pubmed.ncbi.nlm.nih.gov/28592419/) — umbrella review: only gout and nephrolithiasis convincingly linked; MR null for CV/CKD

34. Obermayr RP, Temml C, Gutjahr G, et al. Elevated uric acid increases the risk for kidney disease. *J Am Soc Nephrol.* 2008;19(12):2407-13.
   - [PubMed 18799720](https://pubmed.ncbi.nlm.nih.gov/18799720/)

35. Zoppini G, Targher G, Chonchol M, et al. Serum uric acid levels and incident chronic kidney disease in patients with type 2 diabetes and preserved kidney function. *Diabetes Care.* 2012;35(1):99-104.
   - [PubMed 22028277](https://pubmed.ncbi.nlm.nih.gov/22028277/)

36. Ettehad D, Emdin CA, Kiran A, et al. Blood pressure lowering for prevention of cardiovascular disease and death: a systematic review and meta-analysis. *Lancet.* 2016;387(10022):957-967.
   - [PubMed 26724178](https://pubmed.ncbi.nlm.nih.gov/26724178/) — HR_SBP10: 10 mmHg lower SBP → ~20 % fewer major CV events

---

## 6. 요산강하치료 무작위시험 (RCTs of urate lowering beyond gout)

37. Feig DI, Soletsky B, Johnson RJ. Effect of allopurinol on blood pressure of adolescents with newly diagnosed essential hypertension: a randomized trial. *JAMA.* 2008;300(8):924-32.
   - [PubMed 18728266](https://pubmed.ncbi.nlm.nih.gov/18728266/) — held-out check (expected miss with adult β): adolescents, SBP −6.9 vs −2.0 mmHg

38. Gaffo AL, Calhoun DA, Rahn EJ, et al. Effect of Serum Urate Lowering With Allopurinol on Blood Pressure in Young Adults: A Randomized, Controlled, Crossover Trial. *Arthritis Rheumatol.* 2021;73(8):1514-1522.
   - [PubMed 33779064](https://pubmed.ncbi.nlm.nih.gov/33779064/) — **calibration** BETA_BP: young adults, allopurinol 300 mg did not lower SBP

39. Siu YP, Leung KT, Tong MK, et al. Use of allopurinol in slowing the progression of renal disease through its ability to lower serum uric acid level. *Am J Kidney Dis.* 2006;47(1):51-9.
   - [PubMed 16377385](https://pubmed.ncbi.nlm.nih.gov/16377385/)

40. Kimura K, Hosoya T, Uchida S, et al. Febuxostat Therapy for Patients With Stage 3 CKD and Asymptomatic Hyperuricemia: A Randomized Trial. *Am J Kidney Dis.* 2018;72(6):798-810.
   - [PubMed 30177485](https://pubmed.ncbi.nlm.nih.gov/30177485/) — **calibration/held-out**: FEATHER eGFR slope 0.23 vs −0.47 (diff 0.70, −0.21 to 1.62); gouty arthritis 0.91 vs 5.86 %

41. Badve SV, Pascoe EM, Tiku A, et al. Effects of Allopurinol on the Progression of Chronic Kidney Disease. *N Engl J Med.* 2020;382(26):2504-2513.
   - [PubMed 32579811](https://pubmed.ncbi.nlm.nih.gov/32579811/) — held-out check: CKD-FIX slope difference −0.10 (−1.18 to 0.97)

42. Kojima S, Matsui K, Hiramitsu S, et al. Febuxostat for Cerebral and CaRdiorenovascular Events PrEvEntion StuDy. *Eur Heart J.* 2019;40(22):1778-1786.
   - [PubMed 30844048](https://pubmed.ncbi.nlm.nih.gov/30844048/) — held-out check (expected miss): FREED composite HR 0.75 driven by renal impairment

43. Mackenzie IS, Hawkey CJ, Ford I, et al. Allopurinol versus usual care in UK patients with ischaemic heart disease (ALL-HEART): a multicentre, prospective, randomised, open-label, blinded-endpoint trial. *Lancet.* 2022;400(10359):1195-1205.
   - [PubMed 36216006](https://pubmed.ncbi.nlm.nih.gov/36216006/) — held-out check / falsifier: ALL-HEART HR 1.04 (0.89–1.21)

44. White WB, Saag KG, Becker MA, et al. Cardiovascular Safety of Febuxostat or Allopurinol in Patients with Gout. *N Engl J Med.* 2018;378(13):1200-1210.
   - [PubMed 29527974](https://pubmed.ncbi.nlm.nih.gov/29527974/)

---

## 7. XO 억제제 PK/PD (Xanthine-oxidase inhibitors)

45. Day RO, Graham GG, Hicks M, et al. Clinical pharmacokinetics and pharmacodynamics of allopurinol and oxypurinol. *Clin Pharmacokinet.* 2007;46(8):623-44.
   - [PubMed 17655371](https://pubmed.ncbi.nlm.nih.gov/17655371/) — **PK**: allopurinol CL/F, V/F; oxypurinol t½ 23 h, V/F 0.59 L/kg, CLr = 0.19 × CLcr; uricosuric interaction

46. Day RO, Kannangara DR, Stocker SL, et al. Allopurinol: insights from studies of dose-response relationships. *Expert Opin Drug Metab Toxicol.* 2017;13(4):449-462.
   - [PubMed 27927043](https://pubmed.ncbi.nlm.nih.gov/27927043/)

47. Hande KR, Noone RM, Stone WJ. Severe allopurinol toxicity. Description and guidelines for prevention in patients with renal insufficiency. *Am J Med.* 1984;76(1):47-56.
   - [PubMed 6691361](https://pubmed.ncbi.nlm.nih.gov/6691361/)

48. Khosravan R, Grabowski BA, Wu JT, et al. Pharmacokinetics, pharmacodynamics and safety of febuxostat, a non-purine selective inhibitor of xanthine oxidase, in a dose escalation study in healthy subjects. *Clin Pharmacokinet.* 2006;45(8):821-41.
   - [PubMed 16884320](https://pubmed.ncbi.nlm.nih.gov/16884320/) — **PK**: febuxostat CL/F 10–12 L/h, Vss 33–64 L, Tmax 0.5–1.3 h; held-out % SUA fall

49. Becker MA, Schumacher HR Jr, Wortmann RL, et al. Febuxostat compared with allopurinol in patients with hyperuricemia and gout. *N Engl J Med.* 2005;353(23):2450-61.
   - [PubMed 16339094](https://pubmed.ncbi.nlm.nih.gov/16339094/) — held-out check: FACT % <6 (feb 120: 62 %, allo 300: 21 %); **calibration** KDIS from tophus area −83 % (feb 80); held-out −50 % (allo)

50. Becker MA, Schumacher HR, Espinoza LR, et al. The urate-lowering efficacy and safety of febuxostat in the treatment of the hyperuricemia of gout: the CONFIRMS trial. *Arthritis Res Ther.* 2010;12(2):R63.
   - [PubMed 20370912](https://pubmed.ncbi.nlm.nih.gov/20370912/) — **calibration** KD_OX, KD_FB, IMAX_XO: CONFIRMS % <6 at 6 months (allo 42, feb 40 45, feb 80 67 %)

51. Perez-Ruiz F, Alonso-Ruiz A, Calabozo M, et al. Efficacy of allopurinol and benzbromarone for the control of hyperuricaemia. A pathogenic approach to the treatment of primary chronic gout. *Ann Rheum Dis.* 1998;57(9):545-9.
   - [PubMed 9849314](https://pubmed.ncbi.nlm.nih.gov/9849314/)

52. Grewal HK, Martinez JR, Espinoza LR. Febuxostat: drug review and update. *Expert Opin Drug Metab Toxicol.* 2014;10(5):747-58.
   - [PubMed 24684266](https://pubmed.ncbi.nlm.nih.gov/24684266/)

---

## 8. 요산배설촉진제 및 SGLT2 억제제 (Uricosurics & SGLT2 inhibitors)

53. Hosoya T, Sano T, Sasaki T, et al. Clinical efficacy and safety of dotinurad, a novel selective urate reabsorption inhibitor, in Japanese hyperuricemic patients with or without gout: randomized, multicenter, double-blind, placebo-controlled, parallel-group, confirmatory phase 2 study. *Clin Exp Nephrol.* 2020;24(Suppl 1):53-61.
   - [PubMed 31792640](https://pubmed.ncbi.nlm.nih.gov/31792640/) — **calibration** EC50_DT, FU_MAX: dotinurad 0.5/1/2/4 mg → −21.8/−33.8/−42.7/−61.1 %

54. Liu Y, Chen Q, Sun H, et al. A Single- and Multiple-Dose Study to Characterize the Pharmacokinetics and Safety of Dotinurad in Healthy Chinese Adults. *Clin Drug Investig.* 2025;45(12):957-966.
   - [PubMed 41111126](https://pubmed.ncbi.nlm.nih.gov/41111126/) — **PK**: dotinurad Cmax 365 ng/mL at 4 mg, Tmax 3 h, t½ 10 h, Cavg,ss 186 ng/mL

55. Sun J, Wang Y, Cheng Y, et al. Efficacy and Safety of Dotinurad Versus Febuxostat for the Treatment of Gout: A Randomized, Multicenter, Double-Blind, Phase 3 Trial in China. *Arthritis Rheumatol.* 2025;77(12):1757-1766.
   - [PubMed 40417858](https://pubmed.ncbi.nlm.nih.gov/40417858/)

56. Saag KG, Fitz-Patrick D, Kopicko J, et al. Lesinurad Combined With Allopurinol: A Randomized, Double-Blind, Placebo-Controlled Study in Gout Patients With an Inadequate Response to Standard-of-Care Allopurinol (a US-Based Study). *Arthritis Rheumatol.* 2017;69(1):203-212.
   - [PubMed 27564409](https://pubmed.ncbi.nlm.nih.gov/27564409/)

57. Perez-Ruiz F, Dalbeth N, Bardin T. A review of uric acid, crystal deposition disease, and gout. *Adv Ther.* 2015;32(1):31-41.
   - [PubMed 25533440](https://pubmed.ncbi.nlm.nih.gov/25533440/)

58. Zhao Y, Xu L, Tian D, et al. Effects of sodium-glucose co-transporter 2 (SGLT2) inhibitors on serum uric acid level: A meta-analysis of randomized controlled trials. *Diabetes Obes Metab.* 2018;20(2):458-462.
   - [PubMed 28846182](https://pubmed.ncbi.nlm.nih.gov/28846182/) — **calibration** E_SG: SGLT2i −37.7 µmol/L (empagliflozin −45.8); held-out: abolished at eGFR <60

---

## 9. 결정·염증·토파이 용해 (Crystals, inflammation, dissolution)

59. Martinon F, Pétrilli V, Mayor A, et al. Gout-associated uric acid crystals activate the NALP3 inflammasome. *Nature.* 2006;440(7081):237-41.
   - [PubMed 16407889](https://pubmed.ncbi.nlm.nih.gov/16407889/)

60. Perez-Ruiz F, Calabozo M, Pijoan JI, et al. Effect of urate-lowering therapy on the velocity of size reduction of tophi in chronic gout. *Arthritis Rheum.* 2002;47(4):356-60.
   - [PubMed 12209479](https://pubmed.ncbi.nlm.nih.gov/12209479/) — dissolution velocity linear in on-treatment SUA (structure of the DEP equation)

61. Dalbeth N, Merriman T. Crystal ball gazing: new therapeutic targets for hyperuricaemia and gout. *Rheumatology (Oxford).* 2009;48(3):222-6.
   - [PubMed 19109320](https://pubmed.ncbi.nlm.nih.gov/19109320/)

62. Stamp LK, Frampton C, Morillon MB, et al. Association between serum urate and flares in people with gout and evidence for surrogate status: a secondary analysis of two randomised controlled trials. *Lancet Rheumatol.* 2022;4(1):e53-e60.
   - [PubMed 38288731](https://pubmed.ncbi.nlm.nih.gov/38288731/)

---

## 10. 페글로티카제 (Pegloticase)

63. Sundy JS, Baraf HS, Yood RA, et al. Efficacy and tolerability of pegloticase for the treatment of chronic gout in patients refractory to conventional treatment: two randomized controlled trials. *JAMA.* 2011;306(7):711-20.
   - [PubMed 21846852](https://pubmed.ncbi.nlm.nih.gov/21846852/)

64. Botson JK, Obermeyer K, LaMoreaux B, et al. Improved joint and patient-reported health assessments with pegloticase plus methotrexate co-therapy in patients with uncontrolled gout: 12-month exploratory outcomes of the MIRROR open-label trial. *Arthritis Res Ther.* 2022;24(1):281.
   - [PubMed 36575505](https://pubmed.ncbi.nlm.nih.gov/36575505/)

---

## 11. 진료지침 (Guidelines & treat-to-target)

65. Khanna D, Fitzgerald JD, Khanna PP, et al. 2012 American College of Rheumatology guidelines for management of gout. Part 1: systematic nonpharmacologic and pharmacologic therapeutic approaches to hyperuricemia. *Arthritis Care Res (Hoboken).* 2012;64(10):1431-46.
   - [PubMed 23024028](https://pubmed.ncbi.nlm.nih.gov/23024028/)

66. FitzGerald JD, Dalbeth N, Mikuls T, et al. 2020 American College of Rheumatology Guideline for the Management of Gout. *Arthritis Care Res (Hoboken).* 2020;72(6):744-760.
   - [PubMed 32391934](https://pubmed.ncbi.nlm.nih.gov/32391934/)

67. Richette P, Doherty M, Pascual E, et al. 2016 updated EULAR evidence-based recommendations for the management of gout. *Ann Rheum Dis.* 2017;76(1):29-42.
   - [PubMed 27457514](https://pubmed.ncbi.nlm.nih.gov/27457514/)

68. Kiltz U, Smolen J, Bardin T, et al. Treat-to-target (T2T) recommendations for gout. *Ann Rheum Dis.* 2017;76(4):632-638.
   - [PubMed 27658678](https://pubmed.ncbi.nlm.nih.gov/27658678/)

69. Li Q, Li X, Wang J, et al. Diagnosis and treatment for hyperuricemia and gout: a systematic review of clinical practice guidelines and consensus statements. *BMJ Open.* 2019;9(8):e026677.
   - [PubMed 31446403](https://pubmed.ncbi.nlm.nih.gov/31446403/)

70. Doherty M, Jenkins W, Richardson H, et al. Efficacy and cost-effectiveness of nurse-led care involving education and engagement of patients and a treat-to-target urate-lowering strategy versus usual care for gout: a randomised controlled trial. *Lancet.* 2018;392(10156):1403-1412.
   - [PubMed 30343856](https://pubmed.ncbi.nlm.nih.gov/30343856/)

*총 70편 · 모두 PMID 검증됨 (2026-12-12)*
