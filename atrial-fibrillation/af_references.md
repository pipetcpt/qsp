# Atrial Fibrillation (AF) — QSP Model References

Rebuilt 2026-12-12 during validation of model v2. Every PMID below was fetched from PubMed E-utilities and its title checked against the citation (`python3 scripts/validate_refs.py atrial-fibrillation/af_references.md`). Each entry says what the model uses it for. v1 had 46 references, of which 14 PMIDs pointed at unrelated papers or did not exist.

2026-12-12 검증 중 재작성. 모든 PMID를 PubMed에서 조회해 제목을 대조했습니다. 각 항목 끝에 모델에서의 용도를 적었습니다.

## 1. Guidelines and epidemiology · 지침 및 역학

1. Van Gelder IC et al. 2024 ESC Guidelines for the management of atrial fibrillation developed in collaboration with the European Association for Cardio-Thoracic Surgery (EACTS). *Eur Heart J*. 2024;45(36):3314-3414. [PMID: 39210723](https://pubmed.ncbi.nlm.nih.gov/39210723/) — 2024 ESC guideline: rhythm, rate and anticoagulation recommendations

2. Joglar JA et al. 2023 ACC/AHA/ACCP/HRS Guideline for the Diagnosis and Management of Atrial Fibrillation: A Report of the American College of Cardiology/American Heart Association Joint Committee on Clinical Practice Guidelines. *Circulation*. 2024;149(1):e1-e156. [PMID: 38033089](https://pubmed.ncbi.nlm.nih.gov/38033089/) — 2023 ACC/AHA/ACCP/HRS guideline

3. Hindricks G et al. 2020 ESC Guidelines for the diagnosis and management of atrial fibrillation developed in collaboration with the European Association for Cardio-Thoracic Surgery (EACTS): The Task Force for the diagnosis and management of atrial fibrillation of the European Society of Cardiology (ESC) Developed with the special contribution of the European Heart Rhythm Association (EHRA) of the ESC. *Eur Heart J*. 2021;42(5):373-498. [PMID: 32860505](https://pubmed.ncbi.nlm.nih.gov/32860505/) — 2020 ESC guideline (v1 reference, retained)

4. Lippi G et al. Global epidemiology of atrial fibrillation: An increasing epidemic and public health challenge. *Int J Stroke*. 2021;16(2):217-221. [PMID: 31955707](https://pubmed.ncbi.nlm.nih.gov/31955707/) — global epidemiology (v1 cited a wrong PMID for this paper)

5. Benjamin EJ et al. Independent risk factors for atrial fibrillation in a population-based cohort. The Framingham Heart Study. *JAMA*. 1994;271(11):840-4. [PMID: 8114238](https://pubmed.ncbi.nlm.nih.gov/8114238/) — Framingham risk factors

6. Chugh SS et al. Worldwide epidemiology of atrial fibrillation: a Global Burden of Disease 2010 Study. *Circulation*. 2014;129(8):837-47. [PMID: 24345399](https://pubmed.ncbi.nlm.nih.gov/24345399/) — Global Burden of Disease prevalence

## 2. Electrophysiology and electrical remodelling · 전기생리 및 전기적 리모델링

7. Wijffels MC et al. Atrial fibrillation begets atrial fibrillation. A study in awake chronically instrumented goats. *Circulation*. 1995;92(7):1954-68. [PMID: 7671380](https://pubmed.ncbi.nlm.nih.gov/7671380/) — 'AF begets AF': ERP shortening within 24 h of AF (KERON, DER)

8. Yu WC et al. Reversal of atrial electrical remodeling following cardioversion of long-standing atrial fibrillation in man. *Cardiovasc Res*. 1999;42(2):470-6. [PMID: 10533582](https://pubmed.ncbi.nlm.nih.gov/10533582/) — ERP recovery over 4 days after cardioversion in man (KEROFF; held-out check)

9. Rensma PL et al. Length of excitation wave and susceptibility to reentrant atrial arrhythmias in normal conscious dogs. *Circ Res*. 1988;62(2):395-410. [PMID: 3338122](https://pubmed.ncbi.nlm.nih.gov/3338122/) — wavelength = ERP x conduction velocity as the determinant of re-entry (SI definition)

10. Haïssaguerre M et al. Spontaneous initiation of atrial fibrillation by ectopic beats originating in the pulmonary veins. *N Engl J Med*. 1998;339(10):659-66. [PMID: 9725923](https://pubmed.ncbi.nlm.nih.gov/9725923/) — pulmonary-vein triggers (LAMBDA; target of ablation)

11. Nattel S. New ideas about atrial fibrillation 50 years on. *Nature*. 2002;415(6868):219-26. [PMID: 11805846](https://pubmed.ncbi.nlm.nih.gov/11805846/) — mechanistic review

12. Nattel S et al. Atrial remodeling and atrial fibrillation: mechanisms and implications. *Circ Arrhythm Electrophysiol*. 2008;1(1):62-73. [PMID: 19808395](https://pubmed.ncbi.nlm.nih.gov/19808395/) — atrial remodelling review

13. Allessie M et al. Electrical, contractile and structural remodeling during atrial fibrillation. *Cardiovasc Res*. 2002;54(2):230-46. [PMID: 12062329](https://pubmed.ncbi.nlm.nih.gov/12062329/) — electrical, contractile and structural remodelling

14. Heijman J et al. Cellular and molecular electrophysiology of atrial fibrillation initiation, maintenance, and progression. *Circ Res*. 2014;114(9):1483-99. [PMID: 24763466](https://pubmed.ncbi.nlm.nih.gov/24763466/) — cellular electrophysiology of initiation, maintenance and progression

15. Schotten U et al. Pathophysiological mechanisms of atrial fibrillation: a translational appraisal. *Physiol Rev*. 2011;91(1):265-325. [PMID: 21248168](https://pubmed.ncbi.nlm.nih.gov/21248168/) — translational review of AF mechanisms

16. Yue L et al. Ionic remodeling underlying action potential changes in a canine model of atrial fibrillation. *Circ Res*. 1997;81(4):512-25. [PMID: 9314832](https://pubmed.ncbi.nlm.nih.gov/9314832/) — ionic remodelling (ICaL down-regulation) in tachypaced dogs

17. Van Wagoner DR et al. Atrial L-type Ca2+ currents and human atrial fibrillation. *Circ Res*. 1999;85(5):428-36. [PMID: 10473672](https://pubmed.ncbi.nlm.nih.gov/10473672/) — ICaL reduction in human AF

18. Vest JA et al. Defective cardiac ryanodine receptor regulation during atrial fibrillation. *Circulation*. 2005;111(16):2025-32. [PMID: 15851612](https://pubmed.ncbi.nlm.nih.gov/15851612/) — RyR2 Ca2+ leak as a trigger mechanism (v1 cited a wrong PMID)

## 3. Structural remodelling, fibrosis and inflammation · 구조적 리모델링·섬유화·염증

19. Burstein B et al. Atrial fibrosis: mechanisms and clinical relevance in atrial fibrillation. *J Am Coll Cardiol*. 2008;51(8):802-9. [PMID: 18294563](https://pubmed.ncbi.nlm.nih.gov/18294563/) — atrial fibrosis review (CCV, CFIB rationale)

20. Frustaci A et al. Histological substrate of atrial biopsies in patients with lone atrial fibrillation. *Circulation*. 1997;96(4):1180-4. [PMID: 9286947](https://pubmed.ncbi.nlm.nih.gov/9286947/) — histological substrate in lone AF

21. Li D et al. Promotion of atrial fibrillation by heart failure in dogs: atrial remodeling of a different sort. *Circulation*. 1999;100(1):87-95. [PMID: 10393686](https://pubmed.ncbi.nlm.nih.gov/10393686/) — heart-failure atrial remodelling in dogs

22. Marrouche NF et al. Association of atrial tissue fibrosis identified by delayed enhancement MRI and atrial fibrillation catheter ablation: the DECAAF study. *JAMA*. 2014;311(5):498-506. [PMID: 24496537](https://pubmed.ncbi.nlm.nih.gov/24496537/) — DECAAF: post-ablation recurrence by LGE fibrosis stage (held-out check)

23. Issac TT et al. Role of inflammation in initiation and perpetuation of atrial fibrillation: a systematic review of the published data. *J Am Coll Cardiol*. 2007;50(21):2021-8. [PMID: 18021867](https://pubmed.ncbi.nlm.nih.gov/18021867/) — inflammation in AF

24. Mihm MJ et al. Impaired myofibrillar energetics and oxidative injury during human atrial fibrillation. *Circulation*. 2001;104(2):174-80. [PMID: 11447082](https://pubmed.ncbi.nlm.nih.gov/11447082/) — oxidative injury in human AF

25. Korantzopoulos P et al. The role of oxidative stress in the pathogenesis and perpetuation of atrial fibrillation. *Int J Cardiol*. 2007;115(2):135-43. [PMID: 16764958](https://pubmed.ncbi.nlm.nih.gov/16764958/) — oxidative stress review (v1 cited a wrong PMID)

## 4. Natural history and AF type · 자연경과 및 AF 유형

26. Kerr CR et al. Progression to chronic atrial fibrillation after the initial diagnosis of paroxysmal atrial fibrillation: results from the Canadian Registry of Atrial Fibrillation. *Am Heart J*. 2005;149(3):489-96. [PMID: 15864238](https://pubmed.ncbi.nlm.nih.gov/15864238/) — CARAF: progression to chronic AF 8.6 % at 1 y, 24.7 % at 5 y (KFIB fitted to 5 y)

27. de Vos CB et al. Progression from paroxysmal to persistent atrial fibrillation clinical correlates and prognosis. *J Am Coll Cardiol*. 2010;55(8):725-31. [PMID: 20170808](https://pubmed.ncbi.nlm.nih.gov/20170808/) — Euro Heart Survey: 15 % progression in 1 y (held-out)

28. Ganesan AN et al. The impact of atrial fibrillation type on the risk of thromboembolism, mortality, and bleeding: a systematic review and meta-analysis. *Eur Heart J*. 2016;37(20):1591-602. [PMID: 26888184](https://pubmed.ncbi.nlm.nih.gov/26888184/) — non-paroxysmal vs paroxysmal thrombo-embolism HR 1.38 (held-out)

## 5. Rhythm-control and ablation trials · 율동 조절 및 절제술 임상시험

29. Singh BN et al. Amiodarone versus sotalol for atrial fibrillation. *N Engl J Med*. 2005;352(18):1861-72. [PMID: 15872201](https://pubmed.ncbi.nlm.nih.gov/15872201/) — SAFE-T: conversion and time to recurrence on amiodarone, sotalol, placebo (fitted)

30. Roy D et al. Amiodarone to prevent recurrence of atrial fibrillation. Canadian Trial of Atrial Fibrillation Investigators. *N Engl J Med*. 2000;342(13):913-20. [PMID: 10738049](https://pubmed.ncbi.nlm.nih.gov/10738049/) — CTAF: 16-month recurrence amiodarone 35 % vs sotalol/propafenone 63 % (held-out)

31. Singh BN et al. Dronedarone for maintenance of sinus rhythm in atrial fibrillation or flutter. *N Engl J Med*. 2007;357(10):987-99. [PMID: 17804843](https://pubmed.ncbi.nlm.nih.gov/17804843/) — EURIDIS/ADONIS: dronedarone time to recurrence and ventricular rate (fitted/held-out)

32. Hohnloser SH et al. Effect of dronedarone on cardiovascular events in atrial fibrillation. *N Engl J Med*. 2009;360(7):668-78. [PMID: 19213680](https://pubmed.ncbi.nlm.nih.gov/19213680/) — ATHENA (dronedarone outcomes; not simulated)

33. Køber L et al. Increased mortality after dronedarone therapy for severe heart failure. *N Engl J Med*. 2008;358(25):2678-87. [PMID: 18565860](https://pubmed.ncbi.nlm.nih.gov/18565860/) — ANDROMEDA (dronedarone harm in severe HF; not simulated)

34. Wyse DG et al. A comparison of rate control and rhythm control in patients with atrial fibrillation. *N Engl J Med*. 2002;347(23):1825-33. [PMID: 12466506](https://pubmed.ncbi.nlm.nih.gov/12466506/) — AFFIRM rate vs rhythm control

35. Van Gelder IC et al. A comparison of rate control and rhythm control in patients with recurrent persistent atrial fibrillation. *N Engl J Med*. 2002;347(23):1834-40. [PMID: 12466507](https://pubmed.ncbi.nlm.nih.gov/12466507/) — RACE rate vs rhythm control

36. Kirchhof P et al. Early Rhythm-Control Therapy in Patients with Atrial Fibrillation. *N Engl J Med*. 2020;383(14):1305-1316. [PMID: 32865375](https://pubmed.ncbi.nlm.nih.gov/32865375/) — EAST-AFNET 4 early rhythm control

37. Andrade JG et al. Cryoablation or Drug Therapy for Initial Treatment of Atrial Fibrillation. *N Engl J Med*. 2021;384(4):305-315. [PMID: 33197159](https://pubmed.ncbi.nlm.nih.gov/33197159/) — EARLY-AF: 1-y recurrence 42.9 % after cryoablation (ABL_EFF fitted) vs 67.8 % on drugs

38. Packer DL et al. Effect of Catheter Ablation vs Antiarrhythmic Drug Therapy on Mortality, Stroke, Bleeding, and Cardiac Arrest Among Patients With Atrial Fibrillation: The CABANA Randomized Clinical Trial. *JAMA*. 2019;321(13):1261-1274. [PMID: 30874766](https://pubmed.ncbi.nlm.nih.gov/30874766/) — CABANA ablation vs drugs

39. Marrouche NF et al. Catheter Ablation for Atrial Fibrillation with Heart Failure. *N Engl J Med*. 2018;378(5):417-427. [PMID: 29385358](https://pubmed.ncbi.nlm.nih.gov/29385358/) — CASTLE-AF ablation in HF

40. Khan MN et al. Pulmonary-vein isolation for atrial fibrillation in patients with heart failure. *N Engl J Med*. 2008;359(17):1778-85. [PMID: 18946063](https://pubmed.ncbi.nlm.nih.gov/18946063/) — PABA-CHF

41. Kühlkamp V et al. Use of metoprolol CR/XL to maintain sinus rhythm after conversion from persistent atrial fibrillation: a randomized, double-blind, placebo-controlled study. *J Am Coll Cardiol*. 2000;36(1):139-46. [PMID: 10898425](https://pubmed.ncbi.nlm.nih.gov/10898425/) — metoprolol CR/XL after cardioversion (v1 cited a wrong PMID)

## 6. Rate control · 맥박수 조절

42. Farshi R et al. Ventricular rate control in chronic atrial fibrillation during daily activity and programmed exercise: a crossover open-label study of five drug regimens. *J Am Coll Cardiol*. 1999;33(2):304-10. [PMID: 9973007](https://pubmed.ncbi.nlm.nih.gov/9973007/) — Farshi: 24-h ventricular rate on digoxin, diltiazem, atenolol and combinations (fitted/held-out)

43. Van Gelder IC et al. Lenient versus strict rate control in patients with atrial fibrillation. *N Engl J Med*. 2010;362(15):1363-73. [PMID: 20231232](https://pubmed.ncbi.nlm.nih.gov/20231232/) — RACE II lenient vs strict rate control

## 7. Antithrombotic therapy trials · 항혈전 치료 임상시험

44. Hart RG et al. Meta-analysis: antithrombotic therapy to prevent stroke in patients who have nonvalvular atrial fibrillation. *Ann Intern Med*. 2007;146(12):857-67. [PMID: 17577005](https://pubmed.ncbi.nlm.nih.gov/17577005/) — Hart meta-analysis: warfarin -64 %, antiplatelet -22 % stroke (EASA fitted; warfarin held-out)

45. Connolly SJ et al. Apixaban in patients with atrial fibrillation. *N Engl J Med*. 2011;364(9):806-17. [PMID: 21309657](https://pubmed.ncbi.nlm.nih.gov/21309657/) — AVERROES apixaban vs aspirin (IC50_TG, KI fitted; bleeding HR held-out)

46. Granger CB et al. Apixaban versus warfarin in patients with atrial fibrillation. *N Engl J Med*. 2011;365(11):981-92. [PMID: 21870978](https://pubmed.ncbi.nlm.nih.gov/21870978/) — ARISTOTLE apixaban vs warfarin (GAM, KV, KIV fitted; stroke/SE HR held-out)

47. Healey JS et al. Apixaban for Stroke Prevention in Subclinical Atrial Fibrillation. *N Engl J Med*. 2024;390(2):107-117. [PMID: 37952132](https://pubmed.ncbi.nlm.nih.gov/37952132/) — ARTESiA apixaban vs aspirin in subclinical AF (BEXP, KMB fitted; stroke HR held-out)

48. Connolly SJ et al. Dabigatran versus warfarin in patients with atrial fibrillation. *N Engl J Med*. 2009;361(12):1139-51. [PMID: 19717844](https://pubmed.ncbi.nlm.nih.gov/19717844/) — RE-LY dabigatran vs warfarin

49. Patel MR et al. Rivaroxaban versus warfarin in nonvalvular atrial fibrillation. *N Engl J Med*. 2011;365(10):883-91. [PMID: 21830957](https://pubmed.ncbi.nlm.nih.gov/21830957/) — ROCKET AF rivaroxaban vs warfarin

50. Giugliano RP et al. Edoxaban versus warfarin in patients with atrial fibrillation. *N Engl J Med*. 2013;369(22):2093-104. [PMID: 24251359](https://pubmed.ncbi.nlm.nih.gov/24251359/) — ENGAGE AF edoxaban vs warfarin

51. Ruff CT et al. Comparison of the efficacy and safety of new oral anticoagulants with warfarin in patients with atrial fibrillation: a meta-analysis of randomised trials. *Lancet*. 2014;383(9921):955-62. [PMID: 24315724](https://pubmed.ncbi.nlm.nih.gov/24315724/) — DOAC vs warfarin meta-analysis

52. Hylek EM et al. An analysis of the lowest effective intensity of prophylactic anticoagulation for patients with nonrheumatic atrial fibrillation. *N Engl J Med*. 1996;335(8):540-6. [PMID: 8678931](https://pubmed.ncbi.nlm.nih.gov/8678931/) — stroke odds rise steeply below INR 2 (held-out, direction)

53. Fang MC et al. Advanced age, anticoagulation intensity, and risk for intracranial hemorrhage among patients taking warfarin for atrial fibrillation. *Ann Intern Med*. 2004;141(10):745-52. [PMID: 15545674](https://pubmed.ncbi.nlm.nih.gov/15545674/) — ICH odds at INR 3.5-3.9 vs 2-3 (held-out)

54. Crowther MA et al. A randomized trial comparing 5-mg and 10-mg warfarin loading doses. *Arch Intern Med*. 1999;159(1):46-8. [PMID: 9892329](https://pubmed.ncbi.nlm.nih.gov/9892329/) — 5-mg warfarin initiation reaches INR 2-3 by day 4-5 (held-out)

## 8. Risk stratification · 위험도 평가

55. Lip GY et al. Refining clinical risk stratification for predicting stroke and thromboembolism in atrial fibrillation using a novel risk factor-based approach: the euro heart survey on atrial fibrillation. *Chest*. 2010;137(2):263-72. [PMID: 19762550](https://pubmed.ncbi.nlm.nih.gov/19762550/) — CHA2DS2-VASc derivation (H0 by score)

56. Pisters R et al. A novel user-friendly score (HAS-BLED) to assess 1-year risk of major bleeding in patients with atrial fibrillation: the Euro Heart Survey. *Chest*. 2010;138(5):1093-100. [PMID: 20299623](https://pubmed.ncbi.nlm.nih.gov/20299623/) — HAS-BLED

57. Olesen JB et al. Validation of risk stratification schemes for predicting stroke and thromboembolism in patients with atrial fibrillation: nationwide cohort study. *BMJ*. 2011;342:d124. [PMID: 21282258](https://pubmed.ncbi.nlm.nih.gov/21282258/) — Danish validation of CHA2DS2-VASc

58. Friberg L et al. Evaluation of risk stratification schemes for ischaemic stroke and bleeding in 182 678 patients with atrial fibrillation: the Swedish Atrial Fibrillation cohort study. *Eur Heart J*. 2012;33(12):1500-10. [PMID: 22246443](https://pubmed.ncbi.nlm.nih.gov/22246443/) — Swedish AF cohort stroke and bleeding rates

## 9. Pharmacokinetics and pharmacodynamics · 약동학·약력학

59. Holt DW et al. Amiodarone pharmacokinetics. *Am Heart J*. 1983;106(4 Pt 2):840-7. [PMID: 6613830](https://pubmed.ncbi.nlm.nih.gov/6613830/) — amiodarone: very large Vd, terminal t1/2 ~40 days (held-out)

60. Latini R et al. Clinical pharmacokinetics of amiodarone. *Clin Pharmacokinet*. 1984;9(2):136-56. [PMID: 6370540](https://pubmed.ncbi.nlm.nih.gov/6370540/) — amiodarone: F 22-86 %, warfarin and digoxin interactions

61. Zipes DP et al. Amiodarone: electrophysiologic actions, pharmacokinetics and clinical effects. *J Am Coll Cardiol*. 1984;3(4):1059-71. [PMID: 6368644](https://pubmed.ncbi.nlm.nih.gov/6368644/) — amiodarone electrophysiology and PK (v1 cited a wrong PMID)

62. Regårdh CG et al. Clinical pharmacokinetics of metoprolol. *Clin Pharmacokinet*. 1980;5(6):557-69. [PMID: 7002420](https://pubmed.ncbi.nlm.nih.gov/7002420/) — metoprolol PK

63. Naccarelli GV et al. Bioavailability of dronedarone tablets administered with or without food in healthy participants. *Am Heart J Plus*. 2024;45:100423. [PMID: 39114542](https://pubmed.ncbi.nlm.nih.gov/39114542/) — dronedarone food effect on bioavailability

64. Raghavan N et al. Apixaban metabolism and pharmacokinetics after oral administration to humans. *Drug Metab Dispos*. 2009;37(1):74-81. [PMID: 18832478](https://pubmed.ncbi.nlm.nih.gov/18832478/) — apixaban metabolism and PK (v1 cited a wrong PMID)

65. Frost C et al. Apixaban, an oral, direct factor Xa inhibitor: single dose safety, pharmacokinetics, pharmacodynamics and food effect in healthy subjects. *Br J Clin Pharmacol*. 2013;75(2):476-87. [PMID: 22759198](https://pubmed.ncbi.nlm.nih.gov/22759198/) — apixaban single-dose PK/PD, t1/2 ~12 h, INR 1.6x at 50 mg

66. Cirincione B et al. Population Pharmacokinetics of Apixaban in Subjects With Nonvalvular Atrial Fibrillation. *CPT Pharmacometrics Syst Pharmacol*. 2018;7(11):728-738. [PMID: 30259707](https://pubmed.ncbi.nlm.nih.gov/30259707/) — apixaban population PK in NVAF

67. Byon W et al. Population Pharmacokinetics, Pharmacodynamics, and Exploratory Exposure-Response Analyses of Apixaban in Subjects Treated for Venous Thromboembolism. *CPT Pharmacometrics Syst Pharmacol*. 2017;6(5):340-349. [PMID: 28547774](https://pubmed.ncbi.nlm.nih.gov/28547774/) — apixaban anti-FXa activity linear, 0.0159 IU per ng/mL (ANTIXA)

68. Hamberg AK et al. A PK-PD model for predicting the impact of age, CYP2C9, and VKORC1 genotype on individualization of warfarin therapy. *Clin Pharmacol Ther*. 2007;81(4):529-38. [PMID: 17301738](https://pubmed.ncbi.nlm.nih.gov/17301738/) — warfarin PK-PD: S-warfarin inhibitory Emax with delayed factor turnover

69. Dahmane E et al. Clinical Pharmacology-Driven Translational Research to Optimize Bedside Therapeutics of Sotalol Therapy. *Clin Transl Sci*. 2019;12(6):648-656. [PMID: 31328888](https://pubmed.ncbi.nlm.nih.gov/31328888/) — sotalol initiation at 80 mg BID and QTc monitoring

## 10. Computational models · 전산 모델

70. Courtemanche M et al. Ionic mechanisms underlying human atrial action potential properties: insights from a mathematical model. *Am J Physiol*. 1998;275(1):H301-21. [PMID: 9688927](https://pubmed.ncbi.nlm.nih.gov/9688927/) — Courtemanche human atrial cell model

71. Nygren A et al. Mathematical model of an adult human atrial cell: the role of K+ currents in repolarization. *Circ Res*. 1998;82(1):63-81. [PMID: 9440706](https://pubmed.ncbi.nlm.nih.gov/9440706/) — Nygren human atrial cell model

72. Maleckar MM et al. Mathematical simulations of ligand-gated and cell-type specific effects on the action potential of human atrium. *Prog Biophys Mol Biol*. 2008;98(2-3):161-70. [PMID: 19186188](https://pubmed.ncbi.nlm.nih.gov/19186188/) — Maleckar human atrial model
