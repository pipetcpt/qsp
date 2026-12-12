# Atrial Fibrillation (AF) — QSP model references

Verified 2026-12-12 against PubMed E-utilities (`python3 scripts/validate_refs.py atrial-fibrillation/af_references.md`). Each entry states how it is used in the v2 model; "fitted" means one model parameter was solved to match that number, "held out" means the number was only compared after fitting (see `af_validation_report.md`).

## 1. Guidelines and epidemiology · 지침 및 역학

1. Hindricks G, Potpara T, et al. 2020 ESC Guidelines for the diagnosis and management of atrial fibrillation developed in collaboration with the European Association for Cardio-Thoracic Surgery (EACTS): The Task Force for the diagnosis and management of atrial fibrillation of the European Society of Cardiology (ESC) Developed with the special contribution of the European Heart Rhythm Association (EHRA) of the ESC. *Eur Heart J*. 2021;42(5):373-498. [PMID: 32860505](https://pubmed.ncbi.nlm.nih.gov/32860505/)  
   *Use:* Guideline: rate/rhythm targets, anticoagulation by CHA2DS2-VASc.

2. January CT, Wann LS, et al. 2019 AHA/ACC/HRS Focused Update of the 2014 AHA/ACC/HRS Guideline for the Management of Patients With Atrial Fibrillation: A Report of the American College of Cardiology/American Heart Association Task Force on Clinical Practice Guidelines and the Heart Rhythm Society in Collaboration With the Society of Thoracic Surgeons. *Circulation*. 2019;140(2):e125-e151. [PMID: 30686041](https://pubmed.ncbi.nlm.nih.gov/30686041/)  
   *Use:* Guideline: DOAC preference over warfarin.

3. Lippi G, Sanchis-Gomar F, et al. Global epidemiology of atrial fibrillation: An increasing epidemic and public health challenge. *Int J Stroke*. 2021;16(2):217-221. [PMID: 31955707](https://pubmed.ncbi.nlm.nih.gov/31955707/)  
   *Use:* Epidemiology (README background).

4. Benjamin EJ, Levy D, et al. Independent risk factors for atrial fibrillation in a population-based cohort. The Framingham Heart Study. *JAMA*. 1994;271(11):840-4. [PMID: 8114238](https://pubmed.ncbi.nlm.nih.gov/8114238/)  
   *Use:* Risk factors (age, hypertension, heart failure) for incident AF.

5. Chugh SS, Havmoeller R, et al. Worldwide epidemiology of atrial fibrillation: a Global Burden of Disease 2010 Study. *Circulation*. 2014;129(8):837-47. [PMID: 24345399](https://pubmed.ncbi.nlm.nih.gov/24345399/)  
   *Use:* Global prevalence (README background).

6. Vanassche T, Lauw MN, et al. Risk of ischaemic stroke according to pattern of atrial fibrillation: analysis of 6563 aspirin-treated patients in ACTIVE-A and AVERROES. *Eur Heart J*. 2015;36(5):281-7a. [PMID: 25187524](https://pubmed.ncbi.nlm.nih.gov/25187524/)  
   *Use:* Calibration (held out): ischaemic stroke 2.1/3.0/4.2 %/yr for paroxysmal/persistent/permanent AF on aspirin; adjusted HR 1.83 permanent vs paroxysmal -> burden term W_AF.

## 2. Triggers and electrical remodelling · 촉발인자와 전기적 리모델링

7. Nattel S. New ideas about atrial fibrillation 50 years on. *Nature*. 2002;415(6868):219-26. [PMID: 11805846](https://pubmed.ncbi.nlm.nih.gov/11805846/)  
   *Use:* Mechanistic review: triggers + substrate.

8. Nattel S, Burstein B, et al. Atrial remodeling and atrial fibrillation: mechanisms and implications. *Circ Arrhythm Electrophysiol*. 2008;1(1):62-73. [PMID: 19808395](https://pubmed.ncbi.nlm.nih.gov/19808395/)  
   *Use:* Review: electrical vs structural remodelling time scales.

9. Allessie M, Ausma J, et al. Electrical, contractile and structural remodeling during atrial fibrillation. *Cardiovasc Res*. 2002;54(2):230-46. [PMID: 12062329](https://pubmed.ncbi.nlm.nih.gov/12062329/)  
   *Use:* Review: electrical (days), contractile and structural (weeks-months) remodelling.

10. Haïssaguerre M, Jaïs P, et al. Spontaneous initiation of atrial fibrillation by ectopic beats originating in the pulmonary veins. *N Engl J Med*. 1998;339(10):659-66. [PMID: 9725923](https://pubmed.ncbi.nlm.nih.gov/9725923/)  
   *Use:* PV ectopy initiates most paroxysmal AF -> FPV = 0.9 trigger share; PVI target.

11. Wijffels MC, Kirchhof CJ, et al. Atrial fibrillation begets atrial fibrillation. A study in awake chronically instrumented goats. *Circulation*. 1995;92(7):1954-68. [PMID: 7671380](https://pubmed.ncbi.nlm.nih.gov/7671380/)  
   *Use:* 'AF begets AF' in goats: ERP shortening within 24 h -> KERON ~1/day; positive feedback PAF -> ER.

12. Daoud EG, Bogun F, et al. Effect of atrial fibrillation on atrial refractoriness in humans. *Circulation*. 1996;94(7):1600-6. [PMID: 8840850](https://pubmed.ncbi.nlm.nih.gov/8840850/)  
   *Use:* Human ERP shortening after induced AF; supports remodelling-driven re-initiation.

13. Yu WC, Lee SH, et al. Reversal of atrial electrical remodeling following cardioversion of long-standing atrial fibrillation in man. *Cardiovasc Res*. 1999;42(2):470-6. [PMID: 10533582](https://pubmed.ncbi.nlm.nih.gov/10533582/)  
   *Use:* Human ERP recovers progressively over 4 days after cardioversion -> KEROFF 0.25/day.

14. Vest JA, Wehrens XH, et al. Defective cardiac ryanodine receptor regulation during atrial fibrillation. *Circulation*. 2005;111(16):2025-32. [PMID: 15851612](https://pubmed.ncbi.nlm.nih.gov/15851612/)  
   *Use:* RyR2 Ca2+ leak as a trigger mechanism (flecainide RyR2 block in trigger term).

15. Van Wagoner DR, Pond AL, et al. Atrial L-type Ca2+ currents and human atrial fibrillation. *Circ Res*. 1999;85(5):428-36. [PMID: 10473672](https://pubmed.ncbi.nlm.nih.gov/10473672/)  
   *Use:* ICaL down-regulation underlies ERP shortening (A_ER).

16. Yue L, Feng J, et al. Ionic remodeling underlying action potential changes in a canine model of atrial fibrillation. *Circ Res*. 1997;81(4):512-25. [PMID: 9314832](https://pubmed.ncbi.nlm.nih.gov/9314832/)  
   *Use:* Ionic remodelling (ICaL, Ito) in canine AF.

17. Workman AJ, Kane KA, et al. Cellular bases for human atrial fibrillation. *Heart Rhythm*. 2008;5(6 Suppl):S1-6. [PMID: 18456193](https://pubmed.ncbi.nlm.nih.gov/18456193/)  
   *Use:* Human atrial cellular mechanisms; beta-blockers prolong atrial refractoriness.

## 3. Wavelength, critical mass and substrate · 파장·임계질량·기질

18. MOE GK, RHEINBOLDT WC, et al. A COMPUTER MODEL OF ATRIAL FIBRILLATION. *Am Heart J*. 1964;67:200-20. [PMID: 14118488](https://pubmed.ncbi.nlm.nih.gov/14118488/)  
   *Use:* Multiple-wavelet hypothesis: basis of the AF index Q = atrial size / wavelength.

19. Wang Z, Pagé P, et al. Mechanism of flecainide's antiarrhythmic action in experimental atrial fibrillation. *Circ Res*. 1992;71(2):271-87. [PMID: 1628386](https://pubmed.ncbi.nlm.nih.gov/1628386/)  
   *Use:* Flecainide terminates AF by increasing wavelength at rapid rates -> EE_FLE on wavelength.

20. Burstein B, Nattel S. Atrial fibrosis: mechanisms and clinical relevance in atrial fibrillation. *J Am Coll Cardiol*. 2008;51(8):802-9. [PMID: 18294563](https://pubmed.ncbi.nlm.nih.gov/18294563/)  
   *Use:* Fibrosis slows conduction and stabilises re-entry -> C_FIB.

21. Frustaci A, Chimenti C, et al. Histological substrate of atrial biopsies in patients with lone atrial fibrillation. *Circulation*. 1997;96(4):1180-4. [PMID: 9286947](https://pubmed.ncbi.nlm.nih.gov/9286947/)  
   *Use:* Histological substrate in lone AF.

22. Li D, Fareh S, et al. Promotion of atrial fibrillation by heart failure in dogs: atrial remodeling of a different sort. *Circulation*. 1999;100(1):87-95. [PMID: 10393686](https://pubmed.ncbi.nlm.nih.gov/10393686/)  
   *Use:* Heart-failure-induced structural (fibrotic) substrate.

23. Marrouche NF, Wilber D, et al. Association of atrial tissue fibrosis identified by delayed enhancement MRI and atrial fibrillation catheter ablation: the DECAAF study. *JAMA*. 2014;311(5):498-506. [PMID: 24496537](https://pubmed.ncbi.nlm.nih.gov/24496537/)  
   *Use:* Calibration (held out): recurrence after ablation by LGE fibrosis stage 15.3/32.6/45.9/51.1 % at day 325.

24. Kerr CR, Humphries KH, et al. Progression to chronic atrial fibrillation after the initial diagnosis of paroxysmal atrial fibrillation: results from the Canadian Registry of Atrial Fibrillation. *Am Heart J*. 2005;149(3):489-96. [PMID: 15864238](https://pubmed.ncbi.nlm.nih.gov/15864238/)  
   *Use:* Calibration: progression paroxysmal -> chronic AF 8.6 % at 1 y (held out), 24.7 % at 5 y (fitted, RF_AF; at its lower bound).

25. de Vos CB, Pisters R, et al. Progression from paroxysmal to persistent atrial fibrillation clinical correlates and prognosis. *J Am Coll Cardiol*. 2010;55(8):725-31. [PMID: 20170808](https://pubmed.ncbi.nlm.nih.gov/20170808/)  
   *Use:* Context: 15 % progression at 1 y in HATCH; predictors age/HF/HTN.

26. Jeevanantham V, Ntim W, et al. Meta-analysis of the effect of radiofrequency catheter ablation on left atrial size, volumes and function in patients with atrial fibrillation. *Am J Cardiol*. 2010;105(9):1317-26. [PMID: 20403486](https://pubmed.ncbi.nlm.nih.gov/20403486/)  
   *Use:* Held-out direction check: LA volume falls after successful ablation, not with recurrence.

## 4. Rhythm-control trials · 율동조절 임상시험

27. Singh BN, Singh SN, et al. Amiodarone versus sotalol for atrial fibrillation. *N Engl J Med*. 2005;352(18):1861-72. [PMID: 15872201](https://pubmed.ncbi.nlm.nih.gov/15872201/)  
   *Use:* Calibration: SAFE-T spontaneous conversion 27.1 % amiodarone (fitted, EE_AMI) / 0.8 % placebo (held out); median time to recurrence 809 d amiodarone (fitted, ET_AMI) / 13 d placebo (held out), treatment received.

28. Roy D, Talajic M, et al. Amiodarone to prevent recurrence of atrial fibrillation. Canadian Trial of Atrial Fibrillation Investigators. *N Engl J Med*. 2000;342(13):913-20. [PMID: 10738049](https://pubmed.ncbi.nlm.nih.gov/10738049/)  
   *Use:* Calibration (held out): CTAF recurrence 35 % on amiodarone at mean 16 months.

29. Kirchhof P, Andresen D, et al. Short-term versus long-term antiarrhythmic drug treatment after cardioversion of atrial fibrillation (Flec-SL): a prospective, randomised, open-label, blinded endpoint assessment trial. *Lancet*. 2012;380(9838):238-46. [PMID: 22713626](https://pubmed.ncbi.nlm.nih.gov/22713626/)  
   *Use:* Calibration: Flec-SL 4-week event-free survival 52.5 % untreated (fitted, persistent T0) and hazard ratio flecainide vs none ln(0.702)/ln(0.525) = 0.55 (fitted, ET_FLE).

30. Kühlkamp V, Schirdewan A, et al. Use of metoprolol CR/XL to maintain sinus rhythm after conversion from persistent atrial fibrillation: a randomized, double-blind, placebo-controlled study. *J Am Coll Cardiol*. 2000;36(1):139-46. [PMID: 10898425](https://pubmed.ncbi.nlm.nih.gov/10898425/)  
   *Use:* Calibration: relapse 48.7 vs 59.9 % at 6 months on metoprolol CR/XL vs placebo (hazard ratio 0.73 fitted, ET_MET; absolute placebo rate held out); HR in AF 98 vs 107 bpm (held out).

31. Pluymaekers NAHA, Dudink EAMP, et al. Early or Delayed Cardioversion in Recent-Onset Atrial Fibrillation. *N Engl J Med*. 2019;380(16):1499-1508. [PMID: 30883054](https://pubmed.ncbi.nlm.nih.gov/30883054/)  
   *Use:* Calibration: RACE 7 spontaneous conversion 69 % within 48 h (fitted, KOFF); 4-week recurrence 30 % (held out).

32. Wyse DG, Waldo AL, et al. A comparison of rate control and rhythm control in patients with atrial fibrillation. *N Engl J Med*. 2002;347(23):1825-33. [PMID: 12466506](https://pubmed.ncbi.nlm.nih.gov/12466506/)  
   *Use:* Context: AFFIRM rate vs rhythm mortality (not modelled; see report §5).

33. Van Gelder IC, Hagens VE, et al. A comparison of rate control and rhythm control in patients with recurrent persistent atrial fibrillation. *N Engl J Med*. 2002;347(23):1834-40. [PMID: 12466507](https://pubmed.ncbi.nlm.nih.gov/12466507/)  
   *Use:* Context: RACE rate vs rhythm in persistent AF.

34. Kirchhof P, Camm AJ, et al. Early Rhythm-Control Therapy in Patients with Atrial Fibrillation. *N Engl J Med*. 2020;383(14):1305-1316. [PMID: 32865375](https://pubmed.ncbi.nlm.nih.gov/32865375/)  
   *Use:* Context: EAST-AFNET 4 early rhythm control (composite outcome not modelled).

35. Hohnloser SH, Crijns HJ, et al. Effect of dronedarone on cardiovascular events in atrial fibrillation. *N Engl J Med*. 2009;360(7):668-78. [PMID: 19213680](https://pubmed.ncbi.nlm.nih.gov/19213680/)  
   *Use:* Context: dronedarone (not modelled).

36. Køber L, Torp-Pedersen C, et al. Increased mortality after dronedarone therapy for severe heart failure. *N Engl J Med*. 2008;358(25):2678-87. [PMID: 18565860](https://pubmed.ncbi.nlm.nih.gov/18565860/)  
   *Use:* Context: dronedarone harm in severe HF (not modelled).

## 5. Catheter ablation · 도자절제술

37. Andrade JG, Wells GA, et al. Cryoablation or Drug Therapy for Initial Treatment of Atrial Fibrillation. *N Engl J Med*. 2021;384(4):305-315. [PMID: 33197159](https://pubmed.ncbi.nlm.nih.gov/33197159/)  
   *Use:* Calibration: EARLY-AF 1-y recurrence 67.8 % on AAD (fitted, paroxysmal T0); 42.9 % after cryoablation (held out).

38. Verma A, Jiang CY, et al. Approaches to catheter ablation for persistent atrial fibrillation. *N Engl J Med*. 2015;372(19):1812-22. [PMID: 25946280](https://pubmed.ncbi.nlm.nih.gov/25946280/)  
   *Use:* Calibration: STAR AF II 59 % freedom at 18 months after PVI alone in persistent AF (fitted, ABL_DEB).

39. Packer DL, Mark DB, et al. Effect of Catheter Ablation vs Antiarrhythmic Drug Therapy on Mortality, Stroke, Bleeding, and Cardiac Arrest Among Patients With Atrial Fibrillation: The CABANA Randomized Clinical Trial. *JAMA*. 2019;321(13):1261-1274. [PMID: 30874766](https://pubmed.ncbi.nlm.nih.gov/30874766/)  
   *Use:* Context: CABANA hard outcomes (not modelled).

40. Khan MN, Jaïs P, et al. Pulmonary-vein isolation for atrial fibrillation in patients with heart failure. *N Engl J Med*. 2008;359(17):1778-85. [PMID: 18946063](https://pubmed.ncbi.nlm.nih.gov/18946063/)  
   *Use:* Context: PVI in AF with heart failure (LVEF improvement).

41. Marrouche NF, Brachmann J, et al. Catheter Ablation for Atrial Fibrillation with Heart Failure. *N Engl J Med*. 2018;378(5):417-427. [PMID: 29385358](https://pubmed.ncbi.nlm.nih.gov/29385358/)  
   *Use:* Context: CASTLE-AF ablation in HFrEF.

42. Prabhu S, Taylor AJ, et al. Catheter Ablation Versus Medical Rate Control in Atrial Fibrillation and Systolic Dysfunction: The CAMERA-MRI Study. *J Am Coll Cardiol*. 2017;70(16):1949-1961. [PMID: 28855115](https://pubmed.ncbi.nlm.nih.gov/28855115/)  
   *Use:* Calibration: CAMERA-MRI LVEF +18 points after ablation (fitted, DEF_AF of the AF-cardiomyopathy phenotype) vs +4.4 with rate control (held out); post-ablation AF burden 1.6 % (held out).

## 6. Rate control · 맥박수 조절

43. Farshi R, Kistner D, et al. Ventricular rate control in chronic atrial fibrillation during daily activity and programmed exercise: a crossover open-label study of five drug regimens. *J Am Coll Cardiol*. 1999;33(2):304-10. [PMID: 9973007](https://pubmed.ncbi.nlm.nih.gov/9973007/)  
   *Use:* Calibration: 24-h mean ventricular rate digoxin 78.9, diltiazem 80.0, atenolol 75.9 (fitted, EV_DIG/EV_DIL/EV_MET) and digoxin+diltiazem 67.3, digoxin+atenolol 65.0 bpm (held out).

44. Van Gelder IC, Groenveld HF, et al. Lenient versus strict rate control in patients with atrial fibrillation. *N Engl J Med*. 2010;362(15):1363-73. [PMID: 20231232](https://pubmed.ncbi.nlm.nih.gov/20231232/)  
   *Use:* Context: RACE II lenient (<110 bpm) vs strict rate control.

## 7. Antiarrhythmic and rate-control drug PK/PD · 약동/약력학

45. Latini R, Tognoni G, et al. Clinical pharmacokinetics of amiodarone. *Clin Pharmacokinet*. 1984;9(2):136-56. [PMID: 6370540](https://pubmed.ncbi.nlm.nih.gov/6370540/)  
   *Use:* Amiodarone PK: CL 0.10-0.77 L/min, Vd 0.9-148 L/kg, t1/2 up to 100 days after long-term therapy -> 3-compartment model with deep tissue effect site.

46. Zipes DP, Prystowsky EN, et al. Amiodarone: electrophysiologic actions, pharmacokinetics and clinical effects. *J Am Coll Cardiol*. 1984;3(4):1059-71. [PMID: 6368644](https://pubmed.ncbi.nlm.nih.gov/6368644/)  
   *Use:* Amiodarone electrophysiology (class III + beta + Ca block).

47. Oetgen WJ, Sobol SM, et al. Amiodarone-digoxin interaction. Clinical and experimental observations. *Chest*. 1984;86(1):75-9. [PMID: 6734297](https://pubmed.ncbi.nlm.nih.gov/6734297/)  
   *Use:* Held out: amiodarone doubles serum digoxin (0.6 -> 1.2 ng/mL).

48. Sanoski CA, Bauman JL. Clinical observations with the amiodarone/warfarin interaction: dosing relationships with long-term therapy. *Chest*. 2002;121(1):19-23. [PMID: 11796427](https://pubmed.ncbi.nlm.nih.gov/11796427/)  
   *Use:* Held out: warfarin dose reduced ~30 % at amiodarone 200 mg/day (44 % peak).

49. Conard GJ, Ober RE. Metabolism of flecainide. *Am J Cardiol*. 1984;53(5):41B-51B. [PMID: 6364769](https://pubmed.ncbi.nlm.nih.gov/6364769/)  
   *Use:* Flecainide disposition (t1/2 ~20 h; renal + CYP2D6).

50. Regårdh CG, Johnsson G. Clinical pharmacokinetics of metoprolol. *Clin Pharmacokinet*. 1980;5(6):557-69. [PMID: 7002420](https://pubmed.ncbi.nlm.nih.gov/7002420/)  
   *Use:* Metoprolol PK: CL ~1 L/min, F ~50 %, t1/2 3-4 h.

51. Abrahamsson B, Lücker P, et al. The relationship between metoprolol plasma concentration and beta 1-blockade in healthy subjects: a study on conventional metoprolol and metoprolol CR/ZOK formulations. *J Clin Pharmacol*. 1990;30(S2):S46-54. [PMID: 1968913](https://pubmed.ncbi.nlm.nih.gov/1968913/)  
   *Use:* Metoprolol C50 for beta-1 blockade 105 nmol/L (~28 ng/mL) -> EC_MET 30 ng/mL.

52. Hermann P, Morselli PL. Pharmacokinetics of diltiazem and other calcium entry blockers. *Acta Pharmacol Toxicol (Copenh)*. 1985;57 Suppl 2:10-20. [PMID: 3904330](https://pubmed.ncbi.nlm.nih.gov/3904330/)  
   *Use:* Diltiazem PK (F ~40 %, extensive first pass).

53. Rathore SS, Curtis JP, et al. Association of serum digoxin concentration and outcomes in patients with heart failure. *JAMA*. 2003;289(7):871-8. [PMID: 12588271](https://pubmed.ncbi.nlm.nih.gov/12588271/)  
   *Use:* Held out: serum digoxin 0.5-0.9 ng/mL at usual doses (DIG).

## 8. Anticoagulation trials and PK/PD · 항응고 임상시험과 약동/약력학

54. Granger CB, Alexander JH, et al. Apixaban versus warfarin in patients with atrial fibrillation. *N Engl J Med*. 2011;365(11):981-92. [PMID: 21870978](https://pubmed.ncbi.nlm.nih.gov/21870978/)  
   *Use:* Calibration: ARISTOTLE ischaemic stroke/SE, major bleeding, ICH and death on apixaban vs warfarin (fitted: EI_W, EC_API, R_MB, BI_API, BC_W, BC_API, R_DTH; TTR 62.2 % -> sd_VKN; apixaban death held out).

55. Connolly SJ, Eikelboom J, et al. Apixaban in patients with atrial fibrillation. *N Engl J Med*. 2011;364(9):806-17. [PMID: 21309657](https://pubmed.ncbi.nlm.nih.gov/21309657/)  
   *Use:* Calibration (held out): AVERROES apixaban vs aspirin stroke/SE HR 0.45, major bleeding HR 1.13, ICH 11 vs 13 events.

56. Hart RG, Pearce LA, et al. Meta-analysis: antithrombotic therapy to prevent stroke in patients who have nonvalvular atrial fibrillation. *Ann Intern Med*. 2007;146(12):857-67. [PMID: 17577005](https://pubmed.ncbi.nlm.nih.gov/17577005/)  
   *Use:* Calibration (held out): adjusted-dose warfarin reduces stroke 64 % vs control; aspirin 22 % (EM_ASA).

57. Hylek EM, Skates SJ, et al. An analysis of the lowest effective intensity of prophylactic anticoagulation for patients with nonrheumatic atrial fibrillation. *N Engl J Med*. 1996;335(8):540-6. [PMID: 8678931](https://pubmed.ncbi.nlm.nih.gov/8678931/)  
   *Use:* Calibration (held out): stroke odds vs INR 2.0 -> 2.0 (INR 1.7), 3.3 (1.5), 6.0 (1.3); shape of the INR-effect curve (I50_W, N_W assumed).

58. Hylek EM, Singer DE. Risk factors for intracranial hemorrhage in outpatients taking warfarin. *Ann Intern Med*. 1994;120(11):897-902. [PMID: 8172435](https://pubmed.ncbi.nlm.nih.gov/8172435/)  
   *Use:* ICH risk rises with anticoagulation intensity -> log-linear INR bleeding multipliers.

59. Hamberg AK, Dahl ML, et al. A PK-PD model for predicting the impact of age, CYP2C9, and VKORC1 genotype on individualization of warfarin therapy. *Clin Pharmacol Ther*. 2007;81(4):529-38. [PMID: 17301738](https://pubmed.ncbi.nlm.nih.gov/17301738/)  
   *Use:* Warfarin PK/PD model (S-warfarin CL 0.174 L/h, EC50 4.61 mg/L for VKORC1 G/G, Hill 0.424, transit MTT 11.6 h / 120 h, INRmax 20, lambda 3.61).

60. Raghavan N, Frost CE, et al. Apixaban metabolism and pharmacokinetics after oral administration to humans. *Drug Metab Dispos*. 2009;37(1):74-81. [PMID: 18832478](https://pubmed.ncbi.nlm.nih.gov/18832478/)  
   *Use:* Apixaban absorption and elimination pathways.

61. Cirincione B, Kowalski K, et al. Population Pharmacokinetics of Apixaban in Subjects With Nonvalvular Atrial Fibrillation. *CPT Pharmacometrics Syst Pharmacol*. 2018;7(11):728-738. [PMID: 30259707](https://pubmed.ncbi.nlm.nih.gov/30259707/)  
   *Use:* Apixaban 2-compartment population PK in NVAF (structure).

62. Byon W, Garonzik S, et al. Apixaban: A Clinical Pharmacokinetic and Pharmacodynamic Review. *Clin Pharmacokinet*. 2019;58(10):1265-1279. [PMID: 31089975](https://pubmed.ncbi.nlm.nih.gov/31089975/)  
   *Use:* Apixaban PK/PD review: t1/2 ~12 h, anti-Xa activity proportional to concentration.

63. Connolly SJ, Ezekowitz MD, et al. Dabigatran versus warfarin in patients with atrial fibrillation. *N Engl J Med*. 2009;361(12):1139-51. [PMID: 19717844](https://pubmed.ncbi.nlm.nih.gov/19717844/)  
   *Use:* Context: dabigatran (not modelled).

64. Patel MR, Mahaffey KW, et al. Rivaroxaban versus warfarin in nonvalvular atrial fibrillation. *N Engl J Med*. 2011;365(10):883-91. [PMID: 21830957](https://pubmed.ncbi.nlm.nih.gov/21830957/)  
   *Use:* Context: rivaroxaban (not modelled).

65. Giugliano RP, Ruff CT, et al. Edoxaban versus warfarin in patients with atrial fibrillation. *N Engl J Med*. 2013;369(22):2093-104. [PMID: 24251359](https://pubmed.ncbi.nlm.nih.gov/24251359/)  
   *Use:* Context: edoxaban (not modelled).

66. Ruff CT, Giugliano RP, et al. Comparison of the efficacy and safety of new oral anticoagulants with warfarin in patients with atrial fibrillation: a meta-analysis of randomised trials. *Lancet*. 2014;383(9921):955-62. [PMID: 24315724](https://pubmed.ncbi.nlm.nih.gov/24315724/)  
   *Use:* Context: DOAC meta-analysis (class effects vs warfarin).

## 9. Risk scores · 위험 점수

67. Lip GY, Nieuwlaat R, et al. Refining clinical risk stratification for predicting stroke and thromboembolism in atrial fibrillation using a novel risk factor-based approach: the euro heart survey on atrial fibrillation. *Chest*. 2010;137(2):263-72. [PMID: 19762550](https://pubmed.ncbi.nlm.nih.gov/19762550/)  
   *Use:* CHA2DS2-VASc score -> untreated stroke rate (3.2-4.0 %/yr at scores 3-4 -> R_IS 3.4 %/yr for the ARISTOTLE-like population; Shiny profile mapping).

68. Pisters R, Lane DA, et al. A novel user-friendly score (HAS-BLED) to assess 1-year risk of major bleeding in patients with atrial fibrillation: the Euro Heart Survey. *Chest*. 2010;138(5):1093-100. [PMID: 20299623](https://pubmed.ncbi.nlm.nih.gov/20299623/)  
   *Use:* HAS-BLED (bleeding risk; Shiny input scales R_MB).

69. Olesen JB, Lip GY, et al. Validation of risk stratification schemes for predicting stroke and thromboembolism in patients with atrial fibrillation: nationwide cohort study. *BMJ*. 2011;342:d124. [PMID: 21282258](https://pubmed.ncbi.nlm.nih.gov/21282258/)  
   *Use:* Validation of CHA2DS2-VASc in a nationwide cohort.

## 10. Inflammation, oxidative stress and computational models · 염증·산화스트레스·전산모델

70. Issac TT, Dokainish H, et al. Role of inflammation in initiation and perpetuation of atrial fibrillation: a systematic review of the published data. *J Am Coll Cardiol*. 2007;50(21):2021-8. [PMID: 18021867](https://pubmed.ncbi.nlm.nih.gov/18021867/)  
   *Use:* Inflammation in AF (map context; not an ODE state).

71. Mihm MJ, Yu F, et al. Impaired myofibrillar energetics and oxidative injury during human atrial fibrillation. *Circulation*. 2001;104(2):174-80. [PMID: 11447082](https://pubmed.ncbi.nlm.nih.gov/11447082/)  
   *Use:* Oxidative injury in human AF (map context).

72. Korantzopoulos P, Kolettis TM, et al. The role of oxidative stress in the pathogenesis and perpetuation of atrial fibrillation. *Int J Cardiol*. 2007;115(2):135-43. [PMID: 16764958](https://pubmed.ncbi.nlm.nih.gov/16764958/)  
   *Use:* Oxidative stress review (map context).

73. Trayanova NA. Mathematical approaches to understanding and imaging atrial fibrillation: significance for mechanisms and management. *Circ Res*. 2014;114(9):1516-31. [PMID: 24763468](https://pubmed.ncbi.nlm.nih.gov/24763468/)  
   *Use:* Computational AF modelling review.

74. Courtemanche M, Ramirez RJ, et al. Ionic mechanisms underlying human atrial action potential properties: insights from a mathematical model. *Am J Physiol*. 1998;275(1):H301-21. [PMID: 9688927](https://pubmed.ncbi.nlm.nih.gov/9688927/)  
   *Use:* Human atrial action-potential model (ionic detail beyond this model).

75. Nygren A, Fiset C, et al. Mathematical model of an adult human atrial cell: the role of K+ currents in repolarization. *Circ Res*. 1998;82(1):63-81. [PMID: 9440706](https://pubmed.ncbi.nlm.nih.gov/9440706/)  
   *Use:* Human atrial cell model.

76. Maleckar MM, Greenstein JL, et al. Mathematical simulations of ligand-gated and cell-type specific effects on the action potential of human atrium. *Prog Biophys Mol Biol*. 2008;98(2-3):161-70. [PMID: 19186188](https://pubmed.ncbi.nlm.nih.gov/19186188/)  
   *Use:* Ligand-gated (ACh) atrial AP model.
