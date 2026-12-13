# Cardiogenic Shock — References (QSP model v2)

> 심인성 쇼크(AMI-CS) QSP 모델 v2의 근거 문헌입니다. 2026-12-13 검증에서 모든 PMID를 PubMed E-utilities로 확인했습니다 (`python3 scripts/validate_refs.py cardiogenic-shock/cs_references.md`).
> v1 목록 63편 중 23편의 PMID가 다른 논문을 가리켰거나(예: #26 → MG53 대사 논문, #39 → 수질 기준, #41 → 한약 추출물) 찾을 수 없어, 16편은 올바른 PMID로 교정하고 6편(검색 불가·출처 불명)과 중복 1편은 삭제했으며, 모델 보정·약동학·순환생리 문헌을 추가했습니다.
> Section headings note which validation checks (`cs_calibration.csv`) each source supports.

## 1. Definitions, epidemiology, staging (정의·역학·병기)

1. **Hochman JS, et al.** Cardiogenic shock complicating acute myocardial infarction—etiologies, management and outcome: an overview of the SHOCK trial registry. *J Am Coll Cardiol.* 2000;36(3 Suppl A):1063-70. [PubMed 10985706](https://pubmed.ncbi.nlm.nih.gov/10985706/)
2. **Reynolds HR, Hochman JS.** Cardiogenic shock: current concepts and improving outcomes. *Circulation.* 2008;117(5):686-97. [PubMed 18250279](https://pubmed.ncbi.nlm.nih.gov/18250279/)
3. **van Diepen S, et al.** Contemporary management of cardiogenic shock: a scientific statement from the American Heart Association. *Circulation.* 2017;136(16):e232-e268. [PubMed 28923988](https://pubmed.ncbi.nlm.nih.gov/28923988/)
4. **Naidu SS, et al.** SCAI SHOCK Stage Classification Expert Consensus update. *J Am Coll Cardiol.* 2022;79(9):933-46. [PubMed 35115207](https://pubmed.ncbi.nlm.nih.gov/35115207/)
5. **Berg DD, et al.** Epidemiology of shock in contemporary cardiac intensive care units (CCU). *Circ Cardiovasc Qual Outcomes.* 2019;12(3):e005618. [PubMed 30879324](https://pubmed.ncbi.nlm.nih.gov/30879324/)
6. **Vahdatpour C, et al.** Cardiogenic shock. *J Am Heart Assoc.* 2019;8(8):e011991. [PubMed 30947630](https://pubmed.ncbi.nlm.nih.gov/30947630/)
7. **Jentzer JC, et al.** Cardiogenic shock classification to predict mortality in the cardiac intensive care unit (SCAI proxy). *J Am Coll Cardiol.* 2019;74(17):2117-28. [PubMed 31548097](https://pubmed.ncbi.nlm.nih.gov/31548097/)
8. **Fincke R, et al.** Cardiac power is the strongest hemodynamic correlate of mortality in cardiogenic shock: a report from the SHOCK trial registry. *J Am Coll Cardiol. 2004;44(2):340-8.* [PubMed 15261929](https://pubmed.ncbi.nlm.nih.gov/15261929/)

## 2. Pathophysiology, inflammation, microcirculation (병태생리)

9. **Kohsaka S, et al.** Systemic inflammatory response syndrome after acute myocardial infarction complicated by cardiogenic shock. *Arch Intern Med.* 2005;165(14):1643-50. [PubMed 16043684](https://pubmed.ncbi.nlm.nih.gov/16043684/)
10. **Hochman JS.** Cardiogenic shock complicating acute myocardial infarction: expanding the paradigm. *Circulation.* 2003;107(24):2998-3002. [PubMed 12821585](https://pubmed.ncbi.nlm.nih.gov/12821585/)
11. **Geppert A, et al.** Plasma concentrations of interleukin-6, organ failure, vasopressor support, and successful coronary revascularization in predicting 30-day mortality of patients with cardiogenic shock complicating acute myocardial infarction. *Crit Care Med.* 2006;34(8):2035-42. [PubMed 16775569](https://pubmed.ncbi.nlm.nih.gov/16775569/)
12. **De Backer D, et al.** Microvascular alterations in patients with acute severe heart failure and cardiogenic shock. *Am Heart J. 2004;147(1):91-9.* [PubMed 14691425](https://pubmed.ncbi.nlm.nih.gov/14691425/)
13. **Alexander JH, et al.** Effect of tilarginine acetate in patients with acute myocardial infarction and cardiogenic shock: the TRIUMPH randomized controlled trial. *JAMA. 2007;297(15):1657-66.* [PubMed 17387132](https://pubmed.ncbi.nlm.nih.gov/17387132/)

## 3. Infarct evolution and myocardial salvage (경색 진행·심근 구제) — `KNEC`, `KREP`

14. **Reimer KA, et al.** The wavefront phenomenon of ischemic cell death. 1. Myocardial infarct size vs duration of coronary occlusion in dogs. *Circulation. 1977;56(5):786-94.* [PubMed 912839](https://pubmed.ncbi.nlm.nih.gov/912839/)
15. **Reimer KA, Jennings RB.** The "wavefront phenomenon" of myocardial ischemic cell death. II. Transmural progression of necrosis within the framework of ischemic bed size (myocardium at risk) and collateral flow. *Lab Invest. 1979;40(6):633-44.* [PubMed 449273](https://pubmed.ncbi.nlm.nih.gov/449273/)
16. **Kapur NK, et al.** Unloading the left ventricle before reperfusion in patients with anterior ST-segment-elevation myocardial infarction. *Circulation. 2019;139(3):337-46.* [PubMed 30586728](https://pubmed.ncbi.nlm.nih.gov/30586728/)

## 4. Circulatory physiology used in the ODEs (순환 생리) — elastance pumps, venous return, PVA

17. **Suga H, Sagawa K, Shoukas AA.** Load independence of the instantaneous pressure-volume ratio of the canine left ventricle and effects of epinephrine and heart rate on the ratio. *Circ Res. 1973;32(3):314-22.* [PubMed 4691336](https://pubmed.ncbi.nlm.nih.gov/4691336/)
18. **Suga H.** Cardiac energetics: from E(max) to pressure-volume area. *Clin Exp Pharmacol Physiol. 2003;30(8):580-5.* [PubMed 12890183](https://pubmed.ncbi.nlm.nih.gov/12890183/)
19. **Guyton AC.** Determination of cardiac output by equating venous return curves with cardiac response curves. *Physiol Rev. 1955;35(1):123-9.* [PubMed 14356924](https://pubmed.ncbi.nlm.nih.gov/14356924/)
20. **Uemura K, et al.** A novel framework of circulatory equilibrium. *Am J Physiol Heart Circ Physiol. 2004;286(6):H2376-85.* [PubMed 14764438](https://pubmed.ncbi.nlm.nih.gov/14764438/)
21. **Persichini R, et al.** Effects of norepinephrine on mean systemic pressure and venous return in human septic shock. *Crit Care Med. 2012;40(12):3146-53.* [PubMed 22926333](https://pubmed.ncbi.nlm.nih.gov/22926333/)
22. **Burkhoff D, et al.** Hemodynamics of mechanical circulatory support. *J Am Coll Cardiol. 2015;66(23):2663-74.* [PubMed 26670067](https://pubmed.ncbi.nlm.nih.gov/26670067/)

## 5. Hemodynamic monitoring (혈역학 모니터링)

23. **Forrester JS, et al.** Medical therapy of acute myocardial infarction by application of hemodynamic subsets. *N Engl J Med.* 1976;295(25):1404-13 (second of two parts). [PubMed 790194](https://pubmed.ncbi.nlm.nih.gov/790194/)
24. **Garan AR, et al.** Complete hemodynamic profiling with pulmonary artery catheters in cardiogenic shock is associated with lower in-hospital mortality. *JACC Heart Fail.* 2020;8(11):903-13. [PubMed 33121702](https://pubmed.ncbi.nlm.nih.gov/33121702/)
25. **Mebazaa A, et al.** Acute heart failure and cardiogenic shock: a multidisciplinary practical guidance. *Intensive Care Med.* 2016;42(2):147-63. [PubMed 26370690](https://pubmed.ncbi.nlm.nih.gov/26370690/)
26. **Hernández G, et al.** Effect of a resuscitation strategy targeting peripheral perfusion status vs serum lactate levels on 28-day mortality among patients with septic shock: The ANDROMEDA-SHOCK randomized clinical trial. *JAMA.* 2019;321(7):654-64. [PubMed 30772908](https://pubmed.ncbi.nlm.nih.gov/30772908/)

## 6. Trials: revascularisation (재관류) — held-out H7–H9

27. **Hochman JS, et al.** Early revascularization in acute myocardial infarction complicated by cardiogenic shock. SHOCK Investigators. *N Engl J Med.* 1999;341(9):625-34. [PubMed 10460813](https://pubmed.ncbi.nlm.nih.gov/10460813/)
28. **Hochman JS, et al.** Early revascularization and long-term survival in cardiogenic shock complicating acute myocardial infarction (SHOCK 6-year). *JAMA.* 2006;295(21):2511-5. [PubMed 16757723](https://pubmed.ncbi.nlm.nih.gov/16757723/)
29. **Thiele H, et al.** PCI strategies in patients with acute myocardial infarction and cardiogenic shock (CULPRIT-SHOCK). *N Engl J Med.* 2017;377(25):2419-32. [PubMed 29083953](https://pubmed.ncbi.nlm.nih.gov/29083953/)
30. **Thiele H, et al.** One-year outcomes after PCI strategies in cardiogenic shock (CULPRIT-SHOCK). *N Engl J Med.* 2018;379(18):1699-1710. [PubMed 30145971](https://pubmed.ncbi.nlm.nih.gov/30145971/)

## 7. Trials: mechanical circulatory support (MCS) — fitted F1–F2, held-out H2, H5–H6, H10–H14

31. **Thiele H, et al.** Intraaortic balloon support for myocardial infarction with cardiogenic shock (IABP-SHOCK II). *N Engl J Med.* 2012;367(14):1287-96. [PubMed 22920912](https://pubmed.ncbi.nlm.nih.gov/22920912/)
32. **Thiele H, et al.** Intra-aortic balloon counterpulsation in acute myocardial infarction complicated by cardiogenic shock (IABP-SHOCK II): final 12 month results. *Lancet.* 2013;382(9905):1638-45. [PubMed 24011548](https://pubmed.ncbi.nlm.nih.gov/24011548/)
33. **Thiele H, et al.** Long-term (6-year) survival in IABP-SHOCK II. *Circulation.* 2019;139(3):395-403. [PubMed 30586721](https://pubmed.ncbi.nlm.nih.gov/30586721/)
34. **Prondzinsky R, et al.** Hemodynamic effects of intra-aortic balloon counterpulsation in patients with acute myocardial infarction complicated by cardiogenic shock: results of the prospective, randomized IABP-SHOCK trial. *Shock.* 2012;37(4):378-84. [PubMed 22266974](https://pubmed.ncbi.nlm.nih.gov/22266974/)
35. **Ouweneel DM, et al.** Percutaneous mechanical circulatory support versus IABP in cardiogenic shock after acute myocardial infarction (IMPRESS). *J Am Coll Cardiol.* 2017;69(3):278-87. [PubMed 27810347](https://pubmed.ncbi.nlm.nih.gov/27810347/)
36. **Schrage B, et al.** Impella support for acute myocardial infarction complicated by cardiogenic shock. *Circulation.* 2019;139(10):1249-58. [PubMed 30586755](https://pubmed.ncbi.nlm.nih.gov/30586755/)
37. **Møller JE, et al.** Microaxial flow pump or standard care in infarct-related cardiogenic shock (DanGer Shock). *N Engl J Med.* 2024;390(15):1382-93. [PubMed 38587239](https://pubmed.ncbi.nlm.nih.gov/38587239/)
38. **Thiele H, et al.** Extracorporeal life support in infarct-related cardiogenic shock (ECLS-SHOCK). *N Engl J Med.* 2023;389(14):1286-97. [PubMed 37634145](https://pubmed.ncbi.nlm.nih.gov/37634145/)
39. **Desch S, et al.** Routine extracorporeal life support in infarct-related cardiogenic shock: 1-year results of the ECLS-SHOCK trial. *Eur Heart J. 2024;45(39):4200-3.* [PubMed 39219338](https://pubmed.ncbi.nlm.nih.gov/39219338/)
40. **Ostadal P, et al.** Extracorporeal membrane oxygenation in the therapy of cardiogenic shock (ECMO-CS). *Circulation.* 2023;147(6):454-64. [PubMed 36335478](https://pubmed.ncbi.nlm.nih.gov/36335478/)
41. **Banning AS, et al.** Veno-arterial extracorporeal membrane oxygenation or standard care in patients with cardiogenic shock complicating acute myocardial infarction (EURO-SHOCK). *EuroIntervention.* 2023;19(6):482-492. [PubMed 37334659](https://pubmed.ncbi.nlm.nih.gov/37334659/)
42. **Kern MJ, et al.** Enhanced coronary blood flow velocity during intraaortic balloon counterpulsation in critically ill patients. *J Am Coll Cardiol. 1993;21(2):359-68.* [PubMed 8425999](https://pubmed.ncbi.nlm.nih.gov/8425999/)
43. **Cheng JM, et al.** Percutaneous left ventricular assist devices vs. intra-aortic balloon pump counterpulsation for treatment of cardiogenic shock: a meta-analysis of controlled trials. *Eur Heart J. 2009;30(17):2102-8.* [PubMed 19617601](https://pubmed.ncbi.nlm.nih.gov/19617601/)
44. **Schrage B, et al.** Left ventricular unloading is associated with lower mortality in patients with cardiogenic shock treated with venoarterial extracorporeal membrane oxygenation. *Circulation. 2020;142(22):2095-106.* [PubMed 33032450](https://pubmed.ncbi.nlm.nih.gov/33032450/)

## 8. Trials: vasopressors and inotropes (혈관수축제·강심제) — fitted F3, held-out H1, H15–H20, H22

45. **De Backer D, et al.** Comparison of dopamine and norepinephrine in the treatment of shock (SOAP II). *N Engl J Med.* 2010;362(9):779-89. [PubMed 20200382](https://pubmed.ncbi.nlm.nih.gov/20200382/)
46. **Levy B, et al.** Epinephrine versus norepinephrine for cardiogenic shock after acute myocardial infarction. *J Am Coll Cardiol.* 2018;72(2):173-82. [PubMed 29976291](https://pubmed.ncbi.nlm.nih.gov/29976291/)
47. **Levy B, et al.** Comparison of norepinephrine-dobutamine to epinephrine for hemodynamics, lactate metabolism, and organ function variables in cardiogenic shock. A prospective, randomized pilot study. *Crit Care Med. 2011;39(3):450-5.* [PubMed 21037469](https://pubmed.ncbi.nlm.nih.gov/21037469/)
48. **Mathew R, et al.** Milrinone as compared with dobutamine in the treatment of cardiogenic shock (DOREMI). *N Engl J Med.* 2021;385(6):516-25. [PubMed 34347952](https://pubmed.ncbi.nlm.nih.gov/34347952/)
49. **Karlsberg RP, et al.** Comparative efficacy of short-term intravenous infusions of milrinone and dobutamine in acute congestive heart failure following acute myocardial infarction. *Clin Cardiol. 1996;19(1):21-30.* [PubMed 8903534](https://pubmed.ncbi.nlm.nih.gov/8903534/)
50. **Russell JA, et al.** Vasopressin versus norepinephrine infusion in patients with septic shock. *N Engl J Med.* 2008;358(9):877-87. [PubMed 18305265](https://pubmed.ncbi.nlm.nih.gov/18305265/)
51. **Mebazaa A, et al.** Levosimendan vs dobutamine for patients with acute decompensated heart failure (SURVIVE). *JAMA.* 2007;297(17):1883-91. [PubMed 17473298](https://pubmed.ncbi.nlm.nih.gov/17473298/)
52. **Follath F, et al.** Efficacy and safety of intravenous levosimendan compared with dobutamine in severe low-output heart failure (LIDO). *Lancet.* 2002;360(9328):196-202. [PubMed 12133653](https://pubmed.ncbi.nlm.nih.gov/12133653/)
53. **Lannemyr L, et al.** Effects of milrinone on renal perfusion, filtration and oxygenation in patients with acute heart failure and low cardiac output. *J Crit Care.* 2020;57:225-31. [PubMed 31919012](https://pubmed.ncbi.nlm.nih.gov/31919012/)
54. **Tarvasmäki T, et al.** Current real-life use of vasopressors and inotropes in cardiogenic shock — adrenaline use is associated with excess organ injury and mortality (CardShock). *Crit Care.* 2016;20(1):208. [PubMed 27374027](https://pubmed.ncbi.nlm.nih.gov/27374027/)

## 9. Pharmacokinetics (약동학) — PK checks P1–P8

55. **Beloeil H, et al.** Norepinephrine kinetics and dynamics in septic shock and trauma patients. *Br J Anaesth. 2005;95(6):782-8.* [PubMed 16227334](https://pubmed.ncbi.nlm.nih.gov/16227334/)
56. **Kates RE, Leier CV.** Dobutamine pharmacokinetics in severe heart failure. *Clin Pharmacol Ther. 1978;24(5):537-41.* [PubMed 699477](https://pubmed.ncbi.nlm.nih.gov/699477/)
57. **Kivikko M, et al.** Pharmacokinetics of levosimendan and its metabolites during and after a 24-hour continuous infusion in patients with severe heart failure. *Int J Clin Pharmacol Ther. 2002;40(10):465-71.* [PubMed 12395979](https://pubmed.ncbi.nlm.nih.gov/12395979/)
58. **Antila S, et al.** Pharmacokinetics of levosimendan and its circulating metabolites in patients with heart failure after an extended continuous infusion of levosimendan. *Br J Clin Pharmacol. 2004;57(4):412-5.* [PubMed 15025738](https://pubmed.ncbi.nlm.nih.gov/15025738/)
59. **Puttonen J, et al.** Effect of severe renal failure and haemodialysis on the pharmacokinetics of levosimendan and its metabolites. *Clin Pharmacokinet. 2007;46(3):235-46.* [PubMed 17328582](https://pubmed.ncbi.nlm.nih.gov/17328582/)
60. **Puttonen J, et al.** Pharmacokinetics of intravenous levosimendan and its metabolites in subjects with hepatic impairment. *J Clin Pharmacol. 2008;48(4):445-54.* [PubMed 18303124](https://pubmed.ncbi.nlm.nih.gov/18303124/)

## 10. Pharmacology (약리)

61. **Pollesello P, et al.** Calcium sensitizers: what have we learned over the last 25 years? *Int J Cardiol.* 2016;203:543-8. [PubMed 26580334](https://pubmed.ncbi.nlm.nih.gov/26580334/)
62. **Pathak A, et al.** Pharmacology of levosimendan: inotropic, vasodilatory and cardioprotective effects. *J Clin Pharm Ther.* 2013;38(5):341-9. [PubMed 23594161](https://pubmed.ncbi.nlm.nih.gov/23594161/)
63. **Endoh M.** Mechanisms of action of novel cardiotonic agents. *J Cardiovasc Pharmacol.* 2002;40(3):323-38. [PubMed 12198318](https://pubmed.ncbi.nlm.nih.gov/12198318/)
64. **Holmes CL, et al.** Physiology of vasopressin relevant to management of septic shock. *Chest.* 2001;120(3):989-1002. [PubMed 11555538](https://pubmed.ncbi.nlm.nih.gov/11555538/)
65. **Bangash MN, et al.** Use of inotropes and vasopressor agents in critically ill patients. *Br J Pharmacol.* 2012;165(7):2015-33. [PubMed 21740415](https://pubmed.ncbi.nlm.nih.gov/21740415/)

## 11. Lactate, kidney and multi-organ dysfunction (젖산·AKI·다장기부전) — held-out H21

66. **Fuernau G, et al.** Arterial lactate in cardiogenic shock: prognostic value of clearance vs single values (IABP-SHOCK II substudy). *JACC Cardiovasc Interv.* 2020;13(19):2208-16. [PubMed 33032708](https://pubmed.ncbi.nlm.nih.gov/33032708/)
67. **Frydland M, et al.** Lactate is a prognostic factor in patients admitted with suspected ST-elevation myocardial infarction. *Shock.* 2019;51(3):321-7. [PubMed 30286032](https://pubmed.ncbi.nlm.nih.gov/30286032/)
68. **Tarvasmäki T, et al.** Acute kidney injury in cardiogenic shock: definitions, incidence, haemodynamic alterations, and mortality (CardShock). *Eur J Heart Fail.* 2018;20(3):572-81. [PubMed 28960633](https://pubmed.ncbi.nlm.nih.gov/28960633/)

## 12. Risk scores and prognostication (위험도 평가)

69. **Pöss J, et al.** Risk stratification for patients in cardiogenic shock after acute myocardial infarction (IABP-SHOCK II risk score). *J Am Coll Cardiol.* 2017;69(15):1913-20. [PubMed 28408020](https://pubmed.ncbi.nlm.nih.gov/28408020/)
70. **Harjola VP, et al.** Clinical picture and risk prediction of short-term mortality in cardiogenic shock (CardShock study). *Eur J Heart Fail.* 2015;17(5):501-9. [PubMed 25820680](https://pubmed.ncbi.nlm.nih.gov/25820680/)
71. **Sleeper LA, et al.** A severity scoring system for risk assessment of patients with cardiogenic shock (SHOCK score). *Am Heart J.* 2010;160(3):443-50. [PubMed 20826251](https://pubmed.ncbi.nlm.nih.gov/20826251/)

## 13. Guidelines, systems of care (가이드라인)

72. **Byrne RA, et al.** 2023 ESC Guidelines for the management of acute coronary syndromes. *Eur Heart J.* 2023;44(38):3720-3826. [PubMed 37622654](https://pubmed.ncbi.nlm.nih.gov/37622654/)
73. **Heidenreich PA, et al.** 2022 AHA/ACC/HFSA guideline for the management of heart failure. *J Am Coll Cardiol.* 2022;79(17):e263-e421. [PubMed 35379503](https://pubmed.ncbi.nlm.nih.gov/35379503/)
74. **Mebazaa A, et al.** Practical recommendations on the management of perioperative heart failure in cardiac surgery. *Crit Care.* 2010;14(2):201. [PubMed 20497611](https://pubmed.ncbi.nlm.nih.gov/20497611/)
75. **Tehrani BN, et al.** Standardized team-based care for cardiogenic shock. *J Am Coll Cardiol.* 2019;73(13):1659-69. [PubMed 30947919](https://pubmed.ncbi.nlm.nih.gov/30947919/)
76. **Basir MB, et al.** Improved outcomes associated with the use of shock protocols (NCSI). *Catheter Cardiovasc Interv.* 2019;93(7):1173-83. [PubMed 31025538](https://pubmed.ncbi.nlm.nih.gov/31025538/)
77. **Henry TD, et al.** Invasive management of acute myocardial infarction complicated by cardiogenic shock: a scientific statement from the AHA. *Circulation.* 2021;143(15):e815-e829. [PubMed 33657830](https://pubmed.ncbi.nlm.nih.gov/33657830/)
78. **Chioncel O, et al.** Epidemiology, pathophysiology and contemporary management of cardiogenic shock — a position statement from the Heart Failure Association of the ESC. *Eur J Heart Fail.* 2020;22(8):1315-41. [PubMed 32469155](https://pubmed.ncbi.nlm.nih.gov/32469155/)

## 14. Other circulatory support and emerging therapy (기타)

79. **Teerlink JR, et al.** Cardiac myosin activation with omecamtiv mecarbil in systolic heart failure (GALACTIC-HF). *N Engl J Med.* 2021;384(2):105-16. [PubMed 33185990](https://pubmed.ncbi.nlm.nih.gov/33185990/)
80. **Kapur NK, et al.** Mechanical circulatory support devices for acute right ventricular failure. *Circulation.* 2017;136(3):314-326. [PubMed 28716832](https://pubmed.ncbi.nlm.nih.gov/28716832/)

---
*80 references, every PMID verified against PubMed on 2026-12-13.*
