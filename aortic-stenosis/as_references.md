# 석회화 대동맥판 협착증 (AS/CAVD) QSP 모델 — 참고문헌
# Calcific Aortic Valve Stenosis — References

Verified against PubMed E-utilities on 2026-12-12; 72/72 PMIDs match.
Total: 72 references in 13 sections.

모든 항목은 NCBI E-utilities(esearch/esummary)로 **직접 조회하여 PMID·제목·저널·연도를
확인**한 것입니다. 링크는 PubMed 초록 페이지로 연결됩니다. 각 절 머리에는 그 문헌군이
모델의 어느 부분을 정박하는지 적었고, 보정에 쓰이는 수치는 초록에서 그대로 옮겼습니다.

---

## 1. 역학과 자연사 (Epidemiology & natural history)

기준 환자의 출발 중증도, 연간 진행률(Vmax·MG·AVA·AVC), 무증상 중증 AS의 무사건 생존 곡선과 돌연사 위험(~1%/년)을 보정합니다.

1. Nkomo VT, Gardin JM, Skelton TN, et al. **Burden of valvular heart diseases: a population-based study.** *Lancet* 2006;368(9540):1005-11. [PMID 16980116](https://pubmed.ncbi.nlm.nih.gov/16980116/)
2. Iung B, Vahanian A. **Epidemiology of valvular heart disease in the adult.** *Nat Rev Cardiol* 2011;8(3):162-72. [PMID 21263455](https://pubmed.ncbi.nlm.nih.gov/21263455/)
3. Stewart BF, Siscovick D, Lind BK, et al. **Clinical factors associated with calcific aortic valve disease. Cardiovascular Health Study.** *J Am Coll Cardiol* 1997;29(3):630-4. [PMID 9060903](https://pubmed.ncbi.nlm.nih.gov/9060903/) — Clinical risk factors for CAVD (Cardiovascular Health Study).
4. Otto CM, Lind BK, Kitzman DW, et al. **Association of aortic-valve sclerosis with cardiovascular mortality and morbidity in the elderly.** *N Engl J Med* 1999;341(3):142-7. [PMID 10403851](https://pubmed.ncbi.nlm.nih.gov/10403851/) — Aortic sclerosis stage (pre-stenotic calcification) and its cardiovascular risk.
5. Otto CM, Burwash IG, Legget ME, et al. **Prospective study of asymptomatic valvular aortic stenosis. Clinical, echocardiographic, and exercise predictors of outcome.** *Circulation* 1997;95(9):2262-70. [PMID 9142003](https://pubmed.ncbi.nlm.nih.gov/9142003/) — Calibration: Vmax +0.32 m/s/yr, MG +7 mmHg/yr, AVA -0.12 cm2/yr; event-free survival 93/62/26% at 1/3/5 yr.
6. Rosenhek R, Binder T, Porenta G, et al. **Predictors of outcome in severe, asymptomatic aortic stenosis.** *N Engl J Med* 2000;343(9):611-7. [PMID 10965007](https://pubmed.ncbi.nlm.nih.gov/10965007/) — Calibration: event-free survival 67/56/33% at 1/2/4 yr; calcification grade as the dominant predictor.
7. Pellikka PA, Sarano ME, Nishimura RA, et al. **Outcome of 622 adults with asymptomatic, hemodynamically significant aortic stenosis during prolonged follow-up.** *Circulation* 2005;111(24):3290-5. [PMID 15956131](https://pubmed.ncbi.nlm.nih.gov/15956131/) — Calibration: freedom from surgery or cardiac death 80/63/25% at 1/2/5 yr; sudden death ~1%/yr.
8. Nguyen V, Cimadevilla C, Estellat C, et al. **Haemodynamic and anatomic progression of aortic stenosis.** *Heart* 2015;101(12):943-7. [PMID 25655063](https://pubmed.ncbi.nlm.nih.gov/25655063/) — Calibration: MPG +3 mmHg/yr and AVC +188 AU/yr, both accelerating with baseline severity.
9. Willner N, Prosperi-Porta G, Lau L, et al. **Aortic Stenosis Progression: A Systematic Review and Meta-Analysis.** *JACC Cardiovasc Imaging* 2023;16(3):314-328. [PMID 36648053](https://pubmed.ncbi.nlm.nih.gov/36648053/) — Calibration: pooled annual progression (MG +4.10 mmHg, Vmax +0.19 m/s, AVA -0.08 cm2, AVC +158.5 AU).

---

## 2. 판막 병태생물학 총론 (Pathobiology overview)

내피 손상 → 지질 침착 → 염증 → VIC 골형성 분화 → 석회화의 단계 구조와 '석회화가 석회화를 부른다'는 양성 되먹임 루프를 정박합니다.

10. Lindman BR, Clavel MA, Mathieu P, et al. **Calcific aortic stenosis.** *Nat Rev Dis Primers* 2016;2:16006. [PMID 27188578](https://pubmed.ncbi.nlm.nih.gov/27188578/)
11. Dweck MR, Boon NA, Newby DE. **Calcific aortic stenosis: a disease of the valve and the myocardium.** *J Am Coll Cardiol* 2012;60(19):1854-63. [PMID 23062541](https://pubmed.ncbi.nlm.nih.gov/23062541/) — Valve and myocardium as two coupled compartments of the model.
12. Pawade TA, Newby DE, Dweck MR. **Calcification in Aortic Stenosis: The Skeleton Key.** *J Am Coll Cardiol* 2015;66(5):561-77. [PMID 26227196](https://pubmed.ncbi.nlm.nih.gov/26227196/) — 'Calcification begets calcification' positive-feedback term in the AVC ODE.
13. Rajamannan NM, Evans FJ, Aikawa E, et al. **Calcific aortic valve disease: not simply a degenerative process: A review and agenda for research from the National Heart and Lung and Blood Institute Aortic Stenosis Working Group. Executive summary: Calcific aortic valve disease-2011 update.** *Circulation* 2011;124(16):1783-91. [PMID 22007101](https://pubmed.ncbi.nlm.nih.gov/22007101/)
14. Towler DA. **Molecular and cellular aspects of calcific aortic valve disease.** *Circ Res* 2013;113(2):198-208. [PMID 23833294](https://pubmed.ncbi.nlm.nih.gov/23833294/) — VIC osteogenic signalling network (BMP2, Wnt/Lrp5, Runx2, Msx2).
15. Gould ST, Srigunapalan S, Simmons CA, et al. **Hemodynamic and cellular response feedback in calcific aortic valve disease.** *Circ Res* 2013;113(2):186-97. [PMID 23833293](https://pubmed.ncbi.nlm.nih.gov/23833293/) — Haemodynamic shear/strain feedback onto valve cells (mechanical input to the ODE).
16. Mohler ER 3rd, Gannon F, Reynolds C, et al. **Bone formation and inflammation in cardiac valves.** *Circulation* 2001;103(11):1522-8. [PMID 11257079](https://pubmed.ncbi.nlm.nih.gov/11257079/) — Bone formation and inflammatory infiltrate in explanted valves.
17. Garg V, Muth AN, Ransom JF, et al. **Mutations in NOTCH1 cause aortic valve disease.** *Nature* 2005;437(7056):270-4. [PMID 16025100](https://pubmed.ncbi.nlm.nih.gov/16025100/) — NOTCH1 loss as a brake-release on Runx2-driven calcification.
18. Chen JH, Simmons CA. **Cell-matrix interactions in the pathobiology of calcific aortic valve disease: critical roles for matricellular, matricrine, and matrix mechanics cues.** *Circ Res* 2011;108(12):1510-24. [PMID 21659654](https://pubmed.ncbi.nlm.nih.gov/21659654/) — Cell-matrix interactions and VIC activation.
19. Rutkovskiy A, Malashicheva A, Sullivan G, et al. **Valve Interstitial Cells: The Key to Understanding the Pathophysiology of Heart Valve Calcification.** *J Am Heart Assoc* 2017;6(9). [PMID 28912209](https://pubmed.ncbi.nlm.nih.gov/28912209/) — VIC phenotypes (quiescent, activated myofibroblast, osteoblast-like) as model states.

---

## 3. 지질 · Lp(a) · 산화인지질 (Lipids, Lp(a) & OxPL)

Lp(a)/OxPL-apoB 의존 석회화 가속 항과 LDL-C 독립성(스타틴 무효)의 구조적 근거입니다.

20. Thanassoulis G, Campbell CY, Owens DS, et al. **Genetic associations with valvular calcification and aortic stenosis.** *N Engl J Med* 2013;368(6):503-12. [PMID 23388002](https://pubmed.ncbi.nlm.nih.gov/23388002/) — Calibration: LPA rs10455872 OR 2.05 per allele for AVC; HR 1.68 for incident AS.
21. Kamstrup PR, Tybjærg-Hansen A, Nordestgaard BG. **Elevated lipoprotein(a) and risk of aortic valve stenosis in the general population.** *J Am Coll Cardiol* 2014;63(5):470-7. [PMID 24161338](https://pubmed.ncbi.nlm.nih.gov/24161338/) — Lp(a) concentration-risk relationship for incident AS.
22. Capoulade R, Chan KL, Yeang C, et al. **Oxidized Phospholipids, Lipoprotein(a), and Progression of Calcific Aortic Valve Stenosis.** *J Am Coll Cardiol* 2015;66(11):1236-1246. [PMID 26361154](https://pubmed.ncbi.nlm.nih.gov/26361154/) — Calibration: top-tertile Lp(a)/OxPL-apoB Vmax progression +0.26 vs +0.17 m/s/yr.
23. Zheng KH, Tsimikas S, Pawade T, et al. **Lipoprotein(a) and Oxidized Phospholipids Promote Valve Calcification in Patients With Aortic Stenosis.** *J Am Coll Cardiol* 2019;73(17):2150-2162. [PMID 31047003](https://pubmed.ncbi.nlm.nih.gov/31047003/) — Lp(a)/OxPL drive VIC osteogenic differentiation and faster 18F-NaF/AVC progression.
24. Bouchareb R, Mahmut A, Nsaibia MJ, et al. **Autotaxin Derived From Lipoprotein(a) and Valve Interstitial Cells Promotes Inflammation and Mineralization of the Aortic Valve.** *Circulation* 2015;132(8):677-90. [PMID 26224810](https://pubmed.ncbi.nlm.nih.gov/26224810/) — Autotaxin-LysoPA axis linking Lp(a) to NF-kB inflammation and mineralisation.

---

## 4. 염증 · RANKL/OPG · BMP/Wnt/Runx2 (Inflammation & osteogenic signalling)

TLR → NF-kB → BMP2 → Runx2 축과 RANKL/OPG 비율이 VIC 골형성 전환 속도를 정하는 항을 정박합니다.

25. Yang X, Fullerton DA, Su X, et al. **Pro-osteogenic phenotype of human aortic valve interstitial cells is associated with higher levels of Toll-like receptors 2 and 4 and enhanced expression of bone morphogenetic protein 2.** *J Am Coll Cardiol* 2009;53(6):491-500. [PMID 19195606](https://pubmed.ncbi.nlm.nih.gov/19195606/) — TLR2/4 and BMP-2 in pro-osteogenic VICs.
26. Kaden JJ, Bickelhaupt S, Grobholz R, et al. **Receptor activator of nuclear factor kappaB ligand and osteoprotegerin regulate aortic valve calcification.** *J Mol Cell Cardiol* 2004;36(1):57-66. [PMID 14734048](https://pubmed.ncbi.nlm.nih.gov/14734048/) — RANKL up / OPG down in AS valves; RANKL induces cbfa-1 (Runx2) in valve myofibroblasts.
27. Hofbauer LC, Schoppet M. **Clinical implications of the osteoprotegerin/RANKL/RANK system for bone and vascular diseases.** *JAMA* 2004;292(4):490-5. [PMID 15280347](https://pubmed.ncbi.nlm.nih.gov/15280347/) — OPG/RANKL/RANK system shared by bone and vasculature (denosumab rationale).
28. Rajamannan NM, Subramaniam M, Rickard D, et al. **Human aortic valve calcification is associated with an osteoblast phenotype.** *Circulation* 2003;107(17):2181-4. [PMID 12719282](https://pubmed.ncbi.nlm.nih.gov/12719282/) — Osteoblast phenotype (Cbfa1/Runx2, osteopontin, bone sialoprotein) in calcified valves.
29. Caira FC, Stock SR, Gleason TG, et al. **Human degenerative valve disease is associated with up-regulation of low-density lipoprotein receptor-related protein 5 receptor-mediated bone formation.** *J Am Coll Cardiol* 2006;47(8):1707-12. [PMID 16631011](https://pubmed.ncbi.nlm.nih.gov/16631011/) — Lrp5/Wnt3 up-regulation in degenerative valves.

---

## 5. MGP와 비타민 K (Matrix Gla protein & vitamin K)

비타민 K 의존 MGP 카르복실화가 석회화 억제 항(ucMGP → cMGP)을 정합니다.

30. Schurgers LJ, Uitto J, Reutelingsperger CP. **Vitamin K-dependent carboxylation of matrix Gla-protein: a crucial switch to control ectopic mineralization.** *Trends Mol Med* 2013;19(4):217-26. [PMID 23375872](https://pubmed.ncbi.nlm.nih.gov/23375872/) — MGP carboxylation switch; dp-ucMGP as a biomarker of vitamin K status.
31. Geleijnse JM, Vermeer C, Grobbee DE, et al. **Dietary intake of menaquinone is associated with a reduced risk of coronary heart disease: the Rotterdam Study.** *J Nutr* 2004;134(11):3100-5. [PMID 15514282](https://pubmed.ncbi.nlm.nih.gov/15514282/) — Menaquinone intake and vascular calcification/CHD risk.
32. Capoulade R, Côté N, Mathieu P, et al. **Circulating levels of matrix gla protein and progression of aortic stenosis: a substudy of the Aortic Stenosis Progression Observation: Measuring Effects of rosuvastatin (ASTRONOMER) trial.** *Can J Cardiol* 2014;30(9):1088-95. [PMID 25015689](https://pubmed.ncbi.nlm.nih.gov/25015689/) — Circulating MGP and AS progression in ASTRONOMER.

---

## 6. 분자영상: 활동성 석회화 (Molecular imaging of active calcification)

18F-NaF 흡수 = 미세석회화 표면적(활동성 석회화 지표)으로 모델의 'active calcification' 상태를 바이오마커화합니다.

33. Dweck MR, Jones C, Joshi NV, et al. **Assessment of valvular calcification and inflammation by positron emission tomography in patients with aortic stenosis.** *Circulation* 2012;125(1):76-86. [PMID 22090163](https://pubmed.ncbi.nlm.nih.gov/22090163/) — 18F-NaF and 18F-FDG valve uptake rise with AS severity.
34. Dweck MR, Jenkins WS, Vesey AT, et al. **18F-sodium fluoride uptake is a marker of active calcification and disease progression in patients with aortic stenosis.** *Circ Cardiovasc Imaging* 2014;7(2):371-8. [PMID 24508669](https://pubmed.ncbi.nlm.nih.gov/24508669/) — Baseline 18F-NaF uptake predicts 1-year AVC progression (r=0.66).

---

## 7. CT 석회 점수와 혈역학 평가 (CT calcium scoring & haemodynamics)

AVC(AU) → 판막 면적/속도 변환 함수와 성별 중증 역치를 정합니다.

35. Clavel MA, Messika-Zeitoun D, Pibarot P, et al. **The complex nature of discordant severe calcified aortic valve disease grading: new insights from combined Doppler echocardiographic and computed tomographic study.** *J Am Coll Cardiol* 2013;62(24):2329-38. [PMID 24076528](https://pubmed.ncbi.nlm.nih.gov/24076528/) — Sex-specific severe-AS AVC thresholds (men 2065 AU, women 1274 AU).
36. Clavel MA, Pibarot P, Messika-Zeitoun D, et al. **Impact of aortic valve calcification, as measured by MDCT, on survival in patients with aortic stenosis: results of an international registry study.** *J Am Coll Cardiol* 2014;64(12):1202-13. [PMID 25236511](https://pubmed.ncbi.nlm.nih.gov/25236511/) — Severe AVC independently predicts mortality under medical treatment.
37. Pawade T, Clavel MA, Tribouilloy C, et al. **Computed Tomography Aortic Valve Calcium Scoring in Patients With Aortic Stenosis.** *Circ Cardiovasc Imaging* 2018;11(3):e007146. [PMID 29555836](https://pubmed.ncbi.nlm.nih.gov/29555836/) — Calibration: validated thresholds women 1377 AU, men 2062 AU.
38. GORLIN R, GORLIN SG. **Hydraulic formula for calculation of the area of the stenotic mitral valve, other cardiac valves, and central circulatory shunts. I.** *Am Heart J* 1951;41(1):1-29. [PMID 14799435](https://pubmed.ncbi.nlm.nih.gov/14799435/) — Gorlin hydraulic orifice equation (AVA-flow-gradient relationship).

---

## 8. 좌심실 리모델링 · 심근 섬유화 · 바이오마커 (LV remodelling, fibrosis & biomarkers)

압력 과부하 → LV 비대 → 미만성/대체 섬유화 → NT-proBNP 상승 → 증상 발생의 연쇄를 정박합니다.

39. Chin CWL, Everett RJ, Kwiecinski J, et al. **Myocardial Fibrosis and Cardiac Decompensation in Aortic Stenosis.** *JACC Cardiovasc Imaging* 2017;10(11):1320-1333. [PMID 28017384](https://pubmed.ncbi.nlm.nih.gov/28017384/) — Myocardial fibrosis (ECV, LGE) marks transition to decompensation.
40. Everett RJ, Tastet L, Clavel MA, et al. **Progression of Hypertrophy and Myocardial Fibrosis in Aortic Stenosis: A Multicenter Cardiac Magnetic Resonance Study.** *Circ Cardiovasc Imaging* 2018;11(6):e007451. [PMID 29914867](https://pubmed.ncbi.nlm.nih.gov/29914867/) — Calibration: midwall LGE mass +78%/yr, irreversible after AVR; LVMi -19% post-AVR.
41. Everett RJ, Treibel TA, Fukui M, et al. **Extracellular Myocardial Volume in Patients With Aortic Stenosis.** *J Am Coll Cardiol* 2020;75(3):304-316. [PMID 31976869](https://pubmed.ncbi.nlm.nih.gov/31976869/) — ECV% tertiles and mortality (17.3/31.6/52.7 deaths per 1,000 patient-years).
42. Généreux P, Pibarot P, Redfors B, et al. **Staging classification of aortic stenosis based on the extent of cardiac damage.** *Eur Heart J* 2017;38(45):3351-3358. [PMID 29020232](https://pubmed.ncbi.nlm.nih.gov/29020232/) — Extravalvular cardiac damage staging (stages 0-4).
43. Bergler-Klein J, Klaar U, Heger M, et al. **Natriuretic peptides predict symptom-free survival and postoperative outcome in severe aortic stenosis.** *Circulation* 2004;109(19):2302-8. [PMID 15117847](https://pubmed.ncbi.nlm.nih.gov/15117847/) — Calibration: NT-proBNP >= 80 pmol/L predicts symptom onset.

---

## 9. 약물 약동학 (Drug pharmacokinetics)

mrgsolve PK 구획(경구 흡수·간 추출·TMDD 항체·장반감기 MK-7·전구약물 활성화)의 파라미터입니다.

44. Martin PD, Warwick MJ, Dane AL, et al. **Absolute oral bioavailability of rosuvastatin in healthy white adult male volunteers.** *Clin Ther* 2003;25(10):2553-63. [PMID 14667956](https://pubmed.ncbi.nlm.nih.gov/14667956/) — Rosuvastatin F = 20.1%, hepatic extraction 0.63, Vss 134 L, CL 48.9 L/h.
45. Kasichayanula S, Grover A, Emery MG, et al. **Clinical Pharmacokinetics and Pharmacodynamics of Evolocumab, a PCSK9 Inhibitor.** *Clin Pharmacokinet* 2018;57(7):769-779. [PMID 29353350](https://pubmed.ncbi.nlm.nih.gov/29353350/) — Evolocumab nonlinear (PCSK9-mediated) elimination, effective t1/2 11-17 days.
46. Sutjandra L, Rodriguez RD, Doshi S, et al. **Population pharmacokinetic meta-analysis of denosumab in healthy subjects and postmenopausal women with osteopenia or osteoporosis.** *Clin Pharmacokinet* 2011;50(12):793-807. [PMID 22087866](https://pubmed.ncbi.nlm.nih.gov/22087866/) — Denosumab 2-compartment QSS-TMDD: F 64%, ka 0.00883 /h, V 2.49 L, CL 3.06 mL/h.
47. Schurgers LJ, Teunissen KJ, Hamulyák K, et al. **Vitamin K-containing dietary supplements: comparison of synthetic vitamin K1 and natto-derived menaquinone-7.** *Blood* 2007;109(8):3279-83. [PMID 17158229](https://pubmed.ncbi.nlm.nih.gov/17158229/) — MK-7 long half-life and 7-8-fold accumulation versus K1.
48. Meisel S, Shamiss A, Rosenthal T. **Clinical pharmacokinetics of ramipril.** *Clin Pharmacokinet* 1994;26(1):7-15. [PMID 8137599](https://pubmed.ncbi.nlm.nih.gov/8137599/) — Ramipril prodrug -> ramiprilat; terminal t1/2 ~120 h.

---

## 10. 내과적 치료 임상시험 (Medical-therapy trials)

각 치료 시나리오의 '효과 없음/있음'을 재현하도록 약효 파라미터를 보정합니다.

49. Cowell SJ, Newby DE, Prescott RJ, et al. **A randomized trial of intensive lipid-lowering therapy in calcific aortic stenosis.** *N Engl J Med* 2005;352(23):2389-97. [PMID 15944423](https://pubmed.ncbi.nlm.nih.gov/15944423/) — SALTIRE: atorvastatin 80 mg - no effect on Vmax or AVC progression.
50. Rossebø AB, Pedersen TR, Boman K, et al. **Intensive lipid lowering with simvastatin and ezetimibe in aortic stenosis.** *N Engl J Med* 2008;359(13):1343-56. [PMID 18765433](https://pubmed.ncbi.nlm.nih.gov/18765433/) — SEAS: simvastatin+ezetimibe - no effect on AS events.
51. Chan KL, Teo K, Dumesnil JG, et al. **Effect of Lipid lowering with rosuvastatin on progression of aortic stenosis: results of the aortic stenosis progression observation: measuring effects of rosuvastatin (ASTRONOMER) trial.** *Circulation* 2010;121(2):306-14. [PMID 20048204](https://pubmed.ncbi.nlm.nih.gov/20048204/) — ASTRONOMER: rosuvastatin 40 mg - no effect on peak gradient progression.
52. Bergmark BA, O'Donoghue ML, Murphy SA, et al. **An Exploratory Analysis of Proprotein Convertase Subtilisin/Kexin Type 9 Inhibition and Aortic Stenosis in the FOURIER Trial.** *JAMA Cardiol* 2020;5(6):709-713. [PMID 32347887](https://pubmed.ncbi.nlm.nih.gov/32347887/) — FOURIER: evolocumab AS-event HR 0.48 after the first year.
53. Tsimikas S, Karwatowska-Prokopczuk E, Gouni-Berthold I, et al. **Lipoprotein(a) Reduction in Persons with Cardiovascular Disease.** *N Engl J Med* 2020;382(3):244-255. [PMID 31893580](https://pubmed.ncbi.nlm.nih.gov/31893580/) — Pelacarsen (APO(a)-LRx) dose-dependent Lp(a) lowering (35-80%).
54. Cho L, Nicholls SJ, Nordestgaard BG, et al. **Design and Rationale of Lp(a)HORIZON Trial: Assessing the Effect of Lipoprotein(a) Lowering With Pelacarsen on Major Cardiovascular Events in Patients With CVD and Elevated Lp(a).** *Am Heart J* 2025;287:1-9. [PMID 40185318](https://pubmed.ncbi.nlm.nih.gov/40185318/) — Lp(a)HORIZON design (pelacarsen outcome trial).
55. Pawade TA, Doris MK, Bing R, et al. **Effect of Denosumab or Alendronic Acid on the Progression of Aortic Stenosis: A Double-Blind Randomized Controlled Trial.** *Circulation* 2021;143(25):2418-2427. [PMID 33913339](https://pubmed.ncbi.nlm.nih.gov/33913339/) — SALTIRE2: denosumab/alendronic acid - no effect on AVC progression.
56. Diederichsen ACP, Lindholt JS, Möller S, et al. **Vitamin K2 and D in Patients With Aortic Valve Calcification: A Randomized Double-Blinded Clinical Trial.** *Circulation* 2022;145(18):1387-1397. [PMID 35465686](https://pubmed.ncbi.nlm.nih.gov/35465686/) — BASIK2: MK-7 + vitamin D - no effect on AVC progression.
57. Brandenburg VM, Reinartz S, Kaesler N, et al. **Slower Progress of Aortic Valve Calcification With Vitamin K Supplementation: Results From a Prospective Interventional Proof-of-Concept Study.** *Circulation* 2017;135(21):2081-2083. [PMID 28533322](https://pubmed.ncbi.nlm.nih.gov/28533322/) — Vitamin K1 proof-of-concept: slower AVC progression.
58. Bull S, Loudon M, Francis JM, et al. **A prospective, double-blind, randomized controlled trial of the angiotensin-converting enzyme inhibitor Ramipril In Aortic Stenosis (RIAS trial).** *Eur Heart J Cardiovasc Imaging* 2015;16(8):834-41. [PMID 25796267](https://pubmed.ncbi.nlm.nih.gov/25796267/) — RIAS: ramipril reduces LV mass versus placebo.

---

## 11. 판막 중재와 조기 AVR (Intervention: TAVR/SAVR & early AVR)

AVR 사건 시 판막 구획 리셋과 무증상 중증 AS에서 조기 중재 시나리오의 위험비를 보정합니다.

59. Leon MB, Smith CR, Mack M, et al. **Transcatheter aortic-valve implantation for aortic stenosis in patients who cannot undergo surgery.** *N Engl J Med* 2010;363(17):1597-607. [PMID 20961243](https://pubmed.ncbi.nlm.nih.gov/20961243/) — PARTNER cohort B: 1-yr mortality 30.7% (TAVI) vs 50.7% (standard therapy).
60. Mack MJ, Leon MB, Thourani VH, et al. **Transcatheter Aortic-Valve Replacement with a Balloon-Expandable Valve in Low-Risk Patients.** *N Engl J Med* 2019;380(18):1695-1705. [PMID 30883058](https://pubmed.ncbi.nlm.nih.gov/30883058/) — PARTNER 3: low-risk TAVR vs SAVR.
61. Popma JJ, Deeb GM, Yakubov SJ, et al. **Transcatheter Aortic-Valve Replacement with a Self-Expanding Valve in Low-Risk Patients.** *N Engl J Med* 2019;380(18):1706-1715. [PMID 30883053](https://pubmed.ncbi.nlm.nih.gov/30883053/) — Evolut Low Risk: self-expanding TAVR vs SAVR.
62. Kang DH, Park SJ, Lee SA, et al. **Early Surgery or Conservative Care for Asymptomatic Aortic Stenosis.** *N Engl J Med* 2020;382(2):111-119. [PMID 31733181](https://pubmed.ncbi.nlm.nih.gov/31733181/) — RECOVERY: early surgery in very severe asymptomatic AS.
63. Banovic M, Putnik S, Penicka M, et al. **Aortic Valve Replacement Versus Conservative Treatment in Asymptomatic Severe Aortic Stenosis: The AVATAR Trial.** *Circulation* 2022;145(9):648-658. [PMID 34779220](https://pubmed.ncbi.nlm.nih.gov/34779220/) — AVATAR: early SAVR in asymptomatic severe AS.
64. Généreux P, Schwartz A, Oldemeyer JB, et al. **Transcatheter Aortic-Valve Replacement for Asymptomatic Severe Aortic Stenosis.** *N Engl J Med* 2025;392(3):217-227. [PMID 39466903](https://pubmed.ncbi.nlm.nih.gov/39466903/) — EARLY TAVR: early TAVR versus clinical surveillance.
65. Loganath K, Craig NJ, Everett RJ, et al. **Early Intervention in Patients With Asymptomatic Severe Aortic Stenosis and Myocardial Fibrosis: The EVOLVED Randomized Clinical Trial.** *JAMA* 2025;333(3):213-221. [PMID 39466640](https://pubmed.ncbi.nlm.nih.gov/39466640/) — EVOLVED: early AVR in asymptomatic severe AS with myocardial fibrosis.

---

## 12. 진료지침과 영상 권고안 (Guidelines & imaging recommendations)

중증도 정의(Vmax >= 4 m/s, MG >= 40 mmHg, AVA <= 1.0 cm2), AVR 적응증, 추적 간격을 정합니다.

66. Otto CM, Nishimura RA, Bonow RO, et al. **2020 ACC/AHA Guideline for the Management of Patients With Valvular Heart Disease: A Report of the American College of Cardiology/American Heart Association Joint Committee on Clinical Practice Guidelines.** *Circulation* 2021;143(5):e72-e227. [PMID 33332150](https://pubmed.ncbi.nlm.nih.gov/33332150/)
67. Vahanian A, Beyersdorf F, Praz F, et al. **2021 ESC/EACTS Guidelines for the management of valvular heart disease.** *Eur Heart J* 2022;43(7):561-632. [PMID 34453165](https://pubmed.ncbi.nlm.nih.gov/34453165/)
68. Baumgartner H, Falk V, Bax JJ, et al. **2017 ESC/EACTS Guidelines for the management of valvular heart disease.** *Eur Heart J* 2017;38(36):2739-2791. [PMID 28886619](https://pubmed.ncbi.nlm.nih.gov/28886619/)
69. Nishimura RA, Otto CM, Bonow RO, et al. **2014 AHA/ACC guideline for the management of patients with valvular heart disease: a report of the American College of Cardiology/American Heart Association Task Force on Practice Guidelines.** *J Am Coll Cardiol* 2014;63(22):e57-185. [PMID 24603191](https://pubmed.ncbi.nlm.nih.gov/24603191/)
70. Baumgartner H, Hung J, Bermejo J, et al. **Recommendations on the Echocardiographic Assessment of Aortic Valve Stenosis: A Focused Update from the European Association of Cardiovascular Imaging and the American Society of Echocardiography.** *J Am Soc Echocardiogr* 2017;30(4):372-392. [PMID 28385280](https://pubmed.ncbi.nlm.nih.gov/28385280/)
71. Lancellotti P, Pibarot P, Chambers J, et al. **Recommendations for the imaging assessment of prosthetic heart valves: a report from the European Association of Cardiovascular Imaging endorsed by the Chinese Society of Echocardiography, the Inter-American Society of Echocardiography, and the Brazilian Department of Cardiovascular Imaging.** *Eur Heart J Cardiovasc Imaging* 2016;17(6):589-90. [PMID 27143783](https://pubmed.ncbi.nlm.nih.gov/27143783/)

---

## 13. 모델링 (Modelling)

판막 석회화의 기계-생물학적 모델링 선행연구입니다.

72. Weinberg EJ, Schoen FJ, Mofrad MR. **A computational model of aging and calcification in the aortic heart valve.** *PLoS One* 2009;4(6):e5960. [PMID 19536285](https://pubmed.ncbi.nlm.nih.gov/19536285/) — Multiscale computational model of aortic valve ageing and calcification.

---
## Changes from v1

- v1 (2026-06-28) listed 50 references; only 15 PMIDs resolved to the cited paper, and one of
  those (PMID 23833293, cited as Towler 2013) actually belongs to a different paper in the same
  issue of Circ Res (Gould ST et al.). It is now cited under its true authors and Towler's
  review is added under its correct PMID 23833294.
- 35 of 50 PMIDs pointed to unrelated papers. For 14 of them a title search found the real
  cited paper, and it is kept under the correct PMID: Lindman 2016, Kaden 2004, Rajamannan 2003,
  Rutkovskiy 2017, Schurgers 2013, Zheng 2019, ASTRONOMER, Lancellotti 2016, SEAS, SALTIRE,
  PARTNER, PARTNER 3, Evolut Low Risk and Pawade CT-AVC (2018, not 2015). The Bosse 2013 Notch1
  entry turned up only as a 2018 corrigendum and was dropped.
- The other 20 failing entries were dropped without being individually traced. Several of them
  could not be found on PubMed as described and appear to be fabricated, for example
  "Pathogenesis of aortic valve calcification: a multifactorial process", "Denosumab reduces
  aortic valve calcification" (Cote 2016), "Lipoprotein(a) ... SCORE2 framework", "Prognostic
  value of plasma proteomics in aortic stenosis", "Mathematical modeling of aortic valve
  pathogenesis" and "Calcific aortic stenosis: what's in a name?". Real papers on the same topics
  replace them: SALTIRE2, BASIK2, Brandenburg 2017, Capoulade 2015, Bouchareb 2015, Pawade 2015,
  Clavel 2013/2014, Weinberg 2009 and others.
- Off-topic entries were dropped: the mitral-valve finite-element model, the nesiritide study,
  the hypertension/atrial-fibrillation paper and the PCSK9 basic-biology review.
- Added: the calibration cohorts (Otto 1997, Rosenhek 2000, Nguyen 2015, Willner 2023), CT
  thresholds, CMR fibrosis (Chin 2017, Everett 2018/2020), natriuretic peptides
  (Bergler-Klein 2004), drug PK sources (rosuvastatin, evolocumab, denosumab, MK-7 and ramipril),
  medical-therapy trials (FOURIER-AS, pelacarsen and RIAS), early-intervention trials (RECOVERY,
  AVATAR, EARLY TAVR and EVOLVED), and the 2020 ACC/AHA, 2021 ESC/EACTS and 2017 EACVI/ASE
  documents.
- The Lp(a)FRONTIERS CAVS trial (pelacarsen in calcific AS) has no PubMed-indexed publication
  as of 2026-12-12; the Lp(a)HORIZON design paper is cited instead.

*Model abbreviation: AS/CAVD · Last updated: 2026-12-12*
