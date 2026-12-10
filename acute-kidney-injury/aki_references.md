# Acute Kidney Injury (AKI) QSP model — references

All PMIDs below were retrieved from PubMed E-utilities on 2026-12-10 and every citation string was generated from the PubMed record, then checked with
`python3 scripts/validate_refs.py acute-kidney-injury/aki_references.md`.
The note after a reference says which model structure, parameter or calibration target it supports (`aki_mrgsolve_model.R`, `aki_calibration.csv`).

## A. Epidemiology, burden and general reviews

1. Hoste EAJ, Kellum JA, Selby NM, et al. Global epidemiology and outcomes of acute kidney injury. *Nat Rev Nephrol*. 2018;14:607-625. [PMID 30135570](https://pubmed.ncbi.nlm.nih.gov/30135570/) — incidence and outcome of AKI; scope of the model
2. Hoste EA, Bagshaw SM, Bellomo R, et al. Epidemiology of acute kidney injury in critically ill patients: the multinational AKI-EPI study. *Intensive Care Med*. 2015;41:1411-23. [PMID 26162677](https://pubmed.ncbi.nlm.nih.gov/26162677/) — AKI in >50 % of ICU admissions; stage distribution
3. Susantitaphong P, Cruz DN, Cerda J, et al. World incidence of AKI: a meta-analysis. *Clin J Am Soc Nephrol*. 2013;8:1482-93. [PMID 23744003](https://pubmed.ncbi.nlm.nih.gov/23744003/) — pooled incidence in hospitalised adults
4. Chertow GM, Burdick E, Honour M, et al. Acute kidney injury, mortality, length of stay, and costs in hospitalized patients. *J Am Soc Nephrol*. 2005;16:3365-70. [PMID 16177006](https://pubmed.ncbi.nlm.nih.gov/16177006/) — a creatinine rise of 0.3 mg/dL already raises mortality (staging rationale)
5. Mehta RL, Cerdá J, Burdmann EA, et al. International Society of Nephrology's 0by25 initiative for acute kidney injury (zero preventable deaths by 2025): a human rights case for nephrology. *Lancet*. 2015;385:2616-43. [PMID 25777661](https://pubmed.ncbi.nlm.nih.gov/25777661/) — global burden
6. Lameire NH, Bagga A, Cruz D, et al. Acute kidney injury: an increasing global concern. *Lancet*. 2013;382:170-9. [PMID 23727171](https://pubmed.ncbi.nlm.nih.gov/23727171/) — aetiology by setting
7. Bellomo R, Kellum JA, Ronco C. Acute kidney injury. *Lancet*. 2012;380:756-66. [PMID 22617274](https://pubmed.ncbi.nlm.nih.gov/22617274/) — clinical review used for the model's subtype structure
8. Kellum JA, Romagnani P, Ashuntantang G, et al. Acute kidney injury. *Nat Rev Dis Primers*. 2021;7:52. [PMID 34267223](https://pubmed.ncbi.nlm.nih.gov/34267223/) — current synthesis of mechanism, diagnosis and management

## B. Definition and staging

9. Kidney Disease: Improving Global Outcomes (KDIGO) Acute Kidney Injury Work Group. Section 2: AKI Definition. *Kidney Int Suppl (2011)*. 2012;2:19-36. [PMID 25018918](https://pubmed.ncbi.nlm.nih.gov/25018918/) — KDIGO creatinine and urine-output thresholds coded in `$TABLE` (STAGE) and `kdigo_stage()`
10. Mehta RL, Kellum JA, Shah SV, et al. Acute Kidney Injury Network: report of an initiative to improve outcomes in acute kidney injury. *Crit Care*. 2007;11:R31. [PMID 17331245](https://pubmed.ncbi.nlm.nih.gov/17331245/) — AKIN criteria
11. Bellomo R, Ronco C, Kellum JA, et al. Acute renal failure - definition, outcome measures, animal models, fluid therapy and information technology needs: the Second International Consensus Conference of the Acute Dialysis Quality Initiative (ADQI) Group. *Crit Care*. 2004;8:R204-12. [PMID 15312219](https://pubmed.ncbi.nlm.nih.gov/15312219/) — RIFLE criteria
12. Kellum JA, Sileanu FE, Murugan R, et al. Classifying AKI by Urine Output versus Serum Creatinine Level. *J Am Soc Nephrol*. 2015;26:2231-8. [PMID 25568178](https://pubmed.ncbi.nlm.nih.gov/25568178/) — calibration of the urine-output criterion (`uo_window()`, <0.5 and <0.3 mL/kg/h)
13. Chawla LS, Bellomo R, Bihorac A, et al. Acute kidney disease and renal recovery: consensus report of the Acute Disease Quality Initiative (ADQI) 16 Workgroup. *Nat Rev Nephrol*. 2017;13:241-257. [PMID 28239173](https://pubmed.ncbi.nlm.nih.gov/28239173/) — definitions of recovery and acute kidney disease used for the 7- and 90-day endpoints

## C. Ischaemia-reperfusion pathophysiology

14. Bonventre JV, Yang L. Cellular pathophysiology of ischemic acute kidney injury. *J Clin Invest*. 2011;121:4210-21. [PMID 22045571](https://pubmed.ncbi.nlm.nih.gov/22045571/) — ATP depletion, cytoskeletal injury, backleak and obstruction (ATP, TUB/INJ/DEAD, K_TGF)
15. Sharfuddin AA, Molitoris BA. Pathophysiology of ischemic acute kidney injury. *Nat Rev Nephrol*. 2011;7:189-200. [PMID 21364518](https://pubmed.ncbi.nlm.nih.gov/21364518/) — microvascular and tubular components of GFR loss
16. Zuk A, Bonventre JV. Acute Kidney Injury. *Annu Rev Med*. 2016;67:293-307. [PMID 26768243](https://pubmed.ncbi.nlm.nih.gov/26768243/) — review of injury and repair phases
17. Basile DP, Anderson MD, Sutton TA. Pathophysiology of acute kidney injury. *Compr Physiol*. 2012;2:1303-53. [PMID 23798302](https://pubmed.ncbi.nlm.nih.gov/23798302/) — integrated haemodynamic, tubular and inflammatory physiology
18. Carlström M, Wilcox CS, Arendshorst WJ. Renal autoregulation in health and disease. *Physiol Rev*. 2015;95:405-511. [PMID 25834230](https://pubmed.ncbi.nlm.nih.gov/25834230/) — pressure autoregulation (MAP_AUT) and tubuloglomerular feedback (K_TGF)
19. Rabb H, Griffin MD, McKay DB, et al. Inflammation in AKI: Current Understanding, Key Questions, and Knowledge Gaps. *J Am Soc Nephrol*. 2016;27:371-9. [PMID 26561643](https://pubmed.ncbi.nlm.nih.gov/26561643/) — DAMP-driven cytokine release (TNF, IL-6 equations)
20. Prowle JR, Ishikawa K, May CN, et al. Renal plasma flow and glomerular filtration rate during acute kidney injury in man. *Ren Fail*. 2010;32:349-55. [PMID 20370451](https://pubmed.ncbi.nlm.nih.gov/20370451/) — measured renal plasma flow in human AKI; basis for not assuming global ischaemia
21. Schneider AG, Molitoris BA. Real-time glomerular filtration rate: improving sensitivity, accuracy and prognostic value in acute kidney injury. *Curr Opin Crit Care*. 2020;26:549-555. [PMID 33002974](https://pubmed.ncbi.nlm.nih.gov/33002974/) — GFR changes precede creatinine changes (model output GFR_PCT vs SCR)

## D. Cell death, redox biology and mitochondria

22. Havasi A, Borkan SC. Apoptosis and acute kidney injury. *Kidney Int*. 2011;80:29-40. [PMID 21562469](https://pubmed.ncbi.nlm.nih.gov/21562469/) — apoptotic death of injured tubular cells (KDEATH)
23. Linkermann A, Skouta R, Himmerkus N, et al. Synchronized renal tubular cell death involves ferroptosis. *Proc Natl Acad Sci U S A*. 2014;111:16836-41. [PMID 25385600](https://pubmed.ncbi.nlm.nih.gov/25385600/) — GSH/GPx4-dependent tubular death
24. Stockwell BR, Friedmann Angeli JP, Bayir H, et al. Ferroptosis: A Regulated Cell Death Nexus Linking Metabolism, Redox Biology, and Disease. *Cell*. 2017;171:273-285. [PMID 28985560](https://pubmed.ncbi.nlm.nih.gov/28985560/) — GSH dependence of lipid peroxidation (GSH, ROS terms)
25. Bhargava P, Schnellmann RG. Mitochondrial energetics in the kidney. *Nat Rev Nephrol*. 2017;13:629-646. [PMID 28804120](https://pubmed.ncbi.nlm.nih.gov/28804120/) — oxygen delivery, ATP turnover and recovery of mitochondrial function (KATP)
26. Zhao L, Zhang T, Zhou X. Ameliorating Acute Kidney Injury Induced by Ischemia-Reperfusion by Targeting Purine Metabolism. *Int J Mol Sci*. 2025;26. [PMID 41465313](https://pubmed.ncbi.nlm.nih.gov/41465313/) — hypoxanthine accumulation and xanthine-oxidase burst at reperfusion (HX state)
27. Kellum JA, Chawla LS. Cell-cycle arrest and acute kidney injury: the light and the dark sides. *Nephrol Dial Transplant*. 2016;31:16-22. [PMID 26044835](https://pubmed.ncbi.nlm.nih.gov/26044835/) — stress response and dedifferentiation of tubular cells (INJ pool)

## E. Sepsis-associated AKI

28. Poston JT, Koyner JL. Sepsis associated acute kidney injury. *BMJ*. 2019;364:k4891. [PMID 30626586](https://pubmed.ncbi.nlm.nih.gov/30626586/) — clinical course and stage distribution of SA-AKI (calibration target)
29. Zarbock A, Nadim MK, Pickkers P, et al. Sepsis-associated acute kidney injury: consensus report of the 28th Acute Disease Quality Initiative workgroup. *Nat Rev Nephrol*. 2023;19:401-417. [PMID 36823168](https://pubmed.ncbi.nlm.nih.gov/36823168/) — current consensus on SA-AKI mechanisms and management
30. Gomez H, Ince C, De Backer D, et al. A unified theory of sepsis-induced acute kidney injury: inflammation, microcirculatory dysfunction, bioenergetics, and the tubular cell adaptation to injury. *Shock*. 2014;41:3-11. [PMID 24346647](https://pubmed.ncbi.nlm.nih.gov/24346647/) — microvascular shunting and tubular adaptation (SHUNT parameter)
31. Langenberg C, Bellomo R, May CN, et al. Renal vascular resistance in sepsis. *Nephron Physiol*. 2006;104:p1-11. [PMID 16691034](https://pubmed.ncbi.nlm.nih.gov/16691034/) — renal blood flow is not reduced in hyperdynamic sepsis (calibration target)
32. Kosaka J, Lankadeva YR, May CN, et al. Histopathology of Septic Acute Kidney Injury: A Systematic Review of Experimental Data. *Crit Care Med*. 2016;44:e897-903. [PMID 27058465](https://pubmed.ncbi.nlm.nih.gov/27058465/) — little necrosis in septic AKI; supports the reversible-injury-dominant structure
33. Takasu O, Gaut JP, Watanabe E, et al. Mechanisms of cardiac and renal dysfunction in patients dying of sepsis. *Am J Respir Crit Care Med*. 2013;187:509-17. [PMID 23348975](https://pubmed.ncbi.nlm.nih.gov/23348975/) — human post-mortem data: focal injury, not widespread necrosis
34. Bagshaw SM, Uchino S, Bellomo R, et al. Septic acute kidney injury in critically ill patients: clinical characteristics and outcomes. *Clin J Am Soc Nephrol*. 2007;2:431-9. [PMID 17699448](https://pubmed.ncbi.nlm.nih.gov/17699448/) — severity and RRT use in septic AKI
35. Bellomo R, Kellum JA, Ronco C, et al. Acute kidney injury in sepsis. *Intensive Care Med*. 2017;43:816-828. [PMID 28364303](https://pubmed.ncbi.nlm.nih.gov/28364303/) — review underlying the sepsis arm of the model
36. Langenberg C, Wan L, Bagshaw SM, et al. Urinary biochemistry in experimental septic acute renal failure. *Nephrol Dial Transplant*. 2006;21:3389-97. [PMID 16998215](https://pubmed.ncbi.nlm.nih.gov/16998215/) — tubular sodium handling in sepsis (FE_TUB)

## F. Nephrotoxic AKI and cisplatin

37. Perazella MA, Rosner MH. Drug-Induced Acute Kidney Injury. *Clin J Am Soc Nephrol*. 2022;17:1220-1233. [PMID 35273009](https://pubmed.ncbi.nlm.nih.gov/35273009/) — mechanisms of drug-induced AKI
38. Pabla N, Dong Z. Cisplatin nephrotoxicity: mechanisms and renoprotective strategies. *Kidney Int*. 2008;73:994-1007. [PMID 18272962](https://pubmed.ncbi.nlm.nih.gov/18272962/) — OCT2 uptake, DNA damage and delayed apoptosis (CIS_KID, CISEFF)
39. Latcha S, Jaimes EA, Patil S, et al. Long-Term Renal Outcomes after Cisplatin Treatment. *Clin J Am Soc Nephrol*. 2016;11:1173-1179. [PMID 27073199](https://pubmed.ncbi.nlm.nih.gov/27073199/) — GFR loss per cycle and over 1 year (calibration target)
40. Urien S, Brain E, Bugat R, et al. Pharmacokinetics of platinum after oral or intravenous cisplatin: a phase 1 study in 32 adult patients. *Cancer Chemother Pharmacol*. 2005;55:55-60. [PMID 15258698](https://pubmed.ncbi.nlm.nih.gov/15258698/) — free platinum disposition (V1_CIS, CL_CIS)
41. Mehran R, Dangas GD, Weisbord SD. Contrast-Associated Acute Kidney Injury. *N Engl J Med*. 2019;380:2146-2155. [PMID 31141635](https://pubmed.ncbi.nlm.nih.gov/31141635/) — contrast-associated AKI, the setting of the NAC trials

## G. Biomarkers

42. Mishra J, Ma Q, Prada A, et al. Identification of neutrophil gelatinase-associated lipocalin as a novel early urinary biomarker for ischemic renal injury. *J Am Soc Nephrol*. 2003;14:2534-43. [PMID 14514731](https://pubmed.ncbi.nlm.nih.gov/14514731/) — NGAL rises within 2-6 h of ischaemia (calibration target)
43. Haase M, Bellomo R, Devarajan P, et al. Accuracy of neutrophil gelatinase-associated lipocalin (NGAL) in diagnosis and prognosis in acute kidney injury: a systematic review and meta-analysis. *Am J Kidney Dis*. 2009;54:1012-24. [PMID 19850388](https://pubmed.ncbi.nlm.nih.gov/19850388/) — magnitude of the NGAL rise across settings
44. Schmidt-Ott KM, Mori K, Li JY, et al. Dual action of neutrophil gelatinase-associated lipocalin. *J Am Soc Nephrol*. 2007;18:407-13. [PMID 17229907](https://pubmed.ncbi.nlm.nih.gov/17229907/) — NGAL induction by injured tubular cells (A_NG_INJ)
45. Ichimura T, Bonventre JV, Bailly V, et al. Kidney injury molecule-1 (KIM-1), a putative epithelial cell adhesion molecule containing a novel immunoglobulin domain, is up-regulated in renal cells after injury. *J Biol Chem*. 1998;273:4135-42. [PMID 9461608](https://pubmed.ncbi.nlm.nih.gov/9461608/) — KIM-1 induction after injury
46. Han WK, Bailly V, Abichandani R, et al. Kidney Injury Molecule-1 (KIM-1): a novel biomarker for human renal proximal tubule injury. *Kidney Int*. 2002;62:237-44. [PMID 12081583](https://pubmed.ncbi.nlm.nih.gov/12081583/) — KIM-1 time course, peak at 24-48 h (calibration target)
47. Vaidya VS, Ferguson MA, Bonventre JV. Biomarkers of acute kidney injury. *Annu Rev Pharmacol Toxicol*. 2008;48:463-93. [PMID 17937594](https://pubmed.ncbi.nlm.nih.gov/17937594/) — comparative kinetics of AKI biomarkers
48. Kashani K, Al-Khafaji A, Ardiles T, et al. Discovery and validation of cell cycle arrest biomarkers in human acute kidney injury. *Crit Care*. 2013;17:R25. [PMID 23388612](https://pubmed.ncbi.nlm.nih.gov/23388612/) — TIMP-2·IGFBP7 as a stress marker preceding injury
49. Ostermann M, Zarbock A, Goldstein S, et al. Recommendations on Acute Kidney Injury Biomarkers From the Acute Disease Quality Initiative Consensus Conference: A Consensus Statement. *JAMA Netw Open*. 2020;3:e2019209. [PMID 33021646](https://pubmed.ncbi.nlm.nih.gov/33021646/) — damage versus function markers (model separates DAMAGE from GFR)
50. Hoste E, Bihorac A, Al-Khafaji A, et al. Identification and validation of biomarkers of persistent acute kidney injury: the RUBY study. *Intensive Care Med*. 2020;46:943-953. [PMID 32025755](https://pubmed.ncbi.nlm.nih.gov/32025755/) — biomarkers of persistent, non-recovering AKI
51. Koyner JL, Bennett MR, Worcester EM, et al. Urinary cystatin C as an early biomarker of acute kidney injury following adult cardiothoracic surgery. *Kidney Int*. 2008;74:1059-69. [PMID 18650797](https://pubmed.ncbi.nlm.nih.gov/18650797/) — cystatin C after cardiac surgery (CYSC baseline and kinetics)

## H. Creatinine, cystatin C, GFR and urine output

52. Waikar SS, Bonventre JV. Creatinine kinetics and the definition of acute kidney injury. *J Am Soc Nephrol*. 2009;20:672-9. [PMID 19244578](https://pubmed.ncbi.nlm.nih.gov/19244578/) — creatinine lags GFR; the kinetic basis of the CRE compartment
53. Walser M. Creatinine excretion as a measure of protein nutrition in adults of varying age. *JPEN J Parenter Enteral Nutr*. 1987;11:73S-78S. [PMID 3312696](https://pubmed.ncbi.nlm.nih.gov/3312696/) — creatinine generation ~1.0-1.5 g/day (CRPROD)
54. Levey AS, Inker LA, Coresh J. GFR estimation: from physiology to public health. *Am J Kidney Dis*. 2014;63:820-34. [PMID 24485147](https://pubmed.ncbi.nlm.nih.gov/24485147/) — relation of creatinine and cystatin C to GFR
55. Dharnidharka VR, Kwon C, Stevens G. Serum cystatin C is superior to serum creatinine as a marker of kidney function: a meta-analysis. *Am J Kidney Dis*. 2002;40:221-6. [PMID 12148093](https://pubmed.ncbi.nlm.nih.gov/12148093/) — cystatin C reference range and GFR dependence (KCYS_EL)
56. Kellum JA, Chawla LS. Cell-cycle arrest and acute kidney injury: the light and the dark sides. *Nephrol Dial Transplant*. 2016;31:16-22. [PMID 26044835](https://pubmed.ncbi.nlm.nih.gov/26044835/) — interpretation of functional versus damage endpoints

## I. Diuretics and furosemide

57. Ponto LL, Schoenwald RD. Furosemide (frusemide): a pharmacokinetic/pharmacodynamic review (Part II). *Clin Pharmacokinet*. 1990;18:460-71. [PMID 2191821](https://pubmed.ncbi.nlm.nih.gov/2191821/) — furosemide volume, clearance and half-life (V1_FUR, CL, half-life target)
58. Brater DC. Diuretic therapy. *N Engl J Med*. 1998;339:387-95. [PMID 9691107](https://pubmed.ncbi.nlm.nih.gov/9691107/) — tubular secretion determines response; diuretic resistance in renal failure (OAT_CAP, EC50_FUR)
59. Cantarovich F, Rangoonwala B, Lorenz H, et al. High-dose furosemide for established ARF: a prospective, randomized, double-blind, placebo-controlled, multicenter trial. *Am J Kidney Dis*. 2004;44:402-9. [PMID 15332212](https://pubmed.ncbi.nlm.nih.gov/15332212/) — more urine but no change in recovery or dialysis (calibration target)
60. Ho KM, Power BM. Benefits and risks of furosemide in acute kidney injury. *Anaesthesia*. 2010;65:283-93. [PMID 20085566](https://pubmed.ncbi.nlm.nih.gov/20085566/) — meta-analysis: no mortality or RRT benefit
61. Bagshaw SM, Delaney A, Haase M, et al. Loop diuretics in the management of acute renal failure: a systematic review and meta-analysis. *Crit Care Resusc*. 2007;9:60-8. [PMID 17352669](https://pubmed.ncbi.nlm.nih.gov/17352669/) — same null conclusion in an independent analysis
62. McMahon BA, Chawla LS. The furosemide stress test: current use and future potential. *Ren Fail*. 2021;43:830-839. [PMID 33971784](https://pubmed.ncbi.nlm.nih.gov/33971784/) — diuretic response as a measure of residual tubular function (model's lumen-delivery term)

## J. N-acetylcysteine and antioxidant strategies

63. Holdiness MR. Clinical pharmacokinetics of N-acetylcysteine. *Clin Pharmacokinet*. 1991;20:123-34. [PMID 2029805](https://pubmed.ncbi.nlm.nih.gov/2029805/) — NAC volume and clearance (V_NAC, CL_NAC, peak concentration target)
64. Weisbord SD, Gallagher M, Jneid H, et al. Outcomes after Angiography with Sodium Bicarbonate and Acetylcysteine. *N Engl J Med*. 2018;378:603-614. [PMID 29130810](https://pubmed.ncbi.nlm.nih.gov/29130810/) — PRESERVE: no benefit of NAC (calibration target)
65. Berwanger O, Cavalcanti AB, Sousa AM, et al. Acetylcysteine for the prevention of renal outcomes in patients with diabetes mellitus undergoing coronary and peripheral vascular angiography: a substudy of the acetylcysteine for contrast-induced nephropathy trial. *Circ Cardiovasc Interv*. 2013;6:139-45. [PMID 23572490](https://pubmed.ncbi.nlm.nih.gov/23572490/) — ACT trial substudy: no benefit
66. Zarbock A, Schmidt C, Van Aken H, et al. Effect of remote ischemic preconditioning on kidney injury among high-risk patients undergoing cardiac surgery: a randomized clinical trial. *JAMA*. 2015;313:2133-41. [PMID 26024502](https://pubmed.ncbi.nlm.nih.gov/26024502/) — a positive preventive trial, for contrast with the null drug trials

## K. Haemodynamic support

67. Asfar P, Meziani F, Hamel JF, et al. High versus low blood-pressure target in patients with septic shock. *N Engl J Med*. 2014;370:1583-93. [PMID 24635770](https://pubmed.ncbi.nlm.nih.gov/24635770/) — SEPSISPAM: MAP target and renal outcome (NE calibration target)
68. Rhodes A, Evans LE, Alhazzani W, et al. Surviving Sepsis Campaign: International Guidelines for Management of Sepsis and Septic Shock: 2016. *Intensive Care Med*. 2017;43:304-377. [PMID 28101605](https://pubmed.ncbi.nlm.nih.gov/28101605/) — noradrenaline as first-line vasopressor, MAP target 65 mmHg
69. Gordon AC, Mason AJ, Thirunavukkarasu N, et al. Effect of Early Vasopressin vs Norepinephrine on Kidney Failure in Patients With Septic Shock: The VANISH Randomized Clinical Trial. *JAMA*. 2016;316:509-18. [PMID 27483065](https://pubmed.ncbi.nlm.nih.gov/27483065/) — vasopressor choice and kidney failure
70. Khanna A, English SW, Wang XS, et al. Angiotensin II for the Treatment of Vasodilatory Shock. *N Engl J Med*. 2017;377:419-430. [PMID 28528561](https://pubmed.ncbi.nlm.nih.gov/28528561/) — ATHOS-3: alternative vasopressor, MAP response magnitude
71. Meersch M, Schmidt C, Hoffmeier A, et al. Prevention of cardiac surgery-associated AKI by implementing the KDIGO guidelines in high risk patients identified by biomarkers: the PrevAKI randomized controlled trial. *Intensive Care Med*. 2017;43:1551-1561. [PMID 28110412](https://pubmed.ncbi.nlm.nih.gov/28110412/) — cardiac-surgery AKI incidence and course (calibration target)
72. Zarbock A, Küllmar M, Ostermann M, et al. Prevention of Cardiac Surgery-Associated Acute Kidney Injury by Implementing the KDIGO Guidelines in High-Risk Patients Identified by Biomarkers: The PrevAKI-Multicenter Randomized Controlled Trial. *Anesth Analg*. 2021;133:292-302. [PMID 33684086](https://pubmed.ncbi.nlm.nih.gov/33684086/) — multicentre replication

## L. Renal replacement therapy

73. Bellomo R, Cass A, Cole L, et al. Intensity of continuous renal-replacement therapy in critically ill patients. *N Engl J Med*. 2009;361:1627-38. [PMID 19846848](https://pubmed.ncbi.nlm.nih.gov/19846848/) — RENAL: 40 vs 25 mL/kg/h effluent, no outcome difference (calibration target)
74. Palevsky PM, Zhang JH, O'Connor TZ, et al. Intensity of renal support in critically ill patients with acute kidney injury. *N Engl J Med*. 2008;359:7-20. [PMID 18492867](https://pubmed.ncbi.nlm.nih.gov/18492867/) — ATN: intensity of renal support, same null result
75. Gaudry S, Hajage D, Schortgen F, et al. Initiation Strategies for Renal-Replacement Therapy in the Intensive Care Unit. *N Engl J Med*. 2016;375:122-33. [PMID 27181456](https://pubmed.ncbi.nlm.nih.gov/27181456/) — AKIKI: early versus delayed initiation
76. Zarbock A, Kellum JA, Schmidt C, et al. Effect of Early vs Delayed Initiation of Renal Replacement Therapy on Mortality in Critically Ill Patients With Acute Kidney Injury: The ELAIN Randomized Clinical Trial. *JAMA*. 2016;315:2190-9. [PMID 27209269](https://pubmed.ncbi.nlm.nih.gov/27209269/) — ELAIN: early initiation
77. Bagshaw SM, Wald R, Adhikari NKJ, et al. Timing of Initiation of Renal-Replacement Therapy in Acute Kidney Injury. *N Engl J Med*. 2020;383:240-251. [PMID 32668114](https://pubmed.ncbi.nlm.nih.gov/32668114/) — STARRT-AKI: accelerated initiation gives no survival benefit
78. Ricci Z, Ronco C. Dose and efficiency of renal replacement therapy: continuous renal replacement therapy versus intermittent hemodialysis versus slow extended daily dialysis. *Crit Care Med*. 2008;36:S229-37. [PMID 18382199](https://pubmed.ncbi.nlm.nih.gov/18382199/) — effluent dose to solute clearance (CL_CRRT = effluent × weight)

## M. Repair, fibrosis and the AKI-to-CKD transition

79. Humphreys BD, Valerius MT, Kobayashi A, et al. Intrinsic epithelial cells repair the kidney after injury. *Cell Stem Cell*. 2008;2:284-91. [PMID 18371453](https://pubmed.ncbi.nlm.nih.gov/18371453/) — surviving tubular cells regenerate the epithelium (KREDIF, KREGEN)
80. Ferenbach DA, Bonventre JV. Mechanisms of maladaptive repair after AKI leading to accelerated kidney ageing and CKD. *Nat Rev Nephrol*. 2015;11:264-76. [PMID 25643664](https://pubmed.ncbi.nlm.nih.gov/25643664/) — maladaptive repair; basis of the REPAIR state and the fibrosis block on regeneration
81. Venkatachalam MA, Weinberg JM, Kriz W, et al. Failed Tubule Recovery, AKI-CKD Transition, and Kidney Disease Progression. *J Am Soc Nephrol*. 2015;26:1765-76. [PMID 25810494](https://pubmed.ncbi.nlm.nih.gov/25810494/) — nephron loss and scar formation after severe AKI
82. Yang L, Besschetnova TY, Brooks CR, et al. Epithelial cell cycle arrest in G2/M mediates kidney fibrosis after injury. *Nat Med*. 2010;16:535-43, 1p following 143. [PMID 20436483](https://pubmed.ncbi.nlm.nih.gov/20436483/) — arrested tubular cells secrete profibrotic mediators (A_TGF_D)
83. Meng XM, Nikolic-Paterson DJ, Lan HY. TGF-β: the master regulator of fibrosis. *Nat Rev Nephrol*. 2016;12:325-38. [PMID 27108839](https://pubmed.ncbi.nlm.nih.gov/27108839/) — TGF-β1 to myofibroblast activation (KMYO_T)
84. Zeisberg M, Neilson EG. Mechanisms of tubulointerstitial fibrosis. *J Am Soc Nephrol*. 2010;21:1819-34. [PMID 20864689](https://pubmed.ncbi.nlm.nih.gov/20864689/) — myofibroblast biology and matrix accumulation (MYO, FIB)
85. Coca SG, Yusuf B, Shlipak MG, et al. Long-term risk of mortality and other adverse outcomes after acute kidney injury: a systematic review and meta-analysis. *Am J Kidney Dis*. 2009;53:961-73. [PMID 19346042](https://pubmed.ncbi.nlm.nih.gov/19346042/) — CKD and mortality risk after AKI (90-day eGFR target)
86. Chawla LS, Eggers PW, Star RA, et al. Acute kidney injury and chronic kidney disease as interconnected syndromes. *N Engl J Med*. 2014;371:58-66. [PMID 24988558](https://pubmed.ncbi.nlm.nih.gov/24988558/) — the AKI-to-CKD continuum

## N. Modelling methods

87. Danhof M, de Jongh J, De Lange EC, et al. Mechanism-based pharmacokinetic-pharmacodynamic modeling: biophase distribution, receptor theory, and dynamical systems analysis. *Annu Rev Pharmacol Toxicol*. 2007;47:357-400. [PMID 17067280](https://pubmed.ncbi.nlm.nih.gov/17067280/) — transduction and turnover structures used for the injury-signal and biomarker equations
88. Bai JPF, Liu G, Zhao M, et al. Landscape of regulatory quantitative systems pharmacology submissions to the U.S. Food and Drug Administration: An update report. *CPT Pharmacometrics Syst Pharmacol*. 2024;13:2102-2110. [PMID 39423143](https://pubmed.ncbi.nlm.nih.gov/39423143/) — current regulatory context for QSP models

---

Non-PubMed resources used for parameters: the KDIGO 2012 AKI guideline full text (Kidney International Supplements 2(1)), and the mrgsolve documentation (<https://mrgsolve.org>) for the simulation engine.

*Compiled for an educational QSP model. Parameters marked ASSUMED in `aki_mrgsolve_model.R` are not measured values; verify primary sources before any clinical use.*
