# Diabetic Retinopathy (DR) — QSP Model References

당뇨병성 망막병증 QSP 모델 참고문헌 · v2.0 (re-verified 2026-12-17)

Every PMID below was fetched from PubMed E-utilities and its title compared
with the citation (`python3 scripts/validate_refs.py diabetic-retinopathy/dr_references.md`).
v1.0 listed 57 entries, of which 34 failed that check (wrong PMIDs, invented
titles, or citations with no PubMed record); see `dr_validation_report.md` §5.
Entries marked **[cal]** supply a number used to set or check a model parameter.

---

## 1. Epidemiology and classification (역학 및 분류)

1. Teo ZL et al. **Global prevalence of diabetic retinopathy and projection of burden through 2045: systematic review and meta-analysis.** *Ophthalmology*. 2021;128(11):1580-1591.
   https://pubmed.ncbi.nlm.nih.gov/33940045/
2. Early Treatment Diabetic Retinopathy Study Research Group. **Grading diabetic retinopathy from stereoscopic color fundus photographs--an extension of the modified Airlie House classification. ETDRS report number 10.** *Ophthalmology*. 1991;98(5 Suppl):786-806. **[cal]** DRSS step scale.
   https://pubmed.ncbi.nlm.nih.gov/2062513/
3. Cheung N, Mitchell P, Wong TY. **Diabetic retinopathy.** *Lancet*. 2010;376(9735):124-136.
   https://pubmed.ncbi.nlm.nih.gov/20580421/
4. Lee R, Wong TY, Sabanayagam C. **Epidemiology of diabetic retinopathy, diabetic macular edema and related vision loss.** *Eye Vis (Lond)*. 2015;2:17.
   https://pubmed.ncbi.nlm.nih.gov/26605370/
5. Antonetti DA, Klein R, Gardner TW. **Diabetic retinopathy.** *N Engl J Med*. 2012;366(13):1227-1239.
   https://pubmed.ncbi.nlm.nih.gov/22455417/

## 2. Hyperglycaemic injury and oxidative stress (과혈당 손상 · 산화 스트레스)

6. Brownlee M. **The pathobiology of diabetic complications: a unifying mechanism.** *Diabetes*. 2005;54(6):1615-1625.
   https://pubmed.ncbi.nlm.nih.gov/15919781/
7. Giacco F, Brownlee M. **Oxidative stress and diabetic complications.** *Circ Res*. 2010;107(9):1058-1070.
   https://pubmed.ncbi.nlm.nih.gov/21030723/
8. Du XL et al. **Hyperglycemia-induced mitochondrial superoxide overproduction activates the hexosamine pathway and induces plasminogen activator inhibitor-1 expression by increasing Sp1 glycosylation.** *Proc Natl Acad Sci U S A*. 2000;97(22):12222-12226.
   https://pubmed.ncbi.nlm.nih.gov/11050244/
9. Koya D, King GL. **Protein kinase C activation and the development of diabetic complications.** *Diabetes*. 1998;47(6):859-866.
   https://pubmed.ncbi.nlm.nih.gov/9604860/
10. Stitt AW, Lois N, Medina RJ, Adamson P, Curtis TM. **Advances in our understanding of diabetic retinopathy.** *Clin Sci (Lond)*. 2013;125(1):1-17.
    https://pubmed.ncbi.nlm.nih.gov/23485060/
11. Dröge W. **Free radicals in the physiological control of cell function.** *Physiol Rev*. 2002;82(1):47-95.
    https://pubmed.ncbi.nlm.nih.gov/11773609/
12. Kowluru RA. **Diabetic retinopathy, metabolic memory and epigenetic modifications.** *Vision Res*. 2017;139:30-38. Basis for the slow glycaemic-memory state.
    https://pubmed.ncbi.nlm.nih.gov/28700951/

## 3. Pericytes, Ang-2 and capillary loss (주피세포 · Ang-2 · 모세혈관 소실)

13. Mizutani M, Kern TS, Lorenzi M. **Accelerated death of retinal microvascular cells in human and experimental diabetic retinopathy.** *J Clin Invest*. 1996;97(12):2883-2890.
    https://pubmed.ncbi.nlm.nih.gov/8675702/
14. Hammes HP et al. **Angiopoietin-2 causes pericyte dropout in the normal retina: evidence for involvement in diabetic retinopathy.** *Diabetes*. 2004;53(4):1104-1110.
    https://pubmed.ncbi.nlm.nih.gov/15047628/
15. Pfister F et al. **Pericyte migration: a novel mechanism of pericyte loss in experimental diabetic retinopathy.** *Diabetes*. 2008;57(9):2495-2502.
    https://pubmed.ncbi.nlm.nih.gov/18559662/
16. Pfister F et al. **Retinal overexpression of angiopoietin-2 mimics diabetic retinopathy and enhances vascular damages in hyperglycemia.** *Acta Diabetol*. 2010;47(1):59-64.
    https://pubmed.ncbi.nlm.nih.gov/19238311/
17. Davis S et al. **Isolation of angiopoietin-1, a ligand for the TIE2 receptor, by secretion-trap expression cloning.** *Cell*. 1996;87(7):1161-1169.
    https://pubmed.ncbi.nlm.nih.gov/8980223/
18. Maisonpierre PC et al. **Angiopoietin-2, a natural antagonist for Tie2 that disrupts in vivo angiogenesis.** *Science*. 1997;277(5322):55-60.
    https://pubmed.ncbi.nlm.nih.gov/9204896/
19. Silva PS et al. **Diabetic retinopathy severity and peripheral lesions are associated with nonperfusion on ultrawide field angiography.** *Ophthalmology*. 2015;122(12):2465-2472. **[cal]** nonperfusion rises with DRSS.
    https://pubmed.ncbi.nlm.nih.gov/26350546/

## 4. VEGF and neovascularisation (VEGF · 신생혈관)

20. Aiello LP et al. **Vascular endothelial growth factor in ocular fluid of patients with diabetic retinopathy and other retinal disorders.** *N Engl J Med*. 1994;331(22):1480-1487. **[cal]** vitreous VEGF in health vs active PDR.
    https://pubmed.ncbi.nlm.nih.gov/7526212/
21. Aiello LP et al. **Suppression of retinal neovascularization in vivo by inhibition of vascular endothelial growth factor (VEGF) using soluble VEGF-receptor chimeric proteins.** *Proc Natl Acad Sci U S A*. 1995;92(23):10457-10461.
    https://pubmed.ncbi.nlm.nih.gov/7479819/
22. Funatsu H et al. **Vitreous levels of vascular endothelial growth factor and intercellular adhesion molecule 1 are related to diabetic macular edema.** *Ophthalmology*. 2005;112(5):806-816.
    https://pubmed.ncbi.nlm.nih.gov/15878060/
23. Ferrara N, Hillan KJ, Gerber HP, Novotny W. **Discovery and development of bevacizumab, an anti-VEGF antibody for treating cancer.** *Nat Rev Drug Discov*. 2004;3(5):391-400.
    https://pubmed.ncbi.nlm.nih.gov/15136787/
24. Holash J et al. **VEGF-Trap: a VEGF blocker with potent antitumor effects.** *Proc Natl Acad Sci U S A*. 2002;99(17):11393-11398.
    https://pubmed.ncbi.nlm.nih.gov/12177445/
25. Stewart MW. **The expanding role of vascular endothelial growth factor inhibitors in ophthalmology.** *Mayo Clin Proc*. 2012;87(1):77-88.
    https://pubmed.ncbi.nlm.nih.gov/22212972/
26. Campochiaro PA. **Molecular pathogenesis of retinal and choroidal vascular diseases.** *Prog Retin Eye Res*. 2015;49:67-81.
    https://pubmed.ncbi.nlm.nih.gov/26113211/
27. Saint-Geniez M et al. **Endogenous VEGF is required for visual function: evidence for a survival role on müller cells and photoreceptors.** *PLoS One*. 2008;3(11):e3554.
    https://pubmed.ncbi.nlm.nih.gov/18978936/

## 5. Inflammation and leukostasis (염증 · 백혈구 정체)

28. Joussen AM et al. **Leukocyte-mediated endothelial cell injury and death in the diabetic retina.** *Am J Pathol*. 2001;158(1):147-152.
    https://pubmed.ncbi.nlm.nih.gov/11141487/
29. Joussen AM et al. **Nonsteroidal anti-inflammatory drugs prevent early diabetic retinopathy via TNF-alpha suppression.** *FASEB J*. 2002;16(3):438-440.
    https://pubmed.ncbi.nlm.nih.gov/11821258/
30. Adamis AP, Berman AJ. **Immunological mechanisms in the pathogenesis of diabetic retinopathy.** *Semin Immunopathol*. 2008;30(2):65-84.
    https://pubmed.ncbi.nlm.nih.gov/18340447/
31. Vujosevic S, Simó R. **Local and systemic inflammatory biomarkers of diabetic retinopathy: an integrative approach.** *Invest Ophthalmol Vis Sci*. 2017;58(6):BIO68-BIO75.
    https://pubmed.ncbi.nlm.nih.gov/28510630/
32. Funatsu H et al. **Association of vitreous inflammatory factors with diabetic macular edema.** *Ophthalmology*. 2009;116(1):73-79.
    https://pubmed.ncbi.nlm.nih.gov/19118698/

## 6. Neurodegeneration (신경퇴행)

33. Simó R, Stitt AW, Gardner TW. **Neurodegeneration in diabetic retinopathy: does it really matter?** *Diabetologia*. 2018;61(9):1902-1912.
    https://pubmed.ncbi.nlm.nih.gov/30030554/
34. Simó R, Hernández C. **Neurodegeneration in the diabetic eye: new insights and therapeutic perspectives.** *Trends Endocrinol Metab*. 2014;25(1):23-33.
    https://pubmed.ncbi.nlm.nih.gov/24183659/
35. van Dijk HW et al. **Selective loss of inner retinal layer thickness in type 1 diabetic patients with minimal diabetic retinopathy.** *Invest Ophthalmol Vis Sci*. 2009;50(7):3404-3409.
    https://pubmed.ncbi.nlm.nih.gov/19151397/

## 7. Ocular and systemic pharmacokinetics / PK-PD models (약동학)

36. Krohne TU, Liu Z, Holz FG, Meyer CH. **Intraocular pharmacokinetics of ranibizumab following a single intravitreal injection in humans.** *Am J Ophthalmol*. 2012;154(4):682-686.e2. **[cal]** ranibizumab t½ 7.19 d.
    https://pubmed.ncbi.nlm.nih.gov/22818800/
37. Krohne TU, Eter N, Holz FG, Meyer CH. **Intraocular pharmacokinetics of bevacizumab after a single intravitreal injection in humans.** *Am J Ophthalmol*. 2008;146(4):508-512. **[cal]** bevacizumab t½ 9.82 d.
    https://pubmed.ncbi.nlm.nih.gov/18635152/
38. Do DV, Rhoades W, Nguyen QD. **Pharmacokinetic study of intravitreal aflibercept in humans with neovascular age-related macular degeneration.** *Retina*. 2020;40(4):643-647. **[cal]** aflibercept t½ 11 d.
    https://pubmed.ncbi.nlm.nih.gov/31145389/
39. Diack C et al. **Ocular pharmacokinetics of faricimab following intravitreal administration in patients with retinal disease.** *Transl Vis Sci Technol*. 2024;13(11):14. **[cal]** faricimab vitreous t½ 7.5 d; plasma ~6000-fold lower.
    https://pubmed.ncbi.nlm.nih.gov/39535744/
40. Diack C et al. **Ocular pharmacodynamics of intravitreal faricimab in patients with neovascular age-related macular degeneration or diabetic macular edema.** *Transl Vis Sci Technol*. 2024;13(11):13. **[cal]** VEGF > 50 % suppressed 9-10 wk; Ang-2 ~80 % at wk 8; DME aqueous VEGF 135 pg/mL.
    https://pubmed.ncbi.nlm.nih.gov/39535745/
41. Fauser S, Schwabecker V, Muether PS. **Suppression of intraocular vascular endothelial growth factor during aflibercept treatment of age-related macular degeneration.** *Am J Ophthalmol*. 2014;158(3):532-536. **[cal]** VST 71 ± 18 d.
    https://pubmed.ncbi.nlm.nih.gov/24879948/
42. Fauser S, Muether PS. **Clinical correlation to differences in ranibizumab and aflibercept vascular endothelial growth factor suppression times.** *Br J Ophthalmol*. 2016;100(11):1494-1498. **[cal]** VST ranibizumab 34 ± 5 d, aflibercept 67 ± 14 d.
    https://pubmed.ncbi.nlm.nih.gov/26888975/
43. Avery RL et al. **Systemic pharmacokinetics following intravitreal injections of ranibizumab, bevacizumab or aflibercept in patients with neovascular AMD.** *Br J Ophthalmol*. 2014;98(12):1636-1641. **[cal]** systemic AUC ratios 9 and 35.
    https://pubmed.ncbi.nlm.nih.gov/25001321/
44. Papadopoulos N et al. **Binding and neutralization of vascular endothelial growth factor (VEGF) and related ligands by VEGF Trap, ranibizumab and bevacizumab.** *Angiogenesis*. 2012;15(2):171-185. In-vitro KD values.
    https://pubmed.ncbi.nlm.nih.gov/22302382/
45. Hutton-Smith LA et al. **A mechanistic model of the intravitreal pharmacokinetics of large molecules and the pharmacodynamic suppression of ocular vascular endothelial growth factor levels by ranibizumab in patients with neovascular age-related macular degeneration.** *Mol Pharm*. 2016;13(9):2941-2950.
    https://pubmed.ncbi.nlm.nih.gov/26726925/
46. Saunders DJ, Muether PS, Fauser S. **A model of the ocular pharmacokinetics involved in the therapy of neovascular age-related macular degeneration with ranibizumab.** *Br J Ophthalmol*. 2015;99(11):1554-1559.
    https://pubmed.ncbi.nlm.nih.gov/25957377/
47. Chang-Lin JE et al. **Pharmacokinetics and pharmacodynamics of a sustained-release dexamethasone intravitreal implant.** *Invest Ophthalmol Vis Sci*. 2011;52(1):80-86. **[cal]** vitreous Tmax day 60, < LOQ after 6 months.
    https://pubmed.ncbi.nlm.nih.gov/20702826/
48. Freund KB et al. **Treat-and-extend regimens with anti-VEGF agents in retinal diseases: a literature review and consensus recommendations.** *Retina*. 2015;35(8):1489-1506.
    https://pubmed.ncbi.nlm.nih.gov/26076215/

## 8. DME trials (당뇨황반부종 임상시험)

49. Nguyen QD et al. **Ranibizumab for diabetic macular edema: results from 2 phase III randomized trials: RISE and RIDE.** *Ophthalmology*. 2012;119(4):789-801. **[cal]**
    https://pubmed.ncbi.nlm.nih.gov/22330964/
50. Brown DM et al. **Long-term outcomes of ranibizumab therapy for diabetic macular edema: the 36-month results from two phase III trials: RISE and RIDE.** *Ophthalmology*. 2013;120(10):2013-2022.
    https://pubmed.ncbi.nlm.nih.gov/23706949/
51. Korobelnik JF et al. **Intravitreal aflibercept for diabetic macular edema.** *Ophthalmology*. 2014;121(11):2247-2254. **[cal]** VISTA/VIVID 2q8: +10.7 letters, CST −183/−192 µm.
    https://pubmed.ncbi.nlm.nih.gov/25012934/
52. Brown DM et al. **Intravitreal aflibercept for diabetic macular edema: 100-week results from the VISTA and VIVID studies.** *Ophthalmology*. 2015;122(10):2044-2052.
    https://pubmed.ncbi.nlm.nih.gov/26198808/
53. Wells JA et al. **Aflibercept, bevacizumab, or ranibizumab for diabetic macular edema.** *N Engl J Med*. 2015;372(13):1193-1203. **[cal]** Protocol T 1-y +13.3 / +11.2 / +9.7 letters.
    https://pubmed.ncbi.nlm.nih.gov/25692915/
54. Wells JA et al. **Aflibercept, bevacizumab, or ranibizumab for diabetic macular edema: two-year results from a comparative effectiveness randomized clinical trial.** *Ophthalmology*. 2016;123(6):1351-1359.
    https://pubmed.ncbi.nlm.nih.gov/26935357/
55. Wykoff CC et al. **Efficacy, durability, and safety of intravitreal faricimab with extended dosing up to every 16 weeks in patients with diabetic macular oedema (YOSEMITE and RHINE): two randomised, double-masked, phase 3 trials.** *Lancet*. 2022;399(10326):741-755. **[cal]**
    https://pubmed.ncbi.nlm.nih.gov/35085503/
56. Wong TY et al. **Faricimab treat-and-extend for diabetic macular edema: two-year results from the randomized phase 3 YOSEMITE and RHINE trials.** *Ophthalmology*. 2024;131(6):708-723.
    https://pubmed.ncbi.nlm.nih.gov/38158159/
57. Elman MJ et al. **Randomized trial evaluating ranibizumab plus prompt or deferred laser or triamcinolone plus prompt laser for diabetic macular edema.** *Ophthalmology*. 2010;117(6):1064-1077.e35.
    https://pubmed.ncbi.nlm.nih.gov/20427088/
58. Boyer DS et al. **Three-year, randomized, sham-controlled trial of dexamethasone intravitreal implant in patients with diabetic macular edema.** *Ophthalmology*. 2014;121(10):1904-1914. **[cal]** MEAD mean CST −111.6 µm.
    https://pubmed.ncbi.nlm.nih.gov/24907062/
59. Glassman AR et al. **Assessment of the DRCR Retina Network approach to management with initial observation for eyes with center-involved diabetic macular edema and good visual acuity: a secondary analysis of a randomized clinical trial.** *JAMA Ophthalmol*. 2020;138(4):341-349.
    https://pubmed.ncbi.nlm.nih.gov/32077907/

## 9. DR severity, PDR and laser trials (중증도 · 증식성 망막병증 · 레이저)

60. Brown DM et al. **Evaluation of intravitreal aflibercept for the treatment of severe nonproliferative diabetic retinopathy: results from the PANORAMA randomized clinical trial.** *JAMA Ophthalmol*. 2021;139(9):946-955. **[cal]** ≥2-step DRSS improvement 80 % (2q8), 65 % (2q16), 15 % (sham).
    https://pubmed.ncbi.nlm.nih.gov/34351414/
61. Maturi RK et al. **Effect of intravitreous anti-vascular endothelial growth factor vs sham treatment for prevention of vision-threatening complications of diabetic retinopathy: the Protocol W randomized clinical trial.** *JAMA Ophthalmol*. 2021;139(7):701-712. **[cal]** 2-y PDR 13.5 % vs 33.2 %.
    https://pubmed.ncbi.nlm.nih.gov/33784735/
62. Sivaprasad S et al. **Clinical efficacy of intravitreal aflibercept versus panretinal photocoagulation for best corrected visual acuity in patients with proliferative diabetic retinopathy at 52 weeks (CLARITY): a multicentre, single-blinded, randomised, controlled, phase 2b, non-inferiority trial.** *Lancet*. 2017;389(10085):2193-2203. **[cal]** +3.9 letters vs PRP.
    https://pubmed.ncbi.nlm.nih.gov/28494920/
63. Writing Committee for the Diabetic Retinopathy Clinical Research Network; Gross JG et al. **Panretinal photocoagulation vs intravitreous ranibizumab for proliferative diabetic retinopathy: a randomized clinical trial.** *JAMA*. 2015;314(20):2137-2146.
    https://pubmed.ncbi.nlm.nih.gov/26565927/
64. Gross JG et al. **Five-year outcomes of panretinal photocoagulation vs intravitreous ranibizumab for proliferative diabetic retinopathy: a randomized clinical trial.** *JAMA Ophthalmol*. 2018;136(10):1138-1148.
    https://pubmed.ncbi.nlm.nih.gov/30043039/

## 10. Glycaemic and systemic therapy (혈당 · 전신 치료)

65. Diabetes Control and Complications Trial Research Group. **The effect of intensive treatment of diabetes on the development and progression of long-term complications in insulin-dependent diabetes mellitus.** *N Engl J Med*. 1993;329(14):977-986. **[cal]**
    https://pubmed.ncbi.nlm.nih.gov/8366922/
66. Diabetes Control and Complications Trial Research Group. **Progression of retinopathy with intensive versus conventional treatment in the Diabetes Control and Complications Trial.** *Ophthalmology*. 1995;102(4):647-661. **[cal]** risk reduction 34-76 %.
    https://pubmed.ncbi.nlm.nih.gov/7724182/
67. Diabetes Control and Complications Trial Research Group. **The relationship of glycemic exposure (HbA1c) to the risk of development and progression of retinopathy in the diabetes control and complications trial.** *Diabetes*. 1995;44(8):968-983.
    https://pubmed.ncbi.nlm.nih.gov/7622004/
68. Lachin JM et al. **Effect of intensive diabetes therapy on the progression of diabetic retinopathy in patients with type 1 diabetes: 18 years of follow-up in the DCCT/EDIC.** *Diabetes*. 2015;64(2):631-642. Metabolic memory.
    https://pubmed.ncbi.nlm.nih.gov/25204977/
69. UK Prospective Diabetes Study (UKPDS) Group. **Intensive blood-glucose control with sulphonylureas or insulin compared with conventional treatment and risk of complications in patients with type 2 diabetes (UKPDS 33).** *Lancet*. 1998;352(9131):837-853.
    https://pubmed.ncbi.nlm.nih.gov/9742976/
70. ACCORD Study Group; ACCORD Eye Study Group. **Effects of medical therapies on retinopathy progression in type 2 diabetes.** *N Engl J Med*. 2010;363(3):233-244.
    https://pubmed.ncbi.nlm.nih.gov/20587587/
71. Nathan DM et al. **Intensive diabetes treatment and cardiovascular disease in patients with type 1 diabetes.** *N Engl J Med*. 2005;353(25):2643-2653.
    https://pubmed.ncbi.nlm.nih.gov/16371630/
72. Nathan DM et al. **Translating the A1C assay into estimated average glucose values.** *Diabetes Care*. 2008;31(8):1473-1478. **[cal]** eAG = 28.7 × HbA1c − 46.7.
    https://pubmed.ncbi.nlm.nih.gov/18540046/
73. Keech AC et al. **Effect of fenofibrate on the need for laser treatment for diabetic retinopathy (FIELD study): a randomised controlled trial.** *Lancet*. 2007;370(9600):1687-1697.
    https://pubmed.ncbi.nlm.nih.gov/17988728/
74. Marso SP et al. **Liraglutide and cardiovascular outcomes in type 2 diabetes.** *N Engl J Med*. 2016;375(4):311-322.
    https://pubmed.ncbi.nlm.nih.gov/27295427/
75. Marso SP et al. **Semaglutide and cardiovascular outcomes in patients with type 2 diabetes.** *N Engl J Med*. 2016;375(19):1834-1844. Retinopathy complications signal with rapid HbA1c lowering (not modelled).
    https://pubmed.ncbi.nlm.nih.gov/27633186/

## 11. Imaging biomarkers (영상 바이오마커)

76. Srinivasan PP et al. **Fully automated detection of diabetic macular edema and dry age-related macular degeneration from optical coherence tomography images.** *Biomed Opt Express*. 2014;5(10):3568-3577.
    https://pubmed.ncbi.nlm.nih.gov/25360373/
