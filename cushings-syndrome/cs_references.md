# 쿠싱 증후군 QSP 모델 — 참고문헌 (Cushing's Syndrome QSP Model — References)

모든 PMID는 `python3 scripts/validate_refs.py cushings-syndrome/cs_references.md`
로 PubMed E-utilities에 대조하여 검증되었습니다 (2026-12-16).

All PMIDs below were checked against PubMed E-utilities with
`scripts/validate_refs.py` on 2026-12-16; each cited title matches the record
returned for its PMID. The v1 reference list had 42 of 55 PMIDs pointing at
unrelated papers and was replaced in full.

---

## 1. 질환 개요 및 진료지침 (Disease overview and guidelines)

1. Lacroix A, Feelders RA, Stratakis CA, Nieman LK (2015). Cushing's syndrome. *Lancet*, 386(9996):913-927. [PMID 26004339](https://pubmed.ncbi.nlm.nih.gov/26004339/)
2. Newell-Price J, Bertagna X, Grossman AB, Nieman LK (2006). Cushing's syndrome. *Lancet*, 367(9522):1605-1617. [PMID 16698415](https://pubmed.ncbi.nlm.nih.gov/16698415/)
3. Nieman LK, Biller BM, Findling JW, et al. (2008). The diagnosis of Cushing's syndrome: an Endocrine Society Clinical Practice Guideline. *J Clin Endocrinol Metab*, 93(5):1526-1540. [PMID 18334580](https://pubmed.ncbi.nlm.nih.gov/18334580/)
4. Nieman LK, Biller BM, Findling JW, et al. (2015). Treatment of Cushing's Syndrome: An Endocrine Society Clinical Practice Guideline. *J Clin Endocrinol Metab*, 100(8):2807-2831. [PMID 26222757](https://pubmed.ncbi.nlm.nih.gov/26222757/)
5. Arnaldi G, Angeli A, Atkinson AB, et al. (2003). Diagnosis and complications of Cushing's syndrome: a consensus statement. *J Clin Endocrinol Metab*, 88(12):5593-5602. [PMID 14671138](https://pubmed.ncbi.nlm.nih.gov/14671138/)
6. Pivonello R, De Leo M, Cozzolino A, Colao A (2015). The Treatment of Cushing's Disease. *Endocr Rev*, 36(4):385-486. [PMID 26067718](https://pubmed.ncbi.nlm.nih.gov/26067718/)
7. Findling JW, Raff H (2017). Diagnosis and Differential Diagnosis of Cushing's Syndrome. *N Engl J Med*. [PMID 28704025](https://pubmed.ncbi.nlm.nih.gov/28704025/)
8. Nieman LK (2018). Diagnosis of Cushing's Syndrome in the Modern Era. *Endocrinol Metab Clin North Am*, 47(2):259-273. [PMID 29754631](https://pubmed.ncbi.nlm.nih.gov/29754631/)
9. Raff H, Auchus RJ, Findling JW, Nieman LK (2015). Urine free cortisol in the diagnosis of Cushing's syndrome: is it worth doing and, if so, how? *J Clin Endocrinol Metab*, 100(2):395-397. [PMID 25423573](https://pubmed.ncbi.nlm.nih.gov/25423573/)

#### 모델에서의 용도

ULN 기준값(UFC 50 µg/24 h, LNSC 4 nmol/L, 1 mg DST 1.8 µg/dL),
진단 알고리듬, 그리고 치료 목표(`CS_ULN_UFC`, `cs_dst()`)의 근거.

## 2. HPA 축 생리, 코르티솔 결합과 청소 (HPA physiology, binding, clearance)

10. Esteban NV, Loughlin T, Yergey AL, et al. (1991). Daily cortisol production rate in man determined by stable isotope dilution/mass spectrometry. *J Clin Endocrinol Metab*, 72(1):39-45. [PMID 1986026](https://pubmed.ncbi.nlm.nih.gov/1986026/)
11. Debono M, Ghobadi C, Rostami-Hodjegan A, et al. (2009). Modified-release hydrocortisone to provide circadian cortisol profiles. *J Clin Endocrinol Metab*, 94(5):1548-1554. [PMID 19223520](https://pubmed.ncbi.nlm.nih.gov/19223520/)
12. Hamrahian AH, Oseni TS, Arafah BM (2004). Measurements of serum free cortisol in critically ill patients. *N Engl J Med*, 350(16):1629-1638. [PMID 15084695](https://pubmed.ncbi.nlm.nih.gov/15084695/)
13. Lewis JG, Bagley CJ, Elder PA, et al. (2005). Plasma free cortisol fraction reflects levels of functioning corticosteroid-binding globulin. *Clin Chim Acta*, 359(1-2):189-194. [PMID 15904907](https://pubmed.ncbi.nlm.nih.gov/15904907/)
14. Chan WL, Carrell RW, Zhou A, Read RJ (2013). How changes in affinity of corticosteroid-binding globulin modulate free cortisol concentration. *J Clin Endocrinol Metab*, 98(8):3315-3322. [PMID 23783094](https://pubmed.ncbi.nlm.nih.gov/23783094/)
15. Nguyen PT, Lewis JG, Sneyd J, et al. (2014). Development of a formula for estimating plasma free cortisol concentration from a measured total cortisol concentration when elastase-cleaved and intact corticosteroid binding globulin coexist. *J Steroid Biochem Mol Biol*, 141:16-25. [PMID 24373796](https://pubmed.ncbi.nlm.nih.gov/24373796/)

#### 모델에서의 용도

`cs_free()`의 CBG 포화 + 알부민 결합 이차방정식
(`CBG_TOT` 25.4 µg/dL, `KD_CBG` 1.1 µg/dL, `K_ALB` 0.42), 유리 코르티솔 기준
청소율 `CL_FREE`, 그리고 정상 코르티솔 생산률 9-11 mg/day 검증.

## 3. 글루코코르티코이드 수용체와 약력학 모델링 (GR and PD modelling)

16. Bledsoe RK, Stewart EL, Pearce KH (2004). Structure and function of the glucocorticoid receptor ligand binding domain. *Vitam Horm*, 68:49-91. [PMID 15193451](https://pubmed.ncbi.nlm.nih.gov/15193451/)
17. Ramakrishnan R, DuBois DC, Almon RR, et al. (2002). Fifth-generation model for corticosteroid pharmacodynamics: application to steady-state receptor down-regulation and enzyme induction patterns during seven-day continuous infusion of methylprednisolone in rats. *J Pharmacokinet Pharmacodyn*, 29(1):1-24. [PMID 12194533](https://pubmed.ncbi.nlm.nih.gov/12194533/)
18. Sun YN, McKay LI, DuBois DC, et al. (1998). Fourth-generation model for corticosteroid pharmacodynamics: a model for methylprednisolone effects on receptor/gene-mediated glucocorticoid receptor down-regulation and tyrosine aminotransferase induction in rat liver. *J Pharmacokinet Biopharm*, 26(3):289-317. [PMID 10098101](https://pubmed.ncbi.nlm.nih.gov/10098101/)
19. Sun YN, DuBois DC, Almon RR, Jusko WJ (1999). Pharmacokinetic/Pharmacodynamic models for corticosteroid receptor down-regulation and glutamine synthetase induction in rat skeletal muscle by a Receptor/Gene-mediated mechanism. *J Pharmacol Exp Ther*, 288(2):720-728. [PMID 9918581](https://pubmed.ncbi.nlm.nih.gov/9918581/)

#### 모델에서의 용도

`GRC`/`GRN`/`GRMRNA`/`GRO` 4개 구획의 수용체 결합·핵이동·
재순환·자가 하향조절 구조(Jusko 계열 모델)와, 말초 합병증을 구동하는
전사 산물 `GRO`.

## 4. 진단 검사 (Diagnostic testing)

20. Aron DC, Raff H, Findling JW (1997). Effectiveness versus efficacy: the limited value in clinical practice of high dose dexamethasone suppression testing in the differential diagnosis of adrenocorticotropin-dependent Cushing's syndrome. *J Clin Endocrinol Metab*, 82(6):1780-1785. [PMID 9177382](https://pubmed.ncbi.nlm.nih.gov/9177382/)
21. Kumar A, Bhansali A, Walia R, et al. (2021). Low Diagnostic Utility of Overnight High-Dose Dexamethasone Suppression Test in ACTH-Dependent Cushing Syndrome. *Endocr Pract*. [PMID 34250909](https://pubmed.ncbi.nlm.nih.gov/34250909/)
22. Shi X, Zhang Y, Sun Y, et al. (2022). High-dose dexamethasone suppression test is inferior to pituitary dynamic enhanced MRI in the differential diagnosis of ACTH-dependent Cushing's syndrome. *Endocrine*. [PMID 34608552](https://pubmed.ncbi.nlm.nih.gov/34608552/)
23. Loew D, Schuster O, Graul EH (1986). Dose-dependent pharmacokinetics of dexamethasone. *Eur J Clin Pharmacol*, 30(2):225-230. [PMID 3709651](https://pubmed.ncbi.nlm.nih.gov/3709651/)
24. Sohaib SA, Hanson JA, Newell-Price JD, et al. (1999). CT appearance of the adrenal glands in adrenocorticotrophic hormone-dependent Cushing's syndrome. *AJR Am J Roentgenol*, 172(4):997-1002. [PMID 10587135](https://pubmed.ncbi.nlm.nih.gov/10587135/)

#### 모델에서의 용도

덱사메타손 PK(`KA_DEX`/`CL_DEX`/`V_DEX`)와 상대 역가
`DEX_POT`, `cs_dst()`의 1 mg/8 mg 검사, 그리고 `ADR` 구획의 부신 비대 목표치.

## 5. 합병증 (Complications of hypercortisolism)

25. Isidori AM, Graziadio C, Paragliola RM, et al. (2015). The hypertension of Cushing's syndrome: controversies in the pathophysiology and focus on cardiovascular complications. *J Hypertens*, 33(1):44-60. [PMID 25415766](https://pubmed.ncbi.nlm.nih.gov/25415766/)
26. Fallo F, Di Dalmazi G, Beuschlein F, et al. (2022). Diagnosis and management of hypertension in patients with Cushing's syndrome: a position statement and consensus of the Working Group on Endocrine Hypertension of the European Society of Hypertension. *J Hypertens*. [PMID 35950979](https://pubmed.ncbi.nlm.nih.gov/35950979/)
27. Guarnotta V, Emanuele F, Salzillo R, Giordano C (2023). Practical therapeutic approach in the management of diabetes mellitus secondary to Cushing's syndrome, acromegaly and neuroendocrine tumours. *Front Endocrinol (Lausanne)*. [PMID 37842314](https://pubmed.ncbi.nlm.nih.gov/37842314/)
28. Stachowska B, Halupczok-Zyla J, Kuliczkowska-Plaksej J, et al. (2020). Decreased Trabecular Bone Score in Patients With Active Endogenous Cushing's Syndrome. *Front Endocrinol (Lausanne)*. [PMID 33584537](https://pubmed.ncbi.nlm.nih.gov/33584537/)
29. Masri-Iraqi H, Shimon I, Kurtz I, et al. (2025). Leukocytosis in Cushing's syndrome persists post-surgical remission and could predict a lower remission rate. *J Endocrinol Invest*. [PMID 39873891](https://pubmed.ncbi.nlm.nih.gov/39873891/)
30. Moustaki M, Paschou SA, Vakali EC, Vryonidou A (2024). Cardiac disease in Cushing's syndrome. Emphasis on the role of cardiovascular magnetic resonance imaging. *Endocrine*. [PMID 38129722](https://pubmed.ncbi.nlm.nih.gov/38129722/)

#### 모델에서의 용도

`SBP`(MR + GR 두 경로), `KSER`, `GLU`/`INS`/`SI`/`A1C`,
`VAT`/`LBM`/`BMD`/`LYMPH` 구획의 목표치와 반감기.

## 6. 병인 (Aetiology)

31. Isidori AM, Kaltsas GA, Pozza C, et al. (2006). The ectopic adrenocorticotropin syndrome: clinical features, diagnosis, management, and long-term follow-up. *J Clin Endocrinol Metab*, 91(2):371-377. [PMID 16303835](https://pubmed.ncbi.nlm.nih.gov/16303835/)
32. Bujko M, Kober P, Boresowicz J, et al. (2019). USP8 mutations in corticotroph adenomas determine a distinct gene expression profile irrespective of functional tumour status. *Eur J Endocrinol*. [PMID 31581124](https://pubmed.ncbi.nlm.nih.gov/31581124/)
33. Martins CS, Camargo RC, Coeli-Lacchini FB, et al. (2020). USP8 Mutations and Cell Cycle Regulation in Corticotroph Adenomas. *Horm Metab Res*. [PMID 32053843](https://pubmed.ncbi.nlm.nih.gov/32053843/)

#### 모델에서의 용도

`CS_TYPE` 1-4(쿠싱병·이소성 ACTH·부신 선종·부신암)와
종양의 피드백 저항 `RESIST`(이소성에서 2000 → 고용량 DST 비억제).

## 7. 수술, 회복, 재발 (Surgery, recovery, recurrence)

34. Petersenn S, Beckers A, Ferone D, et al. (2015). Therapy of endocrine disease: outcomes in patients with Cushing's disease undergoing transsphenoidal surgery: systematic review assessing criteria used to define remission and recurrence. *Eur J Endocrinol*, 172(6):R227-R239. [PMID 25599709](https://pubmed.ncbi.nlm.nih.gov/25599709/)
35. Berr CM, Di Dalmazi G, Osswald A, et al. (2015). Time to recovery of adrenal function after curative surgery for Cushing's syndrome depends on etiology. *J Clin Endocrinol Metab*, 100(4):1300-1308. [PMID 25546155](https://pubmed.ncbi.nlm.nih.gov/25546155/)
36. Ritzel K, Beuschlein F, Mickisch A, et al. (2013). Clinical review: Outcome of bilateral adrenalectomy in Cushing's syndrome: a systematic review. *J Clin Endocrinol Metab*, 98(10):3939-3948. [PMID 23956347](https://pubmed.ncbi.nlm.nih.gov/23956347/)
37. Cohen AC, Goldney DH, Danilowicz K, et al. (2019). Long-term outcome after bilateral adrenalectomy in Cushing's disease with focus on Nelson's syndrome. *Arch Endocrinol Metab*. [PMID 31271574](https://pubmed.ncbi.nlm.nih.gov/31271574/)
38. Reincke M, Albani A, Assie G, et al. (2021). Corticotroph tumor progression after bilateral adrenalectomy (Nelson's syndrome): systematic review and expert consensus recommendations. *Eur J Endocrinol*. [PMID 33444221](https://pubmed.ncbi.nlm.nih.gov/33444221/)
39. Bessiène L, Moulin C, Tran S, et al. (2022). Corticotroph tumor progression speed after adrenalectomy. *Eur J Endocrinol*. [PMID 36206174](https://pubmed.ncbi.nlm.nih.gov/36206174/)

#### 모델에서의 용도

`TSURG`/`RESECT`(일회성 절제), 잔존 종양의 재증식 `KTG`,
그리고 수술 후 수개월간 지속되는 부신기능저하를 만드는 `CORTN`(정상
코르티코트로프 위축·회복, t½ 60일) 구획.

## 8. 파시레오티드 (Pasireotide)

40. Colao A, Petersenn S, Newell-Price J, et al. (2012). A 12-month phase 3 study of pasireotide in Cushing's disease. *N Engl J Med*, 366(10):914-924. [PMID 22397653](https://pubmed.ncbi.nlm.nih.gov/22397653/)
41. Henry RR, Ciaraldi TP, Armstrong D, et al. (2013). Hyperglycemia associated with pasireotide: results from a mechanistic study in healthy volunteers. *J Clin Endocrinol Metab*, 98(8):3446-3453. [PMID 23733372](https://pubmed.ncbi.nlm.nih.gov/23733372/)
42. Sato J, Hirota Y, Ohata Y, et al. (2025). Insights into GLP-1 and insulin secretion mechanisms in pasireotide-induced hyperglycemia. *Sci Rep*. [PMID 40108209](https://pubmed.ncbi.nlm.nih.gov/40108209/)
43. Feldt-Rasmussen U, Bolanowski M, Zhang SL, et al. (2024). Predictive factors and the management of hyperglycemia in patients with acromegaly and Cushing's disease receiving pasireotide treatment. *Front Endocrinol (Lausanne)*. [PMID 38577574](https://pubmed.ncbi.nlm.nih.gov/38577574/)
44. Feelders RA, Fleseriu M, Kadioglu P, et al. (2023). Long-term efficacy and safety of subcutaneous pasireotide alone or in combination with cabergoline in Cushing's disease. *Front Endocrinol (Lausanne)*. [PMID 37876540](https://pubmed.ncbi.nlm.nih.gov/37876540/)

#### 모델에서의 용도

SC 흡수 2구획 PK(`KA_PAS`/`CL_PAS`/`V1_PAS`/`Q_PAS`/`V2_PAS`),
ACTH 분비 억제 `EMAX_PAS`/`EC50_PAS`, 인슐린 분비 억제 `EMAX_PASI`/`EC50_PASI`
(고혈당 부작용), 그리고 6개월 mUFC 정상화율 14.6 %(600 µg)/26.3 %(900 µg) 보정.

## 9. 스테로이드 합성 억제제 (Steroidogenesis inhibitors)

45. Pivonello R, Fleseriu M, Newell-Price J, et al. (2020). Efficacy and safety of osilodrostat in patients with Cushing's disease (LINC 3): a multicentre phase III study with a double-blind, randomised withdrawal phase. *Lancet Diabetes Endocrinol*, 8(9):748-761. [PMID 32730798](https://pubmed.ncbi.nlm.nih.gov/32730798/)
46. Fleseriu M, Pivonello R, Young J, et al. (2016). Osilodrostat, a potent oral 11β-hydroxylase inhibitor: 22-week, prospective, Phase II study in Cushing's disease. *Pituitary*, 19(2):138-148. [PMID 26542280](https://pubmed.ncbi.nlm.nih.gov/26542280/)
47. Fleseriu M, Biller BMK, Bertherat J, et al. (2022). Long-term efficacy and safety of osilodrostat in Cushing's disease: final results from a Phase II study with an optional extension phase (LINC 2). *Pituitary*. [PMID 36219274](https://pubmed.ncbi.nlm.nih.gov/36219274/)
48. Creemers SG, Feelders RA, de Jong FH, et al. (2019). Osilodrostat Is a Potential Novel Steroidogenesis Inhibitor for the Treatment of Cushing Syndrome: An In Vitro Study. *J Clin Endocrinol Metab*. [PMID 31127821](https://pubmed.ncbi.nlm.nih.gov/31127821/)
49. Armani S, Ting L, Sauter N, et al. (2017). Drug Interaction Potential of Osilodrostat (LCI699) Based on Its Effect on the Pharmacokinetics of Probe Drugs of Cytochrome P450 Enzymes in Healthy Adults. *Clin Drug Investig*, 37(5):465-472. [PMID 28155129](https://pubmed.ncbi.nlm.nih.gov/28155129/)
50. Li W, Luo S, Smith HT, Tse FL (2014). A semi-automated LC-MS/MS method for the determination of LCI699, a steroid 11β-hydroxylase inhibitor, in human plasma. *J Chromatogr B Analyt Technol Biomed Life Sci*. [PMID 24814004](https://pubmed.ncbi.nlm.nih.gov/24814004/)
51. Castinetti F, Guignat L, Giraud P, et al. (2014). Ketoconazole in Cushing's disease: is it worth a try? *J Clin Endocrinol Metab*, 99(5):1623-1630. [PMID 24471573](https://pubmed.ncbi.nlm.nih.gov/24471573/)
52. Castinetti F, Morange I, Jaquet P, et al. (2008). Ketoconazole revisited: a preoperative or postoperative treatment in Cushing's disease. *Eur J Endocrinol*, 158(1):91-99. [PMID 18166822](https://pubmed.ncbi.nlm.nih.gov/18166822/)
53. Young J, Bertherat J, Vantyghem MC, et al. (2018). Hepatic safety of ketoconazole in Cushing's syndrome: results of a Compassionate Use Programme in France. *Eur J Endocrinol*. [PMID 29472378](https://pubmed.ncbi.nlm.nih.gov/29472378/)
54. Daneshmend TK, Warnock DW (1988). Clinical pharmacokinetics of ketoconazole. *Clin Pharmacokinet*, 14(1):13-34. [PMID 3280211](https://pubmed.ncbi.nlm.nih.gov/3280211/)
55. Verhelst JA, Trainer PJ, Howlett TA, et al. (1991). Short and long-term responses to metyrapone in the medical management of 91 patients with Cushing's syndrome. *Clin Endocrinol (Oxf)*, 35(2):169-178. [PMID 1657460](https://pubmed.ncbi.nlm.nih.gov/1657460/)
56. Schöneshöfer M, Schefzig B, L'Age M, Oelkers W (1977). Short time kinetics of deoxycorticosterone, deoxycortisol, corticosterone and cortisol during single dose metyrapone test. *Acta Endocrinol (Copenh)*. [PMID 577070](https://pubmed.ncbi.nlm.nih.gov/577070/)
57. Varlamov EV, Han AJ, Fleseriu M (2021). Updates in adrenal steroidogenesis inhibitors for Cushing's syndrome - A practical guide. *Best Pract Res Clin Endocrinol Metab*. [PMID 33707082](https://pubmed.ncbi.nlm.nih.gov/33707082/)
58. Seibold J, Hahner S, Kurlbaum M, et al. (2024). Safe long-term therapy of Cushing's syndrome over 37 years with mitotane. *Front Endocrinol (Lausanne)*. [PMID 38440784](https://pubmed.ncbi.nlm.nih.gov/38440784/)

#### 모델에서의 용도

케토코나졸은 상류(CYP11A1/CYP17A1) 차단 `BLK_UP`,
메티라폰·오실로드로스탯은 CYP11B1 차단 `BLK_11B`(Bliss 독립),
오실로드로스탯은 CYP11B2도 억제(`FB2_OSI`) → DOC 축적 → MR 활성화 →
저칼륨혈증·고혈압. 11-데옥시코르티솔 축적은 `S11D` 구획으로 관찰됩니다.

## 10. GR 길항제와 도파민 작용제 (GR antagonist and dopamine agonist)

59. Fleseriu M, Biller BM, Findling JW, et al. (2012). Mifepristone, a glucocorticoid receptor antagonist, produces clinical and metabolic benefits in patients with Cushing's syndrome. *J Clin Endocrinol Metab*, 97(6):2039-2049. [PMID 22466348](https://pubmed.ncbi.nlm.nih.gov/22466348/)
60. Yuen KC, Williams G, Kushner H, Nguyen D (2015). Association between mifepristone dose, efficacy, and tolerability in patients with Cushing syndrome. *Endocr Pract*. [PMID 26121447](https://pubmed.ncbi.nlm.nih.gov/26121447/)
61. Fein HG, Vaughan TB, Kushner H, et al. (2015). Sustained weight loss in patients treated with mifepristone for Cushing's syndrome: a follow-up analysis of the SEISMIC study and long-term extension. *BMC Endocr Disord*. [PMID 26507877](https://pubmed.ncbi.nlm.nih.gov/26507877/)
62. Brown DR, East HE, Eilerman BS, et al. (2020). Clinical management of patients with Cushing syndrome treated with mifepristone: consensus recommendations. *Clin Diabetes Endocrinol*. [PMID 33292727](https://pubmed.ncbi.nlm.nih.gov/33292727/)
63. Carmichael JD, Fleseriu M (2013). Mifepristone: is there a place in the treatment of Cushing's disease? *Endocrine*. [PMID 23192246](https://pubmed.ncbi.nlm.nih.gov/23192246/)
64. Pivonello R, De Martino MC, Cappabianca P, et al. (2009). The medical treatment of Cushing's disease: effectiveness of chronic treatment with the dopamine agonist cabergoline in patients unsuccessfully treated by surgery. *J Clin Endocrinol Metab*, 94(1):223-230. [PMID 18957500](https://pubmed.ncbi.nlm.nih.gov/18957500/)
65. Pivonello R, Ferone D, Lamberts SW, Colao A (2005). Cabergoline plus lanreotide for ectopic Cushing's syndrome. *N Engl J Med*, 352(23):2457-2458. [PMID 15944436](https://pubmed.ncbi.nlm.nih.gov/15944436/)
66. Leminen R, Ranta S, von Hertzen H, Lahteenmaki P (2003). Pharmacokinetics of 10 mg of mifepristone. *Contraception*. [PMID 14698072](https://pubmed.ncbi.nlm.nih.gov/14698072/)

#### 모델에서의 용도

미페프리스톤은 경쟁적 GR 길항으로 모델링하여(`KI_MIF`,
`OCC` 항) UFC는 낮추지 못하고 ACTH·코르티솔을 올리면서도 혈당·혈압은
개선시키는 SEISMIC의 역설적 소견을 재현합니다. 카버골린은 D2 → ACTH
분비 억제(`EMAX_CAB`/`EC50_CAB`).

## 11. 최신 근거 (Recent evidence)

67. Fleseriu M, Newell-Price J, Pivonello R, et al. (2025). Osilodrostat dose impact on efficacy/safety in Cushing's disease: large, pooled analysis of LINC studies. *Eur J Endocrinol*. [PMID 41052284](https://pubmed.ncbi.nlm.nih.gov/41052284/)
68. Fleseriu M, Auchus RJ, Pivonello R, et al. (2025). Osilodrostat improves blood pressure and glycemic control in patients with Cushing's disease: a pooled analysis of LINC 3 and LINC 4 studies. *Pituitary*. [PMID 39863744](https://pubmed.ncbi.nlm.nih.gov/39863744/)
69. Newell-Price J, Fleseriu M, Pivonello R, et al. (2024). Improved Clinical Outcomes During Long-term Osilodrostat Treatment of Cushing Disease With Normalization of Late-night Salivary Cortisol and Urinary Free Cortisol. *J Endocr Soc*. [PMID 39610378](https://pubmed.ncbi.nlm.nih.gov/39610378/)
70. Zimmermann AC, Dalla Costa MF, Czepielewski MA (2026). Effectiveness and safety of pharmacological treatments for Cushing's disease: An updated systematic review. *Arch Endocrinol Metab*. [PMID 42992517](https://pubmed.ncbi.nlm.nih.gov/42992517/)

---

## 보정 요약 (Calibration summary)

| 보정 대상 | 출처 | 목표값 |
|---|---|---|
| 정상 08:00 혈청 코르티솔 / 자정 타액 코르티솔 | 11, 3 | 8-20 µg/dL / < 4 nmol/L |
| 정상 24 h UFC, 혈장 ACTH | 3, 9 | 10-50 µg/24 h, 10-46 pg/mL |
| 코르티솔 생산률 | 10 | 9-11 mg/day |
| 유리분율의 CBG 포화 상승 | 12, 13, 14 | 5 % → 15-20 % |
| 1 mg DST (정상 억제, 쿠싱 비억제) | 3 | < 1.8 µg/dL / > 1.8 µg/dL |
| 8 mg DST (쿠싱병 억제, 이소성 비억제) | 20, 21, 22 | > 50 % / < 50 % 억제 |
| 파시레오티드 6개월 mUFC 정상화 | 40 | 14.6 % (600 µg), 26.3 % (900 µg) |
| 파시레오티드 고혈당 | 41, 42, 43 | HbA1c 상승 |
| 오실로드로스탯 24주 완전반응, 중앙 용량 | 45 | 53 %, 7.4 mg/day |
| 케토코나졸 UFC 정상화 | 51 | 49.3 % |
| 메티라폰 단기 코르티솔 조절 | 55 | ~75 % |
| 미페프리스톤 혈당/혈압 반응 | 59 | 60 % / 38 % |
| 카버골린 지속 조절 | 64 | 30-40 % |
| 경접형동 수술 관해, 재발 | 34 | 70-90 %, ~20 % |
| 수술 후 부신기능 회복 시간 | 35 | 수개월-1년 |
| 양측 부신절제 후 ACTH 상승 | 36, 37, 38, 39 | Nelson 위험 |
