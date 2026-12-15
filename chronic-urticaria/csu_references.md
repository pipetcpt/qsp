# Chronic Spontaneous Urticaria (CSU) QSP Model — References
# 만성 자발성 두드러기 QSP 모델 참고문헌

> **Model**: Chronic Spontaneous Urticaria — mechanistic map + 30-compartment mrgsolve ODE model + Shiny dashboard  
> **Last updated**: 2026-12-15 (model v2.0, routine validation)  
> **Total references**: 60 — every PMID in this file was fetched from PubMed E-utilities and its title compared with the citation (`python3 ../scripts/validate_refs.py csu_references.md`).  
> The v1 reference list (2026-06-24) contained 45 citations of which 34 carried a PMID belonging to an unrelated paper; it was rebuilt from PubMed records.

---

## 1. 정의 · 역학 · 진료지침 (Definition, Epidemiology, Guidelines)

모델의 질환 정의, 중증도 분류(UAS7), 치료 사다리의 근거.

1. Zuberbier T, Abdul Latiff AH, Abuzakouk M, et al. The international EAACI/GA²LEN/EuroGuiDerm/APAAACI guideline for the definition, classification, diagnosis, and management of urticaria. *Allergy. 2022;77:734-766.* [PMID 34536239](https://pubmed.ncbi.nlm.nih.gov/34536239/)
2. Zuberbier T, Ansari ZA, Abdul Latiff AH, et al. The International Guideline for the Definition, Classification, Diagnosis and Management of Urticaria. *Allergy. 2026;81:2582-2632.* [PMID 41649409](https://pubmed.ncbi.nlm.nih.gov/41649409/)
3. Kolkhir P, Bonnekoh H, Metz M, et al. Chronic Spontaneous Urticaria: A Review. *JAMA. 2024;332:1464-1477.* [PMID 39325444](https://pubmed.ncbi.nlm.nih.gov/39325444/)
4. Fricke J, Ávila G, Keller T, et al. Prevalence of chronic urticaria in children and adults across the globe: Systematic review with meta-analysis. *Allergy. 2020;75:423-432.* [PMID 31494963](https://pubmed.ncbi.nlm.nih.gov/31494963/)
5. Gonçalo M, Gimenéz-Arnau A, Al-Ahmad M, et al. The global burden of chronic urticaria for the patient and society. *Br J Dermatol. 2021;184:226-236.* [PMID 32956489](https://pubmed.ncbi.nlm.nih.gov/32956489/)
6. Kozel MM, Mekkes JR, Bossuyt PM, et al. Natural course of physical and chronic urticaria and angioedema in 220 patients. *J Am Acad Dermatol. 2001;45:387-91.* [PMID 11511835](https://pubmed.ncbi.nlm.nih.gov/11511835/)
7. Magerl M, Altrichter S, Borzova E, et al. The definition, diagnostic testing, and management of chronic inducible urticarias - The EAACI/GA(2) LEN/EDF/UNEV consensus recommendations 2016 update and revision. *Allergy. 2016;71:780-802.* [PMID 26991006](https://pubmed.ncbi.nlm.nih.gov/26991006/)

---

## 2. 자가면역 기전 · IgE 자가알레르기 (Autoimmunity and IgE Autoallergy)

모델의 `Drive`(자가반응성 질환 구동)와 `f_ind`(IgE 비의존 비만세포 활성화 비율) 파라미터 근거.

8. Kolkhir P, Church MK, Weller K, et al. Autoimmune chronic spontaneous urticaria: What we know and what we do not know. *J Allergy Clin Immunol. 2017;139:1772-1781.e1.* [PMID 27777182](https://pubmed.ncbi.nlm.nih.gov/27777182/)
9. Kolkhir P, Muñoz M, Asero R, et al. Autoimmune chronic spontaneous urticaria. *J Allergy Clin Immunol. 2022;149:1819-1831.* [PMID 35667749](https://pubmed.ncbi.nlm.nih.gov/35667749/)
10. Kolkhir P, Kovalkova E, Chernov A, et al. Autoimmune Chronic Spontaneous Urticaria Detection with IgG Anti-TPO and Total IgE. *J Allergy Clin Immunol Pract. 2021;9:4138-4146.e8.* [PMID 34363991](https://pubmed.ncbi.nlm.nih.gov/34363991/)
11. Schmetzer O, Lakin E, Topal FA, et al. IL-24 is a common and specific autoantigen of IgE in patients with chronic spontaneous urticaria. *J Allergy Clin Immunol. 2018;142:876-882.* [PMID 29208545](https://pubmed.ncbi.nlm.nih.gov/29208545/)
12. Altrichter S, Peter HJ, Pisarevskaja D, et al. IgE mediated autoallergy against thyroid peroxidase--a novel pathomechanism of chronic spontaneous urticaria?. *PLoS One. 2011;6:e14794.* [PMID 21532759](https://pubmed.ncbi.nlm.nih.gov/21532759/)
13. Kashiwakura J, Okayama Y, Furue M, et al. Most Highly Cytokinergic IgEs Have Polyreactivity to Autoantigens. *Allergy Asthma Immunol Res. 2012;4:332-40.* [PMID 23115729](https://pubmed.ncbi.nlm.nih.gov/23115729/)
14. Kolkhir P, Borzova E, Grattan C, et al. Autoimmune comorbidity in chronic spontaneous urticaria: A systematic review. *Autoimmun Rev. 2017;16:1196-1208.* [PMID 29037900](https://pubmed.ncbi.nlm.nih.gov/29037900/)
15. Altrichter S, Fok JS, Jiao Q, et al. Total IgE as a Marker for Chronic Spontaneous Urticaria. *Allergy Asthma Immunol Res. 2021;13:206-218.* [PMID 33474856](https://pubmed.ncbi.nlm.nih.gov/33474856/)

---

## 3. FcεRI · 비만세포 · 호염기구 (FcεRI, Mast Cells, Basophils)

`Rfree`/`Rarm` 수용체 회전율, `MCact`, `Baso` 구획의 근거. 오말리주맙 투여 시 FcεRI 하향조절과 호염기구 감소증의 회복.

16. Kraft S, Kinet JP. New developments in FcepsilonRI regulation, function and inhibition. *Nat Rev Immunol. 2007;7:365-78.* [PMID 17438574](https://pubmed.ncbi.nlm.nih.gov/17438574/)
17. Gould HJ, Sutton BJ. IgE in allergy and asthma today. *Nat Rev Immunol. 2008;8:205-17.* [PMID 18301424](https://pubmed.ncbi.nlm.nih.gov/18301424/)
18. McNeil BD, Pundir P, Meeker S, et al. Identification of a mast-cell-specific receptor crucial for pseudo-allergic drug reactions. *Nature. 2015;519:237-41.* [PMID 25517090](https://pubmed.ncbi.nlm.nih.gov/25517090/)
19. Siebenhaar F, Magerl M, Peters EM, et al. Mast cell-driven skin inflammation is impaired in the absence of sensory nerves. *J Allergy Clin Immunol. 2008;121:955-61.* [PMID 18158175](https://pubmed.ncbi.nlm.nih.gov/18158175/)
20. Altrichter S, Frischbutter S, Fok JS, et al. The role of eosinophils in chronic spontaneous urticaria. *J Allergy Clin Immunol. 2020;145:1510-1516.* [PMID 32224275](https://pubmed.ncbi.nlm.nih.gov/32224275/)
21. Grattan CE, Dawn G, Gibbs S, et al. Blood basophil numbers in chronic ordinary urticaria and healthy controls: diurnal variation, influence of loratadine and prednisolone and relationship to disease activity. *Clin Exp Allergy. 2003;33:337-41.* [PMID 12614448](https://pubmed.ncbi.nlm.nih.gov/12614448/)
22. Moñino-Romero S, Hackler Y, Okas TL, et al. Positive Basophil Tests Are Linked to High Disease Activity and Other Features of Autoimmune Chronic Spontaneous Urticaria: A Systematic Review. *J Allergy Clin Immunol Pract. 2023;11:2411-2416.* [PMID 37286132](https://pubmed.ncbi.nlm.nih.gov/37286132/)
23. Bartko EA, Elberling J, Blom LH, et al. Elevated, FcεRI-dependent MRGPRX2 expression on basophils in chronic urticaria. *Skin Health Dis. 2023;3:e195.* [PMID 37275407](https://pubmed.ncbi.nlm.nih.gov/37275407/)

---

## 4. 제2형 사이토카인 · 소양감 축 (Type-2 Cytokines and the Itch Axis)

`IL4`/`IL13`/`IL31`/`IL33` 구획과 H1 비의존 소양감(`i31_HSS`) 가중치의 근거.

24. Sonkoly E, Muller A, Lauerma AI, et al. IL-31: a new link between T cells and pruritus in atopic skin inflammation. *J Allergy Clin Immunol. 2006;117:411-7.* [PMID 16461142](https://pubmed.ncbi.nlm.nih.gov/16461142/)
25. Cevikbas F, Wang X, Akiyama T, et al. A sensory neuron-expressed IL-31 receptor mediates T helper cell-dependent itch: Involvement of TRPV1 and TRPA1. *J Allergy Clin Immunol. 2014;133:448-60.* [PMID 24373353](https://pubmed.ncbi.nlm.nih.gov/24373353/)
26. Cayrol C, Girard JP. Interleukin-33 (IL-33): A nuclear cytokine from the IL-1 family. *Immunol Rev. 2018;281:154-168.* [PMID 29247993](https://pubmed.ncbi.nlm.nih.gov/29247993/)
27. Kabata H, Moro K, Fukunaga K, et al. Thymic stromal lymphopoietin induces corticosteroid resistance in natural helper cells during airway inflammation. *Nat Commun. 2013;4:2675.* [PMID 24157859](https://pubmed.ncbi.nlm.nih.gov/24157859/)

---

## 5. H1-항히스타민제 (H1-Antihistamines)

세티리진 PK, `Emax_AH`/`EC50_AH`, 4배 증량(updosing) 시나리오의 근거.

28. Simons FE, Simons KJ. H1 antihistamines: current status and future directions. *World Allergy Organ J. 2008;1:145-55.* [PMID 23282578](https://pubmed.ncbi.nlm.nih.gov/23282578/)
29. Guillén-Aguinaga S, Jáuregui Presa I, Aguinaga-Ontoso E, et al. Updosing nonsedating antihistamines in patients with chronic spontaneous urticaria: a systematic review and meta-analysis. *Br J Dermatol. 2016;175:1153-1165.* [PMID 27237730](https://pubmed.ncbi.nlm.nih.gov/27237730/)
30. Iriarte Sotés P, Armisén M, Usero-Bárcena T, et al. Efficacy and Safety of Up-dosing Antihistamines in Chronic Spontaneous Urticaria: A Systematic Review of the Literature. *J Investig Allergol Clin Immunol. 2021;31:282-291.* [PMID 33030434](https://pubmed.ncbi.nlm.nih.gov/33030434/)

---

## 6. 오말리주맙 — 임상시험 (Omalizumab: Clinical Trials)

모델 보정의 1차 표적. ASTERIA I/II·GLACIAL의 기저 UAS7 ~31, 12주 위약 -8, 300 mg -21.7.

31. Maurer M, Rosén K, Hsieh HJ, et al. Omalizumab for the treatment of chronic idiopathic or spontaneous urticaria. *N Engl J Med. 2013;368:924-35.* [PMID 23432142](https://pubmed.ncbi.nlm.nih.gov/23432142/)
32. Saini SS, Bindslev-Jensen C, Maurer M, et al. Efficacy and safety of omalizumab in patients with chronic idiopathic/spontaneous urticaria who remain symptomatic on H1 antihistamines: a randomized, placebo-controlled study. *J Invest Dermatol. 2015;135:67-75.* [PMID 25046337](https://pubmed.ncbi.nlm.nih.gov/25046337/)
33. Kaplan A, Ledford D, Ashby M, et al. Omalizumab in patients with symptomatic chronic idiopathic/spontaneous urticaria despite standard combination therapy. *J Allergy Clin Immunol. 2013;132:101-9.* [PMID 23810097](https://pubmed.ncbi.nlm.nih.gov/23810097/)
34. Zhao ZT, Ji CM, Yu WJ, et al. Omalizumab for the treatment of chronic spontaneous urticaria: A meta-analysis of randomized clinical trials. *J Allergy Clin Immunol. 2016;137:1742-1750.e4.* [PMID 27040372](https://pubmed.ncbi.nlm.nih.gov/27040372/)
35. Magerl M, Staubach P, Altrichter S, et al. Effective treatment of therapy-resistant chronic spontaneous urticaria with omalizumab. *J Allergy Clin Immunol. 2010;126:665-6.* [PMID 20673981](https://pubmed.ncbi.nlm.nih.gov/20673981/)
36. Casale TB, Bernstein JA, Maurer M, et al. Similar Efficacy with Omalizumab in Chronic Idiopathic/Spontaneous Urticaria Despite Different Background Therapy. *J Allergy Clin Immunol Pract. 2015;3:743-50.e1.* [PMID 26054553](https://pubmed.ncbi.nlm.nih.gov/26054553/)

---

## 7. 오말리주맙 — 기전 및 PK/PD (Omalizumab: Mechanism and PK/PD)

오말리주맙 CL 0.18 L/day, t1/2 ~25일, 유리 IgE >90% 억제, 총 IgE 3~5배 상승, FcεRI <20%의 근거.

37. Chang TW, Chen C, Lin CJ, et al. The potential pharmacologic mechanisms of omalizumab in patients with chronic spontaneous urticaria. *J Allergy Clin Immunol. 2015;135:337-42.* [PMID 24948369](https://pubmed.ncbi.nlm.nih.gov/24948369/)
38. Metz M, Staubach P, Bauer A, et al. Clinical efficacy of omalizumab in chronic spontaneous urticaria is associated with a reduction of FcεRI-positive cells in the skin. *Theranostics. 2017;7:1266-1276.* [PMID 28435464](https://pubmed.ncbi.nlm.nih.gov/28435464/)
39. Metz M, Torene R, Kaiser S, et al. Omalizumab normalizes the gene expression signature of lesional skin in patients with chronic spontaneous urticaria: A randomized, double-blind, placebo-controlled study. *Allergy. 2019;74:141-151.* [PMID 29974963](https://pubmed.ncbi.nlm.nih.gov/29974963/)
40. Lowe PJ, Tannenbaum S, Gautier A, et al. Relationship between omalizumab pharmacokinetics, IgE pharmacodynamics and symptoms in patients with severe persistent allergic (IgE-mediated) asthma. *Br J Clin Pharmacol. 2009;68:61-76.* [PMID 19660004](https://pubmed.ncbi.nlm.nih.gov/19660004/)
41. Lowe PJ, Renard D. Omalizumab decreases IgE production in patients with allergic (IgE-mediated) asthma; PKPD analysis of a biomarker, total IgE. *Br J Clin Pharmacol. 2011;72:306-20.* [PMID 21392073](https://pubmed.ncbi.nlm.nih.gov/21392073/)
42. Hayashi N, Tsukamoto Y, Sallas WM, et al. A mechanism-based binding model for the population pharmacokinetics and pharmacodynamics of omalizumab. *Br J Clin Pharmacol. 2007;63:548-61.* [PMID 17096680](https://pubmed.ncbi.nlm.nih.gov/17096680/)
43. Mager DE, Jusko WJ. General pharmacokinetic model for drugs exhibiting target-mediated drug disposition. *J Pharmacokinet Pharmacodyn. 2001;28:507-32.* [PMID 11999290](https://pubmed.ncbi.nlm.nih.gov/11999290/)
44. Maurer M, Giménez-Arnau AM, Sussman G, et al. Ligelizumab for Chronic Spontaneous Urticaria. *N Engl J Med. 2019;381:1321-1332.* [PMID 31577874](https://pubmed.ncbi.nlm.nih.gov/31577874/)

---

## 8. 두필루맙 (Dupilumab, Anti-IL-4Rα)

CUPID A/B — 24주 ΔUAS7 -20.5 (위약 -12.0). 모델의 IL-4Rα 신호 차단 경로 보정 근거.

45. Maurer M, Casale TB, Saini SS, et al. Dupilumab in patients with chronic spontaneous urticaria (LIBERTY-CSU CUPID): Two randomized, double-blind, placebo-controlled, phase 3 trials. *J Allergy Clin Immunol. 2024;154:184-194.* [PMID 38431226](https://pubmed.ncbi.nlm.nih.gov/38431226/)
46. Casale TB, Saini SS, Ben-Shoshan M, et al. Dupilumab in Patients With Chronic Spontaneous Urticaria: Phase 3 LIBERTY-CSU CUPID Randomized Clinical Trials. *JAMA Dermatol. 2026;162:350-358.* [PMID 41706458](https://pubmed.ncbi.nlm.nih.gov/41706458/)
47. Maurer M, Casale TB, Saini SS, et al. Dupilumab Reduces Urticaria Activity, Itch, and Hives in Patients with Chronic Spontaneous Urticaria Regardless of Baseline Serum Immunoglobulin E Levels. *Dermatol Ther (Heidelb). 2024;14:2427-2441.* [PMID 39066978](https://pubmed.ncbi.nlm.nih.gov/39066978/)

---

## 9. BTK 억제제 (BTK Inhibitors)

REMIX-1/2 — 12주 ΔUAS7 -20.0. 모델의 공유결합성 BTK 점유(`BTKocc`) 구획 근거.

48. Metz M, Giménez-Arnau A, Hide M, et al. Remibrutinib in Chronic Spontaneous Urticaria. *N Engl J Med. 2025;392:984-994.* [PMID 40043237](https://pubmed.ncbi.nlm.nih.gov/40043237/)
49. Maurer M, Berger W, Giménez-Arnau A, et al. Remibrutinib, a novel BTK inhibitor, demonstrates promising efficacy and safety in chronic spontaneous urticaria. *J Allergy Clin Immunol. 2022;150:1498-1506.e2.* [PMID 36096203](https://pubmed.ncbi.nlm.nih.gov/36096203/)
50. Dispenza MC, Krier-Burris RA, Chhiba KD, et al. Bruton's tyrosine kinase inhibition effectively protects against human IgE-mediated anaphylaxis. *J Clin Invest. 2020;130:4759-4770.* [PMID 32484802](https://pubmed.ncbi.nlm.nih.gov/32484802/)

---

## 10. 사이클로스포린 및 기타 전신요법 (Ciclosporin and Other Systemic Therapy)

`Emax_CSA` 보정 근거.

51. Kulthanan K, Chaweekulrat P, Komoltri C, et al. Cyclosporine for Chronic Spontaneous Urticaria: A Meta-Analysis and Systematic Review. *J Allergy Clin Immunol Pract. 2018;6:586-599.* [PMID 28916431](https://pubmed.ncbi.nlm.nih.gov/28916431/)

---

## 11. 평가도구 (Outcome Measures: UAS7, UCT)

`ISS`/`HSS` 구획과 UAS7 = 7 x (ISS + HSS), 조절 기준 UAS7 <= 6의 근거.

52. Hawro T, Ohanyan T, Schoepke N, et al. The Urticaria Activity Score-Validity, Reliability, and Responsiveness. *J Allergy Clin Immunol Pract. 2018;6:1185-1190.e1.* [PMID 29128337](https://pubmed.ncbi.nlm.nih.gov/29128337/)
53. Młynek A, Zalewska-Janowska A, Martus P, et al. How to assess disease activity in patients with chronic urticaria?. *Allergy. 2008;63:777-80.* [PMID 18445192](https://pubmed.ncbi.nlm.nih.gov/18445192/)
54. Weller K, Groffik A, Church MK, et al. Development and validation of the Urticaria Control Test: a patient-reported outcome instrument for assessing urticaria control. *J Allergy Clin Immunol. 2014;133:1365-72, 1372.e1-6.* [PMID 24522090](https://pubmed.ncbi.nlm.nih.gov/24522090/)

---

## 12. 바이오마커 (Biomarkers)

`Ddim`(D-dimer), CRP, 기저 IgE에 따른 치료반응 예측 — 대시보드 바이오마커 탭의 근거.

55. Takahagi S, Mihara S, Iwamoto K, et al. Coagulation/fibrinolysis and inflammation markers are associated with disease activity in patients with chronic urticaria. *Allergy. 2010;65:649-56.* [PMID 19845571](https://pubmed.ncbi.nlm.nih.gov/19845571/)
56. Takeda T, Sakurai Y, Takahagi S, et al. Increase of coagulation potential in chronic spontaneous urticaria. *Allergy. 2011;66:428-33.* [PMID 21083568](https://pubmed.ncbi.nlm.nih.gov/21083568/)
57. Kolkhir P, Altrichter S, Hawro T, et al. C-reactive protein is linked to disease activity, impact, and response to treatment in patients with chronic spontaneous urticaria. *Allergy. 2018;73:940-948.* [PMID 29130488](https://pubmed.ncbi.nlm.nih.gov/29130488/)
58. Ensina LF, Brandão L, Arruda LK, et al. IgE as a predictor to omalizumab response in patients with chronic spontaneous urticaria. *Front Allergy. 2024;5:1451296.* [PMID 39917427](https://pubmed.ncbi.nlm.nih.gov/39917427/)

---

## 13. QSP 모델링 방법론 (QSP Modelling Methodology)

모델 구조·보정 전략의 방법론적 근거.

59. Musante CJ, Ramanujan S, Schmidt BJ, et al. Quantitative Systems Pharmacology: A Case for Disease Models. *Clin Pharmacol Ther. 2017;101:24-27.* [PMID 27709613](https://pubmed.ncbi.nlm.nih.gov/27709613/)
60. Agoram BM. Use of pharmacokinetic/ pharmacodynamic modelling for starting dose selection in first-in-human trials of high-risk biologics. *Br J Clin Pharmacol. 2009;67:153-60.* [PMID 19076987](https://pubmed.ncbi.nlm.nih.gov/19076987/)

---

*본 참고문헌은 교육·연구 목적의 QSP 모델을 위한 것이며, 실제 임상 의사결정의 근거로 사용할 수 없습니다.*
