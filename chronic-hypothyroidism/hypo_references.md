# 만성 갑상선 기능 저하증 (Chronic Hypothyroidism) — 참고문헌 (v2)

> Every PMID below was fetched from PubMed E-utilities on 2026-12-14 and its title compared with the citation
> (`python3 ../scripts/validate_refs.py hypo_references.md`). v1 had 40 entries of which 10 were correct; the
> rest pointed to unrelated papers or carried no PMID. **Role** says how the paper is used in
> `hypo_mrgsolve_model.R`: *fit* = a parameter was fitted to it, *held-out* = the model is checked against it
> without tuning (`hypo_validate.R`), *derive* = a parameter is taken from it directly, *context* = background.

---

## 1. Epidemiology and natural history

1. Chaker L, Bianco AC, Jonklaas J, Peeters RP. Hypothyroidism. *Lancet* 2017;390:1550-1562. [PMID: 28336049](https://pubmed.ncbi.nlm.nih.gov/28336049/) — context
2. Taylor PN, Albrecht D, Scholz A, et al. Global epidemiology of hyperthyroidism and hypothyroidism. *Nat Rev Endocrinol* 2018;14:301-316. [PMID: 29569622](https://pubmed.ncbi.nlm.nih.gov/29569622/) — context
3. Vanderpump MP, Tunbridge WM, French JM, et al. The incidence of thyroid disorders in the community: a twenty-year follow-up of the Whickham Survey. *Clin Endocrinol (Oxf)* 1995;43:55-68. [PMID: 7641412](https://pubmed.ncbi.nlm.nih.gov/7641412/) — **fit** KDES (4.3 %/y, TPOAb+ with raised TSH); **held-out** 2.1 %/y (TPOAb+ alone)
4. Hadlow NC, Rothacker KM, Wardrop R, et al. The relationship between TSH and free T4 in a large population is complex and nonlinear and differs by age and sex. *J Clin Endocrinol Metab* 2013;98:2936-2943. [PMID: 23671314](https://pubmed.ncbi.nlm.nih.gov/23671314/) — context (shape of the TSH-FT4 curve)
5. Hoermann R, Midgley JEM, Larisch R, Dietrich JW. Relational stability of thyroid hormones in euthyroid subjects and patients with autoimmune thyroid disease. *Eur Thyroid J* 2016;5:171-179. [PMID: 27843807](https://pubmed.ncbi.nlm.nih.gov/27843807/) — context

## 2. Autoimmune aetiology (Hashimoto thyroiditis)

6. Dayan CM, Daniels GH. Chronic autoimmune thyroiditis. *N Engl J Med* 1996;335:99-107. [PMID: 8649497](https://pubmed.ncbi.nlm.nih.gov/8649497/) — context
7. Caturegli P, De Remigis A, Rose NR. Hashimoto thyroiditis: clinical and diagnostic criteria. *Autoimmun Rev* 2014;13:391-397. [PMID: 24434360](https://pubmed.ncbi.nlm.nih.gov/24434360/) — context
8. Tomer Y, Huber A. The etiology of autoimmune thyroid disease: a story of genes and environment. *J Autoimmun* 2009;32:231-239. [PMID: 19307103](https://pubmed.ncbi.nlm.nih.gov/19307103/) — context
9. McLachlan SM, Rapoport B. Breaking tolerance to thyroid antigens: changing concepts in thyroid autoimmunity. *Endocr Rev* 2014;35:59-105. [PMID: 24091783](https://pubmed.ncbi.nlm.nih.gov/24091783/) — context
10. Toulis KA, Anastasilakis AD, Tzellos TG, Goulis DG, Kouvelas D. Selenium supplementation in the treatment of Hashimoto's thyroiditis: a systematic review and a meta-analysis. *Thyroid* 2010;20:1163-1173. [PMID: 20883174](https://pubmed.ncbi.nlm.nih.gov/20883174/) — context (why selenium is not modelled as therapy)

## 3. HPT axis and feedback

11. Ortiga-Carvalho TM, Chiamolera MI, Pazos-Moura CC, Wondisford FE. Hypothalamus-pituitary-thyroid axis. *Compr Physiol* 2016;6:1387-1428. [PMID: 27347897](https://pubmed.ncbi.nlm.nih.gov/27347897/) — context
12. Chiamolera MI, Wondisford FE. Minireview: Thyrotropin-releasing hormone and the thyroid hormone feedback mechanism. *Endocrinology* 2009;150:1091-1096. [PMID: 19179434](https://pubmed.ncbi.nlm.nih.gov/19179434/) — context (TRH ceiling CTRH)
13. Larsen PR, Silva JE, Kaplan MM. Relationships between circulating and intracellular thyroid hormones: physiological and clinical implications. *Endocr Rev* 1981;2:87-102. [PMID: 6271545](https://pubmed.ncbi.nlm.nih.gov/6271545/) — derive (T4 pools; central T3 from local T4)
14. Werneck de Castro JP, Fonseca TL, Ueta CB, et al. Differences in hypothalamic type 2 deiodinase ubiquitination explain localized sensitivity to thyroxine. *J Clin Invest* 2015;125:769-781. [PMID: 25555216](https://pubmed.ncbi.nlm.nih.gov/25555216/) — derive (central D2 not ubiquitinated; peripheral D2 is)
15. Dietrich JW, Landgrafe-Mende G, Wiora E, et al. Calculated parameters of thyroid homeostasis: emerging tools for differential diagnosis and clinical research. *Front Endocrinol (Lausanne)* 2016;7:57. [PMID: 27375554](https://pubmed.ncbi.nlm.nih.gov/27375554/) — derive (secretion EC50 DT = 2.75 mIU/L)
16. Leboeuf R, Perron P, Carpentier AC, Verreault J, Langlois MF. L-T3 preparation for whole-body scintigraphy: a randomized-controlled trial. *Clin Endocrinol (Oxf)* 2007;67:839-844. [PMID: 17645577](https://pubmed.ncbi.nlm.nih.gov/17645577/) — **fit** KCAP (TSH > 30 at 17 d after LT4 withdrawal); **held-out** 32 d with an LT3 bridge

## 4. Deiodinases and peripheral metabolism

17. Bianco AC, Salvatore D, Gereben B, Berry MJ, Larsen PR. Biochemistry, cellular and molecular biology, and physiological roles of the iodothyronine selenodeiodinases. *Endocr Rev* 2002;23:38-89. [PMID: 11844744](https://pubmed.ncbi.nlm.nih.gov/11844744/) — derive (T4 disposal split)
18. Bianco AC, Kim BW. Deiodinases: implications of the local control of thyroid hormone action. *J Clin Invest* 2006;116:2571-2579. [PMID: 17016550](https://pubmed.ncbi.nlm.nih.gov/17016550/) — context
19. Gereben B, Zavacki AM, Ribich S, et al. Cellular and molecular basis of deiodinase-regulated thyroid hormone signaling. *Endocr Rev* 2008;29:898-938. [PMID: 18815314](https://pubmed.ncbi.nlm.nih.gov/18815314/) — derive (D2 turnover, ubiquitination)
20. Maia AL, Kim BW, Huang SA, Harney JW, Larsen PR. Type 2 iodothyronine deiodinase is the major source of plasma T3 in euthyroid humans. *J Clin Invest* 2005;115:2524-2533. [PMID: 16127464](https://pubmed.ncbi.nlm.nih.gov/16127464/) — derive (FD2 = 0.6)
21. Abdalla SM, Bianco AC. Defending plasma T3 is a biological priority. *Clin Endocrinol (Oxf)* 2014;81:633-641. [PMID: 25040645](https://pubmed.ncbi.nlm.nih.gov/25040645/) — context
22. Panicker V, Saravanan P, Vaidya B, et al. Common variation in the DIO2 gene predicts baseline psychological well-being and response to combination thyroxine plus triiodothyronine therapy in hypothyroid patients. *J Clin Endocrinol Metab* 2009;94:1623-1629. [PMID: 19190113](https://pubmed.ncbi.nlm.nih.gov/19190113/) — context (D2CAP slider)

## 5. Hormone kinetics and drug PK

23. Nicoloff JT, Low JC, Dussault JH, Fisher DA. Simultaneous measurement of thyroxine and triiodothyronine peripheral turnover kinetics in man. *J Clin Invest* 1972;51:473-483. [PMID: 4110897](https://pubmed.ncbi.nlm.nih.gov/4110897/) — derive (kT3 0.68/d, V 38.4 L); **fit** GT3 (kT3 0.50/d hypothyroid); **held-out** 1.10/d thyrotoxic
24. Pilo A, Iervasi G, Vitek F, et al. Thyroidal and peripheral production of 3,5,3'-triiodothyronine in humans by multicompartmental analysis. *Am J Physiol* 1990;258:E715-E726. [PMID: 2333963](https://pubmed.ncbi.nlm.nih.gov/2333963/) — derive (thyroidal share 20.6 %)
25. Fish LH, Schwartz HL, Cavanaugh J, et al. Replacement dose, metabolism, and bioavailability of levothyroxine in the treatment of hypothyroidism. *N Engl J Med* 1987;316:764-770. [PMID: 3821822](https://pubmed.ncbi.nlm.nih.gov/3821822/) — derive (F = 0.81); **fit** AT4 (TT4 x1.29 at normal TSH); **held-out** TT3
26. Wenzel KW, Kirschsieper HE. Aspects of the absorption of oral L-thyroxine in normal man. *Metabolism* 1977;26:1-8. [PMID: 834138](https://pubmed.ncbi.nlm.nih.gov/834138/) — context (KA4)
27. Blakesley V, Awni W, Locke C, et al. Are bioequivalence studies of levothyroxine sodium formulations in euthyroid volunteers reliable? *Thyroid* 2004;14:191-200. [PMID: 15072701](https://pubmed.ncbi.nlm.nih.gov/15072701/) — **held-out** (600 ug single-dose design; TT4 Tmax)
28. Jonklaas J, Burman KD, Wang H, Latham KR. Single-dose T3 administration: kinetics and effects on biochemical and physiological parameters. *Ther Drug Monit* 2015;37:110-118. [PMID: 24977379](https://pubmed.ncbi.nlm.nih.gov/24977379/) — **fit** KA3 (Tmax 2.5 h); **held-out** TSH nadir, HR lag
29. Santini F, Pinchera A, Marsili A, et al. Lean body mass is a major determinant of levothyroxine dosage in the treatment of thyroid diseases. *J Clin Endocrinol Metab* 2005;90:124-127. [PMID: 15483074](https://pubmed.ncbi.nlm.nih.gov/15483074/) — context (weight scaling)

## 6. Models of the thyroid axis

30. Eisenberg M, Samuels M, DiStefano JJ 3rd. Extensions, validation, and clinical applications of a feedback control system simulator of the hypothalamo-pituitary-thyroid axis. *Thyroid* 2008;18:1071-1085. [PMID: 18844475](https://pubmed.ncbi.nlm.nih.gov/18844475/) — context (THYROSIM; v1 cited this title under a wrong PMID)
31. Eisenberg M, Samuels M, DiStefano JJ 3rd. L-T4 bioequivalence and hormone replacement studies via feedback control simulations. *Thyroid* 2006;16:1279-1292. [PMID: 17199439](https://pubmed.ncbi.nlm.nih.gov/17199439/) — context

## 7. Levothyroxine monotherapy: what normal TSH means

32. Jonklaas J, Davidson B, Bhagat S, Soldin SJ. Triiodothyronine levels in athyreotic individuals during levothyroxine therapy. *JAMA* 2008;299:769-777. [PMID: 18285588](https://pubmed.ncbi.nlm.nih.gov/18285588/) — **fit** KUB (FT4 x1.34, T3 x0.98)
33. Gullo D, Latina A, Frasca F, et al. Levothyroxine monotherapy cannot guarantee euthyroidism in all athyreotic patients. *PLoS One* 2011;6:e22552. [PMID: 21829633](https://pubmed.ncbi.nlm.nih.gov/21829633/) — **held-out** (FT4 up, FT3 down at normal TSH)
34. al-Adsani H, Hoffer LJ, Silva JE. Resting energy expenditure is sensitive to small dose changes in patients on chronic thyroid hormone replacement. *J Clin Endocrinol Metab* 1997;82:1118-1125. [PMID: 9100583](https://pubmed.ncbi.nlm.nih.gov/9100583/) — **fit** GREE (REE -15 %); **held-out** T3 flat (MISS)
35. Biondi B, Fazio S, Carella C, et al. Cardiac effects of long term thyrotropin-suppressive therapy with levothyroxine. *J Clin Endocrinol Metab* 1993;77:334-338. [PMID: 8345037](https://pubmed.ncbi.nlm.nih.gov/8345037/) — **fit** NP (TSH undetectable at 163 ug), GHR (HR 84 vs 70); **held-out** T3 (MISS)

## 8. T4 + T3 combination therapy

36. Bunevicius R, Kazanavicius G, Zalinkevicius R, Prange AJ Jr. Effects of thyroxine as compared with thyroxine plus triiodothyronine in patients with hypothyroidism. *N Engl J Med* 1999;340:424-429. [PMID: 9971866](https://pubmed.ncbi.nlm.nih.gov/9971866/) — **held-out** (FT4, T3, TSH, pulse)
37. Grozinsky-Glasberg S, Fraser A, Nahshoni E, Weizman A, Leibovici L. Thyroxine-triiodothyronine combination therapy versus thyroxine monotherapy for clinical hypothyroidism: meta-analysis of randomized controlled trials. *J Clin Endocrinol Metab* 2006;91:2592-2599. [PMID: 16670166](https://pubmed.ncbi.nlm.nih.gov/16670166/) — context
38. Biondi B, Wartofsky L. Combination treatment with T4 and T3: toward personalized replacement therapy in hypothyroidism? *J Clin Endocrinol Metab* 2012;97:2256-2271. [PMID: 22593590](https://pubmed.ncbi.nlm.nih.gov/22593590/) — context
39. Wiersinga WM, Duntas L, Fadeyev V, Nygaard B, Vanderpump MP. 2012 ETA Guidelines: the use of L-T4 + L-T3 in the treatment of hypothyroidism. *Eur Thyroid J* 2012;1:55-71. [PMID: 24782999](https://pubmed.ncbi.nlm.nih.gov/24782999/) — context

## 9. Absorption, binding and interactions

40. Singh N, Singh PN, Hershman JM. Effect of calcium carbonate on the absorption of levothyroxine. *JAMA* 2000;283:2822-2825. [PMID: 10838651](https://pubmed.ncbi.nlm.nih.gov/10838651/) — **fit** FCA (TSH 1.6 -> 2.7); **held-out** TT4, FT4 (MISS), T3
41. Centanni M, Gargano L, Canettieri G, et al. Thyroxine in goiter, Helicobacter pylori infection, and chronic gastritis. *N Engl J Med* 2006;354:1787-1795. [PMID: 16641395](https://pubmed.ncbi.nlm.nih.gov/16641395/) — derive (gastritis/PPI F x0.78: dose +22-34 %)
42. Arafah BM. Increased need for thyroxine in women with hypothyroidism during estrogen therapy. *N Engl J Med* 2001;344:1743-1749. [PMID: 11396440](https://pubmed.ncbi.nlm.nih.gov/11396440/) — **held-out** (TT4 up: HIT; FT4 x0.82 at 12 wk: MISS)
43. Alexander EK, Marqusee E, Lawrence J, et al. Timing and magnitude of increases in levothyroxine requirements during pregnancy in women with hypothyroidism. *N Engl J Med* 2004;351:241-249. [PMID: 15254282](https://pubmed.ncbi.nlm.nih.gov/15254282/) — context (pregnancy not modelled)

## 10. Cardiovascular, lipid, bone and symptom outcomes

44. Klein I, Ojamaa K. Thyroid hormone and the cardiovascular system. *N Engl J Med* 2001;344:501-509. [PMID: 11172193](https://pubmed.ncbi.nlm.nih.gov/11172193/) — context (cardiac read-outs follow plasma T3)
45. Sawin CT, Geller A, Wolf PA, et al. Low serum thyrotropin concentrations as a risk factor for atrial fibrillation in older persons. *N Engl J Med* 1994;331:1249-1252. [PMID: 7935681](https://pubmed.ncbi.nlm.nih.gov/7935681/) — derive AF0; **fit** BAF (RR 3.1); **held-out** TSH 0.1-0.4 group
46. Flynn RW, Bonellie SR, Jung RT, et al. Serum thyroid-stimulating hormone concentration and morbidity from cardiovascular disease and fractures in patients on long-term thyroxine therapy. *J Clin Endocrinol Metab* 2010;95:186-193. [PMID: 19906785](https://pubmed.ncbi.nlm.nih.gov/19906785/) — context
47. Danese MD, Ladenson PW, Meinert CL, Powe NR. Effect of thyroxine therapy on serum lipoproteins in patients with mild thyroid failure: a quantitative review of the literature. *J Clin Endocrinol Metab* 2000;85:2993-3001. [PMID: 10999775](https://pubmed.ncbi.nlm.nih.gov/10999775/) — **fit** GLDL (LDL -0.26 mmol/L)
48. Vestergaard P, Mosekilde L. Fractures in patients with hyperthyroidism and hypothyroidism: a nationwide follow-up study in 16,249 patients. *Thyroid* 2002;12:411-419. [PMID: 12097203](https://pubmed.ncbi.nlm.nih.gov/12097203/) — context (bone read-out is assumption-labelled)
49. Stott DJ, Rodondi N, Kearney PM, et al. Thyroid hormone therapy for older adults with subclinical hypothyroidism. *N Engl J Med* 2017;376:2534-2544. [PMID: 28402245](https://pubmed.ncbi.nlm.nih.gov/28402245/) — **held-out** (TSH ratio: MISS; symptom difference: MISS by 0.2 points)

## 11. Guidelines

50. Jonklaas J, Bianco AC, Bauer AJ, et al. Guidelines for the treatment of hypothyroidism: prepared by the American Thyroid Association task force on thyroid hormone replacement. *Thyroid* 2014;24:1670-1751. [PMID: 25266247](https://pubmed.ncbi.nlm.nih.gov/25266247/) — **held-out** (1.6 ug/kg replacement; 4-8 wk recheck)
51. Garber JR, Cobin RH, Gharib H, et al. Clinical practice guidelines for hypothyroidism in adults: cosponsored by the American Association of Clinical Endocrinologists and the American Thyroid Association. *Thyroid* 2012;22:1200-1235. [PMID: 22954017](https://pubmed.ncbi.nlm.nih.gov/22954017/) — context
52. Pearce SH, Brabant G, Duntas LH, et al. 2013 ETA guideline: management of subclinical hypothyroidism. *Eur Thyroid J* 2013;2:215-228. [PMID: 24783053](https://pubmed.ncbi.nlm.nih.gov/24783053/) — context

---

> 52 references, all with verified PubMed links · fit 12 · held-out 13 papers · derive 10 · context 22.
