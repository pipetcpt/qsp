# Bronchial Asthma QSP Model — References
# 기관지 천식 QSP 모델 — 참고문헌

**Model:** `ba_mrgsolve_model.R` v2.0 (rebuilt 2026-12-13, scheduled validation routine)
**Total references:** 58, every PMID checked against PubMed E-utilities with `python3 scripts/validate_refs.py bronchial-asthma/ba_references.md`.
Each entry states what it supports in the model (parameter tag `[LIT]`, fitted target `C*`, PK check `P*`, held-out check `H*`/`B*`).

v1 listed 42 references, of which only 17 had a correct PMID; 25 pointed to unrelated records (e.g. CALIMA → a quantum-chemistry paper, SIROCCO → baseball batting, the GINA strategy → radon in natural gas) or to non-existent ones (a "QSP model of the eosinophil life cycle" and "NONMEM Users Guides" with an invented PMID).

---

## 1. Pathophysiology and type-2 immunology

1. Lambrecht BN, Hammad H. The immunology of asthma. *Nat Immunol.* 2015;16:45-56. — map structure (epithelium → DC/ILC2 → Th2).
   <https://pubmed.ncbi.nlm.nih.gov/25521684/>
2. Fahy JV. Type 2 inflammation in asthma — present in most, absent in many. *Nat Rev Immunol.* 2015;15:57-65. — type-2 share of risk (fT2) concept.
   <https://pubmed.ncbi.nlm.nih.gov/25534623/>
3. Holgate ST. The airway epithelium is central to the pathogenesis of asthma. *Allergol Int.* 2008;57:1-10. — epithelial alarmin layer (TSLP state).
   <https://pubmed.ncbi.nlm.nih.gov/18209502/>
4. Wenzel SE. Asthma phenotypes: the evolution from clinical to molecular approaches. *Nat Med.* 2012;18:716-725. — T2-high / T2-low structure of the hazard.
   <https://pubmed.ncbi.nlm.nih.gov/22561835/>
5. Haldar P, Pavord ID, Shaw DE, et al. Cluster analysis and clinical asthma phenotypes. *Am J Respir Crit Care Med.* 2008;178:218-224. — eosinophilic vs non-eosinophilic phenotypes.
   <https://pubmed.ncbi.nlm.nih.gov/18480428/>
6. Pavord ID, Beasley R, Agusti A, et al. After asthma: redefining airways diseases. *Lancet.* 2018;391:350-400. — treatable traits; eosinophils and FeNO as risk markers.
   <https://pubmed.ncbi.nlm.nih.gov/28911920/>
7. Chung KF, Wenzel SE, Brozek JL, et al. International ERS/ATS guidelines on definition, evaluation and treatment of severe asthma. *Eur Respir J.* 2014;43:343-373. — severe-asthma population (high-dose ICS/LABA background).
   <https://pubmed.ncbi.nlm.nih.gov/24337046/>
8. Bateman ED, Hurd SS, Barnes PJ, et al. Global strategy for asthma management and prevention: GINA executive summary. *Eur Respir J.* 2008;31:143-178. — background therapy steps; ICS withdrawal (F4).
   <https://pubmed.ncbi.nlm.nih.gov/18166595/>
9. Robinson DS, Hamid Q, Ying S, et al. Predominant TH2-like bronchoalveolar T-lymphocyte population in atopic asthma. *N Engl J Med.* 1992;326:298-304. — TH2 state.
   <https://pubmed.ncbi.nlm.nih.gov/1530827/>
10. Chang YJ, Kim HY, Albacker LA, et al. Innate lymphoid cells mediate influenza-induced airway hyper-reactivity independently of adaptive immunity. *Nat Immunol.* 2011;12:631-638. — ILC2 lumped into the TH2 state.
    <https://pubmed.ncbi.nlm.nih.gov/21623379/>
11. Cayrol C, Girard JP. IL-33: an alarmin cytokine with crucial roles in innate immunity, inflammation and allergy. *Curr Opin Immunol.* 2014;31:31-37. — alarmin layer (map only).
    <https://pubmed.ncbi.nlm.nih.gov/25278425/>
12. Dunican EM, Elicker BM, Gierada DS, et al. Mucus plugs in patients with asthma linked to eosinophilia and airflow obstruction. *J Clin Invest.* 2018;128:997-1009. — MUC state driven by IL-13 and eosinophils; MUC → FEV1.
    <https://pubmed.ncbi.nlm.nih.gov/29400693/>
13. Gould HJ, Sutton BJ. IgE in allergy and asthma today. *Nat Rev Immunol.* 2008;8:205-217. — IgE / FcεRI layer.
    <https://pubmed.ncbi.nlm.nih.gov/18301424/>
14. Prussin C, Griffith DT, Boesel KM, et al. Omalizumab treatment downregulates dendritic cell FcεRI expression. *J Allergy Clin Immunol.* 2003;112:1147-1154. — FcεRI follows free IgE (FCE state, KFE).
    <https://pubmed.ncbi.nlm.nih.gov/14657874/>

## 2. Eosinophil biology and kinetics

15. Rothenberg ME, Hogan SP. The eosinophil. *Annu Rev Immunol.* 2006;24:147-174. — IL-5-driven eosinopoiesis, eotaxin recruitment, survival.
    <https://pubmed.ncbi.nlm.nih.gov/16551246/>
16. Bousquet J, Chanez P, Lacoste JY, et al. Eosinophilic inflammation in asthma. *N Engl J Med.* 1990;323:1033-1039. — airway eosinophils track severity.
    <https://pubmed.ncbi.nlm.nih.gov/2215562/>
17. Farahi N, Singh NR, Heard S, et al. Use of 111-indium-labeled autologous eosinophils to establish the in vivo kinetics of human eosinophils in healthy subjects. *Blood.* 2012;120:4068-4071. — [LIT] blood eosinophil exit KB (intravascular t½ ~25 h).
    <https://pubmed.ncbi.nlm.nih.gov/22993388/>
18. Menzies-Gow A, Flood-Page P, Sehmi R, et al. Anti-IL-5 (mepolizumab) therapy induces bone marrow eosinophil maturational arrest and decreases eosinophil progenitors in the bronchial mucosa of atopic asthmatics. *J Allergy Clin Immunol.* 2003;111:714-719. — EOP state; in-situ airway supply (FBL).
    <https://pubmed.ncbi.nlm.nih.gov/12704348/>
19. Flood-Page PT, Menzies-Gow AN, Kay AB, Robinson DS. Eosinophil's role remains uncertain as anti-interleukin-5 only partially depletes numbers in asthmatic airway. *Am J Respir Crit Care Med.* 2003;167:199-204. — check B2 (mucosal eosinophils −55 % with anti-IL-5).
    <https://pubmed.ncbi.nlm.nih.gov/12406833/>
20. Kolbeck R, Kozhich A, Koike M, et al. MEDI-563, a humanized anti-IL-5 receptor α mAb with enhanced antibody-dependent cell-mediated cytotoxicity function. *J Allergy Clin Immunol.* 2010;125:1344-1353. — benralizumab ADCC (KADB, KADT, KADP).
    <https://pubmed.ncbi.nlm.nih.gov/20513525/>
21. Laviolette M, Gossage DL, Gauvreau G, et al. Effects of benralizumab on airway eosinophils in asthmatic patients with sputum eosinophilia. *J Allergy Clin Immunol.* 2013;132:1086-1096. — checks B1, B3 (blood depletion; airway mucosal eosinophils −96 %).
    <https://pubmed.ncbi.nlm.nih.gov/23866823/>
22. Moran AM, Ramakrishnan S, Borg CA, et al. Blood eosinophil depletion with mepolizumab, benralizumab, and prednisolone in eosinophilic asthma. *Am J Respir Crit Care Med.* 2020;202:1314-1316. — mepolizumab partial vs benralizumab complete blood depletion.
    <https://pubmed.ncbi.nlm.nih.gov/32584603/>
23. Price DB, Rigazio A, Campbell JD, et al. Blood eosinophil count and prospective annual asthma disease burden: a UK cohort study. *Lancet Respir Med.* 2015;3:849-858. — exacerbation risk rises with blood eosinophils (fT2).
    <https://pubmed.ncbi.nlm.nih.gov/26493938/>

## 3. Anti-IL-5 trials (mepolizumab)

24. Pavord ID, Korn S, Howarth P, et al. Mepolizumab for severe eosinophilic asthma (DREAM): a multicentre, double-blind, placebo-controlled trial. *Lancet.* 2012;380:651-659. — checks H2, H3 (75/250/750 mg IV, flat dose-response).
    <https://pubmed.ncbi.nlm.nih.gov/22901886/>
25. Ortega HG, Liu MC, Pavord ID, et al. Mepolizumab treatment in patients with severe eosinophilic asthma. *N Engl J Med.* 2014;371:1198-1207. — fitted C1 (eosinophils −86 %), C2 (rate ratio 0.47); held-out H1 (IV 0.53), H18 (FEV1 +98 mL).
    <https://pubmed.ncbi.nlm.nih.gov/25199059/>
26. Bel EH, Wenzel SE, Thompson PJ, et al. Oral glucocorticoid-sparing effect of mepolizumab in eosinophilic asthma. *N Engl J Med.* 2014;371:1189-1197. — SIRIUS (OCS sparing; not modelled).
    <https://pubmed.ncbi.nlm.nih.gov/25199060/>
27. Ortega HG, Yancey SW, Mayer B, et al. Severe eosinophilic asthma treated with mepolizumab stratified by baseline eosinophil thresholds: a secondary analysis of the DREAM and MENSA studies. *Lancet Respir Med.* 2016;4:549-556. — checks H8, H9 (eosinophil strata).
    <https://pubmed.ncbi.nlm.nih.gov/27177493/>
28. Haldar P, Brightling CE, Hargadon B, et al. Mepolizumab and exacerbations of refractory eosinophilic asthma. *N Engl J Med.* 2009;360:973-984. — check B8 (FeNO unchanged by anti-IL-5).
    <https://pubmed.ncbi.nlm.nih.gov/19264686/>
29. Farne HA, Wilson A, Powell C, Bax L, Milan SJ. Anti-IL5 therapies for asthma. *Cochrane Database Syst Rev.* 2017;9:CD010834. — class effect size for anti-IL-5/IL-5Rα.
    <https://pubmed.ncbi.nlm.nih.gov/28933516/>

## 4. Anti-IL-5Rα trials (benralizumab)

30. Bleecker ER, FitzGerald JM, Chanez P, et al. Efficacy and safety of benralizumab for patients with severe asthma uncontrolled with high-dosage inhaled corticosteroids and long-acting β2-agonists (SIROCCO). *Lancet.* 2016;388:2115-2127. — checks H4, H5, H19.
    <https://pubmed.ncbi.nlm.nih.gov/27609408/>
31. FitzGerald JM, Bleecker ER, Nair P, et al. Benralizumab, an anti-interleukin-5 receptor α monoclonal antibody, as add-on treatment for patients with severe, uncontrolled, eosinophilic asthma (CALIMA). *Lancet.* 2016;388:2128-2141. — checks H6, H7, H20.
    <https://pubmed.ncbi.nlm.nih.gov/27609406/>
32. Nair P, Wenzel S, Rabe KF, et al. Oral glucocorticoid-sparing effect of benralizumab in severe asthma. *N Engl J Med.* 2017;376:2448-2458. — ZONDA (OCS sparing; not modelled).
    <https://pubmed.ncbi.nlm.nih.gov/28530840/>
33. FitzGerald JM, Bleecker ER, Menzies-Gow A, et al. Predictors of enhanced response with benralizumab for patients with severe asthma: pooled analysis of the SIROCCO and CALIMA studies. *Lancet Respir Med.* 2018;6:51-64. — check B9 (FeNO not reduced); response rises with eosinophils.
    <https://pubmed.ncbi.nlm.nih.gov/28919200/>

## 5. Anti-IL-4Rα trials (dupilumab)

34. Wenzel S, Ford L, Pearlman D, et al. Dupilumab in persistent asthma with elevated eosinophil levels. *N Engl J Med.* 2013;368:2455-2466. — FeNO and IgE fall; transient eosinophil rise.
    <https://pubmed.ncbi.nlm.nih.gov/23688323/>
35. Wenzel S, Castro M, Corren J, et al. Dupilumab efficacy and safety in adults with uncontrolled persistent asthma despite use of medium-to-high-dose inhaled corticosteroids plus a long-acting β2 agonist. *Lancet.* 2016;388:31-44. — phase 2b dose-ranging (200 vs 300 mg similar).
    <https://pubmed.ncbi.nlm.nih.gov/27130691/>
36. Castro M, Corren J, Pavord ID, et al. Dupilumab efficacy and safety in moderate-to-severe uncontrolled asthma. *N Engl J Med.* 2018;378:2486-2496. — QUEST: fitted C3 (rate ratio 0.54), C6 (FEV1 +130 mL); held-out H10, H11, H22, B4–B7.
    <https://pubmed.ncbi.nlm.nih.gov/29782217/>
37. Rabe KF, Nair P, Brusselle G, et al. Efficacy and safety of dupilumab in glucocorticoid-dependent severe asthma. *N Engl J Med.* 2018;378:2475-2485. — VENTURE (OCS sparing; not modelled).
    <https://pubmed.ncbi.nlm.nih.gov/29782224/>
38. Pavord ID, et al. Transient early blood eosinophil increases do not affect dupilumab's long-term efficacy in patients with moderate-to-severe asthma. *J Allergy Clin Immunol.* 2026;157:363-373. — check B5 (eosinophils return toward baseline).
    <https://pubmed.ncbi.nlm.nih.gov/41242639/>

## 6. Anti-TSLP trials (tezepelumab)

39. Gauvreau GM, O'Byrne PM, Boulet LP, et al. Effects of an anti-TSLP antibody on allergen-induced asthmatic responses. *N Engl J Med.* 2014;370:2102-2110. — TSLP upstream of eosinophils and FeNO (AT).
    <https://pubmed.ncbi.nlm.nih.gov/24846652/>
40. Corren J, Parnes JR, Wang L, et al. Tezepelumab in adults with uncontrolled asthma. *N Engl J Med.* 2017;377:936-946. — PATHWAY: check H15 (flat 70–280 mg dose-response).
    <https://pubmed.ncbi.nlm.nih.gov/28877011/>
41. Menzies-Gow A, Corren J, Bourdin A, et al. Tezepelumab in adults and adolescents with severe, uncontrolled asthma. *N Engl J Med.* 2021;384:1800-1809. — NAVIGATOR: fitted C4 (rate ratio 0.44); held-out H12–H14, H21, B10, B11.
    <https://pubmed.ncbi.nlm.nih.gov/33979488/>
42. Diver S, Khalfaoui L, Emson C, et al. Effect of tezepelumab on airway inflammatory cells, remodelling, and hyperresponsiveness in patients with moderate-to-severe uncontrolled asthma (CASCADE). *Lancet Respir Med.* 2021;9:1299-1312. — check B12 (airway submucosal eosinophils).
    <https://pubmed.ncbi.nlm.nih.gov/34256031/>
43. Corren J, Pham TH, Garcia Gil E, et al. Baseline type 2 biomarker levels and response to tezepelumab in severe asthma. *Allergy.* 2022;77:1786-1796. — biomarker falls (eosinophils, FeNO).
    <https://pubmed.ncbi.nlm.nih.gov/34913186/>

## 7. Anti-IgE trials (omalizumab)

44. Humbert M, Beasley R, Ayres J, et al. Benefits of omalizumab as add-on therapy in patients with severe persistent asthma who are inadequately controlled despite best available therapy (GINA 2002 step 4 treatment): INNOVATE. *Allergy.* 2005;60:309-316. — fitted C5 (rate ratio 0.74).
    <https://pubmed.ncbi.nlm.nih.gov/15679715/>
45. Hanania NA, Alpan O, Hamilos DL, et al. Omalizumab in severe allergic asthma inadequately controlled with standard therapy: a randomized trial. *Ann Intern Med.* 2011;154:573-582. — EXTRA (rate ratio 0.75).
    <https://pubmed.ncbi.nlm.nih.gov/21536936/>
46. Hanania NA, Wenzel S, Rosén K, et al. Exploring the effects of omalizumab in allergic asthma: an analysis of biomarkers in the EXTRA study. *Am J Respir Crit Care Med.* 2013;187:804-811. — checks H16, H17 (FeNO and eosinophil strata).
    <https://pubmed.ncbi.nlm.nih.gov/23471469/>
47. Busse WW, Morgan WJ, Gergen PJ, et al. Randomized trial of omalizumab (anti-IgE) for asthma in inner-city children. *N Engl J Med.* 2011;364:1005-1015. — ICATA (seasonal exacerbations; not modelled).
    <https://pubmed.ncbi.nlm.nih.gov/21410369/>

## 8. Pharmacokinetics and inhaled corticosteroid dose-response

48. Smith DA, Minthorn EA, Beerahee M. Pharmacokinetics and pharmacodynamics of mepolizumab, an anti-interleukin-5 monoclonal antibody. *Clin Pharmacokinet.* 2011;50:215-227. — [LIT] mepolizumab PK and IC50M; checks P1, P2.
    <https://pubmed.ncbi.nlm.nih.gov/21348536/>
49. Wang B, Yan L, Yao Z, Roskos LK. Population pharmacokinetics and pharmacodynamics of benralizumab in healthy volunteers and patients with asthma. *CPT Pharmacometrics Syst Pharmacol.* 2017;6:249-257. — [LIT] benralizumab PK; check P3.
    <https://pubmed.ncbi.nlm.nih.gov/28109128/>
50. Kovalenko P, DiCioccio AT, Davis JD, et al. Exploratory population PK analysis of dupilumab, a fully human monoclonal antibody against IL-4Rα, in atopic dermatitis patients and normal volunteers. *CPT Pharmacometrics Syst Pharmacol.* 2016;5:617-624. — [LIT] dupilumab linear + Michaelis-Menten PK (KAD, FD, VMD, KMD); checks P4, P5.
    <https://pubmed.ncbi.nlm.nih.gov/27778477/>
51. Zheng Y, Abuqayyas L, Megally A, et al. Population pharmacokinetic modeling and exposure-efficacy and body weight-response analyses for tezepelumab in patients with severe, uncontrolled asthma. *J Clin Pharmacol.* 2024;64:908-921. — [LIT] tezepelumab PK; check P6.
    <https://pubmed.ncbi.nlm.nih.gov/38632826/>
52. Hayashi N, Tsukamoto Y, Sallas WM, Lowe PJ. A mechanism-based binding model for the population pharmacokinetics and pharmacodynamics of omalizumab. *Br J Clin Pharmacol.* 2007;63:548-561. — [LIT] omalizumab–IgE binding (KD_OI, complex clearance); checks P7–P9, S6.
    <https://pubmed.ncbi.nlm.nih.gov/17096680/>
53. Lowe PJ, Tannenbaum S, Gautier A, Jimenez P. Relationship between omalizumab pharmacokinetics, IgE pharmacodynamics and symptoms in patients with severe persistent allergic (IgE-mediated) asthma. *Br J Clin Pharmacol.* 2009;68:61-76. — free IgE suppression target (P9).
    <https://pubmed.ncbi.nlm.nih.gov/19660004/>
54. Masoli M, Holt S, Weatherall M, Beasley R. Clinical dose-response relationship of fluticasone propionate in adults with asthma. *Thorax.* 2004;59:16-20. — [LIT] ICS ED50 (80–90 % of maximum at 100–250 µg/d FP).
    <https://pubmed.ncbi.nlm.nih.gov/14694240/>
55. Kharitonov SA, Donnelly LE, Montuschi P, et al. Dose-dependent onset and cessation of action of inhaled budesonide on exhaled nitric oxide and symptoms in mild asthma. *Thorax.* 2002;57:889-896. — check B13 (FeNO fall on starting ICS); KICS.
    <https://pubmed.ncbi.nlm.nih.gov/12324677/>
56. Jatakanon A, Kharitonov S, Lim S, Barnes PJ. Effect of differing doses of inhaled budesonide on markers of airway inflammation in patients with mild asthma. *Thorax.* 1999;54:108-114. — check B13.
    <https://pubmed.ncbi.nlm.nih.gov/10325913/>
57. Barnes PJ. Glucocorticosteroids: current and future directions. *Br J Pharmacol.* 2011;163:29-43. — GR trans-repression of Th2 cytokines, TSLP and iNOS (IMX_TH, IMX_TS, IMX_NO).
    <https://pubmed.ncbi.nlm.nih.gov/21198556/>
58. Dweik RA, Boggs PB, Erzurum SC, et al. An official ATS clinical practice guideline: interpretation of exhaled nitric oxide levels (FENO) for clinical applications. *Am J Respir Crit Care Med.* 2011;184:602-615. — FeNO thresholds; FENO state.
    <https://pubmed.ncbi.nlm.nih.gov/21885636/>

---
Label values used (not on PubMed): Nucala (mepolizumab) t½ 16–22 d, Tmax 4–8 d; Fasenra (benralizumab); Dupixent (dupilumab) steady-state troughs; Tezspire (tezepelumab) t½ ~26 d, F 77 %; Xolair (omalizumab) F 62 %, t½ 26 d, CL 2.4 mL/kg/d, V 78 mL/kg, dosing table (0.016 mg/kg per IU/mL per 4 weeks), free IgE reduction > 96 %.
