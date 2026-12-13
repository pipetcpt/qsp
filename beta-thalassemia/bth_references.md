# Beta-thalassaemia QSP model — references

All PubMed IDs below were fetched from PubMed E-utilities and the retrieved title was compared
with the citation during the 2026-12-13 validation (`python3 ../scripts/validate_refs.py
beta-thalassemia/bth_references.md`). Each entry says where it is used in the v2 model
(`bth_mrgsolve_model.R`), in the calibration suite (`bth_validation.R` / `bth_calibration.csv`)
or in the mechanistic map (`bth_qsp_model.dot`).

The v1 reference list was replaced: only 11 of its 37 PubMed links pointed at the paper that was
cited (a "deferiprone vs deferoxamine" citation led to a paper on regulatory T cells, the
HGB-207 gene-therapy citation to a paper on brain arteriovenous malformations, and three entries
could not be matched to any PubMed record at all).

---

## 1. Disease, epidemiology and clinical management

1. Rund D, Rachmilewitz E. Beta-thalassemia. N Engl J Med 2005;353:1135-46.
   [PMID 16162884](https://pubmed.ncbi.nlm.nih.gov/16162884/) — overall disease framework; marrow
   expansion and the untreated haemoglobin range used in checks H3-H6.
2. Galanello R, Origa R. Beta-thalassemia. Orphanet J Rare Dis 2010;5:11.
   [PMID 20492708](https://pubmed.ncbi.nlm.nih.gov/20492708/) — genotype/phenotype map behind the
   single severity parameter `SEV`.
3. Farmakis D, Porter J, Taher A, Cappellini MD, Angastiniotis M, Eleftheriou A. 2021 Thalassaemia
   International Federation Guidelines for the Management of Transfusion-dependent Thalassemia.
   Hemasphere 2022;6:e732. [PMID 35928543](https://pubmed.ncbi.nlm.nih.gov/35928543/) —
   pre-transfusion haemoglobin target (9-10.5 g/dL) used by the transfusion controller (check S7)
   and the chelation thresholds in the map.
4. Bou-Fakhredin R, Rivella S, Cappellini MD, Taher AT. Pathogenic Mechanisms in Thalassemia I:
   Ineffective Erythropoiesis and Hypercoagulability. Hematol Oncol Clin North Am 2023;37:341-51.
   [PMID 36907607](https://pubmed.ncbi.nlm.nih.gov/36907607/) — structure of the erythron block
   and the hypercoagulability node in the map.
5. Musallam KM, Cappellini MD, Taher AT, et al. The expanding therapeutic landscape of
   β-thalassaemia. Lancet Haematol 2026. [PMID 42838069](https://pubmed.ncbi.nlm.nih.gov/42838069/)
   — therapy cluster of the map (ligand traps, gene therapy, pyruvate-kinase activation).

## 2. Ineffective erythropoiesis

6. Centis F, Tabellini L, Lucarelli G, et al. The importance of erythroid expansion in determining
   the extent of apoptosis in erythroid precursors in patients with beta-thalassemia major.
   Blood 2000;96:3624-9. [PMID 11071663](https://pubmed.ncbi.nlm.nih.gov/11071663/) — the
   apoptosis fraction and marrow expansion that checks H4 and H5 are compared with.
7. Libani IV, Guy EC, Melchiori L, et al. Decreased differentiation of erythroid cells exacerbates
   ineffective erythropoiesis in beta-thalassemia. Blood 2008;112:875-85.
   [PMID 18480424](https://pubmed.ncbi.nlm.nih.gov/18480424/) — the late-stage maturation block
   that `KIE` represents.
8. Tanno T, Bhanu NV, Oneal PA, et al. High levels of GDF15 in thalassemia suppress expression of
   the iron regulatory protein hepcidin. Nat Med 2007;13:1096-101.
   [PMID 17721544](https://pubmed.ncbi.nlm.nih.gov/17721544/) — erythroid suppression of hepcidin
   (modelled through erythroferrone; GDF15 is a context node in the map).
9. Suragani RN, Cadena SM, Cawley SM, et al. Transforming growth factor-β superfamily ligand trap
   ACE-536 corrects anemia by promoting late-stage erythropoiesis. Nat Med 2014;20:408-14.
   [PMID 24658078](https://pubmed.ncbi.nlm.nih.gov/24658078/) — mechanism of luspatercept: the
   model reduces effective severity rather than increasing progenitor proliferation.

## 3. Erythroferrone, hepcidin and iron regulation

10. Kautz L, Jung G, Valore EV, Rivella S, Nemeth E, Ganz T. Identification of erythroferrone as an
    erythroid regulator of iron metabolism. Nat Genet 2014;46:678-84.
    [PMID 24880340](https://pubmed.ncbi.nlm.nih.gov/24880340/) — erythroferrone production from
    erythroblasts under EPO drive (`KERFP`, `NERF`).
11. Kautz L, Jung G, Du X, et al. Erythroferrone contributes to hepcidin suppression and iron
    overload in a mouse model of β-thalassemia. Blood 2015;126:2031-7.
    [PMID 26276665](https://pubmed.ncbi.nlm.nih.gov/26276665/) — the erythroferrone-hepcidin
    inhibition used in check H8.
12. Ganz T, Olbina G, Girelli D, Nemeth E, Westerman M. Immunoassay for human serum hepcidin.
    Blood 2008;112:4292-7. [PMID 18689548](https://pubmed.ncbi.nlm.nih.gov/18689548/) — normal
    serum hepcidin range (check F3).
13. Origa R, Galanello R, Ganz T, et al. Liver iron concentrations and urinary hepcidin in
    beta-thalassemia. Haematologica 2007;92:583-8.
    [PMID 17488680](https://pubmed.ncbi.nlm.nih.gov/17488680/) — hepcidin is low in thalassaemia
    despite iron loading (check H7).
14. Nemeth E, Tuttle MS, Powelson J, et al. Hepcidin regulates cellular iron efflux by binding to
    ferroportin and inducing its internalization. Science 2004;306:2090-3.
    [PMID 15514116](https://pubmed.ncbi.nlm.nih.gov/15514116/) — hepcidin control of absorption and
    macrophage export (`PABS`, `PEXP`).
15. Xiao X, Moschetta GA, Xu Y, et al. Regulation of iron homeostasis by hepatocyte TfR1 requires
    HFE and contributes to hepcidin suppression in β-thalassemia. Blood 2023;141:422-32.
    [PMID 36322932](https://pubmed.ncbi.nlm.nih.gov/36322932/) — iron-sensing arm of hepcidin
    transcription (`PIRON`, `PTSAT`).

## 4. Iron overload: measurement and distribution

16. Angelucci E, Brittenham GM, McLaren CE, et al. Hepatic iron concentration and total body iron
    stores in thalassemia major. N Engl J Med 2000;343:327-31.
    [PMID 10922422](https://pubmed.ncbi.nlm.nih.gov/10922422/) — the relation body iron stores
    (mg/kg) = 10.6 x LIC used throughout (`HDW`).
17. Anderson LJ, Holden S, Davis B, et al. Cardiovascular T2-star (T2*) magnetic resonance for the
    early diagnosis of myocardial iron overload. Eur Heart J 2001;22:2171-9.
    [PMID 11913479](https://pubmed.ncbi.nlm.nih.gov/11913479/) — normal and overloaded T2* ranges
    (checks H1, H12).
18. Carpenter JP, He T, Kirk P, et al. On T2* magnetic resonance and cardiac iron.
    Circulation 2011;123:1519-28. [PMID 21444881](https://pubmed.ncbi.nlm.nih.gov/21444881/) —
    the calibration [Fe] = 45 x T2*^-1.22 that converts the cardiac iron state to T2*.
19. St Pierre TG, El-Beshlawy A, Elalfy M, et al. Multicenter validation of spin-density
    projection-assisted R2-MRI for the noninvasive measurement of liver iron concentration.
    Magn Reson Med 2014;71:2215-23. [PMID 23821350](https://pubmed.ncbi.nlm.nih.gov/23821350/) —
    LIC measurement that the trial endpoints are expressed in.
20. Porter JB. Pathophysiology of transfusional iron overload: contrasting patterns in thalassemia
    major and sickle cell disease. Hemoglobin 2009;33 Suppl 1:S37-45.
    [PMID 20001631](https://pubmed.ncbi.nlm.nih.gov/20001631/) — transfusional loading rate and the
    NTBI route that the model uses for cardiac uptake.
21. Musallam KM, Cappellini MD, Taher AT. Iron overload in non-transfusion-dependent thalassemia:
    a clinical perspective. Blood Rev 2012;26 Suppl 1:S16-9.
    [PMID 22631036](https://pubmed.ncbi.nlm.nih.gov/22631036/) — NTDT loading is slow and
    liver-predominant (checks H11, H12).
22. Porter JB, Cappellini MD, Kattamis A, et al. Iron overload across the spectrum of
    non-transfusion-dependent thalassaemias: role of erythropoiesis, splenectomy and transfusions.
    Br J Haematol 2017;176:288-99. [PMID 27917462](https://pubmed.ncbi.nlm.nih.gov/27917462/) —
    why the NTDT heart stays clear while the liver loads.
23. Garbowski MW, Evans P, Vlachodimitropoulou E, Hider R, Porter JB. Residual erythropoiesis
    protects against myocardial hemosiderosis in transfusion-dependent thalassemia by lowering
    labile plasma iron via transient generation of apotransferrin. Haematologica 2017;102:1640-9.
    [PMID 28642302](https://pubmed.ncbi.nlm.nih.gov/28642302/) — the mechanism behind making
    cardiac uptake depend on the iron surplus beyond marrow demand, not on transferrin saturation
    alone.
24. Taher AT, Musallam KM, Karimi M, et al. Overview on practices in thalassemia intermedia
    management aiming for lowering complication rates across a region of endemicity: the OPTIMAL
    CARE study. Blood 2010;115:1886-92.
    [PMID 20032507](https://pubmed.ncbi.nlm.nih.gov/20032507/) — NTDT natural history and the
    effect of splenectomy (check H26).

## 5. Transfusion

25. Gerritsma JJ, Beckers E, Nur E, et al. Measurement of post-transfusion red blood cell survival
    kinetics in sickle cell disease and β-Thalassemia: A bioanalytical method comparison.
    Transfusion 2022;62:1600-11. [PMID 35916478](https://pubmed.ncbi.nlm.nih.gov/35916478/) —
    survival of transfused red cells (`LIFET`).

## 6. Iron chelation

26. Cappellini MD, Cohen A, Piga A, et al. A phase 3 study of deferasirox (ICL670), a once-daily
    oral iron chelator, in patients with beta-thalassemia. Blood 2006;107:3455-62.
    [PMID 16352812](https://pubmed.ncbi.nlm.nih.gov/16352812/) — dose-dependent LIC fall at
    LIC >= 7 mg/g dw (checks H18 and the falsifier X2 at 10 mg/kg).
27. Piga A, Galanello R, Forni GL, et al. Randomized phase II trial of deferasirox (Exjade, ICL670),
    a once-daily, orally-administered iron chelator, in comparison to deferoxamine in thalassemia
    patients with transfusional iron overload. Haematologica 2006;91:873-80.
    [PMID 16818273](https://pubmed.ncbi.nlm.nih.gov/16818273/) — deferasirox 20 mg/kg (LIC
    8.5 -> 6.6) and deferoxamine 40 mg/kg (7.9 -> 5.9); half-life 8-16 h (checks P3, F7, F8).
28. Galanello R, Piga A, Forni GL, et al. Phase II clinical evaluation of deferasirox, a once-daily
    oral chelating agent, in pediatric patients with beta-thalassemia major.
    Haematologica 2006;91:1343-51. [PMID 17018383](https://pubmed.ncbi.nlm.nih.gov/17018383/) —
    paediatric dosing and weight scaling of clearance.
29. Pennell DJ, Berdoukas V, Karagiorga M, et al. Randomized controlled trial of deferiprone or
    deferoxamine in beta-thalassemia major patients with asymptomatic myocardial siderosis.
    Blood 2006;107:3738-44. [PMID 16352815](https://pubmed.ncbi.nlm.nih.gov/16352815/) —
    myocardial T2* +27 % (deferiprone 92 mg/kg) vs +13 % (deferoxamine 43 mg/kg), LIC -0.93 vs
    -1.54 and ferritin -181 vs -466 (checks F9-F11, H16, H17).
30. Tanner MA, Galanello R, Dessi C, et al. A randomized, placebo-controlled, double-blind trial of
    the effect of combined therapy with deferoxamine and deferiprone on myocardial iron in
    thalassemia major using cardiovascular magnetic resonance. Circulation 2007;115:1876-84.
    [PMID 17372174](https://pubmed.ncbi.nlm.nih.gov/17372174/) — combination chelation, map node.
31. Pennell DJ, Porter JB, Cappellini MD, et al. Efficacy of deferasirox in reducing and preventing
    cardiac iron overload in beta-thalassemia. Blood 2010;115:2364-71.
    [PMID 19996412](https://pubmed.ncbi.nlm.nih.gov/19996412/) — deferasirox clears cardiac iron
    more slowly than it clears the liver (`KCARD`).
32. Pennell DJ, Porter JB, Cappellini MD, et al. Continued improvement in myocardial T2* over two
    years of deferasirox therapy in β-thalassemia major patients with cardiac iron overload.
    Haematologica 2011;96:48-54. [PMID 21071497](https://pubmed.ncbi.nlm.nih.gov/21071497/) —
    multi-year cardiac trajectory the model is compared with qualitatively.
33. Fassos FF, Klein J, Fernandes D, Matsui D, Olivieri NF, Koren G. Urinary iron excretion depends
    on the mode of administration of the oral iron chelator 1,2-dimethyl-3-hydroxypyrid-4-one in
    patients with homozygous beta-thalassemia. Clin Pharmacol Ther 1994;55:70-5.
    [PMID 8299320](https://pubmed.ncbi.nlm.nih.gov/8299320/) — deferiprone AUC0-24 of
    6763 mg.min/L at 75 mg/kg/day, used to set `CL_P` (check P6).
34. Fassos FF, Klein J, Fernandes D, Matsui D, Olivieri NF, Koren G. The pharmacokinetics and
    pharmacodynamics of the oral iron chelator deferiprone (L1) in relation to hemoglobin levels.
    Int J Clin Pharmacol Ther 1996;34:288-92.
    [PMID 8832304](https://pubmed.ncbi.nlm.nih.gov/8832304/) — deferiprone kinetics and the
    dependence of iron excretion on erythropoietic activity.
35. Porter JB. Practical management of iron overload. Br J Haematol 2001;115:239-52.
    [PMID 11703317](https://pubmed.ncbi.nlm.nih.gov/11703317/) — deferoxamine infusion kinetics and
    typical plasma concentrations (checks P8, P9).
36. Sechaud R, Dumortier T, Balez S. Deferasirox does not induce QT/QTc-prolongation in healthy
    subjects. Int J Clin Pharmacol Ther 2009;47:321-7.
    [PMID 19473594](https://pubmed.ncbi.nlm.nih.gov/19473594/) — dose-proportional deferasirox
    exposure and the ratio between 40 mg/kg in volunteers and 30 mg/kg at steady state in patients
    (check P5).
37. Galanello R, Piga A, Cappellini MD, et al. Effect of food, type of food, and time of food intake
    on deferasirox bioavailability: recommendations for an optimal deferasirox administration
    regimen. J Clin Pharmacol 2008;48:428-35.
    [PMID 18281442](https://pubmed.ncbi.nlm.nih.gov/18281442/) — bioavailability folded into the
    apparent clearance and volume.

## 7. Luspatercept

38. Cappellini MD, Viprakasit V, Taher AT, et al. A Phase 3 Trial of Luspatercept in Patients with
    Transfusion-Dependent β-Thalassemia. N Engl J Med 2020;382:1219-31.
    [PMID 32212518](https://pubmed.ncbi.nlm.nih.gov/32212518/) — BELIEVE: 21.4 % vs 4.5 % reached a
    >= 33 % reduction in transfusion burden and 7.6 % vs 1.7 % a >= 50 % reduction; baseline burden
    ~6.1 units/12 weeks (checks F14, H13, H21-H23).
39. Taher AT, Cappellini MD, Kattamis A, et al. Luspatercept for the treatment of anaemia in
    non-transfusion-dependent β-thalassaemia (BEYOND): a phase 2, randomised, double-blind,
    multicentre, placebo-controlled trial. Lancet Haematol 2022;9:e733-44.
    [PMID 36007538](https://pubmed.ncbi.nlm.nih.gov/36007538/) — BEYOND: 77.1 % vs 0 % reached a
    >= 1.0 g/dL mean haemoglobin increase, baseline Hb 8.2 g/dL (checks F6, F12, F13, H19, H20).
40. Chen N, Kassir N, Laadem A, et al. Population Pharmacokinetics and Exposure-Response
    Relationship of Luspatercept, an Erythroid Maturation Agent, in Anemic Patients With
    β-Thalassemia. J Clin Pharmacol 2021;61:52-63.
    [PMID 32696522](https://pubmed.ncbi.nlm.nih.gov/32696522/) — linear, time-invariant
    pharmacokinetics with weight-based dosing (checks S8, P1, P2).
41. Piga A, Perrotta S, Gamberini MR, et al. Luspatercept improves hemoglobin levels and blood
    transfusion requirements in a study of patients with β-thalassemia. Blood 2019;133:1279-89.
    [PMID 30617198](https://pubmed.ncbi.nlm.nih.gov/30617198/) — dose range 0.2-1.25 mg/kg and the
    haemoglobin response in non-transfused patients.
42. Cappellini MD, Taher AT. The use of luspatercept for thalassemia in adults.
    Blood Adv 2021;5:326-33. [PMID 33570654](https://pubmed.ncbi.nlm.nih.gov/33570654/) —
    clinical positioning of the drug in the scenario set.

## 8. Fetal haemoglobin induction

43. Algiraigri AH, Wright NAM, Paolucci EO, Kassam A. Hydroxyurea for nontransfusion-dependent
    β-thalassemia: A systematic review and meta-analysis. Hematol Oncol Stem Cell Ther
    2017;10:116-25. [PMID 28408107](https://pubmed.ncbi.nlm.nih.gov/28408107/) — the haemoglobin
    gain in responders and the large non-responder fraction (checks H24, X5).
44. Bordbar MR, Haghpanah S, Dabbaghmanesh MH, et al. Hydroxyurea Treatment in
    Transfusion-Dependent β-Thalassemia Patients. Iran Red Crescent Med J 2014;16:e18028.
    [PMID 25068055](https://pubmed.ncbi.nlm.nih.gov/25068055/) — hydroxyurea rarely abolishes
    transfusion need in transfusion-dependent disease (falsifier X6).
45. Mabaera R, Greene MR, Richardson CA, Conine SJ, Kozul CD, Lowrey CH. Neither DNA hypomethylation
    nor changes in the kinetics of erythroid differentiation explain 5-azacytidine's ability to
    induce human fetal hemoglobin. Blood 2008;111:411-20.
    [PMID 17916742](https://pubmed.ncbi.nlm.nih.gov/17916742/) — HbF induction acts through the
    erythroid programme, which is why the model treats it as a change in effective severity.

## 9. Curative and emerging therapy

46. Thompson AA, Walters MC, Kwiatkowski J, et al. Gene Therapy in Patients with
    Transfusion-Dependent β-Thalassemia. N Engl J Med 2018;378:1479-93.
    [PMID 29669226](https://pubmed.ncbi.nlm.nih.gov/29669226/) — transfusion independence and the
    total haemoglobin reached after gene therapy (check H27).
47. Locatelli F, Thompson AA, Kwiatkowski JL, et al. Betibeglogene Autotemcel Gene Therapy for
    Non-β0/β0 Genotype β-Thalassemia. N Engl J Med 2022;386:415-27.
    [PMID 34891223](https://pubmed.ncbi.nlm.nih.gov/34891223/) — HGB-207 results behind the gene
    therapy scenario.
48. Frangoul H, Altshuler D, Cappellini MD, et al. CRISPR-Cas9 Gene Editing for Sickle Cell Disease
    and β-Thalassemia. N Engl J Med 2021;384:252-60.
    [PMID 33283989](https://pubmed.ncbi.nlm.nih.gov/33283989/) — BCL11A enhancer editing, the HbF
    arm of the map.
49. Taher AT, Al-Samkari H, Aydinok Y, et al. Mitapivat in adults with non-transfusion-dependent
    α-thalassaemia or β-thalassaemia (ENERGIZE): a phase 3, international, randomised,
    placebo-controlled trial. Lancet 2025;406:245-57.
    [PMID 40544857](https://pubmed.ncbi.nlm.nih.gov/40544857/) — pyruvate-kinase activation, map
    node and a candidate for a future version of the model.
50. Cappellini MD, Taher AT, Verissimo MPA, et al. Efficacy and safety of mitapivat in adults with
    transfusion-dependent α-thalassaemia or β-thalassaemia (ENERGIZE-T): a phase 3, international,
    randomised, double-blind, placebo-controlled trial. Lancet 2026.
    [PMID 42721980](https://pubmed.ncbi.nlm.nih.gov/42721980/) — transfusion-burden endpoint in
    transfusion-dependent disease, the same endpoint the model reports.
