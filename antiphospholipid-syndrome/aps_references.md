# Antiphospholipid Syndrome (APS) — QSP Model References

Every PubMed link below was fetched from the NCBI E-utilities on 2026-12-12 and
its title compared with the citation (`python3 ../scripts/validate_refs.py
aps_references.md`). The v1 list had 49 of 60 entries wrong — PMIDs that pointed
at unrelated papers (thalassaemia, bitemarks, rye embryogenesis) and two
references with no PubMed record at all. Every entry here is verified, and the
sources that calibrate the model carry the number the model is fitted to.

---

## 1. Classification, epidemiology and natural history

1. Miyakis S, et al. **International consensus statement on an update of the classification criteria for definite antiphospholipid syndrome (APS).** J Thromb Haemost. 2006;4(2):295–306. [PMID:16420554](https://pubmed.ncbi.nlm.nih.gov/16420554)

2. Barbhaiya M, et al. **2023 ACR/EULAR antiphospholipid syndrome classification criteria.** Ann Rheum Dis. 2023;82(10):1258–1270. [PMID:37640450](https://pubmed.ncbi.nlm.nih.gov/37640450)

3. Barbhaiya M, et al. **The 2023 ACR/EULAR Antiphospholipid Syndrome Classification Criteria.** Arthritis Rheumatol. 2023;75(10):1687–1702. [PMID:37635643](https://pubmed.ncbi.nlm.nih.gov/37635643)

4. Cervera R, et al. **The Euro-Phospholipid project: epidemiology of the antiphospholipid syndrome in Europe.** Lupus. 2009;18(10):889–893. [PMID:19671788](https://pubmed.ncbi.nlm.nih.gov/19671788)

5. Cervera R, et al. **Morbidity and mortality in the antiphospholipid syndrome during a 10-year period: a multicentre prospective study of 1000 patients.** Ann Rheum Dis. 2015;74(6):1011–1018. [PMID:24464962](https://pubmed.ncbi.nlm.nih.gov/24464962)

6. Dabit JY, et al. **Epidemiology of Antiphospholipid Syndrome in the General Population.** Curr Rheumatol Rep. 2022;23(12):85. [PMID:34985614](https://pubmed.ncbi.nlm.nih.gov/34985614)

7. Garcia D, Erkan D. **Diagnosis and Management of the Antiphospholipid Syndrome.** N Engl J Med. 2018;378(21):2010–2021. [PMID:29791828](https://pubmed.ncbi.nlm.nih.gov/29791828)

8. Schreiber K, et al. **Antiphospholipid syndrome.** Nat Rev Dis Primers. 2018;4:17103. [PMID:29321641](https://pubmed.ncbi.nlm.nih.gov/29321641)

9. Ruiz-Irastorza G, et al. **Antiphospholipid syndrome.** Lancet. 2010;376(9751):1498–1509. [PMID:20822807](https://pubmed.ncbi.nlm.nih.gov/20822807)

10. Unlu O, et al. **The Impact of Systemic Lupus Erythematosus on the Clinical Phenotype of Antiphospholipid Antibody-Positive Patients.** Arthritis Care Res (Hoboken). 2019;71(1):134–141. [PMID:29669399](https://pubmed.ncbi.nlm.nih.gov/29669399)

11. Serrano R, et al. **Long-term follow-up of antiphospholipid syndrome: real-life experience from a single center.** Lupus. 2020;29(9):1050–1059. [PMID:32536318](https://pubmed.ncbi.nlm.nih.gov/32536318)

### Calibration — untreated hazard

12. **Pengo V, et al. Incidence of a first thromboembolic event in asymptomatic carriers of high-risk antiphospholipid antibody profile: a multicenter prospective study.** Blood. 2011;118(17):4714–4718. [PMID:21765019](https://pubmed.ncbi.nlm.nih.gov/21765019)
    *Model target: 5.3 first events per 100 patient-years and 37.1 % at 10 years in untreated triple-positive carriers; male sex HR 4.4 and additional VTE risk factors HR 3.3 enter the model as FMALE and FVTERF.*

13. **Pengo V, et al. Clinical course of high-risk patients diagnosed with antiphospholipid syndrome.** J Thromb Haemost. 2010;8(2):237–242. [PMID:19874470](https://pubmed.ncbi.nlm.nih.gov/19874470)
    *Cumulative thromboembolism 12.2 % at 1 y, 26.1 % at 5 y, 44.2 % at 10 y in a referral cohort mostly on oral anticoagulants, with HR 2.4 for patients off anticoagulation. The model does not reach the on-anticoagulant rate of this cohort; see the validation report.*

14. Yelnik CM, et al. **Thrombosis recurrence and major bleeding in non-anticoagulated thrombotic antiphospholipid syndrome patients: Prospective study from antiphospholipid syndrome alliance for clinical trials and international networking (APS ACTION) registry.** Semin Arthritis Rheum. 2024;65:152347. [PMID:38185079](https://pubmed.ncbi.nlm.nih.gov/38185079)

---

## 2. Pathogenesis — aPL antibodies and β₂-glycoprotein I

15. de Groot PG, Meijers JCM. **β₂-Glycoprotein I: evolution, structure and function.** J Thromb Haemost. 2011;9(7):1275–1284. [PMID:21535391](https://pubmed.ncbi.nlm.nih.gov/21535391)

16. Giannakopoulos B, Krilis SA. **The pathogenesis of the antiphospholipid syndrome.** N Engl J Med. 2013;368(11):1033–1044. [PMID:23484830](https://pubmed.ncbi.nlm.nih.gov/23484830)

17. Meroni PL, et al. **Pathogenesis of antiphospholipid syndrome: understanding the antibodies.** Nat Rev Rheumatol. 2011;7(6):330–339. [PMID:21556027](https://pubmed.ncbi.nlm.nih.gov/21556027)

18. de Laat B, et al. **Correlation between antiphospholipid antibodies that recognize domain I of β2-glycoprotein I and a reduction in the anticoagulant activity of annexin A5.** Blood. 2007;109(4):1490–1494. [PMID:17053060](https://pubmed.ncbi.nlm.nih.gov/17053060)

19. Grossi C, et al. **Anti-β2GPI IgG display a broad reactivity against different β2GPI domains beyond domain 1: results from the APS ACTION and multi-center Italian cohorts.** Front Immunol. 2026;17:1809192. [PMID:42148145](https://pubmed.ncbi.nlm.nih.gov/42148145)

20. Tohidi-Esfahani I, et al. **Prevalence and prognostic value of activated protein C resistance and anti-protein C antibodies in patients with aPLs: an APS ACTION Registry study.** Rheumatology (Oxford). 2026;65. [PMID:42287725](https://pubmed.ncbi.nlm.nih.gov/42287725)

---

## 3. The annexin A5 shield

21. **Rand JH, et al. Pregnancy loss in the antiphospholipid-antibody syndrome — a possible thrombogenic mechanism.** N Engl J Med. 1997;337(3):154–160. [PMID:9219701](https://pubmed.ncbi.nlm.nih.gov/9219701)
    *Source of the model's ANX state: aPL strip the annexin A5 anticoagulant shield from anionic phospholipid surfaces.*

22. Rand JH, et al. **Resistance to annexin A5 anticoagulant activity: a thrombogenic mechanism for the antiphospholipid syndrome.** Lupus. 2008;17(10):922–930. [PMID:18827057](https://pubmed.ncbi.nlm.nih.gov/18827057)

23. **Rand JH, et al. Hydroxychloroquine protects the annexin A5 anticoagulant shield from disruption by antiphospholipid antibodies: evidence for a novel effect for an old antimalarial drug.** Blood. 2010;115(11):2292–2299. [PMID:19965621](https://pubmed.ncbi.nlm.nih.gov/19965621)
    *Source of FANX_H: hydroxychloroquine restores part of the shield.*

24. Wu XX, et al. **Hydroxychloroquine reduces binding of antiphospholipid antibodies to syncytiotrophoblasts and restores annexin A5 expression.** Am J Obstet Gynecol. 2011;205(6):576.e7–14. [PMID:21871597](https://pubmed.ncbi.nlm.nih.gov/21871597)

25. Wolgast LR, et al. **Reduction of annexin A5 anticoagulant ratio identifies antiphospholipid antibody-positive patients with adverse clinical outcomes.** J Thromb Haemost. 2017;15(7):1412–1421. [PMID:28393472](https://pubmed.ncbi.nlm.nih.gov/28393472)

---

## 4. Complement

26. **Pierangeli SS, et al. Requirement of activation of complement C3 and C5 for antiphospholipid antibody-mediated thrombophilia.** Arthritis Rheum. 2005;52(7):2120–2124. [PMID:15986360](https://pubmed.ncbi.nlm.nih.gov/15986360)

27. **Holers VM, et al. Complement C3 activation is required for antiphospholipid antibody-induced fetal loss.** J Exp Med. 2002;195(2):211–220. [PMID:11805148](https://pubmed.ncbi.nlm.nih.gov/11805148)

28. **Girardi G, et al. Complement C5a receptors and neutrophils mediate fetal injury in the antiphospholipid syndrome.** J Clin Invest. 2003;112(11):1644–1654. [PMID:14660741](https://pubmed.ncbi.nlm.nih.gov/14660741)
    *Source of the obstetric module: injury is C5a-driven and neutrophil-mediated, not a placental clot.*

29. **Girardi G, et al. Heparin prevents antiphospholipid antibody-induced fetal loss by inhibiting complement activation.** Nat Med. 2004;10(11):1222–1226. [PMID:15489858](https://pubmed.ncbi.nlm.nih.gov/15489858)
    *Source of KHEP_C: heparin rescues pregnancy by inhibiting complement, not by anticoagulation.*

30. **Redecha P, et al. Tissue factor: a link between C5a and neutrophil activation in antiphospholipid antibody induced fetal injury.** Blood. 2007;110(7):2423–2431. [PMID:17536017](https://pubmed.ncbi.nlm.nih.gov/17536017)
    *(v1 cited this as PMID 18663141, which is a mouse meiosis paper.)*

31. Salmon JE, Girardi G. **The role of complement in the antiphospholipid syndrome.** Curr Dir Autoimmun. 2004;7:133–148. [PMID:14719378](https://pubmed.ncbi.nlm.nih.gov/14719378)

32. Erkan D, et al. **The Role of Complement Inhibition in Thrombotic Angiopathies and Antiphospholipid Syndrome.** Turk J Haematol. 2016;33(1):1–7. [PMID:27020721](https://pubmed.ncbi.nlm.nih.gov/27020721)

33. Bertolaccini ML, et al. **Complement inhibition by hydroxychloroquine prevents placental and fetal brain abnormalities in antiphospholipid syndrome.** J Autoimmun. 2016;75:30–38. [PMID:27160365](https://pubmed.ncbi.nlm.nih.gov/27160365)

34. Kolev M, et al. **Diapedesis-Induced Integrin Signaling via LFA-1 Facilitates Tissue Immunity by Inducing Intrinsic Complement C3 Expression in Immune Cells.** Immunity. 2020;52(3):513–527.e8. [PMID:32187519](https://pubmed.ncbi.nlm.nih.gov/32187519)

---

## 5. Cell-surface activation — platelets, monocytes, endothelium, NETs

35. **Urbanus RT, et al. Platelet activation by dimeric β2-glycoprotein I requires signaling via both glycoprotein Ibα and apolipoprotein E receptor 2′.** J Thromb Haemost. 2008;6(8):1405–1412. [PMID:18485085](https://pubmed.ncbi.nlm.nih.gov/18485085)
    *Source of the platelet arm (EPLT): the receptors that carry it.*

36. Pennings MTT, et al. **Platelet adhesion to dimeric β-glycoprotein I under conditions of flow is mediated by at least two receptors: glycoprotein Ibα and apolipoprotein E receptor 2′.** J Thromb Haemost. 2007;5(2):369–377. [PMID:17096706](https://pubmed.ncbi.nlm.nih.gov/17096706)

37. Vega-Ostertag M, et al. **Intracellular events in platelet activation induced by antiphospholipid antibodies in the presence of low doses of thrombin.** Arthritis Rheum. 2004;50(9):2911–2919. [PMID:15457460](https://pubmed.ncbi.nlm.nih.gov/15457460)

38. **López-Pedrera C, et al. Antiphospholipid antibodies from patients with the antiphospholipid syndrome induce monocyte tissue factor expression through the simultaneous activation of NF-κB/Rel proteins via the p38 MAPK pathway.** Arthritis Rheum. 2006;54(1):301–311. [PMID:16385547](https://pubmed.ncbi.nlm.nih.gov/16385547)
    *Source of the MTF state.*

39. López-Pedrera C, et al. **Antiphospholipid syndrome and tissue factor: a thrombotic couple.** Lupus. 2006;15(3):161–166. [PMID:16634370](https://pubmed.ncbi.nlm.nih.gov/16634370)

40. Manukyan G, et al. **Anti-domain 1 β2 glycoprotein antibodies increase expression of tissue factor on monocytes and activate NK Cells and CD8+ cells in vitro.** Auto Immun Highlights. 2020;11(1):5. [PMID:32127041](https://pubmed.ncbi.nlm.nih.gov/32127041)

41. **Meng H, et al. In Vivo Role of Neutrophil Extracellular Traps in Antiphospholipid Antibody-Mediated Venous Thrombosis.** Arthritis Rheumatol. 2017;69(3):655–667. [PMID:27696751](https://pubmed.ncbi.nlm.nih.gov/27696751)
    *Source of the NET state and its weight in the arterial arm.*

42. Knight JS, et al. **Activated signature of antiphospholipid syndrome neutrophils reveals potential therapeutic target.** JCI Insight. 2017;2(18):e93897. [PMID:28931754](https://pubmed.ncbi.nlm.nih.gov/28931754)

43. Ali RA, et al. **Adenosine receptor agonism protects against NETosis and thrombosis in antiphospholipid syndrome.** Nat Commun. 2019;10(1):1916. [PMID:31015489](https://pubmed.ncbi.nlm.nih.gov/31015489)

44. Ali RA, et al. **Defibrotide Inhibits Antiphospholipid Antibody-Mediated Neutrophil Extracellular Trap Formation and Venous Thrombosis.** Arthritis Rheumatol. 2022;74(5):902–907. [PMID:34725956](https://pubmed.ncbi.nlm.nih.gov/34725956)

45. Kmeťová K, et al. **Interaction of the antiphospholipid syndrome autoantigen beta-2 glycoprotein I with DNA and neutrophil extracellular traps.** Clin Immunol. 2023;255:109714. [PMID:37527733](https://pubmed.ncbi.nlm.nih.gov/37527733)

46. Pine A, et al. **A proteomic map of thromboinflammatory signatures in antiphospholipid syndrome: results from APS ACTION.** Front Immunol. 2025;16:1676578. [PMID:41181143](https://pubmed.ncbi.nlm.nih.gov/41181143)

47. López-Pedrera C, et al. **Global effects of fluvastatin on the prothrombotic status of patients with antiphospholipid syndrome.** Ann Rheum Dis. 2011;70(4):675–682. [PMID:21173016](https://pubmed.ncbi.nlm.nih.gov/21173016)

---

## 6. Warfarin — intensity and outcome

48. **Khamashta MA, et al. The management of thrombosis in the antiphospholipid-antibody syndrome.** N Engl J Med. 1995;332(15):993–997. [PMID:7885428](https://pubmed.ncbi.nlm.nih.gov/7885428)
    *Model targets: recurrence 0.013/patient-year on high-intensity warfarin, 0.23 on low-intensity warfarin and 0.18 on aspirin alone.*

49. **Crowther MA, et al. A comparison of two intensities of warfarin for the prevention of recurrent thrombosis in patients with the antiphospholipid antibody syndrome.** N Engl J Med. 2003;349(12):1133–1138. [PMID:13679527](https://pubmed.ncbi.nlm.nih.gov/13679527)
    *Model target: 3.4 % recurrence at INR 2.0–3.0 vs 10.7 % at INR 3.1–4.0 over a mean 2.7 years — no advantage from high intensity.*

50. **Finazzi G, et al. A randomized clinical trial of high-intensity warfarin vs. conventional antithrombotic therapy for the prevention of recurrent thrombosis in patients with the antiphospholipid syndrome (WAPS).** J Thromb Haemost. 2005;3(5):848–853. [PMID:15869575](https://pubmed.ncbi.nlm.nih.gov/15869575)
    *Model target: 11.1 % (INR 3.0–4.5) vs 5.5 % (standard) over a median 3.6 years.*

51. **Hamberg AK, et al. A PK-PD model for predicting the impact of age, CYP2C9, and VKORC1 genotype on individualization of warfarin therapy.** Clin Pharmacol Ther. 2007;81(4):529–538. [PMID:17301738](https://pubmed.ncbi.nlm.nih.gov/17301738)
    *Structure of the warfarin arm: concentration → inhibition of vitamin-K-dependent factor synthesis → INR, with genotype as a sensitivity term (WARFSENS).*

52. Hamberg AK, et al. **A pharmacometric model describing the relationship between warfarin dose and INR response with respect to variations in CYP2C9, VKORC1, and age.** Clin Pharmacol Ther. 2010;87(6):727–734. [PMID:20410877](https://pubmed.ncbi.nlm.nih.gov/20410877)

---

## 7. Direct oral anticoagulants — the arterial failure

53. **Pengo V, et al. Rivaroxaban vs warfarin in high-risk patients with antiphospholipid syndrome.** Blood. 2018;132(13):1365–1371. [PMID:30002145](https://pubmed.ncbi.nlm.nih.gov/30002145)
    *TRAPS. Model targets: over a mean 569 days, 7/59 (12 %) thromboembolic events on rivaroxaban — 4 strokes and 3 myocardial infarctions, no venous events — against 0/61 on warfarin. (v1 cited PMID 30145981, a different paper.)*

54. Pengo V, et al. **Trial of Rivaroxaban in AntiPhospholipid Syndrome (TRAPS): Two-year outcomes after the study closure.** J Thromb Haemost. 2021;19(2):531–535. [PMID:33128325](https://pubmed.ncbi.nlm.nih.gov/33128325)

55. **Cohen H, et al. Rivaroxaban versus warfarin to treat patients with thrombotic antiphospholipid syndrome, with or without systemic lupus erythematosus (RAPS): a randomised, controlled, open-label, phase 2/3, non-inferiority trial.** Lancet Haematol. 2016;3(9):e426–e436. [PMID:27570089](https://pubmed.ncbi.nlm.nih.gov/27570089)
    *Model targets at day 42: ETP 1086 nM·min on rivaroxaban vs 548 on warfarin, peak thrombin 56 vs 86 nM. (v1 cited PMID 27470973.)*

56. Cohen H, et al. **Rivaroxaban in antiphospholipid syndrome (RAPS) protocol.** Lupus. 2015;24(10):1087–1094. [PMID:25940537](https://pubmed.ncbi.nlm.nih.gov/25940537)

57. **Ordi-Ros J, et al. Rivaroxaban Versus Vitamin K Antagonist in Antiphospholipid Syndrome: A Randomized Noninferiority Trial.** Ann Intern Med. 2019;171(10):685–694. [PMID:31610549](https://pubmed.ncbi.nlm.nih.gov/31610549)
    *Model targets over 3 years: recurrent thrombosis 11.6 % (rivaroxaban) vs 6.3 % (VKA); stroke 9 events vs 0.*

58. **Woller SC, et al. Apixaban compared with warfarin to prevent thrombosis in thrombotic antiphospholipid syndrome: a randomized trial.** Blood Adv. 2022;6(6):1661–1670. [PMID:34662890](https://pubmed.ncbi.nlm.nih.gov/34662890)
    *ASTRO-APS. Stroke in 6/23 on apixaban vs 0/25 on warfarin.*

59. Woller SC, et al. **Apixaban for the Secondary Prevention of Thrombosis Among Patients With Antiphospholipid Syndrome: Study Rationale and Design (ASTRO-APS).** Clin Appl Thromb Hemost. 2016;22(3):239–247. [PMID:26566669](https://pubmed.ncbi.nlm.nih.gov/26566669)
    *(v1 cited PMID 26865073, a thalassaemia epidemiology paper.)*

60. Dufrost V, et al. **Increased risk of thrombosis in antiphospholipid syndrome patients treated with direct oral anticoagulants. Results from an international patient-level data meta-analysis.** Autoimmun Rev. 2018;17(10):1011–1021. [PMID:30103045](https://pubmed.ncbi.nlm.nih.gov/30103045)

61. Zuily S, et al. **Use of direct oral anticoagulants in patients with thrombotic antiphospholipid syndrome: Guidance from the Scientific and Standardization Committee of the ISTH.** J Thromb Haemost. 2020;18(9):2126–2137. [PMID:32881337](https://pubmed.ncbi.nlm.nih.gov/32881337)

62. Nicoletto M, et al. **Direct oral anticoagulants vs vitamin K antagonists in patients with single- or double-positive antiphospholipid syndrome: a systematic review and meta-analysis.** Pol Arch Intern Med. 2025;135. [PMID:40370130](https://pubmed.ncbi.nlm.nih.gov/40370130)

---

## 8. Drug pharmacokinetics

63. **Mueck W, et al. Clinical pharmacokinetic and pharmacodynamic profile of rivaroxaban.** Clin Pharmacokinet. 2014;53(1):1–16. [PMID:23999929](https://pubmed.ncbi.nlm.nih.gov/23999929)
    *Rivaroxaban CL, V, Cmax and trough on 20 mg once daily.*

64. Stampfuss J, et al. **The effect of food on the absorption and pharmacokinetics of rivaroxaban.** Int J Clin Pharmacol Ther. 2013;51(7):549–561. [PMID:23458226](https://pubmed.ncbi.nlm.nih.gov/23458226)

65. Kubitza D, et al. **Safety, pharmacodynamics, and pharmacokinetics of BAY 59-7939 — an oral, direct Factor Xa inhibitor — after multiple dosing in healthy male subjects.** Eur J Clin Pharmacol. 2005;61(12):873–880. [PMID:16328038](https://pubmed.ncbi.nlm.nih.gov/16328038)

66. **Frydman AM, et al. The antithrombotic activity and pharmacokinetics of enoxaparine, a low molecular weight heparin, in humans given single subcutaneous doses of 20 to 80 mg.** J Clin Pharmacol. 1988;28(7):609–618. [PMID:2851016](https://pubmed.ncbi.nlm.nih.gov/2851016)
    *Anti-Xa peak at 3–4 h, terminal half-life ≈ 4 h, apparent volume ≈ 7 L, clearance ≈ 1.25 L/h.*

67. Collignon F, et al. **Comparison of the pharmacokinetic profiles of three low molecular mass heparins — dalteparin, enoxaparin and nadroparin — administered subcutaneously in healthy volunteers.** Thromb Haemost. 1995;73(4):630–640. [PMID:7495071](https://pubmed.ncbi.nlm.nih.gov/7495071)

68. **Tett SE, et al. Bioavailability of hydroxychloroquine tablets in healthy volunteers.** Br J Clin Pharmacol. 1989;27(6):771–779. [PMID:2757893](https://pubmed.ncbi.nlm.nih.gov/2757893)
    *Oral bioavailability 0.74 (BIO_H).*

69. McLachlan AJ, et al. **Absorption and in vivo dissolution of hydroxychloroquine in fed subjects assessed using deconvolution techniques.** Br J Clin Pharmacol. 1993;36(5):405–411. [PMID:12959287](https://pubmed.ncbi.nlm.nih.gov/12959287)

70. **Pedersen AK, FitzGerald GA. Dose-related kinetics of aspirin. Presystemic acetylation of platelet cyclooxygenase.** N Engl J Med. 1984;311(19):1206–1211. [PMID:6436696](https://pubmed.ncbi.nlm.nih.gov/6436696)
    *Structure of the aspirin arm: irreversible acetylation of platelet COX-1, recovery only by platelet turnover, and presystemic acetylation of incoming platelets (FPRESYS).*

71. **Ng CM, et al. Population pharmacokinetics of rituximab (anti-CD20 monoclonal antibody) in rheumatoid arthritis patients during a phase II clinical trial.** J Clin Pharmacol. 2005;45(7):792–801. [PMID:15951469](https://pubmed.ncbi.nlm.nih.gov/15951469)
    *Two-compartment rituximab disposition.*

72. Lee H, et al. **Population pharmacokinetic, pharmacodynamic and efficacy modeling of SB12 (proposed eculizumab biosimilar) and reference eculizumab.** Eur J Clin Pharmacol. 2024;80(9):1325–1338. [PMID:38814441](https://pubmed.ncbi.nlm.nih.gov/38814441)

73. Le Meur Y, et al. **CYP3A5*3 influences sirolimus oral clearance in de novo and stable renal transplant recipients.** Clin Pharmacol Ther. 2006;80(1):51–60. [PMID:16815317](https://pubmed.ncbi.nlm.nih.gov/16815317)

---

## 9. Hydroxychloroquine in APS

74. **Kravvariti E, et al. The effect of hydroxychloroquine on thrombosis prevention and antiphospholipid antibody levels in primary antiphospholipid syndrome: A pilot open label randomized prospective study.** Autoimmun Rev. 2020;19(4):102491. [PMID:32084592](https://pubmed.ncbi.nlm.nih.gov/32084592)
    *Model targets: thrombosis incidence 0.001 (HCQ + standard care) vs 0.007 (standard care), multivariate HR 0.09, and a slow fall in aPL titres over a mean 2.6 years.*

75. Schmidt-Tanguy A, et al. **Antithrombotic effects of hydroxychloroquine in primary antiphospholipid syndrome patients.** J Thromb Haemost. 2013;11(10):1927–1929. [PMID:23902281](https://pubmed.ncbi.nlm.nih.gov/23902281)

76. Sciascia S, et al. **The efficacy of hydroxychloroquine in altering pregnancy outcome in women with antiphospholipid antibodies. Evidence and clinical judgment.** Thromb Haemost. 2016;115(2):285–290. [PMID:26421409](https://pubmed.ncbi.nlm.nih.gov/26421409)

77. Ruiz-Irastorza G, et al. **Clinical efficacy and side effects of antimalarials in systemic lupus erythematosus: a systematic review.** Ann Rheum Dis. 2010;69(1):20–28. [PMID:19103632](https://pubmed.ncbi.nlm.nih.gov/19103632)

---

## 10. Aspirin for primary prevention

78. **Erkan D, et al. Aspirin for primary thrombosis prevention in the antiphospholipid syndrome: a randomized, double-blind, placebo-controlled trial in asymptomatic antiphospholipid antibody-positive individuals.** Arthritis Rheum. 2007;56(7):2382–2391. [PMID:17599766](https://pubmed.ncbi.nlm.nih.gov/17599766)
    *APLASA. Model target: 2.75 events per 100 patient-years on aspirin, with no benefit over placebo.*

---

## 11. Obstetric APS

79. **Rai R, et al. Randomised controlled trial of aspirin and aspirin plus heparin in pregnant women with recurrent miscarriage associated with phospholipid antibodies (or antiphospholipid antibodies).** BMJ. 1997;314(7076):253–257. [PMID:9022487](https://pubmed.ncbi.nlm.nih.gov/9022487)
    *Model targets: live birth 71 % with aspirin + heparin vs 42 % with aspirin alone. (v1 cited PMID 9171197.)*

80. **Kutteh WH. Antiphospholipid antibody-associated recurrent pregnancy loss: treatment with heparin and low-dose aspirin is superior to low-dose aspirin alone.** Am J Obstet Gynecol. 1996;174(5):1584–1589. [PMID:9065133](https://pubmed.ncbi.nlm.nih.gov/9065133)
    *Live birth 80 % vs 44 %.*

81. **Empson M, et al. Prevention of recurrent miscarriage for women with antiphospholipid antibody or lupus anticoagulant.** Cochrane Database Syst Rev. 2005;(2):CD002859. [PMID:15846641](https://pubmed.ncbi.nlm.nih.gov/15846641)
    *Heparin + aspirin vs aspirin: RR for pregnancy loss 0.46; aspirin alone vs placebo RR 1.05.*

82. Farquharson RG, et al. **Antiphospholipid syndrome in pregnancy: a randomized, controlled trial of treatment.** Obstet Gynecol. 2002;100(3):408–413. [PMID:12220757](https://pubmed.ncbi.nlm.nih.gov/12220757)

83. Laskin CA, et al. **Low molecular weight heparin and aspirin for recurrent pregnancy loss: results from the randomized, controlled HepASA Trial.** J Rheumatol. 2009;36(2):279–287. [PMID:19208560](https://pubmed.ncbi.nlm.nih.gov/19208560)

84. **Lockshin MD, et al. Prediction of adverse pregnancy outcome by the presence of lupus anticoagulant, but not anticardiolipin antibody, in patients with antiphospholipid antibodies.** Arthritis Rheum. 2012;64(7):2311–2318. [PMID:22275304](https://pubmed.ncbi.nlm.nih.gov/22275304)
    *PROMISSE. Model target for FLA_OB: adverse pregnancy outcome in 39 % of lupus-anticoagulant-positive women vs 3 % of those without it.*

85. Rai RS, et al. **Antiphospholipid antibodies and β2-glycoprotein-I in 500 women with recurrent miscarriage: results of a comprehensive screening approach.** Hum Reprod. 1995;10(8):2001–2005. [PMID:8567830](https://pubmed.ncbi.nlm.nih.gov/8567830)

86. Viall CA, Chamley LW. **Histopathology in the placentae of women with antiphospholipid antibodies: A systematic review of the literature.** Autoimmun Rev. 2015;14(5):446–471. [PMID:25620498](https://pubmed.ncbi.nlm.nih.gov/25620498)

87. Andreoli L, et al. **EULAR recommendations for women's health and the management of family planning, assisted reproduction, pregnancy and menopause in patients with systemic lupus erythematosus and/or antiphospholipid syndrome.** Ann Rheum Dis. 2017;76(3):476–485. [PMID:27457513](https://pubmed.ncbi.nlm.nih.gov/27457513)

88. Ruffatti A, et al. **Effect of Additional Treatments Combined with Conventional Therapies in Pregnant Patients with High-Risk Antiphospholipid Syndrome: A Multicentre Study.** Thromb Haemost. 2018;118(4):639–646. [PMID:29490410](https://pubmed.ncbi.nlm.nih.gov/29490410)

89. Alijotas-Reig J, et al. **Bleeding and antithrombotic therapy during pregnancy in women with poor aPL-related obstetric outcomes: A survey of 1075 cases from EUROAPS registry.** Eur J Anaesthesiol. 2021;38(9):916–922. [PMID:34397526](https://pubmed.ncbi.nlm.nih.gov/34397526)

---

## 12. B-cell directed therapy

90. **Erkan D, et al. A pilot open-label phase II trial of rituximab for non-criteria manifestations of antiphospholipid syndrome.** Arthritis Rheum. 2013;65(2):464–471. [PMID:23124321](https://pubmed.ncbi.nlm.nih.gov/23124321)
    *RITAPS. Model target: rituximab 1000 mg on days 1 and 15 depletes B cells but leaves every patient's LA, aCL and anti-β2GPI positive at 24 and 52 weeks — the reason aPL production is split between CD20+-derived short-lived and CD20-negative long-lived plasma cells. (v1 cited PMID 31270087, a lung-mass case report.)*

91. Yoshizuka R, et al. **Refractory antiphospholipid antibody syndrome-induced thrombocytopaenia successfully treated with rituximab.** Lupus. 2022;31(4):504–507. [PMID:35382632](https://pubmed.ncbi.nlm.nih.gov/35382632)

92. Erton ZB, et al. **Immunosuppression use in primary antiphospholipid antibody-positive patients: Descriptive analysis of the AntiPhospholipid Syndrome Alliance for Clinical Trials and InternatiOnal Networking (APS ACTION) Registry.** Lupus. 2022;31(14):1770–1776. [PMID:36206383](https://pubmed.ncbi.nlm.nih.gov/36206383)

---

## 13. Catastrophic APS

93. **Rodríguez-Pintó I, et al. Catastrophic antiphospholipid syndrome (CAPS): Descriptive analysis of 500 patients from the International CAPS Registry.** Autoimmun Rev. 2016;15(12):1120–1124. [PMID:27639837](https://pubmed.ncbi.nlm.nih.gov/27639837)
    *Model targets: 65 % of episodes have a precipitating factor (49 % infection) and mortality is 37 % of episodes. (v1 cited PMID 19328658 and 22981960, neither of which is this paper.)*

94. **López-Benjume B, et al. Eculizumab use in catastrophic antiphospholipid syndrome (CAPS): Descriptive analysis from the "CAPS Registry".** Autoimmun Rev. 2022;21(4):103055. [PMID:35085802](https://pubmed.ncbi.nlm.nih.gov/35085802)
    *Model target: 29/39 (74.4 %) recovered from the CAPS episode on eculizumab, usually 900 mg weekly ×4 then 1200 mg fortnightly.*

95. Bucciarelli S, et al. **Mortality in the catastrophic antiphospholipid syndrome: causes of death and prognostic factors in a series of 250 patients.** Arthritis Rheum. 2006;54(8):2568–2576. [PMID:16868979](https://pubmed.ncbi.nlm.nih.gov/16868979)

96. Espinosa G, et al. **Morbidity and mortality in the catastrophic antiphospholipid syndrome: pathophysiology, causes of death, and prognostic factors.** Semin Thromb Hemost. 2008;34(3):290–294. [PMID:18720310](https://pubmed.ncbi.nlm.nih.gov/18720310)

---

## 14. APS nephropathy and the mTORC pathway

97. **Canaud G, et al. Inhibition of the mTORC pathway in the antiphospholipid syndrome.** N Engl J Med. 2014;371(4):303–312. [PMID:25054716](https://pubmed.ncbi.nlm.nih.gov/25054716)
    *Model target: 7/10 (70 %) sirolimus-treated kidney-transplant recipients with APS had a functioning allograft at 144 months vs 3/27 (11 %) untreated.*

98. Canaud G, et al. **AKT2 is essential to maintain podocyte viability and function during chronic kidney disease.** Nat Med. 2013;19(10):1288–1296. [PMID:24056770](https://pubmed.ncbi.nlm.nih.gov/24056770)

99. Dufour I, et al. **mTORC Pathway Activation and Effect of Sirolimus on Native Kidney Antiphospholipid Syndrome Nephropathy: A Case Report.** Am J Kidney Dis. 2020;76(2):288–291. [PMID:31810732](https://pubmed.ncbi.nlm.nih.gov/31810732)

100. Sciascia S, et al. **Renal involvement in antiphospholipid syndrome.** Nat Rev Nephrol. 2014;10(5):279–289. [PMID:24642799](https://pubmed.ncbi.nlm.nih.gov/24642799)

101. Taghavi M, et al. **Antiphospholipid Syndrome and the Kidney.** Kidney Int Rep. 2025;10(11):3757–3772. [PMID:41278338](https://pubmed.ncbi.nlm.nih.gov/41278338)

---

## 15. Laboratory testing and thrombin generation

102. Devreese KMJ, et al. **Guidance from the Scientific and Standardization Committee for lupus anticoagulant/antiphospholipid antibodies of the ISTH: Update of the guidelines for lupus anticoagulant detection and interpretation.** J Thromb Haemost. 2020;18(11):2828–2839. [PMID:33462974](https://pubmed.ncbi.nlm.nih.gov/33462974)

103. Tripodi A, et al. **Lupus anticoagulant detection in anticoagulated patients. Guidance from the Scientific and Standardization Committee for lupus anticoagulant/antiphospholipid antibodies of the ISTH.** J Thromb Haemost. 2020;18(7):1569–1575. [PMID:32619349](https://pubmed.ncbi.nlm.nih.gov/32619349)

104. Devreese KM, et al. **Testing for antiphospholipid antibodies with solid phase assays: guidance from the SSC of the ISTH.** J Thromb Haemost. 2014;12(5):792–795. [PMID:24589091](https://pubmed.ncbi.nlm.nih.gov/24589091)

105. Ninivaggi M, et al. **Recommendations for the measurement of thrombin generation: Communication from the ISTH SSC Subcommittee on Lupus Anticoagulant/Antiphospholipid Antibodies.** J Thromb Haemost. 2021;19(5):1372–1378. [PMID:33880866](https://pubmed.ncbi.nlm.nih.gov/33880866)

106. Liestøl S, et al. **Activated protein C resistance determined with a thrombin generation-based test is associated with thrombotic events in patients with lupus anticoagulants.** J Thromb Haemost. 2007;5(11):2204–2210. [PMID:17958739](https://pubmed.ncbi.nlm.nih.gov/17958739)

---

## 16. Guidelines and management reviews

107. **Tektonidou MG, et al. EULAR recommendations for the management of antiphospholipid syndrome in adults.** Ann Rheum Dis. 2019;78(10):1296–1304. [PMID:31092409](https://pubmed.ncbi.nlm.nih.gov/31092409)
    *(v1 cited PMID 31268030.)*

108. Tektonidou MG, et al. **Management of thrombotic and obstetric antiphospholipid syndrome: a systematic literature review informing the EULAR recommendations.** RMD Open. 2019;5(1):e000924. [PMID:31168416](https://pubmed.ncbi.nlm.nih.gov/31168416)

109. Keeling D, et al. **Guidelines on the investigation and management of antiphospholipid syndrome.** Br J Haematol. 2012;157(1):47–58. [PMID:22313321](https://pubmed.ncbi.nlm.nih.gov/22313321)

110. Chighizola CB, et al. **The treatment of anti-phospholipid syndrome: A comprehensive clinical approach.** J Autoimmun. 2018;90:1–27. [PMID:29449131](https://pubmed.ncbi.nlm.nih.gov/29449131)

111. Erkan D, et al. **14th International Congress on Antiphospholipid Antibodies: task force report on antiphospholipid syndrome treatment trends.** Autoimmun Rev. 2014;13(6):685–696. [PMID:24468415](https://pubmed.ncbi.nlm.nih.gov/24468415)

112. Gaspar P, et al. **Epidemiology of antiphospholipid syndrome: macro- and microvascular manifestations.** Rheumatology (Oxford). 2024;63(SI):SI24–SI36. [PMID:38320589](https://pubmed.ncbi.nlm.nih.gov/38320589)

---

*Validated 2026-12-12 · QSP Disease Library — antiphospholipid-syndrome/ · aPL = antiphospholipid antibodies; LA = lupus anticoagulant; aCL = anticardiolipin; β2GPI = β2-glycoprotein I; CAPS = catastrophic APS; OAPS = obstetric APS; VKA = vitamin K antagonist; LMWH = low-molecular-weight heparin; HCQ = hydroxychloroquine; ETP = endogenous thrombin potential; TF = tissue factor; NET = neutrophil extracellular trap.*
