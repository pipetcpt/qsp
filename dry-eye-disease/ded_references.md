# Dry Eye Disease (DED) — QSP Model References

건성안 QSP 모델 참고문헌 · v2.0 (re-verified 2026-12-18)

Every PMID below was fetched from PubMed E-utilities and its title compared with the citation
(`python3 scripts/validate_refs.py dry-eye-disease/ded_references.md`). v1.0 listed 33 entries as
`PMID: n` text with no links, so the validator never checked them. Six of those PMIDs pointed to
unrelated papers (a protein-design paper for DREAM, a likelihood-ratio paper for Fox's Sjogren review)
or carried the wrong authors, journal or title (OTX-101 phase 3, OPUS-3 comfort study, the Lifelines
cohort), and four had no PMID. See `ded_validation_report.md` section 5. Entries marked **[cal]**
supply a number that sets a parameter or is a calibration target in `ded_calibration_checks.R`.

---

## 1. Definition, classification, epidemiology (정의 · 분류 · 역학)

1. Craig JP, Nichols KK, Akpek EK, et al. **TFOS DEWS II Definition and Classification Report.** *Ocul Surf*. 2017;15(3):276-283.
   https://pubmed.ncbi.nlm.nih.gov/28736335/
2. Stapleton F, Alves M, Bunya VY, et al. **TFOS DEWS II Epidemiology Report.** *Ocul Surf*. 2017;15(3):334-365.
   https://pubmed.ncbi.nlm.nih.gov/28736337/
3. Vehof J, Snieder H, Jansonius N, et al. **Prevalence and risk factors of dry eye in 79,866 participants of the population-based Lifelines cohort study in the Netherlands.** *Ocul Surf*. 2021;19:83-93.
   https://pubmed.ncbi.nlm.nih.gov/32376389/
4. Tsubota K, Pflugfelder SC, Liu Z, et al. **Defining Dry Eye from a Clinical Perspective.** *Int J Mol Sci*. 2020;21(23).
   https://pubmed.ncbi.nlm.nih.gov/33291796/
5. Uchino M, Uchino Y, Dogru M, et al. **Dry eye disease and work productivity loss in visual display users: the Osaka study.** *Am J Ophthalmol*. 2014;157(2):294-300.
   https://pubmed.ncbi.nlm.nih.gov/24184225/

## 2. Tear film, pathophysiology and diagnosis (눈물막 · 병태생리 · 진단)

6. Willcox MDP, Argüeso P, Georgiev GA, et al. **TFOS DEWS II Tear Film Report.** *Ocul Surf*. 2017;15(3):366-403.
   https://pubmed.ncbi.nlm.nih.gov/28736338/
7. Bron AJ, de Paiva CS, Chauhan SK, et al. **TFOS DEWS II pathophysiology report.** *Ocul Surf*. 2017;15(3):438-510.
   https://pubmed.ncbi.nlm.nih.gov/28736340/
   - Vicious-circle framework of the PD network.
8. Wolffsohn JS, Arita R, Chalmers R, et al. **TFOS DEWS II Diagnostic Methodology report.** *Ocul Surf*. 2017;15(3):539-574.
   https://pubmed.ncbi.nlm.nih.gov/28736342/
9. Pflugfelder SC, de Paiva CS. **The Pathophysiology of Dry Eye Disease: What We Know and Future Directions for Research.** *Ophthalmology*. 2017;124(11S):S4-S13.
   https://pubmed.ncbi.nlm.nih.gov/29055361/
10. Stern ME, Beuerman RW, Fox RI, et al. **The pathology of dry eye: the interaction between the ocular surface and lacrimal glands.** *Cornea*. 1998;17(6):584-9.
   https://pubmed.ncbi.nlm.nih.gov/9820935/
   - Lacrimal functional unit: corneal afferent drive of secretion (ND term).
11. Fox RI. **Sjögren's syndrome.** *Lancet*. 2005;366(9482):321-31.
   https://pubmed.ncbi.nlm.nih.gov/16039337/
   - Sjogren phenotype (AUTO).

## 3. Tear dynamics, evaporation and osmolarity (눈물 역학 · 증발 · 삼투압)

12. Tomlinson A, Doane MG, McFadyen A. **Inputs and outputs of the lacrimal system: review of production and evaporative loss.** *Ocul Surf*. 2009;7(4):186-98.
   https://pubmed.ncbi.nlm.nih.gov/19948102/
   - [cal] Tear flow 1.03 / ADDE 0.40 / EDE 0.71 uL/min; evaporation 0.14 / ADDE 0.17 / EDE 0.26 uL/min (F0, E0, P1-P4).
13. Mathers WD. **Ocular evaporation in meibomian gland dysfunction and dry eye.** *Ophthalmology*. 1993;100(3):347-51.
   https://pubmed.ncbi.nlm.nih.gov/8460004/
   - [cal] Evaporation rises with meibomian gland dropout (KEVAP).
14. Gaffney EA, Tiffany JM, Yokoi N, et al. **A mass and solute balance model for tear volume and osmolarity in the normal and the dry eye.** *Prog Retin Eye Res*. 2010;29(1):59-78.
   https://pubmed.ncbi.nlm.nih.gov/19944776/
   - Mass/solute balance model of meniscus osmolarity (OSM equation).
15. Tomlinson A, Khanal S, Ramaesh K, et al. **Tear film osmolarity: determination of a referent for dry eye diagnosis.** *Invest Ophthalmol Vis Sci*. 2006;47(10):4309-15.
   https://pubmed.ncbi.nlm.nih.gov/17003420/
   - Tear osmolarity referent value.
16. Lemp MA, Bron AJ, Baudouin C, et al. **Tear osmolarity in the diagnosis and management of dry eye disease.** *Am J Ophthalmol*. 2011;151(5):792-798.e1.
   https://pubmed.ncbi.nlm.nih.gov/21310379/
   - [cal] Normal 302, mild-moderate 315, severe 336 mOsm/L; cut-offs 308/312/315 (P5-P7).
17. Sullivan BD, Whitmer D, Nichols KK, et al. **An objective approach to dry eye disease severity.** *Invest Ophthalmol Vis Sci*. 2010;51(12):6125-30.
   https://pubmed.ncbi.nlm.nih.gov/20631232/
   - Osmolarity is the best single severity marker (r^2 0.55).

## 4. Meibomian gland dysfunction (마이봄샘 기능장애)

18. Nichols KK, Foulks GN, Bron AJ, et al. **The international workshop on meibomian gland dysfunction: executive summary.** *Invest Ophthalmol Vis Sci*. 2011;52(4):1922-9.
   https://pubmed.ncbi.nlm.nih.gov/21450913/
19. Knop E, Knop N, Millar T, et al. **The international workshop on meibomian gland dysfunction: report of the subcommittee on anatomy, physiology, and pathophysiology of the meibomian gland.** *Invest Ophthalmol Vis Sci*. 2011;52(4):1938-78.
   https://pubmed.ncbi.nlm.nih.gov/21450915/
20. Geerling G, Tauber J, Baudouin C, et al. **The international workshop on meibomian gland dysfunction: report of the subcommittee on management and treatment of meibomian gland dysfunction.** *Invest Ophthalmol Vis Sci*. 2011;52(4):2050-64.
   https://pubmed.ncbi.nlm.nih.gov/21450919/
21. Baudouin C, Messmer EM, Aragona P, et al. **Revisiting the vicious circle of dry eye disease: a focus on the pathophysiology of meibomian gland dysfunction.** *Br J Ophthalmol*. 2016;100(3):300-6.
   https://pubmed.ncbi.nlm.nih.gov/26781133/

## 5. Inflammation: innate, APC, Th17, MMP-9 (염증 · Th17 · MMP-9)

22. Luo L, Li DQ, Doshi A, et al. **Experimental dry eye stimulates production of inflammatory cytokines and MMP-9 and activates MAPK signaling pathways on the ocular surface.** *Invest Ophthalmol Vis Sci*. 2004;45(12):4293-301.
   https://pubmed.ncbi.nlm.nih.gov/15557435/
   - Desiccation induces IL-1/TNF/MMP-9 via MAPK (A_OSM, A_MI).
23. Zheng X, de Paiva CS, Li DQ, et al. **Desiccating stress promotion of Th17 differentiation by ocular surface tissues through a dendritic cell-mediated pathway.** *Invest Ophthalmol Vis Sci*. 2010;51(6):3083-91.
   https://pubmed.ncbi.nlm.nih.gov/20130281/
   - DC-mediated Th17 priming (A_DC, A_TH).
24. Gandhi NB, Su Z, Zhang X, et al. **Dendritic cell-derived thrombospondin-1 is critical for the generation of the ocular surface Th17 response to desiccating stress.** *J Leukoc Biol*. 2013;94(6):1293-301.
   https://pubmed.ncbi.nlm.nih.gov/23983225/
25. De Paiva CS, Chotikavanich S, Pangelinan SB, et al. **IL-17 disrupts corneal barrier following desiccating stress.** *Mucosal Immunol*. 2009;2(3):243-53.
   https://pubmed.ncbi.nlm.nih.gov/19242409/
   - IL-17 disrupts the corneal barrier (A_MT, A_BM).
26. Zhang X, Volpe EA, Gandhi NB, et al. **NK cells promote Th-17 mediated corneal barrier disruption in dry eye.** *PLoS One*. 2012;7(5):e36822.
   https://pubmed.ncbi.nlm.nih.gov/22590618/
27. Chauhan SK, El Annan J, Ecoiffier T, et al. **Autoimmunity in dry eye is due to resistance of Th17 to Treg suppression.** *J Immunol*. 2009;182(3):1247-52.
   https://pubmed.ncbi.nlm.nih.gov/19155469/
   - Th17 resist Treg suppression (AUTO_TH).
28. Pflugfelder SC, Corrales RM, de Paiva CS. **T helper cytokines in dry eye disease.** *Exp Eye Res*. 2013;117:118-25.
   https://pubmed.ncbi.nlm.nih.gov/24012834/
29. Chotikavanich S, de Paiva CS, Li de Q, et al. **Production and activity of matrix metalloproteinase-9 on the ocular surface increase in dysfunctional tear syndrome.** *Invest Ophthalmol Vis Sci*. 2009;50(7):3203-9.
   https://pubmed.ncbi.nlm.nih.gov/19255163/
   - [cal] Tear MMP-9 8.39 ng/mL in controls, up to 381 ng/mL in severe DTS (MMP0, P8, P10).
30. Sambursky R, Davitt WF 3rd, Latkany R, et al. **Sensitivity and specificity of a point-of-care matrix metalloproteinase 9 immunoassay for diagnosing inflammation related to dry eye.** *JAMA Ophthalmol*. 2013;131(1):24-8.
   https://pubmed.ncbi.nlm.nih.gov/23307206/
   - [cal] Point-of-care MMP-9 positive at >= 40 ng/mL (P9).
31. Sambursky R, Davitt WF 3rd, Friedberg M, et al. **Prospective, multicenter, clinical evaluation of point-of-care matrix metalloproteinase-9 test for confirming dry eye disease.** *Cornea*. 2014;33(8):812-8.
   https://pubmed.ncbi.nlm.nih.gov/24977985/

## 6. Corneal nerves and neuropathic pain (각막신경 · 신경병성 통증)

32. Belmonte C, Nichols JJ, Cox SM, et al. **TFOS DEWS II pain and sensation report.** *Ocul Surf*. 2017;15(3):404-437.
   https://pubmed.ncbi.nlm.nih.gov/28736339/
33. Cruzat A, Qazi Y, Hamrah P. **In Vivo Confocal Microscopy of Corneal Nerves in Health and Disease.** *Ocul Surf*. 2017;15(1):15-47.
   https://pubmed.ncbi.nlm.nih.gov/27771327/
34. Hamrah P, Qazi Y, Shahatit B, et al. **Corneal Nerve and Epithelial Cell Alterations in Corneal Allodynia: An In Vivo Confocal Microscopy Case Series.** *Ocul Surf*. 2017;15(1):139-151.
   https://pubmed.ncbi.nlm.nih.gov/27816571/
35. Galor A, Covington D, Levitt AE, et al. **Neuropathic Ocular Pain due to Dry Eye is Associated with Multiple Comorbid Chronic Pain Syndromes.** *J Pain*. 2016;17(3):310-8.
   https://pubmed.ncbi.nlm.nih.gov/26606863/
36. Galor A, Batawi H, Felix ER, et al. **Incomplete response to artificial tears is associated with features of neuropathic ocular pain.** *Br J Ophthalmol*. 2016;100(6):745-9.
   https://pubmed.ncbi.nlm.nih.gov/26377416/
   - Sensitisation explains incomplete response to tears (SENS).

## 7. Outcome instruments (평가 지표)

37. Schiffman RM, Christianson MD, Jacobsen G, et al. **Reliability and validity of the Ocular Surface Disease Index.** *Arch Ophthalmol*. 2000;118(5):615-21.
   https://pubmed.ncbi.nlm.nih.gov/10815152/
   - [cal] OSDI normal range (P14).
38. Miller KL, Walt JG, Mink DR, et al. **Minimal clinically important difference for the ocular surface disease index.** *Arch Ophthalmol*. 2010;128(1):94-101.
   https://pubmed.ncbi.nlm.nih.gov/20065224/
39. Bron AJ, Evans VE, Smith JA. **Grading of corneal and conjunctival staining in the context of other dry eye tests.** *Cornea*. 2003;22(7):640-50.
   https://pubmed.ncbi.nlm.nih.gov/14508260/
   - Staining grading schemes (tCFS read-out).

## 8. Cyclosporine (사이클로스포린)

40. Tang-Liu DD, Acheampong A. **Ocular pharmacokinetics and safety of ciclosporin, a novel topical treatment for dry eye.** *Clin Pharmacokinet*. 2005;44(3):247-61.
   https://pubmed.ncbi.nlm.nih.gov/15762768/
   - [cal] Ocular-surface CsA >= 0.236 ug/g is immunomodulatory; negligible systemic exposure (EC50_CSA, K3).
41. Sall K, Stevenson OD, Mundorf TK, et al. **Two multicenter, randomized studies of the efficacy and safety of cyclosporine ophthalmic emulsion in moderate to severe dry eye disease. CsA Phase 3 Study Group.** *Ophthalmology*. 2000;107(4):631-9.
   https://pubmed.ncbi.nlm.nih.gov/10768324/
   - [cal] CsA 0.05/0.1 % beat vehicle on staining and categorised Schirmer; no dose-response (T17, T18).
42. Stevenson D, Tauber J, Reis BL. **Efficacy and safety of cyclosporin A ophthalmic emulsion in the treatment of moderate-to-severe dry eye disease: a dose-ranging, randomized trial. The Cyclosporin A Phase 2 Study Group.** *Ophthalmology*. 2000;107(5):967-74.
   https://pubmed.ncbi.nlm.nih.gov/10811092/
43. Kunert KS, Tisdale AS, Gipson IK. **Goblet cell numbers and epithelial proliferation in the conjunctiva of patients with dry eye syndrome treated with cyclosporine.** *Arch Ophthalmol*. 2002;120(3):330-7.
   https://pubmed.ncbi.nlm.nih.gov/11879137/
   - [cal] Goblet-cell numbers rise after 6 months of CsA (T19).
44. Tauber J, Schechter BA, Bacharach J, et al. **A Phase II/III, randomized, double-masked, vehicle-controlled, dose-ranging study of the safety and efficacy of OTX-101 in the treatment of dry eye disease.** *Clin Ophthalmol*. 2018;12:1921-1929.
   https://pubmed.ncbi.nlm.nih.gov/30323548/
45. Goldberg DF, Malhotra RP, Schechter BA, et al. **A Phase 3, Randomized, Double-Masked Study of OTX-101 Ophthalmic Solution 0.09% in the Treatment of Dry Eye Disease.** *Ophthalmology*. 2019;126(9):1230-1237.
   https://pubmed.ncbi.nlm.nih.gov/30965064/
   - [cal] OTX-101 0.09 %: >= 10 mm Schirmer gain 16.6 % vs 9.2 %; staining improved; symptoms ~-30 % in both arms (T12-T16).

## 9. Lifitegrast (리피테그라스트)

46. Perez VL, Pflugfelder SC, Zhang S, et al. **Lifitegrast, a Novel Integrin Antagonist for Treatment of Dry Eye Disease.** *Ocul Surf*. 2016;14(2):207-15.
   https://pubmed.ncbi.nlm.nih.gov/26807723/
   - LFA-1/ICAM-1 mechanism (IMAX_LIF, IR_LIF).
47. Sheppard JD, Torkildsen GL, Lonsdale JD, et al. **Lifitegrast ophthalmic solution 5.0% for treatment of dry eye disease: results of the OPUS-1 phase 3 study.** *Ophthalmology*. 2014;121(2):475-83.
   https://pubmed.ncbi.nlm.nih.gov/24289915/
48. Tauber J, Karpecki P, Latkany R, et al. **Lifitegrast Ophthalmic Solution 5.0% versus Placebo for Treatment of Dry Eye Disease: Results of the Randomized Phase III OPUS-2 Study.** *Ophthalmology*. 2015;122(12):2423-31.
   https://pubmed.ncbi.nlm.nih.gov/26365210/
   - [cal] OPUS-2: eye-dryness TE 12.61 (8.51-16.70); no inferior staining difference (T9, T11).
49. Holland EJ, Luchs J, Karpecki PM, et al. **Lifitegrast for the Treatment of Dry Eye Disease: Results of a Phase III, Randomized, Double-Masked, Placebo-Controlled Trial (OPUS-3).** *Ophthalmology*. 2017;124(1):53-60.
   https://pubmed.ncbi.nlm.nih.gov/28079022/
   - [cal] OPUS-3: eye-dryness TE 7.16 at day 84, 7.85 at day 14 (T9, T10).
50. Nichols KK, Holland E, Toyos MM, et al. **Ocular comfort assessment of lifitegrast ophthalmic solution 5.0% in OPUS-3, a Phase III randomized controlled trial.** *Clin Ophthalmol*. 2018;12:263-270.
   https://pubmed.ncbi.nlm.nih.gov/29440868/
51. Holland EJ, Jackson MA, Donnenfeld E, et al. **Efficacy of Lifitegrast Ophthalmic Solution, 5.0%, in Patients With Moderate to Severe Dry Eye Disease: A Post Hoc Analysis of 2 Randomized Clinical Trials.** *JAMA Ophthalmol*. 2021;139(11):1200-1208.
   https://pubmed.ncbi.nlm.nih.gov/34617974/

## 10. Loteprednol etabonate 0.25 % (로테프레드놀)

52. Korenfeld M, Nichols KK, Goldberg D, et al. **Safety of KPI-121 Ophthalmic Suspension 0.25% in Patients With Dry Eye Disease: A Pooled Analysis of 4 Multicenter, Randomized, Vehicle-Controlled Studies.** *Cornea*. 2021;40(5):564-570.
   https://pubmed.ncbi.nlm.nih.gov/32826644/
   - [cal] IOP elevation 0.6 % vs 0.2 % with 2-4 weeks QID (T25, T26).
53. Gupta PK, Venkateswaran N. **The role of KPI-121 0.25% in the treatment of dry eye disease: penetrating the mucus barrier to treat periodic flares.** *Ther Adv Ophthalmol*. 2021;13:25158414211012797.
   https://pubmed.ncbi.nlm.nih.gov/34017938/

## 11. Perfluorohexyloctane (퍼플루오로헥실옥탄)

54. Agarwal P, Khun D, Krösser S, et al. **Preclinical studies evaluating the effect of semifluorinated alkanes on ocular surface and tear fluid dynamics.** *Ocul Surf*. 2019;17(2):241-249.
   https://pubmed.ncbi.nlm.nih.gov/30831252/
   - Evaporation-blocking surface film (IMAX_PF).
55. Tauber J, Berdy GJ, Wirta DL, et al. **NOV03 for Dry Eye Disease Associated with Meibomian Gland Dysfunction: Results of the Randomized Phase 3 GOBI Study.** *Ophthalmology*. 2023;130(5):516-524.
   https://pubmed.ncbi.nlm.nih.gov/36574848/
   - [cal] GOBI: tCFS TE -0.97 (-1.40, -0.55), VAS dryness TE -7.6 at wk 8; -0.6 / -4.7 at wk 2 (T1, T2, T7, T8).
56. Sheppard JD, Kurata F, Epitropoulos AT, et al. **NOV03 for Signs and Symptoms of Dry Eye Disease Associated With Meibomian Gland Dysfunction: The Randomized Phase 3 MOJAVE Study.** *Am J Ophthalmol*. 2023;252:265-274.
   https://pubmed.ncbi.nlm.nih.gov/36948372/
   - [cal] MOJAVE: tCFS -2.3 vs -1.1, VAS dryness -29.4 vs -19.2 (T3-T6).
57. Fahmy AM, Harthan JS, Evans DG, et al. **Perfluorohexyloctane ophthalmic solution for dry eye disease: pooled analysis of two phase 3 clinical trials.** *Front Ophthalmol (Lausanne)*. 2024;4:1452422.
   https://pubmed.ncbi.nlm.nih.gov/39564145/

## 12. Varenicline nasal spray (바레니클린 비강분무)

58. Wirta D, Vollmer P, Paauw J, et al. **Efficacy and Safety of OC-01 (Varenicline Solution) Nasal Spray on Signs and Symptoms of Dry Eye Disease: The ONSET-2 Phase 3 Randomized Trial.** *Ophthalmology*. 2022;129(4):379-387.
   https://pubmed.ncbi.nlm.nih.gov/34767866/
   - [cal] ONSET-2: >= 10 mm Schirmer gain 47.3 % / 49.2 % vs 27.8 % at wk 4 (T21, T22).
59. Wirta D, Torkildsen GL, Boehmer B, et al. **ONSET-1 Phase 2b Randomized Trial to Evaluate the Safety and Efficacy of OC-01 (Varenicline Solution) Nasal Spray on Signs and Symptoms of Dry Eye Disease.** *Cornea*. 2022;41(10):1207-1216.
   https://pubmed.ncbi.nlm.nih.gov/36107843/
60. Nau J, Wyatt DJ, Rollema H, et al. **A Phase I, Open-label, Randomized, 2-Way Crossover Study to Evaluate the Relative Bioavailability of Intranasal and Oral Varenicline.** *Clin Ther*. 2021;43(9):1595-1607.
   https://pubmed.ncbi.nlm.nih.gov/34456060/
   - [cal] 0.12 mg nasal: Cmax 0.34 ng/mL, Tmax 2.0 h; dose-normalised exposure ~0.6 of oral (F_VAR, V_VAR, K1, K2).
61. Wu X, Zhang F, Yu M, et al. **Semi-PBPK Modeling and Simulation to Evaluate the Local and Systemic Pharmacokinetics of OC-01(Varenicline) Nasal Spray.** *Front Pharmacol*. 2022;13:910629.
   https://pubmed.ncbi.nlm.nih.gov/35873554/

## 13. Diquafosol and adjunctive therapy (디쿠아포솔 · 보조요법)

62. Matsumoto Y, Ohashi Y, Watanabe H, et al. **Efficacy and safety of diquafosol ophthalmic solution in patients with dry eye syndrome: a Japanese phase 2 clinical trial.** *Ophthalmology*. 2012;119(10):1954-60.
   https://pubmed.ncbi.nlm.nih.gov/22739038/
63. Takamura E, Tsubota K, Watanabe H, et al. **A randomised, double-masked comparison study of diquafosol versus sodium hyaluronate ophthalmic solutions in dry eye patients.** *Br J Ophthalmol*. 2012;96(10):1310-5.
   https://pubmed.ncbi.nlm.nih.gov/22914501/
   - [cal] Diquafosol non-inferior to hyaluronate on fluorescein staining at wk 4 (difference -0.03) (T23, T24).
64. Dry Eye Assessment and Management Study Research Group, Asbell PA, Maguire MG, et al. **n-3 Fatty Acid Supplementation for the Treatment of Dry Eye Disease.** *N Engl J Med*. 2018;378(18):1681-1690.
   https://pubmed.ncbi.nlm.nih.gov/29652551/
   - [cal] DREAM: placebo OSDI -12.5 at 12 months; no difference in signs (T29, T30).
65. Jones L, Downie LE, Korb D, et al. **TFOS DEWS II Management and Therapy Report.** *Ocul Surf*. 2017;15(3):575-628.
   https://pubmed.ncbi.nlm.nih.gov/28736343/
66. Vitali C, Bombardieri S, Jonsson R, et al. **Classification criteria for Sjögren's syndrome: a revised version of the European criteria proposed by the American-European Consensus Group.** *Ann Rheum Dis*. 2002;61(6):554-8.
   https://pubmed.ncbi.nlm.nih.gov/12006334/
