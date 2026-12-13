# C3 Glomerulopathy (C3G: DDD & C3GN) — QSP Model References

v2 (2026-12-13). Every PMID below was fetched from PubMed E-utilities and its title
compared with the citation (`python3 scripts/validate_refs.py c3g_references.md`).
v1 had 20/32 correct PMIDs; 8 pointed at unrelated papers and 4 had no PMID.
The **Used for** notes say where each source enters the model (`[LIT]`, `[FIT Cn]`,
held-out check `[VAL]`, or background).

모든 PMID는 PubMed E-utilities로 제목을 대조해 검증했습니다 (v1: 32편 중 20편만 일치).

## 1. Disease definition and classification · 질환 정의·분류

1. Pickering MC, D'Agati VD, Nester CM, et al. C3 glomerulopathy: consensus report. Kidney Int. 2013;84(6):1079-1089. [PMID: 24172683](https://pubmed.ncbi.nlm.nih.gov/24172683/) — C3-dominant IF definition; background.
2. Fakhouri F, Fremeaux-Bacchi V, Noel LH, Cook HT, Pickering MC. C3 glomerulopathy: a new classification. Nat Rev Nephrol. 2010;6(8):494-499. [PMID: 20606628](https://pubmed.ncbi.nlm.nih.gov/20606628/)
3. Smith RJH, Appel GB, Blom AM, et al. C3 glomerulopathy — understanding a rare complement-driven renal disease. Nat Rev Nephrol. 2019;15(3):129-143. [PMID: 30692664](https://pubmed.ncbi.nlm.nih.gov/30692664/) — model structure (fluid-phase AP dysregulation → glomerular C3 fragments).
4. Goodship TH, Cook HT, Fakhouri F, et al. Atypical hemolytic uremic syndrome and C3 glomerulopathy: conclusions from a "Kidney Disease: Improving Global Outcomes" (KDIGO) Controversies Conference. Kidney Int. 2017;91(3):539-551. [PMID: 27989322](https://pubmed.ncbi.nlm.nih.gov/27989322/)
5. Kidney Disease: Improving Global Outcomes (KDIGO) Glomerular Diseases Work Group. KDIGO 2021 Clinical Practice Guideline for the Management of Glomerular Diseases. Kidney Int. 2021;100(4S):S1-S276. [PMID: 34556256](https://pubmed.ncbi.nlm.nih.gov/34556256/) — RAASi for all, MMF + glucocorticoid for moderate–severe C3G; `RAASE` [LIT].
6. Sethi S, Fervenza FC. Membranoproliferative glomerulonephritis — a new look at an old entity. N Engl J Med. 2012;366(12):1119-1131. [PMID: 22435371](https://pubmed.ncbi.nlm.nih.gov/22435371/) — IC-MPGN vs C3G (`FCP`).

## 2. Natural history and prognosis · 자연경과·예후

7. Servais A, Noel LH, Roumenina LT, et al. Acquired and genetic complement abnormalities play a critical role in dense deposit disease and other C3 glomerulopathies. Kidney Int. 2012;82(4):454-464. [PMID: 22456601](https://pubmed.ncbi.nlm.nih.gov/22456601/) — C3NeF and variant prevalence in the virtual population.
8. Medjeral-Thomas NR, O'Shaughnessy MM, O'Regan JA, et al. C3 glomerulopathy: clinicopathologic features and predictors of outcome. Clin J Am Soc Nephrol. 2014;9(1):46-53. [PMID: 24178974](https://pubmed.ncbi.nlm.nih.gov/24178974/) — background (29 % ESRD at median 28 months).
9. Bomback AS, Santoriello D, Avasare RS, et al. C3 glomerulonephritis and dense deposit disease share a similar disease course in a large United States cohort of patients with C3 glomerulopathy. Kidney Int. 2018;93(4):977-985. [PMID: 29310824](https://pubmed.ncbi.nlm.nih.gov/29310824/) — [VAL] 72-month progression 39–42 %, DDD ≈ C3GN.
10. Zhang Y, Nester CM, Martin B, et al. Defining the complement biomarker profile of C3 glomerulopathy. Clin J Am Soc Nephrol. 2014;9(11):1876-1882. [PMID: 25341722](https://pubmed.ncbi.nlm.nih.gov/25341722/) — low C3/FB, raised sC5b-9 (structural checks).
11. Mirioglu S, et al. Prognostic factors and validation of the histologic chronicity score for C3 glomerulopathy: a registry analysis. Clin Kidney J. 2024. [PMID: 39421234](https://pubmed.ncbi.nlm.nih.gov/39421234/) — chronicity drives progression (`FIB`).
12. Ghaddar M, et al. Clinical and Histologic Predictors of Kidney Outcomes in C3 Glomerulopathy and Idiopathic Membranoproliferative GN. Clin J Am Soc Nephrol. 2025. [PMID: 40512548](https://pubmed.ncbi.nlm.nih.gov/40512548/)

## 3. Complement biochemistry · 보체 생화학

13. Schreiber RD, Pangburn MK, Lesavre PH, Muller-Eberhard HJ. Initiation of the alternative pathway of complement: recognition of activators by bound C3b and assembly of the entire pathway from six isolated proteins. Proc Natl Acad Sci U S A. 1978;75(8):3948-3952. [PMID: 279011](https://pubmed.ncbi.nlm.nih.gov/279011/)
14. Ricklin D, Hajishengallis G, Yang K, Lambris JD. Complement: a key system for immune surveillance and homeostasis. Nat Immunol. 2010;11(9):785-797. [PMID: 20720586](https://pubmed.ncbi.nlm.nih.gov/20720586/)
15. Harboe M, Ulvund G, Vien L, Fung M, Mollnes TE. The quantitative role of alternative pathway amplification in classical pathway induced terminal complement activation. Clin Exp Immunol. 2004;138(3):439-446. [PMID: 15544620](https://pubmed.ncbi.nlm.nih.gov/15544620/) — `AMP` 0.7 (AP amplification of IC-initiated cleavage).
16. Charlesworth JA, Peake PW, Golding J, et al. Hypercatabolism of C3 and C4 in active and inactive systemic lupus erythematosus. Ann Rheum Dis. 1989;48(2):153-159. [PMID: 2784659](https://pubmed.ncbi.nlm.nih.gov/2784659/) — normal C3 FCR (`FCR0`).
17. Volanakis JE, Barnum SR, Giddens M, Galla JH. Renal filtration and catabolism of complement protein D. N Engl J Med. 1985;312(7):395-399. [PMID: 3844050](https://pubmed.ncbi.nlm.nih.gov/3844050/) — factor D rises as GFR falls (`FDGFR`, danicopan).

## 4. Genetics and autoantibodies · 유전학·자가항체

18. Zhang Y, Meyer NC, Wang K, et al. Causes of alternative pathway dysregulation in dense deposit disease. Clin J Am Soc Nephrol. 2012;7(2):265-274. [PMID: 22223606](https://pubmed.ncbi.nlm.nih.gov/22223606/)
19. Marinozzi MC, Chauvet S, Le Quintrec M, et al. C5 nephritic factors drive the biological phenotype of C3 glomerulopathies. Kidney Int. 2017;92(5):1232-1241. [PMID: 28712854](https://pubmed.ncbi.nlm.nih.gov/28712854/) — `C5NEF`.
20. Corvillo F, Okrój M, Nozal P, et al. Nephritic factors: an overview of classification, diagnostic tools and clinical associations. Front Immunol. 2019;10:886. [PMID: 31068950](https://pubmed.ncbi.nlm.nih.gov/31068950/)
21. Gale DP, de Jorge EG, Cook HT, et al. Identification of a mutation in complement factor H-related protein 5 in patients of Cypriot origin with glomerulonephritis. Lancet. 2010;376(9743):794-801. [PMID: 20800271](https://pubmed.ncbi.nlm.nih.gov/20800271/)
22. Athanasiou Y, Voskarides K, Gale DP, et al. Familial C3 glomerulopathy associated with CFHR5 mutations: clinical characteristics of 91 patients in 16 pedigrees. Clin J Am Soc Nephrol. 2011;6(6):1436-1446. [PMID: 21566112](https://pubmed.ncbi.nlm.nih.gov/21566112/)

## 5. Immunosuppression · 면역억제 치료

23. Rabasco C, Cavero T, Román E, et al. Effectiveness of mycophenolate mofetil in C3 glomerulonephritis. Kidney Int. 2015;88(5):1153-1160. [PMID: 26221755](https://pubmed.ncbi.nlm.nih.gov/26221755/) — [FIT C1] untreated 5-y renal survival 72 %; [VAL] remission 86/25 %, MMF 5-y survival 100 %.
24. Caravaca-Fontán F, Díaz-Encarnación MM, Lucientes L, et al. Mycophenolate mofetil in C3 glomerulopathy and pathogenic drivers of the disease. Clin J Am Soc Nephrol. 2020;15(9):1287-1298. [PMID: 32816888](https://pubmed.ncbi.nlm.nih.gov/32816888/) — [FIT C4] MMF + steroid remission 79 %; [VAL] relapse 33 % after stopping; genetic forms partial remission only.

## 6. Kidney transplantation · 신장이식 재발

25. Zand L, Lorenz EC, Cosio FG, et al. Clinical findings, pathology, and outcomes of C3GN after kidney transplantation. J Am Soc Nephrol. 2014;25(5):1110-1117. [PMID: 24357668](https://pubmed.ncbi.nlm.nih.gov/24357668/) — [VAL] recurrence 66.7 %, median 28 months, graft failure in 50 % of recurrences.
26. Tarragón B, Peleg Y, Jagannathan G, et al. C3 glomerulopathy recurs early after kidney transplantation in serial biopsies performed within the first 2 years after transplantation. Clin J Am Soc Nephrol. 2024;19(9):1129-1138. [PMID: 39116277](https://pubmed.ncbi.nlm.nih.gov/39116277/)
27. Ruiz-Cabello JE, et al. Natural History and Progression of Recurrent C3 Glomerulopathy and Primary Immune-Complex Membranoproliferative GN in Kidney Transplantation. Clin J Am Soc Nephrol. 2026. [PMID: 42462202](https://pubmed.ncbi.nlm.nih.gov/42462202/) — [VAL] 58 % graft failure after recurrence.

## 7. Extrarenal manifestations · 신장외 병변 (background)

28. Mullins RF, Aptsiauri N, Hageman GS. Drusen associated with aging and age-related macular degeneration contain proteins common to extracellular deposits associated with atherosclerosis, elastosis, amyloidosis, and dense deposit disease. FASEB J. 2000;14(7):835-846. [PMID: 10783137](https://pubmed.ncbi.nlm.nih.gov/10783137/)
29. West CD, McAdams AJ. Familial incidence of C3 nephritic factor, partial lipodystrophy and membranoproliferative glomerulonephritis. QJM. 1990;75(1):387-394. [PMID: 2385743](https://pubmed.ncbi.nlm.nih.gov/2385743/)
30. Duvall-Young J, MacDonald MK, McKechnie NM. Fundus changes in (type II) mesangiocapillary glomerulonephritis simulating drusen: a histopathological report. Br J Ophthalmol. 1989;73(4):297-302. [PMID: 2713310](https://pubmed.ncbi.nlm.nih.gov/2713310/) — v1 PMID 2713370 was wrong.

## 8. Renal function · 신기능 평가

31. Levey AS, Stevens LA, Schmid CH, et al. A new equation to estimate glomerular filtration rate. Ann Intern Med. 2009;150(9):604-612. [PMID: 19414839](https://pubmed.ncbi.nlm.nih.gov/19414839/)

## 9. Iptacopan (oral factor B inhibitor) · 이프타코판

32. Schubart A, Anderson K, Mainolfi N, et al. Small-molecule factor B inhibitor for the treatment of complement-mediated diseases. Proc Natl Acad Sci U S A. 2019;116(16):7926-7931. [PMID: 30926668](https://pubmed.ncbi.nlm.nih.gov/30926668/)
33. Baltcheva I, et al. Randomised, phase 1 evaluation of the safety, tolerability, pharmacokinetics and pharmacodynamics of iptacopan in healthy volunteers. Br J Pharmacol. 2026. [PMID: 41701988](https://pubmed.ncbi.nlm.nih.gov/41701988/) — [LIT] t½ 18.4–25 h; [FIT C0] 67 % AP inhibition 24 h after the last dose.
34. Kulmatycki K, et al. Safety, pharmacokinetics, and pharmacodynamics of supratherapeutic multiple doses of iptacopan in healthy participants. Eur J Drug Metab Pharmacokinet. 2026. [PMID: 43033360](https://pubmed.ncbi.nlm.nih.gov/43033360/) — Tmax 1–2 h, dose-proportional at 100–200 mg bid.
35. James AD, et al. Absorption, distribution, metabolism, and excretion of [14C]iptacopan in healthy male volunteers and in in vivo and in vitro studies. Drug Metab Dispos. 2023. [PMID: 37308298](https://pubmed.ncbi.nlm.nih.gov/37308298/) — single-dose t½ 12.3 h; factor B binding.
36. Wong E, Nester C, Cavero T, et al. Efficacy and safety of iptacopan in patients with C3 glomerulopathy. Kidney Int Rep. 2023;8(12):2754-2764. [PMID: 38106570](https://pubmed.ncbi.nlm.nih.gov/38106570/) — [VAL] native cohort UPCR −45 % at 12 weeks. (v1 cited this as a conference abstract without a PMID.)
37. Nester CM, Eisenberger U, Karras A, et al. Iptacopan reduces proteinuria and stabilizes kidney function in C3 glomerulopathy. Kidney Int Rep. 2025;10(2):432-446. [PMID: 39990880](https://pubmed.ncbi.nlm.nih.gov/39990880/) — [FIT C3] C3 ratio 3.53 at 12 months; [VAL] UPCR −57 %, eGFR +6.83.
38. Kavanagh D, Bomback AS, Vivarelli M, et al. Oral iptacopan therapy in patients with C3 glomerulopathy: a randomised, double-blind, parallel group, multicentre, placebo-controlled, phase 3 study. Lancet. 2025;406(10512):1587-1598. [PMID: 41016405](https://pubmed.ncbi.nlm.nih.gov/41016405/) — APPEAR-C3G; [FIT C2] 6-month UPCR −30.2 % vs +7.6 %. (v1 gave the first author as Bomback.)
39. Peffault de Latour R, Röth A, Kulasekararaj AG, et al. Oral iptacopan monotherapy in paroxysmal nocturnal hemoglobinuria. N Engl J Med. 2024;390(11):994-1008. [PMID: 38477987](https://pubmed.ncbi.nlm.nih.gov/38477987/) — v1 PMID 38477986 was wrong.
40. Perkovic V, Barratt J, Rovin B, et al. Alternative complement pathway inhibition with iptacopan in IgA nephropathy. N Engl J Med. 2025;392(6):531-543. [PMID: 39453772](https://pubmed.ncbi.nlm.nih.gov/39453772/) — v1 had the wrong first author (Rondeau) and PMID 39476353.

## 10. Pegcetacoplan (C3/C3b inhibitor) · 페그세타코플란

41. Crass RL, et al. Population pharmacokinetic and pharmacokinetic/pharmacodynamic analyses of pegcetacoplan in patients with paroxysmal nocturnal hemoglobinuria. Drugs R D. 2024. [PMID: 39612158](https://pubmed.ncbi.nlm.nih.gov/39612158/) — [LIT] Css ≥ 600 µg/mL, effective t½ 8.6 d.
42. Hillmen P, Szer J, Weitz I, et al. Pegcetacoplan versus eculizumab in paroxysmal nocturnal hemoglobinuria. N Engl J Med. 2021;384(11):1028-1037. [PMID: 33730455](https://pubmed.ncbi.nlm.nih.gov/33730455/) — v1 PMID 33730470 was wrong.
43. Dixon BP, Greenbaum LA, Huang L, et al. Clinical safety and efficacy of pegcetacoplan in a phase 2 study of patients with C3 glomerulopathy and other complement-mediated glomerular diseases. Kidney Int Rep. 2023;8(11):2284-2293. [PMID: 38025230](https://pubmed.ncbi.nlm.nih.gov/38025230/) — [VAL] UPCR −50.9 % at 48 weeks, C3 6-fold, sC5b-9 −57 %.
44. Fakhouri F, Bomback AS, Ariceta G, et al. Trial of pegcetacoplan in C3 glomerulopathy and immune-complex MPGN. N Engl J Med. 2025. [PMID: 41337715](https://pubmed.ncbi.nlm.nih.gov/41337715/) — VALIANT; [VAL] UPCR −67.2 % vs +2.9 %, ≥50 % reduction 60 vs 5 %, composite 49 vs 3 %.
45. Nester CM, Bomback AS, Ariceta G, et al. Pegcetacoplan in C3 glomerulopathy and primary immune-complex MPGN (VALIANT open-label period). J Am Soc Nephrol. 2026. [PMID: 43024395](https://pubmed.ncbi.nlm.nih.gov/43024395/) — [VAL] eGFR change week 26: −1.2 vs −7.9. (Replaces v1's untraceable "kidney transplant" web link.)
46. Vivarelli M, et al. Pegcetacoplan for adolescents with C3 glomerulopathy or primary immune complex membranoproliferative GN: phase 3 VALIANT subgroup analysis. Clin J Am Soc Nephrol. 2026. [PMID: 42133432](https://pubmed.ncbi.nlm.nih.gov/42133432/)

## 11. Eculizumab / ravulizumab (anti-C5) · 에쿨리주맙·라불리주맙

47. Bomback AS, Smith RJ, Barile GR, et al. Eculizumab for dense deposit disease and C3 glomerulonephritis. Clin J Am Soc Nephrol. 2012;7(5):748-756. [PMID: 22403278](https://pubmed.ncbi.nlm.nih.gov/22403278/)
48. Le Quintrec M, Lapeyraque AL, Lionet A, et al. Patterns of clinical response to eculizumab in patients with C3 glomerulopathy. Am J Kidney Dis. 2018;72(1):84-92. [PMID: 29429752](https://pubmed.ncbi.nlm.nih.gov/29429752/) — [VAL] global 23 %, partial 23 %, none 54 %. (v1 PMID 29471986 was wrong.)
49. Ruggenenti P, Daina E, Gennarini A, et al. C5 convertase blockade in membranoproliferative glomerulonephritis: a single-arm clinical trial. Am J Kidney Dis. 2019;74(2):224-238. [PMID: 30929851](https://pubmed.ncbi.nlm.nih.gov/30929851/) — [VAL] proteinuria 6.03 → 3.74 g/d at 24 weeks; sC5b-9 normalised, C3 unchanged. (v1 PMID 30926258 was wrong.)
50. Lee JW, Sicre de Fontbrune F, Wong Lee Lee L, et al. Ravulizumab (ALXN1210) vs eculizumab in adult patients with PNH naive to complement inhibitors: the 301 study. Blood. 2019;133(6):530-539. [PMID: 30510080](https://pubmed.ncbi.nlm.nih.gov/30510080/) — v1 PMID 30480560 was wrong.
51. Peffault de Latour R, Brodsky RA, Ortiz S, et al. Pharmacokinetic and pharmacodynamic effects of ravulizumab and eculizumab on complement component 5 in adults with paroxysmal nocturnal haemoglobinuria. Br J Haematol. 2020;191(3):476-485. [PMID: 32449174](https://pubmed.ncbi.nlm.nih.gov/32449174/) — [LIT] ravulizumab t½ 49.7 d; free C5 < 0.5 µg/mL throughout.
52. Ter Avest M, et al. Model-informed precision dosing of eculizumab in patients with paroxysmal nocturnal hemoglobinuria. Clin Pharmacokinet. 2025. [PMID: 40560515](https://pubmed.ncbi.nlm.nih.gov/40560515/) — 2-compartment eculizumab PK.

## 12. Factor D and C5aR1 inhibitors · Danicopan / Avacopan

53. Nester C, Appel GB, Bomback AS, et al. Clinical outcomes of patients with C3G or IC-MPGN treated with the factor D inhibitor danicopan: final results from two phase 2 studies. Am J Nephrol. 2022;53(10):687-700. [PMID: 36423588](https://pubmed.ncbi.nlm.nih.gov/36423588/) — [VAL falsifier] incomplete AP inhibition and limited response.
54. Chen J, et al. Population PK-PD modeling of danicopan add-on therapy in participants with paroxysmal nocturnal hemoglobinuria treated with ravulizumab or eculizumab. CPT Pharmacometrics Syst Pharmacol. 2026. [PMID: 41757870](https://pubmed.ncbi.nlm.nih.gov/41757870/) — [LIT] IC50 12 ng/mL, IC90 108 ng/mL.
55. Lee JW, Griffin M, Kim JS, et al. Addition of danicopan to ravulizumab or eculizumab in patients with paroxysmal nocturnal haemoglobinuria and clinically significant extravascular haemolysis (ALPHA): a double-blind, randomised, phase 3 trial. Lancet Haematol. 2023;10(12):e955-e965. [PMID: 38030318](https://pubmed.ncbi.nlm.nih.gov/38030318/) — v1 gave a journal link and the wrong first author.
56. Bomback AS, Herlitz LC, Kedia PP, et al. Safety and efficacy of avacopan in patients with complement 3 glomerulopathy: randomized, double-blind clinical trial. J Am Soc Nephrol. 2025;36(3):487-499. [PMID: 39392695](https://pubmed.ncbi.nlm.nih.gov/39392695/) — ACCOLADE; [VAL falsifier] no difference in activity index or UPCR.
57. Jayne DRW, Merkel PA, Schall TJ, Bekker P; ADVOCATE Study Group. Avacopan for the treatment of ANCA-associated vasculitis. N Engl J Med. 2021;384(7):599-609. [PMID: 33596356](https://pubmed.ncbi.nlm.nih.gov/33596356/)
58. Mohrmann C, et al. A phase 1 study evaluating the pharmacokinetics and safety of avacopan in participants with end-stage kidney disease on hemodialysis. J Clin Pharmacol. 2026. [PMID: 42030010](https://pubmed.ncbi.nlm.nih.gov/42030010/)
59. Khandelwal P, et al. Complement inhibitors for C3 glomerulopathy and primary immune complex membranoproliferative glomerulonephritis: a systematic review and Bayesian network meta-analysis. Clin J Am Soc Nephrol. 2026. [PMID: 43050283](https://pubmed.ncbi.nlm.nih.gov/43050283/)

---
*Removed from v1:* the "Bomback 2024 Kidney Int Rep" avacopan web link (no traceable publication) and the "Wiebe 2023" conference abstract (superseded by Wong 2023, ref. 36). Journal volume/page details for 2025–2026 papers were taken from PubMed where available and are left incomplete otherwise.
