# EGPA (호산구 육아종증 다발혈관염) QSP Model — References (v2.0)

Verified on 2026-12-18 against PubMed E-utilities (esummary/efetch). Every PMID below was retrieved from NCBI and its title is copied verbatim from PubMed; checked with `python3 scripts/validate_refs.py egpa/egpa_references.md`.
v1.0 (2026-06-19) listed 60 references, of which 38 PMIDs pointed at unrelated papers; all 20 distinct papers among the 22 entries the validator passed are kept (MIRRA was listed twice; 2202311 passed on title similarity but is the 1990 giant cell arteritis criteria, so the Churg-Strauss criteria now cite 2202307), mis-linked citations that exist were given their real PMIDs, and the rest were replaced.
Entries in sections 3-5 carry a line saying what `egpa_mrgsolve_model.R` / `egpa_validation_checks.R` take from them (check IDs refer to `egpa_validation_checks.R`).


## 1. Disease definition, classification and epidemiology

1. Churg J, Strauss L. **Allergic granulomatosis, allergic angiitis, and periarteritis nodosa.** *Am J Pathol*. 1951. [PMID: 14819261](https://pubmed.ncbi.nlm.nih.gov/14819261/)
   — Original 1951 autopsy description of allergic granulomatosis and angiitis (asthma, eosinophilia, necrotising vasculitis).
2. Masi AT, Hunder GG, Lie JT et al. **The American College of Rheumatology 1990 criteria for the classification of Churg-Strauss syndrome (allergic granulomatosis and angiitis).** *Arthritis Rheum*. 1990. [PMID: 2202307](https://pubmed.ncbi.nlm.nih.gov/2202307/)
   — 1990 ACR classification criteria for Churg-Strauss syndrome (4 of 6 items incl. asthma and blood eosinophilia >10 %).
3. Jennette JC, Falk RJ, Bacon PA et al. **2012 revised International Chapel Hill Consensus Conference Nomenclature of Vasculitides.** *Arthritis Rheum*. 2013. [PMID: 23045170](https://pubmed.ncbi.nlm.nih.gov/23045170/)
   — Chapel Hill 2012 nomenclature: EGPA defined as an ANCA-associated small-vessel vasculitis with eosinophil-rich granulomatous inflammation.
4. Grayson PC, Ponte C, Suppiah R et al. **2022 American College of Rheumatology/European Alliance of Associations for Rheumatology Classification Criteria for Eosinophilic Granulomatosis With Polyangiitis.** *Arthritis Rheumatol*. 2022. [PMID: 35106968](https://pubmed.ncbi.nlm.nih.gov/35106968/)
   — 2022 ACR/EULAR classification criteria (weighted items: eosinophils >=1x10^9/L +5, obstructive airway disease +3, nasal polyps +3; total >=6 classifies EGPA).
5. Watts RA, Lane SE, Bentham G et al. **Epidemiology of systemic vasculitis: a ten-year study in the United Kingdom.** *Arthritis Rheum*. 2000. [PMID: 10693883](https://pubmed.ncbi.nlm.nih.gov/10693883/)
   — Norwich (UK) 10-year inception cohort: primary systemic vasculitis incidence 19.8 per million per year.
6. Guillevin L, Cohen P, Gayraud M et al. **Churg-Strauss syndrome. Clinical study and long-term follow-up of 96 patients.** *Medicine (Baltimore)*. 1999. [PMID: 9990352](https://pubmed.ncbi.nlm.nih.gov/9990352/)
   — 96-patient French cohort with long-term follow-up; natural history and relapse pattern.
7. Guillevin L, Lhote F, Gayraud M et al. **Prognostic factors in polyarteritis nodosa and Churg-Strauss syndrome. A prospective study in 342 patients.** *Medicine (Baltimore)*. 1996. [PMID: 8569467](https://pubmed.ncbi.nlm.nih.gov/8569467/)
   — Prognostic factors in PAN and Churg-Strauss syndrome (origin of the five-factor score).
8. Guillevin L, Pagnoux C, Seror R et al. **The Five-Factor Score revisited: assessment of prognoses of systemic necrotizing vasculitides based on the French Vasculitis Study Group (FVSG) cohort.** *Medicine (Baltimore)*. 2011. [PMID: 21200183](https://pubmed.ncbi.nlm.nih.gov/21200183/)
   — Five-Factor Score revisited (2011): FFS components used to stratify severe vs non-severe disease in the induction scenarios.
9. Comarmond C, Pagnoux C, Khellaf M et al. **Eosinophilic granulomatosis with polyangiitis (Churg-Strauss): clinical characteristics and long-term followup of the 383 patients enrolled in the French Vasculitis Study Group cohort.** *Arthritis Rheum*. 2013. [PMID: 23044708](https://pubmed.ncbi.nlm.nih.gov/23044708/)
   — French Vasculitis Study Group cohort of 383 EGPA patients: 31 % ANCA-positive, 35 % vs 22 % relapse by ANCA status. Model use: MPO-ANCA+ fraction of the virtual population and untreated hypereosinophilia (check S5).
10. Sablé-Fourtassou R, Cohen P, Mahr A et al. **Antineutrophil cytoplasmic antibodies and the Churg-Strauss syndrome.** *Ann Intern Med*. 2005. [PMID: 16263885](https://pubmed.ncbi.nlm.nih.gov/16263885/)
   — ANCA status splits EGPA into vasculitic (ANCA+) and eosinophilic-tissue (ANCA-) phenotypes.
11. Cottin V, Bel E, Bottero P et al. **Revisiting the systemic vasculitis in eosinophilic granulomatosis with polyangiitis (Churg-Strauss): A study of 157 patients by the Groupe d'Etudes et de Recherche sur les Maladies Orphelines Pulmonaires and the European Respiratory Society Taskforce on eosinophilic granulomatosis with polyangiitis (Churg-Strauss).** *Autoimmun Rev*. 2017. [PMID: 27671089](https://pubmed.ncbi.nlm.nih.gov/27671089/)
   — 157-patient GERMOP/ERS cohort: 31 % ANCA+, 59 % polyangiitis phenotype vs eosinophilic-tissue phenotype.
12. Cottin V, Bel E, Bottero P et al. **Respiratory manifestations of eosinophilic granulomatosis with polyangiitis (Churg-Strauss).** *Eur Respir J*. 2016. [PMID: 27587545](https://pubmed.ncbi.nlm.nih.gov/27587545/)
   — Respiratory manifestations of EGPA (asthma, sinusitis, eosinophilic infiltrates).
13. Vaglio A, Buzio C, Zwerina J. **Eosinophilic granulomatosis with polyangiitis (Churg-Strauss): state of the art.** *Allergy*. 2013. [PMID: 23330816](https://pubmed.ncbi.nlm.nih.gov/23330816/)
   — State-of-the-art EGPA review (diagnosis, staging, treatment).
14. Neumann T, Manger B, Schmid M et al. **Cardiac involvement in Churg-Strauss syndrome: impact of endomyocarditis.** *Medicine (Baltimore)*. 2009. [PMID: 19593229](https://pubmed.ncbi.nlm.nih.gov/19593229/)
   — Cardiac involvement / endomyocarditis as major determinant of mortality.
15. Wolf J, Bergner R, Mutallib S et al. **Neurologic complications of Churg-Strauss syndrome--a prospective monocentric study.** *Eur J Neurol*. 2010. [PMID: 20050889](https://pubmed.ncbi.nlm.nih.gov/20050889/)
   — Prospective study of neurologic complications (mononeuritis multiplex).
16. Mukhtyar C, Lee R, Brown D et al. **Modification and validation of the Birmingham Vasculitis Activity Score (version 3).** *Ann Rheum Dis*. 2009. [PMID: 19054820](https://pubmed.ncbi.nlm.nih.gov/19054820/)
   — BVAS version 3: the activity score whose value 0 defines remission in MIRRA, MANDARA and REOVAS.
17. Luqmani RA, Bacon PA, Moots RJ et al. **Birmingham Vasculitis Activity Score (BVAS) in systemic necrotizing vasculitis.** *QJM*. 1994. [PMID: 7820541](https://pubmed.ncbi.nlm.nih.gov/7820541/)
   — Original Birmingham Vasculitis Activity Score.
18. Exley AR, Bacon PA, Luqmani RA et al. **Development and initial validation of the Vasculitis Damage Index for the standardized clinical assessment of damage in the systemic vasculitides.** *Arthritis Rheum*. 1997. [PMID: 9041949](https://pubmed.ncbi.nlm.nih.gov/9041949/)
   — Vasculitis Damage Index (VDI) for cumulative damage.

## 2. Pathogenesis (eosinophils, IL-5, Th2, ANCA)

19. Vaglio A, Moosig F, Zwerina J. **Churg-Strauss syndrome: update on pathophysiology and treatment.** *Curr Opin Rheumatol*. 2012. [PMID: 22089097](https://pubmed.ncbi.nlm.nih.gov/22089097/)
   — Review of EGPA pathophysiology (Th2/Th17, eosinophil, ANCA axes) and treatment.
20. Rothenberg ME, Hogan SP. **The eosinophil.** *Annu Rev Immunol*. 2006. [PMID: 16551246](https://pubmed.ncbi.nlm.nih.gov/16551246/)
   — Eosinophil development, IL-5 dependence, trafficking and effector functions.
21. Gleich GJ. **Mechanisms of eosinophil-associated inflammation.** *J Allergy Clin Immunol*. 2000. [PMID: 10756213](https://pubmed.ncbi.nlm.nih.gov/10756213/)
   — Eosinophil granule proteins (MBP, ECP, EDN, EPO) and tissue damage.
22. Rosenberg HF, Dyer KD, Foster PS. **Eosinophils: changing perspectives in health and disease.** *Nat Rev Immunol*. 2013. [PMID: 23154224](https://pubmed.ncbi.nlm.nih.gov/23154224/)
   — Eosinophils: changing perspectives in health and disease (IL-5-driven marrow output, tissue homing, survival).
23. Khoury P, Grayson PC, Klion AD. **Eosinophils in vasculitis: characteristics and roles in pathogenesis.** *Nat Rev Rheumatol*. 2014. [PMID: 25003763](https://pubmed.ncbi.nlm.nih.gov/25003763/)
   — Eosinophils in vasculitis: characteristics and roles in EGPA pathogenesis.
24. Valent P, Klion AD, Horny HP et al. **Contemporary consensus proposal on criteria and classification of eosinophilic disorders and related syndromes.** *J Allergy Clin Immunol*. 2012. [PMID: 22460074](https://pubmed.ncbi.nlm.nih.gov/22460074/)
   — Consensus definitions of hypereosinophilia and eosinophilic disorders.
25. Jakiela B, Szczeklik W, Plutecka H et al. **Increased production of IL-5 and dominant Th2-type response in airways of Churg-Strauss syndrome patients.** *Rheumatology (Oxford)*. 2012. [PMID: 22772323](https://pubmed.ncbi.nlm.nih.gov/22772323/)
   — Airway IL-5 production and dominant Th2 response in Churg-Strauss syndrome (Th2 -> IL-5 node).
26. Kiene M, Csernok E, Müller A et al. **Elevated interleukin-4 and interleukin-13 production by T cell lines from patients with Churg-Strauss syndrome.** *Arthritis Rheum*. 2001. [PMID: 11229479](https://pubmed.ncbi.nlm.nih.gov/11229479/)
   — T-cell lines from CSS patients overproduce IL-4 and IL-13 (Th2 skewing).
27. Tsurikisawa N, Oshikata C, Watanabe M et al. **Innate immune response reflects disease activity in eosinophilic granulomatosis with polyangiitis.** *Clin Exp Allergy*. 2018. [PMID: 29908086](https://pubmed.ncbi.nlm.nih.gov/29908086/)
   — ILC2 count, TSLP, IL-33 track EGPA disease activity (innate type-2 / ILC2 node).
28. Jennette JC, Falk RJ. **Pathogenesis of antineutrophil cytoplasmic autoantibody-mediated disease.** *Nat Rev Rheumatol*. 2014. [PMID: 25003769](https://pubmed.ncbi.nlm.nih.gov/25003769/)
   — Pathogenesis of ANCA-mediated disease: MPO-ANCA neutrophil activation, NETs, complement.
29. Xiao H, Heeringa P, Hu P et al. **Antineutrophil cytoplasmic autoantibodies specific for myeloperoxidase cause glomerulonephritis and vasculitis in mice.** *J Clin Invest*. 2002. [PMID: 12370273](https://pubmed.ncbi.nlm.nih.gov/12370273/)
   — Anti-MPO antibodies alone cause glomerulonephritis and vasculitis in mice (causal MPO-ANCA arm).
30. Lyons PA, Rayner TF, Trivedi S et al. **Genetically distinct subsets within ANCA-associated vasculitis.** *N Engl J Med*. 2012. [PMID: 22808956](https://pubmed.ncbi.nlm.nih.gov/22808956/)
   — Genetically distinct subsets within AAV defined by PR3 vs MPO specificity.
31. Lyons PA, Peters JE, Alberici F et al. **Genome-wide association study of eosinophilic granulomatosis with polyangiitis reveals genomic loci stratified by ANCA status.** *Nat Commun*. 2019. [PMID: 31719529](https://pubmed.ncbi.nlm.nih.gov/31719529/)
   — EGPA GWAS: genetic loci differ between ANCA-positive and ANCA-negative EGPA (two-phenotype structure of the model).

## 3. Clinical trials used for calibration

32. Wechsler ME, Akuthota P, Jayne D et al. **Mepolizumab or Placebo for Eosinophilic Granulomatosis with Polyangiitis.** *N Engl J Med*. 2017. [PMID: 28514601](https://pubmed.ncbi.nlm.nih.gov/28514601/)
   — MIRRA (n = 136, mepolizumab 300 mg q4w vs placebo, 52 wk). Calibration: remission at wk 36 and 48, 32 % vs 3 % (checks M1, M2). Validation: >=24 wk accrued remission 28 % vs 3 % (M3, M4), no remission 47 % vs 81 % (M5, M6), relapse rate 1.14 vs 2.27/yr, ratio 0.50 (M7-M9), prednisone <=4 mg/d 44 % vs 7 % (M10, M11).
33. Wechsler ME, Nair P, Terrier B et al. **Benralizumab versus Mepolizumab for Eosinophilic Granulomatosis with Polyangiitis.** *N Engl J Med*. 2024. [PMID: 38393328](https://pubmed.ncbi.nlm.nih.gov/38393328/)
   — MANDARA (n = 140, benralizumab 30 mg vs mepolizumab 300 mg). Validation: remission 59 % vs 56 %, difference +3 (-13, 18) points (B1); GC withdrawal 41 % vs 26 % (B2); wk-52 eosinophils 32.4 vs 71.8 /uL (B3, B4).
34. Terrier B, Pugnet G, de Moreuil C et al. **Rituximab Versus Conventional Therapy for Remission Induction in Eosinophilic Granulomatosis With Polyangiitis : A Randomized Controlled Trial.** *Ann Intern Med*. 2025. [PMID: 40720835](https://pubmed.ncbi.nlm.nih.gov/40720835/)
   — REOVAS (n = 105, rituximab 1 g x2 vs conventional). Validation: BVAS 0 and prednisone <=7.5 mg at day 180, 63.5 % vs 60.4 %, RR 1.05 (checks I3-I5).
35. Ribi C, Cohen P, Pagnoux C et al. **Treatment of Churg-Strauss syndrome without poor-prognosis factors: a multicenter, prospective, randomized, open-label study of seventy-two patients.** *Arthritis Rheum*. 2008. [PMID: 18240234](https://pubmed.ncbi.nlm.nih.gov/18240234/)
   — CHUSPAN (n = 72, FFS 0, GC alone). Calibration: 93 % remission on GC alone (I1); validation: 35 % relapse, mostly in year 1 (I2).
36. Cohen P, Pagnoux C, Mahr A et al. **Churg-Strauss syndrome with poor-prognosis factors: A prospective multicenter trial comparing glucocorticoids and six or twelve cyclophosphamide pulses in forty-eight patients.** *Arthritis Rheum*. 2007. [PMID: 17471546](https://pubmed.ncbi.nlm.nih.gov/17471546/)
   — CHUSPAN poor-prognosis trial (n = 48): 6 vs 12 cyclophosphamide pulses. Model use: cyclophosphamide induction scenario for FFS >=1 disease (qualitative, 12 pulses fewer relapses).
37. Puéchal X, Pagnoux C, Baron G et al. **Adding Azathioprine to Remission-Induction Glucocorticoids for Eosinophilic Granulomatosis With Polyangiitis (Churg-Strauss), Microscopic Polyangiitis, or Polyarteritis Nodosa Without Poor Prognosis Factors: A Randomized, Controlled Trial.** *Arthritis Rheumatol*. 2017. [PMID: 28678392](https://pubmed.ncbi.nlm.nih.gov/28678392/)
   — CHUSPAN 2 (Puechal 2017, n = 95 incl. 51 EGPA): adding azathioprine to GC did not change 24-month failure/relapse (48 % vs 46 % in EGPA). Model use: justifies no azathioprine effect on relapse in the GC-only arm.
38. Bettiol A, Urban ML, Dagna L et al. **Mepolizumab for Eosinophilic Granulomatosis With Polyangiitis: A European Multicenter Observational Study.** *Arthritis Rheumatol*. 2022. [PMID: 34347947](https://pubmed.ncbi.nlm.nih.gov/34347947/)
   — European real-world cohort (n = 203): mepolizumab 100 vs 300 mg q4w give comparable complete response (30-36 % at 12-24 months). Validation: 300 - 100 mg remission difference ~0 (check B5).
39. Kim S, Marigowda G, Oren E et al. **Mepolizumab as a steroid-sparing treatment option in patients with Churg-Strauss syndrome.** *J Allergy Clin Immunol*. 2010. [PMID: 20513524](https://pubmed.ncbi.nlm.nih.gov/20513524/)
   — Open-label pilot (n = 7): mepolizumab allowed steroid tapering; manifestations recurred after cessation. Validation: rise of required prednisone after stopping mepolizumab (check W1).

## 4. Pharmacokinetics

40. Smith DA, Minthorn EA, Beerahee M. **Pharmacokinetics and pharmacodynamics of mepolizumab, an anti-interleukin-5 monoclonal antibody.** *Clin Pharmacokinet*. 2011. [PMID: 21348536](https://pubmed.ncbi.nlm.nih.gov/21348536/)
   — Mepolizumab PK/PD review: two-compartment model, terminal t1/2 ~20 d, SC bioavailability 64-75 %. Model use: mepolizumab PK parameters (check P1, mass-balance S3).
41. Yan L, Wang B, Chia YL et al. **Population Pharmacokinetic Modeling of Benralizumab in Adult and Adolescent Patients with Asthma.** *Clin Pharmacokinet*. 2019. [PMID: 30854591](https://pubmed.ncbi.nlm.nih.gov/30854591/)
   — Benralizumab popPK in asthma: CL 0.291 L/d, Vc 3.13 L, Vp 2.52 L, ka t1/2 3.54 d, F 58.9 %, t1/2 ~15.5 d. Model use: benralizumab PK parameters (check P2).
42. Chia YL, Yan L, Yu B et al. **Relationship Between Benralizumab Exposure and Efficacy for Patients With Severe Eosinophilic Asthma.** *Clin Pharmacol Ther*. 2019. [PMID: 30661249](https://pubmed.ncbi.nlm.nih.gov/30661249/)
   — Benralizumab exposure-response (SIROCCO/CALIMA): Q8W steady-state Cavg 1,066 ng/mL, EC90 for exacerbations 927 ng/mL. Validation: simulated 30 mg Q8W Cavg (check P3).
43. Pouliquen IJ, Austin D, Steinfeld J et al. **Justification of the Subcutaneous Mepolizumab Dose of 300 mg in Eosinophilic Granulomatosis With Polyangiitis and Hypereosinophilic Syndrome.** *Clin Ther*. 2021. [PMID: 34187697](https://pubmed.ncbi.nlm.nih.gov/34187697/)
   — Exposure-matching justification of mepolizumab 300 mg SC in EGPA/HES (no abstract in PubMed). Model use: 300 mg q4w as the EGPA reference dose and the 100 vs 300 mg comparison.
44. Rose JQ, Yurchak AM, Jusko WJ. **Dose dependent pharmacokinetics of prednisone and prednisolone in man.** *J Pharmacokinet Biopharm*. 1981. [PMID: 7310640](https://pubmed.ncbi.nlm.nih.gov/7310640/)
   — Dose-dependent prednisone/prednisolone PK with nonlinear protein binding. Model use: prednisolone clearance/volume, elimination t1/2 ~3 h (check P4).
45. Czock D, Keller F, Rasche FM et al. **Pharmacokinetics and pharmacodynamics of systemically administered glucocorticoids.** *Clin Pharmacokinet*. 2005. [PMID: 15634032](https://pubmed.ncbi.nlm.nih.gov/15634032/)
   — Review of systemic glucocorticoid PK/PD (prednisolone potency, receptor-mediated indirect effects). Model use: effect-compartment Emax model of prednisolone on Th2 drive and eosinophil production (EC50_G ~45 ng/mL).
46. Pasquiers B, Blanchet B, Puéchal X et al. **Comparison of rituximab induction and maintenance regimens in anti-neutrophil cytoplasmic antibodies (ANCA)-associated vasculitis: PK/PD modelling of ANCA and gammaglobulin levels in real-world patients.** *EBioMedicine*. 2025. [PMID: 41187618](https://pubmed.ncbi.nlm.nih.gov/41187618/)
   — Rituximab PK/PD model in AAV (n = 121): rituximab, ANCA and gammaglobulin kinetics; 1 g x2 and 375 mg/m2 x4 induction equivalent. Model use: two-compartment rituximab PK and MPO-ANCA (IgG) decline after plasmablast loss.

## 5. Pharmacodynamics / biomarkers

47. Laviolette M, Gossage DL, Gauvreau G et al. **Effects of benralizumab on airway eosinophils in asthmatic patients with sputum eosinophilia.** *J Allergy Clin Immunol*. 2013. [PMID: 23866823](https://pubmed.ncbi.nlm.nih.gov/23866823/)
   — Benralizumab phase I: blood eosinophils -100 % (day 28), bone marrow eosinophils undetectable, airway mucosal eosinophils -95.8 % (day 84). Validation: checks D3, D4, D5.
48. Kolbeck R, Kozhich A, Koike M et al. **MEDI-563, a humanized anti-IL-5 receptor alpha mAb with enhanced antibody-dependent cell-mediated cytotoxicity function.** *J Allergy Clin Immunol*. 2010. [PMID: 20513525](https://pubmed.ncbi.nlm.nih.gov/20513525/)
   — MEDI-563 (benralizumab) afucosylated anti-IL-5Ralpha with enhanced ADCC (EC50 ~1 pmol/L), depletes blood and marrow eosinophils. Model use: ADCC-driven kill term on IL-5Ralpha+ eosinophils (vs IL-5 neutralisation for mepolizumab).
49. Pham TH, Damera G, Newbold P et al. **Reductions in eosinophil biomarkers by benralizumab in patients with asthma.** *Respir Med*. 2016. [PMID: 26775606](https://pubmed.ncbi.nlm.nih.gov/26775606/)
   — Benralizumab lowers blood eosinophils, EDN and ECP while serum IL-5 rises. Model use (qualitative): eosinophil depletion by benralizumab is not accompanied by a fall in IL-5, consistent with receptor-targeted rather than ligand-targeted action.
50. Leckie MJ, ten Brinke A, Khan J et al. **Effects of an interleukin-5 blocking monoclonal antibody on eosinophils, airway hyper-responsiveness, and the late asthmatic response.** *Lancet*. 2000. [PMID: 11191542](https://pubmed.ncbi.nlm.nih.gov/11191542/)
   — Anti-IL-5 lowers blood and sputum eosinophils without abolishing tissue eosinophils. Model use: partial tissue-eosinophil response to IL-5 neutralisation.
51. Farahi N, Singh NR, Heard S et al. **Use of 111-Indium-labeled autologous eosinophils to establish the in vivo kinetics of human eosinophils in healthy subjects.** *Blood*. 2012. [PMID: 22993388](https://pubmed.ncbi.nlm.nih.gov/22993388/)
   — 111In-labelled eosinophils: intravascular residence 25.2 h with a marginated pool. Model use: blood eosinophil turnover rate constant.
52. Polzer K, Karonitsch T, Neumann T et al. **Eotaxin-3 is involved in Churg-Strauss syndrome--a serum marker closely correlating with disease activity.** *Rheumatology (Oxford)*. 2008. [PMID: 18397958](https://pubmed.ncbi.nlm.nih.gov/18397958/)
   — Serum eotaxin-3 correlates closely with EGPA activity. Model use: eotaxin-3 (CCL26) as tissue-homing driver and activity biomarker.
53. Thiel J, Rizzi M, Engesser M et al. **B cell repopulation kinetics after rituximab treatment in ANCA-associated vasculitides compared to rheumatoid arthritis, and connective tissue diseases: a longitudinal observational study on 120 patients.** *Arthritis Res Ther*. 2017. [PMID: 28521808](https://pubmed.ncbi.nlm.nih.gov/28521808/)
   — Rituximab B-cell repopulation: median 21 months in EGPA (26 in GPA/MPA, 9 in RA). Calibration: time to repopulation (check R1); validation: depletion at month 6 (R2).
54. Reff ME, Carner K, Chambers KS et al. **Depletion of B cells in vivo by a chimeric mouse human monoclonal antibody to CD20.** *Blood*. 1994. [PMID: 7506951](https://pubmed.ncbi.nlm.nih.gov/7506951/)
   — Chimeric anti-CD20 (rituximab) depletes B cells in vivo. Model use: CD20-mediated B-cell kill mechanism.
55. Rhen T, Cidlowski JA. **Antiinflammatory action of glucocorticoids--new mechanisms for old drugs.** *N Engl J Med*. 2005. [PMID: 16236742](https://pubmed.ncbi.nlm.nih.gov/16236742/)
   — Glucocorticoid anti-inflammatory mechanisms (GR transrepression of cytokine genes). Model use: GC inhibition of IL-5/Th2 and eosinophil survival.

## 6. Treatment guidelines and other therapies

56. Hellmich B, Sanchez-Alamo B, Schirmer JH et al. **EULAR recommendations for the management of ANCA-associated vasculitis: 2022 update.** *Ann Rheum Dis*. 2024. [PMID: 36927642](https://pubmed.ncbi.nlm.nih.gov/36927642/)
   — EULAR 2022 AAV management recommendations (EGPA: GC +/- CYC or RTX for severe; mepolizumab for relapsing/refractory).
57. Emmi G, Bettiol A, Gelain E et al. **Evidence-Based Guideline for the diagnosis and management of eosinophilic granulomatosis with polyangiitis.** *Nat Rev Rheumatol*. 2023. [PMID: 37161084](https://pubmed.ncbi.nlm.nih.gov/37161084/)
   — Evidence-based guideline for EGPA diagnosis and management (Emmi 2023).
58. Mohammad AJ, Hot A, Arndt F et al. **Rituximab for the treatment of eosinophilic granulomatosis with polyangiitis (Churg-Strauss).** *Ann Rheum Dis*. 2016. [PMID: 25467294](https://pubmed.ncbi.nlm.nih.gov/25467294/)
   — Rituximab in 41 EGPA patients: remission 34 % at 6 months, 49 % at 12 months; ANCA+ responded better.
59. Wechsler ME, Silver J, Wolff G et al. **Long-Term Safety and Efficacy of Mepolizumab in Eosinophilic Granulomatosis With Polyangiitis.** *Arthritis Rheumatol*. 2025. [PMID: 40008472](https://pubmed.ncbi.nlm.nih.gov/40008472/)
   — Long-term safety and efficacy of mepolizumab in EGPA (MIRRA open-label extension).
60. Moosig F, Gross WL, Herrmann K et al. **Targeting interleukin-5 in refractory and relapsing Churg-Strauss syndrome.** *Ann Intern Med*. 2011. [PMID: 21893636](https://pubmed.ncbi.nlm.nih.gov/21893636/)
   — Early mepolizumab study in refractory/relapsing CSS.
61. Canzian A, Venhoff N, Urban ML et al. **Use of Biologics to Treat Relapsing and/or Refractory Eosinophilic Granulomatosis With Polyangiitis: Data From a European Collaborative Study.** *Arthritis Rheumatol*. 2021. [PMID: 33001543](https://pubmed.ncbi.nlm.nih.gov/33001543/)
   — Biologics (mepolizumab, rituximab, omalizumab) in relapsing/refractory EGPA, European collaborative study.
62. Jachiet M, Samson M, Cottin V et al. **Anti-IgE Monoclonal Antibody (Omalizumab) in Refractory and Relapsing Eosinophilic Granulomatosis With Polyangiitis (Churg-Strauss): Data on Seventeen Patients.** *Arthritis Rheumatol*. 2016. [PMID: 26946346](https://pubmed.ncbi.nlm.nih.gov/26946346/)
   — Omalizumab (anti-IgE) in refractory and relapsing EGPA.
63. Bettiol A, Urban ML, Padoan R et al. **Benralizumab for eosinophilic granulomatosis with polyangiitis: a retrospective, multicentre, cohort study.** *Lancet Rheumatol*. 2023. [PMID: 38251561](https://pubmed.ncbi.nlm.nih.gov/38251561/)
   — Real-world benralizumab cohort in EGPA.
64. Ortega HG, Liu MC, Pavord ID et al. **Mepolizumab treatment in patients with severe eosinophilic asthma.** *N Engl J Med*. 2014. [PMID: 25199059](https://pubmed.ncbi.nlm.nih.gov/25199059/)
   — MENSA: mepolizumab in severe eosinophilic asthma (asthma dose 100 mg SC).
65. Jayne DRW, Merkel PA, Schall TJ et al. **Avacopan for the Treatment of ANCA-Associated Vasculitis.** *N Engl J Med*. 2021. [PMID: 33596356](https://pubmed.ncbi.nlm.nih.gov/33596356/)
   — ADVOCATE: avacopan (C5aR1 antagonist) in AAV.
66. Moosig F, Bremer JP, Hellmich B et al. **A vasculitis centre based management strategy leads to improved outcome in eosinophilic granulomatosis and polyangiitis (Churg-Strauss, EGPA): monocentric experiences in 150 patients.** *Ann Rheum Dis*. 2013. [PMID: 22887848](https://pubmed.ncbi.nlm.nih.gov/22887848/)
   — Vasculitis-centre-based management improves outcome in 150 EGPA patients.
67. Wechsler ME, Garpestad E, Flier SR et al. **Pulmonary infiltrates, eosinophilia, and cardiomyopathy following corticosteroid withdrawal in patients with asthma receiving zafirlukast.** *JAMA*. 1998. [PMID: 9466639](https://pubmed.ncbi.nlm.nih.gov/9466639/)
   — Leukotriene antagonist (zafirlukast) and unmasking of EGPA on steroid withdrawal.

## 7. Modelling methods

68. Elmokadem A, Riggs MM, Baron KT. **Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial.** *CPT Pharmacometrics Syst Pharmacol*. 2019. [PMID: 31652028](https://pubmed.ncbi.nlm.nih.gov/31652028/)
   — QSP and PBPK modelling with mrgsolve: the ODE engine used for this model.
69. Dayneka NL, Garg V, Jusko WJ. **Comparison of four basic models of indirect pharmacodynamic responses.** *J Pharmacokinet Biopharm*. 1993. [PMID: 8133465](https://pubmed.ncbi.nlm.nih.gov/8133465/)
   — Four basic indirect-response models: structure of the eosinophil production/loss and biomarker responses.
70. Mager DE, Jusko WJ. **Pharmacodynamic modeling of time-dependent transduction systems.** *Clin Pharmacol Ther*. 2001. [PMID: 11557908](https://pubmed.ncbi.nlm.nih.gov/11557908/)
   — Transduction models for delayed pharmacodynamic responses (GC and biologic effect delays).
71. Bauer RJ, Dedrick RL, White ML et al. **Population pharmacokinetics and pharmacodynamics of the anti-CD11a antibody hu1124 in human subjects with psoriasis.** *J Pharmacokinet Biopharm*. 1999. [PMID: 10826130](https://pubmed.ncbi.nlm.nih.gov/10826130/)
   — Population PK/PD of an anti-CD11a mAb with target-mediated disposition: template for mAb PK with target binding.

**Total: 71 PubMed-linked references**
