# References — Autoimmune polyendocrine syndrome type 1 (APS-1 / APECED) QSP model v2

Every PMID below was fetched from PubMed E-utilities on 2026-12-12 and its title checked against the citation
(`python3 scripts/validate_refs.py autoimmune-polyendocrinopathy/aps_references.md`). The note after each entry says where it is used
(check IDs refer to `aps_calibration.csv`). v1 listed 60 references, 26 of them with correct PMIDs.

## 1. Natural history and cohorts (calibration of the virtual population)

1. Ahonen P et al. Clinical variation of autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy (APECED) in a series of 68 patients. *N Engl J Med*. 1990. [PubMed 2348835](https://pubmed.ncbi.nlm.nih.gov/2348835/) — 68 Finnish patients: CMC 100 %, hypoparathyroidism 79 %, adrenal failure 72 %; first sign oral candidiasis in 60 % (F1, F3, F5, H1, H4)
2. Perheentupa J et al. Autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy. *J Clin Endocrinol Metab*. 2006. [PubMed 16684821](https://pubmed.ncbi.nlm.nih.gov/16684821/) — 91 Finnish patients: first manifestation includes CMC 60 %, hypoparathyroidism 32 %, adrenal failure 5 %; diabetes and hypothyroidism toward middle age (H1-H3)
3. Bruserud Ø et al. A Longitudinal Follow-up of Autoimmune Polyendocrine Syndrome Type 1. *J Clin Endocrinol Metab*. 2016. [PubMed 27253668](https://pubmed.ncbi.nlm.nih.gov/27253668/) — 52 Norwegian patients, 20-y follow-up: prevalence and median onset ages (hypoparathyroidism 73 %/9 y, PAI 63 %/13 y, CMC 77 %/7.5 y, hypothyroidism 19 %/22 y, diabetes 8 %/33 y); IFN-omega antibodies 49/52; NALP5 in 49 % of hypoparathyroid; GAD65 in 22 (F1-F10, H5, H7, H10, H11)
4. Orlova EM et al. Expanding the Phenotypic and Genotypic Landscape of Autoimmune Polyendocrine Syndrome Type 1. *J Clin Endocrinol Metab*. 2017. [PubMed 28911151](https://pubmed.ncbi.nlm.nih.gov/28911151/) — 112 Russian patients; IFN-omega antibodies in all but one (H5)
5. Ferre EM et al. Redefined clinical features and diagnostic criteria in autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy. *JCI Insight*. 2016. [PubMed 27588307](https://pubmed.ncbi.nlm.nih.gov/27588307/) — 35 American patients: non-triad manifestations common, diagnostic dyad delayed (context; limitation)
6. Wolff AS et al. Autoimmune polyendocrine syndrome type 1 in Norway: phenotypic variation, autoantibodies, and novel mutations in the autoimmune regulator gene. *J Clin Endocrinol Metab*. 2007. [PubMed 17118990](https://pubmed.ncbi.nlm.nih.gov/17118990/) — Norwegian cohort: phenotypes, autoantibodies and AIRE mutations (context)
7. Husebye ES et al. Autoimmune Polyendocrine Syndromes. *N Engl J Med*. 2018. [PubMed 29562162](https://pubmed.ncbi.nlm.nih.gov/29562162/) — Review of autoimmune polyendocrine syndromes (overview)
8. Constantine GM et al. Lessons from primary immunodeficiencies: Autoimmune regulator and autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy. *Immunol Rev*. 2019. [PubMed 30565240](https://pubmed.ncbi.nlm.nih.gov/30565240/) — AIRE and APECED review (mechanism overview)
9. Kisand K et al. Autoimmune polyendocrinopathy candidiasis ectodermal dystrophy: known and novel aspects of the syndrome. *Ann N Y Acad Sci*. 2011. [PubMed 22236432](https://pubmed.ncbi.nlm.nih.gov/22236432/) — Known and novel aspects of APECED (overview)

## 2. AIRE and thymic tolerance

10. Finnish-German APECED Consortium. An autoimmune disease, APECED, caused by mutations in a novel gene featuring two PHD-type zinc-finger domains. *Nat Genet*. 1997. [PubMed 9398840](https://pubmed.ncbi.nlm.nih.gov/9398840/) — AIRE identified (Finnish-German consortium) (AIRE parameter)
11. Nagamine K et al. Positional cloning of the APECED gene. *Nat Genet*. 1997. [PubMed 9398839](https://pubmed.ncbi.nlm.nih.gov/9398839/) — Positional cloning of the APECED gene (AIRE parameter)
12. Anderson MS et al. Projection of an immunological self shadow within the thymus by the aire protein. *Science*. 2002. [PubMed 12376594](https://pubmed.ncbi.nlm.nih.gov/12376594/) — Aire drives tissue-restricted antigen expression in mTEC; escape of autoreactive T cells (expansion module)
13. Mathis D et al. Aire. *Annu Rev Immunol*. 2009. [PubMed 19302042](https://pubmed.ncbi.nlm.nih.gov/19302042/) — Aire review (expansion module)

## 3. Effector mechanisms: IFN-gamma, CMC and anti-cytokine autoantibodies

14. Oikonomou V et al. The Role of Interferon-γ in Autoimmune Polyendocrine Syndrome Type 1. *N Engl J Med*. 2024. [PubMed 38810185](https://pubmed.ncbi.nlm.nih.gov/38810185/) — APS-1 is IFN-gamma-driven; ruxolitinib in 5 patients: remission of oral candidiasis, thyroiditis and other manifestations; TSH normal after stopping levothyroxine (IFN-gamma activity, IRX, H33, H36)
15. Break TJ et al. Aberrant type 1 immunity drives susceptibility to mucosal fungal infections. *Science*. 2021. [PubMed 33446526](https://pubmed.ncbi.nlm.nih.gov/33446526/) — Excess type 1 immunity damages the mucosal barrier and drives CMC in AIRE deficiency (barrier term in SUS)
16. Philippot Q et al. Candidiasis in patients with APS-1: low IL-17, high IFN-γ, or both? *Curr Opin Immunol*. 2021. [PubMed 34455138](https://pubmed.ncbi.nlm.nih.gov/34455138/) — Low IL-17 vs high IFN-gamma in APS-1 candidiasis (SUS has both terms)
17. Kisand K et al. Chronic mucocutaneous candidiasis in APECED or thymoma patients correlates with autoimmunity to Th17-associated cytokines. *J Exp Med*. 2010. [PubMed 20123959](https://pubmed.ncbi.nlm.nih.gov/20123959/) — Neutralising IL-22 (91 %) and IL-17F (75 %) antibodies precede CMC (AI22, H6)
18. Puel A et al. Autoantibodies against IL-17A, IL-17F, and IL-22 in patients with chronic mucocutaneous candidiasis and autoimmune polyendocrine syndrome type I. *J Exp Med*. 2010. [PubMed 20123958](https://pubmed.ncbi.nlm.nih.gov/20123958/) — Autoantibodies against IL-17A, IL-17F and IL-22 in APS-1 with CMC (AI22)
19. Puel A et al. Chronic mucocutaneous candidiasis in humans with inborn errors of interleukin-17 immunity. *Science*. 2011. [PubMed 21350122](https://pubmed.ncbi.nlm.nih.gov/21350122/) — IL-17 immunity defects cause CMC (context for Th17 defence)
20. Meager A et al. Anti-interferon autoantibodies in autoimmune polyendocrinopathy syndrome type 1. *PLoS Med*. 2006. [PubMed 16784312](https://pubmed.ncbi.nlm.nih.gov/16784312/) — Anti-interferon antibodies in nearly all APS-1 patients, persistent (AIFN, H5, X5)
21. Bastard P et al. Autoantibodies neutralizing type I IFNs are present in ~4% of uninfected individuals over 70 years old and account for ~20% of COVID-19 deaths. *Sci Immunol*. 2021. [PubMed 34413139](https://pubmed.ncbi.nlm.nih.gov/34413139/) — Type I IFN-neutralising antibodies in the general population (context)

## 4. Organ-specific autoantibodies and adrenal autoimmunity

22. Alimohammadi M et al. Autoimmune polyendocrine syndrome type 1 and NALP5, a parathyroid autoantigen. *N Engl J Med*. 2008. [PubMed 18322283](https://pubmed.ncbi.nlm.nih.gov/18322283/) — NALP5 antibodies in 49 % of hypoparathyroid APS-1 patients, absent without hypoparathyroidism (ANL, H7, H8)
23. Söderbergh A et al. Prevalence and clinical associations of 10 defined autoantibodies in autoimmune polyendocrine syndrome type I. *J Clin Endocrinol Metab*. 2004. [PubMed 14764761](https://pubmed.ncbi.nlm.nih.gov/14764761/) — 10 autoantibodies in 90 APS-1 patients: 21-hydroxylase OR 7.8 for Addison; GAD65 tracks intestinal dysfunction (H9, H11, AGD)
24. Winqvist O et al. 21-Hydroxylase, a major autoantigen in idiopathic Addison's disease. *Lancet*. 1992. [PubMed 1351548](https://pubmed.ncbi.nlm.nih.gov/1351548/) — 21-hydroxylase as the major adrenal autoantigen (A21)
25. Betterle C et al. Autoimmune adrenal insufficiency and autoimmune polyendocrine syndromes: autoantibodies, autoantigens, and their applicability in diagnosis and disease prediction. *Endocr Rev*. 2002. [PubMed 12050123](https://pubmed.ncbi.nlm.nih.gov/12050123/) — Autoimmune adrenal insufficiency stages: renin rises first, then ACTH, then cortisol falls (H15, H16)
26. Naletto L et al. The natural history of autoimmune Addison's disease from the detection of autoantibodies to development of the disease: a long-term follow-up study on 143 patients. *Eur J Endocrinol*. 2019. [PubMed 30608902](https://pubmed.ncbi.nlm.nih.gov/30608902/) — Natural history of autoimmune Addison from antibodies to disease (A21 as predictor)

## 5. Adrenal insufficiency and its treatment

27. Bornstein SR et al. Diagnosis and Treatment of Primary Adrenal Insufficiency: An Endocrine Society Clinical Practice Guideline. *J Clin Endocrinol Metab*. 2016. [PubMed 26760044](https://pubmed.ncbi.nlm.nih.gov/26760044/) — Endocrine Society PAI guideline: diagnostic cortisol/ACTH/renin, hydrocortisone 15-25 mg, fludrocortisone titrated to renin (H12-H14, H17-H19)
28. Esteban NV et al. Daily cortisol production rate in man determined by stable isotope dilution/mass spectrometry. *J Clin Endocrinol Metab*. 1991. [PubMed 1986026](https://pubmed.ncbi.nlm.nih.gov/1986026/) — Cortisol production 9.9 mg/day by isotope dilution (S4)
29. Mah PM et al. Weight-related dosing, timing and monitoring hydrocortisone replacement therapy in patients with adrenal insufficiency. *Clin Endocrinol (Oxf)*. 2004. [PubMed 15355454](https://pubmed.ncbi.nlm.nih.gov/15355454/) — Hydrocortisone kinetics and weight-related dosing (P1, P2, H18)

## 6. Hypoparathyroidism and its treatment

30. Brandi ML et al. Management of Hypoparathyroidism: Summary Statement and Guidelines. *J Clin Endocrinol Metab*. 2016. [PubMed 26943719](https://pubmed.ncbi.nlm.nih.gov/26943719/) — Hypoparathyroidism guideline: conventional therapy targets low-normal calcium (H20-H22)
31. Mitchell DM et al. Long-term follow-up of patients with hypoparathyroidism. *J Clin Endocrinol Metab*. 2012. [PubMed 23043192](https://pubmed.ncbi.nlm.nih.gov/23043192/) — Long-term hypoparathyroidism: 38 % with urine calcium > 300 mg/day; renal calcification (H22, H23)
32. Mannstadt M et al. Efficacy and safety of recombinant human parathyroid hormone (1-84) in hypoparathyroidism (REPLACE): a double-blind, placebo-controlled, randomised, phase 3 study. *Lancet Diabetes Endocrinol*. 2013. [PubMed 24622413](https://pubmed.ncbi.nlm.nih.gov/24622413/) — REPLACE: rhPTH(1-84) 50-100 ug, 53 % vs 2 % achieved >= 50 % reduction of calcium and calcitriol (H25, H26, P3)
33. Khan AA et al. Efficacy and Safety of Parathyroid Hormone Replacement With TransCon PTH in Hypoparathyroidism: 26-Week Results From the Phase 3 PaTHway Trial. *J Bone Miner Res*. 2023. [PubMed 36271471](https://pubmed.ncbi.nlm.nih.gov/36271471/) — PaTHway: palopegteriparatide 79 % vs 5 % normocalcaemic and independent of conventional therapy; urine calcium normalised (H27-H29)
34. Winer KK et al. Long-term treatment of hypoparathyroidism: a randomized controlled study comparing parathyroid hormone-(1-34) versus calcitriol and calcium. *J Clin Endocrinol Metab*. 2003. [PubMed 12970289](https://pubmed.ncbi.nlm.nih.gov/12970289/) — PTH(1-34) vs calcitriol and calcium in hypoparathyroidism (context, PTH(1-34) equivalence)
35. Winer KK et al. Long-term treatment of 12 children with chronic hypoparathyroidism: a randomized trial comparing synthetic human parathyroid hormone 1-34 versus calcitriol and calcium. *J Clin Endocrinol Metab*. 2010. [PubMed 20392870](https://pubmed.ncbi.nlm.nih.gov/20392870/) — PTH(1-34) in 12 children with hypoparathyroidism, mostly APS-1 (context)
36. Peterson MC et al. A physiologically based mathematical model of integrated calcium homeostasis and bone remodeling. *Bone*. 2010. [PubMed 19732857](https://pubmed.ncbi.nlm.nih.gov/19732857/) — Physiological calcium homeostasis model (structure of gut, bone and renal calcium fluxes)

## 7. Thyroid and diabetes

37. Jonklaas J et al. Guidelines for the treatment of hypothyroidism: prepared by the american thyroid association task force on thyroid hormone replacement. *Thyroid*. 2014. [PubMed 25266247](https://pubmed.ncbi.nlm.nih.gov/25266247/) — ATA hypothyroidism guideline: levothyroxine 1.6 ug/kg, TSH targets (H30, H31)
38. Foster NC et al. State of Type 1 Diabetes Management and Outcomes from the T1D Exchange in 2016-2018. *Diabetes Technol Ther*. 2019. [PubMed 30657336](https://pubmed.ncbi.nlm.nih.gov/30657336/) — T1D Exchange: adult HbA1c 7.5-8 % on insulin (H32)

## 8. Drug pharmacokinetics

39. Shi JG et al. The pharmacokinetics, pharmacodynamics, and safety of orally dosed INCB018424 phosphate in healthy volunteers. *J Clin Pharmacol*. 2011. [PubMed 21257798](https://pubmed.ncbi.nlm.nih.gov/21257798/) — Ruxolitinib PK in healthy volunteers, t1/2 ~ 3 h (P5)
40. Debruyne D et al. Clinical pharmacokinetics of fluconazole. *Clin Pharmacokinet*. 1993. [PubMed 8448970](https://pubmed.ncbi.nlm.nih.gov/8448970/) — Fluconazole PK, t1/2 ~ 30 h (P6)
41. Ng CM et al. Population pharmacokinetics of rituximab (anti-CD20 monoclonal antibody) in rheumatoid arthritis patients during a phase II clinical trial. *J Clin Pharmacol*. 2005. [PubMed 15951469](https://pubmed.ncbi.nlm.nih.gov/15951469/) — Rituximab population PK (P7, P8)

## 9. Complications of CMC therapy

42. Rautemaa R et al. Decreased susceptibility of Candida albicans to azole antifungals: a complication of long-term treatment in autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy (APECED) patients. *J Antimicrob Chemother*. 2007. [PubMed 17704513](https://pubmed.ncbi.nlm.nih.gov/17704513/) — Decreased azole susceptibility after long-term treatment in APECED (limitation)
43. Siikala E et al. Persistent Candida albicans colonization and molecular mechanisms of azole resistance in autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy (APECED) patients. *J Antimicrob Chemother*. 2010. [PubMed 20876623](https://pubmed.ncbi.nlm.nih.gov/20876623/) — Persistent C. albicans colonisation and azole resistance mechanisms in APECED (limitation)
44. Rautemaa R et al. Oral and oesophageal squamous cell carcinoma--a complication or component of autoimmune polyendocrinopathy-candidiasis-ectodermal dystrophy (APECED, APS-I). *Oral Oncol*. 2007. [PubMed 16997613](https://pubmed.ncbi.nlm.nih.gov/16997613/) — Oral and oesophageal squamous cell carcinoma in APECED (map context)
