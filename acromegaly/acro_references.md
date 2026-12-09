# Acromegaly QSP model — references

All PMIDs below were retrieved from PubMed E-utilities on 2026-12-09 and the citation text was generated from the PubMed record (`python3 scripts/validate_refs.py acromegaly/acro_references.md`).
The note after each reference says which model parameter or calibration target it supports.

## A. Pathophysiology, epidemiology and guidelines

1. Melmed S. Acromegaly pathogenesis and treatment. *J Clin Invest*. 2009;119:3189-202. [PMID 19884662](https://pubmed.ncbi.nlm.nih.gov/19884662/)
2. Colao A, Grasso LFS, Giustina A, et al. Acromegaly. *Nat Rev Dis Primers*. 2019;5:20. [PMID 30899019](https://pubmed.ncbi.nlm.nih.gov/30899019/)
3. Colao A, Ferone D, Marzullo P, et al. Systemic complications of acromegaly: epidemiology, pathogenesis, and management. *Endocr Rev*. 2004;25:102-52. [PMID 14769829](https://pubmed.ncbi.nlm.nih.gov/14769829/)
4. Dekkers OM, Biermasz NR, Pereira AM, et al. Mortality in acromegaly: a metaanalysis. *J Clin Endocrinol Metab*. 2008;93:61-7. [PMID 17971431](https://pubmed.ncbi.nlm.nih.gov/17971431/)
5. Katznelson L, Laws ER Jr, Melmed S, et al. Acromegaly: an endocrine society clinical practice guideline. *J Clin Endocrinol Metab*. 2014;99:3933-51. [PMID 25356808](https://pubmed.ncbi.nlm.nih.gov/25356808/) — Endocrine Society guideline
6. Melmed S, Bronstein MD, Chanson P, et al. A Consensus Statement on acromegaly therapeutic outcomes. *Nat Rev Endocrinol*. 2018;14:552-561. [PMID 30050156](https://pubmed.ncbi.nlm.nih.gov/30050156/) — consensus on therapeutic outcomes
7. Melmed S, di Filippo L, Fleseriu M, et al. Consensus on acromegaly therapeutic outcomes: an update. *Nat Rev Endocrinol*. 2025;21:718-737. [PMID 40804505](https://pubmed.ncbi.nlm.nih.gov/40804505/) — 2025 consensus update
8. Giustina A, Chanson P, Bronstein MD, et al. A consensus on criteria for cure of acromegaly. *J Clin Endocrinol Metab*. 2010;95:3141-8. [PMID 20410227](https://pubmed.ncbi.nlm.nih.gov/20410227/)
9. Ben-Shlomo A, Melmed S. Acromegaly. *Endocrinol Metab Clin North Am*. 2008;37:101-22, viii. [PMID 18226732](https://pubmed.ncbi.nlm.nih.gov/18226732/)
10. Trivellin G, Daly AF, Faucz FR, et al. Gigantism and acromegaly due to Xq26 microduplications and GPR101 mutation. *N Engl J Med*. 2014;371:2363-74. [PMID 25470569](https://pubmed.ncbi.nlm.nih.gov/25470569/)
11. Landis CA, Masters SB, Spada A, et al. GTPase inhibiting mutations activate the alpha chain of Gs and stimulate adenylyl cyclase in human pituitary tumours. *Nature*. 1989;340:692-6. [PMID 2549426](https://pubmed.ncbi.nlm.nih.gov/2549426/)
12. Patel YC. Somatostatin and its receptor family. *Front Neuroendocrinol*. 1999;20:157-98. [PMID 10433861](https://pubmed.ncbi.nlm.nih.gov/10433861/)

## B. GH / IGF-1 physiology, assays and kinetics (model structure)

13. Lanzi R, Andreotti AC, Caumo A, et al. Assessment of growth hormone (GH) plasma clearance rate, half-life, and volume of distribution in acromegalic patients: the combined GH-octreotide infusion. *J Clin Endocrinol Metab*. 1995;80:3279-83. [PMID 7593438](https://pubmed.ncbi.nlm.nih.gov/7593438/) — GH t1/2 16-18 min -> KGH
14. Faje AT, Barkan AL. Basal, but not pulsatile, growth hormone secretion determines the ambient circulating levels of insulin-like growth factor-I. *J Clin Endocrinol Metab*. 2010;95:2486-91. [PMID 20190159](https://pubmed.ncbi.nlm.nih.gov/20190159/) — log-linear GH-IGF-1 relation -> KGHR
15. Bidlingmaier M, Friedrich N, Emeny RT, et al. Reference intervals for insulin-like growth factor-1 (igf-i) from birth to senescence: results from a multicenter study using a new automated chemiluminescence IGF-I immunoassay conforming to recent international recommendations. *J Clin Endocrinol Metab*. 2014;99:1712-21. [PMID 24606072](https://pubmed.ncbi.nlm.nih.gov/24606072/) — IGF-1 reference intervals -> age-dependent ULN
16. Leung KC, Doyle N, Ballesteros M, et al. Insulin regulation of human hepatic growth hormone receptors: divergent effects on biosynthesis and surface translocation. *J Clin Endocrinol Metab*. 2000;85:4712-20. [PMID 11134133](https://pubmed.ncbi.nlm.nih.gov/11134133/) — insulin up-regulates hepatic GHR -> GHS
17. Holdaway IM, Rajasoorya RC, Gamble GD. Factors influencing mortality in acromegaly. *J Clin Endocrinol Metab*. 2004;89:667-74. [PMID 14764779](https://pubmed.ncbi.nlm.nih.gov/14764779/)
18. Holdaway IM, Bolland MJ, Gamble GD. A meta-analysis of the effect of lowering serum levels of GH and IGF-I on mortality in acromegaly. *Eur J Endocrinol*. 2008;159:89-95. [PMID 18524797](https://pubmed.ncbi.nlm.nih.gov/18524797/) — SMR vs final GH / IGF-1 -> SMR read-out

## C. Somatostatin receptors, tumour phenotype and SSA pharmacology

19. Bruns C, Lewis I, Briner U, et al. SOM230: a novel somatostatin peptidomimetic with broad somatotropin release inhibiting factor (SRIF) receptor binding and a unique antisecretory profile. *Eur J Endocrinol*. 2002;146:707-16. [PMID 11980628](https://pubmed.ncbi.nlm.nih.gov/11980628/) — SSTR Ki values -> KI2/KI5
20. Hofland LJ, van der Hoek J, van Koetsveld PM, et al. The novel somatostatin analog SOM230 is a potent inhibitor of hormone release by growth hormone- and prolactin-secreting pituitary adenomas in vitro. *J Clin Endocrinol Metab*. 2004;89:1577-85. [PMID 15070915](https://pubmed.ncbi.nlm.nih.gov/15070915/) — pasireotide in adenoma cultures
21. Lesche S, Lehmann D, Nagel F, et al. Differential effects of octreotide and pasireotide on somatostatin receptor internalization and trafficking in vitro. *J Clin Endocrinol Metab*. 2009;94:654-61. [PMID 19001514](https://pubmed.ncbi.nlm.nih.gov/19001514/) — pasireotide partial SSTR2 agonism -> EF2P
22. Fougner SL, Casar-Borota O, Heck A, et al. Adenoma granulation pattern correlates with clinical variables and effect of somatostatin analogue treatment in a large series of patients with acromegaly. *Clin Endocrinol (Oxf)*. 2012;76:96-102. [PMID 21722151](https://pubmed.ncbi.nlm.nih.gov/21722151/) — granulation pattern -> two-phenotype vpop
23. Brzana J, Yedinak CG, Gultekin SH, et al. Growth hormone granulation pattern and somatostatin receptor subtype 2A correlate with postoperative somatostatin receptor ligand response in acromegaly: a large single center experience. *Pituitary*. 2013;16:490-8. [PMID 23184260](https://pubmed.ncbi.nlm.nih.gov/23184260/) — SSTR2A / granulation and response
24. Kiseljak-Vassiliades K, Xu M, Mills TS, et al. Differential somatostatin receptor (SSTR) 1-5 expression and downstream effectors in histologic subtypes of growth hormone pituitary tumors. *Mol Cell Endocrinol*. 2015;417:73-83. [PMID 26391562](https://pubmed.ncbi.nlm.nih.gov/26391562/) — SSTR1-5 by histological subtype
25. Kiseljak-Vassiliades K, Carlson NE, Borges MT, et al. Growth hormone tumor histological subtypes predict response to surgical and medical therapy. *Endocrine*. 2015;49:231-41. [PMID 25129651](https://pubmed.ncbi.nlm.nih.gov/25129651/)
26. Heck A, Ringstad G, Fougner SL, et al. Intensity of pituitary adenoma on T2-weighted magnetic resonance imaging predicts the response to octreotide treatment in newly diagnosed acromegaly. *Clin Endocrinol (Oxf)*. 2012;77:72-8. [PMID 22066905](https://pubmed.ncbi.nlm.nih.gov/22066905/) — T2 signal predicts octreotide response

## D. Pharmacokinetics and PK/PD modelling

27. Grass P, Marbach P, Bruns C, et al. Sandostatin LAR (microencapsulated octreotide acetate) in acromegaly: pharmacokinetic and pharmacodynamic relationships. *Metabolism*. 1996;45:27-30. [PMID 8769375](https://pubmed.ncbi.nlm.nih.gov/8769375/) — octreotide LAR PK -> FOCT, MTTO
28. Trocóniz IF, Cendrós JM, Peraire C, et al. Population pharmacokinetic analysis of lanreotide Autogel in healthy subjects : evidence for injection interval of up to 2 months. *Clin Pharmacokinet*. 2009;48:51-62. [PMID 19071884](https://pubmed.ncbi.nlm.nih.gov/19071884/) — lanreotide AG popPK -> CLL, VL, FLAN
29. Garrido MJ, Cendrós JM, Ramis J, et al. Pharmacodynamic modeling of the effects of lanreotide Autogel on growth hormone and insulin-like growth factor 1. *J Clin Pharmacol*. 2012;52:487-98. [PMID 21551318](https://pubmed.ncbi.nlm.nih.gov/21551318/) — lanreotide PK/PD
30. Dietrich H, Hu K, Ruffin M, et al. Safety, tolerability, and pharmacokinetics of a single dose of pasireotide long-acting release in healthy volunteers: a single-center Phase I study. *Eur J Endocrinol*. 2012;166:821-8. [PMID 22383336](https://pubmed.ncbi.nlm.nih.gov/22383336/) — pasireotide LAR PK -> MTTP, FPAS
31. Muto C, Chiba K, Suwa T. Population pharmacokinetic and pharmacodynamic modeling of pegvisomant in asian and Western acromegaly patients. *J Clin Pharmacol*. 2011;51:1628-43. [PMID 21209237](https://pubmed.ncbi.nlm.nih.gov/21209237/) — pegvisomant popPK/PD -> NPEG
32. Henry RR, Ciaraldi TP, Armstrong D, et al. Hyperglycemia associated with pasireotide: results from a mechanistic study in healthy volunteers. *J Clin Endocrinol Metab*. 2013;98:3446-53. [PMID 23733372](https://pubmed.ncbi.nlm.nih.gov/23733372/) — pasireotide insulin/incretin suppression -> IB5

## E. Clinical trials of medical therapy (calibration targets)

33. Colao A, Bronstein MD, Freda P, et al. Pasireotide versus octreotide in acromegaly: a head-to-head superiority study. *J Clin Endocrinol Metab*. 2014;99:791-9. [PMID 24423324](https://pubmed.ncbi.nlm.nih.gov/24423324/) — C2305 -> POT, S2/S5
34. Gadelha MR, Bronstein MD, Brue T, et al. Pasireotide versus continued treatment with octreotide or lanreotide in patients with inadequately controlled acromegaly (PAOLA): a randomised, phase 3 trial. *Lancet Diabetes Endocrinol*. 2014;2:875-84. [PMID 25260838](https://pubmed.ncbi.nlm.nih.gov/25260838/) — PAOLA
35. Schmid HA, Brue T, Colao A, et al. Effect of pasireotide on glucose- and growth hormone-related biomarkers in patients with inadequately controlled acromegaly. *Endocrine*. 2016;53:210-9. [PMID 26906713](https://pubmed.ncbi.nlm.nih.gov/26906713/) — PAOLA responder baseline GH/IGF-1
36. Caron PJ, Bevan JS, Petersenn S, et al. Tumor shrinkage with lanreotide Autogel 120 mg as primary therapy in acromegaly: results of a prospective multicenter clinical trial. *J Clin Endocrinol Metab*. 2014;99:1282-90. [PMID 24423301](https://pubmed.ncbi.nlm.nih.gov/24423301/) — PRIMARYS -> CSMAX, KCS
37. Petersenn S, Houchard A, Sert C, et al. Predictive factors for responses to primary medical treatment with lanreotide autogel 120 mg in acromegaly: post hoc analyses from the PRIMARYS study. *Pituitary*. 2020;23:171-181. [PMID 31879842](https://pubmed.ncbi.nlm.nih.gov/31879842/)
38. Carmichael JD, Bonert VS, Nuño M, et al. Acromegaly clinical trial methodology impact on reported biochemical efficacy rates of somatostatin receptor ligand treatments: a meta-analysis. *J Clin Endocrinol Metab*. 2014;99:1825-33. [PMID 24606084](https://pubmed.ncbi.nlm.nih.gov/24606084/) — SSA efficacy meta-analysis
39. Freda PU, Katznelson L, van der Lely AJ, et al. Long-acting somatostatin analog therapy of acromegaly: a meta-analysis. *J Clin Endocrinol Metab*. 2005;90:4465-73. [PMID 15886238](https://pubmed.ncbi.nlm.nih.gov/15886238/)
40. Giustina A, Mazziotti G, Torri V, et al. Meta-analysis on the effects of octreotide on tumor mass in acromegaly. *PLoS One*. 2012;7:e36411. [PMID 22574156](https://pubmed.ncbi.nlm.nih.gov/22574156/) — octreotide tumour shrinkage
41. Trainer PJ, Drake WM, Katznelson L, et al. Treatment of acromegaly with the growth hormone-receptor antagonist pegvisomant. *N Engl J Med*. 2000;342:1171-7. [PMID 10770982](https://pubmed.ncbi.nlm.nih.gov/10770982/) — pegvisomant dose-response -> KIPEG
42. van der Lely AJ, Hutson RK, Trainer PJ, et al. Long-term treatment of acromegaly with pegvisomant, a growth hormone receptor antagonist. *Lancet*. 2001;358:1754-9. [PMID 11734231](https://pubmed.ncbi.nlm.nih.gov/11734231/) — pegvisomant GH rise, 97 % -> GFB
43. Yuen KCJ, Vila G, Bernabeu I, et al. Long-term safety and efficacy of pegvisomant monotherapy for acromegaly: final data from the full ACROSTUDY cohort. *Pituitary*. 2026;29. [PMID 41984268](https://pubmed.ncbi.nlm.nih.gov/41984268/) — ACROSTUDY final
44. Tritos NA, Mattsson AF, Vila G, et al. All-cause mortality in patients with acromegaly treated with pegvisomant: an ACROSTUDY analysis. *Eur J Endocrinol*. 2020;182:285-292. [PMID 31917681](https://pubmed.ncbi.nlm.nih.gov/31917681/)
45. Sandret L, Maison P, Chanson P. Place of cabergoline in acromegaly: a meta-analysis. *J Clin Endocrinol Metab*. 2011;96:1327-35. [PMID 21325455](https://pubmed.ncbi.nlm.nih.gov/21325455/) — cabergoline -> SD2, EC50CAB

## F. Surgery and radiotherapy

46. Starnoni D, Daniel RT, Marino L, et al. Surgical treatment of acromegaly according to the 2010 remission criteria: systematic review and meta-analysis. *Acta Neurochir (Wien)*. 2016;158:2109-2121. [PMID 27586125](https://pubmed.ncbi.nlm.nih.gov/27586125/) — surgical remission -> residual-fraction distribution
47. Jenkins PJ, Bates P, Carson MN, et al. Conventional pituitary irradiation is effective in lowering serum growth hormone and insulin-like growth factor-I in patients with acromegaly. *J Clin Endocrinol Metab*. 2006;91:1239-45. [PMID 16403824](https://pubmed.ncbi.nlm.nih.gov/16403824/) — conventional RT -> FRT, KD, KRT2

## G. Complications: cardiovascular, metabolic, safety

48. Hradec J, Kral J, Janota T, et al. Regression of acromegalic left ventricular hypertrophy after lanreotide (a slow-release somatostatin analog). *Am J Cardiol*. 1999;83:1506-9, A8. [PMID 10335774](https://pubmed.ncbi.nlm.nih.gov/10335774/) — LVH regression -> ALV, KLV
49. Merola B, Cittadini A, Colao A, et al. Chronic treatment with the somatostatin analog octreotide improves cardiac abnormalities in acromegaly. *J Clin Endocrinol Metab*. 1993;77:790-3. [PMID 8370700](https://pubmed.ncbi.nlm.nih.gov/8370700/)
50. Colao A, Spinelli L, Marzullo P, et al. High prevalence of cardiac valve disease in acromegaly: an observational, analytical, case-control study. *J Clin Endocrinol Metab*. 2003;88:3196-201. [PMID 12843165](https://pubmed.ncbi.nlm.nih.gov/12843165/)
51. Herrmann BL, Bruch C, Saller B, et al. Occurrence of ventricular late potentials in patients with active acromegaly. *Clin Endocrinol (Oxf)*. 2001;55:201-7. [PMID 11531926](https://pubmed.ncbi.nlm.nih.gov/11531926/)
52. Higham CE, Rowles S, Russell-Jones D, et al. Pegvisomant improves insulin sensitivity and reduces overnight free fatty acid concentrations in patients with acromegaly. *J Clin Endocrinol Metab*. 2009;94:2459-63. [PMID 19366854](https://pubmed.ncbi.nlm.nih.gov/19366854/) — pegvisomant improves insulin sensitivity
53. Caron PJ, Petersenn S, Houchard A, et al. Glucose and lipid levels with lanreotide autogel 120 mg in treatment-naïve patients with acromegaly: data from the PRIMARYS study. *Clin Endocrinol (Oxf)*. 2017;86:541-551. [PMID 27874199](https://pubmed.ncbi.nlm.nih.gov/27874199/) — lanreotide glucose (PRIMARYS)
54. Bonert VS, Kennedy L, Petersenn S, et al. Lipodystrophy in patients with acromegaly receiving pegvisomant. *J Clin Endocrinol Metab*. 2008;93:3515-8. [PMID 18611977](https://pubmed.ncbi.nlm.nih.gov/18611977/)
55. Colao A, Marzullo P, Di Somma C, et al. Growth hormone and the heart. *Clin Endocrinol (Oxf)*. 2001;54:137-54. [PMID 11207626](https://pubmed.ncbi.nlm.nih.gov/11207626/)
56. Chanson P, Salenave S. Acromegaly. *Orphanet J Rare Dis*. 2008;3:17. [PMID 18578866](https://pubmed.ncbi.nlm.nih.gov/18578866/)

## H. Software (no PMID)

- Baron KT. mrgsolve: Simulate from ODE-Based Models. R package, https://CRAN.R-project.org/package=mrgsolve
- Chang W, et al. shiny: Web Application Framework for R. https://CRAN.R-project.org/package=shiny
- Somatuline Depot, Sandostatin LAR, Signifor LAR and Somavert prescribing information (PK constants where no PMID source exists).
