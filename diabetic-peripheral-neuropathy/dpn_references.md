# Diabetic Peripheral Neuropathy (DPN) — References

Literature underpinning the QSP model. Titles below are the titles PubMed
returns for the linked PMID; every entry was re-fetched from the PubMed
E-utilities API on 2026-12-17 with `python3 scripts/validate_refs.py`.

> **Validation note (2026-12-17).** The v1.0 list of 60 entries failed this
> check for 30 of them: PMIDs that pointed at unrelated records (humic-acid
> macrophage apoptosis for a diabetic-polyneuropathy review; crush-syndrome
> nitrite for a QSP paper; testicular fine-needle aspiration for the ADA
> Standards of Care), off-by-one PMIDs (Oates, Eckersley, Cameron, Üçeyler,
> Callaghan, Simpson, Boulton, Malik), and several citations with no
> traceable record at all. Those are corrected or replaced below; the
> replacements are flagged. 47 PMIDs link into the mechanistic map or the
> mrgsolve parameter set.

---

## 1. Epidemiology, classification & clinical scoring
1. Pop-Busui R et al. *Diabetic Neuropathy: A Position Statement by the American Diabetes Association.* Diabetes Care 2017;40:136-154. https://pubmed.ncbi.nlm.nih.gov/27999003/
2. Tesfaye S et al. *Diabetic neuropathies: update on definitions, diagnostic criteria, estimation of severity, and treatments.* Diabetes Care 2010;33:2285-93. https://pubmed.ncbi.nlm.nih.gov/20876709/
3. Ziegler D et al. *Current concepts in the management of diabetic polyneuropathy.* J Diabetes Investig 2021;12:464-475. https://pubmed.ncbi.nlm.nih.gov/32918837/ *(replaces a v1.0 "Lancet Diabetes Endocrinol 2014" citation whose PMID returned an unrelated macrophage paper)*
4. Bril V, Perkins BA. *Validation of the Toronto Clinical Scoring System for diabetic polyneuropathy.* Diabetes Care 2002;25:2048-52. https://pubmed.ncbi.nlm.nih.gov/12401755/ — TCNS output in `[TABLE]`.
5. Feldman EL et al. *A practical two-step quantitative clinical and electrophysiological assessment for the diagnosis and staging of diabetic neuropathy.* Diabetes Care 1994;17:1281-9. https://pubmed.ncbi.nlm.nih.gov/7821168/ — MNSI output in `[TABLE]`.
6. Dyck PJ et al. *Risk factors for severity of diabetic polyneuropathy: intensive longitudinal assessment of the Rochester Diabetic Neuropathy Study cohort.* Diabetes Care 1999;22:1479-86. https://pubmed.ncbi.nlm.nih.gov/10480512/ — anchor A1 (untreated nerve-conduction decline).

## 2. Pathogenesis — unified hypothesis
7. Brownlee M. *The pathobiology of diabetic complications: a unifying mechanism.* Diabetes 2005;54:1615-25. https://pubmed.ncbi.nlm.nih.gov/15919781/ — structure of the `SORB`/`AGE`/`ROS` block.
8. Vincent AM et al. *Diabetic neuropathy: cellular mechanisms as therapeutic targets.* Nat Rev Neurol 2011;7:573-83. https://pubmed.ncbi.nlm.nih.gov/21912405/
9. Feldman EL et al. *New Horizons in Diabetic Neuropathy: Mechanisms, Bioenergetics, and Pain.* Neuron 2017;93:1296-1313. https://pubmed.ncbi.nlm.nih.gov/28334605/
10. Said G. *Diabetic neuropathy--a review.* Nat Clin Pract Neurol 2007;3:331-40. https://pubmed.ncbi.nlm.nih.gov/17549059/

## 3. Polyol pathway & aldose reductase
11. Oates PJ. *Polyol pathway and diabetic peripheral neuropathy.* Int Rev Neurobiol 2002;50:325-92. https://pubmed.ncbi.nlm.nih.gov/12198816/ *(v1.0 cited 12198817, which is a glycation review)* — `kSORB`, `wN_SORB`.
12. Hotta N et al. *Long-term clinical effects of epalrestat, an aldose reductase inhibitor, on diabetic peripheral neuropathy: the 3-year, multicenter, comparative Aldose Reductase Inhibitor-Diabetes Complications Trial.* Diabetes Care 2006;29:1538-44. https://pubmed.ncbi.nlm.nih.gov/16801576/ — anchor A6.
13. Greene DA et al. *Effects of aldose reductase inhibitors on the progression of nerve damage.* Diabet Med 1993;10 Suppl 2:31S-32S. https://pubmed.ncbi.nlm.nih.gov/8334837/ *(v1.0 PMID 8281906 is a French psychiatry paper)*

## 4. AGE / RAGE & glycation
14. Vlassara H, Uribarri J. *Advanced glycation end products (AGE) and diabetes: cause, effect, or both?* Curr Diab Rep 2014;14:453. https://pubmed.ncbi.nlm.nih.gov/24292971/ *(v1.0 PMID 25060886 is a cardiovascular-ageing review)* — `kAGE`, `AGE_POW`.
15. Bierhaus A et al. *Methylglyoxal modification of Nav1.8 facilitates nociceptive neuron firing and causes hyperalgesia in diabetic neuropathy.* Nat Med 2012;18:926-33. https://pubmed.ncbi.nlm.nih.gov/22581285/ — AGE → peripheral sensitisation link (`wPS_*`).
16. Sugimoto K et al. *Role of advanced glycation end products in diabetic neuropathy.* Curr Pharm Des 2008;14:953-61. https://pubmed.ncbi.nlm.nih.gov/18473846/

## 5. PKC, hexosamine, mitochondrial & oxidative stress
17. Vincent AM, Russell JW, Low P, Feldman EL. *Oxidative stress in the pathogenesis of diabetic neuropathy.* Endocr Rev 2004;25:612-28. https://pubmed.ncbi.nlm.nih.gov/15294884/ — `kROS`, `wROS_*`.
18. Casellini CM et al. *A 6-month, randomized, double-masked, placebo-controlled study evaluating the effects of the protein kinase C-beta inhibitor ruboxistaurin on skin microvascular blood flow and other measures of diabetic peripheral neuropathy.* Diabetes Care 2007;30:896-902. https://pubmed.ncbi.nlm.nih.gov/17392551/
19. Vinik AI et al. *Treatment of symptomatic diabetic peripheral neuropathy with the protein kinase C beta-inhibitor ruboxistaurin mesylate during a 1-year, randomized, placebo-controlled, double-blind clinical trial.* Clin Ther 2005;27:1164-80. https://pubmed.ncbi.nlm.nih.gov/16199243/
20. Du XL et al. *Hyperglycemia-induced mitochondrial superoxide overproduction activates the hexosamine pathway and induces plasminogen activator inhibitor-1 expression by increasing Sp1 glycosylation.* Proc Natl Acad Sci U S A 2000;97:12222-6. https://pubmed.ncbi.nlm.nih.gov/11050244/ *(v1.0 PMID 10783895 is the Nature superoxide paper, cited with the wrong title)*
21. Nishikawa T et al. *Normalizing mitochondrial superoxide production blocks three pathways of hyperglycaemic damage.* Nature 2000;404:787-90. https://pubmed.ncbi.nlm.nih.gov/10783895/
22. Obrosova IG et al. *Role of poly(ADP-ribose) polymerase activation in diabetic neuropathy.* Diabetes 2004;53:711-20. https://pubmed.ncbi.nlm.nih.gov/14988256/
23. Ziegler D et al. *Treatment of symptomatic diabetic polyneuropathy with the antioxidant alpha-lipoic acid: a meta-analysis.* Diabet Med 2004;21:114-21. https://pubmed.ncbi.nlm.nih.gov/14984445/ — anchor A5c.

## 6. Inflammation, RAGE-NF-κB, neuro-immune crosstalk
24. Pop-Busui R et al. *Inflammation as a Therapeutic Target for Diabetic Neuropathies.* Curr Diab Rep 2016;16:29. https://pubmed.ncbi.nlm.nih.gov/26897744/ — `kNFKB`, `kTNF`.
25. Üçeyler N, Sommer C. *Cytokine regulation in animal models of neuropathic pain and in human diseases.* Neurosci Lett 2008;437:194-8. https://pubmed.ncbi.nlm.nih.gov/18403115/ *(v1.0 cited 18403116, the adjacent record)*
26. Daulhac L et al. *Diabetes-induced mechanical hyperalgesia involves spinal mitogen-activated protein kinase activation in neurons and microglia via N-methyl-D-aspartate-dependent mechanisms.* Mol Pharmacol 2006;70:1246-54. https://pubmed.ncbi.nlm.nih.gov/16868181/ *(replaces a v1.0 "Wei, Pain 2009" entry with no traceable record)* — `wCS_*`, central sensitisation.
27. Daulhac L et al. *Phosphorylation of spinal N-methyl-d-aspartate receptor NR1 subunits by extracellular signal-regulated kinase in dorsal horn neurons and microglia contributes to diabetes-induced painful neuropathy.* Eur J Pain 2011;15:169.e1-12. https://pubmed.ncbi.nlm.nih.gov/20594879/

## 7. Microvascular / endoneurial dysfunction
28. Cameron NE, Cotter MA. *Vascular factors and metabolic interactions in the pathogenesis of diabetic neuropathy.* Diabetologia 2001;44:1973-88. https://pubmed.ncbi.nlm.nih.gov/11719828/ *(v1.0 cited 11793013, a beta-cell apoptosis review)* — `VASA` compartment.
29. Malik RA et al. *Sural nerve pathology in diabetic patients with minimal but progressive neuropathy.* Diabetologia 2005;48:578-85. https://pubmed.ncbi.nlm.nih.gov/15729579/ *(v1.0 cited 15729581)*
30. Tesfaye S et al. *Vascular risk factors and diabetic neuropathy.* N Engl J Med 2005;352:341-50. https://pubmed.ncbi.nlm.nih.gov/15673800/ — `RISK` multiplier (hypertension, smoking, BMI).

## 8. Schwann cell / myelin / nerve regeneration
31. Eckersley L. *Role of the Schwann cell in diabetic neuropathy.* Int Rev Neurobiol 2002;50:293-321. https://pubmed.ncbi.nlm.nih.gov/12198814/ *(v1.0 cited 12198816, which is Oates' polyol review)* — `SCHWANN` compartment.
32. Mizisin AP. *Mechanisms of diabetic neuropathy: Schwann cells.* Handb Clin Neurol 2014;126:401-28. https://pubmed.ncbi.nlm.nih.gov/25410236/
33. Apfel SC. *Nerve growth factor for the treatment of diabetic neuropathy: what went wrong, what went right, and what does the future hold?* Int Rev Neurobiol 2002;50:393-413. https://pubmed.ncbi.nlm.nih.gov/12198818/ — `NGF` compartment.

## 9. Small-fibre neuropathy & IENFD
34. Lauria G et al. *European Federation of Neurological Societies/Peripheral Nerve Society Guideline on the use of skin biopsy in the diagnosis of small fiber neuropathy.* Eur J Neurol 2010;17:903-12. https://pubmed.ncbi.nlm.nih.gov/20642627/ — IENFD units and normal range (`IENFD0`).
35. Smith AG et al. *Lifestyle intervention for pre-diabetic neuropathy.* Diabetes Care 2006;29:1294-9. https://pubmed.ncbi.nlm.nih.gov/16732011/ — anchor A2 (IENFD change on intervention).
36. Themistocleous AC et al. *The Pain in Neuropathy Study (PiNS): a cross-sectional observational study determining the somatosensory phenotype of painful and painless diabetic neuropathy.* Pain 2016;157:1132-1145. https://pubmed.ncbi.nlm.nih.gov/27088890/ *(v1.0 cited 26815058, an orthopaedic paper)*

## 10. Pain mechanisms — Nav channels, TRP, central sensitisation
37. Hoeijmakers JG et al. *Painful peripheral neuropathy and sodium channel mutations.* Neurosci Lett 2015;596:51-9. https://pubmed.ncbi.nlm.nih.gov/25556685/ *(v1.0 cited 25789426)*
38. Pabbidi RM et al. *Influence of TRPV1 on diabetes-induced alterations in thermal pain sensitivity.* Mol Pain 2008;4:9. https://pubmed.ncbi.nlm.nih.gov/18312687/ *(replaces a v1.0 "Cao, Neuropharmacology 2016" entry with no traceable record)* — capsaicin target.
39. Latremoliere A, Woolf CJ. *Central sensitization: a generator of pain hypersensitivity by central neural plasticity.* J Pain 2009;10:895-926. https://pubmed.ncbi.nlm.nih.gov/19712899/ — `CENTRAL_S` compartment.
40. Drenth JPH, Waxman SG. *Mutations in sodium-channel gene SCN9A cause a spectrum of human genetic pain disorders.* J Clin Invest 2007;117:3603-9. https://pubmed.ncbi.nlm.nih.gov/18060017/

## 11. Glycaemic control — pivotal trials
41. The Diabetes Control and Complications Trial Research Group. *The effect of intensive treatment of diabetes on the development and progression of long-term complications in insulin-dependent diabetes mellitus.* N Engl J Med 1993;329:977-86. https://pubmed.ncbi.nlm.nih.gov/8366922/ — anchor A7.
42. Callaghan BC et al. *Enhanced glucose control for preventing and treating diabetic neuropathy.* Cochrane Database Syst Rev 2012;6:CD007543. https://pubmed.ncbi.nlm.nih.gov/22696371/ *(v1.0 cited 22696372, a Reishi-mushroom review)* — anchor A7.
43. Martin CL et al. *Neuropathy among the diabetes control and complications trial cohort 8 years after trial completion.* Diabetes Care 2006;29:340-4. https://pubmed.ncbi.nlm.nih.gov/16443884/ — metabolic-memory behaviour of the `AGE` compartment.

## 12. Pharmacotherapy — pivotal trials
44. Freeman R et al. *Efficacy, safety, and tolerability of pregabalin treatment for painful diabetic peripheral neuropathy: findings from seven randomized, controlled trials across a range of doses.* Diabetes Care 2008;31:1448-54. https://pubmed.ncbi.nlm.nih.gov/18356405/ — anchors A3, A3b.
45. Goldstein DJ et al. *Duloxetine vs. placebo in patients with painful diabetic neuropathy.* Pain 2005;116:109-18. https://pubmed.ncbi.nlm.nih.gov/15927394/ — anchors A4, A4b.
46. Ziegler D et al. *Treatment of symptomatic diabetic peripheral neuropathy with the anti-oxidant alpha-lipoic acid. A 3-week multicentre randomized controlled trial (ALADIN Study).* Diabetologia 1995;38:1425-33. https://pubmed.ncbi.nlm.nih.gov/8786016/
47. Ziegler D et al. *Efficacy and safety of antioxidant treatment with α-lipoic acid over 4 years in diabetic polyneuropathy: the NATHAN 1 trial.* Diabetes Care 2011;34:2054-60. https://pubmed.ncbi.nlm.nih.gov/21775755/ *(v1.0 gave this PMID the title of the 2006 SYDNEY 2 trial)* — basis for the weak oral-ALA arm (S8).
48. Ziegler D et al. *Oral treatment with alpha-lipoic acid improves symptomatic diabetic polyneuropathy: the SYDNEY 2 trial.* Diabetes Care 2006;29:2365-70. https://pubmed.ncbi.nlm.nih.gov/17065669/
49. Simpson DM et al. *Capsaicin 8% Patch in Painful Diabetic Peripheral Neuropathy: A Randomized, Double-Blind, Placebo-Controlled Study.* J Pain 2017;18:42-53. https://pubmed.ncbi.nlm.nih.gov/27746370/ *(v1.0 cited 27746369, a methylprednisolone mouse study)* — anchor A5.
50. Schwartz S et al. *Safety and efficacy of tapentadol ER in patients with painful diabetic peripheral neuropathy: results of a randomized-withdrawal, placebo-controlled trial.* Curr Med Res Opin 2011;27:151-62. https://pubmed.ncbi.nlm.nih.gov/21162697/
51. Hanna M et al. *Prolonged-release oxycodone enhances the effects of existing gabapentin therapy in painful diabetic neuropathy patients.* Eur J Pain 2008;12:804-13. https://pubmed.ncbi.nlm.nih.gov/18262450/ *(v1.0 gave this PMID a tramadol/acetaminophen title)*
52. Bril V et al. *Evidence-based guideline: Treatment of painful diabetic neuropathy.* Neurology 2011;76:1758-65. https://pubmed.ncbi.nlm.nih.gov/21482920/
53. Finnerup NB et al. *Pharmacotherapy for neuropathic pain in adults: a systematic review and meta-analysis.* Lancet Neurol 2015;14:162-73. https://pubmed.ncbi.nlm.nih.gov/25575710/ — effect-size sanity check for all pain scenarios.

## 13. Drug pharmacokinetics (PK blocks of the model)
54. Bockbrader HN et al. *A comparison of the pharmacokinetics and pharmacodynamics of pregabalin and gabapentin.* Clin Pharmacokinet 2010;49:661-9. https://pubmed.ncbi.nlm.nih.gov/20818832/ — anchor A8; `PG_VD`, `PG_CL_base`, `PG_CLren`.
55. Knadler MP et al. *Duloxetine: clinical pharmacokinetics and drug interactions.* Clin Pharmacokinet 2011;50:281-94. https://pubmed.ncbi.nlm.nih.gov/21366359/ — anchor A9; `DLX_VD`, `DLX_CL`, `DLX_CYP2D6`.
56. Teichert J et al. *Plasma kinetics, metabolism, and urinary excretion of alpha-lipoic acid following oral administration in healthy volunteers.* J Clin Pharmacol 2003;43:1257-67. https://pubmed.ncbi.nlm.nih.gov/14551180/ — `ALA_VD`, `ALA_CL`, `ALA_F_ORAL`.
57. Teichert J et al. *Pharmacokinetics of alpha-lipoic acid in subjects with severe kidney damage and end-stage renal disease.* J Clin Pharmacol 2005;45:313-28. https://pubmed.ncbi.nlm.nih.gov/15703366/
58. Hole K et al. *Effect of CYP2D6 genotype on duloxetine serum concentration.* Basic Clin Pharmacol Toxicol 2024;134:238-245. https://pubmed.ncbi.nlm.nih.gov/37864290/ — direction and size of the `DLX_CYP2D6` covariate.

## 14. Spinal-cord stimulation & device therapy
59. Petersen EA et al. *Effect of High-frequency (10-kHz) Spinal Cord Stimulation in Patients With Painful Diabetic Neuropathy: A Randomized Clinical Trial.* JAMA Neurol 2021;78:687-698. https://pubmed.ncbi.nlm.nih.gov/33818600/ — anchor A5b; `SCS_EMAX`.
60. de Vos CC et al. *Spinal cord stimulation in patients with painful diabetic neuropathy: a multicentre randomized clinical trial.* Pain 2014;155:2426-2431. https://pubmed.ncbi.nlm.nih.gov/25180016/
61. Petersen EA et al. *High-Frequency 10-kHz Spinal Cord Stimulation Provides Long-term (24-Month) Improvements in Diabetes-Related Pain and Quality of Life for Patients with Painful Diabetic Neuropathy.* J Diabetes Sci Technol 2026;20:51-61. https://pubmed.ncbi.nlm.nih.gov/39369310/

## 15. Other agents & modifiable causes
62. Stracke H et al. *Benfotiamine in diabetic polyneuropathy (BENDIP): results of a randomised, double blind, placebo-controlled clinical study.* Exp Clin Endocrinol Diabetes 2008;116:600-5. https://pubmed.ncbi.nlm.nih.gov/18473286/
63. Alvarez M et al. *Vitamin B12 deficiency and diabetic neuropathy in patients taking metformin: a cross-sectional study.* Endocr Connect 2019;8:1324-1329. https://pubmed.ncbi.nlm.nih.gov/31518991/ *(replaces a v1.0 "J Diabetes Investig 2017" citation whose PMID returned a NAFLD paper)*
64. Schreiber AK et al. *Diabetic neuropathic pain: Physiopathology and treatment.* World J Diabetes 2015;6:432-44. https://pubmed.ncbi.nlm.nih.gov/25897354/

## 16. QSP / pharmacometric modelling
65. Peterson MC, Riggs MM. *Predicting nonlinear changes in bone mineral density over time using a multiscale systems pharmacology model.* CPT Pharmacometrics Syst Pharmacol 2012;1:e14. https://pubmed.ncbi.nlm.nih.gov/23835796/ *(replaces a v1.0 "QSP of diabetes complications" citation whose PMID returned a crush-syndrome paper)* — template for the multiscale structure used here.
66. Balazki P et al. *A Quantitative Systems Pharmacology Kidney Model of Diabetes Associated Renal Hyperfiltration and the Effects of SGLT Inhibitors.* CPT Pharmacometrics Syst Pharmacol 2018;7:788-797. https://pubmed.ncbi.nlm.nih.gov/30270578/
67. Chun D et al. *Enhanced Sensitivity to Tramadol in Diabetic Neuropathic Pain Compared to Nerve Compression Neuropathies: A Population PK/PD Model Analysis.* CPT Pharmacometrics Syst Pharmacol 2025;14:712-722. https://pubmed.ncbi.nlm.nih.gov/39959991/ *(replaces a v1.0 "pharmacogenomics of neuropathic pain" citation with no traceable record)*

## 17. Outcomes — foot ulcer, amputation, mortality
68. Boulton AJ. *The diabetic foot: a global view.* Diabetes Metab Res Rev 2000;16 Suppl 1:S2-5. https://pubmed.ncbi.nlm.nih.gov/11054879/ *(v1.0 cited 11054881)*
69. Singh N, Armstrong DG, Lipsky BA. *Preventing foot ulcers in patients with diabetes.* JAMA 2005;293:217-28. https://pubmed.ncbi.nlm.nih.gov/15644549/ — anchor A10; `DFU_BASE`, `DFU_B_*`.
70. Boulton AJ. *Diabetic neuropathy and foot complications.* Handb Clin Neurol 2014;126:97-107. https://pubmed.ncbi.nlm.nih.gov/25410217/
71. Bus SA et al. *Guidelines on the prevention of foot ulcers in persons with diabetes (IWGDF 2023 update).* Diabetes Metab Res Rev 2024;40:e3651. https://pubmed.ncbi.nlm.nih.gov/37302121/ *(replaces the v1.0 NICE NG19 web link, which carried no PMID)*

## 18. Guidelines
72. American Diabetes Association Professional Practice Committee. *12. Retinopathy, Neuropathy, and Foot Care: Standards of Care in Diabetes-2024.* Diabetes Care 2024;47(Suppl 1):S231-S243. https://pubmed.ncbi.nlm.nih.gov/38078577/ *(v1.0 cited 38078572)*
73. Tesfaye S et al. *Painful diabetic peripheral neuropathy: consensus recommendations on diagnosis, assessment and management.* Diabetes Metab Res Rev 2011;27:629-38. https://pubmed.ncbi.nlm.nih.gov/21695762/ *(v1.0 gave this PMID a "Toronto Expert Panel" title)*
74. Hagedorn JM et al. *An overview of painful diabetic peripheral neuropathy: Diagnosis and treatment advancements.* Diabetes Res Clin Pract 2022;188:109928. https://pubmed.ncbi.nlm.nih.gov/35580704/

---

*Last verified: 2026-12-17 against the PubMed E-utilities API
(`scripts/validate_refs.py`). Entries marked with a parenthetical note were
corrected or replaced during that validation; the v1.0 PMID is given so the
change can be audited.*
