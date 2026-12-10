# References — Acute Lymphoblastic Leukemia (ALL) QSP model

Every PMID below was retrieved from PubMed E-utilities on 2026-12-10 and each
citation string was generated from the PubMed record, then checked with
`python3 scripts/validate_refs.py acute-lymphoblastic-leukemia/all_references.md`.
The note after a reference says which part of the model it supports
(`all_mrgsolve_model.R`, `all_calibration.csv`, `all_qsp_model.dot`).

## A. Epidemiology, classification and outcome

1. Arber DA, Orazi A, Hasserjian R, et al. The 2016 revision to the World Health Organization classification of myeloid neoplasms and acute leukemia. *Blood*. 2016;127:2391-405. [PMID 27069254](https://pubmed.ncbi.nlm.nih.gov/27069254/) — the WHO classification behind the B-/T-ALL subtypes in the map
2. McNeil DE, Coté TR, Clegg L, et al. SEER update of incidence and trends in pediatric malignancies: acute lymphoblastic leukemia. *Med Pediatr Oncol*. 2002;39:554-7; discussion 552-3. [PMID 12376977](https://pubmed.ncbi.nlm.nih.gov/12376977/) — incidence of childhood ALL
3. Inaba H, Greaves M, Mullighan CG. Acute lymphoblastic leukaemia. *Lancet*. 2013;381:1943-55. [PMID 23523389](https://pubmed.ncbi.nlm.nih.gov/23523389/) — general review that the structure of the mechanistic map follows
4. Hunger SP, Lu X, Devidas M, et al. Improved survival for children and adolescents with acute lymphoblastic leukemia between 1990 and 2005: a report from the children's oncology group. *J Clin Oncol*. 2012;30:1663-9. [PMID 22412151](https://pubmed.ncbi.nlm.nih.gov/22412151/) — survival by treatment era; context for the induction scenarios
5. Rowe JM, Buck G, Burnett AK, et al. Induction therapy for adults with acute lymphoblastic leukemia: results of more than 1500 patients from the international ALL trial: MRC UKALL XII/ECOG E2993. *Blood*. 2005;106:3760-7. [PMID 16105981](https://pubmed.ncbi.nlm.nih.gov/16105981/) — adult induction outcome (MRC UKALL XII / ECOG E2993)
6. Stock W, Luger SM, Advani AS, et al. A pediatric regimen for older adolescents and young adults with acute lymphoblastic leukemia: results of CALGB 10403. *Blood*. 2019;133:1548-1559. [PMID 30658992](https://pubmed.ncbi.nlm.nih.gov/30658992/) — AYA outcome on a paediatric-intensity regimen (CALGB 10403)

## B. Genetics and disease biology

7. Roberts KG, Li Y, Payne-Turner D, et al. Targetable kinase-activating lesions in Ph-like acute lymphoblastic leukemia. *N Engl J Med*. 2014;371:1005-15. [PMID 25207766](https://pubmed.ncbi.nlm.nih.gov/25207766/) — Ph-like ALL, the TKI-sensitive subgroup in the map
8. Weng AP, Ferrando AA, Lee W, et al. Activating mutations of NOTCH1 in human T cell acute lymphoblastic leukemia. *Science*. 2004;306:269-71. [PMID 15472075](https://pubmed.ncbi.nlm.nih.gov/15472075/) — NOTCH1 in T-ALL
9. Mullighan CG, Miller CB, Radtke I, et al. BCR-ABL1 lymphoblastic leukaemia is characterized by the deletion of Ikaros. *Nature*. 2008;453:110-4. [PMID 18408710](https://pubmed.ncbi.nlm.nih.gov/18408710/) — IKZF1 deletion in BCR-ABL1 ALL
10. Bhojwani D, Pei D, Sandlund JT, et al. ETV6-RUNX1-positive childhood acute lymphoblastic leukemia: improved outcome with contemporary therapy. *Leukemia*. 2012;26:265-70. [PMID 21869842](https://pubmed.ncbi.nlm.nih.gov/21869842/) — ETV6-RUNX1 outcome
11. El Chaer F, Keng M, Ballen KK. MLL-Rearranged Acute Lymphoblastic Leukemia. *Curr Hematol Malig Rep*. 2020;15:83-89. [PMID 32350732](https://pubmed.ncbi.nlm.nih.gov/32350732/) — KMT2A-rearranged infant ALL
12. Paulsson K, Johansson B. High hyperdiploid childhood acute lymphoblastic leukemia. *Genes Chromosomes Cancer*. 2009;48:637-60. [PMID 19415723](https://pubmed.ncbi.nlm.nih.gov/19415723/) — high hyperdiploid ALL
13. Holmfeldt L, Wei L, Diaz-Flores E, et al. The genomic landscape of hypodiploid acute lymphoblastic leukemia. *Nat Genet*. 2013;45:242-52. [PMID 23334668](https://pubmed.ncbi.nlm.nih.gov/23334668/) — hypodiploid ALL
14. Mullighan CG, Phillips LA, Su X, et al. Genomic analysis of the clonal origins of relapsed acute lymphoblastic leukemia. *Science*. 2008;322:1377-80. [PMID 19039135](https://pubmed.ncbi.nlm.nih.gov/19039135/) — clonal origins of relapse; the basis of the two-clone (S and R) structure

## C. Marrow niche, crowding and drug resistance

15. Juarez J, Dela Pena A, Baraz R, et al. CXCR4 antagonists mobilize childhood acute lymphoblastic leukemia cells into the peripheral blood and inhibit engraftment. *Leukemia*. 2007;21:1249-57. [PMID 17410186](https://pubmed.ncbi.nlm.nih.gov/17410186/) — CXCR4/CXCL12 niche adhesion in the map
16. Jacamo R, Chen Y, Wang Z, et al. Reciprocal leukemia-stroma VCAM-1/VLA-4-dependent activation of NF-κB mediates chemoresistance. *Blood*. 2014;123:2691-702. [PMID 24599548](https://pubmed.ncbi.nlm.nih.gov/24599548/) — VLA-4/VCAM-1 niche-mediated chemoresistance
17. Berrazouane S, Doucet A, Boisvert M, et al. VLA-4 Induces Chemoresistance of T Cell Acute Lymphoblastic Leukemia Cells via PYK2-Mediated Drug Efflux. *Cancers (Basel)*. 2021;13. [PMID 34298726](https://pubmed.ncbi.nlm.nih.gov/34298726/) — VLA-4 and drug efflux in T-ALL
18. Ploner C, Schmidt S, Presul E, et al. Glucocorticoid-induced apoptosis and glucocorticoid resistance in acute lymphoblastic leukemia. *J Steroid Biochem Mol Biol*. 2005;93:153-60. [PMID 15860257](https://pubmed.ncbi.nlm.nih.gov/15860257/) — glucocorticoid-induced apoptosis and resistance; the GR_resist parameter
19. Inaba H, Pui CH. Glucocorticoid use in acute lymphoblastic leukaemia. *Lancet Oncol*. 2010;11:1096-106. [PMID 20947430](https://pubmed.ncbi.nlm.nih.gov/20947430/) — glucocorticoid pharmacology in ALL
20. Goldie JH, Coldman AJ. A mathematic model for relating the drug sensitivity of tumors to their spontaneous mutation rate. *Cancer Treat Rep*. 1979;63:1727-33. [PMID 526911](https://pubmed.ncbi.nlm.nih.gov/526911/) — mutation-driven pre-existing resistance; the assumption behind BL_R

## D. Vincristine

21. Crom WR, de Graaf SS, Synold T, et al. Pharmacokinetics of vincristine in children and adolescents with acute lymphocytic leukemia. *J Pediatr*. 1994;125:642-9. [PMID 7931891](https://pubmed.ncbi.nlm.nih.gov/7931891/) — vincristine PK in children: VCR_CL, VCR_V1 and the Cmax target
22. Guilhaumou R, Simon N, Quaranta S, et al. Population pharmacokinetics and pharmacogenetics of vincristine in paediatric patients treated for solid tumour diseases. *Cancer Chemother Pharmacol*. 2011;68:1191-8. [PMID 21404110](https://pubmed.ncbi.nlm.nih.gov/21404110/) — population PK and pharmacogenetics; terminal disposition (VCR_Q3/VCR_V3)
23. Egbelakin A, Ferguson MJ, MacGill EA, et al. Increased risk of vincristine neurotoxicity associated with low CYP3A5 expression genotype in children with acute lymphoblastic leukemia. *Pediatr Blood Cancer*. 2011;56:361-7. [PMID 21225912](https://pubmed.ncbi.nlm.nih.gov/21225912/) — CYP3A5 and vincristine neurotoxicity
24. Lopez-Lopez E, Gutierrez-Camino A, Astigarraga I, et al. Vincristine pharmacokinetics pathway and neurotoxicity during early phases of treatment in pediatric acute lymphoblastic leukemia. *Pharmacogenomics*. 2016;17:731-41. [PMID 27180762](https://pubmed.ncbi.nlm.nih.gov/27180762/) — vincristine exposure and neurotoxicity in early therapy

## E. Glucocorticoids

25. Yang L, Panetta JC, Cai X, et al. Asparaginase may influence dexamethasone pharmacokinetics in acute lymphoblastic leukemia. *J Clin Oncol*. 2008;26:1932-9. [PMID 18421047](https://pubmed.ncbi.nlm.nih.gov/18421047/) — dexamethasone PK in ALL: DEX_CL, DEX_V and the Cmax target
26. Bostrom BC, Sensel MR, Sather HN, et al. Dexamethasone versus prednisone and daily oral versus weekly intravenous mercaptopurine for patients with standard-risk acute lymphoblastic leukemia: a report from the Children's Cancer Group. *Blood*. 2003;101:3809-17. [PMID 12531809](https://pubmed.ncbi.nlm.nih.gov/12531809/) — dexamethasone versus prednisone (CCG-1922); the steroid dose equivalence used in the adult scenario
27. Mitchell CD, Richards SM, Kinsey SE, et al. Benefit of dexamethasone compared with prednisolone for childhood acute lymphoblastic leukaemia: results of the UK Medical Research Council ALL97 randomized trial. *Br J Haematol*. 2005;129:734-45. [PMID 15952999](https://pubmed.ncbi.nlm.nih.gov/15952999/) — dexamethasone versus prednisolone in MRC ALL97

## F. Asparaginase

28. Avramis VI, Sencer S, Periclou AP, et al. A randomized comparison of native Escherichia coli asparaginase and polyethylene glycol conjugated asparaginase for treatment of children with newly diagnosed standard-risk acute lymphoblastic leukemia: a Children's Cancer Group study. *Blood*. 2002;99:1986-94. [PMID 11877270](https://pubmed.ncbi.nlm.nih.gov/11877270/) — PEG-asparaginase activity and asparagine depletion: ASP_kel, ASP_V, ASN_Vmax, ASN_Km_E
29. Avramis VI, Spence SA. Clinical pharmacology of asparaginases in the United States: asparaginase population pharmacokinetic and pharmacodynamic (PK-PD) models (NONMEM) in adult and pediatric ALL patients. *J Pediatr Hematol Oncol*. 2007;29:239-47. [PMID 17414566](https://pubmed.ncbi.nlm.nih.gov/17414566/) — asparaginase population PK/PD
30. van der Sluis IM, Vrooman LM, Pieters R, et al. Consensus expert recommendations for identification and management of asparaginase hypersensitivity and silent inactivation. *Haematologica*. 2016;101:279-85. [PMID 26928249](https://pubmed.ncbi.nlm.nih.gov/26928249/) — hypersensitivity and silent inactivation (ASP_immunog); the 0.1 IU/mL activity threshold
31. August KJ, Miller WP, Dalton A, et al. Comparison of hypersensitivity reactions to PEG-asparaginase in children after intravenous and intramuscular administration. *J Pediatr Hematol Oncol*. 2013;35:e283-6. [PMID 23619117](https://pubmed.ncbi.nlm.nih.gov/23619117/) — hypersensitivity after intravenous and intramuscular PEG-asparaginase
32. Raja RA, Schmiegelow K, Frandsen TL. Asparaginase-associated pancreatitis in children. *Br J Haematol*. 2012;159:18-27. [PMID 22909259](https://pubmed.ncbi.nlm.nih.gov/22909259/) — asparaginase-associated pancreatitis (toxicity node in the map)
33. Athale UH, Siciliano SA, Crowther M, et al. Thromboembolism in children with acute lymphoblastic leukaemia treated on Dana-Farber Cancer Institute protocols: effect of age and risk stratification of disease. *Br J Haematol*. 2005;129:803-10. [PMID 15953008](https://pubmed.ncbi.nlm.nih.gov/15953008/) — asparaginase and thromboembolism (toxicity node in the map)

## G. Methotrexate

34. Bleyer WA. The clinical pharmacology of methotrexate: new applications of an old drug. *Cancer*. 1978;41:36-51. [PMID 342086](https://pubmed.ncbi.nlm.nih.gov/342086/) — intrathecal methotrexate and CSF pharmacokinetics; the MTX_csf compartment
35. Shapiro WR, Young DF, Mehta BM. Methotrexate: distribution in cerebrospinal fluid after intravenous, ventricular and lumbar injections. *N Engl J Med*. 1975;293:161-6. [PMID 806016](https://pubmed.ncbi.nlm.nih.gov/806016/) — CSF distribution after intravenous, ventricular and lumbar injection; MTX_QCSF and MTX_CLCSF
36. Evans WE, Hutson PR, Stewart CF, et al. Methotrexate cerebrospinal fluid and serum concentrations after intermediate-dose methotrexate infusion. *Clin Pharmacol Ther*. 1983;33:301-7. [PMID 6600662](https://pubmed.ncbi.nlm.nih.gov/6600662/) — CSF and serum concentrations after intermediate-dose infusion
37. Ettinger LJ, Chervinsky DS, Freeman AI, et al. Pharmacokinetics of methotrexate following intravenous and intraventricular administration in acute lymphocytic leukemia and non-Hodgkin's lymphoma. *Cancer*. 1982;50:1676-82. [PMID 6956429](https://pubmed.ncbi.nlm.nih.gov/6956429/) — intraventricular versus intravenous methotrexate
38. Evans WE, Relling MV, Rodman JH, et al. Conventional compared with individualized chemotherapy for childhood acute lymphoblastic leukemia. *N Engl J Med*. 1998;338:499-505. [PMID 9468466](https://pubmed.ncbi.nlm.nih.gov/9468466/) — systemic clearance and individualised dosing; the 48-hour rescue target
39. Larsen EC, Devidas M, Chen S, et al. Dexamethasone and High-Dose Methotrexate Improve Outcome for Children and Young Adults With High-Risk B-Acute Lymphoblastic Leukemia: A Report From Children's Oncology Group Study AALL0232. *J Clin Oncol*. 2016;34:2380-8. [PMID 27114587](https://pubmed.ncbi.nlm.nih.gov/27114587/) — HD-MTX consolidation in COG AALL0232; the HD-MTX scenario

## H. Thiopurines and pharmacogenetics

40. Lennard L, Lilleyman JS, Van Loon J, et al. Genetic variation in response to 6-mercaptopurine for childhood acute lymphoblastic leukaemia. *Lancet*. 1990;336:225-9. [PMID 1973780](https://pubmed.ncbi.nlm.nih.gov/1973780/) — TPMT and thioguanine nucleotide concentrations; the TGN target range
41. Moriyama T, Nishii R, Perez-Andreu V, et al. NUDT15 polymorphisms alter thiopurine metabolism and hematopoietic toxicity. *Nat Genet*. 2016;48:367-73. [PMID 26878724](https://pubmed.ncbi.nlm.nih.gov/26878724/) — NUDT15 and thiopurine toxicity
42. Yang JJ, Landier W, Yang W, et al. Inherited NUDT15 variant is a genetic determinant of mercaptopurine intolerance in children with acute lymphoblastic leukemia. *J Clin Oncol*. 2015;33:1235-42. [PMID 25624441](https://pubmed.ncbi.nlm.nih.gov/25624441/) — NUDT15 variants and mercaptopurine intolerance
43. Relling MV, Schwab M, Whirl-Carrillo M, et al. Clinical Pharmacogenetics Implementation Consortium Guideline for Thiopurine Dosing Based on TPMT and NUDT15 Genotypes: 2018 Update. *Clin Pharmacol Ther*. 2019;105:1095-1105. [PMID 30447069](https://pubmed.ncbi.nlm.nih.gov/30447069/) — CPIC dosing by TPMT and NUDT15; the 10 %-of-dose scenario
44. Gebhard A, Lilienthal P, Metzler M, et al. Pharmacokinetic-pharmacodynamic modeling of maintenance therapy for childhood acute lymphoblastic leukemia. *Sci Rep*. 2023;13:11749. [PMID 37474565](https://pubmed.ncbi.nlm.nih.gov/37474565/) — PK/PD model of maintenance therapy; the ANC target that drives dose adjustment

## I. Tyrosine kinase inhibitors in Ph+ ALL

45. Thomas DA, Faderl S, Cortes J, et al. Treatment of Philadelphia chromosome-positive acute lymphocytic leukemia with hyper-CVAD and imatinib mesylate. *Blood*. 2004;103:4396-407. [PMID 14551133](https://pubmed.ncbi.nlm.nih.gov/14551133/) — hyper-CVAD plus imatinib
46. Foà R, Bassan R, Vitale A, et al. Dasatinib-Blinatumomab for Ph-Positive Acute Lymphoblastic Leukemia in Adults. *N Engl J Med*. 2020;383:1613-1623. [PMID 33085860](https://pubmed.ncbi.nlm.nih.gov/33085860/) — GIMEMA LAL1509 dasatinib and steroid induction; the day-85 CR and molecular-response targets
47. Jabbour E, Kantarjian H, Ravandi F, et al. Combination of hyper-CVAD with ponatinib as first-line therapy for patients with Philadelphia chromosome-positive acute lymphoblastic leukaemia: a single-centre, phase 2 study. *Lancet Oncol*. 2015;16:1547-1555. [PMID 26432046](https://pubmed.ncbi.nlm.nih.gov/26432046/) — hyper-CVAD plus ponatinib front line
48. Brave M, Goodman V, Kaminskas E, et al. Sprycel for chronic myeloid leukemia and Philadelphia chromosome-positive acute lymphoblastic leukemia resistant to or intolerant of imatinib mesylate. *Clin Cancer Res*. 2008;14:352-9. [PMID 18223208](https://pubmed.ncbi.nlm.nih.gov/18223208/) — dasatinib clinical pharmacology: TKI_CL, TKI_V and the Cmax target
49. Cortes JE, Kantarjian H, Shah NP, et al. Ponatinib in refractory Philadelphia chromosome-positive leukemias. *N Engl J Med*. 2012;367:2075-88. [PMID 23190221](https://pubmed.ncbi.nlm.nih.gov/23190221/) — ponatinib PK and activity against T315I
50. Porkka K, Koskenvesa P, Lundán T, et al. Dasatinib crosses the blood-brain barrier and is an efficient therapy for central nervous system Philadelphia chromosome-positive leukemia. *Blood*. 2008;112:1005-12. [PMID 18477770](https://pubmed.ncbi.nlm.nih.gov/18477770/) — dasatinib CNS penetration; the TKI_CNS parameter
51. Soverini S, Hochhaus A, Nicolini FE, et al. BCR-ABL kinase domain mutation analysis in chronic myeloid leukemia patients treated with tyrosine kinase inhibitors: recommendations from an expert panel on behalf of European LeukemiaNet. *Blood*. 2011;118:1208-15. [PMID 21562040](https://pubmed.ncbi.nlm.nih.gov/21562040/) — BCR-ABL1 kinase-domain mutations; the resistant-clone TKI sensitivity (res_tki)

## J. Blinatumomab

52. Kantarjian H, Stein A, Gökbuget N, et al. Blinatumomab versus Chemotherapy for Advanced Acute Lymphoblastic Leukemia. *N Engl J Med*. 2017;376:836-847. [PMID 28249141](https://pubmed.ncbi.nlm.nih.gov/28249141/) — TOWER: CR/CRh, MRD response and CRS rates used as calibration targets
53. Zhu M, Wu B, Brandl C, et al. Blinatumomab, a Bispecific T-cell Engager (BiTE(®)) for CD-19 Targeted Cancer Immunotherapy: Clinical Pharmacology and Its Implications. *Clin Pharmacokinet*. 2016;55:1271-1288. [PMID 27209293](https://pubmed.ncbi.nlm.nih.gov/27209293/) — blinatumomab clinical pharmacology: BLIN_kel, BLIN_V and the steady-state target
54. Topp MS, Gökbuget N, Stein AS, et al. Safety and activity of blinatumomab for adult patients with relapsed or refractory B-precursor acute lymphoblastic leukaemia: a multicentre, single-arm, phase 2 study. *Lancet Oncol*. 2015;16:57-66. [PMID 25524800](https://pubmed.ncbi.nlm.nih.gov/25524800/) — phase 2 confirmation of the response rate in relapsed/refractory ALL
55. Gökbuget N, Zugmaier G, Dombret H, et al. Curative outcomes following blinatumomab in adults with minimal residual disease B-cell precursor acute lymphoblastic leukemia. *Leuk Lymphoma*. 2020;61:2665-2673. [PMID 32619115](https://pubmed.ncbi.nlm.nih.gov/32619115/) — blinatumomab at the MRD level in adults with persistent MRD
56. Braig F, Brandt A, Goebeler M, et al. Resistance to anti-CD19/CD3 BiTE in acute lymphoblastic leukemia may be mediated by disrupted CD19 membrane trafficking. *Blood*. 2017;129:100-104. [PMID 27784674](https://pubmed.ncbi.nlm.nih.gov/27784674/) — CD19-negative escape after blinatumomab; CD19_expr_R
57. Bargou R, Leo E, Zugmaier G, et al. Tumor regression in cancer patients by very low doses of a T cell-engaging antibody. *Science*. 2008;321:974-7. [PMID 18703743](https://pubmed.ncbi.nlm.nih.gov/18703743/) — the BiTE mechanism drawn in the map

## K. Inotuzumab ozogamicin

58. Kantarjian HM, DeAngelo DJ, Stelljes M, et al. Inotuzumab Ozogamicin versus Standard Therapy for Acute Lymphoblastic Leukemia. *N Engl J Med*. 2016;375:740-53. [PMID 27292104](https://pubmed.ncbi.nlm.nih.gov/27292104/) — INO-VATE: CR/CRi, MRD negativity and the dosing schedule
59. Kantarjian H, Thomas D, Jorgensen J, et al. Inotuzumab ozogamicin, an anti-CD22-calecheamicin conjugate, for refractory and relapsed acute lymphocytic leukaemia: a phase 2 study. *Lancet Oncol*. 2012;13:403-11. [PMID 22357140](https://pubmed.ncbi.nlm.nih.gov/22357140/) — phase 2 weekly dosing and response
60. Marks DI, Kebriaei P, Stelljes M, et al. Outcomes of Allogeneic Stem Cell Transplantation after Inotuzumab Ozogamicin Treatment for Relapsed or Refractory Acute Lymphoblastic Leukemia. *Biol Blood Marrow Transplant*. 2019;25:1720-1729. [PMID 31039409](https://pubmed.ncbi.nlm.nih.gov/31039409/) — transplant outcome and veno-occlusive disease after inotuzumab
61. Zhao Y, Short NJ, Kantarjian HM, et al. Genomic determinants of response and resistance to inotuzumab ozogamicin in B-cell ALL. *Blood*. 2024;144:61-73. [PMID 38551807](https://pubmed.ncbi.nlm.nih.gov/38551807/) — genomic determinants of resistance to inotuzumab, including CD22 loss; CD22_expr_R

## L. CD19 CAR-T cells and cytokine release syndrome

62. Maude SL, Laetsch TW, Buechner J, et al. Tisagenlecleucel in Children and Young Adults with B-Cell Lymphoblastic Leukemia. *N Engl J Med*. 2018;378:439-448. [PMID 29385370](https://pubmed.ncbi.nlm.nih.gov/29385370/) — ELIANA: remission rate, MRD negativity, CRS grades and 12-month relapse
63. Stein AM, Grupp SA, Levine JE, et al. Tisagenlecleucel Model-Based Cellular Kinetic Analysis of Chimeric Antigen Receptor-T Cells. *CPT Pharmacometrics Syst Pharmacol*. 2019;8:285-295. [PMID 30848084](https://pubmed.ncbi.nlm.nih.gov/30848084/) — tisagenlecleucel cellular kinetics: expansion, peak and persistence
64. Maude SL, Frey N, Shaw PA, et al. Chimeric antigen receptor T cells for sustained remissions in leukemia. *N Engl J Med*. 2014;371:1507-17. [PMID 25317870](https://pubmed.ncbi.nlm.nih.gov/25317870/) — the first CTL019 series; expansion and B-cell aplasia
65. Park JH, Rivière I, Gonen M, et al. Long-Term Follow-up of CD19 CAR Therapy in Acute Lymphoblastic Leukemia. *N Engl J Med*. 2018;378:449-459. [PMID 29385376](https://pubmed.ncbi.nlm.nih.gov/29385376/) — long-term follow-up and relapse after CD19 CAR-T
66. Turtle CJ, Hanafi LA, Berger C, et al. CD19 CAR-T cells of defined CD4+:CD8+ composition in adult B cell ALL patients. *J Clin Invest*. 2016;126:2123-38. [PMID 27111235](https://pubmed.ncbi.nlm.nih.gov/27111235/) — defined-composition CD19 CAR-T in adults; burden and CRS severity
67. Shah BD, Ghobadi A, Oluwole OO, et al. KTE-X19 for relapsed or refractory adult B-cell acute lymphoblastic leukaemia: phase 2 results of the single-arm, open-label, multicentre ZUMA-3 study. *Lancet*. 2021;398:491-502. [PMID 34097852](https://pubmed.ncbi.nlm.nih.gov/34097852/) — adult CAR-T (ZUMA-3) response and CRS
68. Teachey DT, Lacey SF, Shaw PA, et al. Identification of Predictive Biomarkers for Cytokine Release Syndrome after Chimeric Antigen Receptor T-cell Therapy for Acute Lymphoblastic Leukemia. *Cancer Discov*. 2016;6:664-79. [PMID 27076371](https://pubmed.ncbi.nlm.nih.gov/27076371/) — IL-6 kinetics and predictive biomarkers of severe CRS
69. Hay KA, Hanafi LA, Li D, et al. Kinetics and biomarkers of severe cytokine release syndrome after CD19 chimeric antigen receptor-modified T-cell therapy. *Blood*. 2017;130:2295-2306. [PMID 28924019](https://pubmed.ncbi.nlm.nih.gov/28924019/) — onset kinetics of severe CRS
70. Lee DW, Santomasso BD, Locke FL, et al. ASTCT Consensus Grading for Cytokine Release Syndrome and Neurologic Toxicity Associated with Immune Effector Cells. *Biol Blood Marrow Transplant*. 2019;25:625-638. [PMID 30592986](https://pubmed.ncbi.nlm.nih.gov/30592986/) — ASTCT CRS grading, which the CRS_grade output follows
71. Le RQ, Li L, Yuan W, et al. FDA Approval Summary: Tocilizumab for Treatment of Chimeric Antigen Receptor T Cell-Induced Severe or Life-Threatening Cytokine Release Syndrome. *Oncologist*. 2018;23:943-947. [PMID 29622697](https://pubmed.ncbi.nlm.nih.gov/29622697/) — tocilizumab for CAR-T CRS; the Toci_on parameter
72. Sotillo E, Barrett DM, Black KL, et al. Convergence of Acquired Mutations and Alternative Splicing of CD19 Enables Resistance to CART-19 Immunotherapy. *Cancer Discov*. 2015;5:1282-95. [PMID 26516065](https://pubmed.ncbi.nlm.nih.gov/26516065/) — CD19 alternative splicing and antigen-negative escape
73. Jacoby E, Nguyen SM, Fountaine TJ, et al. CD19 CAR immune pressure induces B-precursor acute lymphoblastic leukaemia lineage switch exposing inherent leukaemic plasticity. *Nat Commun*. 2016;7:12320. [PMID 27460500](https://pubmed.ncbi.nlm.nih.gov/27460500/) — lineage switch under CD19 CAR pressure

## M. Myelosuppression and supportive care

74. Friberg LE, Henningsson A, Maas H, et al. Model of chemotherapy-induced myelosuppression with parameter consistency across drugs. *J Clin Oncol*. 2002;20:4713-21. [PMID 12488418](https://pubmed.ncbi.nlm.nih.gov/12488418/) — the Friberg transit-chain model used for both the ANC and the platelet chains
75. Borowitz MJ, Devidas M, Hunger SP, et al. Clinical significance of minimal residual disease in childhood acute lymphoblastic leukemia and its relationship to other prognostic factors: a Children's Oncology Group study. *Blood*. 2008;111:5477-85. [PMID 18388178](https://pubmed.ncbi.nlm.nih.gov/18388178/) — end-of-induction MRD distribution in COG trials

## N. Response, MRD, relapse and endpoints

76. Berry DA, Zhou S, Higley H, et al. Association of Minimal Residual Disease With Clinical Outcome in Pediatric and Adult Acute Lymphoblastic Leukemia: A Meta-analysis. *JAMA Oncol*. 2017;3:e170580. [PMID 28494052](https://pubmed.ncbi.nlm.nih.gov/28494052/) — MRD and outcome meta-analysis; the MRD thresholds used as model endpoints
77. Larson RA, Dodge RK, Burns CP, et al. A five-drug remission induction regimen with intensive consolidation for adults with acute lymphoblastic leukemia: cancer and leukemia group B study 8811. *Blood*. 1995;85:2025-37. [PMID 7718875](https://pubmed.ncbi.nlm.nih.gov/7718875/) — CALGB 8811 adult induction; the 85 % CR target
78. Silverman LB, Stevenson KE, O'Brien JE, et al. Long-term results of Dana-Farber Cancer Institute ALL Consortium protocols for children with newly diagnosed acute lymphoblastic leukemia (1985-2000). *Leukemia*. 2010;24:320-34. [PMID 20016537](https://pubmed.ncbi.nlm.nih.gov/20016537/) — DFCI consortium protocols; the paediatric induction and maintenance scenarios
79. Kantarjian HM, O'Brien S, Smith TL, et al. Results of treatment with hyper-CVAD, a dose-intensive regimen, in adult acute lymphocytic leukemia. *J Clin Oncol*. 2000;18:547-61. [PMID 10653870](https://pubmed.ncbi.nlm.nih.gov/10653870/) — hyper-CVAD in adults
80. Nguyen K, Devidas M, Cheng SC, et al. Factors influencing survival after relapse from acute lymphoblastic leukemia: a Children's Oncology Group study. *Leukemia*. 2008;22:2142-50. [PMID 18818707](https://pubmed.ncbi.nlm.nih.gov/18818707/) — outcome after relapse; the relapsed/refractory scenarios
81. Pui CH, Thiel E. Central nervous system disease in hematologic malignancies: historical perspective and practical applications. *Semin Oncol*. 2009;36:S2-S16. [PMID 19660680](https://pubmed.ncbi.nlm.nih.gov/19660680/) — CNS disease and intrathecal therapy; the CNS sanctuary compartment

## O. Modelling methods

82. Singh AP, Chen W, Zheng X, et al. Bench-to-bedside translation of chimeric antigen receptor (CAR) T cells using a multiscale systems pharmacokinetic-pharmacodynamic model: A case study with anti-BCMA CAR-T. *CPT Pharmacometrics Syst Pharmacol*. 2021;10:362-376. [PMID 33565700](https://pubmed.ncbi.nlm.nih.gov/33565700/) — multiscale PK/PD model of CAR-T therapy; precedent for the CAR-T module

