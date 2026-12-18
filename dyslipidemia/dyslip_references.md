# Dyslipidemia (이상지질혈증) QSP Model — References

> 72 peer-reviewed references, grouped by topic. Every PMID in this file was
> fetched from PubMed and its title compared with the citation during the
> 2026-12-18 validation (`python3 scripts/validate_refs.py
> dyslipidemia/dyslip_references.md`).
>
> **v1 of this file had 60 references and almost none of its PMIDs were
> correct.** The titles, authors, journals and years were genuine, but the
> accession numbers pointed at unrelated papers — reference 1 (Goldstein &
> Brown on the mevalonate pathway) linked to an article on progesterone
> receptors in myomas, the IMPROVE-IT citation linked to a paper on enteric
> pathogens in poultry, and the ESC/EAS guideline linked to a study of
> pharmacy services. Four further entries (51, 52, 53, 56) cited
> systems-pharmacology papers that do not appear to exist, and three more
> (54, 55, 57) padded the list with modelling papers on bone remodelling,
> industrial biotechnology and the Warburg effect that have nothing to do
> with lipid metabolism. All of them were corrected or replaced below.

---

## 1. Cholesterol synthesis and sterol sensing

1. **Regulation of the mevalonate pathway.** Goldstein JL, Brown MS. *Nature* 1990. [PMID 1967820](https://pubmed.ncbi.nlm.nih.gov/1967820/)
   *The feedback architecture that the SREBP-2 node of this model implements.*
2. **SREBPs: activators of the complete program of cholesterol and fatty acid synthesis in the liver.** Horton JD, Goldstein JL, Brown MS. *J Clin Invest* 2002. [PMID 11994399](https://pubmed.ncbi.nlm.nih.gov/11994399/)
   *Source for the shared SREBP-2 control of both LDLR and PCSK9 transcription.*
3. **A century of cholesterol and coronaries: from plaques to genes to statins.** Goldstein JL, Brown MS. *Cell* 2015. [PMID 25815993](https://pubmed.ncbi.nlm.nih.gov/25815993/)
4. **A receptor-mediated pathway for cholesterol homeostasis.** Brown MS, Goldstein JL. *Science* 1986. [PMID 3513311](https://pubmed.ncbi.nlm.nih.gov/3513311/)
5. **Monogenic hypercholesterolemia: new insights in pathogenesis and treatment.** Rader DJ, Cohen J, Hobbs HH. *J Clin Invest* 2003. [PMID 12813012](https://pubmed.ncbi.nlm.nih.gov/12813012/)
6. **The discovery and development of HMG-CoA reductase inhibitors.** Endo A. *J Lipid Res* 1992. [PMID 1464741](https://pubmed.ncbi.nlm.nih.gov/1464741/)

## 2. PCSK9 biology

7. **Mutations in PCSK9 cause autosomal dominant hypercholesterolemia.** Abifadel M, Varret M, Rabes JP, et al. *Nat Genet* 2003. [PMID 12730697](https://pubmed.ncbi.nlm.nih.gov/12730697/)
8. **Sequence variations in PCSK9, low LDL, and protection against coronary heart disease.** Cohen JC, Boerwinkle E, Mosley TH, Hobbs HH. *N Engl J Med* 2006. [PMID 16554528](https://pubmed.ncbi.nlm.nih.gov/16554528/)
9. **The secretory proprotein convertase neural apoptosis-regulated convertase 1 (NARC-1): liver regeneration and neuronal differentiation.** Seidah NG, Benjannet S, Wickham L, et al. *Proc Natl Acad Sci U S A* 2003. [PMID 12552133](https://pubmed.ncbi.nlm.nih.gov/12552133/)
10. **Binding of proprotein convertase subtilisin/kexin type 9 to epidermal growth factor-like repeat A of low density lipoprotein receptor decreases receptor recycling and increases degradation.** Zhang DW, Lagace TA, Garuti R, et al. *J Biol Chem* 2007. [PMID 17452316](https://pubmed.ncbi.nlm.nih.gov/17452316/)
    *The direct source for this model's phi(PCSK9) term — PCSK9 does not block uptake, it diverts the internalised receptor from recycling to the lysosome.*
11. **Secreted PCSK9 decreases the number of LDL receptors in hepatocytes and in livers of parabiotic mice.** Lagace TA, Curtis DE, Garuti R, et al. *J Clin Invest* 2006. [PMID 17080197](https://pubmed.ncbi.nlm.nih.gov/17080197/)
12. **Atorvastatin increases human serum levels of proprotein convertase subtilisin/kexin type 9.** Careskey HE, Davis RA, Alborn WE, et al. *J Lipid Res* 2008. [PMID 18033751](https://pubmed.ncbi.nlm.nih.gov/18033751/)
    *Calibration target: statins raise plasma PCSK9 by 30-45 %, which is why statin monotherapy saturates.*

## 3. Lipoprotein metabolism and kinetics

13. **Insulin resistance and cardiovascular disease.** Ginsberg HN. *J Clin Invest* 2000. [PMID 10953019](https://pubmed.ncbi.nlm.nih.gov/10953019/)
14. **Plasma lipoproteins: apolipoprotein structure and function.** Mahley RW, Innerarity TL, Rall SC Jr, Weisgraber KH. *J Lipid Res* 1984. [PMID 6099394](https://pubmed.ncbi.nlm.nih.gov/6099394/)
15. **Plasma cholesteryl ester transfer protein.** Tall AR. *J Lipid Res* 1993. [PMID 8409761](https://pubmed.ncbi.nlm.nih.gov/8409761/)
    *Basis for the CETP term that couples apoB particle number to HDL catabolism.*
16. **Lipoprotein lipase: from gene to obesity.** Wang H, Eckel RH. *Am J Physiol Endocrinol Metab* 2009. [PMID 19318514](https://pubmed.ncbi.nlm.nih.gov/19318514/)
17. **Receptor-mediated catabolism of low density lipoprotein in man. Quantitation using glucosylated low density lipoprotein.** Kesaniemi YA, Witztum JL, Steinbrecher UP. *J Clin Invest* 1983. [PMID 6300194](https://pubmed.ncbi.nlm.nih.gov/6300194/)
    *Source for FRAC_LDLR = 0.85, the receptor-dependent share of LDL clearance.*
18. **Cholesterol, inflammation and innate immunity.** Tall AR, Yvan-Charvet L. *Nat Rev Immunol* 2015. [PMID 25614320](https://pubmed.ncbi.nlm.nih.gov/25614320/)
19. **The role of reverse cholesterol transport in animals and humans and relationship to atherosclerosis.** Rader DJ, Alexander ET, Weibel GL, et al. *J Lipid Res* 2009. [PMID 19064999](https://pubmed.ncbi.nlm.nih.gov/19064999/)
20. **The gene encoding ATP-binding cassette transporter 1 is mutated in Tangier disease.** Bodzioch M, Orso E, Klucken J, et al. *Nat Genet* 1999. [PMID 10431237](https://pubmed.ncbi.nlm.nih.gov/10431237/)

## 4. Intestinal absorption and bile acids

21. **Niemann-Pick C1 Like 1 protein is critical for intestinal cholesterol absorption.** Altmann SW, Davis HR Jr, Zhu LJ, et al. *Science* 2004. [PMID 14976318](https://pubmed.ncbi.nlm.nih.gov/14976318/)
22. **Bile acids: regulation of synthesis.** Chiang JY. *J Lipid Res* 2009. [PMID 19346330](https://pubmed.ncbi.nlm.nih.gov/19346330/)
    *FXR/SHP repression of CYP7A1 — the feedback that makes a bile acid sequestrant lower LDL-C in this model.*
23. **Clinical utility of bile acid sequestrants in the treatment of dyslipidemia: a scientific review.** Insull W Jr. *South Med J* 2006. [PMID 16553100](https://pubmed.ncbi.nlm.nih.gov/16553100/)

## 5. Atherosclerosis

24. **Atherosclerosis: the road ahead.** Glass CK, Witztum JL. *Cell* 2001. [PMID 11239408](https://pubmed.ncbi.nlm.nih.gov/11239408/)
25. **Recent insights into the cellular biology of atherosclerosis.** Tabas I, Garcia-Cardena G, Owens GK. *J Cell Biol* 2015. [PMID 25869663](https://pubmed.ncbi.nlm.nih.gov/25869663/)

## 6. Lipoprotein(a) and residual risk

26. **Lipoprotein(a): resurrected by genetics.** Kronenberg F, Utermann G. *J Intern Med* 2013. [PMID 22998429](https://pubmed.ncbi.nlm.nih.gov/22998429/)
27. **Genetically elevated lipoprotein(a) and increased risk of myocardial infarction.** Kamstrup PR, Tybjaerg-Hansen A, Steffensen R, Nordestgaard BG. *JAMA* 2009. [PMID 19509380](https://pubmed.ncbi.nlm.nih.gov/19509380/)
28. **Lipoprotein(a) as a cardiovascular risk factor: current status.** Nordestgaard BG, Chapman MJ, Ray K, et al. *Eur Heart J* 2010. [PMID 20965889](https://pubmed.ncbi.nlm.nih.gov/20965889/)
29. **Lipoprotein(a) as a cause of cardiovascular disease: insights from epidemiology, genetics, and biology.** Nordestgaard BG, Langsted A. *J Lipid Res* 2016. [PMID 27677946](https://pubmed.ncbi.nlm.nih.gov/27677946/)
30. **Reduction in lipoprotein(a) with PCSK9 monoclonal antibody evolocumab (AMG 145): a pooled analysis of more than 1,300 patients in 4 phase II trials.** Raal FJ, Giugliano RP, Sabatine MS, et al. *J Am Coll Cardiol* 2014. [PMID 24509273](https://pubmed.ncbi.nlm.nih.gov/24509273/)
    *Calibration target for the Lp(a) read-out.*
31. **A meta-analysis of low-density lipoprotein cholesterol, non-high-density lipoprotein cholesterol, and apolipoprotein B as markers of cardiovascular risk.** Sniderman AD, Williams K, Contois JH, et al. *Circ Cardiovasc Qual Outcomes* 2011. [PMID 21487090](https://pubmed.ncbi.nlm.nih.gov/21487090/)

## 7. Familial hypercholesterolaemia

32. **Familial hypercholesterolaemia.** Defesche JC, Gidding SS, Harada-Shiba M, et al. *Nat Rev Dis Primers* 2017. [PMID 29219151](https://pubmed.ncbi.nlm.nih.gov/29219151/)
33. **Homozygous familial hypercholesterolemia: current perspectives on diagnosis and treatment.** Raal FJ, Santos RD. *Atherosclerosis* 2012. [PMID 22398274](https://pubmed.ncbi.nlm.nih.gov/22398274/)

## 8. Drug pharmacology and pharmacokinetics

34. **Safety of statins: focus on clinical pharmacokinetics and drug interactions.** Bellosta S, Paoletti R, Corsini A. *Circulation* 2004. [PMID 15198967](https://pubmed.ncbi.nlm.nih.gov/15198967/)
35. **Pharmacokinetic and pharmacodynamic alterations of 3-hydroxy-3-methylglutaryl coenzyme A (HMG-CoA) reductase inhibitors: drug-drug interactions and interindividual differences in transporter and metabolic enzyme functions.** Shitara Y, Sugiyama Y. *Pharmacol Ther* 2006. [PMID 16714062](https://pubmed.ncbi.nlm.nih.gov/16714062/)
    *OATP1B1-mediated hepatic uptake, the basis of the hepatic effect compartment.*
36. **Lack of ethnic differences in the pharmacokinetics and pharmacodynamics of evolocumab between Caucasian and Asian populations.** Wang C, Chen Y, Zhang Y, et al. *Br J Clin Pharmacol* 2019. [PMID 30225890](https://pubmed.ncbi.nlm.nih.gov/30225890/)
37. **Population pharmacokinetics and exposure-response modeling and simulation of evolocumab.** Kuchimanchi M, Monia BP, Gibbs JP, et al. *J Pharmacokinet Pharmacodyn* 2018. [PMID 29736889](https://pubmed.ncbi.nlm.nih.gov/29736889/)
    *Calibration source for the mAb PK block and its target-mediated disposition.*
38. **Liver-specific ATP-citrate lyase inhibition by bempedoic acid decreases LDL-C and attenuates atherosclerosis.** Pinkosky SL, Newton RS, Day EA, et al. *Nat Commun* 2016. [PMID 27892461](https://pubmed.ncbi.nlm.nih.gov/27892461/)
39. **Mechanism of action of fibrates on lipid and lipoprotein metabolism.** Staels B, Dallongeville J, Auwerx J, et al. *Circulation* 1998. [PMID 9808609](https://pubmed.ncbi.nlm.nih.gov/9808609/)
40. **A Highly Durable RNAi Therapeutic Inhibitor of PCSK9.** Fitzgerald K, White S, Borodovsky A, et al. *N Engl J Med* 2017. [PMID 27959715](https://pubmed.ncbi.nlm.nih.gov/27959715/)
    *The months-long hepatic residence of GalNAc-siRNA that the INCL_LIV compartment represents.*

## 9. Lipid-lowering efficacy trials — calibration targets

41. **Comparative dose efficacy study of atorvastatin versus simvastatin, pravastatin, lovastatin, and fluvastatin in patients with hypercholesterolemia (the CURVES study).** Jones P, Kafonek S, Laurora I, Hunninghake D. *Am J Cardiol* 1998. [PMID 9514454](https://pubmed.ncbi.nlm.nih.gov/9514454/)
    *Target: atorvastatin 10/20/40/80 mg gives -37/-43/-49/-55 % LDL-C.*
42. **Comparison of the efficacy and safety of rosuvastatin versus atorvastatin, simvastatin, and pravastatin across doses (STELLAR Trial).** Jones PH, Davidson MH, Stein EA, et al. *Am J Cardiol* 2003. [PMID 12860216](https://pubmed.ncbi.nlm.nih.gov/12860216/)
    *Target: rosuvastatin 10/20/40 mg gives -46/-52/-58 % LDL-C; also the HDL and TG responses.*
43. **Efficacy and safety of a potent new selective cholesterol absorption inhibitor, ezetimibe, in patients with primary hypercholesterolemia.** Dujovne CA, Ettinger MP, McNeer JF, et al. *Am J Cardiol* 2002. [PMID 12423709](https://pubmed.ncbi.nlm.nih.gov/12423709/)
    *Target: ezetimibe monotherapy gives -18 % LDL-C.*
44. **Ezetimibe Added to Statin Therapy after Acute Coronary Syndromes (IMPROVE-IT).** Cannon CP, Blazing MA, Giugliano RP, et al. *N Engl J Med* 2015. [PMID 26039521](https://pubmed.ncbi.nlm.nih.gov/26039521/)
    *Target: ezetimibe adds -24 % on a statin background.*
45. **Anti-PCSK9 monotherapy for hypercholesterolemia: the MENDEL-2 randomized, controlled phase III clinical trial of evolocumab.** Koren MJ, Lundqvist P, Bolognese M, et al. *J Am Coll Cardiol* 2014. [PMID 24691094](https://pubmed.ncbi.nlm.nih.gov/24691094/)
    *Target: evolocumab monotherapy gives -57 % LDL-C.*
46. **Effect of evolocumab or ezetimibe added to moderate- or high-intensity statin therapy on LDL-C lowering in patients with hypercholesterolemia: the LAPLACE-2 randomized clinical trial.** Robinson JG, Nedergaard BS, Rogers WJ, et al. *JAMA* 2014. [PMID 24825642](https://pubmed.ncbi.nlm.nih.gov/24825642/)
    *Target: evolocumab adds about -67 % on a statin background.*
47. **Efficacy and safety of alirocumab in reducing lipids and cardiovascular events (ODYSSEY LONG TERM).** Robinson JG, Farnier M, Krempf M, et al. *N Engl J Med* 2015. [PMID 25773378](https://pubmed.ncbi.nlm.nih.gov/25773378/)
48. **Efficacy and safety of alirocumab in high cardiovascular risk patients with inadequately controlled hypercholesterolaemia on maximally tolerated doses of statins: the ODYSSEY COMBO II randomized controlled trial.** Cannon CP, Cariou B, Blom D, et al. *Eur Heart J* 2015. [PMID 25687353](https://pubmed.ncbi.nlm.nih.gov/25687353/)
49. **Efficacy and safety of the proprotein convertase subtilisin/kexin type 9 inhibitor alirocumab among high cardiovascular risk patients on maximally tolerated statin therapy: the ODYSSEY COMBO I study.** Kereiakes DJ, Robinson JG, Cannon CP, et al. *Am Heart J* 2015. [PMID 26027630](https://pubmed.ncbi.nlm.nih.gov/26027630/)
    *Target: alirocumab 75 mg Q2W gives about -45 % added to a statin.*
50. **Two Phase 3 Trials of Inclisiran in Patients with Elevated LDL Cholesterol (ORION-10 and ORION-11).** Ray KK, Wright RS, Kallend D, et al. *N Engl J Med* 2020. [PMID 32187462](https://pubmed.ncbi.nlm.nih.gov/32187462/)
    *Target: inclisiran gives -52 % LDL-C and -70 % PCSK9 with Q6M dosing.*
51. **Pooled Patient-Level Analysis of Inclisiran Trials in Patients With Familial Hypercholesterolemia or Atherosclerosis.** Wright RS, Ray KK, Raal FJ, et al. *J Am Coll Cardiol* 2021. [PMID 33663735](https://pubmed.ncbi.nlm.nih.gov/33663735/)
52. **Safety and Efficacy of Bempedoic Acid to Reduce LDL Cholesterol (CLEAR Harmony).** Ray KK, Bays HE, Catapano AL, et al. *N Engl J Med* 2019. [PMID 30865796](https://pubmed.ncbi.nlm.nih.gov/30865796/)
    *Target: bempedoic acid adds -18 % on a statin background.*
53. **Efficacy and Safety of Bempedoic Acid in Patients With Hypercholesterolemia and Statin Intolerance (CLEAR Serenity).** Laufs U, Banach M, Mancini GBJ, et al. *J Am Heart Assoc* 2019. [PMID 30922146](https://pubmed.ncbi.nlm.nih.gov/30922146/)
    *Target: bempedoic acid monotherapy gives about -21 % LDL-C.*
54. **Effects of long-term fenofibrate therapy on cardiovascular events in 9795 people with type 2 diabetes mellitus (the FIELD study): randomised controlled trial.** Keech A, Simes RJ, Barter P, et al. *Lancet* 2005. [PMID 16310551](https://pubmed.ncbi.nlm.nih.gov/16310551/)
    *Target: fenofibrate gives TG -40 % and HDL-C +9 %.*
55. **Atorvastatin with or without an antibody to PCSK9 in primary hypercholesterolemia.** Roth EM, McKenney JM, Hanotin C, et al. *N Engl J Med* 2012. [PMID 23113833](https://pubmed.ncbi.nlm.nih.gov/23113833/)

## 10. Cardiovascular outcome trials

56. **Evolocumab and Clinical Outcomes in Patients with Cardiovascular Disease (FOURIER).** Sabatine MS, Giugliano RP, Keech AC, et al. *N Engl J Med* 2017. [PMID 28304224](https://pubmed.ncbi.nlm.nih.gov/28304224/)
57. **Alirocumab and Cardiovascular Outcomes after Acute Coronary Syndrome (ODYSSEY OUTCOMES).** Schwartz GG, Steg PG, Szarek M, et al. *N Engl J Med* 2018. [PMID 30403574](https://pubmed.ncbi.nlm.nih.gov/30403574/)
58. **Efficacy and safety of more intensive lowering of LDL cholesterol: a meta-analysis of data from 170,000 participants in 26 randomised trials.** Cholesterol Treatment Trialists Collaboration, Baigent C, Blackwell L, et al. *Lancet* 2010. [PMID 21067804](https://pubmed.ncbi.nlm.nih.gov/21067804/)
    *Source for the 22 % relative risk reduction per 1 mmol/L used on the clinical-endpoints tab.*
59. **MRC/BHF Heart Protection Study of cholesterol lowering with simvastatin in 20,536 high-risk individuals: a randomised placebo-controlled trial.** Heart Protection Study Collaborative Group. *Lancet* 2002. [PMID 12114036](https://pubmed.ncbi.nlm.nih.gov/12114036/)
60. **Prevention of coronary and stroke events with atorvastatin in hypertensive patients who have average or lower-than-average cholesterol concentrations (ASCOT-LLA).** Sever PS, Dahlof B, Poulter NR, et al. *Lancet* 2003. [PMID 12686036](https://pubmed.ncbi.nlm.nih.gov/12686036/)
61. **Intensive lipid lowering with atorvastatin in patients with stable coronary disease (TNT).** LaRosa JC, Grundy SM, Waters DD, et al. *N Engl J Med* 2005. [PMID 15755765](https://pubmed.ncbi.nlm.nih.gov/15755765/)
62. **Randomised trial of cholesterol lowering in 4444 patients with coronary heart disease: the Scandinavian Simvastatin Survival Study (4S).** Scandinavian Simvastatin Survival Study Group. *Lancet* 1994. [PMID 7968073](https://pubmed.ncbi.nlm.nih.gov/7968073/)
63. **Prevention of coronary heart disease with pravastatin in men with hypercholesterolemia (WOSCOPS).** Shepherd J, Cobbe SM, Ford I, et al. *N Engl J Med* 1995. [PMID 7566020](https://pubmed.ncbi.nlm.nih.gov/7566020/)
64. **Rosuvastatin to prevent vascular events in men and women with elevated C-reactive protein (JUPITER).** Ridker PM, Danielson E, Fonseca FA, et al. *N Engl J Med* 2008. [PMID 18997196](https://pubmed.ncbi.nlm.nih.gov/18997196/)
65. **Cardiovascular Efficacy and Safety of Bococizumab in High-Risk Patients (SPIRE-1 and SPIRE-2).** Ridker PM, Revkin J, Amarenco P, et al. *N Engl J Med* 2017. [PMID 28304242](https://pubmed.ncbi.nlm.nih.gov/28304242/)
66. **Effects of dalcetrapib in patients with a recent acute coronary syndrome (dal-OUTCOMES).** Schwartz GG, Olsson AG, Abt M, et al. *N Engl J Med* 2012. [PMID 23126252](https://pubmed.ncbi.nlm.nih.gov/23126252/)
    *Negative CETP-inhibitor trial; the reason this model treats HDL-C as a marker rather than a target.*

## 11. Imaging and plaque trials

67. **Effect of Evolocumab on Progression of Coronary Disease in Statin-Treated Patients: The GLAGOV Randomized Clinical Trial.** Nicholls SJ, Puri R, Anderson T, et al. *JAMA* 2016. [PMID 27846344](https://pubmed.ncbi.nlm.nih.gov/27846344/)
    *Target: percent atheroma volume +0.05 % on statin alone versus -0.95 % with evolocumab at 76 weeks.*
68. **Effect of very high-intensity statin therapy on regression of coronary atherosclerosis: the ASTEROID trial.** Nissen SE, Nicholls SJ, Sipahi I, et al. *JAMA* 2006. [PMID 16533939](https://pubmed.ncbi.nlm.nih.gov/16533939/)

## 12. Guidelines and risk assessment

69. **2018 AHA/ACC/AACVPR/AAPA/ABC/ACPM/ADA/AGS/APhA/ASPC/NLA/PCNA Guideline on the Management of Blood Cholesterol.** Grundy SM, Stone NJ, Bailey AL, et al. *J Am Coll Cardiol* 2019. [PMID 30423393](https://pubmed.ncbi.nlm.nih.gov/30423393/)
70. **2019 ESC/EAS guidelines for the management of dyslipidaemias: lipid modification to reduce cardiovascular risk.** Mach F, Baigent C, Catapano AL, et al. *Eur Heart J* 2020. [PMID 31504418](https://pubmed.ncbi.nlm.nih.gov/31504418/)
71. **2021 ESC Guidelines on cardiovascular disease prevention in clinical practice.** Visseren FLJ, Mach F, Smulders YM, et al. *Eur Heart J* 2021. [PMID 34458905](https://pubmed.ncbi.nlm.nih.gov/34458905/)
72. **2013 ACC/AHA guideline on the assessment of cardiovascular risk.** Goff DC Jr, Lloyd-Jones DM, Bennett G, et al. *Circulation* 2014. [PMID 24239923](https://pubmed.ncbi.nlm.nih.gov/24239923/)
    *The Pooled Cohort Equations used on the dashboard. The group means are -29.18 for white women and 61.18 for white men; v1 of the Shiny app used the ln(age) coefficient (-29.799) as the womens mean and so overstated every womans risk by about 90 %.*

## 13. Systems-pharmacology models of this pathway

73. **A Mechanistic Systems Pharmacology Model for Prediction of LDL Cholesterol Lowering by PCSK9 Antagonism in Human Dyslipidemic Populations.** Gadkar K, Budha N, Baruch A, et al. *CPT Pharmacometrics Syst Pharmacol* 2014. [PMID 25426564](https://pubmed.ncbi.nlm.nih.gov/25426564/)
    *The closest published analogue to this model; its LDL-receptor and PCSK9 structure informed the phi formulation used here.*
74. **A physiologically based in silico kinetic model predicting plasma cholesterol concentrations in humans.** van de Pas NC, Woutersen RA, van Ommen B, et al. *J Lipid Res* 2012. [PMID 23024287](https://pubmed.ncbi.nlm.nih.gov/23024287/)
    *Source for the whole-body cholesterol flux magnitudes (de novo synthesis, absorption, bile acid synthesis, faecal sterol loss) that this model balances at baseline.*

---

*Compiled for the QSP Disease Model Library. Last verified against PubMed: 2026-12-18.*
