# Acute Pancreatitis (AP) — QSP Model References (v2, validated 2026-12-10)

References supporting `ap_qsp_model.dot`, `ap_mrgsolve_model.R` and `ap_shiny_app.R`.
Every PubMed link was checked against the PubMed record with `python3 scripts/validate_refs.py`;
entries marked *calibration* or *validation* are the sources of the targets in `ap_calibration.csv`.
Product labels used for PK without a PubMed record: Sandostatin (octreotide), Merrem (meropenem), Kineret (anakinra).

---

## 1. Epidemiology, Classification, Severity

1. Banks PA, Bollen TL, Dervenis C, et al. **Classification of acute pancreatitis — 2012: revision of the Atlanta classification and definitions by international consensus.** *Gut.* 2013;62(1):102-11. https://pubmed.ncbi.nlm.nih.gov/23100216/
2. Petrov MS, Yadav D. **Global epidemiology and holistic prevention of pancreatitis.** *Nat Rev Gastroenterol Hepatol.* 2019;16(3):175-184. https://pubmed.ncbi.nlm.nih.gov/30482911/
3. Tenner S, Baillie J, DeWitt J, Vege SS. **American College of Gastroenterology guideline: management of acute pancreatitis.** *Am J Gastroenterol.* 2013;108(9):1400-15. https://pubmed.ncbi.nlm.nih.gov/23896955/
4. Crockett SD, Wani S, Gardner TB, Falck-Ytter Y, Barkun AN. **AGA Institute Guideline on Initial Management of Acute Pancreatitis.** *Gastroenterology.* 2018;154(4):1096-1101. https://pubmed.ncbi.nlm.nih.gov/29409760/
5. Working Group IAP/APA Acute Pancreatitis Guidelines. **IAP/APA evidence-based guidelines for the management of acute pancreatitis.** *Pancreatology.* 2013;13(4 Suppl 2):e1-15. https://pubmed.ncbi.nlm.nih.gov/24054878/
6. Wu BU, Johannes RS, Sun X, Tabak Y, Conwell DL, Banks PA. **The early prediction of mortality in acute pancreatitis: a large population-based study (BISAP).** *Gut.* 2008;57(12):1698-703. https://pubmed.ncbi.nlm.nih.gov/18519429/
7. Knaus WA, Draper EA, Wagner DP, Zimmerman JE. **APACHE II: a severity of disease classification system.** *Crit Care Med.* 1985;13(10):818-29. https://pubmed.ncbi.nlm.nih.gov/3928249/
8. Singer M, Deutschman CS, Seymour CW, et al. **The Third International Consensus Definitions for Sepsis and Septic Shock (Sepsis-3).** *JAMA.* 2016;315(8):801-10. https://pubmed.ncbi.nlm.nih.gov/26903338/
9. Balthazar EJ, Robinson DL, Megibow AJ, Ranson JH. **Acute pancreatitis: value of CT in establishing prognosis.** *Radiology.* 1990;174(2):331-6. https://pubmed.ncbi.nlm.nih.gov/2296641/
10. Mounzer R, Langmead CJ, Wu BU, et al. **Comparison of existing clinical scoring systems to predict persistent organ failure in patients with acute pancreatitis.** *Gastroenterology.* 2012;142(7):1476-82. https://pubmed.ncbi.nlm.nih.gov/22425589/
11. Marshall JC, Cook DJ, Christou NV, Bernard GR, Sprung CL, Sibbald WJ. **Multiple organ dysfunction score: a reliable descriptor of a complex clinical outcome.** *Crit Care Med.* 1995;23(10):1638-52. https://pubmed.ncbi.nlm.nih.gov/7587228/
12. Johnson CD, Abu-Hilal M. **Persistent organ failure during the first week as a marker of fatal outcome in acute pancreatitis.** *Gut.* 2004;53(9):1340-4. https://pubmed.ncbi.nlm.nih.gov/15306596/ — calibration: mortality 36/103 after persistent and 1/71 after transient organ failure.
13. Mofidi R, Duff MD, Wigmore SJ, Madhavan KK, Garden OJ, Parks RW. **Association between early systemic inflammatory response, severity of multiorgan dysfunction and death in acute pancreatitis.** *Br J Surg.* 2006;93(6):738-44. https://pubmed.ncbi.nlm.nih.gov/16671062/ — calibration: overall mortality 5.9 %; CRP at 48 h tracks Marshall score.
14. Petrov MS, Shanbhag S, Chakraborty M, Phillips AR, Windsor JA. **Organ failure and infection of pancreatic necrosis as determinants of mortality in patients with acute pancreatitis.** *Gastroenterology.* 2010;139(3):813-20. https://pubmed.ncbi.nlm.nih.gov/20540942/ — validation: mortality 30 % with organ failure, 32 % with infected necrosis.
15. Werner J, Feuerbach S, Uhl W, Büchler MW. **Management of acute pancreatitis: from surgery to interventional intensive care.** *Gut.* 2005;54(3):426-36. https://pubmed.ncbi.nlm.nih.gov/15710995/

## 2. Mechanism — Trypsinogen Activation & Genetics

16. Whitcomb DC, Gorry MC, Preston RA, et al. **Hereditary pancreatitis is caused by a mutation in the cationic trypsinogen gene (PRSS1).** *Nat Genet.* 1996;14(2):141-5. https://pubmed.ncbi.nlm.nih.gov/8841182/
17. Witt H, Luck W, Hennies HC, et al. **Mutations in the gene encoding the serine protease inhibitor, Kazal type 1 (SPINK1) are associated with chronic pancreatitis.** *Nat Genet.* 2000;25(2):213-6. https://pubmed.ncbi.nlm.nih.gov/10835640/
18. Sahin-Toth M. **Genetic risk in chronic pancreatitis: the misfolding-dependent pathway.** *Curr Opin Gastroenterol.* 2017;33(5):390-395. https://pubmed.ncbi.nlm.nih.gov/28650851/
19. Chen JM, Ferec C. **Genetics and pathogenesis of chronic pancreatitis: the 2012 update.** *Clin Res Hepatol Gastroenterol.* 2012;36(4):334-40. https://pubmed.ncbi.nlm.nih.gov/22749696/
20. Saluja AK, Bhagat L, Lee HS, Bhatia M, Frossard JL, Steer ML. **Secretagogue-induced digestive enzyme activation and cell injury in rat pancreatic acini.** *Am J Physiol.* 1999;276(4):G835-42. https://pubmed.ncbi.nlm.nih.gov/10198325/
21. Halangk W, Lerch MM, Brandt-Nedelev B, et al. **Role of cathepsin B in intracellular trypsinogen activation and the onset of acute pancreatitis.** *J Clin Invest.* 2000;106(6):773-81. https://pubmed.ncbi.nlm.nih.gov/10995788/
22. Dawra R, Sah RP, Dudeja V, et al. **Intra-acinar trypsinogen activation mediates early stages of pancreatic injury but not inflammation in mice with acute pancreatitis.** *Gastroenterology.* 2011;141(6):2210-7. https://pubmed.ncbi.nlm.nih.gov/21875495/
23. Saluja A, Dudeja V, Dawra R, Sah RP. **Early intra-acinar events in pathogenesis of pancreatitis.** *Gastroenterology.* 2019;156(7):1979-1993. https://pubmed.ncbi.nlm.nih.gov/30776339/

## 3. Calcium Signaling, Mitochondrial Injury, ER Stress

24. Petersen OH, Sutton R. **Ca2+ signalling and pancreatitis: effects of alcohol, bile and coffee.** *Trends Pharmacol Sci.* 2006;27(2):113-20. https://pubmed.ncbi.nlm.nih.gov/16406087/
25. Mukherjee R, Mareninova OA, Odinokova IV, et al. **Mechanism of mitochondrial permeability transition pore induction and damage in the pancreas: inhibition prevents acute pancreatitis.** *Gut.* 2016;65(8):1333-46. https://pubmed.ncbi.nlm.nih.gov/26071131/
26. Voronina S, Sukhomlin T, Johnson PR, Erdemli G, Petersen OH, Tepikin A. **Correlation of NADH and Ca2+ signals in mouse pancreatic acinar cells.** *J Physiol.* 2002;539(Pt 1):41-52. https://pubmed.ncbi.nlm.nih.gov/11850500/
27. Gerasimenko JV, Gryshchenko O, Ferdek PE, et al. **Ca2+ release-activated Ca2+ channel blockade as a potential tool in antipancreatitis therapy.** *Proc Natl Acad Sci U S A.* 2013;110(32):13186-91. https://pubmed.ncbi.nlm.nih.gov/23878235/
28. Lugea A, Tischler D, Nguyen J, et al. **Adaptive unfolded protein response attenuates alcohol-induced pancreatic damage.** *Gastroenterology.* 2011;140(3):987-97. https://pubmed.ncbi.nlm.nih.gov/21111739/
29. Mareninova OA, Hermann K, French SW, et al. **Impaired autophagic flux mediates acinar cell vacuole formation and trypsinogen activation in rodent models of acute pancreatitis.** *J Clin Invest.* 2009;119(11):3340-55. https://pubmed.ncbi.nlm.nih.gov/19805911/

## 4. Inflammatory Mediators

30. De Beaux AC, Ross JA, Maingay JP, Fearon KC, Carter DC. **Proinflammatory cytokine release by peripheral blood mononuclear cells from patients with acute pancreatitis.** *Br J Surg.* 1996;83(8):1071-5. https://pubmed.ncbi.nlm.nih.gov/8869305/
31. Mayer J, Rau B, Gansauge F, Beger HG. **Inflammatory mediators in human acute pancreatitis: clinical and pathophysiological implications.** *Gut.* 2000;47(4):546-52. https://pubmed.ncbi.nlm.nih.gov/10986216/
32. Sathyanarayan G, Garg PK, Prasad H, Tandon RK. **Elevated level of interleukin-6 predicts organ failure and severe disease in patients with acute pancreatitis.** *J Gastroenterol Hepatol.* 2007;22(4):550-4. https://pubmed.ncbi.nlm.nih.gov/17376050/
33. Norman J. **The role of cytokines in the pathogenesis of acute pancreatitis.** *Am J Surg.* 1998;175(1):76-83. https://pubmed.ncbi.nlm.nih.gov/9445247/
34. Hoque R, Sohail M, Malik A, et al. **TLR9 and the NLRP3 inflammasome link acinar cell death with inflammation in acute pancreatitis.** *Gastroenterology.* 2011;141(1):358-69. https://pubmed.ncbi.nlm.nih.gov/21439959/
35. Sendler M, van den Brandt C, Glaubitz J, et al. **NLRP3 inflammasome regulates development of systemic inflammatory response and compensatory anti-inflammatory response syndromes in mice with acute pancreatitis.** *Gastroenterology.* 2020;158(1):253-269. https://pubmed.ncbi.nlm.nih.gov/31593700/
36. Pepys MB, Hirschfield GM. **C-reactive protein: a critical update.** *J Clin Invest.* 2003;111(12):1805-12. https://pubmed.ncbi.nlm.nih.gov/12813013/
37. Yasuda T, Ueda T, Takeyama Y, et al. **Significant increase of serum high-mobility group box chromosomal protein 1 levels in patients with severe acute pancreatitis.** *Pancreas.* 2006;33(4):359-63. https://pubmed.ncbi.nlm.nih.gov/17079940/

## 5. Microcirculation, Capillary Leak, Coagulation

38. Cuthbertson CM, Christophi C. **Disturbances of the microcirculation in acute pancreatitis.** *Br J Surg.* 2006;93(5):518-30. https://pubmed.ncbi.nlm.nih.gov/16607683/
39. Klar E, Messmer K, Warshaw AL, Herfarth C. **Pancreatic ischaemia in experimental acute pancreatitis: mechanism, significance and therapy.** *Br J Surg.* 1990;77(11):1205-10. https://pubmed.ncbi.nlm.nih.gov/2252994/
40. Maeda K, Hirota M, Ichihara A, et al. **Applicability of disseminated intravascular coagulation parameters in the assessment of the severity of acute pancreatitis.** *Pancreas.* 2006;32(1):87-92. https://pubmed.ncbi.nlm.nih.gov/16340749/
41. Salomone T, Tosi P, Palareti G, et al. **Coagulative disorders in human acute pancreatitis: role for the D-dimer.** *Pancreas.* 2003;26(2):111-6. https://pubmed.ncbi.nlm.nih.gov/12604906/

## 6. Acinar Cell Death — Necrosis, Necroptosis, Pyroptosis, Ferroptosis

42. Wu J, Mulatibieke T, Ni J, et al. **Dichotomy between receptor-interacting protein 1- and receptor-interacting protein 3-mediated necroptosis in experimental pancreatitis.** *Am J Pathol.* 2017;187(5):1035-1048. https://pubmed.ncbi.nlm.nih.gov/28315674/
43. Liu Y, Chen XD, Yu J, et al. **Deletion of XIAP reduces the severity of acute pancreatitis via regulation of cell death and nuclear factor-κB activity.** *Cell Death Dis.* 2017;8(3):e2685. https://pubmed.ncbi.nlm.nih.gov/28300832/
44. Sendler M, Mayerle J, Lerch MM. **Necrosis, apoptosis, necroptosis, pyroptosis: it matters how acinar cells die during pancreatitis.** *Cell Mol Gastroenterol Hepatol.* 2016;2(4):407-408. https://pubmed.ncbi.nlm.nih.gov/28174728/

## 7. Gut Barrier, Microbiota, Bacterial Translocation

45. Liu J, Huang L, Luo M, Xia X. **Bacterial translocation in acute pancreatitis.** *Crit Rev Microbiol.* 2019;45(5-6):539-547. https://pubmed.ncbi.nlm.nih.gov/31851854/
46. Capurso G, Zerboni G, Signoretti M, et al. **Role of the gut barrier in acute pancreatitis.** *J Clin Gastroenterol.* 2012;46 Suppl:S46-51. https://pubmed.ncbi.nlm.nih.gov/22955357/
47. Fritz S, Hackert T, Hartwig W, et al. **Bacterial translocation and infected pancreatic necrosis in acute necrotizing pancreatitis derives from small bowel rather than from colon.** *Am J Surg.* 2010;200(1):111-7. https://pubmed.ncbi.nlm.nih.gov/20637344/

## 8. Lung & ARDS

48. Pastor CM, Matthay MA, Frossard JL. **Pancreatitis-associated acute lung injury: new insights.** *Chest.* 2003;124(6):2341-51. https://pubmed.ncbi.nlm.nih.gov/14665518/
49. Lankisch PG, Droge M, Becher R. **Pulmonary infiltrations: sign of severe acute pancreatitis.** *Int J Pancreatol.* 1996;19(2):113-5. https://pubmed.ncbi.nlm.nih.gov/8723553/

## 9. Renal — AKI

50. Petejova N, Martinek A. **Acute kidney injury following acute pancreatitis: a review.** *Biomed Pap Med Fac Univ Palacky Olomouc Czech Repub.* 2013;157(2):105-13. https://pubmed.ncbi.nlm.nih.gov/23774848/
51. Lin HY, Lai JI, Lai YC, Lin PC, Chang SC, Tang GJ. **Acute renal failure in severe pancreatitis: a population-based study.** *Ups J Med Sci.* 2011;116(2):155-9. https://pubmed.ncbi.nlm.nih.gov/21250932/

## 10. Fluid Resuscitation (LR vs NS, Aggressive vs Moderate)

52. de-Madaria E, Buxbaum JL, Maisonneuve P, et al. **Aggressive or moderate fluid resuscitation in acute pancreatitis (WATERFALL).** *N Engl J Med.* 2022;387(11):989-1000. https://pubmed.ncbi.nlm.nih.gov/36103415/
53. Wu BU, Hwang JQ, Gardner TH, et al. **Lactated Ringer's solution reduces systemic inflammation compared with saline in patients with acute pancreatitis.** *Clin Gastroenterol Hepatol.* 2011;9(8):710-717. https://pubmed.ncbi.nlm.nih.gov/21645639/
54. Buxbaum J, Quezada M, Da B, et al. **Early aggressive hydration hastens clinical improvement in mild acute pancreatitis.** *Am J Gastroenterol.* 2017;112(5):797-803. https://pubmed.ncbi.nlm.nih.gov/28266591/

## 11. Anti-Protease & Anti-Inflammatory Agents

55. Chen HM, Chen JC, Hwang TL, Jan YY, Chen MF. **Prospective and randomized study of gabexate mesilate for the treatment of severe acute pancreatitis with organ dysfunction.** *Hepatogastroenterology.* 2000;47(34):1147-50. https://pubmed.ncbi.nlm.nih.gov/11020900/
56. Tsujino T, Komatsu Y, Isayama H, et al. **Ulinastatin for pancreatitis after endoscopic retrograde cholangiopancreatography: a randomized, controlled trial.** *Clin Gastroenterol Hepatol.* 2005;3(4):376-83. https://pubmed.ncbi.nlm.nih.gov/15822043/
57. Park JY, Jeon TJ, Hwang MW, et al. **Comparison between ulinastatin and nafamostat for prevention of post-endoscopic retrograde cholangiopancreatography complications: a prospective, randomized trial.** *Pancreatology.* 2014;14(4):263-7. https://pubmed.ncbi.nlm.nih.gov/25062874/
58. Andriulli A, Leandro G, Federici T, et al. **Prophylactic administration of somatostatin or gabexate does not prevent pancreatitis after ERCP: an updated meta-analysis.** *Gastrointest Endosc.* 2007;65(4):624-32. https://pubmed.ncbi.nlm.nih.gov/17383459/
59. Heinrich S, Schafer M, Rousson V, Clavien PA. **Evidence-based treatment of acute pancreatitis: a look at established paradigms.** *Ann Surg.* 2006;243(2):154-68. https://pubmed.ncbi.nlm.nih.gov/16432347/
60. Büchler M, Malfertheiner P, Uhl W, et al. **Gabexate mesilate in human acute pancreatitis. German Pancreatitis Study Group.** *Gastroenterology.* 1993;104(4):1165-70. https://pubmed.ncbi.nlm.nih.gov/8462805/ — validation: no effect on mortality or complications.

## 12. Octreotide / Somatostatin

61. Chanson P, Timsit J, Harris AG. **Clinical pharmacokinetics of octreotide.** *Clin Pharmacokinet.* 1993;25(5):375-91. https://pubmed.ncbi.nlm.nih.gov/8287633/
62. Uhl W, Buchler MW, Malfertheiner P, Beger HG, Adler G, Gaus W. **A randomised, double blind, multicentre trial of octreotide in moderate to severe acute pancreatitis.** *Gut.* 1999;45(1):97-104. https://pubmed.ncbi.nlm.nih.gov/10369711/

## 13. Antibiotics & Infected Necrosis

63. Buchler MW, Gloor B, Muller CA, Friess H, Seiler CA, Uhl W. **Acute necrotizing pancreatitis: treatment strategy according to the status of infection.** *Ann Surg.* 2000;232(5):619-26. https://pubmed.ncbi.nlm.nih.gov/11066131/
64. Dellinger EP, Tellado JM, Soto NE, et al. **Early antibiotic treatment for severe acute necrotizing pancreatitis: a randomized, double-blind, placebo-controlled study.** *Ann Surg.* 2007;245(5):674-83. https://pubmed.ncbi.nlm.nih.gov/17457158/
65. Isenmann R, Runzi M, Kron M, et al. **Prophylactic antibiotic treatment in patients with predicted severe acute pancreatitis: a placebo-controlled, double-blind trial.** *Gastroenterology.* 2004;126(4):997-1004. https://pubmed.ncbi.nlm.nih.gov/15057739/
66. Besselink MG, van Santvoort HC, Boermeester MA, et al. **Timing and impact of infections in acute pancreatitis.** *Br J Surg.* 2009;96(3):267-73. https://pubmed.ncbi.nlm.nih.gov/19125434/ — calibration: infected necrosis diagnosed at a median of day 26.
67. Mentula P, Kylänpää-Bäck ML, Kemppainen E, et al. **Decreased HLA (human leucocyte antigen)-DR expression on peripheral blood monocytes predicts the development of organ failure in patients with acute pancreatitis.** *Clin Sci (Lond).* 2003;105(4):409-17. https://pubmed.ncbi.nlm.nih.gov/12780344/

## 14. Step-up Drainage / Surgical Strategy

68. van Santvoort HC, Besselink MG, Bakker OJ, et al. **A step-up approach or open necrosectomy for necrotizing pancreatitis (PANTER).** *N Engl J Med.* 2010;362(16):1491-502. https://pubmed.ncbi.nlm.nih.gov/20410514/
69. van Brunschot S, van Grinsven J, van Santvoort HC, et al. **Endoscopic or surgical step-up approach for infected necrotising pancreatitis: a multicentre randomised trial (TENSION).** *Lancet.* 2018;391(10115):51-58. https://pubmed.ncbi.nlm.nih.gov/29108721/
70. Bakker OJ, van Santvoort HC, van Brunschot S, et al. **Endoscopic transgastric vs surgical necrosectomy for infected necrotizing pancreatitis: a randomized trial (PENGUIN).** *JAMA.* 2012;307(10):1053-61. https://pubmed.ncbi.nlm.nih.gov/22416101/
71. van Santvoort HC, Bakker OJ, Bollen TL, et al. **A conservative and minimally invasive approach to necrotizing pancreatitis improves outcome.** *Gastroenterology.* 2011;141(4):1254-63. https://pubmed.ncbi.nlm.nih.gov/21741922/
72. Schepers NJ, Hallensleben NDL, Besselink MG, et al. **Urgent endoscopic retrograde cholangiopancreatography with sphincterotomy versus conservative treatment in predicted severe acute gallstone pancreatitis (APEC): a multicentre randomised controlled trial.** *Lancet.* 2020;396(10245):167-176. https://pubmed.ncbi.nlm.nih.gov/32682482/ — validation: composite RR 0.87 (0.64-1.18).

## 15. ERCP-Associated Pancreatitis (PEP) Prevention

73. Elmunzer BJ, Scheiman JM, Lehman GA, et al. **A randomized trial of rectal indomethacin to prevent post-ERCP pancreatitis.** *N Engl J Med.* 2012;366(15):1414-22. https://pubmed.ncbi.nlm.nih.gov/22494121/
74. Akshintala VS, Sperna Weiland CJ, Bhullar FA, et al. **Non-steroidal anti-inflammatory drugs, intravenous fluids, pancreatic stents, or their combinations for prevention of post-ERCP pancreatitis: a network meta-analysis.** *Lancet Gastroenterol Hepatol.* 2021;6(9):733-742. https://pubmed.ncbi.nlm.nih.gov/34214449/
75. Park CH, Paik WH, Park ET, et al. **Aggressive intravenous hydration with lactated Ringer's solution for prevention of post-ERCP pancreatitis: a prospective randomized multicenter clinical trial.** *Endoscopy.* 2018;50(4):378-385. https://pubmed.ncbi.nlm.nih.gov/29237204/
76. Cavallini G, Tittobello A, Frulloni L, Masci E, Mariana A, Di Francesco V. **Gabexate for the prevention of pancreatic damage related to endoscopic retrograde cholangiopancreatography.** *N Engl J Med.* 1996;335(13):919-23. https://pubmed.ncbi.nlm.nih.gov/8786777/ — validation: PEP 2 % vs 8 %, hyperenzymaemia 66 %.
77. Choi CW, Kang DH, Kim GH, et al. **Nafamostat mesylate in the prevention of post-ERCP pancreatitis and risk factors for post-ERCP pancreatitis.** *Gastrointest Endosc.* 2009;69(4):e11-8. https://pubmed.ncbi.nlm.nih.gov/19327467/ — calibration: PEP 3.3 % vs 7.4 %.
78. Levenick JM, Gordon SR, Fadden LL, et al. **Rectal indomethacin does not prevent post-ERCP pancreatitis in consecutive patients.** *Gastroenterology.* 2016;150(4):911-7. https://pubmed.ncbi.nlm.nih.gov/26775631/

## 16. Hypertriglyceridemia-Induced AP

79. Scherer J, Singh VP, Pitchumoni CS, Yadav D. **Issues in hypertriglyceridemic pancreatitis: an update.** *J Clin Gastroenterol.* 2014;48(3):195-203. https://pubmed.ncbi.nlm.nih.gov/24172179/
80. Tsuang W, Navaneethan U, Ruiz L, Palascak JB, Gelrud A. **Hypertriglyceridemic pancreatitis: presentation and management.** *Am J Gastroenterol.* 2009;104(4):984-91. https://pubmed.ncbi.nlm.nih.gov/19293788/
81. Yang AL, McNabb-Baltar J. **Hypertriglyceridemia and acute pancreatitis.** *Pancreatology.* 2020;20(5):795-800. https://pubmed.ncbi.nlm.nih.gov/32571534/
82. Berberich AJ, Ziada A, Zou GY, Hegele RA. **Conservative management in hypertriglyceridemia-associated pancreatitis.** *J Intern Med.* 2019;286(6):644-650. https://pubmed.ncbi.nlm.nih.gov/31077464/ — calibration: TG t1/2 30.6 h, -69.8 % at 48 h.
83. Gubensek J, Andonova M, Jerman A, et al. **Comparable triglyceride reduction with plasma exchange and insulin in acute pancreatitis - a randomized trial.** *Front Med (Lausanne).* 2022;9:870067. https://pubmed.ncbi.nlm.nih.gov/35492338/ — calibration: TG -67 % (plasma exchange) vs -53 % (insulin) in 24 h.

## 17. Pain & Analgesia

84. Basurto Ona X, Rigau Comas D, Urrutia G. **Opioids for acute pancreatitis pain.** *Cochrane Database Syst Rev.* 2013;(7):CD009179. https://pubmed.ncbi.nlm.nih.gov/23888429/
85. Mather LE. **Clinical pharmacokinetics of fentanyl and its newer derivatives.** *Clin Pharmacokinet.* 1983;8(5):422-46. https://pubmed.ncbi.nlm.nih.gov/6226471/

## 18. Nutrition

86. Bakker OJ, van Brunschot S, van Santvoort HC, et al. **Early versus on-demand nasoenteric tube feeding in acute pancreatitis (PYTHON).** *N Engl J Med.* 2014;371(21):1983-93. https://pubmed.ncbi.nlm.nih.gov/25409371/
87. Petrov MS, McIlroy K, Grayson L, Phillips AR, Windsor JA. **Early nasogastric feeding versus nil per os in mild to moderate acute pancreatitis: a randomized controlled trial.** *Clin Nutr.* 2013;32(5):697-703. https://pubmed.ncbi.nlm.nih.gov/23340042/

## 19. IL-1 / Anakinra & Novel Anti-Inflammatories

88. Kylanpaa-Back ML, Takala A, Kemppainen E, et al. **Cellular markers of systemic inflammation and immune suppression in patients with organ failure due to severe acute pancreatitis.** *Scand J Gastroenterol.* 2001;36(10):1100-7. https://pubmed.ncbi.nlm.nih.gov/11589386/
89. Hartwig W, Werner J, Jimenez RE, et al. **Trypsin and activation of circulating trypsinogen contribute to pancreatitis-associated lung injury.** *Am J Physiol.* 1999;277(5):G1008-16. https://pubmed.ncbi.nlm.nih.gov/10564107/
90. Yang BB, Baughman S, Sullivan JT. **Pharmacokinetics of anakinra in subjects with different levels of renal function.** *Clin Pharmacol Ther.* 2003;74(1):85-94. https://pubmed.ncbi.nlm.nih.gov/12844139/

## 20. Long-Term Sequelae

91. Das SL, Singh PP, Phillips AR, Murphy R, Windsor JA, Petrov MS. **Newly diagnosed diabetes mellitus after acute pancreatitis: a systematic review and meta-analysis.** *Gut.* 2014;63(5):818-31. https://pubmed.ncbi.nlm.nih.gov/23929695/
92. Hollemans RA, Hallensleben NDL, Mager DJ, et al. **Pancreatic exocrine insufficiency following acute pancreatitis: systematic review and meta-analysis.** *Pancreatology.* 2018;18(3):253-262. https://pubmed.ncbi.nlm.nih.gov/29482892/

## 21. Biomarkers & Drug PK (calibration sources)

93. Ismail OZ, Bhayana V. **Lipase or amylase for the diagnosis of acute pancreatitis?** *Clin Biochem.* 2017;50(18):1275-1280. https://pubmed.ncbi.nlm.nih.gov/28720341/ — lipase/amylase kinetics and sensitivity.
94. Wu BU, Johannes RS, Sun X, Conwell DL, Banks PA. **Early changes in blood urea nitrogen predict mortality in acute pancreatitis.** *Gastroenterology.* 2009;137(1):129-35. https://pubmed.ncbi.nlm.nih.gov/19344722/ — validation: BUN at 24 h AUC 0.89.
95. Brown A, Orav J, Banks PA. **Hemoconcentration is an early marker for organ failure and necrotizing pancreatitis.** *Pancreas.* 2000;20(4):367-72. https://pubmed.ncbi.nlm.nih.gov/10824690/ — validation: haematocrit rule 17/18 vs 11/35.
96. Al-Omran M, Albalawi ZH, Tashkandi MF, Al-Ansary LA. **Enteral versus parenteral nutrition for acute pancreatitis.** *Cochrane Database Syst Rev.* 2010;(1):CD002837. https://pubmed.ncbi.nlm.nih.gov/20091534/ — validation: infection RR 0.39, death RR 0.50.
97. Helleberg L. **Clinical pharmacokinetics of indomethacin.** *Clin Pharmacokinet.* 1981;6(4):245-58. https://pubmed.ncbi.nlm.nih.gov/7249487/

