# Chronic Pancreatitis QSP Model — References

For `cp_mrgsolve_model.R` (v2), `cp_vp.R`, `cp_validate.R`, `cp_shiny_app.R` and `cp_qsp_model.dot`.
v1 compiled 2026-06-19. Re-verified against PubMed E-utilities on 2026-12-15 (`python3 ../scripts/validate_refs.py cp_references.md`).
v1 had 19/55 correct PMIDs. Of the 36 mismatches, 23 were real papers cited under the wrong PMID and are corrected here. The other 13 are removed or replaced: 6 could not be found under the cited title (Cho 2018 *Gut*, Hegyi 2015 "TIGAR-O revisited", Bhimji StatPearls, Garg 2015, Moole 2016, Vonlaufen 2008), 4 were unverifiable or off-topic reviews (Domínguez-Muñoz 2007 and 2018, Ewald 2013, Bouwense 2013 *Pain*), 2 were off-topic (an antiplatelet guideline and a cancer-microenvironment review) and 1 was a duplicate. Two correctly linked but off-topic entries (DIOS in cystic fibrosis, IPMN guideline) are also dropped. 25 references are new, most of them calibration sources. Entries marked **[calibration]** are used for fitting or held-out checks (see `cp_validation_report.md`).

---

## 1. Epidemiology & natural history

1. Yadav D, Lowenfels AB. The epidemiology of pancreatitis and pancreatic cancer. *Gastroenterology*. 2013;144(6):1252–1261. https://pubmed.ncbi.nlm.nih.gov/23622135/
2. Olesen SS, Juel J, Nielsen AK, et al. Pain severity reduces life quality in chronic pancreatitis: implications for design of future outcome trials. *Pancreatology*. 2014;14(6):497–502. https://pubmed.ncbi.nlm.nih.gov/25455540/
3. Lévy P, Dominguez-Muñoz E, Imrie C, Löhr M, Maisonneuve P. Epidemiology of chronic pancreatitis: burden of the disease and consequences. *United European Gastroenterol J*. 2014;2(5):345–354. https://pubmed.ncbi.nlm.nih.gov/25360312/
4. Machicado JD, Yadav D. Epidemiology of recurrent acute and chronic pancreatitis: similarities and differences. *Dig Dis Sci*. 2017;62(7):1683–1691. https://pubmed.ncbi.nlm.nih.gov/28281168/
5. Conwell DL, Lee LS, Yadav D, et al. American Pancreatic Association Practice Guidelines in Chronic Pancreatitis. *Pancreas*. 2014;43(8):1143–1162. https://pubmed.ncbi.nlm.nih.gov/25333398/
6. **[calibration]** Malka D, Hammel P, Sauvanet A, et al. Risk factors for diabetes mellitus in chronic pancreatitis. *Gastroenterology*. 2000;119(5):1324–1332. https://pubmed.ncbi.nlm.nih.gov/11054391/
7. **[calibration]** Layer P, Yamamoto H, Kalthoff L, et al. The different courses of early- and late-onset idiopathic and alcoholic chronic pancreatitis. *Gastroenterology*. 1994;107(5):1481–1487. https://pubmed.ncbi.nlm.nih.gov/7926511/
8. **[calibration]** Lankisch PG, Löhr-Happe A, Otto J, Creutzfeldt W. Natural course in chronic pancreatitis. Pain, exocrine and endocrine pancreatic insufficiency and prognosis of the disease. *Digestion*. 1993;54(3):148–155. https://pubmed.ncbi.nlm.nih.gov/8359556/
9. **[calibration]** Ammann RW, Akovbiantz A, Largiader F, Schueler G. Course and outcome of chronic pancreatitis. Longitudinal study of a mixed medical-surgical series of 245 patients. *Gastroenterology*. 1984;86(5 Pt 1):820–828. https://pubmed.ncbi.nlm.nih.gov/6706066/
10. **[calibration]** Maisonneuve P, Lowenfels AB, Müllhaupt B, et al. Cigarette smoking accelerates progression of alcoholic chronic pancreatitis. *Gut*. 2005;54(4):510–514. https://pubmed.ncbi.nlm.nih.gov/15753536/
11. **[calibration]** Gullo L, Barbara L, Labò G. Effect of cessation of alcohol use on the course of pancreatic dysfunction in alcoholic pancreatitis. *Gastroenterology*. 1988;95(4):1063–1068. https://pubmed.ncbi.nlm.nih.gov/3410221/
12. **[calibration]** Strum WB. Abstinence in alcoholic chronic pancreatitis. Effect on pain and outcome. *J Clin Gastroenterol*. 1995;20(1):37–41. https://pubmed.ncbi.nlm.nih.gov/7884175/
13. Mullady DK, Yadav D, Amann ST, et al. Type of pain, pain-associated complications, quality of life, disability and resource utilisation in chronic pancreatitis: a prospective cohort study. *Gut*. 2011;60(1):77–84. https://pubmed.ncbi.nlm.nih.gov/21148579/
14. Ahmed Ali U, Issa Y, Hagenaars JC, et al. Risk of recurrent pancreatitis and progression to chronic pancreatitis after a first episode of acute pancreatitis. *Clin Gastroenterol Hepatol*. 2016;14(5):738–746. https://pubmed.ncbi.nlm.nih.gov/26772149/
15. Nøjgaard C, Becker U, Matzen P, et al. Progression from acute to chronic pancreatitis: prognostic factors, mortality, and natural course. *Pancreas*. 2011;40(8):1195–1200. https://pubmed.ncbi.nlm.nih.gov/21926938/
16. Steer ML, Waxman I, Freedman S. Chronic pancreatitis. *N Engl J Med*. 1995;332(22):1482–1490. https://pubmed.ncbi.nlm.nih.gov/7739686/

## 2. Aetiology, pathogenesis & stellate cells

17. Whitcomb DC. Genetic risk factors for pancreatic disorders. *Gastroenterology*. 2013;144(6):1292–1302. https://pubmed.ncbi.nlm.nih.gov/23622139/
18. Whitcomb DC, North American Pancreatitis Study Group. Pancreatitis: TIGAR-O Version 2 risk/etiology checklist with topic reviews, updates, and use primers. *Clin Transl Gastroenterol*. 2019;10(6):e00027. https://pubmed.ncbi.nlm.nih.gov/31166201/
19. Lerch MM, Gorelick FS. Models of acute and chronic pancreatitis. *Gastroenterology*. 2013;144(6):1180–1193. https://pubmed.ncbi.nlm.nih.gov/23622127/
20. Frossard JL, Steer ML, Pastor CM. Acute pancreatitis. *Lancet*. 2008;371(9607):143–152. https://pubmed.ncbi.nlm.nih.gov/18191686/
21. Masamune A, Shimosegawa T. Signal transduction in pancreatic stellate cells. *J Gastroenterol*. 2009;44(4):249–260. https://pubmed.ncbi.nlm.nih.gov/19271115/
22. Apte MV, Pirola RC, Wilson JS. Pancreatic stellate cells: a starring role in normal and diseased pancreas. *Front Physiol*. 2012;3:344. https://pubmed.ncbi.nlm.nih.gov/22973234/
23. Apte MV, Haber PS, Applegate TL, et al. Periacinar stellate shaped cells in rat pancreas: identification, isolation, and culture. *Gut*. 1998;43(1):128–133. https://pubmed.ncbi.nlm.nih.gov/9771417/
24. Bachem MG, Schneider E, Gross H, et al. Identification, culture, and characterization of pancreatic stellate cells in rats and humans. *Gastroenterology*. 1998;115(2):421–432. https://pubmed.ncbi.nlm.nih.gov/9679048/
25. Mews P, Phillips P, Fahmy R, et al. Pancreatic stellate cells respond to inflammatory cytokines: potential role in chronic pancreatitis. *Gut*. 2002;50(4):535–541. https://pubmed.ncbi.nlm.nih.gov/11889076/
26. Lee AT, Xu Z, Pothula SP, et al. Alcohol and cigarette smoke components activate human pancreatic stellate cells: implications for the progression of chronic pancreatitis. *Alcohol Clin Exp Res*. 2015;39(11):2123–2133. https://pubmed.ncbi.nlm.nih.gov/26463405/
27. Vonlaufen A, Phillips PA, Xu Z, et al. Withdrawal of alcohol promotes regression while continued alcohol intake promotes persistence of LPS-induced pancreatic injury in alcohol-fed rats. *Gut*. 2011;60(2):238–246. https://pubmed.ncbi.nlm.nih.gov/20870739/
28. Wilschanski M, Novak I. The cystic fibrosis of exocrine pancreas. *Cold Spring Harb Perspect Med*. 2013;3(5):a009746. https://pubmed.ncbi.nlm.nih.gov/23637307/
29. Lee MG, Ohana E, Park HW, Yang D, Muallem S. Molecular mechanism of pancreatic and salivary gland fluid and HCO3 secretion. *Physiol Rev*. 2012;92(1):39–74. https://pubmed.ncbi.nlm.nih.gov/22298651/

## 3. Exocrine insufficiency & PERT

30. **[calibration]** DiMagno EP, Go VL, Summerskill WH. Relations between pancreatic enzyme outputs and malabsorption in severe pancreatic insufficiency. *N Engl J Med*. 1973;288(16):813–815. https://pubmed.ncbi.nlm.nih.gov/4693931/
31. **[calibration]** Whitcomb DC, Lehman GA, Vasileva G, et al. Pancrelipase delayed-release capsules (CREON) for exocrine pancreatic insufficiency due to chronic pancreatitis or pancreatic surgery: a double-blind randomized trial. *Am J Gastroenterol*. 2010;105(10):2276–2286. https://pubmed.ncbi.nlm.nih.gov/20502447/
32. **[calibration]** Thorat V, Reddy N, Bhatia S, et al. Randomised clinical trial: the efficacy and safety of pancreatin enteric-coated minimicrospheres (Creon 40000 MMS) in patients with pancreatic exocrine insufficiency due to chronic pancreatitis — a double-blind, placebo-controlled study. *Aliment Pharmacol Ther*. 2012;36(5):426–436. https://pubmed.ncbi.nlm.nih.gov/22762290/
33. Ramesh H, Reddy N, Bhatia S, et al. A 51-week, open-label clinical trial in India to assess the efficacy and safety of pancreatin 40000 enteric-coated minimicrospheres in patients with pancreatic exocrine insufficiency due to chronic pancreatitis. *Pancreatology*. 2013;13(2):133–139. https://pubmed.ncbi.nlm.nih.gov/23561971/
34. Domínguez-Muñoz JE, Iglesias-García J, Iglesias-Rey M, et al. Effect of the administration schedule on the therapeutic efficacy of oral pancreatic enzyme supplements in patients with exocrine pancreatic insufficiency: a randomized, three-way crossover study. *Aliment Pharmacol Ther*. 2005;21(8):993–1000. https://pubmed.ncbi.nlm.nih.gov/15813835/
35. Domínguez-Muñoz JE. Pancreatic exocrine insufficiency: diagnosis and treatment. *J Gastroenterol Hepatol*. 2011;26 Suppl 2:12–16. https://pubmed.ncbi.nlm.nih.gov/21323992/
36. Dumasy V, Delhaye M, Cotton F, Deviere J. Fat malabsorption screening in chronic pancreatitis. *Am J Gastroenterol*. 2004;99(7):1350–1354. https://pubmed.ncbi.nlm.nih.gov/15233678/
37. Lindkvist B. Diagnosis and treatment of pancreatic exocrine insufficiency. *World J Gastroenterol*. 2013;19(42):7258–7266. https://pubmed.ncbi.nlm.nih.gov/24259956/
38. Löser C, Möllgaard A, Fölsch UR. Faecal elastase 1: a novel, highly sensitive, and specific tubeless pancreatic function test. *Gut*. 1996;39(4):580–586. https://pubmed.ncbi.nlm.nih.gov/8944569/
39. **[calibration]** Yaghoobi M, McNabb-Baltar J, Bijarchi R, Cotton PB. Pancreatic enzyme supplements are not effective for relieving abdominal pain in patients with chronic pancreatitis: meta-analysis and systematic review of randomized controlled trials. *Can J Gastroenterol Hepatol*. 2016;2016:8541839. https://pubmed.ncbi.nlm.nih.gov/27446871/

## 4. Pancreatogenic (type 3c) diabetes & nutrition

40. Hart PA, Bellin MD, Andersen DK, et al. Type 3c (pancreatogenic) diabetes mellitus secondary to chronic pancreatitis and pancreatic cancer. *Lancet Gastroenterol Hepatol*. 2016;1(3):226–237. https://pubmed.ncbi.nlm.nih.gov/28404095/
41. Ewald N, Kaufmann C, Raspe A, et al. Prevalence of diabetes mellitus secondary to pancreatic diseases (type 3c). *Diabetes Metab Res Rev*. 2012;28(4):338–342. https://pubmed.ncbi.nlm.nih.gov/22121010/
42. Andersen DK, Korc M, Petersen GM, et al. Diabetes, pancreatogenic diabetes, and pancreatic cancer. *Diabetes*. 2017;66(5):1103–1110. https://pubmed.ncbi.nlm.nih.gov/28507210/
43. Nathan DM, Kuenen J, Borg R, et al. Translating the A1C assay into estimated average glucose values. *Diabetes Care*. 2008;31(8):1473–1478. https://pubmed.ncbi.nlm.nih.gov/18540046/
44. Hall KD, Sacks G, Chandramohan D, et al. Quantification of the effect of energy imbalance on bodyweight. *Lancet*. 2011;378(9793):826–837. https://pubmed.ncbi.nlm.nih.gov/21872751/

## 5. Pain mechanisms

45. Drewes AM, Bouwense SAW, Campbell CM, et al. Guidelines for the understanding and management of pain in chronic pancreatitis. *Pancreatology*. 2017;17(5):720–731. https://pubmed.ncbi.nlm.nih.gov/28734722/
46. Poulsen JL, Olesen SS, Malver LP, Frøkjær JB, Drewes AM. Pain and chronic pancreatitis: a complex interplay of multiple mechanisms. *World J Gastroenterol*. 2013;19(42):7282–7291. https://pubmed.ncbi.nlm.nih.gov/24259959/
47. Lieb JG 2nd, Forsmark CE. Review article: pain and chronic pancreatitis. *Aliment Pharmacol Ther*. 2009;29(7):706–719. https://pubmed.ncbi.nlm.nih.gov/19284407/
48. Friess H, Zhu ZW, di Mola FF, et al. Nerve growth factor and its high-affinity receptor in chronic pancreatitis. *Ann Surg*. 1999;230(5):615–624. https://pubmed.ncbi.nlm.nih.gov/10561084/
49. Ceyhan GO, Demir IE, Rauch U, et al. Pancreatic neuropathy results in "neural remodeling" and altered pancreatic innervation in chronic pancreatitis and pancreatic cancer. *Am J Gastroenterol*. 2009;104(10):2555–2565. https://pubmed.ncbi.nlm.nih.gov/19568227/
50. Bouwense SA, Olesen SS, Drewes AM, et al. Pregabalin and placebo responders show different effects on central pain processing in chronic pancreatitis patients. *J Pain Res*. 2015;8:375–386. https://pubmed.ncbi.nlm.nih.gov/26203273/

## 6. Drug therapy, procedures & trials

51. **[calibration]** Olesen SS, Bouwense SA, Wilder-Smith OH, van Goor H, Drewes AM. Pregabalin reduces pain in patients with chronic pancreatitis in a randomized, controlled trial. *Gastroenterology*. 2011;141(2):536–543. https://pubmed.ncbi.nlm.nih.gov/21683078/
52. **[calibration]** Bhardwaj P, Garg PK, Maulik SK, et al. A randomized controlled trial of antioxidant supplementation for pain relief in patients with chronic pancreatitis. *Gastroenterology*. 2009;136(1):149–159.e2. https://pubmed.ncbi.nlm.nih.gov/18952082/
53. **[calibration]** Siriwardena AK, Mason JM, Sheen AJ, Makin AJ, Shah NS. Antioxidant therapy does not reduce pain in patients with chronic pancreatitis: the ANTICIPATE study. *Gastroenterology*. 2012;143(3):655–663.e1. https://pubmed.ncbi.nlm.nih.gov/22683257/
54. **[calibration]** Cahen DL, Gouma DJ, Nio Y, et al. Endoscopic versus surgical drainage of the pancreatic duct in chronic pancreatitis. *N Engl J Med*. 2007;356(7):676–684. https://pubmed.ncbi.nlm.nih.gov/17301298/
55. **[calibration]** Issa Y, Kempeneers MA, Bruno MJ, et al. Effect of early surgery vs endoscopy-first approach on pain in patients with chronic pancreatitis: the ESCAPE randomized clinical trial. *JAMA*. 2020;323(3):237–247. https://pubmed.ncbi.nlm.nih.gov/31961419/
56. Wilder-Smith CH, Hill L, Osler W, O'Keefe S. Effect of tramadol and morphine on pain and gastrointestinal motor function in patients with chronic pancreatitis. *Dig Dis Sci*. 1999;44(6):1107–1116. https://pubmed.ncbi.nlm.nih.gov/10389680/
57. Forsmark CE. Management of chronic pancreatitis. *Gastroenterology*. 2013;144(6):1282–1291.e3. https://pubmed.ncbi.nlm.nih.gov/23622138/
58. Gardner TB, Adler DG, Forsmark CE, et al. ACG clinical guideline: chronic pancreatitis. *Am J Gastroenterol*. 2020;115(3):322–339. https://pubmed.ncbi.nlm.nih.gov/32022720/

## 7. Pharmacokinetics

59. **[calibration]** Grond S, Sablotzki A. Clinical pharmacology of tramadol. *Clin Pharmacokinet*. 2004;43(13):879–923. https://pubmed.ncbi.nlm.nih.gov/15509185/
60. Lehmann KA, Kratzenberg U, Schroeder-Bark B, Horrichs-Haermeyer G. Postoperative patient-controlled analgesia with tramadol: analgesic efficacy and minimum effective concentrations. *Clin J Pain*. 1990;6(3):212–220. https://pubmed.ncbi.nlm.nih.gov/2135015/
61. **[calibration]** Bockbrader HN, Wesche D, Miller R, et al. A comparison of the pharmacokinetics and pharmacodynamics of pregabalin and gabapentin. *Clin Pharmacokinet*. 2010;49(10):661–669. https://pubmed.ncbi.nlm.nih.gov/20818832/
62. Olesen AE, Olofsen E, Olesen SS, et al. The absorption profile of pregabalin in chronic pancreatitis. *Basic Clin Pharmacol Toxicol*. 2012;111(6):385–390. https://pubmed.ncbi.nlm.nih.gov/22716224/

## 8. Autoimmune pancreatitis, imaging & long-term risks

63. Shimosegawa T, Chari ST, Frulloni L, et al. International consensus diagnostic criteria for autoimmune pancreatitis. *Pancreas*. 2011;40(3):352–358. https://pubmed.ncbi.nlm.nih.gov/21412117/
64. Hart PA, Zen Y, Chari ST. Recent advances in autoimmune pancreatitis. *Gastroenterology*. 2015;149(1):39–51. https://pubmed.ncbi.nlm.nih.gov/25770706/
65. Kawa S, Ota M, Yoshizawa K, et al. HLA DRB10405-DQB10401 haplotype is associated with autoimmune pancreatitis in the Japanese population. *Gastroenterology*. 2002;122(5):1264–1269. https://pubmed.ncbi.nlm.nih.gov/11984513/
66. Catalano MF, Sahai A, Levy M, et al. EUS-based criteria for the diagnosis of chronic pancreatitis: the Rosemont classification. *Gastrointest Endosc*. 2009;69(7):1251–1261. https://pubmed.ncbi.nlm.nih.gov/19243769/
67. Bang UC, Benfield T, Hyldstrup L, Bendtsen F, Beck Jensen JE. Mortality, cancer, and comorbidities associated with chronic pancreatitis: a Danish nationwide matched-cohort study. *Gastroenterology*. 2014;146(4):989–994. https://pubmed.ncbi.nlm.nih.gov/24389306/
68. Lowenfels AB, Maisonneuve P, Cavallini G, et al. Pancreatitis and the risk of pancreatic cancer. *N Engl J Med*. 1993;328(20):1433–1437. https://pubmed.ncbi.nlm.nih.gov/8479461/
