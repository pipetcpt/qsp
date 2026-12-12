# Barrett's Esophagus QSP model — references (v2, verified 2026-12-12)

Every PMID below was fetched from PubMed E-utilities and its title compared with the
citation (`python3 scripts/validate_refs.py barrett-esophagus/be_references.md`).
"Used for" says where the paper enters the model: a fitted target, a held-out check,
a fixed parameter, or context only (map).

---

## 1. Natural history and progression rates

1. **Hvid-Jensen F, et al. Incidence of adenocarcinoma among patients with Barrett's esophagus. N Engl J Med. 2011;365(15):1375-83.**
   <https://pubmed.ncbi.nlm.nih.gov/21995385/>
   Used for: fitted target NH1 — EAC 1.0 per 1000 person-years in patients without dysplasia (after year 1).

2. **Desai TK, et al. The incidence of oesophageal adenocarcinoma in non-dysplastic Barrett's oesophagus: a meta-analysis. Gut. 2012;61(7):970-6.**
   <https://pubmed.ncbi.nlm.nih.gov/21997553/>
   Used for: held-out checks NH3 (pooled 0.33 %/y) and NH4 (0.19 %/y in short-segment BE).

3. **Anaparthy R, et al. Association between length of Barrett's esophagus and risk of high-grade dysplasia or adenocarcinoma in patients without dysplasia. Clin Gastroenterol Hepatol. 2013;11(11):1430-6.**
   <https://pubmed.ncbi.nlm.nih.gov/23707463/>
   Used for: fitted target NH2 — HGD/EAC 0.67 %/y in NDBE (mean 3.6 cm, 88 % male).

4. **Duits LC, et al. Barrett's oesophagus patients with low-grade dysplasia can be accurately risk-stratified after histological review by an expert pathology panel. Gut. 2015;64(5):700-6.**
   <https://pubmed.ncbi.nlm.nih.gov/25034523/>
   Used for: fitted target NH5 — confirmed LGD progresses to HGD/EAC at 9.1 % per patient-year.

5. **Rastogi A, et al. Incidence of esophageal adenocarcinoma in patients with Barrett's esophagus and high-grade dysplasia: a meta-analysis. Gastrointest Endosc. 2008;67(3):394-8.**
   <https://pubmed.ncbi.nlm.nih.gov/18045592/>
   Used for: fitted target NH9 — HGD → EAC 6.58 per 100 patient-years.

6. **Krishnamoorthi R, et al. Factors Associated With Progression of Barrett's Esophagus: A Systematic Review and Meta-analysis. Clin Gastroenterol Hepatol. 2018;16(7):1046-1055.**
   <https://pubmed.ncbi.nlm.nih.gov/29199147/>
   Used for: fixed covariate effects (male OR 2.16, smoking 1.47, age 1.03/y, length 1.25/cm); PPI OR 0.55 (band of CP1).

7. **Pohl H, et al. Length of Barrett's oesophagus and cancer risk: implications from a large sample of patients with early oesophageal adenocarcinoma. Gut. 2016;65(2):196-201.**
   <https://pubmed.ncbi.nlm.nih.gov/26113177/>
   Used for: context for the segment-length gradient (NH4).

8. **Kastelein F, et al. Aberrant p53 protein expression is associated with an increased risk of neoplastic progression in patients with Barrett's oesophagus. Gut. 2013;62(12):1676-83.**
   <https://pubmed.ncbi.nlm.nih.gov/23256952/>
   Used for: context (map: p53 IHC as a risk marker); motivates the individual frailty term.

9. **Sharma P, et al. The development and validation of an endoscopic grading system for Barrett's esophagus: the Prague C & M criteria. Gastroenterology. 2006;131(5):1392-9.**
   <https://pubmed.ncbi.nlm.nih.gov/17101315/>
   Used for: definition of the segment-length covariate (Prague M).

10. **Coleman HG, et al. The Epidemiology of Esophageal Adenocarcinoma. Gastroenterology. 2018;154(2):390-405.**
    <https://pubmed.ncbi.nlm.nih.gov/28780073/>
    Used for: context (risk factors in the map).

11. **Ronkainen J, et al. Prevalence of Barrett's esophagus in the general population: an endoscopic study. Gastroenterology. 2005;129(6):1825-31.**
    <https://pubmed.ncbi.nlm.nih.gov/16344051/>
    Used for: context.

## 2. Reflux physiology and mucosal injury

12. **Champion G, et al. Duodenogastroesophageal reflux: relationship to pH and importance in Barrett's esophagus. Gastroenterology. 1994;107(3):747-54.**
    <https://pubmed.ncbi.nlm.nih.gov/8076761/>
    Used for: fitted BETA (bile reflux 32.8 → 4.7 % on omeprazole 20 mg BID, check RF1) and held-out RF2 (acid 13.8 → 0.8 %). This paper is why v2 lets acid suppression lower bile reflux, contrary to v1.

13. **Spechler SJ, et al. Gastric and esophageal pH in patients with Barrett's esophagus treated with three esomeprazole dosages: a randomized, double-blind, crossover trial. Am J Gastroenterol. 2006;101(9):1964-71.**
    <https://pubmed.ncbi.nlm.nih.gov/16848802/>
    Used for: held-out PK6 (intragastric pH>4 81.4 % on 40 mg BID) and RF3/RF4 (oesophageal AET < 5 %, 16–23 % abnormal).

14. **Nehra D, et al. Toxic bile acids in gastro-oesophageal reflux disease: influence of gastric acidity. Gut. 1999;44(5):598-602.**
    <https://pubmed.ncbi.nlm.nih.gov/10205192/>
    Used for: context (bile-acid species and gastric pH).

15. **Kauer WK, et al. Mixed reflux of gastric and duodenal juices is more harmful to the esophagus than gastric juice alone. The need for surgical therapy re-emphasized. Ann Surg. 1995;222(4):525-31.**
    <https://pubmed.ncbi.nlm.nih.gov/7574932/>
    Used for: injury weights (acid and bile both injure; bile weight 0.35 is an assumption).

16. **Vaezi MF, Richter JE. Role of acid and duodenogastroesophageal reflux in gastroesophageal reflux disease. Gastroenterology. 1996;111(5):1192-9.**
    <https://pubmed.ncbi.nlm.nih.gov/8898632/>
    Used for: context (acid and bile reflux rise together with disease severity).

17. **Souza RF, et al. Gastroesophageal reflux might cause esophagitis through a cytokine-mediated mechanism rather than caustic acid injury. Gastroenterology. 2009;137(5):1776-84.**
    <https://pubmed.ncbi.nlm.nih.gov/19660463/>
    Used for: injury → inflammation step (map: cytokine-mediated injury).

18. **Fitzgerald RC, et al. Inflammatory gradient in Barrett's oesophagus: implications for disease complications. Gut. 2002;51(3):316-22.**
    <https://pubmed.ncbi.nlm.nih.gov/12171950/>
    Used for: context (inflammation as a progression driver).

19. **Dvorak K, et al. Bile acids in combination with low pH induce oxidative stress and oxidative DNA damage: relevance to the pathogenesis of Barrett's oesophagus. Gut. 2007;56(6):763-71.**
    <https://pubmed.ncbi.nlm.nih.gov/17145738/>
    Used for: context (ROS, DNA damage).

20. **Jenkins GJ, et al. Deoxycholic acid at neutral and acid pH, is genotoxic to oesophageal cells through the induction of ROS: The potential role of anti-oxidants in Barrett's oesophagus. Carcinogenesis. 2007;28(1):136-42.**
    <https://pubmed.ncbi.nlm.nih.gov/16905748/>
    Used for: context (bile genotoxicity).

## 3. Metaplasia and clonal evolution (map context)

21. **Kazumori H, et al. Bile acids directly augment caudal related homeobox gene Cdx2 expression in oesophageal keratinocytes in Barrett's epithelium. Gut. 2006;55(1):16-25.**
    <https://pubmed.ncbi.nlm.nih.gov/16118348/>

22. **Milano F, et al. Bone morphogenetic protein 4 expressed in esophagitis induces a columnar phenotype in esophageal squamous cells. Gastroenterology. 2007;132(7):2412-21.**
    <https://pubmed.ncbi.nlm.nih.gov/17570215/>

23. **Que J, et al. Pathogenesis and Cells of Origin of Barrett's Esophagus. Gastroenterology. 2019;157(2):349-364.**
    <https://pubmed.ncbi.nlm.nih.gov/31082367/>

24. **Weaver JMJ, et al. Ordering of mutations in preinvasive disease stages of esophageal carcinogenesis. Nat Genet. 2014;46(8):837-843.**
    <https://pubmed.ncbi.nlm.nih.gov/24952744/>

25. **Stachler MD, et al. Paired exome analysis of Barrett's esophagus and adenocarcinoma. Nat Genet. 2015;47(9):1047-55.**
    <https://pubmed.ncbi.nlm.nih.gov/26192918/>

26. **Ross-Innes CS, et al. Whole-genome sequencing provides new insights into the clonal architecture of Barrett's esophagus and esophageal adenocarcinoma. Nat Genet. 2015;47(9):1038-46.**
    <https://pubmed.ncbi.nlm.nih.gov/26192915/>

27. **Killcoyne S, et al. Genomic copy number predicts esophageal cancer years before transformation. Nat Med. 2020;26(11):1726-1732.**
    <https://pubmed.ncbi.nlm.nih.gov/32895572/>

28. **Konturek PC, et al. Prostaglandins as mediators of COX-2 derived carcinogenesis in gastrointestinal tract. J Physiol Pharmacol. 2005;56 Suppl 5:57-73.**
    <https://pubmed.ncbi.nlm.nih.gov/16247189/>
    Used for: PGE2 → proliferation/apoptosis resistance (PSI term).

## 4. Acid-suppression pharmacology

29. **Katz PO, et al. Intragastric acid suppression and pharmacokinetics of twice-daily esomeprazole: a randomized, three-way crossover study. Aliment Pharmacol Ther. 2004;20(4):399-406.**
    <https://pubmed.ncbi.nlm.nih.gov/15298633/>
    Used for: fitted E_KIN and NH (pH>4: 40 mg QD 59.2 %, 20 mg BID 73.0 %, 40 mg BID 80.1 %; PK1–PK3).

30. **Röhss K, et al. Effect of esomeprazole 40 mg vs omeprazole 40 mg on 24-hour intragastric pH in patients with symptoms of gastroesophageal reflux disease. Dig Dis Sci. 2002;47(5):954-8.**
    <https://pubmed.ncbi.nlm.nih.gov/12018920/>
    Used for: fitted KX from the day-1/day-5 ratio (48.6/68.4 %); held-out PK4/PK5.

31. **Andersson T, et al. Pharmacokinetic studies with esomeprazole, the (S)-isomer of omeprazole. Clin Pharmacokinet. 2001;40(6):411-26.**
    <https://pubmed.ncbi.nlm.nih.gov/11475467/>
    Used for: esomeprazole bioavailability, clearance, half-life (PK8, PK9).

32. **Johnson DA, et al. A comparison of esomeprazole and lansoprazole for control of intragastric pH in patients with symptoms of gastro-oesophageal reflux disease. Aliment Pharmacol Ther. 2005;22(2):129-34.**
    <https://pubmed.ncbi.nlm.nih.gov/16011671/>
    Used for: dose ordering 40 mg BID > 40 mg QD (qualitative).

33. **Kagami T, et al. Potent acid inhibition by vonoprazan in comparison with esomeprazole, with reference to CYP2C19 genotype. Aliment Pharmacol Ther. 2016;43(10):1048-59.**
    <https://pubmed.ncbi.nlm.nih.gov/26991399/>
    Used for: held-out PK11, PK14, PK15 (vonoprazan 20 mg 95 %; genotype dependence of esomeprazole).

34. **Jenkins H, et al. Randomised clinical trial: safety, tolerability, pharmacokinetics and pharmacodynamics of repeated doses of TAK-438 (vonoprazan), a novel potassium-competitive acid blocker, in healthy male subjects. Aliment Pharmacol Ther. 2015;41(7):636-48.**
    <https://pubmed.ncbi.nlm.nih.gov/25707624/>
    Used for: fitted V_IC50 (40 mg UK pH>4 93.2 %); vonoprazan tmax and half-life (PK12, PK13).

35. **Klotz U, et al. Clinical impact of CYP2C19 polymorphism on the action of proton pump inhibitors: a review of a special problem. Int J Clin Pharmacol Ther. 2006;44(7):297-302.**
    <https://pubmed.ncbi.nlm.nih.gov/16961157/>
    Used for: CYP2C19 clearance multipliers; gastrin rises with PPI exposure (F4).

36. **Lima JJ, et al. Clinical Pharmacogenetics Implementation Consortium (CPIC) Guideline for CYP2C19 and Proton Pump Inhibitor Dosing. Clin Pharmacol Ther. 2021;109(6):1417-1423.**
    <https://pubmed.ncbi.nlm.nih.gov/32770672/>
    Used for: phenotype frequencies in the virtual population.

37. **Shin JM, Sachs G. Pharmacology of proton pump inhibitors. Curr Gastroenterol Rep. 2008;10(6):528-34.**
    <https://pubmed.ncbi.nlm.nih.gov/19006606/>
    Used for: covalent inactivation of active pumps only; pump resynthesis half-life (~54 h).

38. **Lundell L, et al. Systematic review: the effects of long-term proton pump inhibitor use on serum gastrin levels and gastric histology. Aliment Pharmacol Ther. 2015;42(6):649-63.**
    <https://pubmed.ncbi.nlm.nih.gov/26177572/>
    Used for: gastrin rise on long-term PPI (GMAX, assumption-level).

39. **Haigh CR, et al. Gastrin induces proliferation in Barrett's metaplasia through activation of the CCK2 receptor. Gastroenterology. 2003;124(3):615-25.**
    <https://pubmed.ncbi.nlm.nih.gov/12612900/>
    Used for: the optional trophic-gastrin hypothesis (KAPG, off by default).

## 5. Chemoprevention

40. **Jankowski JAZ, et al. Esomeprazole and aspirin in Barrett's oesophagus (AspECT): a randomised factorial trial. Lancet. 2018;392(10145):400-408.**
    <https://pubmed.ncbi.nlm.nih.gov/30057104/>
    Used for: held-out CP3–CP6. The trial reports time ratios (high- vs low-dose PPI 1.27; aspirin 1.24, NS; combination 1.59) for a composite that includes all-cause death; v1 had read these as hazard ratios 0.73/0.93/0.59 and cited a wrong PMID.

41. **Singh S, et al. Acid-suppressive medications and risk of oesophageal adenocarcinoma in patients with Barrett's oesophagus: a systematic review and meta-analysis. Gut. 2014;63(8):1229-37.**
    <https://pubmed.ncbi.nlm.nih.gov/24221456/>
    Used for: fitted PHI (CP1; PPI adjusted OR 0.29).

42. **Kastelein F, et al. Proton pump inhibitors reduce the risk of neoplastic progression in patients with Barrett's esophagus. Clin Gastroenterol Hepatol. 2013;11(4):382-8.**
    <https://pubmed.ncbi.nlm.nih.gov/23200977/>
    Used for: CP1 band (HR ~0.4).

43. **Zhang S, et al. Cyclooxygenase inhibitors use is associated with reduced risk of esophageal adenocarcinoma in patients with Barrett's esophagus: a meta-analysis. Br J Cancer. 2014;110(9):2378-88.**
    <https://pubmed.ncbi.nlm.nih.gov/24651385/>
    Used for: fitted PSI (CP2; aspirin RR 0.63).

44. **Falk GW, et al. A combination of esomeprazole and aspirin reduces tissue concentrations of prostaglandin E(2) in patients with Barrett's esophagus. Gastroenterology. 2012;143(4):917-26.**
    <https://pubmed.ncbi.nlm.nih.gov/22796132/>
    Used for: held-out PG1–PG3 (PGE2 falls 67.6 / 123.9 / 174.9 pg/mL with placebo / 81 / 325 mg aspirin on esomeprazole 40 mg BID).

45. **Corley DA, et al. Protective association of aspirin/NSAIDs and esophageal cancer: a systematic review and meta-analysis. Gastroenterology. 2003;124(1):47-56.**
    <https://pubmed.ncbi.nlm.nih.gov/12512029/>
    Used for: context.

46. **Heath EI, et al. Secondary chemoprevention of Barrett's esophagus with celecoxib: results of a randomized trial. J Natl Cancer Inst. 2007;99(7):545-57.**
    <https://pubmed.ncbi.nlm.nih.gov/17405999/>
    Used for: context (selective COX-2 inhibition did not prevent progression).

## 6. Endoscopic eradication therapy

47. **Shaheen NJ, et al. Radiofrequency ablation in Barrett's esophagus with dysplasia. N Engl J Med. 2009;360(22):2277-88.**
    <https://pubmed.ncbi.nlm.nih.gov/19474425/>
    Used for: fitted KE_IM, KE_D, HGD_RES (CE-IM 77.4 %, CE-D 90.5 % LGD / 81.0 % HGD); held-out sham and progression checks (AIM4–AIM8).

48. **Phoa KN, et al. Radiofrequency ablation vs endoscopic surveillance for patients with Barrett esophagus and low-grade dysplasia: a randomized clinical trial. JAMA. 2014;311(12):1209-17.**
    <https://pubmed.ncbi.nlm.nih.gov/24668102/>
    Used for: fitted NH7 (EAC 8.8 % at 3 y in controls); held-out NH6, NH8, SURF1–SURF4.

49. **Qumseya BJ, et al. Adverse Events After Radiofrequency Ablation in Patients With Barrett's Esophagus: A Systematic Review and Meta-analysis. Clin Gastroenterol Hepatol. 2016;14(8):1086-1095.**
    <https://pubmed.ncbi.nlm.nih.gov/27068041/>
    Used for: fitted K_STR (stricture 5.6 %).

50. **Sawas T, et al. Higher Rate of Barrett's Detection in the First Year After Successful Endoscopic Therapy: Meta-analysis. Am J Gastroenterol. 2018;113(7):959-971.**
    <https://pubmed.ncbi.nlm.nih.gov/29899439/>
    Used for: fitted R_RE1/R_MAT (IM recurrence 12 % and 7 % in years 1 and 2); held-out REC3 (3 %).

51. **Cotton CC, et al. Development of Evidence-Based Surveillance Intervals After Radiofrequency Ablation of Barrett's Esophagus. Gastroenterology. 2018;155(2):316-326.**
    <https://pubmed.ncbi.nlm.nih.gov/29655833/>
    Used for: context (recurrence by baseline histology).

52. **Krishnan K, et al. Increased risk for persistent intestinal metaplasia in patients with Barrett's esophagus and uncontrolled reflux exposure before radiofrequency ablation. Gastroenterology. 2012;143(3):576-81.**
    <https://pubmed.ncbi.nlm.nih.gov/22609385/>
    Used for: recurrence rises with reflux inflammation (RFL, falsifier F3).

53. **Pech O, et al. Long-term efficacy and safety of endoscopic resection for patients with mucosal adenocarcinoma of the esophagus. Gastroenterology. 2014;146(3):652-660.**
    <https://pubmed.ncbi.nlm.nih.gov/24269290/>
    Used for: EMR efficacy for intramucosal cancer (KE_EMR, assumption-level).

## 7. Antireflux surgery

54. **Maret-Ouda J, et al. Antireflux Surgery and Risk of Esophageal Adenocarcinoma: A Systematic Review and Meta-analysis. Ann Surg. 2016;263(2):251-7.**
    <https://pubmed.ncbi.nlm.nih.gov/26501714/>
    Used for: held-out CP7 (IRR 0.46, 0.20–1.08, in BE).

55. **Galmiche JP, et al. Laparoscopic antireflux surgery vs esomeprazole treatment for chronic GERD: the LOTUS randomized clinical trial. JAMA. 2011;305(19):1969-77.**
    <https://pubmed.ncbi.nlm.nih.gov/21586712/>
    Used for: context for the surgery effect size (SURG_A/SURG_B = 0.85 is an assumption).

## 8. Guidelines and surveillance

56. **Shaheen NJ, et al. Diagnosis and Management of Barrett's Esophagus: An Updated ACG Guideline. Am J Gastroenterol. 2022;117(4):559-587.**
    <https://pubmed.ncbi.nlm.nih.gov/35354777/>

57. **Fitzgerald RC, et al. British Society of Gastroenterology guidelines on the diagnosis and management of Barrett's oesophagus. Gut. 2014;63(1):7-42.**
    <https://pubmed.ncbi.nlm.nih.gov/24165758/>

58. **Fitzgerald RC, et al. Cytosponge-trefoil factor 3 versus usual care to identify Barrett's oesophagus in a primary care setting: a multicentre, pragmatic, randomised controlled trial. Lancet. 2020;396(10247):333-344.**
    <https://pubmed.ncbi.nlm.nih.gov/32738955/>

59. **Critchley-Thorne RJ, et al. A Tissue Systems Pathology Assay for High-Risk Barrett's Esophagus. Cancer Epidemiol Biomarkers Prev. 2016;25(6):958-68.**
    <https://pubmed.ncbi.nlm.nih.gov/27197290/>

60. **Curtius K, et al. A Molecular Clock Infers Heterogeneous Tissue Age Among Patients with Barrett's Esophagus. PLoS Comput Biol. 2016;12(5):e1004919.**
    <https://pubmed.ncbi.nlm.nih.gov/27168458/>
    Used for: context (multistage modelling of BE; heterogeneity between patients).
