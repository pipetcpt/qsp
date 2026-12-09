# Achalasia (식도이완불능증) — QSP Model References

> Verified 2026-12-09: every PMID below was fetched from PubMed E-utilities and the
> bibliographic details are taken from the PubMed record (`python3 scripts/validate_refs.py
> achalasia/ach_references.md`). Notes in *italics* state what the model takes from the paper.

## 1. Epidemiology & natural history
_Model use: untreated baseline, disease duration_

1. Sadowski DC, Ackah F, Jiang B, et al. Achalasia: incidence, prevalence and survival. A population-based study. *Neurogastroenterol Motil* 2010;22:e256-61. https://pubmed.ncbi.nlm.nih.gov/20465592/
2. Samo S, Carlson DA, Gregory DL, et al. Incidence and Prevalence of Achalasia in Central Chicago, 2004-2014, Since the Widespread Use of High-Resolution Manometry. *Clin Gastroenterol Hepatol* 2017;15:366-373. https://pubmed.ncbi.nlm.nih.gov/27581064/
3. Eckardt VF, Hoischen T, Bernhard G. Life expectancy, complications, and causes of death in patients with achalasia: results of a 33-year follow-up investigation. *Eur J Gastroenterol Hepatol* 2008;20:956-60. https://pubmed.ncbi.nlm.nih.gov/18787460/
4. Mayberry JF. Epidemiology and demographics of achalasia. *Gastrointest Endosc Clin N Am* 2001;11:235-48, v. https://pubmed.ncbi.nlm.nih.gov/11319059/
5. Pandolfino JE, Gawron AJ. Achalasia: a systematic review. *JAMA* 2015;313:1841-52. https://pubmed.ncbi.nlm.nih.gov/25965233/ — *review used for untreated LESP/IRP ranges*
6. Boeckxstaens GE, Zaninotto G, Richter JE. Achalasia. *Lancet* 2014;383:83-93. https://pubmed.ncbi.nlm.nih.gov/23871090/

## 2. Aetiology, genetics & autoimmunity
_Model use: INFL (ganglionitis) state_

7. Boeckxstaens GE. Achalasia: virus-induced euthanasia of neurons?. *Am J Gastroenterol* 2008;103:1610-2. https://pubmed.ncbi.nlm.nih.gov/18557706/
8. Castagliuolo I, Brun P, Costantini M, et al. Esophageal achalasia: is the herpes simplex virus really innocent?. *J Gastrointest Surg* 2004;8:24-30; discussion 30. https://pubmed.ncbi.nlm.nih.gov/14746832/
9. Facco M, Brun P, Baesso I, et al. T cells in the myenteric plexus of achalasia patients show a skewed TCR repertoire and react to HSV-1 antigens. *Am J Gastroenterol* 2008;103:1598-609. https://pubmed.ncbi.nlm.nih.gov/18557707/
10. Gockel I, Becker J, Wouters MM, et al. Common variants in the HLA-DQ region confer susceptibility to idiopathic achalasia. *Nat Genet* 2014;46:901-4. https://pubmed.ncbi.nlm.nih.gov/24997987/
11. Becker J, Haas SL, Mokrowiecka A, et al. The HLA-DQβ1 insertion is a strong achalasia risk factor and displays a geospatial north-south gradient among Europeans. *Eur J Hum Genet* 2016;24:1228-31. https://pubmed.ncbi.nlm.nih.gov/26733285/
12. Romero-Hernández F, Furuzawa-Carballeda J, Hernández-Molina G, et al. Autoimmune comorbidity in achalasia patients. *J Gastroenterol Hepatol* 2018;33:203-208. https://pubmed.ncbi.nlm.nih.gov/28568312/
13. Kraichely RE, Farrugia G, Pittock SJ, et al. Neural autoantibody profile of primary achalasia. *Dig Dis Sci* 2010;55:307-11. https://pubmed.ncbi.nlm.nih.gov/19499338/
14. Grover S, Gockel I, Latiano A, et al. First genome-wide association study reveals immune-mediated aetiopathology in idiopathic achalasia. *Gut* 2025;75. https://pubmed.ncbi.nlm.nih.gov/41136183/

## 3. Myenteric pathology & inhibitory neurotransmission
_Model use: INH state, ANO and deglutitive relaxation (RMAX, R50)_

15. Csendes A, Smok G, Braghetto I, et al. Histological studies of Auerbach's plexuses of the oesophagus, stomach, jejunum, and colon in patients with achalasia of the oesophagus: correlation with gastric acid secretion, presence of parietal cells and gastric emptying of solids. *Gut* 1992;33:150-4. https://pubmed.ncbi.nlm.nih.gov/1541407/
16. Goldblum JR, Rice TW, Richter JE. Histopathologic features in esophagomyotomy specimens from patients with achalasia. *Gastroenterology* 1996;111:648-54. https://pubmed.ncbi.nlm.nih.gov/8780569/
17. De Giorgio R, Guerrini S, Barbara G, et al. Inflammatory neuropathies of the enteric nervous system. *Gastroenterology* 2004;126:1872-83. https://pubmed.ncbi.nlm.nih.gov/15188182/
18. Mearin F, Mourelle M, Guarner F, et al. Patients with achalasia lack nitric oxide synthase in the gastro-oesophageal junction. *Eur J Clin Invest* 1993;23:724-8. https://pubmed.ncbi.nlm.nih.gov/7508398/ — *nNOS absent at the EGJ*
19. Aggestrup S, Uddman R, Sundler F, et al. Lack of vasoactive intestinal polypeptide nerves in esophageal achalasia. *Gastroenterology* 1983;84:924-7. https://pubmed.ncbi.nlm.nih.gov/6832568/ — *VIP nerves lost*
20. Sifrim D, Janssens J, Vantrappen G. Failing deglutitive inhibition in primary esophageal motility disorders. *Gastroenterology* 1994;106:875-82. https://pubmed.ncbi.nlm.nih.gov/8143993/ — *failure of deglutitive inhibition*
21. Konturek JW, Thor P, Lukaszyk A, et al. Endogenous nitric oxide in the control of esophageal motility in humans. *J Physiol Pharmacol* 1997;48:201-9. https://pubmed.ncbi.nlm.nih.gov/9223025/

## 4. Classification, manometry & diagnosis
_Model use: IRP 15 mmHg cut-off (IRP50), subtypes, TBE_

22. Yadlapati R, Kahrilas PJ, Fox MR, et al. Esophageal motility disorders on high-resolution manometry: Chicago classification version 4.0(©). *Neurogastroenterol Motil* 2021;33:e14058. https://pubmed.ncbi.nlm.nih.gov/33373111/ — *Chicago v4.0*
23. Kahrilas PJ, Bredenoord AJ, Fox M, et al. The Chicago Classification of esophageal motility disorders, v3.0. *Neurogastroenterol Motil* 2015;27:160-74. https://pubmed.ncbi.nlm.nih.gov/25469569/
24. Pandolfino JE, Kwiatek MA, Nealis T, et al. Achalasia: a new clinically relevant classification by high-resolution manometry. *Gastroenterology* 2008;135:1526-33. https://pubmed.ncbi.nlm.nih.gov/18722376/ — *subtype definitions*
25. de Oliveira JM, Birgisson S, Doinoff C, et al. Timed barium swallow: a simple technique for evaluating esophageal emptying in patients with achalasia. *AJR Am J Roentgenol* 1997;169:473-9. https://pubmed.ncbi.nlm.nih.gov/9242756/ — *timed barium oesophagogram (TBE5)*
26. Rohof WO, Hirsch DP, Kessing BF, et al. Efficacy of treatment for patients with achalasia depends on the distensibility of the esophagogastric junction. *Gastroenterology* 2012;143:328-35. https://pubmed.ncbi.nlm.nih.gov/22562023/ — *EGJ distensibility*
27. Vaezi MF, Pandolfino JE, Yadlapati RH, et al. ACG Clinical Guidelines: Diagnosis and Management of Achalasia. *Am J Gastroenterol* 2020;115:1393-1411. https://pubmed.ncbi.nlm.nih.gov/32773454/ — *ACG 2020*
28. Zaninotto G, Bennett C, Boeckxstaens G, et al. The 2018 ISDE achalasia guidelines. *Dis Esophagus* 2018;31. https://pubmed.ncbi.nlm.nih.gov/30169645/
29. Oude Nijhuis RAB, Zaninotto G, Roman S, et al. European guidelines on achalasia: United European Gastroenterology and European Society of Neurogastroenterology and Motility recommendations. *United European Gastroenterol J* 2020;8:13-33. https://pubmed.ncbi.nlm.nih.gov/32213062/
30. Khashab MA, Vela MF, Thosani N, et al. ASGE guideline on the management of achalasia. *Gastrointest Endosc* 2020;91:213-227.e6. https://pubmed.ncbi.nlm.nih.gov/31839408/

## 5. Symptom score & quality of life
_Model use: Eckardt items (DYS, REG, CP, WITEM); success = Eckardt <= 3_

31. Eckardt VF, Aignherr C, Bernhard G. Predictors of outcome in patients with achalasia treated by pneumatic dilation. *Gastroenterology* 1992;103:1732-8. https://pubmed.ncbi.nlm.nih.gov/1451966/ — *Eckardt score*
32. Taft TH, Riehl M, Sodikoff JB, et al. Development and validation of the brief esophageal dysphagia questionnaire. *Neurogastroenterol Motil* 2016;28:1854-1860. https://pubmed.ncbi.nlm.nih.gov/27380834/
33. Urbach DR, Tomlinson GA, Harnish JL, et al. A measure of disease-specific health-related quality of life for achalasia. *Am J Gastroenterol* 2005;100:1668-76. https://pubmed.ncbi.nlm.nih.gov/16144120/
34. Frankhuisen R, Heijkoop R, van Herwaarden MA, et al. Validation of a disease-specific quality-of-life questionnaire in a large sample of Dutch achalasia patients. *Dis Esophagus* 2008;21:544-50. https://pubmed.ncbi.nlm.nih.gov/18430184/
35. Frankhuisen R, van Herwaarden MA, Heijkoop R, et al. Persisting symptoms and decreased health-related quality-of-life in a cross-sectional study of treated achalasia patients. *Aliment Pharmacol Ther* 2007;26:899-904. https://pubmed.ncbi.nlm.nih.gov/17767474/

## 6. Pharmacotherapy (calibration of drug PD)
_Model use: EMAXNO, ECISDN, ECNIF, ECSIL_

36. Gelfond M, Rozen P, Gilat T. Isosorbide dinitrate and nifedipine treatment of achalasia: a clinical, manometric and radionuclide evaluation. *Gastroenterology* 1982;83:963-9. https://pubmed.ncbi.nlm.nih.gov/6288509/ — *ISDN 5 mg SL -63.5 % at 10 min; nifedipine 20 mg -46.7 % at 30 min*
37. Bortolotti M, Labò G. Clinical and manometric effects of nifedipine in patients with esophageal achalasia. *Gastroenterology* 1981;80:39-44. https://pubmed.ncbi.nlm.nih.gov/7450409/ — *nifedipine 10-20 mg SL lowers LESP > 1 h*
38. Triadafilopoulos G, Aaronson M, Sackel S, et al. Medical treatment of esophageal achalasia. Double-blind crossover study with oral nifedipine, verapamil, and placebo. *Dig Dis Sci* 1991;36:260-7. https://pubmed.ncbi.nlm.nih.gov/1995258/ — *oral nifedipine: LESP falls, no symptom benefit vs placebo*
39. Bortolotti M, Mari C, Lopilato C, et al. Effects of sildenafil on esophageal motility of patients with idiopathic achalasia. *Gastroenterology* 2000;118:253-7. https://pubmed.ncbi.nlm.nih.gov/10648452/ — *sildenafil ~-50 % at 15-20 min, < 1 h*
40. Eherer AJ, Schwetz I, Hammer HF, et al. Effect of sildenafil on oesophageal motor function in healthy subjects and patients with oesophageal motor disorders. *Gut* 2002;50:758-64. https://pubmed.ncbi.nlm.nih.gov/12010875/ — *sildenafil effect up to 8 h in healthy subjects*
41. Wen ZH, Gardener E, Wang YP. Nitrates for achalasia. *Cochrane Database Syst Rev* 2004;2004:CD002299. https://pubmed.ncbi.nlm.nih.gov/14973987/

## 7. Pharmacokinetics & drug safety
_Model use: PK parameters_

42. Spörl-Radun S, Betzien G, Kaufmann B, et al. Effects and pharmacokinetics of isosorbide dinitrate in normal man. *Eur J Clin Pharmacol* 1980;18:237-44. https://pubmed.ncbi.nlm.nih.gov/7439242/ — *ISDN PK*
43. Kleinbloesem CH, van Brummelen P, Breimer DD. Nifedipine: relationship between pharmacokinetics and pharmacodynamics. *Clin Pharmacokinet* 1987;12:12-29. https://pubmed.ncbi.nlm.nih.gov/3545614/ — *nifedipine PK/PD*
44. Nichols DJ, Muirhead GJ, Harness JA. Pharmacokinetics of sildenafil after single oral doses in healthy male subjects: absolute bioavailability, food effects and dose proportionality. *Br J Clin Pharmacol* 2002;53 Suppl 1:5S-12S. https://pubmed.ncbi.nlm.nih.gov/11879254/ — *sildenafil CL 41 L/h, V 105 L, F 0.41*
45. Forgue ST, Patterson BE, Bedding AW, et al. Tadalafil pharmacokinetics in healthy subjects. *Br J Clin Pharmacol* 2006;61:280-8. https://pubmed.ncbi.nlm.nih.gov/16487221/ — *tadalafil CL/F 2.48 L/h, V/F 62.6 L*
46. Thadani U, Ripley TL. Side effects of using nitrates to treat heart failure and the acute coronary syndromes, unstable angina and acute myocardial infarction. *Expert Opin Drug Saf* 2007;6:385-96. https://pubmed.ncbi.nlm.nih.gov/17688382/ — *nitrate adverse effects*
47. Aoki KR. Pharmacology and immunology of botulinum toxin type A. *Clin Dermatol* 2003;21:476-80. https://pubmed.ncbi.nlm.nih.gov/14759579/ — *botulinum toxin pharmacology*

## 8. Botulinum toxin
_Model use: WACH, THBR, BoNT replays_

48. Pasricha PJ, Ravich WJ, Hendrix TR, et al. Intrasphincteric botulinum toxin for the treatment of achalasia. *N Engl J Med* 1995;332:774-8. https://pubmed.ncbi.nlm.nih.gov/7862180/ — *LESP -33 % at 1 wk*
49. Pasricha PJ, Ravich WJ, Hendrix TR, et al. Treatment of achalasia with intrasphincteric injection of botulinum toxin. A pilot trial. *Ann Intern Med* 1994;121:590-1. https://pubmed.ncbi.nlm.nih.gov/8085691/
50. Annese V, Bassotti G, Coccia G, et al. A multicentre randomised study of intrasphincteric botulinum toxin in patients with oesophageal achalasia. GISMAD Achalasia Study Group. *Gut* 2000;46:597-600. https://pubmed.ncbi.nlm.nih.gov/10764700/ — *82 % response at 30 d*
51. Vaezi MF, Richter JE, Wilcox CM, et al. Botulinum toxin versus pneumatic dilatation in the treatment of achalasia: a randomised trial. *Gut* 1999;44:231-9. https://pubmed.ncbi.nlm.nih.gov/9895383/ — *12-mo remission 32 % vs PD 70 %*
52. Zaninotto G, Annese V, Costantini M, et al. Randomized controlled trial of botulinum toxin versus laparoscopic heller myotomy for esophageal achalasia. *Ann Surg* 2004;239:364-70. https://pubmed.ncbi.nlm.nih.gov/15075653/ — *2-y 34 % vs LHM 87.5 %; diameter -5 % vs -19 %*
53. Allescher HD, Storr M, Seige M, et al. Treatment of achalasia: botulinum toxin injection vs. pneumatic balloon dilation. A prospective study with long-term follow-Up. *Endoscopy* 2001;33:1007-17. https://pubmed.ncbi.nlm.nih.gov/11740642/
54. Mikaeli J, Fazel A, Montazeri G, et al. Randomized controlled trial comparing botulinum toxin injection to pneumatic dilatation for the treatment of achalasia. *Aliment Pharmacol Ther* 2001;15:1389-96. https://pubmed.ncbi.nlm.nih.gov/11552910/

## 9. Pneumatic dilation
_Model use: DIL, THPD, re-dilation replay_

55. Boeckxstaens GE, Annese V, des Varannes SB, et al. Pneumatic dilation versus laparoscopic Heller's myotomy for idiopathic achalasia. *N Engl J Med* 2011;364:1807-16. https://pubmed.ncbi.nlm.nih.gov/21561346/ — *EAT: 2-y success PD 86 % vs LHM 90 %; LESP 12 vs 10 mmHg; abnormal acid 15 % vs 23 %*
56. Moonen A, Annese V, Belmans A, et al. Long-term results of the European achalasia trial: a multicentre randomised controlled trial comparing pneumatic dilation versus laparoscopic Heller myotomy. *Gut* 2016;65:732-9. https://pubmed.ncbi.nlm.nih.gov/26614104/ — *EAT 5-y: PD 82 % vs LHM 84 %; 25 % re-dilated*
57. Vaezi MF, Richter JE. Diagnosis and management of achalasia. American College of Gastroenterology Practice Parameter Committee. *Am J Gastroenterol* 1999;94:3406-12. https://pubmed.ncbi.nlm.nih.gov/10606295/
58. Hulselmans M, Vanuytsel T, Degreef T, et al. Long-term outcome of pneumatic dilation in the treatment of achalasia. *Clin Gastroenterol Hepatol* 2010;8:30-5. https://pubmed.ncbi.nlm.nih.gov/19782766/
59. Eckardt VF, Gockel I, Bernhard G. Pneumatic dilation for achalasia: late results of a prospective follow up investigation. *Gut* 2004;53:629-33. https://pubmed.ncbi.nlm.nih.gov/15082578/
60. Müller M, Keck C, Eckardt AJ, et al. Outcomes of pneumatic dilation in achalasia: Extended follow-up of more than 25 years with a focus on manometric subtypes. *J Gastroenterol Hepatol* 2018;33:1067-1074. https://pubmed.ncbi.nlm.nih.gov/29140553/

## 10. Laparoscopic Heller myotomy
_Model use: MYO, FUNDO (Dor), FUNDOF_

61. Patti MG, Pellegrini CA, Horgan S, et al. Minimally invasive surgery for achalasia: an 8-year experience with 168 patients. *Ann Surg* 1999;230:587-93; discussion 593-4. https://pubmed.ncbi.nlm.nih.gov/10522728/
62. Csendes A, Braghetto I, Henríquez A, et al. Late results of a prospective randomised study comparing forceful dilatation and oesophagomyotomy in patients with achalasia. *Gut* 1989;30:299-304. https://pubmed.ncbi.nlm.nih.gov/2651226/
63. Stefanidis D, Richardson W, Farrell TM, et al. SAGES guidelines for the surgical treatment of esophageal achalasia. *Surg Endosc* 2012;26:296-311. https://pubmed.ncbi.nlm.nih.gov/22044977/
64. Richards WO, Torquati A, Holzman MD, et al. Heller myotomy versus Heller myotomy with Dor fundoplication for achalasia: a prospective randomized double-blind clinical trial. *Ann Surg* 2004;240:405-12; discussion 412-5. https://pubmed.ncbi.nlm.nih.gov/15319712/ — *pathological GER 47.6 % after Heller alone vs 9.1 % with Dor (FUNDOF)*

## 11. Peroral endoscopic myotomy (POEM)
_Model use: MYO, SPCUT, reflux after POEM_

65. Inoue H, Minami H, Kobayashi Y, et al. Peroral endoscopic myotomy (POEM) for esophageal achalasia. *Endoscopy* 2010;42:265-71. https://pubmed.ncbi.nlm.nih.gov/20354937/
66. Werner YB, Hakanson B, Martinek J, et al. Endoscopic or Surgical Myotomy in Patients with Idiopathic Achalasia. *N Engl J Med* 2019;381:2219-2229. https://pubmed.ncbi.nlm.nih.gov/31800987/ — *2-y success POEM 83 % vs LHM 81.7 %; oesophagitis 44 % vs 29 %*
67. Ponds FA, Fockens P, Lei A, et al. Effect of Peroral Endoscopic Myotomy vs Pneumatic Dilation on Symptom Severity and Treatment Outcomes Among Treatment-Naive Patients With Achalasia: A Randomized Clinical Trial. *JAMA* 2019;322:134-144. https://pubmed.ncbi.nlm.nih.gov/31287522/ — *2-y success POEM 92 % vs PD 54 %; IRP 9.9 vs 12.6*
68. Inoue H, Sato H, Ikeda H, et al. Per-Oral Endoscopic Myotomy: A Series of 500 Patients. *J Am Coll Surg* 2015;221:256-64. https://pubmed.ncbi.nlm.nih.gov/26206634/
69. Repici A, Fuccio L, Maselli R, et al. GERD after per-oral endoscopic myotomy as compared with Heller's myotomy with fundoplication: a systematic review with meta-analysis. *Gastrointest Endosc* 2018;87:934-943.e18. https://pubmed.ncbi.nlm.nih.gov/29102729/ — *abnormal pH-metry POEM 39 % vs LHM 16.8 %*
70. Modayil RJ, Zhang X, Rothberg B, et al. Peroral endoscopic myotomy: 10-year outcomes from a large, single-center U.S. series with high follow-up completion and comprehensive analysis of long-term efficacy, safety, objective GERD, and endoscopic functional luminal assessment. *Gastrointest Endosc* 2021;94:930-942. https://pubmed.ncbi.nlm.nih.gov/33989646/
71. Haito-Chavez Y, Inoue H, Beard KW, et al. Comprehensive Analysis of Adverse Events Associated With Per Oral Endoscopic Myotomy in 1826 Patients: An International Multicenter Study. *Am J Gastroenterol* 2017;112:1267-1276. https://pubmed.ncbi.nlm.nih.gov/28534521/

## 12. Subtype-specific outcomes
_Model use: subtype parameters (PERI0, SPAS0, INH0)_

72. Rohof WO, Salvador R, Annese V, et al. Outcomes of treatment for achalasia depend on manometric subtype. *Gastroenterology* 2013;144:718-25; quiz e13-4. https://pubmed.ncbi.nlm.nih.gov/23277105/ — *2-y success II 96 %, I 81 %, III 66 %; type III PD 40 % vs LHM 86 %*
73. Salvador R, Costantini M, Zaninotto G, et al. The preoperative manometric pattern predicts the outcome of surgical treatment for esophageal achalasia. *J Gastrointest Surg* 2010;14:1635-45. https://pubmed.ncbi.nlm.nih.gov/20830530/
74. Khashab MA, Messallam AA, Onimaru M, et al. International multicenter experience with peroral endoscopic myotomy for the treatment of spastic esophageal disorders refractory to medical therapy (with video). *Gastrointest Endosc* 2015;81:1170-7. https://pubmed.ncbi.nlm.nih.gov/25634487/
75. Kumbhari V, Tieu AH, Onimaru M, et al. Peroral endoscopic myotomy (POEM) vs laparoscopic Heller myotomy (LHM) for the treatment of Type III achalasia in 75 patients: a multicenter comparative study. *Endosc Int Open* 2015;3:E195-201. https://pubmed.ncbi.nlm.nih.gov/26171430/
76. Andolfi C, Fisichella PM. Meta-analysis of clinical outcome after treatment for achalasia based on manometric subtypes. *Br J Surg* 2019;106:332-341. https://pubmed.ncbi.nlm.nih.gov/30690706/
77. Khan MA, Kumbhari V, Ngamruengphong S, et al. Is POEM the Answer for Management of Spastic Esophageal Disorders? A Systematic Review and Meta-Analysis. *Dig Dis Sci* 2017;62:35-44. https://pubmed.ncbi.nlm.nih.gov/27858325/

## 13. Long-term complications & cancer risk
_Model use: context (not modelled)_

78. Sandler RS, Nyrén O, Ekbom A, et al. The risk of esophageal cancer in patients with achalasia. A population-based study. *JAMA* 1995;274:1359-62. https://pubmed.ncbi.nlm.nih.gov/7563560/
79. Leeuwenburgh I, Scholten P, Alderliesten J, et al. Long-term esophageal cancer risk in patients with primary achalasia: a prospective study. *Am J Gastroenterol* 2010;105:2144-9. https://pubmed.ncbi.nlm.nih.gov/20588263/
80. Tustumi F, Bernardo WM, da Rocha JRM, et al. Esophageal achalasia: a risk factor for carcinoma. A systematic review and meta-analysis. *Dis Esophagus* 2017;30:1-8. https://pubmed.ncbi.nlm.nih.gov/28859394/
81. Leeuwenburgh I, Scholten P, Caljé TJ, et al. Barrett's esophagus and esophageal adenocarcinoma are common after treatment for achalasia. *Dig Dis Sci* 2013;58:244-52. https://pubmed.ncbi.nlm.nih.gov/23179142/
82. Tassi V, Lugaresi M, Mattioli B, et al. Incidence and risk factors for the development of epidermoid carcinoma in oesophageal achalasia†. *Eur J Cardiothorac Surg* 2019;55:956-963. https://pubmed.ncbi.nlm.nih.gov/30561564/

## 14. Pseudoachalasia & Chagas megaoesophagus (differential diagnosis)
_Model use: context (not modelled)_

83. Tracey JP, Traube M. Difficulties in the diagnosis of pseudoachalasia. *Am J Gastroenterol* 1994;89:2014-8. https://pubmed.ncbi.nlm.nih.gov/7942729/
84. Gockel I, Eckardt VF, Schmitt T, et al. Pseudoachalasia: a case series and analysis of the literature. *Scand J Gastroenterol* 2005;40:378-85. https://pubmed.ncbi.nlm.nih.gov/16028431/
85. Schizas D, Theochari NA, Katsaros I, et al. Pseudoachalasia: a systematic review of the literature. *Esophagus* 2020;17:216-222. https://pubmed.ncbi.nlm.nih.gov/31989338/
86. Herbella FA, Aquino JL, Stefani-Nakano S, et al. Treatment of achalasia: lessons learned with Chagas' disease. *Dis Esophagus* 2008;21:461-7. https://pubmed.ncbi.nlm.nih.gov/18430188/

## 15. Reviews

87. Triggs J, Pandolfino J. Recent advances in dysphagia management. *F1000Res* 2019;8. https://pubmed.ncbi.nlm.nih.gov/31508201/

---

**Total: 87 references, 87/87 PMIDs verified against PubMed.**
