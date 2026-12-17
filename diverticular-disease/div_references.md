# Diverticular Disease (DIV) — QSP Model References

게실병 QSP 모델 참고문헌 · v2.0 (re-verified 2026-12-17)

Every PMID below was fetched from PubMed E-utilities and its title compared with the citation
(`python3 scripts/validate_refs.py diverticular-disease/div_references.md`). v1.0 listed 66
entries with DOI links only and no PubMed IDs. Several were off-topic or misattributed (a
depression meta-analysis, an antimalarial liver-injury paper, a stochastic reaction-diffusion
simulator, a hemorrhoid study, a calcium–bone model), and others had wrong years, journals or
volumes. See `div_validation_report.md` §5. Entries marked **[cal]** supply a number that sets a
parameter or is a calibration target in `div_calibration_checks.R`.

---

## 1. Reviews and guidelines (종설 · 진료지침)

1. Tursi A, Scarpignato C, Strate LL, et al. **Colonic diverticular disease.** *Nat Rev Dis Primers*. 2020;6(1):20.
   https://pubmed.ncbi.nlm.nih.gov/32218442/
2. Strate LL, Morris AM. **Epidemiology, pathophysiology, and treatment of diverticulitis.** *Gastroenterology*. 2019;156(5):1282-1298.e1.
   https://pubmed.ncbi.nlm.nih.gov/30660732/
3. Peery AF, Shaukat A, Strate LL. **AGA Clinical Practice Update on Medical Management of Colonic Diverticulitis: Expert Review.** *Gastroenterology*. 2021;160(3):906-911.e1.
   https://pubmed.ncbi.nlm.nih.gov/33279517/
4. Peery AF, et al. **ACG Clinical Guideline: Colonic Diverticulitis.** *Am J Gastroenterol*. 2026;121(7):1549-1561. Lifetime risk 3–5 %; suggests against routine antibiotics for low-risk uncomplicated disease.
   https://pubmed.ncbi.nlm.nih.gov/42390126/
5. Stollman N, Smalley W, Hirano I; AGA Institute Clinical Guidelines Committee. **American Gastroenterological Association Institute Guideline on the Management of Acute Diverticulitis.** *Gastroenterology*. 2015;149(7):1944-1949.
   https://pubmed.ncbi.nlm.nih.gov/26453777/
6. Hall J, Hardiman K, Lee S, et al. **The American Society of Colon and Rectal Surgeons Clinical Practice Guidelines for the Treatment of Left-Sided Colonic Diverticulitis.** *Dis Colon Rectum*. 2020;63(6):728-747.
   https://pubmed.ncbi.nlm.nih.gov/32384404/
7. Kruis W, Germer CT, Leifeld L. **Diverticular disease: guidelines of the German Society for Gastroenterology, Digestive and Metabolic Diseases and the German Society for General and Visceral Surgery.** *Digestion*. 2014;90(3):190-207.
   https://pubmed.ncbi.nlm.nih.gov/25413249/
8. Morris AM, Regenbogen SE, Hardiman KM, Hendren S. **Sigmoid diverticulitis: a systematic review.** *JAMA*. 2014;311(3):287-297.
   https://pubmed.ncbi.nlm.nih.gov/24430321/
9. Rezapour M, Ali S, Stollman N. **Diverticular disease: an update on pathogenesis and management.** *Gut Liver*. 2018;12(2):125-132.
   https://pubmed.ncbi.nlm.nih.gov/28494576/
10. Schieffer KM, Kline BP, Yochum GS, Koltun WA. **Pathophysiology of diverticular disease.** *Expert Rev Gastroenterol Hepatol*. 2018;12(7):683-692.
    https://pubmed.ncbi.nlm.nih.gov/29846097/

## 2. Epidemiology and natural history (역학 · 자연경과)

11. Peery AF, Keku TO, Martin CF, et al. **Distribution and characteristics of colonic diverticula in a United States screening population.** *Clin Gastroenterol Hepatol*. 2016;14(7):980-985.e1. **[cal]** prevalence of ≥1 diverticulum 35 / 40 / 58 % and of >10 diverticula 8 / 15 / 30 % at ≤50, 51–60 and >60 y (sets `kD`, `nCX` and the SUSD spread).
    https://pubmed.ncbi.nlm.nih.gov/26872402/
12. Peery AF, Barrett PR, Park D, et al. **A high-fiber diet does not protect against asymptomatic diverticulosis.** *Gastroenterology*. 2012;142(2):266-272.e1. **[cal]** highest vs lowest fibre quartile prevalence ratio 1.30, so the fibre → pressure → diverticulum link is kept weak (`aPRES`).
    https://pubmed.ncbi.nlm.nih.gov/22062360/
13. Shahedi K, Fuller G, Bolus R, et al. **Long-term risk of acute diverticulitis among patients with incidental diverticulosis found during colonoscopy.** *Clin Gastroenterol Hepatol*. 2013;11(12):1609-1613. **[cal]** 4.3 % over 11 y (6 per 1000 patient-years) sets `H0`. HR 0.76 per decade of age is entered directly as `bAGE`.
    https://pubmed.ncbi.nlm.nih.gov/23856358/
14. Bharucha AE, Parthasarathy G, Ditah I, et al. **Temporal trends in the incidence and natural history of diverticulitis: a population-based study.** *Am J Gastroenterol*. 2015;110(11):1589-1596. **[cal]** complications in 12 % of episodes; recurrence 22 % and 55 % at 10 y after the first and second episodes.
    https://pubmed.ncbi.nlm.nih.gov/26416187/
15. Hall JF, Roberts PL, Ricciardi R, et al. **Long-term follow-up after an initial episode of diverticulitis: what are the predictors of recurrence?** *Dis Colon Rectum*. 2011;54(3):283-288. **[cal]** 5-y recurrence 36 %.
    https://pubmed.ncbi.nlm.nih.gov/21304297/
16. Lee TH, Setty PT, Parthasarathy G, et al. **Aging, obesity, and the incidence of diverticulitis: a population-based study.** *Mayo Clin Proc*. 2018;93(9):1256-1265.
    https://pubmed.ncbi.nlm.nih.gov/30193674/
17. Granlund J, Svensson T, Olén O, et al. **The genetic influence on diverticular disease — a twin study.** *Aliment Pharmacol Ther*. 2012;35(9):1103-1107. Heritable share of risk (basis for the `FRAIL` spread).
    https://pubmed.ncbi.nlm.nih.gov/22432696/
18. Strate LL, Erichsen R, Baron JA, et al. **Heritability and familial aggregation of diverticular disease: a population-based study of twins and siblings.** *Gastroenterology*. 2013;144(4):736-742.e1.
    https://pubmed.ncbi.nlm.nih.gov/23313967/
19. Ma W, et al. **Lifestyle factors, genetic susceptibility and risk of incident diverticulitis: an integrated analysis of four prospective cohort studies and electronic health records-linked biobank.** *Gut*. 2025;74(12):2004-2011.
    https://pubmed.ncbi.nlm.nih.gov/40592564/

## 3. Diet, drugs and lifestyle as risk factors (식이 · 약물 · 생활습관)

20. Crowe FL, Appleby PN, Allen NE, Key TJ. **Diet and risk of diverticular disease in Oxford cohort of European Prospective Investigation into Cancer and Nutrition (EPIC): prospective study of British vegetarians and non-vegetarians.** *BMJ*. 2011;343:d4131. **[cal]** HR 0.59 (0.46–0.78) for the highest vs lowest fibre fifth (≥26 vs <14 g/day); cumulative risk of admission or death from age 50 to 70 is 4.4 % in meat eaters.
    https://pubmed.ncbi.nlm.nih.gov/21771850/
21. Aldoori WH, Giovannucci EL, Rockett HR, et al. **A prospective study of dietary fiber types and symptomatic diverticular disease in men.** *J Nutr*. 1998;128(4):714-719.
    https://pubmed.ncbi.nlm.nih.gov/9521633/
22. Strate LL, Keeley BR, Cao Y, et al. **Western dietary pattern increases, and prudent dietary pattern decreases, risk of incident diverticulitis in a prospective cohort study.** *Gastroenterology*. 2017;152(5):1023-1030.e2.
    https://pubmed.ncbi.nlm.nih.gov/28065788/
23. Strate LL, Liu YL, Syngal S, et al. **Nut, corn, and popcorn consumption and the incidence of diverticular disease.** *JAMA*. 2008;300(8):907-914.
    https://pubmed.ncbi.nlm.nih.gov/18728264/
24. Strate LL, Liu YL, Huang ES, et al. **Use of aspirin or nonsteroidal anti-inflammatory drugs increases risk for diverticulitis and diverticular bleeding.** *Gastroenterology*. 2011;140(5):1427-1433. **[cal]** non-aspirin NSAID HR 1.72 (1.40–2.11) sets `dNS`.
    https://pubmed.ncbi.nlm.nih.gov/21320500/
25. Strate LL, Liu YL, Aldoori WH, et al. **Physical activity decreases diverticular complications.** *Am J Gastroenterol*. 2009;104(5):1221-1230.
    https://pubmed.ncbi.nlm.nih.gov/19367267/
26. Strate LL. **Lifestyle factors and the course of diverticular disease.** *Dig Dis*. 2012;30(1):35-45.
    https://pubmed.ncbi.nlm.nih.gov/22572683/
27. Cummings JH, Bingham SA, Heaton KW, Eastwood MA. **Fecal weight, colon cancer risk, and dietary intake of nonstarch polysaccharides (dietary fiber).** *Gastroenterology*. 1992;103(6):1783-1789. **[cal]** about 18 g/day NSP gives about 150 g/day stool; sets `S0` and `sF`.
    https://pubmed.ncbi.nlm.nih.gov/1333426/
28. Burkitt DP, Walker AR, Painter NS. **Effect of dietary fibre on stools and the transit-times, and its role in the causation of disease.** *Lancet*. 1972;2(7792):1408-1412. The historical fibre hypothesis, which the model deliberately does not encode as a strong effect.
    https://pubmed.ncbi.nlm.nih.gov/4118696/
29. Painter NS, Burkitt DP. **Diverticular disease of the colon: a deficiency disease of Western civilization.** *Br Med J*. 1971;2(5759):450-454.
    https://pubmed.ncbi.nlm.nih.gov/4930390/

## 4. Colonic wall, motility and pressure (장벽 · 운동 · 내압)

30. Wess L, Eastwood MA, Wess TJ, et al. **Cross linking of collagen is increased in colonic diverticulosis.** *Gut*. 1995;37(1):91-94. Basis for the elastosis / cross-linking state `COLX`.
    https://pubmed.ncbi.nlm.nih.gov/7672689/
31. Whiteway J, Morson BC. **Elastosis in diverticular disease of the sigmoid colon.** *Gut*. 1985;26(3):258-266.
    https://pubmed.ncbi.nlm.nih.gov/3972272/
32. Wedel T, Büsing V, Heinrichs G, et al. **Diverticular disease is associated with an enteric neuropathy as revealed by morphometric analysis.** *Neurogastroenterol Motil*. 2010;22(4):407-414.
    https://pubmed.ncbi.nlm.nih.gov/20040058/
33. Bassotti G, Battaglia E, Spinozzi F, et al. **Twenty-four hour recordings of colonic motility in patients with diverticular disease: evidence for abnormal motility and propulsive activity.** *Dis Colon Rectum*. 2001;44(12):1814-1820.
    https://pubmed.ncbi.nlm.nih.gov/11742167/
34. Bassotti G, Battaglia E, De Roberto G, et al. **Alterations in colonic motility and relationship to pain in colonic diverticulosis.** *Clin Gastroenterol Hepatol*. 2005;3(3):248-253.
    https://pubmed.ncbi.nlm.nih.gov/15765444/
35. Painter NS, Truelove SC. **The intraluminal pressure patterns in diverticulosis of the colon. 3. The effect of prostigmine. IV. The effect of pethidine and probanthine.** *Gut*. 1964;5:365-373.
    https://pubmed.ncbi.nlm.nih.gov/14209923/

## 5. Microbiome, low-grade inflammation and visceral hypersensitivity (미생물 · 저등급 염증 · 내장 과민)

36. Barbara G, Scaioli E, Barbaro MR, et al. **Gut microbiota, metabolome and immune signatures in patients with uncomplicated diverticular disease.** *Gut*. 2017;66(7):1252-1261.
    https://pubmed.ncbi.nlm.nih.gov/27618836/
37. Daniels L, Budding AE, de Korte N, et al. **Fecal microbiome analysis as a diagnostic test for diverticulitis.** *Eur J Clin Microbiol Infect Dis*. 2014;33(11):1927-1936.
    https://pubmed.ncbi.nlm.nih.gov/24894339/
38. Tursi A, Brandimarte G, Elisei W, et al. **Faecal calprotectin in colonic diverticular disease: a case-control study.** *Int J Colorectal Dis*. 2009;24(1):49-55. Calprotectin as the readout of the low-grade inflammation state `CHR`.
    https://pubmed.ncbi.nlm.nih.gov/18941760/
39. Clemens CH, Samsom M, Roelofs J, et al. **Colorectal visceral perception in diverticular disease.** *Gut*. 2004;53(5):717-722. Rectal hypersensitivity in symptomatic but not asymptomatic disease (`VH`, `VHS`).
    https://pubmed.ncbi.nlm.nih.gov/15082591/
40. Humes DJ, Simpson J, Smith J, et al. **Visceral hypersensitivity in symptomatic diverticular disease and the role of neuropeptides and low grade inflammation.** *Neurogastroenterol Motil*. 2012;24(4):318-e163.
    https://pubmed.ncbi.nlm.nih.gov/22276853/
41. Simpson J, Sundler F, Humes DJ, et al. **Post inflammatory damage to the enteric nervous system in diverticular disease and its relationship to symptoms.** *Neurogastroenterol Motil*. 2009;21(8):847-e58. Basis for the post-episode damage state `SCAR`.
    https://pubmed.ncbi.nlm.nih.gov/19453515/
42. Dethlefsen L, Relman DA. **Incomplete recovery and individualized responses of the human distal gut microbiota to repeated antibiotic perturbation.** *Proc Natl Acad Sci U S A*. 2011;108 Suppl 1:4554-4561. Commensal recovery takes weeks (`rC`).
    https://pubmed.ncbi.nlm.nih.gov/20847294/
43. Ponziani FR, Zocco MA, D'Aversa F, et al. **Eubiotic properties of rifaximin: disruption of the traditional concepts in gut microbiota modulation.** *World J Gastroenterol*. 2017;23(25):4491-4499. Small collateral effect on commensals (`kRXC`).
    https://pubmed.ncbi.nlm.nih.gov/28740337/

## 6. Acute diverticulitis: course, severity and antibiotics (급성 게실염)

44. Hinchey EJ, Schaal PG, Richards GK. **Treatment of perforated diverticular disease of the colon.** *Adv Surg*. 1978;12:85-109.
    https://pubmed.ncbi.nlm.nih.gov/735943/
45. Chabok A, Påhlman L, Hjern F, et al. **Randomized clinical trial of antibiotics in acute uncomplicated diverticulitis.** *Br J Surg*. 2012;99(4):532-539. **[cal]** (AVOD) complications 1.9 % without vs 1.0 % with antibiotics; 1-y recurrence 16 % in both arms.
    https://pubmed.ncbi.nlm.nih.gov/22290281/
46. Isacson D, Smedh K, Nikberg M, Chabok A. **Long-term follow-up of the AVOD randomized trial of antibiotic avoidance in uncomplicated diverticulitis.** *Br J Surg*. 2019;106(11):1542-1548.
    https://pubmed.ncbi.nlm.nih.gov/31386199/
47. Daniels L, Ünlü Ç, de Korte N, et al. **Randomized clinical trial of observational versus antibiotic treatment for a first episode of CT-proven uncomplicated acute diverticulitis.** *Br J Surg*. 2017;104(1):52-61. **[cal]** (DIABOLO) median recovery 14 vs 12 days, HR 0.91.
    https://pubmed.ncbi.nlm.nih.gov/27686365/
48. van Dijk ST, Daniels L, Ünlü Ç, et al. **Long-term effects of omitting antibiotics in uncomplicated acute diverticulitis.** *Am J Gastroenterol*. 2018;113(7):1045-1052. **[cal]** 24-month recurrence 15.4 vs 14.9 %; complicated 4.8 vs 3.3 %.
    https://pubmed.ncbi.nlm.nih.gov/29700480/
49. Kechagias A, Sofianidis A, Zografos G, et al. **Index C-reactive protein predicts increased severity in acute sigmoid diverticulitis.** *Ther Clin Risk Manag*. 2018;14:1847-1853. **[cal]** median index CRP 80 (mild) vs 236 mg/L (severe); cut-off 173 mg/L.
    https://pubmed.ncbi.nlm.nih.gov/30323607/
50. Pepys MB, Hirschfield GM. **C-reactive protein: a critical update.** *J Clin Invest*. 2003;111(12):1805-1812.
    https://pubmed.ncbi.nlm.nih.gov/12813013/
51. Vigushin DM, Pepys MB, Hawkins PN. **Metabolic and scintigraphic studies of radioiodinated human C-reactive protein in health and disease.** *J Clin Invest*. 1993;91(4):1351-1357. **[cal]** CRP plasma half-life 19 h (`kCRP`).
    https://pubmed.ncbi.nlm.nih.gov/8473487/

## 7. Prevention of recurrence and treatment of symptoms (재발 예방 · 증상 치료)

52. Raskin JB, Kamm MA, Jamal MM, et al. **Mesalamine did not prevent recurrent diverticulitis in phase 3 controlled trials.** *Gastroenterology*. 2014;147(4):793-802. **[cal]** (PREVENT1/2) recurrence-free at 104 weeks: 53–63 % on mesalamine vs 65 % on placebo, and 59–69 % vs 68 %.
    https://pubmed.ncbi.nlm.nih.gov/25038431/
53. Kruis W, Kardalinos V, Eisenbach T, et al. **Randomised clinical trial: mesalazine versus placebo in the prevention of diverticulitis recurrence.** *Aliment Pharmacol Ther*. 2017;46(3):282-291.
    https://pubmed.ncbi.nlm.nih.gov/28543263/
54. Carter F, Alsayb M, Marshall JK, Yuan Y. **Mesalamine (5-ASA) for the prevention of recurrent diverticulitis.** *Cochrane Database Syst Rev*. 2017;10:CD009839.
    https://pubmed.ncbi.nlm.nih.gov/28973845/
55. Kruis W, Meier E, Schumacher M, et al. **Randomised clinical trial: mesalazine (Salofalk granules) for uncomplicated diverticular disease of the colon — a placebo-controlled study.** *Aliment Pharmacol Ther*. 2013;37(7):680-690. Primary pain endpoint not met in the ITT population.
    https://pubmed.ncbi.nlm.nih.gov/23414061/
56. Tursi A, Brandimarte G, Elisei W, et al. **Randomised clinical trial: mesalazine and/or probiotics in maintaining remission of symptomatic uncomplicated diverticular disease — a double-blind, randomised, placebo-controlled study.** *Aliment Pharmacol Ther*. 2013;38(7):741-751. **[cal]** symptomatic recurrence 13.7 % on cyclic mesalazine vs 46.0 % on placebo.
    https://pubmed.ncbi.nlm.nih.gov/23957734/
57. Tursi A, Brandimarte G, Giorgetti GM, Elisei W. **Mesalazine and/or Lactobacillus casei in maintaining long-term remission of symptomatic uncomplicated diverticular disease of the colon.** *Hepatogastroenterology*. 2008;55(84):916-920.
    https://pubmed.ncbi.nlm.nih.gov/18705297/
58. Papi C, Ciaco A, Koch M, Capurso L. **Efficacy of rifaximin in the treatment of symptomatic diverticular disease of the colon. A multicentre double-blind placebo-controlled trial.** *Aliment Pharmacol Ther*. 1995;9(1):33-39. **[cal]** symptom-free or mild at 12 months: 68.9 % on rifaximin + glucomannan vs 39.5 % on glucomannan + placebo.
    https://pubmed.ncbi.nlm.nih.gov/7766741/
59. Bianchi M, Festa V, Moretti A, et al. **Meta-analysis: long-term therapy with rifaximin in the management of uncomplicated diverticular disease.** *Aliment Pharmacol Ther*. 2011;33(8):902-910. **[cal]** pooled 1-y symptom-relief RD 29.0 % (24.5–33.6); diverticulitis RD −2 %.
    https://pubmed.ncbi.nlm.nih.gov/21366632/
60. Lanas A, Ponce J, Bignamini A, Mearin F. **One year intermittent rifaximin plus fibre supplementation vs. fibre supplementation alone to prevent diverticulitis recurrence: a proof-of-concept study.** *Dig Liver Dis*. 2013;45(2):104-109. **[cal]** 1-y recurrence 10.4 % vs 19.3 %.
    https://pubmed.ncbi.nlm.nih.gov/23092785/

## 8. Pharmacokinetics (약동학)

61. Descombe JJ, Dubourg D, Picard M, Palazzini E. **Pharmacokinetic study of rifaximin after oral administration in healthy volunteers.** *Int J Clin Pharmacol Res*. 1994;14(2):51-56. Negligible absorption; <0.01 % of the dose in urine.
    https://pubmed.ncbi.nlm.nih.gov/7836025/
62. Jiang ZD, Ke S, Palazzini E, et al. **In vitro activity and fecal concentration of rifaximin after oral administration.** *Antimicrob Agents Chemother*. 2000;44(8):2205-2206. **[cal]** MIC90 50 µg/mL; mean stool concentration 7,961 µg/g after 800 mg/day for 3 days (full text, PMC90042). Sets `fCOL`.
    https://pubmed.ncbi.nlm.nih.gov/10898704/
63. Darkoh C, Lichtenberger LM, Ajami N, et al. **Bile acids improve the antimicrobial effect of rifaximin.** *Antimicrob Agents Chemother*. 2010;54(9):3618-3624.
    https://pubmed.ncbi.nlm.nih.gov/20547807/
64. Frieri G, Giacomelli R, Pimpo M, et al. **Mucosal 5-aminosalicylic acid concentration inversely correlates with severity of colonic inflammation in patients with ulcerative colitis.** *Gut*. 2000;47(3):410-414.
    https://pubmed.ncbi.nlm.nih.gov/10940280/
65. Pimpo MT, Galletti B, Palumbo G, et al. **Mesalazine vanishing time from rectal mucosa following its topical administration.** *J Crohns Colitis*. 2010;4(1):102-105. **[cal]** mucosal 5-ASA 56.1 ng/mg one day and 9.65 ng/mg two days after an enema (`kMO` = 1.75/day); 1.32 ng/mg on oral therapy alone.
    https://pubmed.ncbi.nlm.nih.gov/21122491/
66. Lettieri JT, Rogge MC, Kaiser L, et al. **Pharmacokinetic profiles of ciprofloxacin after single intravenous and oral doses.** *Antimicrob Agents Chemother*. 1992;36(5):993-996. **[cal]** F 78 %, Vss 178 L, t½ 4.3 h.
    https://pubmed.ncbi.nlm.nih.gov/1510426/
67. Lau AH, Lam NP, Piscitelli SC, et al. **Clinical pharmacokinetics of metronidazole and other nitroimidazole anti-infectives.** *Clin Pharmacokinet*. 1992;23(5):328-364. **[cal]** F ≈100 %, t½ about 8 h.
    https://pubmed.ncbi.nlm.nih.gov/1478003/
