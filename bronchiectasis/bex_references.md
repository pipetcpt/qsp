# Bronchiectasis QSP model v2.0 — References · 참고문헌

Rebuilt on 2026-12-13 during the scheduled validation. Every PMID below was fetched from PubMed
E-utilities and its title matched to the citation (`python3 scripts/validate_refs.py bronchiectasis/bex_references.md`).
v1 listed 51 entries, of which only 15 PMIDs were correct (see `bex_validation_report.md`).
Entries marked **[CAL]** supply a number used to fit a parameter; **[VAL]** supply a held-out check;
**[PAR]** supply a fixed model parameter.

---

## 1. Disease burden, guidelines and severity · 질환 부담·지침·중증도

1. Quint JK, Millett ER, Joshi M, et al. Changes in the incidence, prevalence and mortality of bronchiectasis in the UK from 2004 to 2013: a population-based cohort study. *Eur Respir J.* 2016;47(1):186-193. https://pubmed.ncbi.nlm.nih.gov/26541539/
2. Polverino E, Goeminne PC, McDonnell MJ, et al. European Respiratory Society guidelines for the management of adult bronchiectasis. *Eur Respir J.* 2017;50(3):1700629. https://pubmed.ncbi.nlm.nih.gov/28889110/
3. Hill AT, Sullivan AL, Chalmers JD, et al. British Thoracic Society Guideline for bronchiectasis in adults. *Thorax.* 2019;74(Suppl 1):1-69. https://pubmed.ncbi.nlm.nih.gov/30545985/
4. Chalmers JD, Chang AB, Chotirmall SH, Dhar R, McShane PJ. Bronchiectasis. *Nat Rev Dis Primers.* 2018;4(1):45. https://pubmed.ncbi.nlm.nih.gov/30442957/
5. Chalmers JD, Goeminne P, Aliberti S, et al. The bronchiectasis severity index. An international derivation and validation study. *Am J Respir Crit Care Med.* 2014;189(5):576-585. https://pubmed.ncbi.nlm.nih.gov/24328736/
6. McDonnell MJ, Aliberti S, Goeminne PC, et al. Multidimensional severity assessment in bronchiectasis: an analysis of seven European cohorts. *Thorax.* 2016;71(12):1110-1118. https://pubmed.ncbi.nlm.nih.gov/27516225/
7. Chalmers JD, Polverino E, Crichton ML, et al. Bronchiectasis in Europe: data on disease characteristics from the European Bronchiectasis registry (EMBARC). *Lancet Respir Med.* 2023;11(7):637-649. https://pubmed.ncbi.nlm.nih.gov/37105206/
8. Flume PA, Chalmers JD, Olivier KN. Advances in bronchiectasis: endotyping, genetics, microbiome, and disease heterogeneity. *Lancet.* 2018;392(10150):880-890. https://pubmed.ncbi.nlm.nih.gov/30215383/

## 2. Vicious cycle: infection, neutrophils and elastase · 악순환: 감염·호중구·엘라스타제

9. Cole PJ. Inflammation: a two-edged sword — the model of bronchiectasis. *Eur J Respir Dis Suppl.* 1986;147:6-15. https://pubmed.ncbi.nlm.nih.gov/3533593/
10. **[VAL]** Chalmers JD, Smith MP, McHugh BJ, et al. Short- and long-term antibiotic treatment reduces airway and systemic inflammation in non-cystic fibrosis bronchiectasis. *Am J Respir Crit Care Med.* 2012;186(7):657-665. https://pubmed.ncbi.nlm.nih.gov/22744718/ — exacerbation odds ratio 1.20 per log10 bacterial load; antibiotics lower load and airway inflammation.
11. **[VAL]** Chalmers JD, Moffitt KL, Suarez-Cuartin G, et al. Neutrophil elastase activity is associated with exacerbations and lung function decline in bronchiectasis. *Am J Respir Crit Care Med.* 2017;195(10):1384-1393. https://pubmed.ncbi.nlm.nih.gov/27911604/ — NE rises at exacerbation and responds to antibiotics.
12. Keir HR, Shoemark A, Dicker AJ, et al. Neutrophil extracellular traps, disease severity, and antibiotic response in bronchiectasis: an international, observational, multicohort study. *Lancet Respir Med.* 2021;9(8):873-884. https://pubmed.ncbi.nlm.nih.gov/33609487/
13. **[PAR]** Martínez-García MA, Soler-Cataluña JJ, Perpiñá-Tordera M, Román-Sánchez P, Soriano J. Factors associated with lung function decline in adult patients with stable non-cystic fibrosis bronchiectasis. *Chest.* 2007;132(5):1565-1572. https://pubmed.ncbi.nlm.nih.gov/17998359/ — FEV1 decline 52.7 mL/yr.
14. Araújo D, Shteinberg M, Aliberti S, et al. The independent contribution of Pseudomonas aeruginosa infection to long-term clinical outcomes in bronchiectasis. *Eur Respir J.* 2018;51(2):1701953. https://pubmed.ncbi.nlm.nih.gov/29386336/

## 3. Microbiology and biofilm · 미생물·바이오필름

15. Donlan RM, Costerton JW. Biofilms: survival mechanisms of clinically relevant microorganisms. *Clin Microbiol Rev.* 2002;15(2):167-193. https://pubmed.ncbi.nlm.nih.gov/11932229/
16. Høiby N, Bjarnsholt T, Givskov M, Molin S, Ciofu O. Antibiotic resistance of bacterial biofilms. *Int J Antimicrob Agents.* 2010;35(4):322-332. https://pubmed.ncbi.nlm.nih.gov/20149602/
17. Tateda K, Comte R, Pechere JC, et al. Azithromycin inhibits quorum sensing in Pseudomonas aeruginosa. *Antimicrob Agents Chemother.* 2001;45(6):1930-1933. https://pubmed.ncbi.nlm.nih.gov/11353657/

## 4. Macrolides · 마크로라이드

18. **[CAL C3]** Wong C, Jayaram L, Karalus N, et al. Azithromycin for prevention of exacerbations in non-cystic fibrosis bronchiectasis (EMBRACE): a randomised, double-blind, placebo-controlled trial. *Lancet.* 2012;380(9842):660-667. https://pubmed.ncbi.nlm.nih.gov/22901887/ — rate ratio 0.38 over 6 months.
19. **[VAL]** Altenburg J, de Graaff CS, Stienstra Y, et al. Effect of azithromycin maintenance treatment on infectious exacerbations among patients with non-cystic fibrosis bronchiectasis: the BAT randomized controlled trial. *JAMA.* 2013;309(12):1251-1259. https://pubmed.ncbi.nlm.nih.gov/23532241/ — ≥1 exacerbation 46 % vs 80 %.
20. Serisier DJ, Martin ML, McGuckin MA, et al. Effect of long-term, low-dose erythromycin on pulmonary exacerbations among patients with non-cystic fibrosis bronchiectasis: the BLESS randomized controlled trial. *JAMA.* 2013;309(12):1260-1267. https://pubmed.ncbi.nlm.nih.gov/23532242/
21. **[VAL]** Chalmers JD, Boersma W, Lonergan M, et al. Long-term macrolide antibiotics for the treatment of bronchiectasis in adults: an individual participant data meta-analysis. *Lancet Respir Med.* 2019;7(10):845-854. https://pubmed.ncbi.nlm.nih.gov/31405828/ — IRR 0.49 overall, 0.36 with P. aeruginosa; FEV1 +67 mL (n.s.).
22. Kelly C, Chalmers JD, Crossingham I, et al. Macrolide antibiotics for bronchiectasis. *Cochrane Database Syst Rev.* 2018;3:CD012406. https://pubmed.ncbi.nlm.nih.gov/29543980/
23. **[PAR]** Foulds G, Shepard RM, Johnson RB. The pharmacokinetics of azithromycin in human serum and tissues. *J Antimicrob Chemother.* 1990;25(Suppl A):73-82. https://pubmed.ncbi.nlm.nih.gov/2154441/ — F 37 %, Cmax 0.4 mg/L after 500 mg.

## 5. Inhaled antibiotics · 흡입 항생제

24. **[VAL]** Barker AF, Couch L, Fiel SB, et al. Tobramycin solution for inhalation reduces sputum Pseudomonas aeruginosa density in bronchiectasis. *Am J Respir Crit Care Med.* 2000;162(2 Pt 1):481-485. https://pubmed.ncbi.nlm.nih.gov/10934074/ — −4.54 log10 CFU/g at week 4.
25. **[VAL]** Guan WJ, Xu JF, Luo H, et al. A double-blind randomized placebo-controlled phase 3 trial of tobramycin inhalation solution in adults with bronchiectasis with Pseudomonas aeruginosa infection. *Chest.* 2023;163(1):64-76. https://pubmed.ncbi.nlm.nih.gov/35863486/ — −1.74 log10 vs placebo at day 29.
26. **[PAR]** Geller DE, Pitlick WH, Nardella PA, Tracewell WG, Ramsey BW. Pharmacokinetics and bioavailability of aerosolized tobramycin in cystic fibrosis. *Chest.* 2002;122(1):219-226. https://pubmed.ncbi.nlm.nih.gov/12114362/ — sputum Cmax 1237 µg/g, serum 0.95 mg/L, systemic F 11.7 %.
27. **[VAL]** De Soyza A, Aksamit T, Bandel TJ, et al. RESPIRE 1: a phase III placebo-controlled randomised trial of ciprofloxacin dry powder for inhalation in non-cystic fibrosis bronchiectasis. *Eur Respir J.* 2018;51(1):1702052. https://pubmed.ncbi.nlm.nih.gov/29371383/
28. **[VAL]** Aksamit T, De Soyza A, Bandel TJ, et al. RESPIRE 2: a phase III placebo-controlled randomised trial of ciprofloxacin dry powder for inhalation in non-cystic fibrosis bronchiectasis. *Eur Respir J.* 2018;51(1):1702053. https://pubmed.ncbi.nlm.nih.gov/29371384/
29. Haworth CS, Bilton D, Chalmers JD, et al. Inhaled liposomal ciprofloxacin in patients with non-cystic fibrosis bronchiectasis and chronic lung infection with Pseudomonas aeruginosa (ORBIT-3 and ORBIT-4): two phase 3, randomised controlled trials. *Lancet Respir Med.* 2019;7(3):213-226. https://pubmed.ncbi.nlm.nih.gov/30658914/
30. **[CAL C1]** Haworth CS, Shteinberg M, Winthrop K, et al. Inhaled colistimethate sodium in patients with bronchiectasis and Pseudomonas aeruginosa infection: results of PROMIS-I, a randomised, double-blind, placebo-controlled trial. *Lancet Respir Med.* 2024;12(10):787-798. https://pubmed.ncbi.nlm.nih.gov/39270696/ — 0.58 vs 0.95 exacerbations/yr.
31. Haworth CS, Foweraker JE, Wilkinson P, Kenyon RF, Bilton D. Inhaled colistin in patients with bronchiectasis and chronic Pseudomonas aeruginosa infection. *Am J Respir Crit Care Med.* 2014;189(8):975-982. https://pubmed.ncbi.nlm.nih.gov/24625200/
32. **[VAL]** Laska IF, Crichton ML, Shoemark A, Chalmers JD. The efficacy and safety of inhaled antibiotics for the treatment of bronchiectasis in adults: a systematic review and meta-analysis. *Lancet Respir Med.* 2019;7(10):855-869. https://pubmed.ncbi.nlm.nih.gov/31405826/ — −2.32 log10 CFU/g; rate ratio 0.81.
33. **[PAR]** Begg EJ, Robson RA, Saunders DA, et al. The pharmacokinetics of oral fleroxacin and ciprofloxacin in plasma and sputum during acute and chronic dosing. *Br J Clin Pharmacol.* 2000;49(1):32-38. https://pubmed.ncbi.nlm.nih.gov/10606835/ — sputum/plasma ratio ~1.

## 6. DPP-1 inhibition (brensocatib) · DPP-1 억제제

34. **[PAR]** Palmér R, Mäenpää J, Jauhiainen A, et al. Dipeptidyl peptidase 1 inhibitor AZD7986 induces a sustained, exposure-dependent reduction in neutrophil elastase activity in healthy subjects. *Clin Pharmacol Ther.* 2018;104(6):1155-1164. https://pubmed.ncbi.nlm.nih.gov/29484635/ — IC50 394 nM, Hill 0.697, maturation MTT 348 h; >50 % NE reduction at 40 mg.
35. **[PAR]** Chalmers JD, Usansky H, Rubino CM, et al. Pharmacokinetic/pharmacodynamic evaluation of the dipeptidyl peptidase 1 inhibitor brensocatib for non-cystic fibrosis bronchiectasis. *Clin Pharmacokinet.* 2022;61(10):1457-1469. https://pubmed.ncbi.nlm.nih.gov/35976570/ — CL/F, Vc/F, Vp/F; patient AUCτ 1760 and 4540 ng·h/mL.
36. **[VAL]** Chalmers JD, Haworth CS, Metersky ML, et al. Phase 2 trial of the DPP-1 inhibitor brensocatib in bronchiectasis. *N Engl J Med.* 2020;383(22):2127-2137. https://pubmed.ncbi.nlm.nih.gov/32897034/ — WILLOW IRR 0.64 (10 mg), 0.75 (25 mg).
37. **[CAL C2]** Chalmers JD, Burgel PR, Daley CL, et al. Phase 3 trial of the DPP-1 inhibitor brensocatib in bronchiectasis. *N Engl J Med.* 2025;392(16):1569-1581. https://pubmed.ncbi.nlm.nih.gov/40267423/ — ASPEN RR 0.79 / 0.81; FEV1 −50 / −24 / −62 mL.

## 7. Mucoactive therapy · 점액 활성 치료

38. **[VAL]** O'Donnell AE, Barker AF, Ilowite JS, Fick RB. Treatment of idiopathic bronchiectasis with aerosolized recombinant human DNase I. rhDNase Study Group. *Chest.* 1998;113(5):1329-1334. https://pubmed.ncbi.nlm.nih.gov/9596315/ — more exacerbations and faster FEV1 decline on rhDNase.
39. **[PAR]** Shah PL, Scott SF, Knight RA, Hodson ME. The effects of recombinant human DNase on neutrophil elastase activity and interleukin-8 levels in the sputum of patients with cystic fibrosis. *Eur Respir J.* 1996;9(3):531-534. https://pubmed.ncbi.nlm.nih.gov/8730015/ — two-fold rise in protease activity in vitro.
40. **[VAL]** Fuchs HJ, Borowitz DS, Christiansen DH, et al. Effect of aerosolized recombinant human DNase on exacerbations of respiratory symptoms and on pulmonary function in patients with cystic fibrosis. *N Engl J Med.* 1994;331(10):637-642. https://pubmed.ncbi.nlm.nih.gov/7503821/
41. **[VAL]** Bilton D, Tino G, Barker AF, et al. Inhaled mannitol for non-cystic fibrosis bronchiectasis: a randomised, controlled trial. *Thorax.* 2014;69(12):1073-1079. https://pubmed.ncbi.nlm.nih.gov/25246664/ — rate ratio 0.92 (n.s.).
42. Kellett F, Robert NM. Nebulised 7% hypertonic saline improves lung function and quality of life in bronchiectasis. *Respir Med.* 2011;105(12):1831-1835. https://pubmed.ncbi.nlm.nih.gov/22018993/
43. Nicolson CH, Stirling RG, Borg BM, et al. The long term effect of inhaled hypertonic saline 6% in non-cystic fibrosis bronchiectasis. *Respir Med.* 2012;106(5):661-667. https://pubmed.ncbi.nlm.nih.gov/22349069/
