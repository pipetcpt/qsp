# Chronic gastritis (H. pylori gastritis) — QSP model references
# 만성 위염 QSP 모델 참고문헌

Rebuilt for the v2 validation on 2026-12-14. Every entry was generated from its PubMed record (E-utilities) and verified with `python3 scripts/validate_refs.py`. Entries marked **Calibration** were used to fit or solve a parameter; entries marked **Test anchor** were held out and compared in `cgast_validate.R` (see `cgast_validation_output.txt`).

v2 검증(2026-12-14)에서 PubMed 기록으로부터 전부 재작성했습니다. **Calibration**은 파라미터 적합에, **Test anchor**는 적합에 쓰지 않은 검증 비교에 사용했습니다.

## 1. Disease concept, epidemiology and burden · 질환 개념·역학

1. **Correa P.** *Human gastric carcinogenesis: a multistep and multifactorial process--First American Cancer Society Award Lecture on Cancer Epidemiology and Prevention.* Cancer Res. 1992;52(24):6735-40.
   PMID: [1458460](https://pubmed.ncbi.nlm.nih.gov/1458460/)
   > Correa cascade: chronic gastritis → atrophy → intestinal metaplasia → dysplasia → cancer; overall model structure.

2. **Correa P, Piazuelo MB.** *The gastric precancerous cascade.* J Dig Dis. 2012;13(1):2-9.
   PMID: [22188910](https://pubmed.ncbi.nlm.nih.gov/22188910/)
   > Update of the precancerous cascade; atrophy and IM as the slow states `ATR` and `IM`.

3. **Sugano K, Tack J, Kuipers EJ, et al.** *Kyoto global consensus report on Helicobacter pylori gastritis.* Gut. 2015;64(9):1353-67.
   PMID: [26187502](https://pubmed.ncbi.nlm.nih.gov/26187502/)
   > Kyoto consensus: H. pylori gastritis is an infectious disease; eradication is indicated for all infected.

4. **Malfertheiner P, Camargo MC, El-Omar E, et al.** *Helicobacter pylori infection.* Nat Rev Dis Primers. 2023;9(1):19.
   PMID: [37081005](https://pubmed.ncbi.nlm.nih.gov/37081005/)
   > Primer on H. pylori infection: epidemiology, pathogenesis, diagnosis and treatment.

5. **Hooi JKY, Lai WY, Ng WK, et al.** *Global Prevalence of Helicobacter pylori Infection: Systematic Review and Meta-Analysis.* Gastroenterology. 2017;153(2):420-429.
   PMID: [28456631](https://pubmed.ncbi.nlm.nih.gov/28456631/)
   > Global prevalence of H. pylori (~44 %); population scope.

6. **Plummer M, Franceschi S, Vignat J, et al.** *Global burden of gastric cancer attributable to Helicobacter pylori.* Int J Cancer. 2015;136(2):487-90.
   PMID: [24889903](https://pubmed.ncbi.nlm.nih.gov/24889903/)
   > Fraction of non-cardia gastric cancer attributable to H. pylori.

7. **de Martel C, Ferlay J, Franceschi S, et al.** *Global burden of cancers attributable to infections in 2008: a review and synthetic analysis.* Lancet Oncol. 2012;13(6):607-15.
   PMID: [22575588](https://pubmed.ncbi.nlm.nih.gov/22575588/)
   > Infection-attributable cancer burden.

8. **Shiotani A, Cen P, Graham DY.** *Eradication of gastric cancer is now both possible and practical.* Semin Cancer Biol. 2013;23(6 Pt B):492-501.
   PMID: [23876852](https://pubmed.ncbi.nlm.nih.gov/23876852/)
   > Rationale for population-level eradication to prevent gastric cancer.

## 2. H. pylori colonisation and virulence · 집락화·독력인자

9. **Blaser MJ, Berg DE.** *Helicobacter pylori genetic diversity and risk of human disease.* J Clin Invest. 2001;107(7):767-73.
   PMID: [11285290](https://pubmed.ncbi.nlm.nih.gov/11285290/)
   > Strain diversity (cagA, vacA) and disease risk; motivates the individual atrophy-propensity multiplier `ETAA`.

10. **Covacci A, Telford JL, Del Giudice G, et al.** *Helicobacter pylori virulence and genetic geography.* Science. 1999;284(5418):1328-33.
   PMID: [10334982](https://pubmed.ncbi.nlm.nih.gov/10334982/)
   > cag pathogenicity island and geographic variation of virulence.

11. **Atherton JC, Blaser MJ.** *Coadaptation of Helicobacter pylori and humans: ancient history, modern implications.* J Clin Invest. 2009;119(9):2475-87.
   PMID: [19729845](https://pubmed.ncbi.nlm.nih.gov/19729845/)
   > Host–bacterium co-adaptation; lifelong persistence of untreated infection (no spontaneous clearance in the model).

12. **Blaser MJ, Atherton JC.** *Helicobacter pylori persistence: biology and disease.* J Clin Invest. 2004;113(3):321-33.
   PMID: [14755326](https://pubmed.ncbi.nlm.nih.gov/14755326/)
   > Persistence biology; equilibrium colonisation density (`LH` fixed point).

13. **Odenbreit S, Püls J, Sedlmaier B, et al.** *Translocation of Helicobacter pylori CagA into gastric epithelial cells by type IV secretion.* Science. 2000;287(5457):1497-500.
   PMID: [10688800](https://pubmed.ncbi.nlm.nih.gov/10688800/)
   > CagA translocation by the type IV secretion system (map).

14. **Higashi H, Tsutsumi R, Muto S, et al.** *SHP-2 tyrosine phosphatase as an intracellular target of Helicobacter pylori CagA protein.* Science. 2002;295(5555):683-6.
   PMID: [11743164](https://pubmed.ncbi.nlm.nih.gov/11743164/)
   > CagA–SHP-2 signalling (map).

15. **Cover TL, Blaser MJ.** *Purification and characterization of the vacuolating toxin from Helicobacter pylori.* J Biol Chem. 1992;267(15):10570-5.
   PMID: [1587837](https://pubmed.ncbi.nlm.nih.gov/1587837/)
   > VacA purification and activity (map).

16. **Yamaoka Y, Kwon DH, Graham DY.** *A M(r) 34,000 proinflammatory outer membrane protein (oipA) of Helicobacter pylori.* Proc Natl Acad Sci U S A. 2000;97(13):7533-8.
   PMID: [10852959](https://pubmed.ncbi.nlm.nih.gov/10852959/)
   > OipA proinflammatory outer membrane protein (map).

17. **Mahdavi J, Sondén B, Hurtig M, et al.** *Helicobacter pylori SabA adhesin in persistent infection and chronic inflammation.* Science. 2002;297(5581):573-8.
   PMID: [12142529](https://pubmed.ncbi.nlm.nih.gov/12142529/)
   > SabA adhesin in persistent infection and chronic inflammation (map).

18. **Ilver D, Arnqvist A, Ogren J, et al.** *Helicobacter pylori adhesin binding fucosylated histo-blood group antigens revealed by retagging.* Science. 1998;279(5349):373-7.
   PMID: [9430586](https://pubmed.ncbi.nlm.nih.gov/9430586/)
   > BabA adhesin binding Lewis b (map).

## 3. Mucosal inflammation and immunity · 점막 염증·면역

19. **Peek RM Jr, Blaser MJ.** *Helicobacter pylori and gastrointestinal tract adenocarcinomas.* Nat Rev Cancer. 2002;2(1):28-37.
   PMID: [11902583](https://pubmed.ncbi.nlm.nih.gov/11902583/)
   > H. pylori-driven inflammation and carcinogenesis; neutrophilic vs mononuclear inflammation (`ACT`, `CHR`).

20. **Rieder G, Hatz RA, Moran AP, et al.** *Role of adherence in interleukin-8 induction in Helicobacter pylori-associated gastritis.* Infect Immun. 1997;65(9):3622-30.
   PMID: [9284128](https://pubmed.ncbi.nlm.nih.gov/9284128/)
   > Adherence-dependent IL-8 induction in gastritis (map: NF-κB → IL-8 → neutrophils).

21. **Ding SZ, Minohara Y, Fan XJ, et al.** *Helicobacter pylori infection induces oxidative stress and programmed cell death in human gastric epithelial cells.* Infect Immun. 2007;75(8):4030-9.
   PMID: [17562777](https://pubmed.ncbi.nlm.nih.gov/17562777/)
   > Oxidative stress and epithelial cell death in infection (map: ROS).

22. **Shi Y, Liu XF, Zhuang Y, et al.** *Helicobacter pylori-induced Th17 responses modulate Th1 cell responses, benefit bacterial growth, and contribute to pathology in mice.* J Immunol. 2010;184(9):5121-9.
   PMID: [20351183](https://pubmed.ncbi.nlm.nih.gov/20351183/)
   > Th17 responses modulate Th1 responses in H. pylori gastritis (map).

23. **Kandulski A, Malfertheiner P, Wex T.** *Role of regulatory T-cells in H. pylori-induced gastritis and gastric cancer.* Anticancer Res. 2010;30(4):1093-103.
   PMID: [20530414](https://pubmed.ncbi.nlm.nih.gov/20530414/)
   > Regulatory T cells in H. pylori gastritis (map).

24. **Rad R, Brenner L, Bauer S, et al.** *CD25+/Foxp3+ T cells regulate gastric inflammation and Helicobacter pylori colonization in vivo.* Gastroenterology. 2006;131(2):525-37.
   PMID: [16890606](https://pubmed.ncbi.nlm.nih.gov/16890606/)
   > CD25+/Foxp3+ T cells regulate gastric inflammation and colonisation (map).

25. **El-Omar EM, Carrington M, Chow WH, et al.** *Interleukin-1 polymorphisms associated with increased risk of gastric cancer.* Nature. 2000;404(6776):398-402.
   PMID: [10746728](https://pubmed.ncbi.nlm.nih.gov/10746728/)
   > IL-1B polymorphisms, hypochlorhydria and gastric-cancer risk; inflammation-mediated acid inhibition (`IINF`) and host heterogeneity.

## 4. Gastric physiology, pepsinogens and gastrin · 위 생리·펩시노겐·가스트린

26. **Ohkusa T, Miwa H, Nomura T, et al.** *Improvement in serum pepsinogens and gastrin in long-term monitoring after eradication of Helicobacter pylori: comparison with H. pylori-negative patients.* Aliment Pharmacol Ther. 2004;20 Suppl 1:25-32.
   PMID: [15298602](https://pubmed.ncbi.nlm.nih.gov/15298602/)
   > **Calibration.** Hp-negative PG I 52.6, PG II 9.2 ng/mL, ratio 6.0, gastrin 53.5 pg/mL (baseline `P10`, `P20`, `G0`); Hp-positive 81.3, 25.9, 3.4, 131.9 (solved `PI1`, `PI2`, `GI`). Test: PG I/II fall to Hp-negative levels by 1-3 mo; ratio and gastrin normalise by 12-15 mo; atrophy regresses by 12-15 mo (sets `KR`).

27. **Osumi H, Fujisaki J, Suganuma T, et al.** *A significant increase in the pepsinogen I/II ratio is a reliable biomarker for successful Helicobacter pylori eradication.* PLoS One. 2017;12(8):e0183980.
   PMID: [28854276](https://pubmed.ncbi.nlm.nih.gov/28854276/)
   > **Test anchor.** PG I/II ratio rises 108 % after successful eradication vs 6.8 % after failure.

28. **Park SM, Yoo BC, Lee HR, et al.** *Antral Helicobacter pylori infection, hypergastrinemia and peptic ulcers: effect of eradicating the organism.* Korean J Intern Med. 1993;8(1):19-24.
   PMID: [8268142](https://pubmed.ncbi.nlm.nih.gov/8268142/)
   > **Test anchor.** Serum gastrin 112.7 → 66.0 pg/mL after eradication (−41 %); Hp-negative 63.

29. **Miki K.** *Gastric cancer screening by combined assay for serum anti-Helicobacter pylori IgG antibody and serum pepsinogen levels - "ABC method".* Proc Jpn Acad Ser B Phys Biol Sci. 2011;87(7):405-14.
   PMID: [21785258](https://pubmed.ncbi.nlm.nih.gov/21785258/)
   > PG-test criterion for atrophy (PG I ≤ 70 ng/mL and PG I/II ≤ 3) used for `PGPOS` and the ABC classification.

30. **Rugge M, Genta RM.** *Staging and grading of chronic gastritis.* Hum Pathol. 2005;36(3):228-33.
   PMID: [15791566](https://pubmed.ncbi.nlm.nih.gov/15791566/)
   > OLGA staging of chronic gastritis; lesion-extent readout.

31. **Rugge M, de Boni M, Pennelli G, et al.** *Gastritis OLGA-staging and gastric cancer risk: a twelve-year clinico-pathological follow-up study.* Aliment Pharmacol Ther. 2010;31(10):1104-11.
   PMID: [20180784](https://pubmed.ncbi.nlm.nih.gov/20180784/)
   > OLGA stage and gastric-cancer risk over 12 years (qualitative: risk rises with stage).

## 5. Acid suppression: PPIs, CYP2C19 and vonoprazan · 위산 억제

32. **Kagami T, Sahara S, Ichikawa H, et al.** *Potent acid inhibition by vonoprazan in comparison with esomeprazole, with reference to CYP2C19 genotype.* Aliment Pharmacol Ther. 2016;43(10):1048-59.
   PMID: [26991399](https://pubmed.ncbi.nlm.nih.gov/26991399/)
   > **Calibration.** Day-7 pH ≥ 4 holding time: vonoprazan 20 mg bid 100 %, qd 95 %; esomeprazole 20 mg bid 91 %, qd 68 % (fits `KINACT`, `VIC50`, `S50`, `NH`).

33. **Jenkins H, Sakurai Y, Nishimura A, et al.** *Randomised clinical trial: safety, tolerability, pharmacokinetics and pharmacodynamics of repeated doses of TAK-438 (vonoprazan), a novel potassium-competitive acid blocker, in healthy male subjects.* Aliment Pharmacol Ther. 2015;41(7):636-48.
   PMID: [25707624](https://pubmed.ncbi.nlm.nih.gov/25707624/)
   > Vonoprazan repeated-dose PK (t½ up to 9 h, tmax ≤ 2 h); test anchor: 40 mg qd pH > 4 HTR 93.2 % (UK) / 100 % (Japan).

34. **Sakurai Y, Nishimura A, Kennedy G, et al.** *Safety, Tolerability, Pharmacokinetics, and Pharmacodynamics of Single Rising TAK-438 (Vonoprazan) Doses in Healthy Male Japanese/non-Japanese Subjects.* Clin Transl Gastroenterol. 2015;6(6):e94.
   PMID: [26111126](https://pubmed.ncbi.nlm.nih.gov/26111126/)
   > Vonoprazan single rising-dose PK/PD (V/F, CL/F).

35. **Kirchheiner J, Glatt S, Fuhr U, et al.** *Relative potency of proton-pump inhibitors-comparison of effects on intragastric pH.* Eur J Clin Pharmacol. 2009;65(1):19-31.
   PMID: [18925391](https://pubmed.ncbi.nlm.nih.gov/18925391/)
   > Relative potency of PPIs on intragastric pH (omeprazole-equivalent doses, `PPI_POTENCY`).

36. **Andersson T.** *Pharmacokinetics, metabolism and interactions of acid pump inhibitors. Focus on omeprazole, lansoprazole and pantoprazole.* Clin Pharmacokinet. 1996;31(1):9-28.
   PMID: [8827397](https://pubmed.ncbi.nlm.nih.gov/8827397/)
   > PPI pharmacokinetics (short t½, CYP2C19/CYP3A4 metabolism) for the PPI PK block.

37. **Furuta T, Sugimoto M, Shirai N, et al.** *CYP2C19 pharmacogenomics associated with therapy of Helicobacter pylori infection and gastro-esophageal reflux diseases with a proton pump inhibitor.* Pharmacogenomics. 2007;8(9):1199-210.
   PMID: [17924835](https://pubmed.ncbi.nlm.nih.gov/17924835/)
   > CYP2C19 genotype and PPI exposure / H. pylori therapy (genotype CL multipliers, regional genotype frequencies).

## 6. Antibiotic pharmacokinetics · 항생제 약동학

38. **Fraschini F, Scaglione F, Demartini G.** *Clarithromycin clinical pharmacokinetics.* Clin Pharmacokinet. 1993;25(3):189-204.
   PMID: [8222460](https://pubmed.ncbi.nlm.nih.gov/8222460/)
   > Clarithromycin PK: Css 1.5-2.5 mg/L on 500 mg bid, t½ ~5-7 h; high gastric-tissue concentrations.

39. **Mattila J, Männistö PT, Mäntylä R, et al.** *Comparative pharmacokinetics of metronidazole and tinidazole as influenced by administration route.* Antimicrob Agents Chemother. 1983;23(5):721-5.
   PMID: [6870221](https://pubmed.ncbi.nlm.nih.gov/6870221/)
   > Metronidazole oral PK (complete absorption, t½ ~8 h).

## 7. Eradication therapy trials (calibration and test) · 제균요법 임상시험

40. **Furuta T, Shirai N, Takashima M, et al.** *Effects of genotypic differences in CYP2C19 status on cure rates for Helicobacter pylori infection by dual therapy with rabeprazole plus amoxicillin.* Pharmacogenetics. 2001;11(4):341-8.
   PMID: [11434512](https://pubmed.ncbi.nlm.nih.gov/11434512/)
   > **Calibration.** Rabeprazole 10 mg bid + amoxicillin 500 mg tid × 2 wk: cure 60.6 % homEM, 91.7 % hetEM, 93.8 % PM.

41. **Furuta T, Ohashi K, Kamata T, et al.** *Effect of genetic differences in omeprazole metabolism on cure rates for Helicobacter pylori infection and peptic ulcer.* Ann Intern Med. 1998;129(12):1027-30.
   PMID: [9867757](https://pubmed.ncbi.nlm.nih.gov/9867757/)
   > Omeprazole–amoxicillin dual therapy by CYP2C19: 28.6 / 60 / 100 % (qualitative genotype gradient; doses not in abstract).

42. **Chey WD, Mégraud F, Laine L, et al.** *Vonoprazan Triple and Dual Therapy for Helicobacter pylori Infection in the United States and Europe: Randomized Clinical Trial.* Gastroenterology. 2022;163(3):608-619.
   PMID: [35679950](https://pubmed.ncbi.nlm.nih.gov/35679950/)
   > **Calibration + test.** PHALCON-HP (US/EU, 14 d): non-resistant strains VPZ triple 84.7 %, VPZ dual 78.5 %, LPZ triple 78.8 %; CLR-resistant 65.8 / 69.6 / 31.9 %; all patients 80.8 / 77.2 / 68.5 %.

43. **Murakami K, Sakurai Y, Shiino M, et al.** *Vonoprazan, a novel potassium-competitive acid blocker, as a component of first-line and second-line triple therapy for Helicobacter pylori eradication: a phase III, randomised, double-blind study.* Gut. 2016;65(9):1439-46.
   PMID: [26935876](https://pubmed.ncbi.nlm.nih.gov/26935876/)
   > **Test anchor.** VPZ 20 mg vs LPZ 30 mg bid + AMX 750 mg + CLR 200/400 mg bid × 7 d (Japan): 92.6 % vs 75.9 %.

44. **Zhang W, Chen Q, Liang X, et al.** *Bismuth, lansoprazole, amoxicillin and metronidazole or clarithromycin as first-line Helicobacter pylori therapy.* Gut. 2015;64(11):1715-20.
   PMID: [26338726](https://pubmed.ncbi.nlm.nih.gov/26338726/)
   > **Calibration + test.** 14-d bismuth + lansoprazole + amoxicillin + CLR or MTZ (China): CLR arm susceptible 98.6 %, resistant 76.9 %; MTZ arm 96.9 % PP despite 45.5 % MTZ resistance.

45. **Malfertheiner P, Bazzoli F, Delchier JC, et al.** *Helicobacter pylori eradication with a capsule containing bismuth subcitrate potassium, metronidazole, and tetracycline given with omeprazole versus clarithromycin-based triple therapy: a randomised, open-label, non-inferiority, phase 3 trial.* Lancet. 2011;377(9769):905-13.
   PMID: [21345487](https://pubmed.ncbi.nlm.nih.gov/21345487/)
   > **Calibration + test.** Bismuth/MTZ/TET + omeprazole 10 d vs OAC 7 d (Europe): ITT 80 % vs 55 %.

46. **Yuan Y, Ford AC, Khan KJ, et al.** *Optimum duration of regimens for Helicobacter pylori eradication.* Cochrane Database Syst Rev. 2013;2013(12):CD008337.
   PMID: [24338763](https://pubmed.ncbi.nlm.nih.gov/24338763/)
   > **Test anchor.** PPI triple 14 vs 7 d: 81.9 % vs 72.9 % (RR of persistence 0.66).

47. **Fischbach L, Evans EL.** *Meta-analysis: the effect of antibiotic resistance status on the efficacy of triple and quadruple first-line therapies for Helicobacter pylori.* Aliment Pharmacol Ther. 2007;26(3):343-57.
   PMID: [17635369](https://pubmed.ncbi.nlm.nih.gov/17635369/)
   > **Test anchor.** MTZ resistance lowers bismuth quadruple efficacy by ~14 % when an acid inhibitor is added.

48. **Savoldi A, Carrara E, Graham DY, et al.** *Prevalence of Antibiotic Resistance in Helicobacter pylori: A Systematic Review and Meta-analysis in World Health Organization Regions.* Gastroenterology. 2018;155(5):1372-1382.e17.
   PMID: [29990487](https://pubmed.ncbi.nlm.nih.gov/29990487/)
   > Resistance prevalence by WHO region (CLR ≥ 15 % in most regions; Americas 10 %); test anchor: CLR resistance OR 6.97 for failure.

49. **Megraud F, Coenen S, Versporten A, et al.** *Helicobacter pylori resistance to antibiotics in Europe and its relationship to antibiotic consumption.* Gut. 2013;62(1):34-42.
   PMID: [22580412](https://pubmed.ncbi.nlm.nih.gov/22580412/)
   > European primary resistance (CLR ~18 %, MTZ ~35 %) used for Western populations.

50. **Graham DY, Fischbach L.** *Helicobacter pylori treatment in the era of increasing antibiotic resistance.* Gut. 2010;59(8):1143-53.
   PMID: [20525969](https://pubmed.ncbi.nlm.nih.gov/20525969/)
   > Resistance-driven decline of triple-therapy efficacy; report-card grading of regimens.

51. **Graham DY, Lee YC, Wu MS.** *Rational Helicobacter pylori therapy: evidence-based medicine rather than medicine-based evidence.* Clin Gastroenterol Hepatol. 2014;12(2):177-86.e3; Discussion e12-3.
   PMID: [23751282](https://pubmed.ncbi.nlm.nih.gov/23751282/)
   > Rational therapy: regimens should achieve ≥ 90 % cure; susceptibility-based choice.

52. **Malfertheiner P, Megraud F, Rokkas T, et al.** *Management of Helicobacter pylori infection: the Maastricht VI/Florence consensus report.* Gut. 2022;71(9):1724-1762.
   PMID: [35944925](https://pubmed.ncbi.nlm.nih.gov/35944925/)
   > Maastricht VI/Florence consensus: bismuth quadruple first line where CLR resistance > 15 %; vonoprazan regimens.

53. **Gisbert JP, Calvet X.** *Review article: the effectiveness of standard triple therapy for Helicobacter pylori has not changed over the last decade, but it is not good enough.* Aliment Pharmacol Ther. 2011;34(11-12):1255-68.
   PMID: [22017749](https://pubmed.ncbi.nlm.nih.gov/22017749/)
   > Standard triple therapy efficacy below 80 % in many regions.

54. **Hsu PI, Wu DC, Chen A, et al.** *Quadruple rescue therapy for Helicobacter pylori infection after two treatment failures.* Eur J Clin Invest. 2008;38(6):404-9.
   PMID: [18435764](https://pubmed.ncbi.nlm.nih.gov/18435764/)
   > Quadruple rescue therapy after two failures (Shiny: second-line context).

## 8. Natural history: atrophy, metaplasia and cancer risk · 자연경과

55. **Kuipers EJ, Uyterlinde AM, Peña AS, et al.** *Long-term sequelae of Helicobacter pylori gastritis.* Lancet. 1995;345(8964):1525-8.
   PMID: [7791437](https://pubmed.ncbi.nlm.nih.gov/7791437/)
   > **Calibration.** Atrophy/IM developed in 28 % of infected vs 4 % of uninfected over 11.5 y; regression in 7 % (fits `KA`).

56. **Uemura N, Okamoto S, Yamamoto S, et al.** *Helicobacter pylori infection and the development of gastric cancer.* N Engl J Med. 2001;345(11):784-9.
   PMID: [11556297](https://pubmed.ncbi.nlm.nih.gov/11556297/)
   > **Calibration.** Gastric cancer in 2.9 % of 1246 infected vs 0 of 280 uninfected over 7.8 y (fits `HC`); severe atrophy and IM raise risk.

57. **Ohata H, Kitauchi S, Yoshimura N, et al.** *Progression of chronic atrophic gastritis associated with Helicobacter pylori infection increases risk of gastric cancer.* Int J Cancer. 2004;109(1):138-43.
   PMID: [14735480](https://pubmed.ncbi.nlm.nih.gov/14735480/)
   > **Calibration + test.** PG/serology strata: HR 7.13 (Hp+/CAG−), 14.85 (Hp+/CAG+), 61.85 (Hp−/CAG+ with extensive IM) vs Hp−/CAG− (fits `WINF` to the C/B ratio).

58. **Leung WK, Lin SR, Ching JY, et al.** *Factors predicting progression of gastric intestinal metaplasia: results of a randomised trial on Helicobacter pylori eradication.* Gut. 2004;53(9):1244-9.
   PMID: [15306578](https://pubmed.ncbi.nlm.nih.gov/15306578/)
   > Factors predicting IM progression (IM extent, H. pylori persistence).

59. **Väänänen H, Vauhkonen M, Helske T, et al.** *Non-endoscopic diagnosis of atrophic gastritis with a blood test. Correlation between gastric histology and serum levels of gastrin-17 and pepsinogen I: a multicentre study.* Eur J Gastroenterol Hepatol. 2003;15(8):885-91.
   PMID: [12867799](https://pubmed.ncbi.nlm.nih.gov/12867799/)
   > Serological (PG/gastrin-17) diagnosis of atrophic gastritis.

60. **Terasawa T, Nishida H, Kato K, et al.** *Prediction of gastric cancer development by serum pepsinogen test and Helicobacter pylori seropositivity in Eastern Asians: a systematic review and meta-analysis.* PLoS One. 2014;9(10):e109783.
   PMID: [25314140](https://pubmed.ncbi.nlm.nih.gov/25314140/)
   > Meta-analysis: serum pepsinogen and H. pylori antibody predict gastric cancer (ABC stratification).

## 9. Eradication and cancer prevention / histological regression · 제균과 암 예방

61. **Ford AC, Forman D, Hunt RH, et al.** *Helicobacter pylori eradication therapy to prevent gastric cancer in healthy asymptomatic infected individuals: systematic review and meta-analysis of randomised controlled trials.* BMJ. 2014;348:g3174.
   PMID: [24846275](https://pubmed.ncbi.nlm.nih.gov/24846275/)
   > **Test anchor.** Meta-analysis of RCTs in healthy infected: RR of gastric cancer 0.66 (0.46-0.95).

62. **Li WQ, Zhang JY, Ma JL, et al.** *Effects of Helicobacter pylori treatment and vitamin and garlic supplementation on gastric cancer incidence and mortality: follow-up of a randomized intervention trial.* BMJ. 2019;366:l5016.
   PMID: [31511230](https://pubmed.ncbi.nlm.nih.gov/31511230/)
   > **Test anchor.** Shandong Intervention Trial, 22 y: OR 0.48 for incidence.

63. **Choi IJ, Kim CG, Lee JY, et al.** *Family History of Gastric Cancer and Helicobacter pylori Treatment.* N Engl J Med. 2020;382(5):427-436.
   PMID: [31995688](https://pubmed.ncbi.nlm.nih.gov/31995688/)
   > **Test anchor.** First-degree relatives (7-d LPZ triple): gastric cancer 1.2 % vs 2.7 %, HR 0.45 over 9.2 y; 0.8 % if eradicated vs 2.9 % if persistent.

64. **Choi IJ, Kook MC, Kim YI, et al.** *Helicobacter pylori Therapy for the Prevention of Metachronous Gastric Cancer.* N Engl J Med. 2018;378(12):1085-1095.
   PMID: [29562147](https://pubmed.ncbi.nlm.nih.gov/29562147/)
   > **Test anchor.** Post-endoscopic resection: metachronous cancer 7.2 % vs 13.4 % (HR 0.50) over 5.9 y; corpus atrophy improved in 48.4 % vs 15.0 %.

65. **Wong BC, Lam SK, Wong WM, et al.** *Helicobacter pylori eradication to prevent gastric cancer in a high-risk region of China: a randomized controlled trial.* JAMA. 2004;291(2):187-94.
   PMID: [14722144](https://pubmed.ncbi.nlm.nih.gov/14722144/)
   > **Test anchor.** Fujian RCT, 7.5 y: no overall reduction (7 vs 11); without precancerous lesions 0 vs 6.

66. **Ma JL, Zhang L, Brown LM, et al.** *Fifteen-year effects of Helicobacter pylori, garlic, and vitamin treatments on gastric cancer incidence and mortality.* J Natl Cancer Inst. 2012;104(6):488-92.
   PMID: [22271764](https://pubmed.ncbi.nlm.nih.gov/22271764/)
   > Shandong 15-y follow-up: eradication reduced gastric-cancer incidence.

67. **Rokkas T, Pistiolas D, Sechopoulos P, et al.** *The long-term impact of Helicobacter pylori eradication on gastric histology: a systematic review and meta-analysis.* Helicobacter. 2007;12 Suppl 2:32-8.
   PMID: [17991174](https://pubmed.ncbi.nlm.nih.gov/17991174/)
   > **Test anchor.** Eradication improves atrophy (corpus OR 0.21) but not IM (OR 0.89); `KMR` = 0.

68. **Choi J, Kim SG, Yoon H, et al.** *Eradication of Helicobacter pylori after endoscopic resection of gastric tumors does not reduce incidence of metachronous gastric carcinoma.* Clin Gastroenterol Hepatol. 2014;12(5):793-800.e1.
   PMID: [24100112](https://pubmed.ncbi.nlm.nih.gov/24100112/)
   > Eradication after endoscopic resection of gastric neoplasia (context for the high-risk scenario).

## 10. Mathematical models of H. pylori infection · 수학 모델

69. **Kirschner DE, Blaser MJ.** *The dynamics of Helicobacter pylori infection of the human stomach.* J Theor Biol. 1995;176(2):281-90.
   PMID: [7475116](https://pubmed.ncbi.nlm.nih.gov/7475116/)
   > Within-host dynamics of H. pylori colonisation; logistic growth to a carrying capacity.

70. **Blaser MJ, Kirschner D.** *Dynamics of Helicobacter pylori colonization in relation to the host response.* Proc Natl Acad Sci U S A. 1999;96(15):8359-64.
   PMID: [10411880](https://pubmed.ncbi.nlm.nih.gov/10411880/)
   > Colonisation dynamics in relation to host responses (equilibrium density, persistence).

71. **Goutelle S, Maurin M, Rougier F, et al.** *The Hill equation: a review of its capabilities in pharmacological modelling.* Fundam Clin Pharmacol. 2008;22(6):633-48.
   PMID: [19049668](https://pubmed.ncbi.nlm.nih.gov/19049668/)
   > Hill-equation pharmacodynamics (antibiotic Emax / Hill terms).
