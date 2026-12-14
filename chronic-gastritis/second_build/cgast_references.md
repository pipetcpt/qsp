# Chronic gastritis (H. pylori) — QSP model references
# 만성 위염 (헬리코박터 파일로리) QSP 모델 참고문헌

Rebuilt for the v2 validation on 2026-12-14. Every entry was generated from its PubMed record (E-utilities) and verified with `python3 scripts/validate_refs.py`. Entries marked **Calibration** were used to fit a parameter in `cgast_calibrate.R`; entries marked **Test anchor** were held out and compared in `cgast_validate.R` (see `cgast_validation_output.txt`).

v2 검증(2026-12-14)에서 PubMed 기록으로부터 전부 재작성했습니다. **Calibration**은 파라미터 적합에, **Test anchor**는 적합에 쓰지 않은 검증 비교에 사용했습니다.

## 1. Epidemiology, disease classification and natural history · 역학·분류·자연경과

1. **Correa P.** *Human gastric carcinogenesis: a multistep and multifactorial process--First American Cancer Society Award Lecture on Cancer Epidemiology and Prevention.* Cancer Res. 1992;52(24):6735-40.
   PMID: [1458460](https://pubmed.ncbi.nlm.nih.gov/1458460/)
   > Correa cascade (gastritis → atrophy → IM → dysplasia → cancer); structure of the ATR/IM block.

2. **Sugano K, Tack J, Kuipers EJ, et al.** *Kyoto global consensus report on Helicobacter pylori gastritis.* Gut. 2015;64(9):1353-67.
   PMID: [26187502](https://pubmed.ncbi.nlm.nih.gov/26187502/)
   > Kyoto consensus: H. pylori gastritis as an infectious disease; eradication as first-line therapy.

3. **Hooi JKY, Lai WY, Ng WK, et al.** *Global Prevalence of Helicobacter pylori Infection: Systematic Review and Meta-Analysis.* Gastroenterology. 2017;153(2):420-429.
   PMID: [28456631](https://pubmed.ncbi.nlm.nih.gov/28456631/)
   > Global prevalence of infection (~4.4 billion); population scope.

4. **Plummer M, Franceschi S, Vignat J, et al.** *Global burden of gastric cancer attributable to Helicobacter pylori.* Int J Cancer. 2015;136(2):487-90.
   PMID: [24889903](https://pubmed.ncbi.nlm.nih.gov/24889903/)
   > Fraction of non-cardia gastric cancer attributable to H. pylori.

5. **de Martel C, Ferlay J, Franceschi S, et al.** *Global burden of cancers attributable to infections in 2008: a review and synthetic analysis.* Lancet Oncol. 2012;13(6):607-15.
   PMID: [22575588](https://pubmed.ncbi.nlm.nih.gov/22575588/)
   > Infection-attributable cancer burden.

6. **Kusters JG, van Vliet AH, Kuipers EJ.** *Pathogenesis of Helicobacter pylori infection.* Clin Microbiol Rev. 2006;19(3):449-90.
   PMID: [16847081](https://pubmed.ncbi.nlm.nih.gov/16847081/)
   > Pathogenesis review: colonisation density, lifelong infection, outcomes.

7. **Kuipers EJ, Uyterlinde AM, Peña AS, et al.** *Long-term sequelae of Helicobacter pylori gastritis.* Lancet. 1995;345(8964):1525-8.
   PMID: [7791437](https://pubmed.ncbi.nlm.nih.gov/7791437/)
   > **Calibration** — Kuipers 1995: atrophic gastritis/IM developed in 28 % of infected vs 4 % of uninfected over 11.5 y; regression in 7 %. 28 % fits KATR; 4 % and 7 % are tested.

8. **Uemura N, Okamoto S, Yamamoto S, et al.** *Helicobacter pylori infection and the development of gastric cancer.* N Engl J Med. 2001;345(11):784-9.
   PMID: [11556297](https://pubmed.ncbi.nlm.nih.gov/11556297/)
   > **Test anchor** — Uemura 2001: gastric cancer in 2.9 % of 1246 infected (none of 280 uninfected) over 7.8 y.

9. **de Vries AC, van Grieken NC, Looman CW, et al.** *Gastric cancer risk in patients with premalignant gastric lesions: a nationwide cohort study in the Netherlands.* Gastroenterology. 2008;134(4):945-52.
   PMID: [18395075](https://pubmed.ncbi.nlm.nih.gov/18395075/)
   > **Calibration** — de Vries 2008: annual gastric cancer incidence 0.10 % (atrophic gastritis) and 0.25 % (IM); fits HGC and RIM.

10. **Rugge M, Genta RM.** *Staging and grading of chronic gastritis.* Hum Pathol. 2005;36(3):228-33.
   PMID: [15791566](https://pubmed.ncbi.nlm.nih.gov/15791566/)
   > OLGA staging; model readout OLGA = 3 × ATR.

11. **Rugge M, de Boni M, Pennelli G, et al.** *Gastritis OLGA-staging and gastric cancer risk: a twelve-year clinico-pathological follow-up study.* Aliment Pharmacol Ther. 2010;31(10):1104-11.
   PMID: [20180784](https://pubmed.ncbi.nlm.nih.gov/20180784/)
   > OLGA stage and 12-year cancer risk; qualitative ordering of hazard by stage.

12. **Correa P, Piazuelo MB.** *The gastric precancerous cascade.* J Dig Dis. 2012;13(1):2-9.
   PMID: [22188910](https://pubmed.ncbi.nlm.nih.gov/22188910/)
   > Precancerous cascade review; IM as the point of no return (Q0IM).

## 2. H. pylori colonisation, virulence and host genetics · 균 집락·독성인자·숙주 유전

13. **Blaser MJ, Berg DE.** *Helicobacter pylori genetic diversity and risk of human disease.* J Clin Invest. 2001;107(7):767-73.
   PMID: [11285290](https://pubmed.ncbi.nlm.nih.gov/11285290/)
   > Strain diversity and disease risk; cagA covariate.

14. **Covacci A, Telford JL, Del Giudice G, et al.** *Helicobacter pylori virulence and genetic geography.* Science. 1999;284(5418):1328-33.
   PMID: [10334982](https://pubmed.ncbi.nlm.nih.gov/10334982/)
   > cagPAI virulence and genetic geography (cagA+ ~60 % West, >90 % East Asia).

15. **Atherton JC, Blaser MJ.** *Coadaptation of Helicobacter pylori and humans: ancient history, modern implications.* J Clin Invest. 2009;119(9):2475-87.
   PMID: [19729845](https://pubmed.ncbi.nlm.nih.gov/19729845/)
   > Co-adaptation; lifelong persistence at carrying capacity (LMAXI).

16. **Blaser MJ, Atherton JC.** *Helicobacter pylori persistence: biology and disease.* J Clin Invest. 2004;113(3):321-33.
   PMID: [14755326](https://pubmed.ncbi.nlm.nih.gov/14755326/)
   > Persistence: equilibrium between bacterial load and host response.

17. **Odenbreit S, Püls J, Sedlmaier B, et al.** *Translocation of Helicobacter pylori CagA into gastric epithelial cells by type IV secretion.* Science. 2000;287(5457):1497-500.
   PMID: [10688800](https://pubmed.ncbi.nlm.nih.gov/10688800/)
   > CagA translocation via type IV secretion; inflammatory drive.

18. **Higashi H, Tsutsumi R, Muto S, et al.** *SHP-2 tyrosine phosphatase as an intracellular target of Helicobacter pylori CagA protein.* Science. 2002;295(5555):683-6.
   PMID: [11743164](https://pubmed.ncbi.nlm.nih.gov/11743164/)
   > CagA–SHP-2 signalling.

19. **Cover TL, Blaser MJ.** *Purification and characterization of the vacuolating toxin from Helicobacter pylori.* J Biol Chem. 1992;267(15):10570-5.
   PMID: [1587837](https://pubmed.ncbi.nlm.nih.gov/1587837/)
   > VacA purification (map only).

20. **Yamaoka Y, Kwon DH, Graham DY.** *A M(r) 34,000 proinflammatory outer membrane protein (oipA) of Helicobacter pylori.* Proc Natl Acad Sci U S A. 2000;97(13):7533-8.
   PMID: [10852959](https://pubmed.ncbi.nlm.nih.gov/10852959/)
   > OipA pro-inflammatory outer membrane protein (map only).

21. **Mahdavi J, Sondén B, Hurtig M, et al.** *Helicobacter pylori SabA adhesin in persistent infection and chronic inflammation.* Science. 2002;297(5581):573-8.
   PMID: [12142529](https://pubmed.ncbi.nlm.nih.gov/12142529/)
   > SabA adhesin in persistent infection (map only).

22. **Ilver D, Arnqvist A, Ogren J, et al.** *Helicobacter pylori adhesin binding fucosylated histo-blood group antigens revealed by retagging.* Science. 1998;279(5349):373-7.
   PMID: [9430586](https://pubmed.ncbi.nlm.nih.gov/9430586/)
   > BabA–Lewis b adhesion (map only).

23. **Peek RM Jr, Blaser MJ.** *Helicobacter pylori and gastrointestinal tract adenocarcinomas.* Nat Rev Cancer. 2002;2(1):28-37.
   PMID: [11902583](https://pubmed.ncbi.nlm.nih.gov/11902583/)
   > H. pylori and adenocarcinoma review.

24. **El-Omar EM, Carrington M, Chow WH, et al.** *Interleukin-1 polymorphisms associated with increased risk of gastric cancer.* Nature. 2000;404(6776):398-402.
   PMID: [10746728](https://pubmed.ncbi.nlm.nih.gov/10746728/)
   > IL-1B polymorphisms → hypochlorhydria, atrophy, cancer; IL1G covariate (30 % high producers).

25. **González CA, Sala N, Capellá G.** *Genetic susceptibility and gastric cancer risk.* Int J Cancer. 2002;100(3):249-60.
   PMID: [12115538](https://pubmed.ncbi.nlm.nih.gov/12115538/)
   > Genetic susceptibility to gastric cancer.

26. **Balmain A, Gray J, Ponder B.** *The genetics and genomics of cancer.* Nat Genet. 2003;33 Suppl:238-44.
   PMID: [12610533](https://pubmed.ncbi.nlm.nih.gov/12610533/)
   > Cancer genetics background (map only).

27. **Ding SZ, Minohara Y, Fan XJ, et al.** *Helicobacter pylori infection induces oxidative stress and programmed cell death in human gastric epithelial cells.* Infect Immun. 2007;75(8):4030-9.
   PMID: [17562777](https://pubmed.ncbi.nlm.nih.gov/17562777/)
   > Oxidative stress and epithelial cell death (map: ROS).

## 3. Mucosal immunology and inflammation · 점막 면역·염증

28. **Rieder G, Hatz RA, Moran AP, et al.** *Role of adherence in interleukin-8 induction in Helicobacter pylori-associated gastritis.* Infect Immun. 1997;65(9):3622-30.
   PMID: [9284128](https://pubmed.ncbi.nlm.nih.gov/9284128/)
   > Adherence-dependent IL-8 induction in gastritis; IL-8 → neutrophil activity chain.

29. **Bodger K, Crabtree JE.** *Helicobacter pylori and gastric inflammation.* Br Med Bull. 1998;54(1):139-50.
   PMID: [9604438](https://pubmed.ncbi.nlm.nih.gov/9604438/)
   > Gastric inflammation review: neutrophil activity vs chronic mononuclear infiltrate.

30. **Shi Y, Liu XF, Zhuang Y, et al.** *Helicobacter pylori-induced Th17 responses modulate Th1 cell responses, benefit bacterial growth, and contribute to pathology in mice.* J Immunol. 2010;184(9):5121-9.
   PMID: [20351183](https://pubmed.ncbi.nlm.nih.gov/20351183/)
   > Th17/Th1 responses in H. pylori infection (map; Th1 state).

31. **Rad R, Brenner L, Bauer S, et al.** *CD25+/Foxp3+ T cells regulate gastric inflammation and Helicobacter pylori colonization in vivo.* Gastroenterology. 2006;131(2):525-37.
   PMID: [16890606](https://pubmed.ncbi.nlm.nih.gov/16890606/)
   > Foxp3+ Treg regulate gastric inflammation and colonisation; TREG state.

32. **Kandulski A, Malfertheiner P, Wex T.** *Role of regulatory T-cells in H. pylori-induced gastritis and gastric cancer.* Anticancer Res. 2010;30(4):1093-103.
   PMID: [20530414](https://pubmed.ncbi.nlm.nih.gov/20530414/)
   > Treg in H. pylori gastritis and cancer.

33. **Gisbert JP, Boixeda D, Al-Mostafa A, et al.** *Basal and stimulated gastrin and pepsinogen levels after eradication of Helicobacter pylori: a 1-year follow-up study.* Eur J Gastroenterol Hepatol. 1999;11(2):189-200.
   PMID: [10102232](https://pubmed.ncbi.nlm.nih.gov/10102232/)
   > **Test anchor** — Gisbert 1999: gastrin and PG II fall within 1 month of eradication and then stay flat; PG I falls progressively over 6 months; histology improves at 1 month with further antral improvement at 6 months.

## 4. Acid secretion, gastrin and the proton pump · 위산·가스트린·양성자펌프

34. **el-Omar E, Penman I, Dorrian CA, et al.** *Eradicating Helicobacter pylori infection lowers gastrin mediated acid secretion by two thirds in patients with duodenal ulcer.* Gut. 1993;34(8):1060-5.
   PMID: [8174954](https://pubmed.ncbi.nlm.nih.gov/8174954/)
   > **Calibration** — el-Omar 1993: GRP-stimulated gastrin 129 (Hp+) vs 60 (Hp-) ng/L fits GI; acid 15.1 vs 5.5 mmol/h and normalisation 1 month after eradication are tested.

35. **el-Omar EM, Penman ID, Ardill JE, et al.** *Helicobacter pylori infection and abnormalities of acid secretion in patients with duodenal ulcer disease.* Gastroenterology. 1995;109(3):681-91.
   PMID: [7657096](https://pubmed.ncbi.nlm.nih.gov/7657096/)
   > Acid secretion abnormalities in H. pylori infection resolve after eradication.

36. **Sachs G, Shin JM, Vagin O, et al.** *The gastric H,K ATPase as a drug target: past, present, and future.* J Clin Gastroenterol. 2007;41 Suppl 2(Suppl 2):S226-42.
   PMID: [17575528](https://pubmed.ncbi.nlm.nih.gov/17575528/)
   > H+/K+-ATPase as drug target: irreversible PPI binding, pump synthesis.

37. **Shin JM, Sachs G.** *Restoration of acid secretion following treatment with proton pump inhibitors.* Gastroenterology. 2002;123(5):1588-97.
   PMID: [12404233](https://pubmed.ncbi.nlm.nih.gov/12404233/)
   > Restoration of acid secretion after PPI: pump turnover and reactivation (KTURN).

38. **Gedda K, Scott D, Besancon M, et al.** *Turnover of the gastric H+,K(+)-adenosine triphosphatase alpha subunit and its effect on inhibition of rat gastric acid secretion.* Gastroenterology. 1995;109(4):1134-41.
   PMID: [7557078](https://pubmed.ncbi.nlm.nih.gov/7557078/)
   > H+/K+-ATPase turnover (rat t½ ~54 h); basis for human t½ 36 h assumption.

39. **Andersson T.** *Pharmacokinetics, metabolism and interactions of acid pump inhibitors. Focus on omeprazole, lansoprazole and pantoprazole.* Clin Pharmacokinet. 1996;31(1):9-28.
   PMID: [8827397](https://pubmed.ncbi.nlm.nih.gov/8827397/)
   > PPI pharmacokinetics (omeprazole/lansoprazole): t½ ~1 h, CYP2C19 metabolism.

40. **Waldum HL, Gustafsson B, Fossmark R, et al.** *Antiulcer drugs and gastric cancer.* Dig Dis Sci. 2005;50 Suppl 1:S39-44.
   PMID: [16184420](https://pubmed.ncbi.nlm.nih.gov/16184420/)
   > Long-term acid suppression, hypergastrinaemia and the stomach.

41. **Sachs G, Scott DR, Wen Y.** *Gastric infection by Helicobacter pylori.* Curr Gastroenterol Rep. 2011;13(6):540-6.
   PMID: [21993716](https://pubmed.ncbi.nlm.nih.gov/21993716/)
   > Sachs 2011: acid acclimation; H. pylori replicates only at near-neutral periplasmic pH (FREP).

42. **Marcus EA, Sachs G, Scott DR.** *Colloidal bismuth subcitrate impedes proton entry into Helicobacter pylori and increases the efficacy of growth-dependent antibiotics.* Aliment Pharmacol Ther. 2015;42(7):922-33.
   PMID: [26238858](https://pubmed.ncbi.nlm.nih.gov/26238858/)
   > Marcus 2015: bismuth impedes proton entry and increases efficacy of growth-dependent antibiotics (AMX, CLR) — basis for growth-dependent killing.

## 5. Acid suppressant PK/PD and CYP2C19 · 위산억제제 약동/약력학·CYP2C19

43. **Kagami T, Sahara S, Ichikawa H, et al.** *Potent acid inhibition by vonoprazan in comparison with esomeprazole, with reference to CYP2C19 genotype.* Aliment Pharmacol Ther. 2016;43(10):1048-59.
   PMID: [26991399](https://pubmed.ncbi.nlm.nih.gov/26991399/)
   > **Calibration** — Kagami 2016: day-7 pH≥4 HTR vonoprazan bid/qd 100/95 %, esomeprazole bid/qd 91/68 %; pH≥5 99/91/84/54 %. Esomeprazole bid and vonoprazan qd fit KINACT and IC50V; the rest are tested.

44. **Jenkins H, Sakurai Y, Nishimura A, et al.** *Randomised clinical trial: safety, tolerability, pharmacokinetics and pharmacodynamics of repeated doses of TAK-438 (vonoprazan), a novel potassium-competitive acid blocker, in healthy male subjects.* Aliment Pharmacol Ther. 2015;41(7):636-48.
   PMID: [25707624](https://pubmed.ncbi.nlm.nih.gov/25707624/)
   > **Test anchor** — Jenkins 2015: vonoprazan t½ up to 9 h, Tmax ≤2 h; 40 mg qd day-7 pH>4 HTR 100 % (Japan), 93.2 % (UK); gastrin and PG rise with dose.

45. **Sakurai Y, Nishimura A, Kennedy G, et al.** *Safety, Tolerability, Pharmacokinetics, and Pharmacodynamics of Single Rising TAK-438 (Vonoprazan) Doses in Healthy Male Japanese/non-Japanese Subjects.* Clin Transl Gastroenterol. 2015;6(6):e94.
   PMID: [26111126](https://pubmed.ncbi.nlm.nih.gov/26111126/)
   > Sakurai 2015: single rising vonoprazan doses; 40 mg HTR 92 %.

46. **Andersson T, Hassan-Alin M, Hasselgren G, et al.** *Pharmacokinetic studies with esomeprazole, the (S)-isomer of omeprazole.* Clin Pharmacokinet. 2001;40(6):411-26.
   PMID: [11475467](https://pubmed.ncbi.nlm.nih.gov/11475467/)
   > Esomeprazole PK (lower CYP2C19 dependence than omeprazole).

47. **Padol S, Yuan Y, Thabane M, et al.** *The effect of CYP2C19 polymorphisms on H. pylori eradication rate in dual and triple first-line PPI therapies: a meta-analysis.* Am J Gastroenterol. 2006;101(7):1467-75.
   PMID: [16863547](https://pubmed.ncbi.nlm.nih.gov/16863547/)
   > Padol 2006 meta-analysis: CYP2C19 genotype effect on PPI-based eradication (omeprazole PM vs HomEM OR 4.0).

48. **Furuta T, Ohashi K, Kamata T, et al.** *Effect of genetic differences in omeprazole metabolism on cure rates for Helicobacter pylori infection and peptic ulcer.* Ann Intern Med. 1998;129(12):1027-30.
   PMID: [9867757](https://pubmed.ncbi.nlm.nih.gov/9867757/)
   > **Calibration** — Furuta 1998: omeprazole + amoxicillin dual, cure 28.6 / 60 / 100 % in RM / IM / PM. RM and IM fit KMA and PHREP; PM is tested.

49. **Furuta T, Shirai N, Takashima M, et al.** *Effect of genotypic differences in CYP2C19 on cure rates for Helicobacter pylori infection by triple therapy with a proton pump inhibitor, amoxicillin, and clarithromycin.* Clin Pharmacol Ther. 2001;69(3):158-68.
   PMID: [11240980](https://pubmed.ncbi.nlm.nih.gov/11240980/)
   > **Test anchor** — Furuta 2001: 1-week PPI–CLR–AMX triple, eradication 72.7 / 92.1 / 97.8 % in HomEM / HetEM / PM.

## 6. Antibiotic pharmacokinetics · 항생제 약동학

50. **Lau AH, Lam NP, Piscitelli SC, et al.** *Clinical pharmacokinetics of metronidazole and other nitroimidazole anti-infectives.* Clin Pharmacokinet. 1992;23(5):328-64.
   PMID: [1478003](https://pubmed.ncbi.nlm.nih.gov/1478003/)
   > Metronidazole PK review: oral F approaching 100 %, extensive tissue distribution, hepatic metabolism.

51. **AlGaai E, AlDigither S, Lockyer M, et al.** *Bioequivalence study of two amoxicillin formulations.* Arzneimittelforschung. 2006;56(1):48-51.
   PMID: [16478005](https://pubmed.ncbi.nlm.nih.gov/16478005/)
   > **Test anchor** — AlGaai 2006: amoxicillin 1 g fasting, Cmax 13.0 µg/mL, Tmax 2.0 h, AUC∞ 46 µg·h/mL, t½ 1.5 h (reference capsule).

52. **Phillips RH, Whitehead MW, Lacey S, et al.** *Solubility, absorption, and anti-Helicobacter pylori activity of bismuth subnitrate and colloidal bismuth subcitrate: In vitro data Do not predict In vivo efficacy.* Helicobacter. 2000;5(3):176-82.
   PMID: [10971684](https://pubmed.ncbi.nlm.nih.gov/10971684/)
   > Bismuth salts: solubility, absorption and anti-H. pylori activity (luminal BIS compartment).

53. **Goutelle S, Maurin M, Rougier F, et al.** *The Hill equation: a review of its capabilities in pharmacological modelling.* Fundam Clin Pharmacol. 2008;22(6):633-48.
   PMID: [19049668](https://pubmed.ncbi.nlm.nih.gov/19049668/)
   > Hill/Emax models in pharmacology (kill functions).

## 7. Eradication therapy: trials, resistance and guidelines · 제균 치료·내성·가이드라인

54. **Malfertheiner P, Megraud F, Rokkas T, et al.** *Management of Helicobacter pylori infection: the Maastricht VI/Florence consensus report.* Gut. 2022;71(9):1724-1762.
   PMID: [35944925](https://pubmed.ncbi.nlm.nih.gov/35944925/)
   > Maastricht VI/Florence consensus: regimen choice by clarithromycin resistance; 14-day therapy.

55. **Graham DY, Fischbach L.** *Helicobacter pylori treatment in the era of increasing antibiotic resistance.* Gut. 2010;59(8):1143-53.
   PMID: [20525969](https://pubmed.ncbi.nlm.nih.gov/20525969/)
   > Treatment in the era of resistance; report-card grading of regimens.

56. **Graham DY, Lee YC, Wu MS.** *Rational Helicobacter pylori therapy: evidence-based medicine rather than medicine-based evidence.* Clin Gastroenterol Hepatol. 2014;12(2):177-86.e3; Discussion e12-3.
   PMID: [23751282](https://pubmed.ncbi.nlm.nih.gov/23751282/)
   > Rational therapy; susceptibility-based expectations.

57. **Megraud F, Coenen S, Versporten A, et al.** *Helicobacter pylori resistance to antibiotics in Europe and its relationship to antibiotic consumption.* Gut. 2013;62(1):34-42.
   PMID: [22580412](https://pubmed.ncbi.nlm.nih.gov/22580412/)
   > Megraud 2013: European primary resistance CLR 17.5 %, MTZ 34.9 % (vpop defaults).

58. **Megraud F, Bruyndonckx R, Coenen S, et al.** *Helicobacter pylori resistance to antibiotics in Europe in 2018 and its relationship to antibiotic consumption in the community.* Gut. 2021;70(10):1815-1822.
   PMID: [33837118](https://pubmed.ncbi.nlm.nih.gov/33837118/)
   > Megraud 2021: European resistance in 2018 (CLR ~21 %).

59. **Savoldi A, Carrara E, Graham DY, et al.** *Prevalence of Antibiotic Resistance in Helicobacter pylori: A Systematic Review and Meta-analysis in World Health Organization Regions.* Gastroenterology. 2018;155(5):1372-1382.e17.
   PMID: [29990487](https://pubmed.ncbi.nlm.nih.gov/29990487/)
   > Savoldi 2018: resistance prevalence by WHO region.

60. **Fischbach L, Evans EL.** *Meta-analysis: the effect of antibiotic resistance status on the efficacy of triple and quadruple first-line therapies for Helicobacter pylori.* Aliment Pharmacol Ther. 2007;26(3):343-57.
   PMID: [17635369](https://pubmed.ncbi.nlm.nih.gov/17635369/)
   > **Test anchor** — Fischbach 2007 meta-analysis: CLR resistance has the larger effect in triple therapy; MTZ resistance reduces nitroimidazole–tetracycline–bismuth efficacy by 26 %, only 14 % with an acid inhibitor.

61. **Malfertheiner P, Bazzoli F, Delchier JC, et al.** *Helicobacter pylori eradication with a capsule containing bismuth subcitrate potassium, metronidazole, and tetracycline given with omeprazole versus clarithromycin-based triple therapy: a randomised, open-label, non-inferiority, phase 3 trial.* Lancet. 2011;377(9769):905-13.
   PMID: [21345487](https://pubmed.ncbi.nlm.nih.gov/21345487/)
   > **Calibration** — Malfertheiner 2011: Pylera + omeprazole 10 d, 80 % ITT (93 % PP) vs OAC 7 d 55 % ITT. PP 93 % fits KMM; OAC 55 % is tested.

62. **Chey WD, Mégraud F, Laine L, et al.** *Vonoprazan Triple and Dual Therapy for Helicobacter pylori Infection in the United States and Europe: Randomized Clinical Trial.* Gastroenterology. 2022;163(3):608-619.
   PMID: [35679950](https://pubmed.ncbi.nlm.nih.gov/35679950/)
   > **Calibration** — Chey 2022 PHALCON-HP: non-resistant strains VPZ triple 84.7 %, VPZ dual 78.5 %, LPZ triple 78.8 %; CLR-resistant 65.8 / 69.6 / 31.9 %. LPZ triple non-resistant fits KMC; the other five are tested.

63. **Murakami K, Sakurai Y, Shiino M, et al.** *Vonoprazan, a novel potassium-competitive acid blocker, as a component of first-line and second-line triple therapy for Helicobacter pylori eradication: a phase III, randomised, double-blind study.* Gut. 2016;65(9):1439-46.
   PMID: [26935876](https://pubmed.ncbi.nlm.nih.gov/26935876/)
   > **Test anchor** — Murakami 2016: VPZ vs LPZ triple 92.6 vs 75.9 %; CLR-resistant subgroup 82.0 vs 40.0 % (full text).

64. **Kawano S, Murakami M, Saita H, et al.** *Effect of lansoprazole in mono-, dual-, or triple therapy on Helicobacter pylori eradication.* J Gastroenterol. 1996;31 Suppl 9:41-3.
   PMID: [8959517](https://pubmed.ncbi.nlm.nih.gov/8959517/)
   > **Test anchor** — Kawano 1996: lansoprazole monotherapy eradication 0 % (0–25 % in reports).

65. **Gisbert JP, Calvet X.** *Review article: the effectiveness of standard triple therapy for Helicobacter pylori has not changed over the last decade, but it is not good enough.* Aliment Pharmacol Ther. 2011;34(11-12):1255-68.
   PMID: [22017749](https://pubmed.ncbi.nlm.nih.gov/22017749/)
   > Gisbert 2011: standard triple effectiveness ~ 80 % (meta-analysis).

66. **Shiotani A, Cen P, Graham DY.** *Eradication of gastric cancer is now both possible and practical.* Semin Cancer Biol. 2013;23(6 Pt B):492-501.
   PMID: [23876852](https://pubmed.ncbi.nlm.nih.gov/23876852/)
   > Gastric cancer eradication by population H. pylori eradication.

67. **Malfertheiner P, Selgrad M.** *Helicobacter pylori infection and current clinical areas of contention.* Curr Opin Gastroenterol. 2010;26(6):618-23.
   PMID: [20827182](https://pubmed.ncbi.nlm.nih.gov/20827182/)
   > Clinical areas of contention.

## 8. Reversibility of atrophy/IM and cancer prevention · 위축·화생 가역성과 위암 예방

68. **Kodama M, Murakami K, Okimoto T, et al.** *Helicobacter pylori eradication improves gastric atrophy and intestinal metaplasia in long-term observation.* Digestion. 2012;85(2):126-30.
   PMID: [22269293](https://pubmed.ncbi.nlm.nih.gov/22269293/)
   > **Calibration** — Kodama 2012: 8.6-y follow-up after eradication; antral atrophy 1.60 → 1.02, corpus 0.71 → 0.02, antral IM 0.60 → 0.43 (NS). Antral ratio fits KREG; IM is tested.

69. **Wang J, Xu L, Shi R, et al.** *Gastric atrophy and intestinal metaplasia before and after Helicobacter pylori eradication: a meta-analysis.* Digestion. 2011;83(4):253-60.
   PMID: [21282951](https://pubmed.ncbi.nlm.nih.gov/21282951/)
   > **Test anchor** — Wang 2011 meta-analysis: corpus atrophy improves (WMD 0.32), antral IM and corpus IM do not change.

70. **Liang Y, Yang Y, Nong R, et al.** *Do atrophic gastritis and intestinal metaplasia reverse after Helicobacter pylori eradication?.* Helicobacter. 2024;29(1):e13042.
   PMID: [38018403](https://pubmed.ncbi.nlm.nih.gov/38018403/)
   > **Test anchor** — Liang 2024 meta-analysis: atrophy decreases 0.35–0.36 points, IM 0.16–0.20 points after eradication.

71. **Choi IJ, Kook MC, Kim YI, et al.** *Helicobacter pylori Therapy for the Prevention of Metachronous Gastric Cancer.* N Engl J Med. 2018;378(12):1085-1095.
   PMID: [29562147](https://pubmed.ncbi.nlm.nih.gov/29562147/)
   > **Test anchor** — Choi 2018: corpus atrophy improved in 48.4 % (treated) vs 15.0 % (placebo); metachronous cancer HR 0.50.

72. **Ford AC, Forman D, Hunt RH, et al.** *Helicobacter pylori eradication therapy to prevent gastric cancer in healthy asymptomatic infected individuals: systematic review and meta-analysis of randomised controlled trials.* BMJ. 2014;348:g3174.
   PMID: [24846275](https://pubmed.ncbi.nlm.nih.gov/24846275/)
   > **Test anchor** — Ford 2014 meta-analysis of RCTs: gastric cancer RR 0.66 (0.46–0.95) with eradication in healthy infected individuals.

73. **Rokkas T, Rokka A, Portincasa P.** *A systematic review and meta-analysis of the role of Helicobacter pylori eradication in preventing gastric cancer.* Ann Gastroenterol. 2017;30(4):414-423.
   PMID: [28655977](https://pubmed.ncbi.nlm.nih.gov/28655977/)
   > **Test anchor** — Rokkas 2017: RR 0.56 overall; benefit with non-atrophic or atrophic gastritis but not with IM or dysplasia.

74. **Lee YC, Chiang TH, Chou CK, et al.** *Association Between Helicobacter pylori Eradication and Gastric Cancer Incidence: A Systematic Review and Meta-analysis.* Gastroenterology. 2016;150(5):1113-1124.e5.
   PMID: [26836587](https://pubmed.ncbi.nlm.nih.gov/26836587/)
   > Lee 2016 meta-analysis: eradication and cancer incidence; larger benefit at higher baseline risk.

75. **Wong BC, Lam SK, Wong WM, et al.** *Helicobacter pylori eradication to prevent gastric cancer in a high-risk region of China: a randomized controlled trial.* JAMA. 2004;291(2):187-94.
   PMID: [14722144](https://pubmed.ncbi.nlm.nih.gov/14722144/)
   > **Test anchor** — Wong 2004: no overall reduction (7 vs 11 cancers), but 0 vs 6 in participants without precancerous lesions.

76. **Ma JL, Zhang L, Brown LM, et al.** *Fifteen-year effects of Helicobacter pylori, garlic, and vitamin treatments on gastric cancer incidence and mortality.* J Natl Cancer Inst. 2012;104(6):488-92.
   PMID: [22271764](https://pubmed.ncbi.nlm.nih.gov/22271764/)
   > Ma 2012 Shandong 15-year: H. pylori treatment reduced gastric cancer incidence.

77. **Leung WK, Lin SR, Ching JY, et al.** *Factors predicting progression of gastric intestinal metaplasia: results of a randomised trial on Helicobacter pylori eradication.* Gut. 2004;53(9):1244-9.
   PMID: [15306578](https://pubmed.ncbi.nlm.nih.gov/15306578/)
   > Leung 2004: predictors of IM progression after eradication.

78. **Choi J, Kim SG, Yoon H, et al.** *Eradication of Helicobacter pylori after endoscopic resection of gastric tumors does not reduce incidence of metachronous gastric carcinoma.* Clin Gastroenterol Hepatol. 2014;12(5):793-800.e1.
   PMID: [24100112](https://pubmed.ncbi.nlm.nih.gov/24100112/)
   > Choi 2014: no reduction in metachronous cancer after endoscopic resection (cohort).

## 9. Serological biomarkers · 혈청 바이오마커

79. **Furuta T, Kaneko E, Baba S, et al.** *Percentage changes in serum pepsinogens are useful as indices of eradication of Helicobacter pylori.* Am J Gastroenterol. 1997;92(1):84-8.
   PMID: [8995943](https://pubmed.ncbi.nlm.nih.gov/8995943/)
   > **Test anchor** — Furuta 1997: successful eradication raises the PG I/II ratio by > +40 % (baseline < 3) or > +25 % (baseline 3–5) at 1 month.

80. **Väänänen H, Vauhkonen M, Helske T, et al.** *Non-endoscopic diagnosis of atrophic gastritis with a blood test. Correlation between gastric histology and serum levels of gastrin-17 and pepsinogen I: a multicentre study.* Eur J Gastroenterol Hepatol. 2003;15(8):885-91.
   PMID: [12867799](https://pubmed.ncbi.nlm.nih.gov/12867799/)
   > Gastrin-17 and PG I correlate with corpus/antral atrophy.

81. **di Mario F, Cavallaro LG.** *Non-invasive tests in gastric diseases.* Dig Liver Dis. 2008;40(7):523-30.
   PMID: [18439884](https://pubmed.ncbi.nlm.nih.gov/18439884/)
   > Non-invasive tests in gastric disease (PG I/II, G-17).

82. **Miki K, Fujishiro M, Kodashima S, et al.** *Long-term results of gastric cancer screening using the serum pepsinogen test method among an asymptomatic middle-aged Japanese population.* Dig Endosc. 2009;21(2):78-81.
   PMID: [19691778](https://pubmed.ncbi.nlm.nih.gov/19691778/)
   > Miki 2009: long-term pepsinogen screening; PG I ≤70 and ratio ≤3 as atrophy criteria.

83. **Terasawa T, Nishida H, Kato K, et al.** *Prediction of gastric cancer development by serum pepsinogen test and Helicobacter pylori seropositivity in Eastern Asians: a systematic review and meta-analysis.* PLoS One. 2014;9(10):e109783.
   PMID: [25314140](https://pubmed.ncbi.nlm.nih.gov/25314140/)
   > Terasawa 2014: PG and H. pylori serology predict gastric cancer (meta-analysis).

## 10. Mathematical models and extra-gastric context · 수리모형·위외 질환

84. **Kirschner DE, Blaser MJ.** *The dynamics of Helicobacter pylori infection of the human stomach.* J Theor Biol. 1995;176(2):281-90.
   PMID: [7475116](https://pubmed.ncbi.nlm.nih.gov/7475116/)
   > Kirschner & Blaser 1995: dynamics of H. pylori infection (carrying capacity concept).

85. **Blaser MJ, Kirschner D.** *Dynamics of Helicobacter pylori colonization in relation to the host response.* Proc Natl Acad Sci U S A. 1999;96(15):8359-64.
   PMID: [10411880](https://pubmed.ncbi.nlm.nih.gov/10411880/)
   > Blaser & Kirschner 1999: colonisation dynamics and host response equilibrium.

86. **Gasbarrini A, Franceschi F, Tartaglione R, et al.** *Regression of autoimmune thrombocytopenia after eradication of Helicobacter pylori.* Lancet. 1998;352(9131):878.
   PMID: [9742983](https://pubmed.ncbi.nlm.nih.gov/9742983/)
   > Regression of autoimmune thrombocytopenia after eradication (map: extra-gastric).

87. **Muhsen K, Cohen D.** *Helicobacter pylori infection and iron stores: a systematic review and meta-analysis.* Helicobacter. 2008;13(5):323-40.
   PMID: [19250507](https://pubmed.ncbi.nlm.nih.gov/19250507/)
   > H. pylori and iron stores meta-analysis (map: extra-gastric).
