# Cholelithiasis (cholesterol gallstone disease) — QSP model references
# 담석증 QSP 모델 참고문헌

Rebuilt for the v2 validation on 2026-12-14. Every entry was generated from its PubMed record (E-utilities) and verified with `python3 scripts/validate_refs.py`. Entries marked **Calibration** were used to fit a parameter; entries marked **Test anchor** were held out and compared in `chol_validate.R` (see `chol_validation_output.txt`).

v2 검증(2026-12-14)에서 PubMed 기록으로부터 전부 재작성했습니다. **Calibration**은 파라미터 적합에, **Test anchor**는 적합에 쓰지 않은 검증 비교에 사용했습니다.

## 1. Epidemiology, natural history and burden · 역학·자연경과

1. **Lammert F, Gurusamy K, Ko CW, et al.** *Gallstones.* Nat Rev Dis Primers. 2016;2:16024.
   PMID: [27121416](https://pubmed.ncbi.nlm.nih.gov/27121416/)
   > Primer on gallstone epidemiology, pathogenesis and management; overall model scope.

2. **Portincasa P, Moschetta A, Palasciano G.** *Cholesterol gallstone disease.* Lancet. 2006;368(9531):230-9.
   PMID: [16844493](https://pubmed.ncbi.nlm.nih.gov/16844493/)
   > Cholesterol gallstone pathogenesis (hypersecretion, stasis, nucleation); model structure.

3. **Stinton LM, Shaffer EA.** *Epidemiology of gallbladder disease: cholelithiasis and cancer.* Gut Liver. 2012;6(2):172-87.
   PMID: [22570746](https://pubmed.ncbi.nlm.nih.gov/22570746/)
   > Prevalence 10-15 % in Western adults; risk factors.

4. **Shaffer EA.** *Gallstone disease: Epidemiology of gallbladder stone disease.* Best Pract Res Clin Gastroenterol. 2006;20(6):981-96.
   PMID: [17127183](https://pubmed.ncbi.nlm.nih.gov/17127183/)
   > Incidence and prevalence of gallbladder stones.

5. **Peery AF, Crockett SD, Murphy CC, et al.** *Burden and Cost of Gastrointestinal, Liver, and Pancreatic Diseases in the United States: Update 2018.* Gastroenterology. 2019;156(1):254-272.e11.
   PMID: [30315778](https://pubmed.ncbi.nlm.nih.gov/30315778/)
   > US burden: gallstone disease as a leading GI cause of admission.

6. **Gracie WA, Ransohoff DF.** *The natural history of silent gallstones: the innocent gallstone is not a myth.* N Engl J Med. 1982;307(13):798-800.
   PMID: [7110244](https://pubmed.ncbi.nlm.nih.gov/7110244/)
   > **Calibration (fitted):** silent gallstones, cumulative biliary pain 18 % at 15 y -> `HPAIN`.

7. **Tomida S, Abei M, Yamaguchi T, et al.** *Long-term ursodeoxycholic acid therapy is associated with reduced risk of biliary pain and acute cholecystitis in patients with gallbladder stones: a cohort analysis.* Hepatology. 1999;30(1):6-13.
   PMID: [10385632](https://pubmed.ncbi.nlm.nih.gov/10385632/)
   > **Test anchor:** asymptomatic patients, biliary pain 12 % untreated vs 6 % on UDCA 600 mg at 10 y.

8. **Katsika D, Grjibovski A, Einarsson C, et al.** *Genetic and environmental influences on symptomatic gallstone disease: a Swedish study of 43,141 twin pairs.* Hepatology. 2005;41(5):1138-43.
   PMID: [15747383](https://pubmed.ncbi.nlm.nih.gov/15747383/)
   > Heritability of symptomatic gallstone disease (Swedish twins); motivates the LITH spread.

9. **Buch S, Schafmayer C, Völzke H, et al.** *A genome-wide association scan identifies the hepatic cholesterol transporter ABCG8 as a susceptibility factor for human gallstone disease.* Nat Genet. 2007;39(8):995-9.
   PMID: [17632509](https://pubmed.ncbi.nlm.nih.gov/17632509/)
   > ABCG8 D19H as a susceptibility variant; biliary cholesterol hypersecretion phenotype (LITH).

10. **Gurusamy KS, Samraj K.** *Cholecystectomy versus no cholecystectomy in patients with silent gallstones.* Cochrane Database Syst Rev. 2007;2007(1):CD006230.
   PMID: [17253585](https://pubmed.ncbi.nlm.nih.gov/17253585/)
   > Cholecystectomy vs expectant management for silent stones; clinical context.

## 2. Biliary physical chemistry and saturation · 담즙 물리화학·포화도

11. **Admirand WH, Small DM.** *The physicochemical basis of cholesterol gallstone formation in man.* J Clin Invest. 1968;47(5):1043-52.
   PMID: [5645851](https://pubmed.ncbi.nlm.nih.gov/5645851/)
   > Admirand-Small phase diagram; cholesterol solubility in BA/PL micelles.

12. **Carey MC.** *Critical tables for calculating the cholesterol saturation of native bile.* J Lipid Res. 1978;19(8):945-55.
   PMID: [731129](https://pubmed.ncbi.nlm.nih.gov/731129/)
   > Critical tables for the cholesterol saturation index; basis of the CSI(PL fraction) solubility curve.

13. **Carey MC, Small DM.** *The characteristics of mixed micellar solutions with particular reference to bile.* Am J Med. 1970;49:590-608.
   PMID: [4924587](https://pubmed.ncbi.nlm.nih.gov/4924587/)
   > Mixed-micelle structure; basis of micellar cholesterol solubilisation in the CSI term.

14. **Donovan JM, Carey MC.** *Physical-chemical basis of gallstone formation.* Gastroenterol Clin North Am. 1991;20(1):47-66.
   PMID: [2022425](https://pubmed.ncbi.nlm.nih.gov/2022425/)
   > Physical-chemical basis of gallstone formation: supersaturation, nucleation, growth.

15. **Wang HH, Portincasa P, Wang DQ.** *Molecular pathophysiology and physical chemistry of cholesterol gallstones.* Front Biosci. 2008;13:401-23.
   PMID: [17981556](https://pubmed.ncbi.nlm.nih.gov/17981556/)
   > Molecular pathophysiology and physical chemistry of cholesterol gallstones.

16. **Wang DQ, Cohen DE, Carey MC.** *Biliary lipids and cholesterol gallstone disease.* J Lipid Res. 2009;50 Suppl(Suppl):S406-11.
   PMID: [19017613](https://pubmed.ncbi.nlm.nih.gov/19017613/)
   > Biliary lipid secretion and cholesterol gallstone disease; coupling of Ch and PL to BA output.

17. **Holzbach RT.** *Cholesterol nucleation in bile.* Ital J Gastroenterol. 1995;27(2):101-5.
   PMID: [7579590](https://pubmed.ncbi.nlm.nih.gov/7579590/)
   > Cholesterol nucleation in bile; nucleation term KN x mucin x SS^2.

18. **Groen AK, Stout JP, Drapers JA, et al.** *Cholesterol nucleation-influencing activity in T-tube bile.* Hepatology. 1988;8(2):347-52.
   PMID: [3356415](https://pubmed.ncbi.nlm.nih.gov/3356415/)
   > Nucleation-influencing activity in human bile; pro-nucleating proteins.

19. **Offner GD, Gong D, Afdhal NH.** *Identification of a 130-kilodalton human biliary concanavalin A binding protein as aminopeptidase N.* Gastroenterology. 1994;106(3):755-62.
   PMID: [7907074](https://pubmed.ncbi.nlm.nih.gov/7907074/)
   > Aminopeptidase N as a biliary pro-nucleating protein.

## 3. Bile-acid synthesis, transport and nuclear-receptor feedback · 담즙산 합성·수송

20. **Chiang JY.** *Bile acids: regulation of synthesis.* J Lipid Res. 2009;50(10):1955-66.
   PMID: [19346330](https://pubmed.ncbi.nlm.nih.gov/19346330/)
   > CYP7A1 regulation; FXR feedback exponent NF on bile-acid synthesis.

21. **Lu TT, Makishima M, Repa JJ, et al.** *Molecular basis for feedback regulation of bile acid synthesis by nuclear receptors.* Mol Cell. 2000;6(3):507-15.
   PMID: [11030331](https://pubmed.ncbi.nlm.nih.gov/11030331/)
   > FXR-SHP feedback on bile-acid synthesis.

22. **Inagaki T, Choi M, Moschetta A, et al.** *Fibroblast growth factor 15 functions as an enterohepatic signal to regulate bile acid homeostasis.* Cell Metab. 2005;2(4):217-25.
   PMID: [16213224](https://pubmed.ncbi.nlm.nih.gov/16213224/)
   > FGF15/19 enterohepatic feedback signal.

23. **Lefebvre P, Cariou B, Lien F, et al.** *Role of bile acids and bile acid receptors in metabolic regulation.* Physiol Rev. 2009;89(1):147-91.
   PMID: [19126757](https://pubmed.ncbi.nlm.nih.gov/19126757/)
   > Bile acids and receptors in metabolic regulation.

24. **Hofmann AF, Hagey LR.** *Bile acids: chemistry, pathochemistry, biology, pathobiology, and therapeutics.* Cell Mol Life Sci. 2008;65(16):2461-83.
   PMID: [18488143](https://pubmed.ncbi.nlm.nih.gov/18488143/)
   > Bile-acid chemistry, pool size and enterohepatic cycling (pool ~3 g, 6-10 cycles/d).

25. **Berge KE, Tian H, Graf GA, et al.** *Accumulation of dietary cholesterol in sitosterolemia caused by mutations in adjacent ABC transporters.* Science. 2000;290(5497):1771-5.
   PMID: [11099417](https://pubmed.ncbi.nlm.nih.gov/11099417/)
   > ABCG5/G8 and biliary sterol secretion (sitosterolaemia).

26. **Yu L, Hammer RE, Li-Hawkins J, et al.** *Disruption of Abcg5 and Abcg8 in mice reveals their crucial role in biliary cholesterol secretion.* Proc Natl Acad Sci U S A. 2002;99(25):16237-42.
   PMID: [12444248](https://pubmed.ncbi.nlm.nih.gov/12444248/)
   > Abcg5/Abcg8 disruption abolishes biliary cholesterol secretion; LXR-ABCG5/8 term NC.

27. **Trauner M, Fickert P, Wagner M.** *MDR3 (ABCB4) defects: a paradigm for the genetics of adult cholestatic syndromes.* Semin Liver Dis. 2007;27(1):77-98.
   PMID: [17295178](https://pubmed.ncbi.nlm.nih.gov/17295178/)
   > MDR3 (ABCB4) phospholipid secretion; PL coupling to bile-acid secretion.

28. **Mauad TH, van Nieuwkerk CM, Dingemans KP, et al.** *Mice with homozygous disruption of the mdr2 P-glycoprotein gene. A novel animal model for studies of nonsuppurative inflammatory cholangitis and hepatocarcinogenesis.* Am J Pathol. 1994;145(5):1237-45.
   PMID: [7977654](https://pubmed.ncbi.nlm.nih.gov/7977654/)
   > Mdr2 knockout: no biliary phospholipid; PL secretion as a separate flux.

## 4. Gallbladder motility and stasis · 담낭 운동·정체

29. **Portincasa P, Di Ciaula A, Wang HH, et al.** *Coordinate regulation of gallbladder motor function in the gut-liver axis.* Hepatology. 2008;47(6):2112-26.
   PMID: [18506897](https://pubmed.ncbi.nlm.nih.gov/18506897/)
   > Gut-liver axis regulation of gallbladder motor function (CCK, FGF19).

30. **Jazrawi RP, Pazzi P, Petroni ML, et al.** *Postprandial gallbladder motor function: refilling and turnover of bile in health and in cholelithiasis.* Gastroenterology. 1995;109(2):582-91.
   PMID: [7615209](https://pubmed.ncbi.nlm.nih.gov/7615209/)
   > Postprandial refilling and turnover of gallbladder bile in health and cholelithiasis (KGB = meals x EF).

31. **Pauletzki J, Althaus R, Holl J, et al.** *Gallbladder emptying and gallstone formation: a prospective study on gallstone recurrence.* Gastroenterology. 1996;111(3):765-71.
   PMID: [8780583](https://pubmed.ncbi.nlm.nih.gov/8780583/)
   > **Test anchor:** EF in later recurrers 47 vs 63 %; 3-y recurrence 53 % (EF < 60 %) vs 13 % (EF >= 60 %).

32. **Guarino MP, Cong P, Cicala M, et al.** *Ursodeoxycholic acid improves muscle contractility and inflammation in symptomatic gallbladders with cholesterol gallstones.* Gut. 2007;56(6):815-20.
   PMID: [17185355](https://pubmed.ncbi.nlm.nih.gov/17185355/)
   > UDCA lowers gallbladder muscle membrane cholesterol (0.72 -> 0.32 umol/mg) and restores contraction in 4 wk; wall-load state GBW and KW.

33. **Everson GT, McKinley C, Lawson M, et al.** *Gallbladder function in the human female: effect of the ovulatory cycle, pregnancy, and contraceptive steroids.* Gastroenterology. 1982;82(4):711-9.
   PMID: [7060890](https://pubmed.ncbi.nlm.nih.gov/7060890/)
   > Gallbladder function in women: pregnancy and sex steroids impair emptying.

## 5. UDCA pharmacology and dissolution trials · UDCA 약리·용해 시험

34. **Hofmann AF.** *Pharmacology of ursodeoxycholic acid, an enterohepatic drug.* Scand J Gastroenterol Suppl. 1994;204:1-15.
   PMID: [7824870](https://pubmed.ncbi.nlm.nih.gov/7824870/)
   > UDCA pharmacokinetics: incomplete absorption, 30-60 % of biliary bile acids at 8-10 mg/kg/d, lower cholesterol absorption and secretion (US_EMAX, UA_EMAX, test anchor).

35. **Crosignani A, Setchell KD, Invernizzi P, et al.** *Clinical pharmacokinetics of therapeutic bile acids.* Clin Pharmacokinet. 1996;30(5):333-58.
   PMID: [8743334](https://pubmed.ncbi.nlm.nih.gov/8743334/)
   > Clinical pharmacokinetics of therapeutic bile acids (absorption, hepatic extraction, faecal elimination).

36. **Tint GS, Salen G, Colalillo A, et al.** *Ursodeoxycholic acid: a safe and effective agent for dissolving cholesterol gallstones.* Ann Intern Med. 1982;97(3):351-6.
   PMID: [7051912](https://pubmed.ncbi.nlm.nih.gov/7051912/)
   > **Calibration (fitted):** biliary UDCA plateau 50-60 % at 10-12 mg/kg -> `U_VMA`; 27/53 complete dissolution.

37. **Salen G, Colalillo A, Verga D, et al.** *Effect of high and low doses of ursodeoxycholic acid on gallstone dissolution in humans.* Gastroenterology. 1980;78(6):1412-8.
   PMID: [7372061](https://pubmed.ncbi.nlm.nih.gov/7372061/)
   > High vs low UDCA doses and gallstone dissolution in humans.

38. **Erlinger S, Le Go A, Husson JM, et al.** *Franco-Belgian cooperative study of ursodeoxycholic acid in the medical dissolution of gallstones: a double-blind, randomized, dose-response study, and comparison with chenodeoxycholic acid.* Hepatology. 1984;4(2):308-14.
   PMID: [6706305](https://pubmed.ncbi.nlm.nih.gov/6706305/)
   > **Calibration (fitted) and test:** 1-y complete dissolution 5.9 / 18.9 / 28.9 / 14.6 % at 2.1 / 4.2 / 8.4 / 16.2 mg/kg -> `KSD`, `LCU`.

39. **May GR, Sutherland LR, Shaffer EA.** *Efficacy of bile acid therapy for gallstone dissolution: a meta-analysis of randomized trials.* Aliment Pharmacol Ther. 1993;7(2):139-48.
   PMID: [8485266](https://pubmed.ncbi.nlm.nih.gov/8485266/)
   > **Test anchor:** meta-analysis, complete dissolution 37.3 % (UDCA >= 7 mg/kg) and 20.6 % (< 7 mg/kg); smaller stones respond more.

40. **Petroni ML, Jazrawi RP, Pazzi P, et al.** *Ursodeoxycholic acid alone or with chenodeoxycholic acid for dissolution of cholesterol gallstones: a randomized multicentre trial. The British-Italian Gallstone Study group.* Aliment Pharmacol Ther. 2001;15(1):123-8.
   PMID: [11136285](https://pubmed.ncbi.nlm.nih.gov/11136285/)
   > **Test anchor:** UDCA 10 mg/kg, complete dissolution 28 % ITT at 24 mo; mean volume reduction 47 % and 59 % at 6 and 12 mo.

41. **Petroni ML, Jazrawi RP, Grundy A, et al.** *Prospective, multicenter study on value of computerized tomography (CT) in gallstone disease in predicting response to bile acid therapy.* Dig Dis Sci. 1995;40(9):1956-62.
   PMID: [7555450](https://pubmed.ncbi.nlm.nih.gov/7555450/)
   > CT pattern predicts response: rimmed/laminated stones 0 % dissolution -> resistant-stone fraction (p_resist, CALC).

42. **Hardison WG, Grundy SM.** *Effect of ursodeoxycholate and its taurine conjugate on bile acid synthesis and cholesterol absorption.* Gastroenterology. 1984;87(1):130-5.
   PMID: [6724255](https://pubmed.ncbi.nlm.nih.gov/6724255/)
   > Effect of UDCA and its taurine conjugate on bile-acid synthesis and cholesterol absorption (UA_EMAX).

43. **Bachrach WH, Hofmann AF.** *Ursodeoxycholic acid in the treatment of cholesterol cholelithiasis. part I.* Dig Dis Sci. 1982;27(8):737-61.
   PMID: [7094795](https://pubmed.ncbi.nlm.nih.gov/7094795/)
   > UDCA in cholesterol cholelithiasis, review part I (pharmacology).

44. **Bachrach WH, Hofmann AF.** *Ursodeoxycholic acid in the treatment of cholesterol cholelithiasis. Part II.* Dig Dis Sci. 1982;27(9):833-56.
   PMID: [7049627](https://pubmed.ncbi.nlm.nih.gov/7049627/)
   > UDCA in cholesterol cholelithiasis, review part II (clinical efficacy).

45. **Ward A, Brogden RN, Heel RC, et al.** *Ursodeoxycholic acid: a review of its pharmacological properties and therapeutic efficacy.* Drugs. 1984;27(2):95-131.
   PMID: [6365507](https://pubmed.ncbi.nlm.nih.gov/6365507/)
   > UDCA pharmacology and therapeutic efficacy review.

46. **Paumgartner G, Beuers U.** *Ursodeoxycholic acid in cholestatic liver disease: mechanisms of action and therapeutic use revisited.* Hepatology. 2002;36(3):525-31.
   PMID: [12198643](https://pubmed.ncbi.nlm.nih.gov/12198643/)
   > UDCA mechanisms of action (choleresis, cytoprotection).

## 6. Prevention, recurrence and rapid weight loss · 예방·재발·급속 체중감량

47. **Shiffman ML, Kaplan GD, Brinkman-Kaplan V, et al.** *Prophylaxis against gallstone formation with ursodeoxycholic acid in patients participating in a very-low-calorie diet program.* Ann Intern Med. 1995;122(12):899-905.
   PMID: [7755224](https://pubmed.ncbi.nlm.nih.gov/7755224/)
   > **Calibration (fitted) and test:** 16-wk VLCD, new stones 28 % placebo -> `VL_LITH`; 8 / 3 / 2 % on UDCA 300 / 600 / 1200 mg (test).

48. **Sugerman HJ, Brewer WH, Shiffman ML, et al.** *A multicenter, placebo-controlled, randomized, double-blind, prospective trial of prophylactic ursodiol for the prevention of gallstone formation following gastric-bypass-induced rapid weight loss.* Am J Surg. 1995;169(1):91-6; discussion 96-7.
   PMID: [7818005](https://pubmed.ncbi.nlm.nih.gov/7818005/)
   > **Test anchor:** gastric bypass, new stones at 6 mo 32 / 13 / 2 / 6 % on placebo / UDCA 300 / 600 / 1200 mg.

49. **Villanova N, Bazzoli F, Taroni F, et al.** *Gallstone recurrence after successful oral bile acid treatment. A 12-year follow-up study and evaluation of long-term postdissolution treatment.* Gastroenterology. 1989;97(3):726-31.
   PMID: [2753332](https://pubmed.ncbi.nlm.nih.gov/2753332/)
   > **Calibration (fitted) and test:** recurrence after dissolution 12.5 % at 1 y (-> `KF`) and 61 % at 11 y (test).

50. **Petroni ML, Jazrawi RP, Pazzi P, et al.** *Risk factors for the development of gallstone recurrence following medical dissolution. The British-Italian Gallstone Study Group.* Eur J Gastroenterol Hepatol. 2000;12(6):695-700.
   PMID: [10912491](https://pubmed.ncbi.nlm.nih.gov/10912491/)
   > Risk factors for recurrence after medical dissolution (British-Italian group).

51. **Venneman NG, van Erpecum KJ.** *Gallstone disease: Primary and secondary prevention.* Best Pract Res Clin Gastroenterol. 2006;20(6):1063-73.
   PMID: [17127188](https://pubmed.ncbi.nlm.nih.gov/17127188/)
   > Primary and secondary prevention of gallstone disease.

52. **Tazuma S.** *Gallstone disease: Epidemiology, pathogenesis, and classification of biliary stones (common bile duct and intrahepatic).* Best Pract Res Clin Gastroenterol. 2006;20(6):1075-83.
   PMID: [17127189](https://pubmed.ncbi.nlm.nih.gov/17127189/)
   > Classification of biliary stones; cholesterol vs pigment stones (resistant fraction).

53. **Sackmann M, Delius M, Sauerbruch T, et al.** *Shock-wave lithotripsy of gallbladder stones. The first 175 patients.* N Engl J Med. 1988;318(7):393-7.
   PMID: [3340116](https://pubmed.ncbi.nlm.nih.gov/3340116/)
   > Shock-wave lithotripsy plus bile acids; context for fragment dissolution.

## 7. Statins and ezetimibe · 스타틴·에제티미브

54. **Smith JL, Roach PD, Wittenberg LN, et al.** *Effects of simvastatin on hepatic cholesterol metabolism, bile lithogenicity and bile acid hydrophobicity in patients with gallstones.* J Gastroenterol Hepatol. 2000;15(8):871-9.
   PMID: [11022827](https://pubmed.ncbi.nlm.nih.gov/11022827/)
   > **Test anchor:** simvastatin 20 mg, LDL-C -42 %, gallbladder-bile cholesterol -41 %.

55. **Miettinen TE, Kiviluoto T, Taavitsainen M, et al.** *Cholesterol metabolism and serum and biliary noncholesterol sterols in gallstone patients during simvastatin and ursodeoxycholic acid treatments.* Hepatology. 1998;27(3):649-55.
   PMID: [9500689](https://pubmed.ncbi.nlm.nih.gov/9500689/)
   > **Test anchor:** simvastatin 40 mg 1 y, LDL-C -55 %, no significant fall in biliary cholesterol mol %; UDCA 23-25 mg/kg, absorption -35 %, LDL-C -9 %.

56. **Sackmann M, Koelbl R, Pauletzki J, et al.** *Simvastatin added to ursodeoxycholic acid does not enhance disappearance of gallstone fragments after shock wave therapy.* Z Gastroenterol. 1995;33(10):585-9.
   PMID: [7502550](https://pubmed.ncbi.nlm.nih.gov/7502550/)
   > Simvastatin 20 mg added to UDCA does not speed fragment dissolution (4/9 vs 4/9).

57. **Bodmer M, Brauchli YB, Krähenbühl S, et al.** *Statin use and risk of gallstone disease followed by cholecystectomy.* JAMA. 2009;302(18):2001-7.
   PMID: [19903921](https://pubmed.ncbi.nlm.nih.gov/19903921/)
   > **Test anchor:** long-term statin use, AOR 0.64 for gallstones followed by cholecystectomy.

58. **Sudhop T, Lütjohann D, Kodal A, et al.** *Inhibition of intestinal cholesterol absorption by ezetimibe in humans.* Circulation. 2002;106(15):1943-8.
   PMID: [12370217](https://pubmed.ncbi.nlm.nih.gov/12370217/)
   > **Calibration (fitted) and test:** ezetimibe 10 mg, absorption -54 % (-> `E_EMAX`); LDL-C -20.4 % and synthesis +89 % (test).

59. **Altmann SW, Davis HR Jr, Zhu LJ, et al.** *Niemann-Pick C1 Like 1 protein is critical for intestinal cholesterol absorption.* Science. 2004;303(5661):1201-4.
   PMID: [14976318](https://pubmed.ncbi.nlm.nih.gov/14976318/)
   > NPC1L1 is required for intestinal cholesterol absorption.

60. **Garcia-Calvo M, Lisnock J, Bull HG, et al.** *The target of ezetimibe is Niemann-Pick C1-Like 1 (NPC1L1).* Proc Natl Acad Sci U S A. 2005;102(23):8132-7.
   PMID: [15928087](https://pubmed.ncbi.nlm.nih.gov/15928087/)
   > NPC1L1 is the target of ezetimibe.

61. **Van Heek M, France CF, Compton DS, et al.** *In vivo metabolism-based discovery of a potent cholesterol absorption inhibitor, SCH58235, in the rat and rhesus monkey through the identification of the active metabolites of SCH48461.* J Pharmacol Exp Ther. 1997;283(1):157-63.
   PMID: [9336320](https://pubmed.ncbi.nlm.nih.gov/9336320/)
   > Discovery of ezetimibe (SCH58235) as a cholesterol-absorption inhibitor.

62. **Wang HH, Portincasa P, Mendez-Sanchez N, et al.** *Effect of ezetimibe on the prevention and dissolution of cholesterol gallstones.* Gastroenterology. 2008;134(7):2101-10.
   PMID: [18442485](https://pubmed.ncbi.nlm.nih.gov/18442485/)
   > Ezetimibe prevents and dissolves gallstones in mice and lowers biliary cholesterol saturation in patients.

63. **Igel M, Giesa U, Lutjohann D, et al.** *Comparison of the intestinal uptake of cholesterol, plant sterols, and stanols in mice.* J Lipid Res. 2003;44(3):533-8.
   PMID: [12562824](https://pubmed.ncbi.nlm.nih.gov/12562824/)
   > Intestinal uptake of cholesterol vs plant sterols.
