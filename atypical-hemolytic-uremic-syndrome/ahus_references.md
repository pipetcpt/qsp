# 비정형 용혈성 요독 증후군 (atypical haemolytic uraemic syndrome, aHUS) — 참고문헌 (v2)

All PMIDs below were fetched from PubMed E-utilities on 2026-12-12 and every citation was generated from the PubMed record, so the author list, journal, year, volume and pages match the record exactly (`python3 scripts/validate_refs.py atypical-hemolytic-uremic-syndrome/ahus_references.md` passes).

The v1 file listed 55 references. Every one of its 55 PubMed links pointed at an unrelated paper (caregiver burden in chronic mental illness, bacterial cellulose production, olive-oil aspiration pneumonia, MUC1 in prostate cancer, …): the cited titles and authors were largely real, but the digits of the PMIDs were wrong. The citations were rebuilt here from PubMed and the sources actually used by the model are marked.

Entries marked **calibration** or **PK** are used numerically in `ahus_mrgsolve_model.R` / `ahus_validate()`; *held-out check* entries are compared with the model but were not fitted.

---

## 1. 역학과 자연경과 (Epidemiology and natural history)

1. Noris M, Remuzzi G. Atypical hemolytic-uremic syndrome. *N Engl J Med.* 2009;361:1676-87.
   - [PubMed 19846853](https://pubmed.ncbi.nlm.nih.gov/19846853/) — review of aHUS: incidence, two-hit model, outcomes

2. Noris M, Caprioli J, Bresin E, et al. Relative role of genetic complement abnormalities in sporadic and familial aHUS and their impact on clinical phenotype. *Clin J Am Soc Nephrol.* 2010;5:1844-59.
   - [PubMed 20595690](https://pubmed.ncbi.nlm.nih.gov/20595690/) — **calibration**: genotype frequencies; plasma therapy induced remission in 55-80 % of episodes with CFH/C3/THBD variants; death or ESRD within 3 years in 50-70 % of CFH carriers

3. Fremeaux-Bacchi V, Fakhouri F, Garnier A, et al. Genetics and outcome of atypical hemolytic uremic syndrome: a nationwide French series comparing children and adults. *Clin J Am Soc Nephrol.* 2013;8:554-62.
   - [PubMed 23307876](https://pubmed.ncbi.nlm.nih.gov/23307876/) — **calibration**: nationwide French series; ESRD after the first episode in 46 % of adults and 16 % of children; relapse ~30 % (92 % in paediatric MCP)

4. Sellier-Leclerc AL, Fremeaux-Bacchi V, Dragon-Durey MA, et al. Differential impact of complement mutations on clinical characteristics in atypical hemolytic uremic syndrome. *J Am Soc Nephrol.* 2007;18:2392-400.
   - [PubMed 17599974](https://pubmed.ncbi.nlm.nih.gov/17599974/) — genotype-phenotype: age at onset and outcome by complement mutation

5. Caprioli J, Noris M, Brioschi S, et al. Genetics of HUS: the impact of MCP, CFH, and IF mutations on clinical presentation, response to treatment, and outcome. *Blood.* 2006;108:1267-79.
   - [PubMed 16621965](https://pubmed.ncbi.nlm.nih.gov/16621965/) — held-out check: MCP has the best prognosis, CFI the worst plasma response

6. Schaefer F, Ardissino G, Ariceta G, et al. Clinical and genetic predictors of atypical hemolytic uremic syndrome phenotype and outcome. *Kidney Int.* 2018;94:408-418.
   - [PubMed 29907460](https://pubmed.ncbi.nlm.nih.gov/29907460/) — Global aHUS Registry: clinical and genetic predictors of phenotype and outcome

7. Campistol JM, Arias M, Ariceta G, et al. An update for atypical haemolytic uraemic syndrome: diagnosis and treatment. A consensus document. *Nefrologia.* 2015;35:421-47.
   - [PubMed 26456110](https://pubmed.ncbi.nlm.nih.gov/26456110/) — consensus document on diagnosis and treatment

8. Loirat C, Fakhouri F, Ariceta G, et al. An international consensus approach to the management of atypical hemolytic uremic syndrome in children. *Pediatr Nephrol.* 2016;31:15-39.
   - [PubMed 25859752](https://pubmed.ncbi.nlm.nih.gov/25859752/) — international consensus on the management of aHUS in children

9. Goodship TH, Cook HT, Fakhouri F, et al. Atypical hemolytic uremic syndrome and C3 glomerulopathy: conclusions from a "Kidney Disease: Improving Global Outcomes" (KDIGO) Controversies Conference. *Kidney Int.* 2017;91:539-551.
   - [PubMed 27989322](https://pubmed.ncbi.nlm.nih.gov/27989322/) — KDIGO Controversies Conference on aHUS and C3 glomerulopathy

10. Laurence J. Atypical hemolytic uremic syndrome (aHUS): making the diagnosis. *Clin Adv Hematol Oncol.* 2012;10:1-12.
   - [PubMed 23187605](https://pubmed.ncbi.nlm.nih.gov/23187605/) — making the diagnosis of aHUS

11. Ruggenenti P, Noris M, Remuzzi G. Thrombotic microangiopathy, hemolytic uremic syndrome, and thrombotic thrombocytopenic purpura. *Kidney Int.* 2001;60:831-46.
   - [PubMed 11532079](https://pubmed.ncbi.nlm.nih.gov/11532079/) — TMA, HUS and TTP: the clinical spectrum

12. Joly BS, Coppo P, Veyradier A. Thrombotic thrombocytopenic purpura. *Blood.* 2017;129:2836-2846.
   - [PubMed 28416507](https://pubmed.ncbi.nlm.nih.gov/28416507/) — thrombotic thrombocytopenic purpura: the main differential diagnosis

13. Jokiranta TS. HUS and atypical HUS. *Blood.* 2017;129:2847-2856.
   - [PubMed 28416508](https://pubmed.ncbi.nlm.nih.gov/28416508/) — HUS and atypical HUS

14. Warwicker P, Goodship TH, Donne RL, et al. Genetic studies into inherited and sporadic hemolytic uremic syndrome. *Kidney Int.* 1998;53:836-44.
   - [PubMed 9551389](https://pubmed.ncbi.nlm.nih.gov/9551389/) — early genetic studies of inherited and sporadic HUS

---

## 2. 유전학과 조절인자 (Genetics and complement regulation)

15. Dragon-Durey MA, Loirat C, Cloarec S, et al. Anti-Factor H autoantibodies associated with atypical hemolytic uremic syndrome. *J Am Soc Nephrol.* 2005;16:555-63.
   - [PubMed 15590760](https://pubmed.ncbi.nlm.nih.gov/15590760/) — anti-factor-H autoantibodies in aHUS

16. Dragon-Durey MA, Sethi SK, Bagga A, et al. Clinical features of anti-factor H autoantibody-associated hemolytic uremic syndrome. *J Am Soc Nephrol.* 2010;21:2180-7.
   - [PubMed 21051740](https://pubmed.ncbi.nlm.nih.gov/21051740/) — clinical features of anti-factor-H antibody-associated HUS

17. Józsi M, Licht C, Strobel S, et al. Factor H autoantibodies in atypical hemolytic uremic syndrome correlate with CFHR1/CFHR3 deficiency. *Blood.* 2008;111:1512-4.
   - [PubMed 18006700](https://pubmed.ncbi.nlm.nih.gov/18006700/) — anti-FH antibodies correlate with CFHR1/CFHR3 deficiency

18. Esparza-Gordillo J, Goicoechea de Jorge E, Buil A, et al. Predisposition to atypical hemolytic uremic syndrome involves the concurrence of different susceptibility alleles in the regulators of complement activation gene cluster in 1q32. *Hum Mol Genet.* 2005;14:703-12.
   - [PubMed 15661753](https://pubmed.ncbi.nlm.nih.gov/15661753/) — susceptibility haplotypes in the RCA cluster

19. Roumenina LT, Loirat C, Dragon-Durey MA, et al. Alternative complement pathway assessment in patients with atypical HUS. *J Immunol Methods.* 2011;365:8-26.
   - [PubMed 21215749](https://pubmed.ncbi.nlm.nih.gov/21215749/) — alternative-pathway assessment in aHUS patients

20. Jokiranta TS, Zipfel PF, Hakulinen J, et al. Analysis of the recognition mechanism of the alternative pathway of complement by monoclonal anti-factor H antibodies: evidence for multiple interactions between H and surface bound C3b. *FEBS Lett.* 1996;393:297-302.
   - [PubMed 8814308](https://pubmed.ncbi.nlm.nih.gov/8814308/) — recognition mechanism of the AP by anti-factor-H monoclonal antibodies

21. Zipfel PF, Skerka C. Complement regulators and inhibitory proteins. *Nat Rev Immunol.* 2009;9:729-40.
   - [PubMed 19730437](https://pubmed.ncbi.nlm.nih.gov/19730437/) — complement regulators and inhibitory proteins (FH, FI, MCP, CD59)

22. Puraswani M, Khandelwal P, Saini H, et al. Clinical and Immunological Profile of Anti-factor H Antibody Associated Atypical Hemolytic Uremic Syndrome: A Nationwide Database. *Front Immunol.* 2019;10:1282.
   - [PubMed 31231391](https://pubmed.ncbi.nlm.nih.gov/31231391/) — clinical and immunological profile of anti-factor-H antibody aHUS

---

## 3. 보체 생화학 (Complement biochemistry: the model's AP module)

23. Ricklin D, Hajishengallis G, Yang K, et al. Complement: a key system for immune surveillance and homeostasis. *Nat Immunol.* 2010;11:785-97.
   - [PubMed 20720586](https://pubmed.ncbi.nlm.nih.gov/20720586/) — complement as a surveillance system; C3 and C5 plasma concentrations and turnover

24. Sahu A, Lambris JD. Structure and biology of complement protein C3, a connecting link between innate and acquired immunity. *Immunol Rev.* 2001;180:35-48.
   - [PubMed 11414361](https://pubmed.ncbi.nlm.nih.gov/11414361/) — structure and biology of C3

25. Pangburn MK, Schreiber RD, Müller-Eberhard HJ. Formation of the initial C3 convertase of the alternative complement pathway. Acquisition of C3b-like activities by spontaneous hydrolysis of the putative thioester in native C3. *J Exp Med.* 1981;154:856-67.
   - [PubMed 6912277](https://pubmed.ncbi.nlm.nih.gov/6912277/) — formation of the initial C3 convertase of the alternative pathway (tick-over)

26. Rawal N, Pangburn MK. C5 convertase of the alternative pathway of complement. Kinetic analysis of the free and surface-bound forms of the enzyme. *J Biol Chem.* 1998;273:16828-35.
   - [PubMed 9642242](https://pubmed.ncbi.nlm.nih.gov/9642242/) — **calibration**: kinetics of the free and surface-bound C5 convertase

27. Rawal N, Pangburn M. Formation of high-affinity C5 convertases of the alternative pathway of complement. *J Immunol.* 2001;166:2635-42.
   - [PubMed 11160326](https://pubmed.ncbi.nlm.nih.gov/11160326/) — high-affinity C5 convertases of the alternative pathway

28. Meri S. Loss of self-control in the complement system and innate autoreactivity. *Ann N Y Acad Sci.* 2007;1109:93-105.
   - [PubMed 17785294](https://pubmed.ncbi.nlm.nih.gov/17785294/) — loss of self-control in the complement system

29. Thurman JM, Holers VM. The central role of the alternative complement pathway in human disease. *J Immunol.* 2006;176:1305-10.
   - [PubMed 16424154](https://pubmed.ncbi.nlm.nih.gov/16424154/) — the central role of the alternative pathway in human disease

30. Thurman JM, Nester CM. All Things Complement. *Clin J Am Soc Nephrol.* 2016;11:1856-1866.
   - [PubMed 27340286](https://pubmed.ncbi.nlm.nih.gov/27340286/) — All things complement: a clinical primer

31. Ricklin D, Lambris JD. Complement in immune and inflammatory disorders: pathophysiological mechanisms. *J Immunol.* 2013;190:3831-8.
   - [PubMed 23564577](https://pubmed.ncbi.nlm.nih.gov/23564577/) — complement in immune and inflammatory disorders: mechanisms

32. Ricklin D, Mastellos DC, Reis ES, et al. The renaissance of complement therapeutics. *Nat Rev Nephrol.* 2018;14:26-47.
   - [PubMed 29199277](https://pubmed.ncbi.nlm.nih.gov/29199277/) — the renaissance of complement therapeutics

33. Fakhouri F, Schwotzer N, Golshayan D, et al. The Rational Use of Complement Inhibitors in Kidney Diseases. *Kidney Int Rep.* 2022;7:1165-1178.
   - [PubMed 35685323](https://pubmed.ncbi.nlm.nih.gov/35685323/) — rational use of complement inhibitors in kidney disease

---

## 4. 항-C5 약물의 약동/약력학 (Anti-C5 pharmacology)

34. Rother RP, Rollins SA, Mojcik CF, et al. Discovery and development of the complement inhibitor eculizumab for the treatment of paroxysmal nocturnal hemoglobinuria. *Nat Biotechnol.* 2007;25:1256-64.
   - [PubMed 17989688](https://pubmed.ncbi.nlm.nih.gov/17989688/) — **PK**: discovery of eculizumab; C5 binding affinity and complete blockade in vivo

35. Thomas TC, Rollins SA, Rother RP, et al. Inhibition of complement activity by humanized anti-C5 antibody and single-chain Fv. *Mol Immunol.* 1996;33:1389-401.
   - [PubMed 9171898](https://pubmed.ncbi.nlm.nih.gov/9171898/) — humanised anti-C5 antibody and scFv inhibit complement activity

36. Sheridan D, Yu ZX, Zhang Y, et al. Design and preclinical characterization of ALXN1210: A novel anti-C5 antibody with extended duration of action. *PLoS One.* 2018;13:e0195909.
   - [PubMed 29649283](https://pubmed.ncbi.nlm.nih.gov/29649283/) — **PK**: ALXN1210 (ravulizumab) engineered for reduced TMDD and FcRn recycling; t1/2 ~50 d

37. Volokhina E, Wijnsma K, van der Molen R, et al. Eculizumab Dosing Regimen in Atypical HUS: Possibilities for Individualized Treatment. *Clin Pharmacol Ther.* 2017;102:671-678.
   - [PubMed 28295239](https://pubmed.ncbi.nlm.nih.gov/28295239/) — **calibration**: eculizumab concentrations >= 50 mg/L give complete blockade; troughs up to 772 mg/L on label dosing

38. Ter Avest M, Bouwmeester RN, Duineveld C, et al. Proposal for individualized dosing of eculizumab in atypical haemolytic uraemic syndrome: patient friendly and cost-effective. *Nephrol Dial Transplant.* 2023;38:362-371.
   - [PubMed 35238929](https://pubmed.ncbi.nlm.nih.gov/35238929/) — **calibration**: eculizumab popPK-PD in aHUS (CL 0.163 L/day, V 6.42 L, Vmax 29.6 mg/day, Km 37.9 mg/L; classical-pathway Emax)

39. Le Tilly O, Gatault P, Semlali S, et al. Eculizumab dose tapering should take into account the nonlinearity of its pharmacokinetics. *Br J Clin Pharmacol.* 2024;90:1312-1321.
   - [PubMed 38373846](https://pubmed.ncbi.nlm.nih.gov/38373846/) — **PK**: non-linear (target-mediated) eculizumab elimination; trough target > 100 mg/L

40. Nunez SMM, Brokenshire S, Srivaths P, et al. Evaluation of ravulizumab trough levels in pediatric complement-mediated hemolytic uremic syndrome in remission. *Pediatr Nephrol.* 2026;41:1753-1760.
   - [PubMed 41514106](https://pubmed.ncbi.nlm.nih.gov/41514106/) — held-out check: paediatric ravulizumab troughs (mean 399 mg/L, all above 175, AH50 < 10 %)

41. Lee JW, Sicre de Fontbrune F, Wong Lee Lee L, et al. Ravulizumab (ALXN1210) vs eculizumab in adult patients with PNH naive to complement inhibitors: the 301 study. *Blood.* 2019;133:530-539.
   - [PubMed 30510080](https://pubmed.ncbi.nlm.nih.gov/30510080/) — ravulizumab versus eculizumab in PNH (301 study): non-inferiority of 8-weekly dosing

42. Wehling C, Amon O, Bommer M, et al. Monitoring of complement activation biomarkers and eculizumab in complement-mediated renal disorders. *Clin Exp Immunol.* 2017;187:304-315.
   - [PubMed 27784126](https://pubmed.ncbi.nlm.nih.gov/27784126/) — monitoring complement activation biomarkers and eculizumab concentrations

43. Cataland SR, Holers VM, Geyer S, et al. Biomarkers of terminal complement activation confirm the diagnosis of aHUS and differentiate aHUS from TTP. *Blood.* 2014;123:3733-8.
   - [PubMed 24695849](https://pubmed.ncbi.nlm.nih.gov/24695849/) — biomarkers of terminal complement activation in TMA

44. Keating GM. Eculizumab: a review of its use in atypical haemolytic uraemic syndrome. *Drugs.* 2013;73:2053-66.
   - [PubMed 24249647](https://pubmed.ncbi.nlm.nih.gov/24249647/) — eculizumab in aHUS: review of its use and label dosing

---

## 5. 임상시험 (Clinical trials used for calibration)

45. Legendre CM, Licht C, Muus P, et al. Terminal complement inhibitor eculizumab in atypical hemolytic-uremic syndrome. *N Engl J Med.* 2013;368:2169-81.
   - [PubMed 23738544](https://pubmed.ncbi.nlm.nih.gov/23738544/) — **calibration**: C08-002/C08-003 phase 2; platelet count +73 x10^9/L at week 26; 80 % TMA-event-free; earlier treatment gave greater eGFR gain

46. Licht C, Greenbaum LA, Muus P, et al. Efficacy and safety of eculizumab in atypical hemolytic uremic syndrome from 2-year extensions of phase 2 studies. *Kidney Int.* 2015;87:1061-73.
   - [PubMed 25651368](https://pubmed.ncbi.nlm.nih.gov/25651368/) — held-out check: 2-year extensions; haematological normalisation in 15/17 and 18/20; continued eGFR improvement

47. Fakhouri F, Hourmant M, Campistol JM, et al. Terminal Complement Inhibitor Eculizumab in Adult Patients With Atypical Hemolytic Uremic Syndrome: A Single-Arm, Open-Label Trial. *Am J Kidney Dis.* 2016;68:84-93.
   - [PubMed 27012908](https://pubmed.ncbi.nlm.nih.gov/27012908/) — **calibration**: adult single-arm trial; complete TMA response 30/41 (73 %); 15/19 (79 %) came off dialysis

48. Greenbaum LA, Fila M, Ardissino G, et al. Eculizumab is a safe and effective treatment in pediatric patients with atypical hemolytic uremic syndrome. *Kidney Int.* 2016;89:701-11.
   - [PubMed 26880462](https://pubmed.ncbi.nlm.nih.gov/26880462/) — **calibration**: paediatric trial; complete TMA response 14/22, haematological normalisation 18/22, creatinine response 16/22, 9/11 off dialysis

49. Rondeau E, Scully M, Ariceta G, et al. The long-acting C5 inhibitor, Ravulizumab, is effective and safe in adult patients with atypical hemolytic uremic syndrome naïve to complement inhibitor treatment. *Kidney Int.* 2020;97:1287-1296.
   - [PubMed 32299680](https://pubmed.ncbi.nlm.nih.gov/32299680/) — **calibration**: ravulizumab in adults (311); complete TMA response 53.6 %, platelet normalisation 83.9 %, LDH 76.8 %, creatinine 58.9 %, eGFR stage improvement 68.1 %

50. Ariceta G, Dixon BP, Kim SH, et al. The long-acting C5 inhibitor, ravulizumab, is effective and safe in pediatric patients with atypical hemolytic uremic syndrome naïve to complement inhibitor treatment. *Kidney Int.* 2021;100:225-237.
   - [PubMed 33307104](https://pubmed.ncbi.nlm.nih.gov/33307104/) — **calibration**: ravulizumab in children (312); complete TMA response 77.8 % at 26 w and 94.4 % at 50 w; platelet rise 246; eGFR +80

51. Barbour T, Scully M, Ariceta G, et al. Long-Term Efficacy and Safety of the Long-Acting Complement C5 Inhibitor Ravulizumab for the Treatment of Atypical Hemolytic Uremic Syndrome in Adults. *Kidney Int Rep.* 2021;6:1603-1613.
   - [PubMed 34169200](https://pubmed.ncbi.nlm.nih.gov/34169200/) — long-term ravulizumab in adults: responses sustained beyond 6 months

52. Tanaka K, Adams B, Aris AM, et al. The long-acting C5 inhibitor, ravulizumab, is efficacious and safe in pediatric patients with atypical hemolytic uremic syndrome previously treated with eculizumab. *Pediatr Nephrol.* 2021;36:889-898.
   - [PubMed 33048203](https://pubmed.ncbi.nlm.nih.gov/33048203/) — ravulizumab in children previously treated with eculizumab

53. Menne J, Delmas Y, Fakhouri F, et al. Outcomes in patients with atypical hemolytic uremic syndrome treated with eculizumab in a long-term observational study. *BMC Nephrol.* 2019;20:125.
   - [PubMed 30971227](https://pubmed.ncbi.nlm.nih.gov/30971227/) — long-term observational study of eculizumab-treated aHUS

54. Schaefer F, Al-Dakkak I, Anokhina K, et al. Global aHUS Registry Analysis of Patients Switching to Ravulizumab From Eculizumab. *Kidney Int Rep.* 2024;9:2648-2656.
   - [PubMed 39291212](https://pubmed.ncbi.nlm.nih.gov/39291212/) — Global aHUS Registry: switching from eculizumab to ravulizumab

---

## 6. 치료 중단과 재발 (Discontinuation and relapse)

55. Fakhouri F, Fila M, Provôt F, et al. Pathogenic Variants in Complement Genes and Risk of Atypical Hemolytic Uremic Syndrome Relapse after Eculizumab Discontinuation. *Clin J Am Soc Nephrol.* 2017;12:50-59.
   - [PubMed 27799617](https://pubmed.ncbi.nlm.nih.gov/27799617/) — **calibration**: relapse after eculizumab withdrawal — 8/11 CFH, 4/8 MCP, 0/16 without a rare variant; remission within 7 days of restarting

56. Fakhouri F, Fila M, Hummel A, et al. Eculizumab discontinuation in children and adults with atypical hemolytic-uremic syndrome: a prospective multicenter study. *Blood.* 2021;137:2438-2449.
   - [PubMed 33270832](https://pubmed.ncbi.nlm.nih.gov/33270832/) — **calibration**: prospective discontinuation study; 13/55 (23 %) relapsed; raised sC5b-9 predicted relapse; 11/13 regained baseline renal function

57. Ardissino G, Testa S, Possenti I, et al. Discontinuation of eculizumab maintenance treatment for atypical hemolytic uremic syndrome: a report of 10 cases. *Am J Kidney Dis.* 2014;64:633-7.
   - [PubMed 24656451](https://pubmed.ncbi.nlm.nih.gov/24656451/) — discontinuation of maintenance eculizumab: a report of 10 cases

58. Wijnsma KL, Duineveld C, Wetzels JFM, et al. Eculizumab in atypical hemolytic uremic syndrome: strategies toward restrictive use. *Pediatr Nephrol.* 2019;34:2261-2277.
   - [PubMed 30402748](https://pubmed.ncbi.nlm.nih.gov/30402748/) — strategies toward restrictive use of eculizumab in aHUS

59. Brodsky RA. Eculizumab and aHUS: to stop or not. *Blood.* 2021;137:2419-2420.
   - [PubMed 33956069](https://pubmed.ncbi.nlm.nih.gov/33956069/) — eculizumab and aHUS: to stop or not

---

## 7. 근위부 보체 억제제 (Proximal complement inhibitors)

60. Peffault de Latour R, Röth A, Kulasekararaj AG, et al. Oral Iptacopan Monotherapy in Paroxysmal Nocturnal Hemoglobinuria. *N Engl J Med.* 2024;390:994-1008.
   - [PubMed 38477987](https://pubmed.ncbi.nlm.nih.gov/38477987/) — iptacopan monotherapy in PNH (APPLY-PNH and APPOINT-PNH)

61. Baltcheva I, Junge G, Kulmatycki K, et al. Randomised, phase 1 evaluation of the safety, tolerability, pharmacokinetics and pharmacodynamics of iptacopan in healthy volunteers. *Br J Pharmacol.* 2026;183:2874-2889.
   - [PubMed 41701988](https://pubmed.ncbi.nlm.nih.gov/41701988/) — **PK**: iptacopan phase 1; t1/2 18.4-25.0 h, Tmax 1-2 h, ~67 % AP inhibition 24 h after 200 mg bd

62. Kulmatycki K, Valentin MA, Hackling M, et al. Safety, Pharmacokinetics, and Pharmacodynamics of Supratherapeutic Multiple Doses of Iptacopan in Healthy Participants: A Phase 1 Randomized, Double-Blinded, Placebo-Controlled Study. *Eur J Drug Metab Pharmacokinet.* 2026.
   - [PubMed 43033360](https://pubmed.ncbi.nlm.nih.gov/43033360/) — supratherapeutic iptacopan: near-complete, persistent AP inhibition

63. James AD, Kulmatycki K, Poller B, et al. Absorption, Distribution, Metabolism, and Excretion of [(14)C]iptacopan in Healthy Male Volunteers and in In Vivo and In Vitro Studies. *Drug Metab Dispos.* 2023;51:873-883.
   - [PubMed 37308298](https://pubmed.ncbi.nlm.nih.gov/37308298/) — absorption, distribution, metabolism and excretion of [14C]iptacopan

64. Bekker P, Dairaghi D, Seitz L, et al. Characterization of Pharmacologic and Pharmacokinetic Properties of CCX168, a Potent and Selective Orally Administered Complement 5a Receptor Inhibitor, Based on Preclinical Evaluation and Randomized Phase 1 Clinical Study. *PLoS One.* 2016;11:e0164646.
   - [PubMed 27768695](https://pubmed.ncbi.nlm.nih.gov/27768695/) — avacopan (CCX168), an oral C5a-receptor antagonist

65. Chen J, Yang F, Li H, et al. Population PK-PD Modeling of Danicopan Add-On Therapy in Participants With Paroxysmal Nocturnal Hemoglobinuria Treated With Ravulizumab or Eculizumab. *CPT Pharmacometrics Syst Pharmacol.* 2026;15:e70209.
   - [PubMed 41757870](https://pubmed.ncbi.nlm.nih.gov/41757870/) — population PK-PD of danicopan added to ravulizumab or eculizumab

---

## 8. 혈장교환과 보조요법 (Plasma therapy and supportive care)

66. Khandelwal P, Gupta A, Sinha A, et al. Effect of plasma exchange and immunosuppressive medications on antibody titers and outcome in anti-complement factor H antibody-associated hemolytic uremic syndrome. *Pediatr Nephrol.* 2015;30:451-7.
   - [PubMed 25217328](https://pubmed.ncbi.nlm.nih.gov/25217328/) — plasma exchange and immunosuppression in anti-factor-H antibody HUS

67. Thangaraju S, Khandelwal P, Mishra K, et al. Abbreviated protocol of plasma exchanges for patients with anti-factor H associated hemolytic uremic syndrome. *Pediatr Nephrol.* 2024;39:2091-2097.
   - [PubMed 38270601](https://pubmed.ncbi.nlm.nih.gov/38270601/) — abbreviated plasma-exchange protocol for anti-factor-H HUS

68. Jodele S, Dandoy CE, Lane A, et al. Complement blockade for TA-TMA: lessons learned from a large pediatric cohort treated with eculizumab. *Blood.* 2020;135:1049-1057.
   - [PubMed 31932840](https://pubmed.ncbi.nlm.nih.gov/31932840/) — complement blockade for transplant-associated TMA (secondary TMA)

69. Halimi JM, Al-Dakkak I, Anokhina K, et al. Clinical characteristics and outcomes of a patient population with atypical hemolytic uremic syndrome and malignant hypertension: analysis from the Global aHUS registry. *J Nephrol.* 2023;36:817-828.
   - [PubMed 36152218](https://pubmed.ncbi.nlm.nih.gov/36152218/) — aHUS with malignant hypertension: a secondary-TMA phenotype in the registry

---

**69 references, all verified against PubMed on 2026-12-12.**
