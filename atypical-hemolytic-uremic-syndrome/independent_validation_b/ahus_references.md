# References — atypical haemolytic uraemic syndrome (aHUS) QSP model

All 49 entries below were checked against PubMed E-utilities on 2026-12-12: every PMID was fetched and its title, first authors, journal, year, volume and pages were taken from the PubMed record itself. `python3 ../scripts/validate_refs.py ahus_references.md` reports 49/49 verified.

The v1 reference list had 55 entries of which only 14 matched their PMID; 41 PMIDs pointed at unrelated papers and one entry (a "systems pharmacology model of complement alternative pathway dysregulation in aHUS") had no PMID and no matching record in PubMed. The list below replaces it.

## 1. Disease overview, epidemiology and classification

> Background for the disease description in `README.md` and for the clinical thresholds used in the model (platelets <150, LDH >=1.5 x ULN, schistocytes >1 %).

1. **Fakhouri F, Zuber J, Frémeaux-Bacchi V, et al.** Haemolytic uraemic syndrome. *Lancet*. 2017;390(10095):681-696. [PMID: 28242109](https://pubmed.ncbi.nlm.nih.gov/28242109/)

2. **Noris M, Remuzzi G.** Atypical hemolytic-uremic syndrome. *N Engl J Med*. 2009;361(17):1676-87. [PMID: 19846853](https://pubmed.ncbi.nlm.nih.gov/19846853/)

3. **Jokiranta TS.** HUS and atypical HUS. *Blood*. 2017;129(21):2847-2856. [PMID: 28416508](https://pubmed.ncbi.nlm.nih.gov/28416508/)

4. **Loirat C, Noris M, Fremeaux-Bacchi V.** Complement and the atypical hemolytic uremic syndrome in children. *Pediatr Nephrol*. 2008;23(11):1957-72. [PMID: 18594873](https://pubmed.ncbi.nlm.nih.gov/18594873/)

5. **Thurman JM, Poppelaars F.** Complement in Kidney Disease: Core Curriculum 2026. *Am J Kidney Dis*. 2026;88(5):781-796. [PMID: 42726032](https://pubmed.ncbi.nlm.nih.gov/42726032/)

6. **Merle NS, Church SE, Fremeaux-Bacchi V, Roumenina LT.** Complement System Part I - Molecular Mechanisms of Activation and Regulation. *Front Immunol*. 2015;6():262. [PMID: 26082779](https://pubmed.ncbi.nlm.nih.gov/26082779/)

7. **Merle NS, Noe R, Halbwachs-Mecarelli L, et al.** Complement System Part II: Role in Immunity. *Front Immunol*. 2015;6():257. [PMID: 26074922](https://pubmed.ncbi.nlm.nih.gov/26074922/)

## 2. Genetics of complement dysregulation — what the regulator parameters represent

> `FH_ACT`, `FI_ACT`, `MCP_ACT` and `C3GOF` are the model's representation of these defects; Noris 2010 and Fremeaux-Bacchi 2013 give the genotype-specific outcomes the untreated arm is compared against.

8. **Noris M, Caprioli J, Bresin E, et al.** Relative role of genetic complement abnormalities in sporadic and familial aHUS and their impact on clinical phenotype. *Clin J Am Soc Nephrol*. 2010;5(10):1844-59. [PMID: 20595690](https://pubmed.ncbi.nlm.nih.gov/20595690/)

9. **Fremeaux-Bacchi V, Fakhouri F, Garnier A, et al.** Genetics and outcome of atypical hemolytic uremic syndrome: a nationwide French series comparing children and adults. *Clin J Am Soc Nephrol*. 2013;8(4):554-62. [PMID: 23307876](https://pubmed.ncbi.nlm.nih.gov/23307876/)

10. **Caprioli J, Noris M, Brioschi S, et al.** Genetics of HUS: the impact of MCP, CFH, and IF mutations on clinical presentation, response to treatment, and outcome. *Blood*. 2006;108(4):1267-79. [PMID: 16621965](https://pubmed.ncbi.nlm.nih.gov/16621965/)

11. **Józsi M, Licht C, Strobel S, et al.** Factor H autoantibodies in atypical hemolytic uremic syndrome correlate with CFHR1/CFHR3 deficiency. *Blood*. 2008;111(3):1512-4. [PMID: 18006700](https://pubmed.ncbi.nlm.nih.gov/18006700/)

12. **Goicoechea de Jorge E, Harris CL, Esparza-Gordillo J, et al.** Gain-of-function mutations in complement factor B are associated with atypical hemolytic uremic syndrome. *Proc Natl Acad Sci U S A*. 2007;104(1):240-5. [PMID: 17182750](https://pubmed.ncbi.nlm.nih.gov/17182750/)

13. **Roumenina LT, Frimat M, Miller EC, et al.** A prevalent C3 mutation in aHUS patients causes a direct C3 convertase gain of function. *Blood*. 2012;119(18):4182-91. [PMID: 22246034](https://pubmed.ncbi.nlm.nih.gov/22246034/)

14. **Lemaire M, Frémeaux-Bacchi V, Schaefer F, et al.** Recessive mutations in DGKE cause atypical hemolytic-uremic syndrome. *Nat Genet*. 2013;45(5):531-6. [PMID: 23542698](https://pubmed.ncbi.nlm.nih.gov/23542698/)

15. **Delvaeye M, Noris M, De Vriese A, et al.** Thrombomodulin mutations in atypical hemolytic-uremic syndrome. *N Engl J Med*. 2009;361(4):345-57. [PMID: 19625716](https://pubmed.ncbi.nlm.nih.gov/19625716/)

## 3. Alternative-pathway biochemistry and turnover — sources of the complement parameters

> `KTICK` (tickover), `KAMP` (amplification), `KC3DEG` and `KC5DEG` (C3 and C5 catabolic rates) come from this group. The C5 catabolic rate was set at the fast end of the reported range so that the antibody consumption implied by C5 synthesis reproduces the observed eculizumab maintenance requirement; this is recorded as a calibration decision in the validation report.

16. **Pangburn MK.** Initiation of the alternative pathway of complement and the history of "tickover". *Immunol Rev*. 2023;313(1):64-70. [PMID: 36089768](https://pubmed.ncbi.nlm.nih.gov/36089768/)

17. **Harboe M, Ulvund G, Vien L, et al.** The quantitative role of alternative pathway amplification in classical pathway induced terminal complement activation. *Clin Exp Immunol*. 2004;138(3):439-46. [PMID: 15544620](https://pubmed.ncbi.nlm.nih.gov/15544620/)

18. **Zewde N, Gorham RD Jr, Dorado A, et al.** Quantitative Modeling of the Alternative Pathway of the Complement System. *PLoS One*. 2016;11(3):e0152337. [PMID: 27031863](https://pubmed.ncbi.nlm.nih.gov/27031863/)

19. **Charlesworth JA, Williams DG, Sherington E, et al.** Metabolism of the third component of complement (C3) in normal human subjects. *Clin Sci Mol Med*. 1974;46(2):223-9. [PMID: 4817274](https://pubmed.ncbi.nlm.nih.gov/4817274/)

20. **Sissons JG, Liebowitch J, Amos N, et al.** Metabolism of the fifth component of complement, and its relation to metabolism of the third component, in patients with complement activation. *J Clin Invest*. 1977;59(4):704-15. [PMID: 845257](https://pubmed.ncbi.nlm.nih.gov/845257/)

## 4. Clinical trials of C5 inhibition in aHUS — the calibration targets

> Every trial endpoint in `ahus_calibration.csv` is taken from these papers: complete TMA response, platelet and LDH normalisation, creatinine improvement, dialysis discontinuation, and relapse after stopping treatment.

21. **Legendre CM, Licht C, Muus P, et al.** Terminal complement inhibitor eculizumab in atypical hemolytic-uremic syndrome. *N Engl J Med*. 2013;368(23):2169-81. [PMID: 23738544](https://pubmed.ncbi.nlm.nih.gov/23738544/)

22. **Fakhouri F, Hourmant M, Campistol JM, et al.** Terminal Complement Inhibitor Eculizumab in Adult Patients With Atypical Hemolytic Uremic Syndrome: A Single-Arm, Open-Label Trial. *Am J Kidney Dis*. 2016;68(1):84-93. [PMID: 27012908](https://pubmed.ncbi.nlm.nih.gov/27012908/)

23. **Greenbaum LA, Fila M, Ardissino G, et al.** Eculizumab is a safe and effective treatment in pediatric patients with atypical hemolytic uremic syndrome. *Kidney Int*. 2016;89(3):701-11. [PMID: 26880462](https://pubmed.ncbi.nlm.nih.gov/26880462/)

24. **Licht C, Greenbaum LA, Muus P, et al.** Efficacy and safety of eculizumab in atypical hemolytic uremic syndrome from 2-year extensions of phase 2 studies. *Kidney Int*. 2015;87(5):1061-73. [PMID: 25651368](https://pubmed.ncbi.nlm.nih.gov/25651368/)

25. **Rondeau E, Scully M, Ariceta G, et al.** The long-acting C5 inhibitor, Ravulizumab, is effective and safe in adult patients with atypical hemolytic uremic syndrome naïve to complement inhibitor treatment. *Kidney Int*. 2020;97(6):1287-1296. [PMID: 32299680](https://pubmed.ncbi.nlm.nih.gov/32299680/)

26. **Fakhouri F, Fila M, Hummel A, et al.** Eculizumab discontinuation in children and adults with atypical hemolytic-uremic syndrome: a prospective multicenter study. *Blood*. 2021;137(18):2438-2449. [PMID: 33270832](https://pubmed.ncbi.nlm.nih.gov/33270832/)

27. **Ariceta G, Fakhouri F, Sartz L, et al.** Eculizumab discontinuation in atypical haemolytic uraemic syndrome: TMA recurrence risk and renal outcomes. *Clin Kidney J*. 2021;14(9):2075-2084. [PMID: 35261761](https://pubmed.ncbi.nlm.nih.gov/35261761/)

28. **Schaefer F, Al-Dakkak I, Anokhina K, et al.** Global aHUS Registry Analysis of Patients Switching to Ravulizumab From Eculizumab. *Kidney Int Rep*. 2024;9(9):2648-2656. [PMID: 39291212](https://pubmed.ncbi.nlm.nih.gov/39291212/)

29. **Licht C, Al-Dakkak I, Anokhina K, et al.** Characterization of patients with aHUS and associated triggers or clinical conditions: A Global aHUS Registry analysis. *Nephrology (Carlton)*. 2024;29(8):519-527. [PMID: 38604995](https://pubmed.ncbi.nlm.nih.gov/38604995/)

## 5. Anti-C5 antibody pharmacology — PK, target binding and complement monitoring

> Sources for `KON`/`KOFF`/`STOICH` (bivalent C5 binding), `FREC` (ravulizumab's pH-dependent C5 release and FcRn recycling), the >50 ug/mL free-drug and <10 % CH50 targets, and the sC5b-9 and CH50 readouts.

30. **Thomas TC, Rollins SA, Rother RP, et al.** Inhibition of complement activity by humanized anti-C5 antibody and single-chain Fv. *Mol Immunol*. 1996;33(17-18):1389-401. [PMID: 9171898](https://pubmed.ncbi.nlm.nih.gov/9171898/)

31. **Hillmen P, Young NS, Schubert J, et al.** The complement inhibitor eculizumab in paroxysmal nocturnal hemoglobinuria. *N Engl J Med*. 2006;355(12):1233-43. [PMID: 16990386](https://pubmed.ncbi.nlm.nih.gov/16990386/)

32. **Lee JW, Sicre de Fontbrune F, Wong Lee Lee L, et al.** Ravulizumab (ALXN1210) vs eculizumab in adult patients with PNH naive to complement inhibitors: the 301 study. *Blood*. 2019;133(6):530-539. [PMID: 30510080](https://pubmed.ncbi.nlm.nih.gov/30510080/)

33. **Peffault de Latour R, Fremeaux-Bacchi V, Porcher R, et al.** Assessing complement blockade in patients with paroxysmal nocturnal hemoglobinuria receiving eculizumab. *Blood*. 2015;125(5):775-83. [PMID: 25477495](https://pubmed.ncbi.nlm.nih.gov/25477495/)

34. **Willrich MAV, Andreguetto BD, Sridharan M, et al.** The impact of eculizumab on routine complement assays. *J Immunol Methods*. 2018;460():63-71. [PMID: 29935209](https://pubmed.ncbi.nlm.nih.gov/29935209/)

35. **Cugno M, Capone V, Griffini S, et al.** Eculizumab treatment in atypical hemolytic uremic syndrome: correlation between functional complement tests and drug levels. *J Nephrol*. 2022;35(4):1205-1211. [PMID: 35013983](https://pubmed.ncbi.nlm.nih.gov/35013983/)

36. **Wehling C, Amon O, Bommer M, et al.** Monitoring of complement activation biomarkers and eculizumab in complement-mediated renal disorders. *Clin Exp Immunol*. 2017;187(2):304-315. [PMID: 27784126](https://pubmed.ncbi.nlm.nih.gov/27784126/)

37. **Noris M, Galbusera M, Gastoldi S, et al.** Dynamics of complement activation in aHUS and how to monitor eculizumab therapy. *Blood*. 2014;124(11):1715-26. [PMID: 25037630](https://pubmed.ncbi.nlm.nih.gov/25037630/)

## 6. Proximal complement inhibitors — factor B and factor D

> Sources for the iptacopan and danicopan modules. Their exposure parameters are approximations: no population PK model for either drug in aHUS was available, so `CLF_IPT`, `VF_IPT`, `IC50_FB`, `CLF_DAN`, `VF_DAN` and `IC50_FD` are flagged as assumptions in the model file and in the calibration table.

38. **Mainolfi N, Ehara T, Karki RG, et al.** Discovery of 4-((2S,4S)-4-Ethoxy-1-((5-methoxy-7-methyl-1H-indol-4-yl)methyl)piperidin-2-yl)benzoic Acid (LNP023), a Factor B Inhibitor Specifically Designed To Be Applicable to Treating a Diverse Array of Complement Mediated Diseases. *J Med Chem*. 2020;63(11):5697-5722. [PMID: 32073845](https://pubmed.ncbi.nlm.nih.gov/32073845/)

39. **Peffault de Latour R, Röth A, Kulasekararaj AG, et al.** Oral Iptacopan Monotherapy in Paroxysmal Nocturnal Hemoglobinuria. *N Engl J Med*. 2024;390(11):994-1008. [PMID: 38477987](https://pubmed.ncbi.nlm.nih.gov/38477987/)

40. **Kulasekararaj AG, Risitano AM, Maciejewski JP, et al.** Phase 2 study of danicopan in patients with paroxysmal nocturnal hemoglobinuria with an inadequate response to eculizumab. *Blood*. 2021;138(20):1928-1938. [PMID: 34314483](https://pubmed.ncbi.nlm.nih.gov/34314483/)

41. **Kulasekararaj A, Griffin M, Piatek C, et al.** Long-term efficacy and safety of danicopan as add-on therapy to ravulizumab or eculizumab in PNH with significant EVH. *Blood*. 2025;145(8):811-822. [PMID: 39700502](https://pubmed.ncbi.nlm.nih.gov/39700502/)

42. **Bomback AS, Kavanagh D, Vivarelli M, et al.** Alternative Complement Pathway Inhibition With Iptacopan for the Treatment of C3 Glomerulopathy-Study Design of the APPEAR-C3G Trial. *Kidney Int Rep*. 2022;7(10):2150-2159. [PMID: 36217526](https://pubmed.ncbi.nlm.nih.gov/36217526/)

## 7. Triggers, special settings and supportive care

> The `TRIG` compartment represents the complement-activating triggers described here. Dale 1972 is the source for the clearance of free haemoglobin and LDH after intravascular haemolysis (`KFHBCLR`, `KLDHCLR`).

43. **Fakhouri F, Roumenina L, Provot F, et al.** Pregnancy-associated hemolytic uremic syndrome revisited in the era of complement gene mutations. *J Am Soc Nephrol*. 2010;21(5):859-67. [PMID: 20203157](https://pubmed.ncbi.nlm.nih.gov/20203157/)

44. **Gäckler A, Schönermarck U, Dobronravov V, et al.** Efficacy and safety of the long-acting C5 inhibitor ravulizumab in patients with atypical hemolytic uremic syndrome triggered by pregnancy: a subgroup analysis. *BMC Nephrol*. 2021;22(1):5. [PMID: 33407224](https://pubmed.ncbi.nlm.nih.gov/33407224/)

45. **Jodele S, Sabulski A.** Reeling in complement in transplant-associated thrombotic microangiopathy: You're going to need a bigger boat. *Am J Hematol*. 2023;98 Suppl 4():S57-S73. [PMID: 36746623](https://pubmed.ncbi.nlm.nih.gov/36746623/)

46. **Wong EK, Goodship TH, Kavanagh D.** Complement therapy in atypical haemolytic uraemic syndrome (aHUS). *Mol Immunol*. 2013;56(3):199-212. [PMID: 23810412](https://pubmed.ncbi.nlm.nih.gov/23810412/)

47. **Goodship TH, Cook HT, Fakhouri F, et al.** Atypical hemolytic uremic syndrome and C3 glomerulopathy: conclusions from a "Kidney Disease: Improving Global Outcomes" (KDIGO) Controversies Conference. *Kidney Int*. 2017;91(3):539-551. [PMID: 27989322](https://pubmed.ncbi.nlm.nih.gov/27989322/)

48. **Dale J, Myhre E, Rasmussen K.** Elimination of hemoglobin and lactate dehydrogenase from plasma in normals and patients with intravascular hemolysis. *Scand J Clin Lab Invest*. 1972;29(4):389-95. [PMID: 21488405](https://pubmed.ncbi.nlm.nih.gov/21488405/)

49. **Orozco-Leal G, Vale L, Oluboyede Y, et al.** Cost-effectiveness of lifelong eculizumab versus disease monitoring of aHUS. *Nephrol Dial Transplant*. 2026;41(2):321-331. [PMID: 40844834](https://pubmed.ncbi.nlm.nih.gov/40844834/)

---

## How these sources map onto the model

| Model element | Source |
|---|---|
| C3 tickover and amplification (`KTICK`, `KAMP`, `KSAT`) | Pangburn 2023; Harboe 2004; Zewde 2016 |
| C3 and C5 plasma turnover (`KC3DEG`, `KC5DEG`) | Charlesworth 1974; Sissons 1977 |
| Regulator activity (`FH_ACT`, `FI_ACT`, `MCP_ACT`, `C3GOF`) | Noris 2010; Caprioli 2006; Goicoechea de Jorge 2007; Roumenina 2012 |
| Anti-C5 binding and bivalency (`KON`, `KOFF`, `STOICH`) | Thomas 1996; Hillmen 2006 |
| Ravulizumab recycling (`FREC`, `KINT`) | Lee 2019; Rondeau 2020 |
| Free-drug and CH50 targets | Peffault de Latour 2015; Cugno 2022; Willrich 2018 |
| sC5b-9 as an activation marker | Noris 2014; Wehling 2017; Fakhouri 2021 |
| Haemolysis readouts (`KFHBCLR`, `KLDHCLR`, haptoglobin) | Dale 1972 |
| Trial endpoints and response rates | Legendre 2013; Fakhouri 2016; Greenbaum 2016; Licht 2015; Rondeau 2020 |
| Relapse after discontinuation | Fakhouri 2021; Ariceta 2021; Orozco-Leal 2026 |
| Proximal inhibitors (iptacopan, danicopan) | Mainolfi 2020; Peffault de Latour 2024; Kulasekararaj 2021, 2025 |

