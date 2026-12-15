# Cytomegalovirus Infection in Transplant Recipients (CMV) — QSP Model References

이식 후 CMV 감염 QSP 모델의 기계론적 지도·mrgsolve 파라미터·임상 엔드포인트 근거 문헌 / Curated references supporting the mechanistic map, mrgsolve ODE parameters and trial-anchored endpoints of the CMV-in-transplant QSP model. Every entry was checked against its PubMed record; numbering is continuous across sections.

---

## 1. Overview, Epidemiology & Guidelines · 개괄·역학·진료지침
_Model use: Disease framing, D/R serostatus risk strata, monitoring thresholds, definitions of infection/disease/refractory CMV._

1. Kotton CN, Kumar D, Caliendo AM, et al. **The Third International Consensus Guidelines on the Management of Cytomegalovirus in Solid-organ Transplantation.** Transplantation. 2018;102(6):900-931. [PMID: 29596116](https://pubmed.ncbi.nlm.nih.gov/29596116/)
2. Kotton CN, Kumar D, Manuel O, et al. **The Fourth International Consensus Guidelines on the Management of Cytomegalovirus in Solid Organ Transplantation.** Transplantation. 2025;109(7):1066-1110. [PMID: 40200403](https://pubmed.ncbi.nlm.nih.gov/40200403/)
3. Razonable RR, Humar A. **Cytomegalovirus in solid organ transplant recipients-Guidelines of the American Society of Transplantation Infectious Diseases Community of Practice.** Clin Transplant. 2019;33(9):e13512. [PMID: 30817026](https://pubmed.ncbi.nlm.nih.gov/30817026/)
4. Kotton CN, Kumar D, Caliendo AM, et al. **Updated international consensus guidelines on the management of cytomegalovirus in solid-organ transplantation.** Transplantation. 2013;96(4):333-60. [PMID: 23896556](https://pubmed.ncbi.nlm.nih.gov/23896556/)
5. Fishman JA. **Infection in solid-organ transplant recipients.** N Engl J Med. 2007;357(25):2601-14. [PMID: 18094380](https://pubmed.ncbi.nlm.nih.gov/18094380/)
6. Hartmann A, Sagedal S, Hjelmesaeth J. **The natural course of cytomegalovirus infection and disease in renal transplant recipients.** Transplantation. 2006;82(2 Suppl):S15-7. [PMID: 16858268](https://pubmed.ncbi.nlm.nih.gov/16858268/)
7. Ljungman P, Chemaly RF, Khawaya F, et al. **Consensus Definitions of Cytomegalovirus (CMV) Infection and Disease in Transplant Patients Including Resistant and Refractory CMV for Use in Clinical Trials: 2024 Update From the Transplant Associated Virus Infections Forum.** Clin Infect Dis. 2024;79(3):787-794. [PMID: 39041385](https://pubmed.ncbi.nlm.nih.gov/39041385/)

## 2. Viral Kinetics & DNAemia Measurement · 바이러스 동역학·정량
_Model use: `DBL0` ~1 d doubling, `THALFTX` decay under therapy, growth-rate predicting disease, IU/mL standardisation._

8. Emery VC, Cope AV, Bowen EF, et al. **The dynamics of human cytomegalovirus replication in vivo.** J Exp Med. 1999;190(2):177-82. [PMID: 10432281](https://pubmed.ncbi.nlm.nih.gov/10432281/)
9. Emery VC, Sabin CA, Cope AV, et al. **Application of viral-load kinetics to identify patients who develop cytomegalovirus disease after transplantation.** Lancet. 2000;355(9220):2032-6. [PMID: 10885354](https://pubmed.ncbi.nlm.nih.gov/10885354/)
10. Emery VC, Manuel O, Asberg A, et al. **Differential decay kinetics of human cytomegalovirus glycoprotein B genotypes following antiviral chemotherapy.** J Clin Virol. 2012;54(1):56-60. [PMID: 22410132](https://pubmed.ncbi.nlm.nih.gov/22410132/)
11. Atabani SF, Smith C, Atkinson C, et al. **Cytomegalovirus replication kinetics in solid organ transplant recipients managed by preemptive therapy.** Am J Transplant. 2012;12(9):2457-64. [PMID: 22594993](https://pubmed.ncbi.nlm.nih.gov/22594993/)
12. Funk GA, Gosert R, Hirsch HH. **Viral dynamics in transplant patients: implications for disease.** Lancet Infect Dis. 2007;7(7):460-72. [PMID: 17597570](https://pubmed.ncbi.nlm.nih.gov/17597570/)
13. Natori Y, Alghamdi A, Tazari M, et al. **Use of Viral Load as a Surrogate Marker in Clinical Studies of Cytomegalovirus in Solid Organ Transplantation: A Systematic Review and Meta-analysis.** Clin Infect Dis. 2018;66(4):617-631. [PMID: 29020339](https://pubmed.ncbi.nlm.nih.gov/29020339/)
14. Leuzinger K, Hirsch HH. **Amplicon size and non-encapsidated DNA fragments define plasma cytomegalovirus DNA loads by automated nucleic acid testing platforms: A marker of viral cytopathology?** J Med Virol. 2023;95(10):e29139. [PMID: 37804497](https://pubmed.ncbi.nlm.nih.gov/37804497/)
15. Fryer JF, Heath AB, Minor PD. **A collaborative study to establish the 1st WHO International Standard for human cytomegalovirus for nucleic acid amplification technology.** Biologicals. 2016;44(4):242-251. [PMID: 27179913](https://pubmed.ncbi.nlm.nih.gov/27179913/)

## 3. Latency & Reactivation · 잠복과 재활성화
_Model use: Latent myeloid reservoir and reactivation terms (`KREACT`, `AREACT`)._

16. Elder E, Sinclair J. **HCMV latency: what regulates the regulators?** Med Microbiol Immunol. 2019;208(3-4):431-438. [PMID: 30761409](https://pubmed.ncbi.nlm.nih.gov/30761409/)
17. Collins-McMillen D, Kamil J, Moorman N, et al. **Control of Immediate Early Gene Expression for Human Cytomegalovirus Reactivation.** Front Cell Infect Microbiol. 2020;10:476. [PMID: 33072616](https://pubmed.ncbi.nlm.nih.gov/33072616/)
18. Prösch S, Döcke WD, Reinke P, et al. **Human cytomegalovirus reactivation in bone-marrow-derived granulocyte/monocyte progenitor cells and mature monocytes.** Intervirology. 1999;42(5-6):308-13. [PMID: 10702711](https://pubmed.ncbi.nlm.nih.gov/10702711/)

## 4. Host Immunity (CD4/CD8, NK, Antibody) · 숙주 면역
_Model use: CD8/CD4 effector expansion and protection threshold (`KE8`, `E8MAX`, `KMEM`), adaptive NK and antibody contribution._

19. Sester M, Sester U, Gärtner B, et al. **Levels of virus-specific CD4 T cells correlate with cytomegalovirus control and predict virus-induced disease after renal transplantation.** Transplantation. 2001;71(9):1287-94. [PMID: 11397964](https://pubmed.ncbi.nlm.nih.gov/11397964/)
20. Eid AJ, Brown RA, Arthurs SK, et al. **A prospective longitudinal analysis of cytomegalovirus (CMV)-specific CD4+ and CD8+ T cells in kidney allograft recipients at risk of CMV infection.** Transpl Int. 2010;23(5):506-13. [PMID: 19951371](https://pubmed.ncbi.nlm.nih.gov/19951371/)
21. Hammer Q, Rückert T, Borst EM, et al. **Peptide-specific recognition of human cytomegalovirus strains controls adaptive natural killer cells.** Nat Immunol. 2018;19(5):453-463. [PMID: 29632329](https://pubmed.ncbi.nlm.nih.gov/29632329/)
22. López-Botet M, De Maria A, Muntasell A, et al. **Adaptive NK cell response to human cytomegalovirus: Facts and open issues.** Semin Immunol. 2023;65:101706. [PMID: 36542944](https://pubmed.ncbi.nlm.nih.gov/36542944/)
23. Lilleri D, Zelini P, Fornara C, et al. **Human cytomegalovirus (HCMV)-specific T cell but not neutralizing or IgG binding antibody responses to glycoprotein complexes gB, gHgLgO, and pUL128L correlate with protection against high HCMV viral load reactivation in solid-organ transplant recipients.** J Med Virol. 2018;90(10):1620-1628. [PMID: 29797330](https://pubmed.ncbi.nlm.nih.gov/29797330/)

## 5. Immunosuppression & Risk Factors · 면역억제제와 위험요인
_Model use: Net-state-of-immunosuppression index (`ISI`), ATG/alemtuzumab, MMF vs mTOR inhibitor terms, D+/R- mismatch._

24. Roberts MB, Fishman JA. **Immunosuppressive Agents and Infectious Risk in Transplantation: Managing the "Net State of Immunosuppression".** Clin Infect Dis. 2021;73(7):e1302-e1317. [PMID: 32803228](https://pubmed.ncbi.nlm.nih.gov/32803228/)
25. Jun KW, Lim JH, Hwang JK, et al. **Selection of More Vulnerable Patients for Cytomegalovirus Infection in Renal Transplant Recipients With Antithymocyte Globulin Induction Therapy: An Analysis of Risk Factors and Cell-Mediated Immunity.** Transplant Proc. 2021;53(7):2252-2260. [PMID: 34452738](https://pubmed.ncbi.nlm.nih.gov/34452738/)
26. Peleg AY, Husain S, Kwak EJ, et al. **Opportunistic infections in 547 organ transplant recipients receiving alemtuzumab, a humanized monoclonal CD-52 antibody.** Clin Infect Dis. 2007;44(2):204-12. [PMID: 17173218](https://pubmed.ncbi.nlm.nih.gov/17173218/)
27. Song AT, Abdala E, Bonazzi PR, et al. **Does mycophenolate mofetil increase the risk of cytomegalovirus infection in solid organ transplant recipients?--A mini-review.** Braz J Infect Dis. 2006;10(2):132-8. [PMID: 16878265](https://pubmed.ncbi.nlm.nih.gov/16878265/)
28. Brennan DC, Legendre C, Patel D, et al. **Cytomegalovirus incidence between everolimus versus mycophenolate in de novo renal transplants: pooled analysis of three clinical trials.** Am J Transplant. 2011;11(11):2453-62. [PMID: 21812923](https://pubmed.ncbi.nlm.nih.gov/21812923/)
29. Pascual J, Berger SP, Witzke O, et al. **Everolimus with Reduced Calcineurin Inhibitor Exposure in Renal Transplantation.** J Am Soc Nephrol. 2018;29(7):1979-1991. [PMID: 29752413](https://pubmed.ncbi.nlm.nih.gov/29752413/)
30. Leeaphorn N, Garg N, Thamcharoen N, et al. **Cytomegalovirus mismatch still negatively affects patient and graft survival in the era of routine prophylactic and preemptive therapy: A paired kidney analysis.** Am J Transplant. 2019;19(2):573-584. [PMID: 30431703](https://pubmed.ncbi.nlm.nih.gov/30431703/)

## 6. Ganciclovir / Valganciclovir PK-PD & Renal Dosing · 간시클로버·발간시클로버
_Model use: `FVGCV`, `CLGCV`, `FRENGCV` (renal clearance vs CrCl), UL97-dependent phosphorylation `KPHOS`, AUC targets._

31. Matthews T, Boehme R. **Antiviral activity and mechanism of action of ganciclovir.** Rev Infect Dis. 1988;10 Suppl 3:S490-4. [PMID: 2847285](https://pubmed.ncbi.nlm.nih.gov/2847285/)
32. Sullivan V, Talarico CL, Stanat SC, et al. **A protein kinase homologue controls phosphorylation of ganciclovir in human cytomegalovirus-infected cells.** Nature. 1992;358(6382):162-4. [PMID: 1319560](https://pubmed.ncbi.nlm.nih.gov/1319560/)
33. Pescovitz MD. **Oral ganciclovir and pharmacokinetics of valganciclovir in liver transplant recipients.** Transpl Infect Dis. 1999;1 Suppl 1:31-4. [PMID: 11565585](https://pubmed.ncbi.nlm.nih.gov/11565585/)
34. Wiltshire H, Hirankarn S, Farrell C, et al. **Pharmacokinetic profile of ganciclovir after its oral administration and from its prodrug, valganciclovir, in solid organ transplant recipients.** Clin Pharmacokinet. 2005;44(5):495-507. [PMID: 15871635](https://pubmed.ncbi.nlm.nih.gov/15871635/)
35. Perrottet N, Csajka C, Pascual M, et al. **Population pharmacokinetics of ganciclovir in solid-organ transplant recipients receiving oral valganciclovir.** Antimicrob Agents Chemother. 2009;53(7):3017-23. [PMID: 19307355](https://pubmed.ncbi.nlm.nih.gov/19307355/)
36. Caldés A, Colom H, Armendariz Y, et al. **Population pharmacokinetics of ganciclovir after intravenous ganciclovir and oral valganciclovir administration in solid organ transplant patients infected with cytomegalovirus.** Antimicrob Agents Chemother. 2009;53(11):4816-24. [PMID: 19738014](https://pubmed.ncbi.nlm.nih.gov/19738014/)
37. Czock D, Scholle C, Rasche FM, et al. **Pharmacokinetics of valganciclovir and ganciclovir in renal impairment.** Clin Pharmacol Ther. 2002;72(2):142-50. [PMID: 12189361](https://pubmed.ncbi.nlm.nih.gov/12189361/)
38. Lalagkas PN, Iliou J, Rigo R, et al. **Comparison of Three Renal Function Formulas for Ganciclovir/Valganciclovir Dose Individualization in CMV-Infected Solid Organ Transplantation Patients Using a Population Approach.** Clin Pharmacokinet. 2023;62(6):861-880. [PMID: 37140726](https://pubmed.ncbi.nlm.nih.gov/37140726/)
39. Rissling O, Naik M, Brakemeier S, et al. **High frequency of valganciclovir underdosing for cytomegalovirus prophylaxis after renal transplantation.** Clin Kidney J. 2018;11(4):564-573. [PMID: 30094022](https://pubmed.ncbi.nlm.nih.gov/30094022/)

## 7. Letermovir: Mechanism, PK & Drug Interactions · 레테르모비르
_Model use: Terminase inhibition (`EC50LTV`), bioavailability `FULTV`, cyclosporine/tacrolimus DDI (`DDITLTV`)._

40. Lischka P, Hewlett G, Wunberg T, et al. **In vitro and in vivo activities of the novel anticytomegalovirus compound AIC246.** Antimicrob Agents Chemother. 2010;54(3):1290-7. [PMID: 20047911](https://pubmed.ncbi.nlm.nih.gov/20047911/)
41. Goldner T, Hewlett G, Ettischer N, et al. **The novel anticytomegalovirus compound AIC246 (Letermovir) inhibits human cytomegalovirus replication through a specific antiviral mechanism that involves the viral terminase.** J Virol. 2011;85(20):10884-93. [PMID: 21752907](https://pubmed.ncbi.nlm.nih.gov/21752907/)
42. Kropeit D, von Richter O, Stobernack HP, et al. **Pharmacokinetics and Safety of Letermovir Coadministered With Cyclosporine A or Tacrolimus in Healthy Subjects.** Clin Pharmacol Drug Dev. 2018;7(1):9-21. [PMID: 28967706](https://pubmed.ncbi.nlm.nih.gov/28967706/)
43. Berger I, Matsuda-Abedini M, Haubrich K. **Letermovir and Tacrolimus Drug-Drug Interaction in a Pediatric Kidney Transplant Patient: A Case Report and Review of the Literature.** Pediatr Transplant. 2025;29(6):e70143. [PMID: 40747771](https://pubmed.ncbi.nlm.nih.gov/40747771/)
44. Marty FM, Ljungman P, Chemaly RF, et al. **Letermovir Prophylaxis for Cytomegalovirus in Hematopoietic-Cell Transplantation.** N Engl J Med. 2017;377(25):2433-2444. [PMID: 29211658](https://pubmed.ncbi.nlm.nih.gov/29211658/)

## 8. Maribavir: pUL97 Inhibition, Antagonism & Trials · 마리바비르
_Model use: pUL97 blockade antagonising ganciclovir activation (`KIMBVK`), SOLSTICE response rates, exposure-response._

45. Prichard MN. **Function of human cytomegalovirus UL97 kinase in viral infection and its inhibition by maribavir.** Rev Med Virol. 2009;19(4):215-29. [PMID: 19434630](https://pubmed.ncbi.nlm.nih.gov/19434630/)
46. Chou S, Marousek GI. **Maribavir antagonizes the antiviral action of ganciclovir on human cytomegalovirus.** Antimicrob Agents Chemother. 2006;50(10):3470-2. [PMID: 17005835](https://pubmed.ncbi.nlm.nih.gov/17005835/)
47. Papanicolaou GA, Silveira FP, Langston AA, et al. **Maribavir for Refractory or Resistant Cytomegalovirus Infections in Hematopoietic-cell or Solid-organ Transplant Recipients: A Randomized, Dose-ranging, Double-blind, Phase 2 Study.** Clin Infect Dis. 2019;68(8):1255-1264. [PMID: 30329038](https://pubmed.ncbi.nlm.nih.gov/30329038/)
48. Maertens J, Cordonnier C, Jaksch P, et al. **Maribavir for Preemptive Treatment of Cytomegalovirus Reactivation.** N Engl J Med. 2019;381(12):1136-1147. [PMID: 31532960](https://pubmed.ncbi.nlm.nih.gov/31532960/)
49. Avery RK, Alain S, Alexander BD, et al. **Maribavir for Refractory Cytomegalovirus Infections With or Without Resistance Post-Transplant: Results From a Phase 3 Randomized Clinical Trial.** Clin Infect Dis. 2022;75(4):690-701. [PMID: 34864943](https://pubmed.ncbi.nlm.nih.gov/34864943/)
50. Song IH, Chen G, Hayes S, et al. **Population pharmacokinetics and exposure-response relationships of maribavir in transplant recipients with cytomegalovirus infection.** J Pharmacokinet Pharmacodyn. 2024;51(6):887-904. [PMID: 39333337](https://pubmed.ncbi.nlm.nih.gov/39333337/)

## 9. Foscarnet & Cidofovir: Salvage and Nephrotoxicity · 포스카넷·시도포비어
_Model use: `EC50FOS`, `AFOS`, electrolyte (Mg/Ca) and creatinine toxicity terms, cidofovir tubular toxicity `KPPCDV`._

51. Deray G, Martinez F, Katlama C, et al. **Foscarnet nephrotoxicity: mechanism, incidence and prevention.** Am J Nephrol. 1989;9(4):316-21. [PMID: 2554731](https://pubmed.ncbi.nlm.nih.gov/2554731/)
52. Deray G, Katlama C, Dohin E. **Prevention of foscarnet nephrotoxicity.** Ann Intern Med. 1990;113(4):332. [PMID: 2165372](https://pubmed.ncbi.nlm.nih.gov/2165372/)
53. Pierce B, Richardson CL, Lacloche L, et al. **Safety and efficacy of foscarnet for the management of ganciclovir-resistant or refractory cytomegalovirus infections: A single-center study.** Transpl Infect Dis. 2018;20(2):e12852. [PMID: 29380479](https://pubmed.ncbi.nlm.nih.gov/29380479/)
54. Cundy KC. **Clinical pharmacokinetics of the antiviral nucleotide analogues cidofovir and adefovir.** Clin Pharmacokinet. 1999;36(2):127-43. [PMID: 10092959](https://pubmed.ncbi.nlm.nih.gov/10092959/)
55. Ortiz A, Justo P, Sanz A, et al. **Tubular cell apoptosis and cidofovir-induced acute renal failure.** Antivir Ther. 2005;10(1):185-90. [PMID: 15751777](https://pubmed.ncbi.nlm.nih.gov/15751777/)
56. Ljungman P, Deliliers GL, Platzbecker U, et al. **Cidofovir for cytomegalovirus infection and disease in allogeneic stem cell transplant recipients. The Infectious Diseases Working Party of the European Group for Blood and Marrow Transplantation.** Blood. 2001;97(2):388-92. [PMID: 11154213](https://pubmed.ncbi.nlm.nih.gov/11154213/)

## 10. Antiviral Resistance (UL97, UL54, UL56) · 내성
_Model use: Resistant-fraction dynamics (`FK_A`, `RESBLTV`, fitness `FIT_A`/`FIT_B`), UL56 C325Y, cross-resistance._

57. Chou S. **Cytomegalovirus UL97 mutations in the era of ganciclovir and maribavir.** Rev Med Virol. 2008;18(4):233-46. [PMID: 18383425](https://pubmed.ncbi.nlm.nih.gov/18383425/)
58. Lurain NS, Chou S. **Antiviral drug resistance of human cytomegalovirus.** Clin Microbiol Rev. 2010;23(4):689-712. [PMID: 20930070](https://pubmed.ncbi.nlm.nih.gov/20930070/)
59. Chou S, Watanabe J. **Ganciclovir and maribavir cross-resistance revisited: Relative drug susceptibilities of canonical cytomegalovirus mutants.** Antiviral Res. 2024;222:105792. [PMID: 38163624](https://pubmed.ncbi.nlm.nih.gov/38163624/)
60. Chou S. **Rapid In Vitro Evolution of Human Cytomegalovirus UL56 Mutations That Confer Letermovir Resistance.** Antimicrob Agents Chemother. 2015;59(10):6588-93. [PMID: 26259791](https://pubmed.ncbi.nlm.nih.gov/26259791/)
61. Chou S, Kleiboeker S. **Relative frequency of cytomegalovirus UL56 gene mutations detected in genotypic letermovir resistance testing.** Antiviral Res. 2022;207:105422. [PMID: 36170912](https://pubmed.ncbi.nlm.nih.gov/36170912/)
62. Chou S. **A third component of the human cytomegalovirus terminase complex is involved in letermovir resistance.** Antiviral Res. 2017;148:1-4. [PMID: 29107686](https://pubmed.ncbi.nlm.nih.gov/29107686/)
63. Perchetti GA, Biernacki MA, Xie H, et al. **Cytomegalovirus breakthrough and resistance during letermovir prophylaxis.** Bone Marrow Transplant. 2023;58(4):430-436. [PMID: 36693927](https://pubmed.ncbi.nlm.nih.gov/36693927/)
64. Chou S, Alain S, Cervera C, et al. **Drug Resistance Assessed in a Phase 3 Clinical Trial of Maribavir Therapy for Refractory or Resistant Cytomegalovirus Infection in Transplant Recipients.** J Infect Dis. 2024;229(2):413-421. [PMID: 37506264](https://pubmed.ncbi.nlm.nih.gov/37506264/)
65. Chou S, Marousek G, Boivin G, et al. **Recombinant phenotyping of cytomegalovirus sequence variants detected after 200 or 100 days of valganciclovir prophylaxis.** Transplantation. 2010;90(12):1409-13. [PMID: 21030903](https://pubmed.ncbi.nlm.nih.gov/21030903/)
66. Hantz S, Garnier-Geoffroy F, Mazeron MC, et al. **Drug-resistant cytomegalovirus in transplant recipients: a French cohort study.** J Antimicrob Chemother. 2010;65(12):2628-40. [PMID: 20961907](https://pubmed.ncbi.nlm.nih.gov/20961907/)

## 11. Myelosuppression & Neutropenia · 골수억제·호중구감소
_Model use: Friberg transit-compartment chain (`GAM`, `EMAXMYE`), valganciclovir + MMF additive neutropenia (`EMPA`), G-CSF._

67. Friberg LE, Henningsson A, Maas H, et al. **Model of chemotherapy-induced myelosuppression with parameter consistency across drugs.** J Clin Oncol. 2002;20(24):4713-21. [PMID: 12488418](https://pubmed.ncbi.nlm.nih.gov/12488418/)
68. Friberg LE, Karlsson MO. **Mechanistic models for myelosuppression.** Invest New Drugs. 2003;21(2):183-94. [PMID: 12889739](https://pubmed.ncbi.nlm.nih.gov/12889739/)
69. Brum S, Nolasco F, Sousa J, et al. **Leukopenia in kidney transplant patients with the association of valganciclovir and mycophenolate mofetil.** Transplant Proc. 2008;40(3):752-4. [PMID: 18455007](https://pubmed.ncbi.nlm.nih.gov/18455007/)
70. Brar S, Berry R, Raval AD, et al. **Outcomes among CMV-mismatched and highly sensitized kidney transplants recipients who develop neutropenia.** Clin Transplant. 2022;36(4):e14583. [PMID: 34984735](https://pubmed.ncbi.nlm.nih.gov/34984735/)

## 12. Prophylaxis Trials · 예방요법 임상시험
_Model use: Calibration of DNAemia/disease incidence under prophylaxis scenarios (100 vs 200 d VGC, letermovir)._

71. Gane E, Saliba F, Valdecasas GJ, et al. **Randomised trial of efficacy and safety of oral ganciclovir in the prevention of cytomegalovirus disease in liver-transplant recipients. The Oral Ganciclovir International Transplantation Study Group [corrected].** Lancet. 1997;350(9093):1729-33. [PMID: 9413463](https://pubmed.ncbi.nlm.nih.gov/9413463/)
72. Lowance D, Neumayer HH, Legendre CM, et al. **Valacyclovir for the prevention of cytomegalovirus disease after renal transplantation. International Valacyclovir Cytomegalovirus Prophylaxis Transplantation Study Group.** N Engl J Med. 1999;340(19):1462-70. [PMID: 10320384](https://pubmed.ncbi.nlm.nih.gov/10320384/)
73. Paya C, Humar A, Dominguez E, et al. **Efficacy and safety of valganciclovir vs. oral ganciclovir for prevention of cytomegalovirus disease in solid organ transplant recipients.** Am J Transplant. 2004;4(4):611-20. [PMID: 15023154](https://pubmed.ncbi.nlm.nih.gov/15023154/)
74. Humar A, Lebranchu Y, Vincenti F, et al. **The efficacy and safety of 200 days valganciclovir cytomegalovirus prophylaxis in high-risk kidney transplant recipients.** Am J Transplant. 2010;10(5):1228-37. [PMID: 20353469](https://pubmed.ncbi.nlm.nih.gov/20353469/)
75. Limaye AP, Budde K, Humar A, et al. **Letermovir vs Valganciclovir for Prophylaxis of Cytomegalovirus in High-Risk Kidney Transplant Recipients: A Randomized Clinical Trial.** JAMA. 2023;330(1):33-42. [PMID: 37279999](https://pubmed.ncbi.nlm.nih.gov/37279999/)
76. Florescu DF, Qiu F, Schmidt CM, et al. **A direct and indirect comparison meta-analysis on the efficacy of cytomegalovirus preventive strategies in solid organ transplant.** Clin Infect Dis. 2014;58(6):785-803. [PMID: 24385444](https://pubmed.ncbi.nlm.nih.gov/24385444/)
77. Vernooij RW, Michael M, Ladhani M, et al. **Antiviral medications for preventing cytomegalovirus disease in solid organ transplant recipients.** Cochrane Database Syst Rev. 2024;5(5):CD003774. [PMID: 38700045](https://pubmed.ncbi.nlm.nih.gov/38700045/)

## 13. Pre-emptive Therapy Trials · 선제치료 임상시험
_Model use: Surveillance interval, treatment threshold and preemptive-scenario calibration._

78. Khoury JA, Storch GA, Bohl DL, et al. **Prophylactic versus preemptive oral valganciclovir for the management of cytomegalovirus infection in adult renal transplant recipients.** Am J Transplant. 2006;6(9):2134-43. [PMID: 16780548](https://pubmed.ncbi.nlm.nih.gov/16780548/)
79. Witzke O, Hauser IA, Bartels M, et al. **Valganciclovir prophylaxis versus preemptive therapy in cytomegalovirus-positive renal allograft recipients: 1-year results of a randomized clinical trial.** Transplantation. 2012;93(1):61-8. [PMID: 22094954](https://pubmed.ncbi.nlm.nih.gov/22094954/)
80. Reischig T, Vlas T, Kacer M, et al. **A Randomized Trial of Valganciclovir Prophylaxis Versus Preemptive Therapy in Kidney Transplant Recipients.** J Am Soc Nephrol. 2023;34(5):920-934. [PMID: 36749127](https://pubmed.ncbi.nlm.nih.gov/36749127/)
81. Singh N, Winston DJ, Razonable RR, et al. **Effect of Preemptive Therapy vs Antiviral Prophylaxis on Cytomegalovirus Disease in Seronegative Liver Transplant Recipients With Seropositive Donors: A Randomized Clinical Trial.** JAMA. 2020;323(14):1378-1387. [PMID: 32286644](https://pubmed.ncbi.nlm.nih.gov/32286644/)
82. Hasegawa J, Hatakeyama S, Wakai S, et al. **Preemptive anti-cytomegalovirus therapy in high-risk (donor-positive, recipient-negative cytomegalovirus serostatus) kidney transplant recipients.** Int J Infect Dis. 2017;65:50-56. [PMID: 28986314](https://pubmed.ncbi.nlm.nih.gov/28986314/)

## 14. Late-onset CMV after Prophylaxis · 후기발현 CMV
_Model use: Post-prophylaxis rebound and antigen-driven T-cell priming (`KAG`)._

83. Arthurs SK, Eid AJ, Pedersen RA, et al. **Delayed-onset primary cytomegalovirus disease and the risk of allograft failure and mortality after kidney transplantation.** Clin Infect Dis. 2008;46(6):840-6. [PMID: 18260785](https://pubmed.ncbi.nlm.nih.gov/18260785/)
84. Limaye AP, Crespo M, Kamar N, et al. **Cytomegalovirus (CMV)-Specific Cell-Mediated Immunity for Prediction of Postprophylaxis CMV Disease in a Phase 3 Trial of Letermovir Versus Valganciclovir Prophylaxis in Donor CMV-Seropositive/Recipient CMV-Seronegative Kidney Transplant Recipients.** Clin Infect Dis. 2026;82(2):e316-e324. [PMID: 41321121](https://pubmed.ncbi.nlm.nih.gov/41321121/)
85. Zamora D, Duke ER, Xie H, et al. **Cytomegalovirus-specific T-cell reconstitution following letermovir prophylaxis after hematopoietic cell transplantation.** Blood. 2021;138(1):34-43. [PMID: 33657225](https://pubmed.ncbi.nlm.nih.gov/33657225/)

## 15. Indirect Effects: Rejection, Graft Loss, Mortality · 간접효과
_Model use: Hazard terms `H0REJ`, `CREJV`, `CREJIS`, graft-survival endpoint._

86. Sagedal S, Hartmann A, Nordal KP, et al. **Impact of early cytomegalovirus infection and disease on long-term recipient and kidney graft survival.** Kidney Int. 2004;66(1):329-37. [PMID: 15200441](https://pubmed.ncbi.nlm.nih.gov/15200441/)
87. Smedbråten YV, Sagedal S, Leivestad T, et al. **The impact of early cytomegalovirus infection after kidney transplantation on long-term graft and patient survival.** Clin Transplant. 2014;28(1):120-6. [PMID: 24351078](https://pubmed.ncbi.nlm.nih.gov/24351078/)
88. Freeman RB Jr. **The 'indirect' effects of cytomegalovirus infection.** Am J Transplant. 2009;9(11):2453-8. [PMID: 19843027](https://pubmed.ncbi.nlm.nih.gov/19843027/)

## 16. CMV-specific T-cell Monitoring · CMV 특이 T세포 감시
_Model use: Immune-guided stopping rules and E8 protection threshold._

89. Kumar D, Chernenko S, Moussa G, et al. **Cell-mediated immunity to predict cytomegalovirus disease in high-risk solid organ transplant recipients.** Am J Transplant. 2009;9(5):1214-22. [PMID: 19422346](https://pubmed.ncbi.nlm.nih.gov/19422346/)
90. Manuel O, Husain S, Kumar D, et al. **Assessment of cytomegalovirus-specific cell-mediated immunity for the prediction of cytomegalovirus disease in high-risk solid-organ transplant recipients: a multicenter cohort study.** Clin Infect Dis. 2013;56(6):817-24. [PMID: 23196955](https://pubmed.ncbi.nlm.nih.gov/23196955/)
91. Manuel O, Laager M, Hirzel C, et al. **Immune Monitoring-Guided Versus Fixed Duration of Antiviral Prophylaxis Against Cytomegalovirus in Solid-Organ Transplant Recipients: A Multicenter, Randomized Clinical Trial.** Clin Infect Dis. 2024;78(2):312-323. [PMID: 37738676](https://pubmed.ncbi.nlm.nih.gov/37738676/)
92. Zavaglio F, Rivela F, Cassaniti I, et al. **ELISPOT assays with pp65 peptides or whole HCMV antigen are reliable predictors of immune control of HCMV infection in seropositive kidney transplant recipients.** J Med Virol. 2023;95(2):e28507. [PMID: 36655741](https://pubmed.ncbi.nlm.nih.gov/36655741/)

## 17. Adoptive T Cells & CMV Immunoglobulin · 입양 T세포·면역글로불린
_Model use: `ACT` and `CMVIG` inputs._

93. Walter EA, Greenberg PD, Gilbert MJ, et al. **Reconstitution of cellular immunity against cytomegalovirus in recipients of allogeneic bone marrow by transfer of T-cell clones from the donor.** N Engl J Med. 1995;333(16):1038-44. [PMID: 7675046](https://pubmed.ncbi.nlm.nih.gov/7675046/)
94. Smith C, Beagley L, Rehan S, et al. **Autologous Adoptive T-cell Therapy for Recurrent or Drug-resistant Cytomegalovirus Complications in Solid Organ Transplant Recipients: A Single-arm Open-label Phase I Clinical Trial.** Clin Infect Dis. 2019;68(4):632-640. [PMID: 29982441](https://pubmed.ncbi.nlm.nih.gov/29982441/)
95. Snydman DR, Werner BG, Heinze-Lacey B, et al. **Use of cytomegalovirus immune globulin to prevent cytomegalovirus disease in renal-transplant recipients.** N Engl J Med. 1987;317(17):1049-54. [PMID: 2821397](https://pubmed.ncbi.nlm.nih.gov/2821397/)
96. Immohr MB, Akhyari P, Böttger C, et al. **Cytomegalovirus mismatch after heart transplantation: Impact of antiviral prophylaxis and intravenous hyperimmune globulin.** Immun Inflamm Dis. 2021;9(4):1554-1562. [PMID: 34525263](https://pubmed.ncbi.nlm.nih.gov/34525263/)

## 18. Modelling Methodology · 모델링 방법론
_Model use: Target-cell-limited viral dynamics, critical efficacy concept, mrgsolve implementation, population PK/PD._

97. Perelson AS, Neumann AU, Markowitz M, et al. **HIV-1 dynamics in vivo: virion clearance rate, infected cell life-span, and viral generation time.** Science. 1996;271(5255):1582-6. [PMID: 8599114](https://pubmed.ncbi.nlm.nih.gov/8599114/)
98. Elmokadem A, Riggs MM, Baron KT. **Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial.** CPT Pharmacometrics Syst Pharmacol. 2019;8(12):883-893. [PMID: 31652028](https://pubmed.ncbi.nlm.nih.gov/31652028/)
99. Sun K, Jomphe C, Gosselin NH, et al. **Population Pharmacokinetics and Exposure-Response Relationships of Maribavir in Transplant Recipients With First Episode or Refractory Cytomegalovirus.** CPT Pharmacometrics Syst Pharmacol. 2025;14(8):1346-1358. [PMID: 40614126](https://pubmed.ncbi.nlm.nih.gov/40614126/)
---

## 인용 위치 (where these are used in the model)

| 모델 구성요소 | 근거 섹션 |
|---|---|
| `DBL0` 1.2 d · `THALFTX` 2.4 d → `KPROD`, e\* = 0.667 | 2, 18 |
| 잠복 저장소 · `KREACT`·`AREACT` 재활성화 항 | 3 |
| `KE8`·`E8MAX`·`KMEM` → E8\* = 4.81 /µL (역치 2) | 4, 16 |
| `KAG` 항원 의존 증식 = 후기발현 CMV의 기전 | 4, 14 |
| `ISI` 가중치 · ATG·mTORi 항 | 5 |
| `FVGCV`·`CLGCV`·`FRENGCV`·`KPHOS`·`EC50GTP` | 6 |
| `FULTV`·`EC50LTV`·`DDITLTV` 2.4배 상호작용 | 7 |
| `KIMBVK` (pUL97 활성화 차단 = 길항작용) | 8 |
| `EC50FOS`·`AFOS`·`FMG` · 시도포비어 `KPPCDV` | 9 |
| `FK_A` 0.125 · `RESBLTV` 3000 · `FIT_A`·`FIT_B` | 10 |
| `GAM`·`EMAXMYE`·`EMPA`·`KGCSF` (Friberg 사슬) | 11 |
| 예방요법 시나리오 보정 (VGC 100/200 d, 레테르모비르) | 12 |
| 감시간격 시계 2^(Δt/1.2 d) · 선제치료 역치 | 2, 13 |
| `H0REJ`·`CREJV`·`CREJIS` · 이식편 생존 | 15 |
| `ACT`·`CMVIG` 입력 | 17 |
| 모델 구조 · 임계효능 개념 · 검증 방법론 | 18 |
