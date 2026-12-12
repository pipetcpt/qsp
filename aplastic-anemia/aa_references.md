# Aplastic Anemia QSP Model — References (v2)

> Rebuilt 2026-12-12. Every PMID below was fetched from PubMed E-utilities and its title checked
> (`python3 scripts/validate_refs.py aplastic-anemia/aa_references.md`). v1 listed 41 references; 31 PMIDs pointed to
> unrelated papers and about 10 entries could not be found in PubMed at all. The note after each entry says what the
> model or the validation suite (`aa_validation.R`, check IDs) uses it for.

## 1. Pathophysiology and immunology

1. Young NS. "Aplastic Anemia." *N Engl J Med.* 2018;379(17):1643-1656. — overview
   https://pubmed.ncbi.nlm.nih.gov/30354958/

2. Young NS, Calado RT, Scheinberg P. "Current concepts in the pathophysiology and treatment of aplastic anemia." *Blood.* 2006;108(8):2509-19. — overview
   https://pubmed.ncbi.nlm.nih.gov/16778145/

3. Zeng Y, Katsanis E. "The complex pathophysiology of acquired aplastic anaemia." *Clin Exp Immunol.* 2015;180(3):361-70. — IFN-γ, Fas, cytotoxic T cells
   https://pubmed.ncbi.nlm.nih.gov/25683099/

4. Solomou EE, Rezvani K, Mielke S, et al. "Deficient CD4+ CD25+ FOXP3+ T regulatory cells in acquired aplastic anemia." *Blood.* 2007;110(5):1603-6. — Treg ~half of healthy at diagnosis (R_DX)
   https://pubmed.ncbi.nlm.nih.gov/17463169/

5. Kordasti S, Costantini B, Seidl T, et al. "Deep phenotyping of Tregs identifies an immune signature for idiopathic aplastic anemia and predicts response to treatment." *Blood.* 2016;128(9):1193-205. — Treg subsets predict IST response
   https://pubmed.ncbi.nlm.nih.gov/27281795/

6. Sloand E, Kim S, Maciejewski JP, et al. "Intracellular interferon-gamma in circulating and marrow T cells detected by flow cytometry and the response to immunosuppressive therapy in patients with aplastic anemia." *Blood.* 2002;100(4):1185-91. — IFN-γ+ T cells and IST response
   https://pubmed.ncbi.nlm.nih.gov/12149196/

7. Alvarado LJ, Huntsman HD, Cheng H, et al. "Eltrombopag maintains human hematopoietic stem and progenitor cells under inflammatory conditions mediated by IFN-γ." *Blood.* 2019;133(19):2043-2055. — IFN-γ blocks TPO signalling; eltrombopag bypasses it (EM_EPH route)
   https://pubmed.ncbi.nlm.nih.gov/30803992/

8. Winkler IG, Barbier V, Wadley R, et al. "Positioning of bone marrow hematopoietic and stromal cells relative to blood flow in vivo: serially reconstituting hematopoietic stem cells reside in distinct nonperfused niches." *Blood.* 2010;116(3):375-85. — marrow niche and stem-cell positioning
   https://pubmed.ncbi.nlm.nih.gov/20393133/

## 2. Diagnosis and severity

9. Camitta BM, Rappeport JM, Parkman R, et al. "Selection of patients for bone marrow transplantation in severe aplastic anemia." *Blood.* 1975;45(3):355-63. — Camitta severity criteria
   https://pubmed.ncbi.nlm.nih.gov/1090310/

10. Killick SB, Bown N, Cavenagh J, et al. "Guidelines for the diagnosis and management of adult aplastic anaemia." *Br J Haematol.* 2016;172(2):187-207. — BSH guideline: severity, CsA targets, supportive care
   https://pubmed.ncbi.nlm.nih.gov/26568159/

11. Dezern AE, Brodsky RA. "Clinical management of aplastic anemia." *Expert Rev Hematol.* 2011;4(2):221-30. — clinical management review
   https://pubmed.ncbi.nlm.nih.gov/21495931/

## 3. Immunosuppressive therapy: trials and long-term outcome

12. Scheinberg P, Nunez O, Weinstein B, et al. "Horse versus rabbit antithymocyte globulin in acquired aplastic anemia." *N Engl J Med.* 2011;365(5):430-8. — E1-E3: hATG 68 % vs rATG 37 %; 3-year survival
   https://pubmed.ncbi.nlm.nih.gov/21812672/

13. Rosenfeld S, Follmann D, Nunez O, et al. "Antithymocyte globulin and cyclosporine for severe aplastic anemia: association between hematologic response and long-term outcome." *JAMA.* 2003;289(9):1130-5. — E4, E14: response 60/61/58 %, survival, clonal evolution
   https://pubmed.ncbi.nlm.nih.gov/12622583/

14. Frickhofen N, Kaltwasser JP, Schrezenmeier H, et al. "Treatment of aplastic anemia with antilymphocyte globulin and methylprednisolone with or without cyclosporine. The German Aplastic Anemia Study Group." *N Engl J Med.* 1991;324(19):1297-304. — E5, E6: ATG with/without CsA; relapse 10/52
   https://pubmed.ncbi.nlm.nih.gov/2017225/

15. Marsh J, Schrezenmeier H, Marin P, et al. "Prospective randomized multicenter study comparing cyclosporin alone versus the combination of antithymocyte globulin and cyclosporin for treatment of patients with nonsevere aplastic anemia: a report from the European Blood and Marrow Transplant (EBMT) Severe Aplastic Anaemia Working Party." *Blood.* 1999;93(7):2191-5. — E8: CsA vs ATG + CsA in non-severe AA
   https://pubmed.ncbi.nlm.nih.gov/10090926/

16. Tichelli A, Schrezenmeier H, Socié G, et al. "A randomized controlled study in patients with newly diagnosed severe aplastic anemia receiving antithymocyte globulin (ATG), cyclosporine, with or without G-CSF: a study of the SAA Working Party of the European Group for Blood and Marrow Transplantation." *Blood.* 2011;117(17):4434-41. — E9, E10: G-CSF has no effect on response or survival
   https://pubmed.ncbi.nlm.nih.gov/21233311/

17. Führer M, Rampf U, Baumann I, et al. "Immunosuppressive therapy for aplastic anemia in children: a more severe disease predicts better survival." *Blood.* 2005;106(6):2102-4. — children: more severe disease predicts better survival
   https://pubmed.ncbi.nlm.nih.gov/15933058/

18. Scheinberg P, Wu CO, Nunez O, et al. "Predicting response to immunosuppressive therapy and survival in severe aplastic anaemia." *Br J Haematol.* 2009;144(2):206-16. — predictors of IST response
   https://pubmed.ncbi.nlm.nih.gov/19036108/

19. Saracco P, Quarello P, Iori AP, et al. "Cyclosporin A response and dependence in children with acquired aplastic anaemia: a multicentre retrospective study with long-term observation follow-up." *Br J Haematol.* 2008;140(2):197-205. — E7: CsA dependence and tapering
   https://pubmed.ncbi.nlm.nih.gov/18173756/

20. Locasciulli A, Oneto R, Bacigalupo A, et al. "Outcome of patients with acquired aplastic anemia given first line bone marrow transplantation or immunosuppressive treatment in the last decade: a report from the European Group for Blood and Marrow Transplantation (EBMT)." *Haematologica.* 2007;92(1):11-8. — G3, G4: BMT vs IST, 10-year survival
   https://pubmed.ncbi.nlm.nih.gov/17229630/

## 4. ATG pharmacology

21. Feng X, Scheinberg P, Biancotto A, et al. "In vivo effects of horse and rabbit antithymocyte globulin in patients with severe aplastic anemia." *Haematologica.* 2014;99(9):1433-40. — C3: rATG binds ~1 month vs hATG ~2 weeks; deeper CD4 depletion
   https://pubmed.ncbi.nlm.nih.gov/24907357/

22. Feng X, Kajigaya S, Solomou EE, et al. "Rabbit ATG but not horse ATG promotes expansion of functional CD4+CD25highFOXP3+ regulatory T cells in vitro." *Blood.* 2008;111(7):3675-83. — rATG expands Treg in vitro (counter-evidence to the Treg hypothesis)
   https://pubmed.ncbi.nlm.nih.gov/18250226/

23. Pool ES, Pothast CR, Gennesse SM, et al. "Selective lymphodepletion underlies the efficacy of horse anti-thymocyte globulin-based immunosuppressive therapy in aplastic anemia." *Haematologica.* 2026;111(7):2353-2365. — hATG exposure variability and earlier recovery; selective depletion
   https://pubmed.ncbi.nlm.nih.gov/41609027/

## 5. Eltrombopag

24. Townsley DM, Scheinberg P, Winkler T, et al. "Eltrombopag Added to Standard Immunosuppression for Aplastic Anemia." *N Engl J Med.* 2017;376(16):1540-1550. — F1-F3: cohort 1/3 ORR 80/94 %, CR 33/58 %
   https://pubmed.ncbi.nlm.nih.gov/28423296/

25. Peffault de Latour R, Kulasekararaj A, Iacobelli S, et al. "Eltrombopag Added to Immunosuppression in Severe Aplastic Anemia." *N Engl J Med.* 2022;386(1):11-23. — F4-F6: RACE ORR 41 vs 68 %, CR3 10 vs 22 %, time to response
   https://pubmed.ncbi.nlm.nih.gov/34986284/

26. Risitano AM, Iacobelli S, Kulasekararaj A, et al. "Eltrombopag Added to Standard Immunosuppressive Treatment as Front-Line Therapy for Severe Aplastic Anemia: Long-Term Outcomes of the Phase-3 Randomized Superiority EBMT-SAAWP RACE Study." *Am J Hematol.* 2026;101(10):2520-2532. — F7-F9: RACE 2-year CR 35 vs 62 %, OS 86 vs 91 %
   https://pubmed.ncbi.nlm.nih.gov/42472670/

27. Olnes MJ, Scheinberg P, Calvo KR, et al. "Eltrombopag and improved hematopoiesis in refractory aplastic anemia." *N Engl J Med.* 2012;367(1):11-9. — F10: refractory SAA 44 %
   https://pubmed.ncbi.nlm.nih.gov/22762314/

28. Desmond R, Townsley DM, Dumitriu B, et al. "Eltrombopag restores trilineage hematopoiesis in refractory severe aplastic anemia that can be sustained on discontinuation of drug." *Blood.* 2014;123(12):1818-25. — F10: refractory SAA 40 %; clonal evolution on eltrombopag
   https://pubmed.ncbi.nlm.nih.gov/24345753/

29. Winkler T, Fan X, Cooper J, et al. "Treatment optimization and genomic outcomes in refractory severe aplastic anemia treated with eltrombopag." *Blood.* 2019;133(24):2575-2585. — refractory SAA dose optimisation and genomics
   https://pubmed.ncbi.nlm.nih.gov/30992268/

30. Groarke EM, Patel BA, Gutierrez-Rodrigues F, et al. "Eltrombopag added to immunosuppression for children with treatment-naïve severe aplastic anaemia." *Br J Haematol.* 2021;192(3):605-614. — children: no benefit of eltrombopag add-on
   https://pubmed.ncbi.nlm.nih.gov/33410523/

31. Farrell C, Hayes SC, Wire M, et al. "Population pharmacokinetic/pharmacodynamic modelling of eltrombopag in healthy volunteers and subjects with chronic liver disease." *Br J Clin Pharmacol.* 2014;77(3):532-44. — C6-C7: eltrombopag population PK/PD
   https://pubmed.ncbi.nlm.nih.gov/24117976/

## 6. Transplantation

32. Camitta BM, Thomas ED, Nathan DG, et al. "Severe aplastic anemia: a prospective study of the effect of early marrow transplantation on acute mortality." *Blood.* 1976;48(1):63-70. — G1: untreated (supportive care) mortality; early BMT
   https://pubmed.ncbi.nlm.nih.gov/779871/

33. Bacigalupo A, Socié G, Hamladji RM, et al. "Current outcome of HLA identical sibling versus unrelated donor transplants in severe aplastic anemia: an EBMT analysis." *Haematologica.* 2015;100(5):696-702. — sibling vs unrelated donor outcome
   https://pubmed.ncbi.nlm.nih.gov/25616576/

34. Dufour C, Veys P, Carraro E, et al. "Similar outcome of upfront-unrelated and matched sibling stem cell transplantation in idiopathic paediatric aplastic anaemia. A study on behalf of the UK Paediatric BMT Working Party, Paediatric Diseases Working Party and Severe Aplastic Anaemia Working Party of EBMT." *Br J Haematol.* 2015;171(4):585-94. — paediatric upfront unrelated vs sibling transplant
   https://pubmed.ncbi.nlm.nih.gov/26223288/

## 7. PNH clones, clonal evolution and telomeres

35. Sugimori C, Chuhjo T, Feng X, et al. "Minor population of CD55-CD59- blood cells predicts response to immunosuppressive therapy and prognosis in patients with aplastic anemia." *Blood.* 2006;107(4):1308-14. — E11: PNH+ 91 % vs PNH- 48 % response
   https://pubmed.ncbi.nlm.nih.gov/16179371/

36. Risitano AM, Rotoli B. "Paroxysmal nocturnal hemoglobinuria: pathophysiology, natural history and treatment options in the era of biological agents." *Biologics.* 2008;2(2):205-22. — PNH pathophysiology
   https://pubmed.ncbi.nlm.nih.gov/19707355/

37. Socié G, Mary JY, de Gramont A, et al. "Paroxysmal nocturnal haemoglobinuria: long-term follow-up and prognostic factors. French Society of Haematology." *Lancet.* 1996;348(9027):573-7. — PNH natural history
   https://pubmed.ncbi.nlm.nih.gov/8774569/

38. Yoshizato T, Dumitriu B, Hosokawa K, et al. "Somatic Mutations and Clonal Hematopoiesis in Aplastic Anemia." *N Engl J Med.* 2015;373(1):35-47. — somatic mutations and clonal haematopoiesis in AA
   https://pubmed.ncbi.nlm.nih.gov/26132940/

39. Scheinberg P, Cooper JN, Sloand EM, et al. "Association of telomere length of peripheral blood leukocytes with hematopoietic relapse, malignant transformation, and survival in severe aplastic anemia." *JAMA.* 2010;304(12):1358-64. — E12-E13: telomere quartile, relapse and clonal evolution 24.5 vs 8.4 %
   https://pubmed.ncbi.nlm.nih.gov/20858879/

40. Dumitriu B, Feng X, Townsley DM, et al. "Telomere attrition and candidate gene mutations preceding monosomy 7 in aplastic anemia." *Blood.* 2015;125(4):706-9. — telomere attrition before monosomy 7
   https://pubmed.ncbi.nlm.nih.gov/25406353/

41. Calado RT, Young NS. "Telomere diseases." *N Engl J Med.* 2009;361(24):2353-65. — telomere diseases
   https://pubmed.ncbi.nlm.nih.gov/20007561/

42. Calado RT, Yewdell WT, Wilkerson KL, et al. "Sex hormones, acting on the TERT gene, increase telomerase activity in human primary hematopoietic cells." *Blood.* 2009;114(11):2236-43. — androgens act on TERT
   https://pubmed.ncbi.nlm.nih.gov/19561322/

43. Townsley DM, Dumitriu B, Liu D, et al. "Danazol Treatment for Telomere Diseases." *N Engl J Med.* 2016;374(20):1922-31. — G5: danazol +386 bp telomere at 24 months
   https://pubmed.ncbi.nlm.nih.gov/27192671/

## 8. Refractory disease

44. Marsh JC, Kulasekararaj AG. "Management of the refractory aplastic anemia patient: what are the options?." *Hematology Am Soc Hematol Educ Program.* 2013;2013():87-94. — options in refractory AA
   https://pubmed.ncbi.nlm.nih.gov/24319168/

## 9. Haematopoiesis modelling

45. Friberg LE, Henningsson A, Maas H, et al. "Model of chemotherapy-induced myelosuppression with parameter consistency across drugs." *J Clin Oncol.* 2002;20(24):4713-21. — transit-chain myelosuppression model (lineage chains)
   https://pubmed.ncbi.nlm.nih.gov/12488418/

46. Quartino AL, Karlsson MO, Lindman H, et al. "Characterization of endogenous G-CSF and the inverse correlation to chemotherapy-induced neutropenia in patients with breast cancer using population modeling." *Pharm Res.* 2014;31(12):3390-403. — endogenous G-CSF feedback
   https://pubmed.ncbi.nlm.nih.gov/24919931/

47. Colijn C, Mackey MC. "A mathematical model of hematopoiesis: II. Cyclical neutropenia." *J Theor Biol.* 2005;237(2):133-46. — haematopoiesis model with feedback
   https://pubmed.ncbi.nlm.nih.gov/15975606/

## Non-PubMed sources

- ATGAM (lymphocyte immune globulin, anti-thymocyte globulin [equine]) US prescribing information — plasma half-life 5.7 d (C1).
- Thymoglobulin US prescribing information — rabbit IgG kinetics.
- Neoral (ciclosporin) US prescribing information — clearance, half-life, absorption (C4, C5).
- Promacta (eltrombopag) US prescribing information — t1/2 21-32 h, ITP AUC 168 ug.h/mL at 75 mg, East Asian exposure (C6-C8).
- Neupogen (filgrastim) and danazol US prescribing information (C9, C10).
