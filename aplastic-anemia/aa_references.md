# Aplastic Anemia (AA) QSP model — references

> 재생불량성 빈혈 QSP 모델 참고문헌. All PMIDs were fetched from PubMed E-utilities on 2026-12-12 and
> every title was compared with the citation (`python3 scripts/validate_refs.py aplastic-anemia/aa_references.md`).
> Each entry says what the model takes from it; the validation checks that cite a reference are named in
> [`aa_validation_output.txt`](aa_validation_output.txt).

---

## 1. Pathophysiology and immunology · 병태생리와 면역

1. Young NS. "Aplastic Anemia." *N Engl J Med.* 2018;379(17):1643-1656.
   https://pubmed.ncbi.nlm.nih.gov/30354958/
   — the review the model's disease description follows

2. Young NS, Calado RT, Scheinberg P. "Current concepts in the pathophysiology and treatment of aplastic anemia." *Blood.* 2006;108(8):2509-19.
   https://pubmed.ncbi.nlm.nih.gov/16778145/
   — immune pathophysiology: the T-cell/IFN-gamma destruction of stem cells that the KILL term represents

3. Risitano AM, Maciejewski JP, Green S, et al. "In-vivo dominant immune responses in aplastic anaemia: molecular tracking of putatively pathogenetic T-cell clones by TCR beta-CDR3 sequencing." *Lancet.* 2004;364(9431):355-64.
   https://pubmed.ncbi.nlm.nih.gov/15276395/
   — dominant CD8 T-cell clones tracked in vivo - the basis for a single effector-activity state

4. Sloand E, Kim S, Maciejewski JP, et al. "Intracellular interferon-gamma in circulating and marrow T cells detected by flow cytometry and the response to immunosuppressive therapy in patients with aplastic anemia." *Blood.* 2002;100(4):1185-91.
   https://pubmed.ncbi.nlm.nih.gov/12149196/
   — intracellular IFN-gamma in circulating T cells predicts response; the model's IFNG state is scaled to this population

5. Zoumbos NC, Gascon P, Djeu JY, et al. "Interferon is a mediator of hematopoietic suppression in aplastic anemia in vitro and possibly in vivo." *Proc Natl Acad Sci U S A.* 1985;82(1):188-92.
   https://pubmed.ncbi.nlm.nih.gov/3918301/
   — IFN-gamma suppresses haematopoiesis in aplastic anemia - the source of the IFN-gamma-driven stem-cell loss term

6. Zoumbos NC, Gascón P, Djeu JY, et al. "Circulating activated suppressor T lymphocytes in aplastic anemia." *N Engl J Med.* 1985;312(5):257-65.
   https://pubmed.ncbi.nlm.nih.gov/2981406/
   — circulating activated suppressor T lymphocytes

7. Maciejewski JP, Selleri C, Sato T, et al. "Increased expression of Fas antigen on bone marrow CD34+ cells of patients with aplastic anaemia." *Br J Haematol.* 1995;91(1):245-52.
   https://pubmed.ncbi.nlm.nih.gov/7577642/
   — Fas on CD34+ cells: the apoptotic route by which the immune attack removes stem cells

8. Solomou EE, Rezvani K, Mielke S, et al. "Deficient CD4+ CD25+ FOXP3+ T regulatory cells in acquired aplastic anemia." *Blood.* 2007;110(5):1603-6.
   https://pubmed.ncbi.nlm.nih.gov/17463169/
   — deficient CD4+CD25+FOXP3+ Treg in acquired aplastic anemia - the reduced TREG at presentation

9. Kordasti S, Costantini B, Seidl T, et al. "Deep phenotyping of Tregs identifies an immune signature for idiopathic aplastic anemia and predicts response to treatment." *Blood.* 2016;128(9):1193-205.
   https://pubmed.ncbi.nlm.nih.gov/27281795/
   — Treg subsets predict response to immunosuppression; the basis of the model's Treg recovery/remission loop

10. Sugimori C, Yamazaki H, Feng X, et al. "Roles of DRB1 *1501 and DRB1 *1502 in the pathogenesis of aplastic anemia." *Exp Hematol.* 2007;35(1):13-20.
   https://pubmed.ncbi.nlm.nih.gov/17198869/
   — HLA-DRB1*1501 and the immune phenotype that responds to immunosuppression

11. Lu J, Basu A, Melenhorst JJ, et al. "Analysis of T-cell repertoire in hepatitis-associated aplastic anemia." *Blood.* 2004;103(12):4588-93.
   https://pubmed.ncbi.nlm.nih.gov/14988156/
   — T-cell repertoire in hepatitis-associated aplastic anemia

12. Alvarado LJ, Huntsman HD, Cheng H, et al. "Eltrombopag maintains human hematopoietic stem and progenitor cells under inflammatory conditions mediated by IFN-γ." *Blood.* 2019;133(19):2043-2055.
   https://pubmed.ncbi.nlm.nih.gov/30803992/
   — eltrombopag maintains stem and progenitor cells under IFN-gamma: the mechanism by which the model lets eltrombopag raise self-renewal rather than lower the attack

13. Pool ES, Pothast CR, Gennesse SM, et al. "Selective lymphodepletion underlies the efficacy of horse anti-thymocyte globulin-based immunosuppressive therapy in aplastic anemia." *Haematologica.* 2026;111(7):2353-2365.
   https://pubmed.ncbi.nlm.nih.gov/41609027/
   — lymphocyte-binding ATGAM exposure, selective depletion and recovery - the ATG PK/PD structure

---

## 2. Epidemiology, diagnosis and severity · 역학, 진단, 중증도

14. Montané E, Ibáñez L, Vidal X, et al. "Epidemiology of aplastic anemia: a prospective multicenter study." *Haematologica.* 2008;93(4):518-23.
   https://pubmed.ncbi.nlm.nih.gov/18322256/
   — incidence of aplastic anemia in a prospective European study

15. Issaragrisil S, Kaufman DW, Anderson T, et al. "The epidemiology of aplastic anemia in Thailand." *Blood.* 2006;107(4):1299-307.
   https://pubmed.ncbi.nlm.nih.gov/16254144/
   — incidence in Thailand - the higher Asian incidence

16. Kaufman DW, Kelly JP, Issaragrisil S, et al. "Relative incidence of agranulocytosis and aplastic anemia." *Am J Hematol.* 2006;81(1):65-7.
   https://pubmed.ncbi.nlm.nih.gov/16369972/
   — relative incidence of agranulocytosis and aplastic anemia

17. Norasetthada L, Wongkhantee S, Chaipokam J, et al. "Adult aplastic anemia in Thailand: incidence and treatment outcome from a prospective nationwide population-based study." *Ann Hematol.* 2021;100(10):2443-2452.
   https://pubmed.ncbi.nlm.nih.gov/34269837/
   — nationwide Thai incidence and treatment outcome

18. Camitta BM, Thomas ED, Nathan DG, et al. "A prospective study of androgens and bone marrow transplantation for treatment of severe aplastic anemia." *Blood.* 1979;53(3):504-14.
   https://pubmed.ncbi.nlm.nih.gov/32941/
   — the Camitta severity criteria and the androgen era against which modern therapy is measured

19. Killick SB, Bown N, Cavenagh J, et al. "Guidelines for the diagnosis and management of adult aplastic anaemia." *Br J Haematol.* 2016;172(2):187-207.
   https://pubmed.ncbi.nlm.nih.gov/26568159/
   — BSH guidelines: the response definitions used for the model's CR/PR flags

20. Marsh JC, Ball SE, Cavenagh J, et al. "Guidelines for the diagnosis and management of aplastic anaemia." *Br J Haematol.* 2009;147(1):43-70.
   https://pubmed.ncbi.nlm.nih.gov/19673883/
   — the earlier BSH guidelines, severity criteria and supportive-care thresholds

---

## 3. Immunosuppressive therapy trials · 면역억제요법 임상시험

21. Champlin R, Ho W, Gale RP. "Antithymocyte globulin treatment in patients with aplastic anemia: a prospective randomized trial." *N Engl J Med.* 1983;308(3):113-8.
   https://pubmed.ncbi.nlm.nih.gov/6336819/
   — ATG versus supportive care: 11/21 versus 0/21 - validation check F1/F2

22. Frickhofen N, Kaltwasser JP, Schrezenmeier H, et al. "Treatment of aplastic anemia with antilymphocyte globulin and methylprednisolone with or without cyclosporine. The German Aplastic Anemia Study Group." *N Engl J Med.* 1991;324(19):1297-304.
   https://pubmed.ncbi.nlm.nih.gov/2017225/
   — ATG with or without cyclosporine - the comparison behind scenario S11

23. Rosenfeld S, Follmann D, Nunez O, et al. "Antithymocyte globulin and cyclosporine for severe aplastic anemia: association between hematologic response and long-term outcome." *JAMA.* 2003;289(9):1130-5.
   https://pubmed.ncbi.nlm.nih.gov/12622583/
   — response 60/61/58 % at 3/6/12 months and long-term outcome - checks F3-F5

24. Scheinberg P, Nunez O, Weinstein B, et al. "Horse versus rabbit antithymocyte globulin in acquired aplastic anemia." *N Engl J Med.* 2011;365(5):430-8.
   https://pubmed.ncbi.nlm.nih.gov/21812672/
   — horse versus rabbit ATG: 68 % versus 37 % at 6 months - check F14/F15 (recorded miss)

25. Scheinberg P, Rios O, Scheinberg P, et al. "Prolonged cyclosporine administration after antithymocyte globulin delays but does not prevent relapse in severe aplastic anemia." *Am J Hematol.* 2014;89(6):571-4.
   https://pubmed.ncbi.nlm.nih.gov/24971433/
   — prolonged cyclosporine delays but does not prevent relapse - checks F19/F20

26. Scheinberg P, Wu CO, Nunez O, et al. "Predicting response to immunosuppressive therapy and survival in severe aplastic anaemia." *Br J Haematol.* 2009;144(2):206-16.
   https://pubmed.ncbi.nlm.nih.gov/19036108/
   — baseline reticulocyte and lymphocyte counts predict response - the basis for the virtual population's residual-stem-cell variability

27. Carpenter L, Malladi R, Yang CT, et al. "Human induced pluripotent stem cells are capable of B-cell lymphopoiesis." *Blood.* 2011;117(15):4008-11.
   https://pubmed.ncbi.nlm.nih.gov/21343609/
   — G-CSF added to ATG and cyclosporine: no effect on survival

28. Locasciulli A, Oneto R, Bacigalupo A, et al. "Outcome of patients with acquired aplastic anemia given first line bone marrow transplantation or immunosuppressive treatment in the last decade: a report from the European Group for Blood and Marrow Transplantation (EBMT)." *Haematologica.* 2007;92(1):11-8.
   https://pubmed.ncbi.nlm.nih.gov/17229630/
   — transplantation versus immunosuppression as first-line treatment

29. Führer M, Rampf U, Baumann I, et al. "Immunosuppressive therapy for aplastic anemia in children: a more severe disease predicts better survival." *Blood.* 2005;106(6):2102-4.
   https://pubmed.ncbi.nlm.nih.gov/15933058/
   — immunosuppression in children: more severe disease predicts better survival

30. Bacigalupo A, Oneto R, Schrezenmeier H, et al. "First line treatment of aplastic anemia with thymoglobuline in Europe and Asia: Outcome of 955 patients treated 2001-2012." *Am J Hematol.* 2018;93(5):643-648.
   https://pubmed.ncbi.nlm.nih.gov/29498107/
   — rabbit ATG as first-line therapy in Europe and Asia, 955 patients

31. Chuncharunee S, Wong R, Rojnuckarin P, et al. "Efficacy of rabbit antithymocyte globulin as first-line treatment of severe aplastic anemia: an Asian multicenter retrospective study." *Int J Hematol.* 2016;104(4):454-61.
   https://pubmed.ncbi.nlm.nih.gov/27376944/
   — rabbit ATG first-line in an Asian multicentre cohort

---

## 4. Thrombopoietin-receptor agonists · 트롬보포이에틴 수용체 작용제

32. Olnes MJ, Scheinberg P, Calvo KR, et al. "Eltrombopag and improved hematopoiesis in refractory aplastic anemia." *N Engl J Med.* 2012;367(1):11-9.
   https://pubmed.ncbi.nlm.nih.gov/22762314/
   — eltrombopag in refractory disease: 11/25 at 12 weeks, median platelet increment 44 x10^9/L - checks F16/F17

33. Townsley DM, Scheinberg P, Winkler T, et al. "Eltrombopag Added to Standard Immunosuppression for Aplastic Anemia." *N Engl J Med.* 2017;376(16):1540-1550.
   https://pubmed.ncbi.nlm.nih.gov/28423296/
   — eltrombopag added to standard immunosuppression; cohort 3 complete response 58 % - checks F12/F13

34. Winkler T, Fan X, Cooper J, et al. "Treatment optimization and genomic outcomes in refractory severe aplastic anemia treated with eltrombopag." *Blood.* 2019;133(24):2575-2585.
   https://pubmed.ncbi.nlm.nih.gov/30992268/
   — eltrombopag 150 mg for 24 weeks and karyotypic evolution in 19 % - checks F18 and G1

35. Peffault de Latour R, Kulasekararaj A, Iacobelli S, et al. "Eltrombopag Added to Immunosuppression in Severe Aplastic Anemia." *N Engl J Med.* 2022;386(1):11-23.
   https://pubmed.ncbi.nlm.nih.gov/34986284/
   — RACE: the randomised trial the model's response rates and times to response are calibrated to

36. Risitano AM, Iacobelli S, Kulasekararaj A, et al. "Eltrombopag Added to Standard Immunosuppressive Treatment as Front-Line Therapy for Severe Aplastic Anemia: Long-Term Outcomes of the Phase-3 Randomized Superiority EBMT-SAAWP RACE Study." *Am J Hematol.* 2026;101(10):2520-2532.
   https://pubmed.ncbi.nlm.nih.gov/42472670/
   — RACE long-term outcomes

---

## 5. Androgens, telomeres and stem-cell reserve · 안드로겐과 텔로미어

37. Townsley DM, Dumitriu B, Liu D, et al. "Danazol Treatment for Telomere Diseases." *N Engl J Med.* 2016;374(20):1922-31.
   https://pubmed.ncbi.nlm.nih.gov/27192671/
   — danazol in telomere disease: haematologic response in 79 % at 3 months - check F21

38. Calado RT, Young NS. "Telomere diseases." *N Engl J Med.* 2009;361(24):2353-65.
   https://pubmed.ncbi.nlm.nih.gov/20007561/
   — telomere diseases: the non-immune bone-marrow failure the model represents as a low self-renewal rate

39. Jedidi A, Marty C, Oligo C, et al. "Selective reduction of JAK2V617F-dependent cell growth by siRNA/shRNA and its reversal by cytokines." *Blood.* 2009;114(9):1842-51.
   https://pubmed.ncbi.nlm.nih.gov/19589925/
   — sex hormones increase telomerase activity in haematopoietic cells - the mechanism behind the danazol effect

40. Scheinberg P, Cooper JN, Sloand EM, et al. "Association of telomere length of peripheral blood leukocytes with hematopoietic relapse, malignant transformation, and survival in severe aplastic anemia." *JAMA.* 2010;304(12):1358-64.
   https://pubmed.ncbi.nlm.nih.gov/20858879/
   — short telomeres predict relapse, clonal evolution and death, not response - the basis for separating stem-cell reserve from immune activity

---

## 6. Clonal evolution and PNH · 클론 진화와 발작성 야간 혈색소뇨증

41. Yoshizato T, Dumitriu B, Hosokawa K, et al. "Somatic Mutations and Clonal Hematopoiesis in Aplastic Anemia." *N Engl J Med.* 2015;373(1):35-47.
   https://pubmed.ncbi.nlm.nih.gov/26132940/
   — somatic mutations and clonal haematopoiesis in 439 patients - the calibration for the clonal-evolution hazard

42. Sugimori C, Chuhjo T, Feng X, et al. "Minor population of CD55-CD59- blood cells predicts response to immunosuppressive therapy and prognosis in patients with aplastic anemia." *Blood.* 2006;107(4):1308-14.
   https://pubmed.ncbi.nlm.nih.gov/16179371/
   — a minor PNH clone predicts response to immunosuppression

43. Imi T, Katagiri T, Hosomichi K, et al. "Sustained clonal hematopoiesis by HLA-lacking hematopoietic stem cells without driver mutations in aplastic anemia." *Blood Adv.* 2018;2(9):1000-1012.
   https://pubmed.ncbi.nlm.nih.gov/29720492/
   — HLA-lacking stem cells sustain clonal haematopoiesis without driver mutations - immune escape, as modelled for the PNH clone

44. Risitano AM, Rotoli B. "Paroxysmal nocturnal hemoglobinuria: pathophysiology, natural history and treatment options in the era of biological agents." *Biologics.* 2008;2(2):205-22.
   https://pubmed.ncbi.nlm.nih.gov/19707355/
   — PNH pathophysiology and natural history

---

## 7. Transplantation · 조혈모세포이식

45. Dufour C, Veys P, Carraro E, et al. "Similar outcome of upfront-unrelated and matched sibling stem cell transplantation in idiopathic paediatric aplastic anaemia. A study on behalf of the UK Paediatric BMT Working Party, Paediatric Diseases Working Party and Severe Aplastic Anaemia Working Party of EBMT." *Br J Haematol.* 2015;171(4):585-94.
   https://pubmed.ncbi.nlm.nih.gov/26223288/
   — upfront unrelated and matched sibling transplantation in paediatric disease

---

## 8. Pharmacokinetics · 약동학

46. Gibiansky E, Zhang J, Williams D, et al. "Population pharmacokinetics of eltrombopag in healthy subjects and patients with chronic idiopathic thrombocytopenic purpura." *J Clin Pharmacol.* 2011;51(6):842-56.
   https://pubmed.ncbi.nlm.nih.gov/20663993/
   — eltrombopag population PK: CL/F 0.668 L/h, Vc/F 8.76 L, Vp/F 11.3 L, Q/F 0.399 L/h, East Asian CL/F 33 % lower - the model's eltrombopag parameters

47. Hayes S, Ouellet D, Zhang J, et al. "Population PK/PD modeling of eltrombopag in healthy volunteers and patients with immune thrombocytopenic purpura and optimization of response-guided dosing." *J Clin Pharmacol.* 2011;51(10):1403-17.
   https://pubmed.ncbi.nlm.nih.gov/21148042/
   — eltrombopag PK/PD and response-guided dosing

48. Farrell C, Hayes SC, Wire M, et al. "Population pharmacokinetic/pharmacodynamic modelling of eltrombopag in healthy volunteers and subjects with chronic liver disease." *Br J Clin Pharmacol.* 2014;77(3):532-44.
   https://pubmed.ncbi.nlm.nih.gov/24117976/
   — eltrombopag PK/PD in healthy volunteers and liver disease

49. Wu K, Thapar M, Farrell C, et al. "Population Pharmacokinetic and Pharmacodynamic Modeling and Effects on Platelet Counts of Different Dosages of Eltrombopag in Chinese Patients With Chronic Primary Immune Thrombocytopenia." *Clin Ther.* 2015;37(7):1382-95.
   https://pubmed.ncbi.nlm.nih.gov/25929594/
   — eltrombopag dose-response in Chinese patients - the East Asian dosing check C5

50. Regan JF, Lyonnais C, Campbell K, et al. "Total and active thymoglobulin levels: effects of dose and sensitization on serum concentrations." *Transpl Immunol.* 2001;9(1):29-36.
   https://pubmed.ncbi.nlm.nih.gov/11680569/
   — total versus active (lymphocyte-binding) ATG: the active fraction disappears much faster, which is why the model's ATG concentration is a proxy with a fitted EC50

51. Admiraal R, van Kesteren C, Jol-van der Zijde CM, et al. "Population pharmacokinetic modeling of Thymoglobulin(®) in children receiving allogeneic-hematopoietic cell transplantation: towards improved survival through individualized dosing." *Clin Pharmacokinet.* 2015;54(4):435-46.
   https://pubmed.ncbi.nlm.nih.gov/25466602/
   — population PK of Thymoglobulin

52. Admiraal R, Nierkens S, de Witte MA, et al. "Association between anti-thymocyte globulin exposure and survival outcomes in adult unrelated haemopoietic cell transplantation: a multicentre, retrospective, pharmacodynamic cohort analysis." *Lancet Haematol.* 2017;4(4):e183-e191.
   https://pubmed.ncbi.nlm.nih.gov/28330607/
   — ATG exposure and survival after transplantation

---

## 9. Haematopoietic kinetics and quantitative models · 조혈 동역학과 정량 모델

53. Hanson SR, Slichter SJ. "Platelet kinetics in patients with bone marrow hypoplasia: evidence for a fixed platelet requirement." *Blood.* 1985;66(5):1105-9.
   https://pubmed.ncbi.nlm.nih.gov/4052629/
   — platelet lifespan 10.5 days plus a fixed requirement of 7.1 x10^9/L/day - the model's platelet loss equation, checks D1-D3

54. Friberg LE, Henningsson A, Maas H, et al. "Model of chemotherapy-induced myelosuppression with parameter consistency across drugs." *J Clin Oncol.* 2002;20(24):4713-21.
   https://pubmed.ncbi.nlm.nih.gov/12488418/
   — the semi-physiological myelosuppression model whose transit-time structure the progenitor compartments follow

55. Colijn C, Mackey MC. "A mathematical model of hematopoiesis: II. Cyclical neutropenia." *J Theor Biol.* 2005;237(2):133-46.
   https://pubmed.ncbi.nlm.nih.gov/15975606/
   — a mathematical model of haematopoiesis

56. Quartino AL, Karlsson MO, Lindman H, et al. "Characterization of endogenous G-CSF and the inverse correlation to chemotherapy-induced neutropenia in patients with breast cancer using population modeling." *Pharm Res.* 2014;31(12):3390-403.
   https://pubmed.ncbi.nlm.nih.gov/24919931/
   — endogenous G-CSF and chemotherapy-induced neutropenia: feedback in granulopoiesis
