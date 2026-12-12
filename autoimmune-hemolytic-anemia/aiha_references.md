# 자가면역 용혈성 빈혈 (autoimmune haemolytic anaemia, AIHA) — 참고문헌 (v2)

All PMIDs below were fetched from PubMed E-utilities on 2026-12-12 and every citation was generated from the PubMed record, so the author list, journal, year, volume and pages match the record exactly (`python3 scripts/validate_refs.py autoimmune-hemolytic-anemia/aiha_references.md` passes).

The v1 file listed 76 references, but only 8 of its 76 PubMed links pointed at the cited paper. Most PMIDs had wrong digits and pointed at unrelated papers (for example a QSP model-qualification paper linked to a gallium-68 lung-imaging study, and a calcium-homeostasis model linked to a paper on human stance). The list was rebuilt here from PubMed and the sources actually used by the model are marked.

Entries marked **calibration** or **PK** are used numerically in `aiha_mrgsolve_model.R`; *held-out check* entries are compared with the model in `aiha_calibration.csv` but were not fitted.

---

## 1. 진단·임상 양상·자연경과 (Diagnosis, clinical features and natural history)

1. Jäger U, Barcellini W, Broome CM, et al. Diagnosis and treatment of autoimmune hemolytic anemia in adults: Recommendations from the First International Consensus Meeting. *Blood Rev.* 2020;41:100648.
   - [PubMed 31839434](https://pubmed.ncbi.nlm.nih.gov/31839434/) — **calibration** (response definitions): international consensus; steroids first line for wAIHA, early rituximab when severe or slow to respond; rituximab ± bendamustine first line for CAD; CR/PR definitions used in `.resp_w()`

2. Hill QA, Stamps R, Massey E, et al. The diagnosis and management of primary autoimmune haemolytic anaemia. *Br J Haematol.* 2017;176:395-411.
   - [PubMed 28005293](https://pubmed.ncbi.nlm.nih.gov/28005293/) — BSH guideline for primary AIHA: diagnostic work-up (DAT, haemolytic markers), transfusion in AIHA (transfused cells survive no better than the patient's own: falsifier check)

3. Barcellini W, Fattizzo B, Zaninoni A, et al. Clinical heterogeneity and predictors of outcome in primary autoimmune hemolytic anemia: a GIMEMA study of 308 patients. *Blood.* 2014;124:2930-6.
   - [PubMed 25232059](https://pubmed.ncbi.nlm.nih.gov/25232059/) — **calibration**: 308 primary AIHA (60 % warm, 27 % CAD); Hb ≤ 6 g/dL and reticulocytopenia mark severe cases; relapse risk higher in severe onset; typical presentation Hb used for the typical patient

4. Roumier M, Loustau V, Guillaud C, et al. Characteristics and outcome of warm autoimmune hemolytic anemia in adults: New insights based on a single-center experience with 60 patients. *Am J Hematol.* 2014;89:E150-5.
   - [PubMed 24847759](https://pubmed.ncbi.nlm.nih.gov/24847759/) — **calibration**: 60 adults with wAIHA; initial steroid response 87 %, 63 % steroid-dependent, 56 % needed second line — prednisone response within 8 weeks

5. Mulder FVM, Evers D, de Haas M, et al. Severe autoimmune hemolytic anemia; epidemiology, clinical management, outcomes and knowledge gaps. *Front Immunol.* 2023;14:1228142.
   - [PubMed 37795092](https://pubmed.ncbi.nlm.nih.gov/37795092/) — severe AIHA: epidemiology, transfusion, outcome and knowledge gaps

6. Barcellini W, Fattizzo B. Management of autoimmune hemolytic anemia. *Hematology Am Soc Hematol Educ Program.* 2025;2025:305-311.
   - [PubMed 41347987](https://pubmed.ncbi.nlm.nih.gov/41347987/) — current management of warm AIHA and CAD (2025 review)

7. Hill QA, Stamps R, Massey E, et al. Guidelines on the management of drug-induced immune and secondary autoimmune, haemolytic anaemia. *Br J Haematol.* 2017;177:208-220.
   - [PubMed 28369704](https://pubmed.ncbi.nlm.nih.gov/28369704/) — BSH guideline for drug-induced and secondary AIHA (triggers in the map: CLL, SLE, drugs, post-HSCT)

8. Berentsen S, Ulvestad E, Langholm R, et al. Primary chronic cold agglutinin disease: a population based clinical study of 86 patients. *Haematologica.* 2006;91:460-6.
   - [PubMed 16585012](https://pubmed.ncbi.nlm.nih.gov/16585012/) — **calibration**: population-based Norwegian CAD cohort (n = 86): mean initial Hb 9.2 g/dL, monoclonal IgM κ in 90 %, rituximab the only effective therapy; steroids ineffective (falsifier)

9. Berentsen S, Barcellini W, D'Sa S, et al. Cold agglutinin disease revisited: a multinational, observational study of 232 patients. *Blood.* 2020;136:480-488.
   - [PubMed 32374875](https://pubmed.ncbi.nlm.nih.gov/32374875/) — **calibration**: 232 CAD patients, mean baseline Hb 9.3 g/dL; rituximab-bendamustine responses deepen over time (long-lived plasma cells); 5-year sustained remission 77 %

10. Berentsen S. How I treat cold agglutinin disease. *Blood.* 2021;137:1295-1303.
   - [PubMed 33512410](https://pubmed.ncbi.nlm.nih.gov/33512410/) — How I treat CAD: clonal lymphoproliferative disorder, C1-mediated C3b opsonisation with hepatic clearance, C3d-coated survivors, splenectomy and steroids ineffective (falsifiers)

11. Ulvestad E, Berentsen S, Bø K, et al. Clinical immunology of chronic cold agglutinin disease. *Eur J Haematol.* 1999;63:259-66.
   - [PubMed 10530415](https://pubmed.ncbi.nlm.nih.gov/10530415/) — clinical immunology of CAD: IgM κ anti-I cold agglutinins, thermal amplitude, complement fixation

12. Meulenbroek EM, de Haas M, Brouwer C, et al. Complement deposition in autoimmune hemolytic anemia is a footprint for difficult-to-detect IgM autoantibodies. *Haematologica.* 2015;100:1407-14.
   - [PubMed 26354757](https://pubmed.ncbi.nlm.nih.gov/26354757/) — complement deposition in AIHA as a footprint of IgM autoantibodies; complement in a subset of warm AIHA

13. Fattizzo B, Pedone GL, Brambilla C, et al. Recombinant erythropoietin in autoimmune hemolytic anemia with inadequate bone marrow response: a prospective analysis. *Blood Adv.* 2024;8:1322-1327.
   - [PubMed 38029356](https://pubmed.ncbi.nlm.nih.gov/38029356/) — **held-out check**: 47 AIHA patients with inadequate marrow compensation (up to 30 % of AIHA); epoetin alfa 40,000 IU/week: median Hb +1.4 g/dL at 15 days and +2.4 at 1 month

## 2. 온형 AIHA 치료 임상시험 (Warm AIHA trials)

14. Birgens H, Frederiksen H, Hasselbalch HC, et al. A phase III randomized trial comparing glucocorticoid monotherapy versus glucocorticoid and rituximab in patients with autoimmune haemolytic anaemia. *Br J Haematol.* 2013;163:393-9.
   - [PubMed 23981017](https://pubmed.ncbi.nlm.nih.gov/23981017/) — **calibration**: RCT, prednisolone ± rituximab 375 mg/m² ×4 (n = 64): response at 12 months 75 % vs 36 %; ~70 % vs ~45 % still in remission at 36 months

15. Michel M, Terriou L, Roudot-Thoraval F, et al. A randomized and double-blind controlled trial evaluating the safety and efficacy of rituximab for warm auto-immune hemolytic anemia in adults (the RAIHA study). *Am J Hematol.* 2017;92:23-27.
   - [PubMed 27696475](https://pubmed.ncbi.nlm.nih.gov/27696475/) — **held-out check**: RAIHA double-blind RCT, prednisone ± rituximab 1 g ×2: ORR at 1 year 75 % (47.6–92.7) vs 31 % (11.0–58.7); CR at 2 years 10/16 vs 3/16

16. Reynaud Q, Durieu I, Dutertre M, et al. Efficacy and safety of rituximab in auto-immune hemolytic anemia: A meta-analysis of 21 studies. *Autoimmun Rev.* 2015;14:304-13.
   - [PubMed 25497766](https://pubmed.ncbi.nlm.nih.gov/25497766/) — **held-out check**: meta-analysis of 21 rituximab studies; warm AIHA ORR 79 % (60–90), CR 42 % (27–58); CAD ORR 57 %

17. Dierickx D, Kentos A, Delannoy A. The role of rituximab in adults with warm antibody autoimmune hemolytic anemia. *Blood.* 2015;125:3223-9.
   - [PubMed 25827833](https://pubmed.ncbi.nlm.nih.gov/25827833/) — rituximab in adult wAIHA: steroids cure < 20 %; second-line rituximab and splenectomy each give ~70 % responses — splenectomy check

18. Barcellini W, Zaja F, Zaninoni A, et al. Low-dose rituximab in adult patients with idiopathic autoimmune hemolytic anemia: clinical efficacy and biologic studies. *Blood.* 2012;119:3691-7.
   - [PubMed 22267606](https://pubmed.ncbi.nlm.nih.gov/22267606/) — low-dose rituximab (100 mg ×4) + short steroids: ORR ~90 % in wAIHA (dose option in the app)

19. Barcellini W, Zaja F, Zaninoni A, et al. Sustained response to low-dose rituximab in idiopathic autoimmune hemolytic anemia. *Eur J Haematol.* 2013;91:546-51.
   - [PubMed 24033754](https://pubmed.ncbi.nlm.nih.gov/24033754/) — sustained responses after low-dose rituximab in idiopathic AIHA

20. Kuter DJ, Rogers KA, Boxer MA, et al. Fostamatinib for the treatment of warm antibody autoimmune hemolytic anemia: Phase 2, multicenter, open-label study. *Am J Hematol.* 2022;97:691-699.
   - [PubMed 35179251](https://pubmed.ncbi.nlm.nih.gov/35179251/) — **calibration**: fostamatinib 150 mg BID phase 2 in relapsed wAIHA: 11/24 (46 %) reached Hb > 10 g/dL with ≥ 2 g/dL rise by week 24

21. Kuter DJ, Piatek C, Röth A, et al. Fostamatinib for warm antibody autoimmune hemolytic anemia: Phase 3, randomized, double-blind, placebo-controlled, global study (FORWARD). *Am J Hematol.* 2024;99:79-87.
   - [PubMed 37929318](https://pubmed.ncbi.nlm.nih.gov/37929318/) — **calibration**: FORWARD phase 3: durable Hb response 35.6 % fostamatinib vs 26.7 % placebo (36 % vs 10.7 % in Western regions)

22. Flores G, Cunningham-Rundles C, Newland AC, et al. Efficacy of intravenous immunoglobulin in the treatment of autoimmune hemolytic anemia: results in 73 patients. *Am J Hematol.* 1993;44:237-42.
   - [PubMed 8237993](https://pubmed.ncbi.nlm.nih.gov/8237993/) — **calibration**: IVIG in 73 patients with warm AIHA: 39.7 % responded

## 3. 한랭응집소병 치료 임상시험 (Cold agglutinin disease trials)

23. Röth A, Barcellini W, D'Sa S, et al. Sutimlimab in Cold Agglutinin Disease. *N Engl J Med.* 2021;384:1323-1334.
   - [PubMed 33826820](https://pubmed.ncbi.nlm.nih.gov/33826820/) — **calibration**: CARDINAL, sutimlimab in transfused CAD (n = 24): LS-mean Hb +2.6 g/dL; mean Hb > 11 g/dL from week 3; bilirubin normal by week 3

24. Röth A, Berentsen S, Barcellini W, et al. Sutimlimab in patients with cold agglutinin disease: results of the randomized placebo-controlled phase 3 CADENZA trial. *Blood.* 2022;140:980-991.
   - [PubMed 35687757](https://pubmed.ncbi.nlm.nih.gov/35687757/) — **held-out check**: CADENZA RCT (n = 42): composite response 73 % vs 15 %; bilirubin normalised by week 1; CP activity 2.3 % at week 1; C4 normalisation

25. Röth A, Berentsen S, Barcellini W, et al. Long-term efficacy and safety of continued complement C1s inhibition with sutimlimab in cold agglutinin disease: CADENZA study Part B. *EClinicalMedicine.* 2024;74:102733.
   - [PubMed 39091672](https://pubmed.ncbi.nlm.nih.gov/39091672/) — **held-out check**: CADENZA Part B: sustained effect to ~2 years; after a 9-week washout CP inhibition reversed and haemolytic markers approached baseline

26. Röth A, Broome CM, Barcellini W, et al. Sustained improvements in patient-reported outcomes after long-term sutimlimab in patients with cold agglutinin disease: results from the CADENZA study open-label extension. *EClinicalMedicine.* 2024;74:102732.
   - [PubMed 39114274](https://pubmed.ncbi.nlm.nih.gov/39114274/) — CADENZA Part B patient-reported outcomes (FACIT-Fatigue)

27. Jäger U, D'Sa S, Schörgenhofer C, et al. Inhibition of complement C1s improves severe hemolytic anemia in cold agglutinin disease: a first-in-human trial. *Blood.* 2019;133:893-901.
   - [PubMed 30559259](https://pubmed.ncbi.nlm.nih.gov/30559259/) — first-in-human sutimlimab in CAD: rapid halt of haemolysis

28. Berentsen S, Ulvestad E, Gjertsen BT, et al. Rituximab for primary chronic cold agglutinin disease: a prospective study of 37 courses of therapy in 27 patients. *Blood.* 2004;103:2925-8.
   - [PubMed 15070665](https://pubmed.ncbi.nlm.nih.gov/15070665/) — **calibration / held-out**: rituximab 375 mg/m² ×4 in CAD: ORR 54 %, median Hb rise 4.0 g/dL in responders, median time to response 1.5 months, median response duration 11 months

29. Berentsen S, Randen U, Oksman M, et al. Bendamustine plus rituximab for chronic cold agglutinin disease: results of a Nordic prospective multicenter trial. *Blood.* 2017;130:537-541.
   - [PubMed 28533306](https://pubmed.ncbi.nlm.nih.gov/28533306/) — **calibration / held-out**: bendamustine + rituximab ×4 in CAD: ORR 71 %, CR 40 %, median Hb rise 3.7 g/dL in the whole cohort

30. Berentsen S, Tjønnfjord GE. Current Treatment Options in Cold Agglutinin Disease: B-Cell Directed or Complement Directed Therapy?. *Transfus Med Rev.* 2022;36:181-187.
   - [PubMed 36127205](https://pubmed.ncbi.nlm.nih.gov/36127205/) — B-cell-directed vs complement-directed therapy in CAD

## 4. 약동학·약력학 (Pharmacokinetics and pharmacodynamics)

31. Rose JQ, Yurchak AM, Jusko WJ. Dose dependent pharmacokinetics of prednisone and prednisolone in man. *J Pharmacokinet Biopharm.* 1981;9:389-417.
   - [PubMed 7310640](https://pubmed.ncbi.nlm.nih.gov/7310640/) — **PK**: prednisone/prednisolone dose-dependent PK; prednisolone clearance 111–194 mL/min/1.73 m², t½ ~3 h

32. Ng CM, Bruno R, Combs D, et al. Population pharmacokinetics of rituximab (anti-CD20 monoclonal antibody) in rheumatoid arthritis patients during a phase II clinical trial. *J Clin Pharmacol.* 2005;45:792-801.
   - [PubMed 15951469](https://pubmed.ncbi.nlm.nih.gov/15951469/) — **PK**: rituximab population PK (2-compartment; terminal t½ ~20 d)

33. Leandro MJ, Cambridge G, Ehrenstein MR, et al. Reconstitution of peripheral blood B cells after depletion with rituximab in patients with rheumatoid arthritis. *Arthritis Rheum.* 2006;54:613-20.
   - [PubMed 16447239](https://pubmed.ncbi.nlm.nih.gov/16447239/) — **PK/PD check**: B-cell depletion within 2 weeks and repopulation from 6–9 months after rituximab

34. Bartko J, Schoergenhofer C, Schwameis M, et al. A Randomized, First-in-Human, Healthy Volunteer Trial of sutimlimab, a Humanized Antibody for the Specific Inhibition of the Classical Complement Pathway. *Clin Pharmacol Ther.* 2018;104:655-663.
   - [PubMed 29737533](https://pubmed.ncbi.nlm.nih.gov/29737533/) — **PD**: sutimlimab first-in-human: classical-pathway inhibition with Hill coefficient 2.4 and IC90 15.5 µg/mL (model IC50 6.2 mg/L)

35. Frank T, Kovar A, Strougo A, et al. Sutimlimab Pharmacokinetics and Pharmacodynamics in Patients with Cold Agglutinin Disease. *J Pharmacol Exp Ther.* 2023;386:143-155.
   - [PubMed 37164370](https://pubmed.ncbi.nlm.nih.gov/37164370/) — **PK**: sutimlimab 2-compartment PK with parallel linear and target-mediated clearance; Emax reached at the approved 6.5/7.5 g dose; projected steady-state Hb rise 2.2 g/dL

36. Shi J, Rose EL, Singh A, et al. TNT003, an inhibitor of the serine protease C1s, prevents complement activation induced by cold agglutinins. *Blood.* 2014;123:4015-22.
   - [PubMed 24695853](https://pubmed.ncbi.nlm.nih.gov/24695853/) — TNT003 (parent of sutimlimab) blocks cold-agglutinin-induced C3 deposition and haemolysis in vitro; C1s blockade spares non-complement mechanisms

37. Baluom M, Grossbard EB, Mant T, et al. Pharmacokinetics of fostamatinib, a spleen tyrosine kinase (SYK) inhibitor, in healthy human subjects following single and multiple oral dosing in three phase I studies. *Br J Clin Pharmacol.* 2013;76:78-88.
   - [PubMed 23190017](https://pubmed.ncbi.nlm.nih.gov/23190017/) — **PK**: R406 terminal t½ 12–21 h; steady state after 3–4 days of BID dosing

38. Bussel J, Arnold DM, Grossbard E, et al. Fostamatinib for the treatment of adult persistent and chronic immune thrombocytopenia: Results of two phase 3, randomized, placebo-controlled trials. *Am J Hematol.* 2018;93:921-930.
   - [PubMed 29696684](https://pubmed.ncbi.nlm.nih.gov/29696684/) — fostamatinib 150 mg BID phase 3 programme in ITP (Syk inhibition of FcγR-mediated clearance)

39. Majeed M, Caveggion E, Lowell CA, et al. Role of Src kinases and Syk in Fcgamma receptor-mediated phagocytosis and phagosome-lysosome fusion. *J Leukoc Biol.* 2001;70:801-11.
   - [PubMed 11698501](https://pubmed.ncbi.nlm.nih.gov/11698501/) — Src kinases and Syk are required for FcγR-mediated phagocytosis — basis of the R406 effect on macrophage clearance

40. Koleba T, Ensom MH. Pharmacokinetics of intravenous immunoglobulin: a systematic review. *Pharmacotherapy.* 2006;26:813-27.
   - [PubMed 16716135](https://pubmed.ncbi.nlm.nih.gov/16716135/) — **PK**: IVIG pharmacokinetics (peak IgG after 2 g/kg, return to baseline over weeks)

41. Junghans RP, Anderson CL. The protection receptor for IgG catabolism is the beta2-microglobulin-containing neonatal intestinal transport receptor. *Proc Natl Acad Sci U S A.* 1996;93:5512-6.
   - [PubMed 8643606](https://pubmed.ncbi.nlm.nih.gov/8643606/) — FcRn is the IgG protection receptor — saturable IgG catabolism, IVIG speeds autoantibody clearance

42. Ramakrishnan R, Cheung WK, Wacholtz MC, et al. Pharmacokinetic and pharmacodynamic modeling of recombinant human erythropoietin after single and multiple doses in healthy volunteers. *J Clin Pharmacol.* 2004;44:991-1002.
   - [PubMed 15317827](https://pubmed.ncbi.nlm.nih.gov/15317827/) — **PK**: epoetin alfa s.c. PK/PD in healthy volunteers (absorption, bioavailability)

## 5. 적혈구 생성·수명 모델링 (Erythropoiesis and red-cell lifespan modelling)

43. Krzyzanski W, Perez-Ruixo JJ. An assessment of recombinant human erythropoietin effect on reticulocyte production rate and lifespan distribution in healthy subjects. *Pharm Res.* 2007;24:758-72.
   - [PubMed 17318417](https://pubmed.ncbi.nlm.nih.gov/17318417/) — reticulocyte production and lifespan distribution after rHuEPO; transit structure of the erythroid model

44. Perez-Ruixo JJ, Kimko HC, Chow AT, et al. Population cell life span models for effects of drugs following indirect mechanisms of action. *J Pharmacokinet Pharmacodyn.* 2005;32:767-93.
   - [PubMed 16328102](https://pubmed.ncbi.nlm.nih.gov/16328102/) — population cell-lifespan models for indirect drug effects (age-class red-cell chain)

45. Woo S, Krzyzanski W, Jusko WJ. Target-mediated pharmacokinetic and pharmacodynamic model of recombinant human erythropoietin (rHuEPO). *J Pharmacokinet Pharmacodyn.* 2007;34:849-68.
   - [PubMed 17943422](https://pubmed.ncbi.nlm.nih.gov/17943422/) — target-mediated PK/PD model of rHuEPO

46. Uehlinger DE, Gotch FA, Sheiner LB. A pharmacodynamic model of erythropoietin therapy for uremic anemia. *Clin Pharmacol Ther.* 1992;51:76-89.
   - [PubMed 1732079](https://pubmed.ncbi.nlm.nih.gov/1732079/) — pharmacodynamic model of EPO therapy (Hb feedback)
