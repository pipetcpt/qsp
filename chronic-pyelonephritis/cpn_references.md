# 만성 신우신염 (Chronic Pyelonephritis) — 참고문헌 · References

v2 검증(2026-12-15)에서 전면 교체. v1의 38개 인용 중 PubMed에서 제목이 일치한 것은 5개뿐이었고,
나머지는 PMID가 다른 논문(소아 간질, 쥐 인지재활, C. elegans 지방대사 등)을 가리켰습니다.
아래 65개 항목은 모두 PubMed E-utilities로 제목을 대조해 확인했습니다:

```bash
python3 ../scripts/validate_refs.py cpn_references.md
```

각 항목의 괄호 안 메모는 그 문헌이 모델의 어느 부분에 쓰였는지를 가리킵니다.

## 1. 역학과 자연경과 · Epidemiology and natural history

1. Shaikh N (2008). Prevalence of urinary tract infection in childhood: a meta-analysis. *Pediatr Infect Dis J*. [PMID 18316994](https://pubmed.ncbi.nlm.nih.gov/18316994/) — childhood UTI prevalence used for the paediatric virtual population
2. Shaikh N (2010). Risk of renal scarring in children with a first urinary tract infection: a systematic review. *Pediatrics*. [PMID 21059720](https://pubmed.ncbi.nlm.nih.gov/21059720/) — 15 % renal scarring after a first febrile UTI — the KSA fit anchor
3. Shaikh N (2014). Identification of children and adolescents at risk for renal scarring after a first urinary tract infection: a meta-analysis with individual patient data. *JAMA Pediatr*. [PMID 25089634](https://pubmed.ncbi.nlm.nih.gov/25089634/) — clinical predictors of scarring; virtual-population covariates
4. Shaikh N (2016). Early Antibiotic Treatment for Pediatric Febrile Urinary Tract Infection and Renal Scarring. *JAMA Pediatr*. [PMID 27455161](https://pubmed.ncbi.nlm.nih.gov/27455161/) — delay to effective therapy and scarring — supports the delayed-treatment scenario
5. Toffolo A (2012). Long-term clinical consequences of urinary tract infections during childhood: a review. *Acta Paediatr*. [PMID 22784016](https://pubmed.ncbi.nlm.nih.gov/22784016/) — long-term consequences of childhood UTI
6. Salo J (2011). Childhood urinary tract infections as a cause of chronic kidney disease. *Pediatrics*. [PMID 21987701](https://pubmed.ncbi.nlm.nih.gov/21987701/) — childhood UTI as a cause of chronic kidney disease
7. Jacobson SH (1992). Long-term prognosis of post-infectious renal scarring in relation to radiological findings in childhood--a 27-year follow-up. *Pediatr Nephrol*. [PMID 1536735](https://pubmed.ncbi.nlm.nih.gov/1536735/) — 27-year follow-up of post-infectious scarring: hypertension and CKD
8. Ardissino G (2004). Long-term outcome of vesicoureteral reflux associated chronic renal failure in children. Data from the ItalKid Project. *J Urol*. [PMID 15201801](https://pubmed.ncbi.nlm.nih.gov/15201801/) — ItalKid: reflux-associated chronic renal failure, progression rates
9. Cendron M (2008). Reflux nephropathy. *J Pediatr Urol*. [PMID 18775677](https://pubmed.ncbi.nlm.nih.gov/18775677/) — reflux nephropathy overview
10. Mattoo TK (2022). Primary Vesicoureteral Reflux and Renal Scarring. *Pediatr Clin North Am*. [PMID 36880925](https://pubmed.ncbi.nlm.nih.gov/36880925/) — primary vesicoureteral reflux and renal scarring
11. Stamm WE (1993). Management of urinary tract infections in adults. *N Engl J Med*. [PMID 8413414](https://pubmed.ncbi.nlm.nih.gov/8413414/) — management of urinary tract infection in adults
12. Hooton TM (2012). Clinical practice: uncomplicated urinary tract infection. *N Engl J Med*. [PMID 22417256](https://pubmed.ncbi.nlm.nih.gov/22417256/) — uncomplicated urinary tract infection, clinical practice

## 2. 임상시험 · Clinical trials used as calibration or held-out anchors

13. Hoberman A (2014). Antimicrobial prophylaxis for children with vesicoureteral reflux. *N Engl J Med*. [PMID 25207771](https://pubmed.ncbi.nlm.nih.gov/25207771/) — RIVUR: recurrence 25.4 % vs 12.8 % — H0 and EPPX fits
14. Mattoo TK (2016). Renal Scarring in the Randomized Intervention for Children with Vesicoureteral Reflux (RIVUR) Trial. *Clin J Am Soc Nephrol*. [PMID 26555605](https://pubmed.ncbi.nlm.nih.gov/26555605/) — RIVUR renal scarring 11.9 % vs 8.2 % — held out
15. Craig JC (2009). Antibiotic prophylaxis and recurrent urinary tract infection in children. *N Engl J Med*. [PMID 19864673](https://pubmed.ncbi.nlm.nih.gov/19864673/) — PRIVENT: 13 % vs 19 % at 12 months — held out
16. Roussey-Kesler G (2008). Antibiotic prophylaxis for the prevention of recurrent urinary tract infection in children with low grade vesicoureteral reflux: results from a prospective randomized study. *J Urol*. [PMID 18082208](https://pubmed.ncbi.nlm.nih.gov/18082208/) — prophylaxis in low-grade reflux — held out
17. Brandström P (2010). The Swedish reflux trial in children: III. Urinary tract infection pattern. *J Urol*. [PMID 20488494](https://pubmed.ncbi.nlm.nih.gov/20488494/) — Swedish reflux trial III: infection pattern
18. Brandström P (2010). The Swedish reflux trial in children: IV. Renal damage. *J Urol*. [PMID 20494369](https://pubmed.ncbi.nlm.nih.gov/20494369/) — Swedish reflux trial IV: new scarring 8 % vs 19 % — held out
19. Sillén U (2010). The Swedish reflux trial in children: v. Bladder dysfunction. *J Urol*. [PMID 20488486](https://pubmed.ncbi.nlm.nih.gov/20488486/) — Swedish reflux trial V: bladder dysfunction (RESID covariate)
20. Williams G (2019). Long-term antibiotics for preventing recurrent urinary tract infection in children. *Cochrane Database Syst Rev*. [PMID 30932167](https://pubmed.ncbi.nlm.nih.gov/30932167/) — Cochrane: long-term antibiotics in children
21. Albert X (2004). Antibiotics for preventing recurrent urinary tract infection in non-pregnant women. *Cochrane Database Syst Rev*. [PMID 15266443](https://pubmed.ncbi.nlm.nih.gov/15266443/) — Cochrane: prophylaxis in non-pregnant women, rate ratio 0.21 — held out
22. Talan DA (2000). Comparison of ciprofloxacin (7 days) and trimethoprim-sulfamethoxazole (14 days) for acute uncomplicated pyelonephritis pyelonephritis in women: a randomized trial. *JAMA*. [PMID 10735395](https://pubmed.ncbi.nlm.nih.gov/10735395/) — Talan 2000: ciprofloxacin 7 d vs TMP-SMX 14 d bacteriological cure — held out
23. Sandberg T (2012). Ciprofloxacin for 7 days versus 14 days in women with acute pyelonephritis: a randomised, open-label and double-blind, placebo-controlled, non-inferiority trial. *Lancet*. [PMID 22726802](https://pubmed.ncbi.nlm.nih.gov/22726802/) — Sandberg 2012: ciprofloxacin 7 d vs 14 d — held out
24. Gupta K (2011). International clinical practice guidelines for the treatment of acute uncomplicated cystitis and pyelonephritis in women: A 2010 update by the Infectious Diseases Society of America and the European Society for Microbiology and Infectious Diseases. *Clin Infect Dis*. [PMID 21292654](https://pubmed.ncbi.nlm.nih.gov/21292654/) — IDSA/ESCMID guideline: regimens simulated in the scenarios
25. Jhaveri H (2026). Efficacy of antibiotic prophylaxis in children with vesicoureteral reflux: Systematic review and meta-analysis of randomized clinical trials. *J Pediatr Urol*. [PMID 41785522](https://pubmed.ncbi.nlm.nih.gov/41785522/) — meta-analysis of prophylaxis in vesicoureteral reflux
26. Rubin RH (1992). Evaluation of new anti-infective drugs for the treatment of urinary tract infection. Infectious Diseases Society of America and the Food and Drug Administration. *Clin Infect Dis*. [PMID 1477233](https://pubmed.ncbi.nlm.nih.gov/1477233/) — IDSA criteria for bacteriological cure used for the eradication endpoint

## 3. 병인과 미생물학 · Pathogenesis and microbiology

27. Flores-Mireles AL (2015). Urinary tract infections: epidemiology, mechanisms of infection and treatment options. *Nat Rev Microbiol*. [PMID 25853778](https://pubmed.ncbi.nlm.nih.gov/25853778/) — UTI epidemiology, mechanisms and treatment
28. Hannan TJ (2012). Host-pathogen checkpoints and population bottlenecks in persistent and intracellular uropathogenic Escherichia coli bladder infection. *FEMS Microbiol Rev*. [PMID 22404313](https://pubmed.ncbi.nlm.nih.gov/22404313/) — population bottlenecks and persistence of uropathogenic E. coli
29. Anderson GG (2003). Intracellular bacterial biofilm-like pods in urinary tract infections. *Science*. [PMID 12843396](https://pubmed.ncbi.nlm.nih.gov/12843396/) — intracellular bacterial communities — the BIO reservoir state
30. Blango MG (2014). Forced resurgence and targeting of intracellular uropathogenic Escherichia coli reservoirs. *PLoS One*. [PMID 24667805](https://pubmed.ncbi.nlm.nih.gov/24667805/) — intracellular reservoirs and their resurgence — reservoir relapse term
31. Tchesnokova V (2011). Type 1 fimbrial adhesin FimH elicits an immune response that enhances cell adhesion of Escherichia coli. *Infect Immun*. [PMID 21768279](https://pubmed.ncbi.nlm.nih.gov/21768279/) — FimH adhesin and adhesion
32. McLellan LK (2021). Sex Differences in Population Dynamics during Formation of Kidney Bacterial Communities by Uropathogenic Escherichia coli. *Infect Immun*. [PMID 33468577](https://pubmed.ncbi.nlm.nih.gov/33468577/) — formation of kidney bacterial communities
33. Chen M (2003). Uropathogenic Escherichia coli toxins induce caspase-independent apoptosis in renal proximal tubular cells via ERK signaling. *Am J Nephrol*. [PMID 12624487](https://pubmed.ncbi.nlm.nih.gov/12624487/) — UPEC toxins and tubular cell death
34. Meylan PR (1989). Relationship between neutrophil-mediated oxidative injury during acute experimental pyelonephritis and chronic renal scarring. *Infect Immun*. [PMID 2543635](https://pubmed.ncbi.nlm.nih.gov/2543635/) — neutrophil oxidative injury in acute pyelonephritis and later scarring
35. Pohl HG (1999). Adjunctive oral corticosteroids reduce renal scarring: the piglet model of reflux and acute experimental pyelonephritis. *J Urol*. [PMID 10458387](https://pubmed.ncbi.nlm.nih.gov/10458387/) — piglet reflux model: acute pyelonephritis and scar reduction
36. Parkhouse HF (1989). Renal imaging with 99Tcm-labelled DMSA in the detection of acute pyelonephritis: an experimental study in the pig. *Nucl Med Commun*. [PMID 2537481](https://pubmed.ncbi.nlm.nih.gov/2537481/) — DMSA detection of acute pyelonephritis, experimental

## 4. 숙주 면역반응 · Host response

37. Samuelsson P (2004). Toll-like receptor 4 expression and cytokine responses in the human urinary tract mucosa. *Infect Immun*. [PMID 15155619](https://pubmed.ncbi.nlm.nih.gov/15155619/) — TLR4 expression and cytokine responses in the human urinary tract
38. Godaly G (2015). Innate immunity and genetic determinants of urinary tract infection susceptibility. *Curr Opin Infect Dis*. [PMID 25539411](https://pubmed.ncbi.nlm.nih.gov/25539411/) — innate immunity and genetic susceptibility
39. Ragnarsdóttir B (2011). Genetics of innate immunity and UTI susceptibility. *Nat Rev Urol*. [PMID 21750501](https://pubmed.ncbi.nlm.nih.gov/21750501/) — genetics of innate immunity and UTI susceptibility
40. Grönberg-Hernández J (2011). Genetic control of the variable innate immune response to asymptomatic bacteriuria. *PLoS One*. [PMID 22140570](https://pubmed.ncbi.nlm.nih.gov/22140570/) — variable innate response in asymptomatic bacteriuria
41. Renata Y (2013). Urinary concentration of cytokines in children with acute pyelonephritis. *Eur J Pediatr*. [PMID 23389820](https://pubmed.ncbi.nlm.nih.gov/23389820/) — urinary cytokine concentrations in acute pyelonephritis
42. Sheu JN (2009). The role of serum and urine interleukin-8 on acute pyelonephritis and subsequent renal scarring in children. *Pediatr Infect Dis J*. [PMID 19687772](https://pubmed.ncbi.nlm.nih.gov/19687772/) — serum and urine IL-8, acute pyelonephritis and subsequent scarring
43. Mercado-Evans V (2025). Tamm-Horsfall protein augments neutrophil NETosis during urinary tract infection. *JCI Insight*. [PMID 39589812](https://pubmed.ncbi.nlm.nih.gov/39589812/) — Tamm-Horsfall protein and neutrophil NETosis

## 5. 섬유화와 신기능 소실 · Fibrosis and nephron loss

44. Liu Y (2011). Cellular and molecular mechanisms of renal fibrosis. *Nat Rev Nephrol*. [PMID 22009250](https://pubmed.ncbi.nlm.nih.gov/22009250/) — cellular and molecular mechanisms of renal fibrosis
45. Liu Y (2006). Renal fibrosis: new insights into the pathogenesis and therapeutics. *Kidney Int*. [PMID 16408108](https://pubmed.ncbi.nlm.nih.gov/16408108/) — renal fibrosis: pathogenesis and therapeutics
46. Grgic I (2014). Translational profiles of medullary myofibroblasts during kidney fibrosis. *J Am Soc Nephrol*. [PMID 24652793](https://pubmed.ncbi.nlm.nih.gov/24652793/) — medullary myofibroblasts in kidney fibrosis — the MYO state
47. Eddy AA (2005). Progression in chronic kidney disease. *Adv Chronic Kidney Dis*. [PMID 16198274](https://pubmed.ncbi.nlm.nih.gov/16198274/) — progression in chronic kidney disease
48. Remuzzi G (1998). Pathophysiology of progressive nephropathies. *N Engl J Med*. [PMID 9811921](https://pubmed.ncbi.nlm.nih.gov/9811921/) — pathophysiology of progressive nephropathies — hyperfiltration term
49. Jafar TH (2001). Proteinuria as a modifiable risk factor for the progression of non-diabetic renal disease. *Kidney Int*. [PMID 11532109](https://pubmed.ncbi.nlm.nih.gov/11532109/) — proteinuria as a modifiable risk factor — the progression threshold
50. Wühl E (2009). Strict blood-pressure control and progression of renal failure in children. *N Engl J Med*. [PMID 19846849](https://pubmed.ncbi.nlm.nih.gov/19846849/) — ESCAPE: blood-pressure control and progression in children
51. Ruggenenti P (1999). Renoprotective properties of ACE-inhibition in non-diabetic nephropathies with non-nephrotic proteinuria. *Lancet*. [PMID 10437863](https://pubmed.ncbi.nlm.nih.gov/10437863/) — REIN: renoprotection by ACE inhibition in non-nephrotic proteinuria

## 6. 약동학·약력학 · Pharmacokinetics and pharmacodynamics

52. Craig WA (1998). Pharmacokinetic/pharmacodynamic parameters: rationale for antibacterial dosing of mice and men. *Clin Infect Dis*. [PMID 9455502](https://pubmed.ncbi.nlm.nih.gov/9455502/) — PK/PD parameters and antibacterial dosing
53. Forrest A (1993). Pharmacodynamics of intravenous ciprofloxacin in seriously ill patients. *Antimicrob Agents Chemother*. [PMID 8517694](https://pubmed.ncbi.nlm.nih.gov/8517694/) — ciprofloxacin AUC/MIC target in patients
54. Bergan T (1989). Elimination of ciprofloxacin and three major metabolites and consequences of reduced renal function. *Chemotherapy*. [PMID 2612228](https://pubmed.ncbi.nlm.nih.gov/2612228/) — ciprofloxacin elimination and renal function
55. Daschner FD (1986). Penetration of ciprofloxacin into kidney, fat, muscle and skin tissue. *Eur J Clin Microbiol*. [PMID 2941285](https://pubmed.ncbi.nlm.nih.gov/2941285/) — ciprofloxacin penetration into kidney tissue — KPCIP
56. Hamon A (2026). Antibiotic penetration in the male urinary tract: a critical review of pharmacokinetic and pharmacodynamic evidence. *Infect Dis Now*. [PMID 42323087](https://pubmed.ncbi.nlm.nih.gov/42323087/) — antibiotic penetration in the urinary tract
57. Maaland MG (2024). Pharmacokinetic and pharmacodynamic evaluation of nitrofurantoin against Escherichia coli in a murine urinary tract infection model. *APMIS*. [PMID 38558445](https://pubmed.ncbi.nlm.nih.gov/38558445/) — nitrofurantoin PK/PD against E. coli in a urinary-tract model
58. Khamari B (2025). Unlocking Nitrofurantoin: Understanding Molecular Mechanisms of Action and Resistance in Enterobacterales. *Med Princ Pract*. [PMID 39471786](https://pubmed.ncbi.nlm.nih.gov/39471786/) — nitrofurantoin mechanism of action and resistance
59. Czock D (2007). Mechanism-based pharmacokinetic-pharmacodynamic modeling of antimicrobial drug effects. *J Pharmacokinet Pharmacodyn*. [PMID 17906920](https://pubmed.ncbi.nlm.nih.gov/17906920/) — mechanism-based PK/PD modelling of antimicrobial effects
60. Mohamed AF (2012). Pharmacokinetic-pharmacodynamic model for gentamicin and its adaptive resistance with predictions of dosing schedules in newborn infants. *Antimicrob Agents Chemother*. [PMID 22037853](https://pubmed.ncbi.nlm.nih.gov/22037853/) — PK/PD model with adaptive resistance

## 7. 내성 · Antimicrobial resistance

61. Kahlmeter G (2012). Antimicrobial susceptibility of Escherichia coli from community-acquired urinary tract infections in Europe: the ECO·SENS study revisited. *Int J Antimicrob Agents*. [PMID 22055529](https://pubmed.ncbi.nlm.nih.gov/22055529/) — ECO-SENS II: community E. coli susceptibility (strain draws)
62. Selekman RE (2018). Uropathogen Resistance and Antibiotic Prophylaxis: A Meta-analysis. *Pediatrics*. [PMID 29954832](https://pubmed.ncbi.nlm.nih.gov/29954832/) — prophylaxis and uropathogen resistance — the KSEL anchor
63. Grüneberg RN (1976). Long-term low-dose co-trimoxazole in prophylaxis of childhood urinary tract infection: bacteriological aspects. *Br Med J*. [PMID 974493](https://pubmed.ncbi.nlm.nih.gov/974493/) — bacteriological effects of long-term co-trimoxazole prophylaxis
64. Sullivan A (2001). Effect of antimicrobial agents on the ecological balance of human microflora. *Lancet Infect Dis*. [PMID 11871461](https://pubmed.ncbi.nlm.nih.gov/11871461/) — ecological effects of antimicrobials on the normal flora
65. Tandoğdu Z (2016). Antimicrobial resistance in urosepsis: outcomes from the multinational, multicenter global prevalence of infections in urology (GPIU) study 2003-2013. *World J Urol*. [PMID 26658886](https://pubmed.ncbi.nlm.nih.gov/26658886/) — antimicrobial resistance in urosepsis

