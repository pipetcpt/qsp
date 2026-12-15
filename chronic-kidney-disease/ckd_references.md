# Chronic Kidney Disease (CKD) — 참고문헌 / References

만성 신부전 QSP 모델 v2(`ckd_qsp_model.dot` · `ckd_mrgsolve_model.R` · `ckd_shiny_app.R`)의
근거 문헌입니다. 아래 **61편**은 모두 PubMed E-utilities로 PMID·제목·저널·연도를
확인했습니다 (`python3 ../scripts/validate_refs.py ckd_references.md`). v1 목록은 40편 중
3편만 맞았으므로 전면 교체했습니다 (검증 보고서 §2 참조).

**[보정]** 표시는 모델 파라미터를 맞추는 데 쓴 문헌, **[검증]** 표시는 보정에 쓰지 않고
결과와 비교만 한 문헌입니다. 수치는 `ckd_validation_anchors.csv`에 정리되어 있습니다.

> ⚠️ 교육·연구용 모델 문서이며 진료 지침을 대체하지 않습니다.

---

## A. 정의·역학·진행 (Definition, epidemiology, progression)

1. **Kidney Disease: Improving Global Outcomes (KDIGO) CKD Work Group.** KDIGO 2024 Clinical Practice Guideline for the Evaluation and Management of Chronic Kidney Disease. *Kidney Int* 2024. [PMID 38490803](https://pubmed.ncbi.nlm.nih.gov/38490803/)
2. **Levey AS, Coresh J.** Chronic kidney disease. *Lancet* 2012. [PMID 21840587](https://pubmed.ncbi.nlm.nih.gov/21840587/)
3. **GBD Chronic Kidney Disease Collaboration.** Global, regional, and national burden of chronic kidney disease, 1990-2017: a systematic analysis for the Global Burden of Disease Study 2017. *Lancet* 2020. [PMID 32061315](https://pubmed.ncbi.nlm.nih.gov/32061315/)
4. **Jha V et al.** Chronic kidney disease: global dimension and perspectives. *Lancet* 2013. [PMID 23727169](https://pubmed.ncbi.nlm.nih.gov/23727169/)
5. **Levey AS et al.** A new equation to estimate glomerular filtration rate. *Ann Intern Med* 2009. [PMID 19414839](https://pubmed.ncbi.nlm.nih.gov/19414839/)
6. **Inker LA et al.** New Creatinine- and Cystatin C-Based Equations to Estimate GFR without Race. *N Engl J Med* 2021. [PMID 34554658](https://pubmed.ncbi.nlm.nih.gov/34554658/)
7. **Coresh J et al.** Decline in estimated glomerular filtration rate and subsequent risk of end-stage renal disease and mortality. *JAMA* 2014. [PMID 24892770](https://pubmed.ncbi.nlm.nih.gov/24892770/) — 40 %/57 % eGFR decline as surrogate endpoints (model readout).
8. **Tangri N et al.** A predictive model for progression of chronic kidney disease to kidney failure. *JAMA* 2011. [PMID 21482743](https://pubmed.ncbi.nlm.nih.gov/21482743/)
9. **Go AS et al.** Chronic kidney disease and the risks of death, cardiovascular events, and hospitalization. *N Engl J Med* 2004. [PMID 15385656](https://pubmed.ncbi.nlm.nih.gov/15385656/)
10. **Matsushita K et al.** Association of estimated glomerular filtration rate and albuminuria with all-cause and cardiovascular mortality in general population cohorts: a collaborative meta-analysis. *Lancet* 2010. [PMID 20483451](https://pubmed.ncbi.nlm.nih.gov/20483451/)
11. **Heerspink HJL et al.** Change in albuminuria as a surrogate endpoint for progression of kidney disease: a meta-analysis of treatment effects in randomised clinical trials. *Lancet Diabetes Endocrinol* 2019. [PMID 30635226](https://pubmed.ncbi.nlm.nih.gov/30635226/)

## B. 과여과 가설·사구체 혈역학 (Hyperfiltration and glomerular hemodynamics)

12. **Hostetter TH et al.** Hyperfiltration in remnant nephrons: a potentially adverse response to renal ablation. *Am J Physiol* 1981. [PMID 7246778](https://pubmed.ncbi.nlm.nih.gov/7246778/) — SNGFR ∝ N^−a loop.
13. **Brenner BM et al.** Dietary protein intake and the progressive nature of kidney disease: the role of hemodynamically mediated glomerular injury in the pathogenesis of progressive glomerular sclerosis in aging, renal ablation, and intrinsic renal disease. *N Engl J Med* 1982. [PMID 7050706](https://pubmed.ncbi.nlm.nih.gov/7050706/)
14. **Remuzzi G, Bertani T.** Pathophysiology of progressive nephropathies. *N Engl J Med* 1998. [PMID 9811921](https://pubmed.ncbi.nlm.nih.gov/9811921/) — proteinuria → tubulointerstitial inflammation arm.
15. **Cherney DZ et al.** Renal hemodynamic effect of sodium-glucose cotransporter 2 inhibition in patients with type 1 diabetes mellitus. *Circulation* 2014. [PMID 24334175](https://pubmed.ncbi.nlm.nih.gov/24334175/) — SGLT2i → TGF → afferent constriction (dDM, dTGF).
16. **Hallow KM et al.** Primary proximal tubule hyperreabsorption and impaired tubular transport counterregulation determine glomerular hyperfiltration in diabetes: a modeling analysis. *Am J Physiol Renal Physiol* 2017. [PMID 28148531](https://pubmed.ncbi.nlm.nih.gov/28148531/)
17. **Layton AT, Vallon V.** SGLT2 inhibition in a kidney with reduced nephron number: modeling and analysis of solute transport and metabolism. *Am J Physiol Renal Physiol* 2018. [PMID 29361669](https://pubmed.ncbi.nlm.nih.gov/29361669/) — tubular O2 demand (dHyp).
18. **Holtkamp FA et al.** An acute fall in estimated glomerular filtration rate during treatment with losartan predicts a slower decrease in long-term renal function. *Kidney Int* 2011. [PMID 21451458](https://pubmed.ncbi.nlm.nih.gov/21451458/) — **[검증]** dip ↔ chronic-slope link.

## C. 염증·섬유화 (Inflammation and fibrosis)

19. **Humphreys BD.** Mechanisms of Renal Fibrosis. *Annu Rev Physiol* 2018. [PMID 29068765](https://pubmed.ncbi.nlm.nih.gov/29068765/)
20. **Kolkhof P et al.** Finerenone, a novel selective nonsteroidal mineralocorticoid receptor antagonist protects from rat cardiorenal injury. *J Cardiovasc Pharmacol* 2014. [PMID 24621652](https://pubmed.ncbi.nlm.nih.gov/24621652/) — MR → macrophage/TGF-β arm (mMR).
21. **Souma T et al.** Plasticity of renal erythropoietin-producing cells governs fibrosis. *J Am Soc Nephrol* 2013. [PMID 23833259](https://pubmed.ncbi.nlm.nih.gov/23833259/) — fibrosis ↔ EPO capacity.

## D. RAS 차단 임상시험 (RAS blockade trials)

22. **Lewis EJ et al.** The effect of angiotensin-converting-enzyme inhibition on diabetic nephropathy. *N Engl J Med* 1993. [PMID 8413456](https://pubmed.ncbi.nlm.nih.gov/8413456/)
23. **Brenner BM et al.; RENAAL.** Effects of losartan on renal and cardiovascular outcomes in patients with type 2 diabetes and nephropathy. *N Engl J Med* 2001. [PMID 11565518](https://pubmed.ncbi.nlm.nih.gov/11565518/) — **[보정]** proteinuria −35 %; **[검증]** doubling-of-creatinine RR −25 %.
24. **Parving HH et al.; IRMA-2.** The effect of irbesartan on the development of diabetic nephropathy in patients with type 2 diabetes. *N Engl J Med* 2001. [PMID 11565519](https://pubmed.ncbi.nlm.nih.gov/11565519/)
25. **The GISEN Group; REIN.** Randomised placebo-controlled trial of effect of ramipril on decline in glomerular filtration rate and risk of terminal renal failure in proteinuric, non-diabetic nephropathy. *Lancet* 1997. [PMID 9217756](https://pubmed.ncbi.nlm.nih.gov/9217756/)
26. **Jafar TH et al.** Angiotensin-converting enzyme inhibitors and progression of nondiabetic renal disease. A meta-analysis of patient-level data. *Ann Intern Med* 2001. [PMID 11453706](https://pubmed.ncbi.nlm.nih.gov/11453706/)
27. **Parving HH et al.; ALTITUDE.** Cardiorenal end points in a trial of aliskiren for type 2 diabetes. *N Engl J Med* 2012. [PMID 23121378](https://pubmed.ncbi.nlm.nih.gov/23121378/) — why dual RAS blockade is not a scenario.

## E. SGLT2 억제제 임상시험 (SGLT2 inhibitor trials)

28. **Heerspink HJL et al.; DAPA-CKD.** Dapagliflozin in Patients with Chronic Kidney Disease. *N Engl J Med* 2020. [PMID 32970396](https://pubmed.ncbi.nlm.nih.gov/32970396/)
29. **Heerspink HJL et al.** Effect of dapagliflozin on the rate of decline in kidney function in patients with chronic kidney disease with and without type 2 diabetes: a prespecified analysis from the DAPA-CKD trial. *Lancet Diabetes Endocrinol* 2021. [PMID 34619108](https://pubmed.ncbi.nlm.nih.gov/34619108/) — **[보정]** T2D acute dip −2.61, chronic slope +2.26 mL/min/1.73 m²/y.
30. **Jongs N et al.** Effect of dapagliflozin on urinary albumin excretion in patients with chronic kidney disease with and without type 2 diabetes: a prespecified analysis from the DAPA-CKD trial. *Lancet Diabetes Endocrinol* 2021. [PMID 34619106](https://pubmed.ncbi.nlm.nih.gov/34619106/) — **[보정]** T2D UACR −35.1 %.
31. **Perkovic V et al.; CREDENCE.** Canagliflozin and Renal Outcomes in Type 2 Diabetes and Nephropathy. *N Engl J Med* 2019. [PMID 30990260](https://pubmed.ncbi.nlm.nih.gov/30990260/)
32. **The EMPA-KIDNEY Collaborative Group; Herrington WG.** Empagliflozin in Patients with Chronic Kidney Disease. *N Engl J Med* 2023. [PMID 36331190](https://pubmed.ncbi.nlm.nih.gov/36331190/)
33. **Wanner C et al.** Empagliflozin and Progression of Kidney Disease in Type 2 Diabetes. *N Engl J Med* 2016. [PMID 27299675](https://pubmed.ncbi.nlm.nih.gov/27299675/)
34. **Nuffield Department of Population Health Renal Studies Group; SMART-C.** Impact of diabetes on the effects of sodium glucose co-transporter-2 inhibitors on kidney outcomes: collaborative meta-analysis of large placebo-controlled trials. *Lancet* 2022. [PMID 36351458](https://pubmed.ncbi.nlm.nih.gov/36351458/)

## F. 비스테로이드성 MRA (finerenone)

35. **Bakris GL et al.; ARTS-DN.** Effect of Finerenone on Albuminuria in Patients With Diabetic Nephropathy: A Randomized Clinical Trial. *JAMA* 2015. [PMID 26325557](https://pubmed.ncbi.nlm.nih.gov/26325557/) — **[보정]** UACR ratio 0.79/0.76/0.67/0.62 at 7.5/10/15/20 mg (IC50FIN, uM).
36. **Bakris GL et al.; FIDELIO-DKD.** Effect of Finerenone on Chronic Kidney Disease Outcomes in Type 2 Diabetes. *N Engl J Med* 2020. [PMID 33264825](https://pubmed.ncbi.nlm.nih.gov/33264825/) — **[보정]** month-4 dip, chronic slope, UACR −31 %, K +0.23.
37. **Pitt B et al.; FIGARO-DKD.** Cardiovascular Events with Finerenone in Kidney Disease and Type 2 Diabetes. *N Engl J Med* 2021. [PMID 34449181](https://pubmed.ncbi.nlm.nih.gov/34449181/)
38. **Agarwal R et al.** Hyperkalemia Risk with Finerenone: Results from the FIDELIO-DKD Trial. *J Am Soc Nephrol* 2022. [PMID 34732509](https://pubmed.ncbi.nlm.nih.gov/34732509/)

## G. 약동학 (Pharmacokinetics)

39. **Meisel S et al.** Clinical pharmacokinetics of ramipril. *Clin Pharmacokinet* 1994. [PMID 8137599](https://pubmed.ncbi.nlm.nih.gov/8137599/) — ramiprilat accumulation with reduced GFR.
40. **Lo MW et al.** Pharmacokinetics of losartan, an angiotensin II receptor antagonist, and its active metabolite EXP3174 in humans. *Clin Pharmacol Ther* 1995. [PMID 8529329](https://pubmed.ncbi.nlm.nih.gov/8529329/)
41. **Heinig R, Eissing T.** The Pharmacokinetics of the Nonsteroidal Mineralocorticoid Receptor Antagonist Finerenone. *Clin Pharmacokinet* 2023. [PMID 37875671](https://pubmed.ncbi.nlm.nih.gov/37875671/)
42. **Kasichayanula S et al.** Clinical pharmacokinetics and pharmacodynamics of dapagliflozin, a selective inhibitor of sodium-glucose co-transporter type 2. *Clin Pharmacokinet* 2014. [PMID 24105299](https://pubmed.ncbi.nlm.nih.gov/24105299/)
43. **Macdougall IC et al.** Clinical pharmacokinetics of epoetin (recombinant human erythropoietin). *Clin Pharmacokinet* 1991. [PMID 2029809](https://pubmed.ncbi.nlm.nih.gov/2029809/)
44. **Groenendaal-van de Meent D et al.** Effect of Kidney Function and Dialysis on the Pharmacokinetics and Pharmacodynamics of Roxadustat, an Oral Hypoxia-Inducible Factor Prolyl Hydroxylase Inhibitor. *Eur J Drug Metab Pharmacokinet* 2021. [PMID 33165773](https://pubmed.ncbi.nlm.nih.gov/33165773/)

## H. 신성 빈혈 (Anemia of CKD)

45. **Babitt JL, Lin HY.** Mechanisms of anemia in CKD. *J Am Soc Nephrol* 2012. [PMID 22935483](https://pubmed.ncbi.nlm.nih.gov/22935483/)
46. **Astor BC et al.** Association of kidney function with anemia: the Third National Health and Nutrition Examination Survey (1988-1994). *Arch Intern Med* 2002. [PMID 12076240](https://pubmed.ncbi.nlm.nih.gov/12076240/) — **[검증]** Hb gradient across eGFR.
47. **Ly J et al.** Red blood cell survival in chronic renal failure. *Am J Kidney Dis* 2004. [PMID 15384023](https://pubmed.ncbi.nlm.nih.gov/15384023/) — lifespan shortening (dLS).
48. **Zaritsky J et al.** Hepcidin--a potential novel biomarker for iron status in chronic kidney disease. *Clin J Am Soc Nephrol* 2009. [PMID 19406957](https://pubmed.ncbi.nlm.nih.gov/19406957/)
49. **Chen N et al.** Roxadustat for Anemia in Patients with Kidney Disease Not Receiving Dialysis. *N Engl J Med* 2019. [PMID 31340089](https://pubmed.ncbi.nlm.nih.gov/31340089/) — **[보정]** Hb +1.9 vs −0.4 g/dL; **[검증]** hepcidin fall.
50. **Pfeffer MA et al.; TREAT.** A trial of darbepoetin alfa in type 2 diabetes and chronic kidney disease. *N Engl J Med* 2009. [PMID 19880844](https://pubmed.ncbi.nlm.nih.gov/19880844/)
51. **Singh AK et al.; CHOIR.** Correction of anemia with epoetin alfa in chronic kidney disease. *N Engl J Med* 2006. [PMID 17108343](https://pubmed.ncbi.nlm.nih.gov/17108343/)
52. **Drüeke TB et al.; CREATE.** Normalization of hemoglobin level in patients with chronic kidney disease and anemia. *N Engl J Med* 2006. [PMID 17108342](https://pubmed.ncbi.nlm.nih.gov/17108342/)

## I. CKD-MBD 및 심혈관 (Mineral-bone disorder and cardiovascular)

53. **Isakova T et al.** Fibroblast growth factor 23 is elevated before parathyroid hormone and phosphate in chronic kidney disease. *Kidney Int* 2011. [PMID 21389978](https://pubmed.ncbi.nlm.nih.gov/21389978/) — **[검증]** FGF23 rises first.
54. **Levin A et al.** Prevalence of abnormal serum vitamin D, PTH, calcium, and phosphorus in patients with chronic kidney disease: results of the study to evaluate early kidney disease. *Kidney Int* 2007. [PMID 17091124](https://pubmed.ncbi.nlm.nih.gov/17091124/) — **[검증]** PTH/calcitriol/phosphate by eGFR.
55. **Kuro-o M et al.** Mutation of the mouse klotho gene leads to a syndrome resembling ageing. *Nature* 1997. [PMID 9363890](https://pubmed.ncbi.nlm.nih.gov/9363890/)
56. **Hu MC et al.** Klotho deficiency causes vascular calcification in chronic kidney disease. *J Am Soc Nephrol* 2011. [PMID 21115613](https://pubmed.ncbi.nlm.nih.gov/21115613/)
57. **Gutiérrez OM et al.** Fibroblast growth factor 23 and mortality among patients undergoing hemodialysis. *N Engl J Med* 2008. [PMID 18687639](https://pubmed.ncbi.nlm.nih.gov/18687639/)
58. **Faul C et al.** FGF23 induces left ventricular hypertrophy. *J Clin Invest* 2011. [PMID 21985788](https://pubmed.ncbi.nlm.nih.gov/21985788/) — FGF23 term in LVMI target.
59. **Block GA et al.** Mineral metabolism, mortality, and morbidity in maintenance hemodialysis. *J Am Soc Nephrol* 2004. [PMID 15284307](https://pubmed.ncbi.nlm.nih.gov/15284307/)
60. **EVOLVE Trial Investigators; Chertow GM.** Effect of cinacalcet on cardiovascular disease in patients undergoing dialysis. *N Engl J Med* 2012. [PMID 23121374](https://pubmed.ncbi.nlm.nih.gov/23121374/)
61. **London GM.** Cardiovascular disease in chronic renal failure: pathophysiologic aspects. *Semin Dial* 2003. [PMID 12641870](https://pubmed.ncbi.nlm.nih.gov/12641870/)
