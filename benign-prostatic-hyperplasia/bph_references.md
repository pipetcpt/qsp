# Benign Prostatic Hyperplasia QSP model — references (v2, verified 2026-12-13)

Every PMID below was fetched from PubMed E-utilities and its title compared with the citation
(`python3 scripts/validate_refs.py benign-prostatic-hyperplasia/bph_references.md`). "Used for" says
where the paper enters the model: a fitted target, a held-out check, a falsifier, a fixed parameter,
or context only (map). Check IDs refer to `bph_calibration.csv`.

v1 listed 46 references; 12 PMIDs were correct. Seven entries could not be matched to any PubMed
record (among them a "QSP model for tadalafil in BPH", a tamsulosin population-PK paper and a GnRH
testosterone-suppression model), and several correct titles carried another paper's PMID.

---

## 1. Disease biology and natural history

1. **Berry SJ, et al. The development of human benign prostatic hyperplasia with age. J Urol. 1984;132(3):474-9.**
   <https://pubmed.ncbi.nlm.nih.gov/6206240/>
   Used for: Context: autopsy prevalence and age course of BPH.

2. **McNeal JE. Origin and evolution of benign prostatic enlargement. Invest Urol. 1978;15(4):340-5.**
   <https://pubmed.ncbi.nlm.nih.gov/75197/>
   Used for: Context (map): transition-zone origin of nodular hyperplasia.

3. **Roehrborn CG. Pathology of benign prostatic hyperplasia. Int J Impot Res. 2008;20 Suppl 3:S11-8.**
   <https://pubmed.ncbi.nlm.nih.gov/19002119/>
   Used for: Context (map): stromal–epithelial nodules, static and dynamic obstruction.

4. **Rhodes T, et al. Longitudinal prostate growth rates during 5 years in randomly selected community men 40 to 79 years old. J Urol. 1999;161(4):1174-9.**
   <https://pubmed.ncbi.nlm.nih.gov/10081864/>
   Used for: Fixed parameter G: untreated growth 1.6 %/year (check S3).

5. **Shapiro E, et al. Morphometric analysis of pediatric and nonhyperplastic prostate glands: evidence that BPH is not a unique stromal process. Prostate. 1997;33(3):177-82.**
   <https://pubmed.ncbi.nlm.nih.gov/9365545/>
   Used for: Context: stromal/epithelial/smooth-muscle composition of the gland.

6. **Marks LS, et al. Prostate tissue composition and response to finasteride in men with symptomatic benign prostatic hyperplasia. J Urol. 1997;157(6):2171-8.**
   <https://pubmed.ncbi.nlm.nih.gov/9146609/>
   Used for: Fitted: FE, EF, NP — finasteride 6 months: volume −21 %, inner-gland epithelium −55 %, PSA −48 %, stroma little changed (V1–V3); held-out serum DHT −74 % (H7).

7. **Guess HA, et al. Similar levels of urological symptoms have similar impact on Scottish and American men--although Scots report less symptoms. J Urol. 1993;150(5 Pt 2):1701-5.**
   <https://pubmed.ncbi.nlm.nih.gov/7692105/>
   Used for: Context: symptom score in community men.

8. **Parsons JK, et al. Metabolic factors associated with benign prostatic hyperplasia. J Clin Endocrinol Metab. 2006;91(7):2562-8.**
   <https://pubmed.ncbi.nlm.nih.gov/16608892/>
   Used for: Context (map): metabolic risk factors (not modelled).

9. **Gacci M, et al. Metabolic syndrome and benign prostatic enlargement: a systematic review and meta-analysis. BJU Int. 2015;115(1):24-31.**
   <https://pubmed.ncbi.nlm.nih.gov/24602293/>
   Used for: Context (map): metabolic syndrome and prostate volume (not modelled).

10. **De Nunzio C, et al. The controversial relationship between benign prostatic hyperplasia and prostate cancer: the role of inflammation. Eur Urol. 2011;60(1):106-17.**
    <https://pubmed.ncbi.nlm.nih.gov/21497433/>
    Used for: Context (map): chronic prostatic inflammation (not a state in v2).

11. **Nickel JC, et al. The relationship between prostate inflammation and lower urinary tract symptoms: examination of baseline data from the REDUCE trial. Eur Urol. 2008;54(6):1379-84.**
    <https://pubmed.ncbi.nlm.nih.gov/18036719/>
    Used for: Context (map): inflammation and symptom severity.

## 2. Androgens and 5α-reductase

12. **Bartsch G, et al. Dihydrotestosterone and the concept of 5alpha-reductase inhibition in human benign prostatic hyperplasia. World J Urol. 2002;19(6):413-25.**
    <https://pubmed.ncbi.nlm.nih.gov/12022710/>
    Used for: Context: type 1 and type 2 isoenzymes and their tissue distribution.

13. **Gisleskog PO, et al. A model for the turnover of dihydrotestosterone in the presence of the irreversible 5 alpha-reductase inhibitors GI198745 and finasteride. Clin Pharmacol Ther. 1998;64(6):636-47.**
    <https://pubmed.ncbi.nlm.nih.gov/9871428/>
    Used for: Model structure: enzyme turnover with irreversible inactivation; F2S = 0.80 (type 2 share of serum DHT); dutasteride ~3× finasteride potency on type 2 (KD2).

14. **Clark RV, et al. Marked suppression of dihydrotestosterone in men with benign prostatic hyperplasia by dutasteride, a dual 5alpha-reductase inhibitor. J Clin Endocrinol Metab. 2004;89(5):2179-84.**
    <https://pubmed.ncbi.nlm.nih.gov/15126539/>
    Used for: Fitted: KF2, KD1MX, KD1C — serum DHT at 24 weeks −70.8 % (finasteride), −94.7 % (dutasteride 0.5 mg), −98.4 % (5 mg) (H1–H3); held-out: testosterone rises but stays normal (H13).

15. **McConnell JD, et al. Finasteride, an inhibitor of 5 alpha-reductase, suppresses prostatic dihydrotestosterone in men with benign prostatic hyperplasia. J Clin Endocrinol Metab. 1992;74(3):505-8.**
    <https://pubmed.ncbi.nlm.nih.gov/1371291/>
    Used for: Fixed: DHTP0 10.3 and TPR0 0.7 nmol/kg; fitted P1L/PSER to intraprostatic DHT ≤ 15 % of control at 7 days (H8).

16. **Wurzel R, et al. The effect of dutasteride on intraprostatic dihydrotestosterone concentrations in men with benign prostatic hyperplasia. Prostate Cancer Prostatic Dis. 2007;10(2):149-54.**
    <https://pubmed.ncbi.nlm.nih.gov/17189955/>
    Used for: Fitted: intraprostatic DHT −94 % at 3 months (H9); held-out: intraprostatic T stays below control DHT (H12).

17. **Rittmaster R, et al. Effect of dutasteride on intraprostatic androgen levels in men with benign prostatic hyperplasia or prostate cancer. Urology. 2008;72(4):808-12.**
    <https://pubmed.ncbi.nlm.nih.gov/18718641/>
    Used for: Held-out: serum DHT −84 % at 2 weeks and ~−90 % at 1 month (H5, H6); intraprostatic −83 % at 2 weeks (H10, missed) and −90 % at 1 month (H11).

18. **Bramson HN, et al. Unique preclinical characteristics of GG745, a potent dual inhibitor of 5AR. J Pharmacol Exp Ther. 1997;282(3):1496-502.**
    <https://pubmed.ncbi.nlm.nih.gov/9316864/>
    Used for: Context: dutasteride inhibits both isoenzymes; slower inactivation of type 1.

## 3. Pharmacokinetics

19. **Steiner JF. Clinical pharmacokinetics and pharmacodynamics of finasteride. Clin Pharmacokinet. 1996;30(1):16-27.**
    <https://pubmed.ncbi.nlm.nih.gov/8846625/>
    Used for: Fixed finasteride PK (F 0.63, t½ 4.7–7.1 h; P1, P2); held-out: DHT suppressed for up to 4 days after one dose (H14), PSA halved (V11).

20. **Ohtawa M, et al. Pharmacokinetics and biochemical efficacy after single and multiple oral administration of N-(2-methyl-2-propyl)-3-oxo-4-aza-5 alpha-androst-1-ene-17 beta-carboxamide, a new type of specific competitive inhibitor of testosterone 5 alpha-reductase, in volunteers. Eur J Drug Metab Pharmacokinet. 1991;16(1):15-21.**
    <https://pubmed.ncbi.nlm.nih.gov/1657611/>
    Used for: Context: finasteride single- and multiple-dose PK.

21. **Gisleskog PO, et al. The pharmacokinetic modelling of GI198745 (dutasteride), a compound with parallel linear and nonlinear elimination. Br J Clin Pharmacol. 1999;47(1):53-8.**
    <https://pubmed.ncbi.nlm.nih.gov/10073740/>
    Used for: Fixed dutasteride PK: V 511 L, saturable CL max 6.2 L/h, Km 0.96 ng/mL; linear CL refitted for older BPH patients (P4–P6).

22. **Forgue ST, et al. Tadalafil pharmacokinetics in healthy subjects. Br J Clin Pharmacol. 2006;61(3):280-8.**
    <https://pubmed.ncbi.nlm.nih.gov/16487221/>
    Used for: Fixed tadalafil PK: CL/F 2.48 L/h, Vz/F 62.6 L, t½ 17.5 h; checks Cmax, tmax, accumulation 1.6 and dose proportionality (P7–P9, S7).

23. **Forgue ST, et al. Effects of gender, age, diabetes mellitus and renal and hepatic impairment on tadalafil pharmacokinetics. Br J Clin Pharmacol. 2007;63(1):24-35.**
    <https://pubmed.ncbi.nlm.nih.gov/16869816/>
    Used for: Context: no clinically relevant age effect on tadalafil PK.

24. **Franco-Salinas G, et al. Pharmacokinetics and pharmacodynamics of tamsulosin in its modified-release and oral controlled absorption system formulations. Clin Pharmacokinet. 2010;49(3):177-88.**
    <https://pubmed.ncbi.nlm.nih.gov/20170206/>
    Used for: Fixed: tamsulosin MR bioavailability ~100 %, high α1-acid glycoprotein binding, little age effect.

25. **Chung M, et al. Clinical pharmacokinetics of doxazosin in a controlled-release gastrointestinal therapeutic system (GITS) formulation. Br J Clin Pharmacol. 1999;48(5):678-87.**
    <https://pubmed.ncbi.nlm.nih.gov/10594469/>
    Used for: Context: doxazosin PK, no age effect (standard-release parameters from the label).

## 4. Clinical trials — 5α-reductase inhibitors

26. **Gormley GJ, et al. The effect of finasteride in men with benign prostatic hyperplasia. N Engl J Med. 1992;327(17):1185-91.**
    <https://pubmed.ncbi.nlm.nih.gov/1383816/>
    Used for: Fitted BULK: finasteride Qmax +1.6 vs +0.2 mL/s at 12 months (F5); held-out volume −19 % vs −3 % (V5, missed).

27. **McConnell JD, et al. The effect of finasteride on the risk of acute urinary retention and the need for surgical treatment among men with benign prostatic hyperplasia. N Engl J Med. 1998;338(9):557-63.**
    <https://pubmed.ncbi.nlm.nih.gov/9475762/>
    Used for: Fitted (PLESS): placebo AUR 7 % and surgery 10 % at 4 y, finasteride risk reductions 57 % and 55 % (E1–E4); placebo symptom change −1.3 (F6); held-out finasteride −3.3 (F7).

28. **Roehrborn CG, et al. Serum prostate-specific antigen concentration is a powerful predictor of acute urinary retention and need for surgery in men with clinical benign prostatic hyperplasia. Urology. 1999;53(3):473-80.**
    <https://pubmed.ncbi.nlm.nih.gov/10096369/>
    Used for: Model structure: AUR and surgery hazards rise with prostate volume.

29. **Roehrborn CG, et al. Serum prostate-specific antigen as a predictor of prostate volume in men with benign prostatic hyperplasia. Urology. 1999;53(3):581-9.**
    <https://pubmed.ncbi.nlm.nih.gov/10096388/>
    Used for: Virtual population: log-linear PSA–volume relation.

30. **Roehrborn CG, et al. Serum prostate-specific antigen and prostate volume predict long-term changes in symptoms and flow rate: results of a four-year, randomized trial comparing finasteride versus placebo. Urology. 1999;54(4):662-9.**
    <https://pubmed.ncbi.nlm.nih.gov/10510925/>
    Used for: Model structure: larger glands progress more and respond more to 5ARIs.

31. **Marberger MJ, et al. Prostate volume and serum prostate-specific antigen as predictors of acute urinary retention. Combined experience from three large multinational placebo-controlled trials. Eur Urol. 2000;38(5):563-8.**
    <https://pubmed.ncbi.nlm.nih.gov/11096237/>
    Used for: Fitted AEXP: 2-year placebo AUR 4.2 % (≥ 40 mL) vs 1.6 % (< 40 mL) (E5, E6).

32. **Roehrborn CG, et al. Efficacy and safety of a dual inhibitor of 5-alpha-reductase types 1 and 2 (dutasteride) in men with benign prostatic hyperplasia. Urology. 2002;60(3):434-41.**
    <https://pubmed.ncbi.nlm.nih.gov/12350480/>
    Used for: Held-out (ARIA): serum DHT −90.2 %, volume −25.7 %, IPSS −4.5, Qmax +2.2, AUR −57 %, surgery −48 % at 24 months (H4, V4, F8, F9, E7, E8).

33. **Nickel JC, et al. Comparison of dutasteride and finasteride for treating benign prostatic hyperplasia: the Enlarged Prostate International Comparator Study (EPICS). BJU Int. 2011;108(3):388-94.**
    <https://pubmed.ncbi.nlm.nih.gov/21631695/>
    Used for: Held-out: no difference in volume reduction at 12 months (V6, V6b, V6c).

34. **Andriole GL, et al. Effect of dutasteride on the risk of prostate cancer. N Engl J Med. 2010;362(13):1192-202.**
    <https://pubmed.ncbi.nlm.nih.gov/20357281/>
    Used for: Context: long-term dutasteride exposure; PSA interpretation on 5ARI.

35. **Roehrborn CG. The utility of serum prostatic-specific antigen in the management of men with benign prostatic hyperplasia. Int J Impot Res. 2008;20 Suppl 3:S19-26.**
    <https://pubmed.ncbi.nlm.nih.gov/19002120/>
    Used for: Context: PSA as volume surrogate; halving on 5ARI.

36. **Brändle E, et al. Serum half-life time determination of free and total prostate-specific antigen following radical prostatectomy--a critical assessment. Urology. 1999;53(4):722-30.**
    <https://pubmed.ncbi.nlm.nih.gov/10197847/>
    Used for: Fixed KPSA: total PSA terminal t½ 2.7 days.

37. **Catalona WJ, et al. Use of the percentage of free prostate-specific antigen to enhance differentiation of prostate cancer from benign prostatic disease: a prospective multicenter clinical trial. JAMA. 1998;279(19):1542-7.**
    <https://pubmed.ncbi.nlm.nih.gov/9605898/>
    Used for: Context (map): PSA as a biomarker.

## 5. Clinical trials — α1-blockers and combinations

38. **Lepor H. Phase III multicenter placebo-controlled study of tamsulosin in benign prostatic hyperplasia. Tamsulosin Investigator Group. Urology. 1998;51(6):892-900.**
    <https://pubmed.ncbi.nlm.nih.gov/9609623/>
    Used for: Fixed KTONE: Qmax responds within 4–8 hours of the first dose.

39. **Lepor H. Long-term evaluation of tamsulosin in benign prostatic hyperplasia: placebo-controlled, double-blind extension of phase III trial. Tamsulosin Investigator Group. Urology. 1998;51(6):901-6.**
    <https://pubmed.ncbi.nlm.nih.gov/9609624/>
    Used for: Context: tamsulosin effect sustained over 1 year.

40. **Lepor H, et al. The efficacy of terazosin, finasteride, or both in benign prostatic hyperplasia. Veterans Affairs Cooperative Studies Benign Prostatic Hyperplasia Study Group. N Engl J Med. 1996;335(8):533-9.**
    <https://pubmed.ncbi.nlm.nih.gov/8684407/>
    Used for: Fitted DYN, IA_S: α-blocker −3.5 IPSS and +1.3 mL/s vs placebo at 1 y (F1, F2); held-out placebo (F3, F4); falsifier: finasteride no better than placebo in 37.5 mL glands (X1, X2).

41. **Djavan B, Marberger M. A meta-analysis on the efficacy and tolerability of alpha1-adrenoceptor antagonists in patients with lower urinary tract symptoms suggestive of benign prostatic obstruction. Eur Urol. 1999;36(1):1-13.**
    <https://pubmed.ncbi.nlm.nih.gov/10364649/>
    Used for: Assumption: all α1-blockers equally effective at full dose (doxazosin 8 mg stands in for terazosin 10 mg).

42. **Djavan B, et al. State of the art on the efficacy and tolerability of alpha1-adrenoceptor antagonists in patients with lower urinary tract symptoms suggestive of benign prostatic hyperplasia. Urology. 2004;64(6):1081-8.**
    <https://pubmed.ncbi.nlm.nih.gov/15596173/>
    Used for: Context: class efficacy and tolerability.

43. **Schwinn DA, Roehrborn CG. Alpha1-adrenoceptor subtypes and lower urinary tract symptoms. Int J Urol. 2008;15(3):193-9.**
    <https://pubmed.ncbi.nlm.nih.gov/18304211/>
    Used for: Model structure: α1A on prostate smooth muscle (TONE) and α1D on bladder/spinal afferents (IA_S storage effect).

44. **Chapple CR, et al. Silodosin therapy for lower urinary tract symptoms in men with suspected benign prostatic hyperplasia: results of an international, randomized, double-blind, placebo- and active-controlled clinical trial performed in Europe. Eur Urol. 2011;59(3):342-52.**
    <https://pubmed.ncbi.nlm.nih.gov/21109344/>
    Used for: Context: placebo response in α-blocker trials.

45. **Debruyne FM, et al. Sustained-release alfuzosin, finasteride and the combination of both in the treatment of benign prostatic hyperplasia. European ALFIN Study Group. Eur Urol. 1998;34(3):169-75.**
    <https://pubmed.ncbi.nlm.nih.gov/9732187/>
    Used for: Context: early combination trial (no added benefit in small glands at 6 months).

46. **McConnell JD, et al. The long-term effect of doxazosin, finasteride, and combination therapy on the clinical progression of benign prostatic hyperplasia. N Engl J Med. 2003;349(25):2387-98.**
    <https://pubmed.ncbi.nlm.nih.gov/14681504/>
    Used for: Falsifiers: doxazosin does not significantly reduce AUR or invasive therapy (X4, X5); held-out finasteride and combination risk reductions (E9–E12, full text).

47. **Bautista OM, et al. Study design of the Medical Therapy of Prostatic Symptoms (MTOPS) trial. Control Clin Trials. 2003;24(2):224-43.**
    <https://pubmed.ncbi.nlm.nih.gov/12689743/>
    Used for: MTOPS baseline (mean volume ~36 mL) and doxazosin titration to 8 mg.

48. **Roehrborn CG, et al. The effects of dutasteride, tamsulosin and combination therapy on lower urinary tract symptoms in men with benign prostatic hyperplasia and prostatic enlargement: 2-year results from the CombAT study. J Urol. 2008;179(2):616-21.**
    <https://pubmed.ncbi.nlm.nih.gov/18082216/>
    Used for: Held-out: combination better than dutasteride from month 3 and tamsulosin from month 9 (abstract); 2-year IPSS and Qmax by arm (full text).

49. **Roehrborn CG, et al. The effects of combination therapy with dutasteride and tamsulosin on clinical outcomes in men with symptomatic benign prostatic hyperplasia: 4-year results from the CombAT study. Eur Urol. 2010;57(1):123-31.**
    <https://pubmed.ncbi.nlm.nih.gov/19825505/>
    Used for: Held-out: 4-year volume, IPSS, Qmax and AUR-or-surgery by arm (full text; V7–V9, F20–F30, E13–E15).

50. **Barkin J, et al. Alpha-blocker therapy can be withdrawn in the majority of men following initial combination therapy with the dual 5alpha-reductase inhibitor dutasteride. Eur Urol. 2003;44(4):461-6.**
    <https://pubmed.ncbi.nlm.nih.gov/14499682/>
    Used for: Context: α-blocker withdrawal after combination (scenario idea for the Shiny app).

51. **Roehrborn CG, et al. Efficacy and safety of a fixed-dose combination of dutasteride and tamsulosin treatment (Duodart®) compared with watchful waiting with initiation of tamsulosin therapy if symptoms do not improve, both provided with lifestyle advice, in the management of treatment-naïve men with moderately symptomatic benign prostatic hyperplasia: 2-year CONDUCT study results. BJU Int. 2015;116(3):450-9.**
    <https://pubmed.ncbi.nlm.nih.gov/25565364/>
    Used for: Context: watchful waiting versus combination.

## 6. Clinical trials — tadalafil

52. **Roehrborn CG, et al. Tadalafil administered once daily for lower urinary tract symptoms secondary to benign prostatic hyperplasia: a dose finding study. J Urol. 2008;180(4):1228-34.**
    <https://pubmed.ncbi.nlm.nih.gov/18722631/>
    Used for: Fitted EMAX_TD, EC_TAD, HILL_TD, PMAX: placebo −2.3, tadalafil 2.5/5/10/20 mg −3.9/−4.9/−5.2/−5.2 (F10–F14); falsifier: no Qmax effect (X3).

53. **Oelke M, et al. Monotherapy with tadalafil or tamsulosin similarly improved lower urinary tract symptoms suggestive of benign prostatic hyperplasia in an international, randomised, parallel, placebo-controlled clinical trial. Eur Urol. 2012;61(5):917-25.**
    <https://pubmed.ncbi.nlm.nih.gov/22297243/>
    Used for: Fitted EC_TAM, KTDE: tamsulosin −1.5 and tadalafil −2.1 vs placebo at 12 weeks, tadalafil −1.5 at week 1 (F15, F16, F18); held-out tamsulosin −1.5 at week 1 (F17).

54. **Chapple CR, et al. Effect of tadalafil on male lower urinary tract symptoms: an integrated analysis of storage and voiding international prostate symptom subscores from four randomised controlled trials. Eur Urol. 2015;67(1):114-122.**
    <https://pubmed.ncbi.nlm.nih.gov/25301757/>
    Used for: Model structure: tadalafil improves storage and voiding subscores without changing Qmax (effect on the storage/afferent component).

55. **Andersson KE, et al. Tadalafil for the treatment of lower urinary tract symptoms secondary to benign prostatic hyperplasia: pathophysiology and mechanism(s) of action. Neurourol Urodyn. 2011;30(3):292-301.**
    <https://pubmed.ncbi.nlm.nih.gov/21284024/>
    Used for: Context (map): NO–cGMP in prostate, bladder and afferents.

## 7. Guidelines and measurement

56. **Lerner LB, et al. Management of Lower Urinary Tract Symptoms Attributed to Benign Prostatic Hyperplasia: AUA GUIDELINE PART I-Initial Work-up and Medical Management. J Urol. 2021;206(4):806-817.**
    <https://pubmed.ncbi.nlm.nih.gov/34384237/>
    Used for: Context: treatment scenarios (α-blocker, 5ARI, combination, PDE5 inhibitor).

57. **Lerner LB, et al. Management of Lower Urinary Tract Symptoms Attributed to Benign Prostatic Hyperplasia: AUA GUIDELINE PART II-Surgical Evaluation and Treatment. J Urol. 2021;206(4):818-826.**
    <https://pubmed.ncbi.nlm.nih.gov/34384236/>
    Used for: Context: surgery as an outcome.

58. **Schäfer W, et al. Good urodynamic practices: uroflowmetry, filling cystometry, and pressure-flow studies. Neurourol Urodyn. 2002;21(3):261-74.**
    <https://pubmed.ncbi.nlm.nih.gov/11948720/>
    Used for: Model structure: Qmax as a function of outlet resistance (LAMQ = 0.5, orifice flow).

---

## 8. Added by the parallel-session cross-check (2026-12-13)

59. **Peters CA, Walsh PC. The effect of nafarelin acetate, a luteinizing-hormone-releasing hormone agonist, on benign prostatic hyperplasia. N Engl J Med. 1987;317(10):599-604.**
    <https://pubmed.ncbi.nlm.nih.gov/2441256/>
    Used for: Held-out androgen-withdrawal checks C1–C3 (volume 75.8 % of initial at 6 months, plateau after 4 months, 99 % six months after stopping).

60. **Casabé A, et al. Efficacy and safety of the coadministration of tadalafil once daily with finasteride for 6 months in men with lower urinary tract symptoms and prostatic enlargement secondary to benign prostatic hyperplasia. J Urol. 2014;191(3):727-33.**
    <https://pubmed.ncbi.nlm.nih.gov/24096118/>
    Used for: Held-out checks C4–C6 (tadalafil + finasteride minus finasteride IPSS −1.7, −1.4, −1.0 at weeks 4, 12, 26).

Parameters taken from product labels (not PubMed records): tamsulosin clearance 2.88 L/h, volume 16 L and
t½ 14–15 h in patients; doxazosin bioavailability 0.65 and t½ ~22 h; dutasteride single-dose Cmax ~2.5 ng/mL
and steady state ~40 ng/mL; finasteride Cmax 37 ng/mL. Numbers marked "full text" in `bph_calibration.csv`
come from the trial papers' results sections rather than their abstracts.
