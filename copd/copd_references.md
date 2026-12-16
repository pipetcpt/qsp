# COPD QSP Model - Verified References

> Chronic Obstructive Pulmonary Disease - literature supporting the mechanistic map,
> the mrgsolve ODE model and its calibration targets.

**Every PubMed ID below was re-fetched from NCBI on 2026-12-16 and its title, first author,
journal and year checked against the citation printed here. All 77 match.**

The previous version of this file carried 52 references of which 32 pointed at unrelated
papers - a knee-osteoarthritis gait study in place of the GOLD report, a CPAP trial in place
of the COPD phenotype paper, and so on. That list was discarded and rebuilt from scratch.

---

## 1. Disease definition, epidemiology and natural history

1. **Global Initiative for Chronic Obstructive Lung Disease 2023 Report: GOLD Executive Summary**  
   Agustí A, Celli BR, Criner GJ, et al. *Am J Respir Crit Care Med. 2023;207(7):819-837.*  
   https://pubmed.ncbi.nlm.nih.gov/36856433/  
   Current GOLD framework: spirometric grades, the ABE assessment tool and the pharmacological treatment ladder the model's scenarios follow.

2. **Global and regional mortality from 235 causes of death for 20 age groups in 1990 and 2010: a systematic analysis for the Global Burden of Disease Study 2010**  
   Lozano R, Naghavi M, Foreman K, et al. *Lancet. 2012;380(9859):2095-128.*  
   https://pubmed.ncbi.nlm.nih.gov/23245604/  
   Global burden; COPD among the leading causes of death worldwide.

3. **The natural history of chronic airflow obstruction**  
   Fletcher C, Peto R. *Br Med J. 1977;1(6077):1645-8.*  
   https://pubmed.ncbi.nlm.nih.gov/871704/  
   The original natural-history study. Source of the idea the model encodes directly: susceptible smokers lose FEV1 faster, and cessation changes the slope rather than restoring the loss.

4. **Lung-Function Trajectories Leading to Chronic Obstructive Pulmonary Disease**  
   Lange P, Celli B, Agustí A, et al. *N Engl J Med. 2015;373(2):111-22.*  
   https://pubmed.ncbi.nlm.nih.gov/26154786/  
   Shows that COPD is reached by more than one trajectory - low peak FEV1 as well as rapid decline.

5. **Changes in forced expiratory volume in 1 second over time in COPD**  
   Vestbo J, Edwards LD, Scanlon PD, et al. *N Engl J Med. 2011;365(13):1184-92.*  
   https://pubmed.ncbi.nlm.nih.gov/21991892/  
   ECLIPSE. Mean post-bronchodilator decline 33 mL/yr with wide between-patient spread; emphysema and exacerbations mark faster decliners.

6. **Effects of smoking intervention and the use of an inhaled anticholinergic bronchodilator on the rate of decline of FEV1. The Lung Health Study**  
   Anthonisen NR, Connett JE, Kiley JP, et al. *JAMA. 1994;272(19):1497-505.*  
   https://pubmed.ncbi.nlm.nih.gov/7966841/  
   Lung Health Study. Calibration source for the model's two decline rates: sustained smokers lose about 54 mL/yr, sustained quitters about 31 mL/yr.

7. **Smoking and lung function of Lung Health Study participants after 11 years**  
   Anthonisen NR, Connett JE, Murray RP. *Am J Respir Crit Care Med. 2002;166(5):675-9.*  
   https://pubmed.ncbi.nlm.nih.gov/12204864/  
   Lung Health Study at 11 years; the separation between quitters and continuing smokers is maintained.

8. **Standards for the diagnosis and treatment of patients with COPD: a summary of the ATS/ERS position paper**  
   Celli BR, MacNee W, ATS/ERS Task Force. *Eur Respir J. 2004;23(6):932-46.*  
   https://pubmed.ncbi.nlm.nih.gov/15219010/  
   ATS/ERS standards; definitions of moderate and severe exacerbation used for the hazard the model integrates.

9. **Global Strategy for the Diagnosis, Management, and Prevention of Chronic Obstructive Lung Disease 2017 Report. GOLD Executive Summary**  
   Vogelmeier CF, Criner GJ, Martinez FJ, et al. *Am J Respir Crit Care Med. 2017;195(5):557-582.*  
   https://pubmed.ncbi.nlm.nih.gov/28128970/  
   GOLD 2017 report.

10. **Update on Clinical Aspects of Chronic Obstructive Pulmonary Disease**  
   Celli BR, Wedzicha JA. *N Engl J Med. 2019;381(13):1257-1266.*  
   https://pubmed.ncbi.nlm.nih.gov/31553837/  
   Clinical overview of diagnosis, phenotyping and management.

11. **Early chronic obstructive pulmonary disease: definition, assessment, and prevention**  
   Rennard SI, Drummond MB. *Lancet. 2015;385(9979):1778-1788.*  
   https://pubmed.ncbi.nlm.nih.gov/25943942/  
   Early COPD; rationale for modelling structural decline separately from reversible obstruction.

---

## 2. Pathology and pathogenesis

12. **The nature of small-airway obstruction in chronic obstructive pulmonary disease**  
   Hogg JC, Chu F, Utokaparch S, et al. *N Engl J Med. 2004;350(26):2645-53.*  
   https://pubmed.ncbi.nlm.nih.gov/15215480/  
   Small-airway obstruction is the dominant site of resistance; wall thickening and luminal mucus scale with GOLD stage. Basis for the model's mucus-dependent reversible FEV1 term.

13. **The pathology of chronic obstructive pulmonary disease**  
   Hogg JC, Timens W. *Annu Rev Pathol. 2009;4:435-59.*  
   https://pubmed.ncbi.nlm.nih.gov/18954287/  
   Pathology review covering small-airway remodelling and emphysematous destruction as separate contributors.

14. **Pathogenesis of chronic obstructive pulmonary disease**  
   Tuder RM, Petrache I. *J Clin Invest. 2012;122(8):2749-55.*  
   https://pubmed.ncbi.nlm.nih.gov/22850885/  
   Pathogenesis review: oxidative stress, protease-antiprotease imbalance, apoptosis and impaired repair.

15. **Inflammatory mechanisms in patients with chronic obstructive pulmonary disease**  
   Barnes PJ. *J Allergy Clin Immunol. 2016;138(1):16-27.*  
   https://pubmed.ncbi.nlm.nih.gov/27373322/  
   Inflammatory mechanisms; the macrophage/neutrophil/CD8 network the model abstracts into its NF-kB, IL-8 and neutrophil states.

16. **Chronic obstructive pulmonary disease phenotypes: the future of COPD**  
   Han MK, Agusti A, Calverley PM, et al. *Am J Respir Crit Care Med. 2010;182(5):598-604.*  
   https://pubmed.ncbi.nlm.nih.gov/20522794/  
   Phenotypes: emphysema-predominant, chronic bronchitis, frequent exacerbator, eosinophilic.

17. **Characterisation of COPD heterogeneity in the ECLIPSE cohort**  
   Agusti A, Calverley PM, Celli B, et al. *Respir Res. 2010;11(1):122.*  
   https://pubmed.ncbi.nlm.nih.gov/20831787/  
   ECLIPSE heterogeneity; exacerbation frequency and systemic inflammation are partly independent of FEV1.

18. **Cigarette smoking, preinvasive bronchial lesions, and autofluorescence bronchoscopy**  
   Moro-Sibilot D, Jeanmart M, Lantuejoul S, et al. *Chest. 2002;122(6):1902-8.*  
   https://pubmed.ncbi.nlm.nih.gov/12475824/  
   Cigarette smoke and preinvasive bronchial epithelial change.

---

## 3. Oxidative stress, HDAC2 and corticosteroid insensitivity

19. **Decreased histone deacetylase activity in chronic obstructive pulmonary disease**  
   Ito K, Ito M, Elliott WM, et al. *N Engl J Med. 2005;352(19):1967-76.*  
   https://pubmed.ncbi.nlm.nih.gov/15888697/  
   HDAC2 activity falls with disease severity and with smoking. This is the mechanism behind the model's HDAC2 term, which gates NF-kB transrepression by inhaled corticosteroid.

20. **Impaired inhibition by dexamethasone of cytokine release by alveolar macrophages from patients with chronic obstructive pulmonary disease**  
   Culpitt SV, Rogers DF, Shah P, et al. *Am J Respir Crit Care Med. 2003;167(1):24-31.*  
   https://pubmed.ncbi.nlm.nih.gov/12406856/  
   Alveolar macrophages from COPD patients resist dexamethasone suppression of IL-8 and TNF-alpha - the quantitative basis for the model's weak ICS effect on the neutrophilic channel.

21. **Corticosteroid resistance in patients with asthma and chronic obstructive pulmonary disease**  
   Barnes PJ. *J Allergy Clin Immunol. 2013;131(3):636-45.*  
   https://pubmed.ncbi.nlm.nih.gov/23360759/  
   Review of corticosteroid resistance and its oxidative-stress origin; also the basis for modelling type-2 suppression as HDAC2-independent.

---

## 4. Protease-antiprotease imbalance and emphysema

22. **Requirement for macrophage elastase for cigarette smoke-induced emphysema in mice**  
   Hautamaki RD, Kobayashi DK, Senior RM, et al. *Science. 1997;277(5334):2002-4.*  
   https://pubmed.ncbi.nlm.nih.gov/9302297/  
   Macrophage elastase (MMP-12) is required for smoke-induced emphysema in mice; supports the model's MMP-9/MMP term alongside neutrophil elastase.

23. **Oxidation of either methionine 351 or methionine 358 in alpha 1-antitrypsin causes loss of anti-neutrophil elastase activity**  
   Taggart C, Cervantes-Laurean D, Kim G, et al. *J Biol Chem. 2000;275(35):27258-65.*  
   https://pubmed.ncbi.nlm.nih.gov/10867014/  
   Oxidation of methionine 351 or 358 inactivates alpha-1 antitrypsin. This is the model's KOX_A1AT term, by which smoking lowers functional antiprotease.

24. **Alpha1-antitrypsin deficiency**  
   Stoller JK, Aboussouan LS. *Lancet. 2005;365(9478):2225-36.*  
   https://pubmed.ncbi.nlm.nih.gov/15978931/  
   Alpha-1 antitrypsin deficiency: genotype, emphysema risk and accelerated decline.

25. **Intravenous augmentation treatment and lung density in severe α1 antitrypsin deficiency (RAPID): a randomised, double-blind, placebo-controlled trial**  
   Chapman KR, Burdon JG, Piitulainen E, et al. *Lancet. 2015;386(9991):360-8.*  
   https://pubmed.ncbi.nlm.nih.gov/26026936/  
   RAPID. Augmentation slows CT lung-density loss in severe deficiency, confirming that the protease burden drives structural loss.

---

## 5. Neutrophils, cytokines and mucus

26. **Differences in interleukin-8 and tumor necrosis factor-alpha in induced sputum from patients with chronic obstructive pulmonary disease or asthma**  
   Keatings VM, Collins PD, Scott DM, et al. *Am J Respir Crit Care Med. 1996;153(2):530-4.*  
   https://pubmed.ncbi.nlm.nih.gov/8564092/  
   Sputum IL-8 and TNF-alpha are higher in COPD than in asthma or healthy smokers; source of the model's baseline sputum CXCL8 level.

27. **Airways obstruction, chronic expectoration, and rapid decline of FEV1 in smokers are associated with increased levels of sputum neutrophils**  
   Stănescu D, Sanna A, Veriter C, et al. *Thorax. 1996;51(3):267-71.*  
   https://pubmed.ncbi.nlm.nih.gov/8779129/  
   Sputum neutrophilia tracks chronic expectoration and rapid FEV1 decline, linking the model's neutrophil, mucus and decline terms.

28. **Effect of beta-agonists on inflammatory cells**  
   Barnes PJ. *J Allergy Clin Immunol. 1999;104(2 Pt 2):S10-7.*  
   https://pubmed.ncbi.nlm.nih.gov/10452784/  
   Beta-agonist effects on inflammatory cells and mucociliary function; basis for the model's beta2 clearance term.

---

## 6. Eosinophils and the gradient in inhaled-corticosteroid response

29. **Blood eosinophil counts, exacerbations, and response to the addition of inhaled fluticasone furoate to vilanterol in patients with chronic obstructive pulmonary disease: a secondary analysis of data from two parallel randomised controlled trials**  
   Pascoe S, Locantore N, Dransfield MT, et al. *Lancet Respir Med. 2015;3(6):435-42.*  
   https://pubmed.ncbi.nlm.nih.gov/25878028/  
   Blood eosinophil count predicts the exacerbation benefit of adding an inhaled corticosteroid. The model reproduces this gradient rather than hard-coding it.

30. **Predictors of exacerbation risk and response to budesonide in patients with chronic obstructive pulmonary disease: a post-hoc analysis of three randomised trials**  
   Bafadhel M, Peterson S, De Blas MA, et al. *Lancet Respir Med. 2018;6(2):117-126.*  
   https://pubmed.ncbi.nlm.nih.gov/29331313/  
   Budesonide response as a function of eosinophil count and exacerbation history.

31. **Acute exacerbations of chronic obstructive pulmonary disease: identification of biologic clusters and their biomarkers**  
   Bafadhel M, McKenna S, Terry S, et al. *Am J Respir Crit Care Med. 2011;184(6):662-71.*  
   https://pubmed.ncbi.nlm.nih.gov/21680942/  
   Biologic clusters of exacerbation: bacterial, viral, eosinophilic and pauci-inflammatory - the channels the model's hazard decomposes into.

32. **COPD sputum eosinophils: relationship to blood eosinophils and the effect of inhaled PDE4 inhibition**  
   Singh D, Watz H, Beeh KM, et al. *Eur Respir J. 2020;56(2).*  
   https://pubmed.ncbi.nlm.nih.gov/32341106/  
   Sputum versus blood eosinophils, and the effect of inhaled PDE4 inhibition.

---

## 7. Infection, bacterial colonisation and exacerbations

33. **Infection in the pathogenesis and course of chronic obstructive pulmonary disease**  
   Sethi S, Murphy TF. *N Engl J Med. 2008;359(22):2355-65.*  
   https://pubmed.ncbi.nlm.nih.gov/19038881/  
   Infection in pathogenesis and course; chronic colonisation sustains inflammation between events. The model's BACT state and its TLR drive on NF-kB.

34. **Bacterial infection in chronic obstructive pulmonary disease. A study of stable and exacerbated outpatients using the protected specimen brush**  
   Monsó E, Ruiz J, Rosell A, et al. *Am J Respir Crit Care Med. 1995;152(4 Pt 1):1316-20.*  
   https://pubmed.ncbi.nlm.nih.gov/7551388/  
   Bacteria recovered from the lower airway in stable as well as exacerbated patients - the colonisation baseline the model sets to 1.

35. **COPD exacerbations: defining their cause and prevention**  
   Wedzicha JA, Seemungal TA. *Lancet. 2007;370(9589):786-96.*  
   https://pubmed.ncbi.nlm.nih.gov/17765528/  
   Causes and prevention of exacerbations.

36. **Susceptibility to exacerbation in chronic obstructive pulmonary disease**  
   Hurst JR, Vestbo J, Anzueto A, et al. *N Engl J Med. 2010;363(12):1128-38.*  
   https://pubmed.ncbi.nlm.nih.gov/20843247/  
   ECLIPSE. The frequent-exacerbator phenotype is stable over time; prior history is the strongest predictor. The model's AE_HIST multiplier.

37. **Relationship between exacerbation frequency and lung function decline in chronic obstructive pulmonary disease**  
   Donaldson GC, Seemungal TA, Bhowmik A, et al. *Thorax. 2002;57(10):847-52.*  
   https://pubmed.ncbi.nlm.nih.gov/12324669/  
   Frequent exacerbations accelerate FEV1 decline; source of the model's DECL_AE term.

38. **Effect of exacerbation on quality of life in patients with chronic obstructive pulmonary disease**  
   Seemungal TA, Donaldson GC, Paul EA, et al. *Am J Respir Crit Care Med. 1998;157(5 Pt 1):1418-22.*  
   https://pubmed.ncbi.nlm.nih.gov/9603117/  
   Exacerbations worsen health status; supports the model's CAT response to an acute event.

39. **Viral infections in obstructive airway diseases**  
   Seemungal TA, Wedzicha JA. *Curr Opin Pulm Med. 2003;9(2):111-6.*  
   https://pubmed.ncbi.nlm.nih.gov/12574690/  
   Viral triggers of exacerbation.

---

## 8. Pulmonary hypertension and cor pulmonale

40. **Pulmonary hypertension in COPD**  
   Chaouat A, Naeije R, Weitzenblum E. *Eur Respir J. 2008;32(5):1371-85.*  
   https://pubmed.ncbi.nlm.nih.gov/18978137/  
   Pulmonary hypertension in COPD is usually mild, with mPAP around 20-25 mmHg - the model's baseline.

41. **"Natural history" of pulmonary hypertension in a series of 131 patients with chronic obstructive lung disease**  
   Kessler R, Faller M, Weitzenblum E, et al. *Am J Respir Crit Care Med. 2001;164(2):219-24.*  
   https://pubmed.ncbi.nlm.nih.gov/11463591/  
   Natural history of pulmonary hypertension in 131 COPD patients; slow progression tracking hypoxaemia.

42. **Hypoxic pulmonary vasoconstriction**  
   Sylvester JT, Shimoda LA, Aaronson PI, et al. *Physiol Rev. 2012;92(1):367-520.*  
   https://pubmed.ncbi.nlm.nih.gov/22298659/  
   Hypoxic pulmonary vasoconstriction; the model's SpO2-driven PVR term.

43. **Relevance of Cor Pulmonale in COPD With and Without Pulmonary Hypertension: A Retrospective Cohort Study**  
   Yogeswaran A, Kuhnert S, Gall H, et al. *Front Cardiovasc Med. 2022;9:826369.*  
   https://pubmed.ncbi.nlm.nih.gov/35252399/  
   Cor pulmonale with and without pulmonary hypertension; RV remodelling as the downstream consequence.

44. **Continuous or nocturnal oxygen therapy in hypoxemic chronic obstructive lung disease: a clinical trial. Nocturnal Oxygen Therapy Trial Group**  
   *Ann Intern Med. 1980;93(3):391-8.*  
   https://pubmed.ncbi.nlm.nih.gov/6776858/  
   NOTT. Continuous oxygen improves survival in hypoxaemic COPD.

45. **Long term domiciliary oxygen therapy in chronic hypoxic cor pulmonale complicating chronic bronchitis and emphysema. Report of the Medical Research Council Working Party**  
   *Lancet. 1981;1(8222):681-6.*  
   https://pubmed.ncbi.nlm.nih.gov/6110912/  
   MRC long-term domiciliary oxygen trial in hypoxic cor pulmonale.

---

## 9. Clinical trials - bronchodilators

46. **A 4-year trial of tiotropium in chronic obstructive pulmonary disease**  
   Tashkin DP, Celli B, Senn S, et al. *N Engl J Med. 2008;359(15):1543-54.*  
   https://pubmed.ncbi.nlm.nih.gov/18836213/  
   UPLIFT. Tiotropium improved trough FEV1 by about 100 mL throughout four years but did not change the rate of decline, and reduced exacerbations by about 14%. Three separate calibration targets for the model.

47. **Tiotropium versus salmeterol for the prevention of exacerbations of COPD**  
   Vogelmeier C, Hederer B, Glaab T, et al. *N Engl J Med. 2011;364(12):1093-1103.*  
   https://pubmed.ncbi.nlm.nih.gov/21428765/  
   POET-COPD. Tiotropium versus salmeterol for exacerbation prevention.

48. **Indacaterol-Glycopyrronium versus Salmeterol-Fluticasone for COPD**  
   Wedzicha JA, Banerji D, Chapman KR, et al. *N Engl J Med. 2016;374(23):2222-34.*  
   https://pubmed.ncbi.nlm.nih.gov/27181606/  
   FLAME. Indacaterol-glycopyrronium versus salmeterol-fluticasone; dual bronchodilation was superior on exacerbations.

---

## 10. Clinical trials - inhaled corticosteroids and triple therapy

49. **Salmeterol and fluticasone propionate and survival in chronic obstructive pulmonary disease**  
   Calverley PM, Anderson JA, Celli B, et al. *N Engl J Med. 2007;356(8):775-89.*  
   https://pubmed.ncbi.nlm.nih.gov/17314337/  
   TORCH. Salmeterol-fluticasone versus placebo: exacerbation rate 0.85 versus 1.13 per year and trough FEV1 +92 mL. Calibration targets, and the source of one of the model's documented misses.

50. **Combined salmeterol and fluticasone in the treatment of chronic obstructive pulmonary disease: a randomised controlled trial**  
   Calverley P, Pauwels R, Vestbo J, et al. *Lancet. 2003;361(9356):449-56.*  
   https://pubmed.ncbi.nlm.nih.gov/12583942/  
   TRISTAN. Combination versus each component.

51. **Randomised, double blind, placebo controlled study of fluticasone propionate in patients with moderate to severe chronic obstructive pulmonary disease: the ISOLDE trial**  
   Burge PS, Calverley PM, Jones PW, et al. *BMJ. 2000;320(7245):1297-303.*  
   https://pubmed.ncbi.nlm.nih.gov/10807619/  
   ISOLDE. Fluticasone did not change the rate of FEV1 decline but reduced exacerbations.

52. **Fluticasone furoate and vilanterol and survival in chronic obstructive pulmonary disease with heightened cardiovascular risk (SUMMIT): a double-blind randomised controlled trial**  
   Vestbo J, Anderson JA, Brook RD, et al. *Lancet. 2016;387(10030):1817-26.*  
   https://pubmed.ncbi.nlm.nih.gov/27203508/  
   SUMMIT. Fluticasone furoate-vilanterol in COPD with heightened cardiovascular risk.

53. **Once-Daily Single-Inhaler Triple versus Dual Therapy in Patients with COPD**  
   Lipson DA, Barnhart F, Brealey N, et al. *N Engl J Med. 2018;378(18):1671-1680.*  
   https://pubmed.ncbi.nlm.nih.gov/29668352/  
   IMPACT. Triple 0.91 versus FF/VI 1.07 versus UMEC/VI 1.21 moderate/severe exacerbations per year. The model's principal exacerbation calibration.

54. **Reduction in All-Cause Mortality with Fluticasone Furoate/Umeclidinium/Vilanterol in Patients with Chronic Obstructive Pulmonary Disease**  
   Lipson DA, Crim C, Criner GJ, et al. *Am J Respir Crit Care Med. 2020;201(12):1508-1516.*  
   https://pubmed.ncbi.nlm.nih.gov/32162970/  
   IMPACT all-cause mortality reduction with triple therapy.

55. **Triple Inhaled Therapy at Two Glucocorticoid Doses in Moderate-to-Very-Severe COPD**  
   Rabe KF, Martinez FJ, Ferguson GT, et al. *N Engl J Med. 2020;383(1):35-48.*  
   https://pubmed.ncbi.nlm.nih.gov/32579807/  
   ETHOS. Budesonide-glycopyrrolate-formoterol 1.08 versus glycopyrrolate-formoterol 1.42 per year; a 24% reduction, matching the model's triple-versus-dual target.

56. **Reduced All-Cause Mortality in the ETHOS Trial of Budesonide/Glycopyrrolate/Formoterol for Chronic Obstructive Pulmonary Disease. A Randomized, Double-Blind, Multicenter, Parallel-Group Study**  
   Martinez FJ, Rabe KF, Ferguson GT, et al. *Am J Respir Crit Care Med. 2021;203(5):553-564.*  
   https://pubmed.ncbi.nlm.nih.gov/33252985/  
   ETHOS all-cause mortality.

57. **Pneumonia risk in COPD patients receiving inhaled corticosteroids alone or in combination: TORCH study results**  
   Crim C, Calverley PM, Anderson JA, et al. *Eur Respir J. 2009;34(3):641-7.*  
   https://pubmed.ncbi.nlm.nih.gov/19443528/  
   TORCH pneumonia risk with inhaled corticosteroid; basis for the model's FBACT_ICS term, by which ICS raises bacterial load.

58. **Inhaled corticosteroids in COPD and the risk of serious pneumonia**  
   Suissa S, Patenaude V, Lapi F, et al. *Thorax. 2013;68(11):1029-36.*  
   https://pubmed.ncbi.nlm.nih.gov/24130228/  
   Inhaled corticosteroids and serious pneumonia; dose and duration dependence.

---

## 11. PDE4 inhibition and macrolides

59. **Roflumilast--an oral anti-inflammatory treatment for chronic obstructive pulmonary disease: a randomised controlled trial**  
   Rabe KF, Bateman ED, O'Donnell D, et al. *Lancet. 2005;366(9485):563-71.*  
   https://pubmed.ncbi.nlm.nih.gov/16099292/  
   First large roflumilast trial in COPD.

60. **Roflumilast in symptomatic chronic obstructive pulmonary disease: two randomised clinical trials**  
   Calverley PM, Rabe KF, Goehring UM, et al. *Lancet. 2009;374(9691):685-94.*  
   https://pubmed.ncbi.nlm.nih.gov/19716960/  
   M2-124 and M2-125. Roflumilast reduced moderate/severe exacerbations by about 17% on a background bronchodilator - the model's roflumilast target.

61. **Effect of roflumilast on exacerbations in patients with severe chronic obstructive pulmonary disease uncontrolled by combination therapy (REACT): a multicentre randomised controlled trial**  
   Martinez FJ, Calverley PM, Goehring UM, et al. *Lancet. 2015;385(9971):857-66.*  
   https://pubmed.ncbi.nlm.nih.gov/25684586/  
   REACT. Roflumilast added to inhaled triple therapy in severe COPD.

62. **Reduction in sputum neutrophil and eosinophil numbers by the PDE4 inhibitor roflumilast in patients with COPD**  
   Grootendorst DC, Gauw SA, Verhoosel RM, et al. *Thorax. 2007;62(12):1081-7.*  
   https://pubmed.ncbi.nlm.nih.gov/17573446/  
   Roflumilast lowers sputum neutrophil and eosinophil counts; the mechanistic basis for the model's PDE4 effect on the NF-kB channel.

63. **Azithromycin for prevention of exacerbations of COPD**  
   Albert RK, Connett J, Bailey WC, et al. *N Engl J Med. 2011;365(8):689-98.*  
   https://pubmed.ncbi.nlm.nih.gov/21864166/  
   Albert 2011. Azithromycin 250 mg daily reduced exacerbations from 1.83 to 1.48 per person-year, a ratio of about 0.81 - the model's macrolide target.

64. **Azithromycin maintenance treatment in patients with frequent exacerbations of chronic obstructive pulmonary disease (COLUMBUS): a randomised, double-blind, placebo-controlled trial**  
   Uzun S, Djamin RS, Kluytmans JA, et al. *Lancet Respir Med. 2014;2(5):361-8.*  
   https://pubmed.ncbi.nlm.nih.gov/24746000/  
   COLUMBUS. Azithromycin maintenance in frequent exacerbators.

65. **Long-term erythromycin therapy is associated with decreased chronic obstructive pulmonary disease exacerbations**  
   Seemungal TA, Wilkinson TM, Hurst JR, et al. *Am J Respir Crit Care Med. 2008;178(11):1139-47.*  
   https://pubmed.ncbi.nlm.nih.gov/18723437/  
   Long-term erythromycin and exacerbation frequency; macrolide benefit is not only antibacterial.

---

## 12. Pharmacokinetics and receptor pharmacology

66. **Ba 679 BR, a novel long-acting anticholinergic bronchodilator**  
   Disse B, Reichl R, Speck G, et al. *Life Sci. 1993;52(5-6):537-44.*  
   https://pubmed.ncbi.nlm.nih.gov/8441333/  
   Ba 679 BR (tiotropium): the original description of slow dissociation from muscarinic receptors.

67. **Molecular basis for the long duration of action and kinetic selectivity of tiotropium for the muscarinic M3 receptor**  
   Tautermann CS, Kiechle T, Seeliger D, et al. *J Med Chem. 2013;56(21):8746-56.*  
   https://pubmed.ncbi.nlm.nih.gov/24088171/  
   Structural basis for tiotropium's kinetic selectivity and long duration; M3 dissociation half-life of tens of hours. This is the KOFF_M3 the model uses, and the reason bronchodilation is modelled as receptor occupancy rather than concentration.

68. **Long Pulmonary Residence Time and Plasma Half-Life of Tiotropium: Implications for Pharmacokinetic Bioequivalence Studies**  
   Sharma A, Weber B, Meibohm B. *Clin Drug Investig. 2017;37(7):705-707.*  
   https://pubmed.ncbi.nlm.nih.gov/28567596/  
   Long pulmonary residence time and plasma half-life of tiotropium; plasma concentrations in the low pg/mL range after inhaled dosing.

69. **A review of the pharmacokinetics of M(3) muscarinic receptor antagonists used for the treatment of asthma**  
   Matera MG, Rinaldi B, Berardo C, et al. *Expert Opin Drug Metab Toxicol. 2020;16(2):143-148.*  
   https://pubmed.ncbi.nlm.nih.gov/31958237/  
   Review of M3 antagonist pharmacokinetics.

70. **Pharmacokinetics and systemic activity of fluticasone via Diskus and pMDI, and of budesonide via Turbuhaler**  
   Thorsson L, Edsbäcker S, Källén A, et al. *Br J Clin Pharmacol. 2001;52(5):529-38.*  
   https://pubmed.ncbi.nlm.nih.gov/11736861/  
   Budesonide via Turbuhaler: systemic availability and plasma concentrations used for the model's ICS disposition.

71. **Dose-proportional intraindividual single- and repeated-dose pharmacokinetics of roflumilast, an oral, once-daily phosphodiesterase 4 inhibitor**  
   Bethke TD, Böhmer GM, Hermann R, et al. *J Clin Pharmacol. 2007;47(1):26-36.*  
   https://pubmed.ncbi.nlm.nih.gov/17192499/  
   Dose-proportional single- and repeated-dose roflumilast pharmacokinetics, including the N-oxide metabolite that carries most of the PDE4 inhibition.

72. **The pharmacokinetics of azithromycin and their clinical significance**  
   Lode H. *Eur J Clin Microbiol Infect Dis. 1991;10(10):807-12.*  
   https://pubmed.ncbi.nlm.nih.gov/1662623/  
   Azithromycin pharmacokinetics: very large volume of distribution and extensive tissue accumulation.

73. **Airway Epithelial Lining Fluid and Plasma Pharmacokinetics of Inhaled Fluticasone Propionate and Salmeterol Xinafoate in Mechanically Ventilated Pigs**  
   Ewing P, Oag S, Lundqvist A, et al. *J Aerosol Med Pulm Drug Deliv. 2021;34(4):231-241.*  
   https://pubmed.ncbi.nlm.nih.gov/33216656/  
   Epithelial lining fluid and plasma pharmacokinetics of inhaled salmeterol; the lung-versus-plasma separation the model represents with its ELF compartments.

---

## 13. Symptom and outcome instruments

74. **Development and first validation of the COPD Assessment Test**  
   Jones PW, Harding G, Berry P, et al. *Eur Respir J. 2009;34(3):648-54.*  
   https://pubmed.ncbi.nlm.nih.gov/19720809/  
   Development and validation of the COPD Assessment Test; the CAT scale the model emits.

75. **A self-complete measure of health status for chronic airflow limitation. The St. George's Respiratory Questionnaire**  
   Jones PW, Quirk FH, Baveystock CM, et al. *Am Rev Respir Dis. 1992;145(6):1321-7.*  
   https://pubmed.ncbi.nlm.nih.gov/1595997/  
   St George's Respiratory Questionnaire.

76. **Usefulness of the Medical Research Council (MRC) dyspnoea scale as a measure of disability in patients with chronic obstructive pulmonary disease**  
   Bestall JC, Paul EA, Garrod R, et al. *Thorax. 1999;54(7):581-6.*  
   https://pubmed.ncbi.nlm.nih.gov/10377201/  
   MRC dyspnoea scale; the mMRC grade the model emits.

77. **The body-mass index, airflow obstruction, dyspnea, and exercise capacity index in chronic obstructive pulmonary disease**  
   Celli BR, Cote CG, Marin JM, et al. *N Engl J Med. 2004;350(10):1005-12.*  
   https://pubmed.ncbi.nlm.nih.gov/14999112/  
   BODE index.

---

## How these were checked

```bash
# the identifiers in this file, re-fetched from NCBI
grep -o 'pubmed.ncbi.nlm.nih.gov/[0-9]*' copd_references.md | sed 's#.*/##' | sort -u > ids.txt
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=$(paste -sd, ids.txt)"
```

77 references, 13 sections.
