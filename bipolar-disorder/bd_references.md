# Bipolar Disorder QSP Model — References

Rebuilt 2026-12-13 during validation (see `bd_validation_report.md`). Every entry below was generated from its PubMed record (E-utilities), so the author, title, journal and year match the PMID; `python3 scripts/validate_refs.py bipolar-disorder/bd_references.md` checks this. The note after each entry says what the model uses it for; check IDs (C, H, P, F, S) refer to `bd_calibration.csv`.

## 1. Disease overview, epidemiology and guidelines

1. Merikangas KR et al. **Lifetime and 12-month prevalence of bipolar spectrum disorder in the National Comorbidity Survey replication.** *Arch Gen Psychiatry* 2007. <https://pubmed.ncbi.nlm.nih.gov/17485606/> — prevalence

2. Grande I et al. **Bipolar disorder.** *Lancet* 2016. <https://pubmed.ncbi.nlm.nih.gov/26388529/> — clinical overview

3. Yatham LN et al. **Canadian Network for Mood and Anxiety Treatments (CANMAT) and International Society for Bipolar Disorders (ISBD) 2018 guidelines for the management of patients with bipolar disorder.** *Bipolar Disord* 2018. <https://pubmed.ncbi.nlm.nih.gov/29536616/> — CANMAT/ISBD 2018 guideline: drug choice in scenarios

4. Goodwin GM et al. **Evidence-based guidelines for treating bipolar disorder: Revised third edition recommendations from the British Association for Psychopharmacology.** *J Psychopharmacol* 2016. <https://pubmed.ncbi.nlm.nih.gov/26979387/> — BAP guideline

5. Ferrari AJ et al. **Burden of depressive disorders by country, sex, age, and year: findings from the global burden of disease study 2010.** *PLoS Med* 2013. <https://pubmed.ncbi.nlm.nih.gov/24223526/> — burden context

## 2. Natural history (episode duration, recurrence)

6. Solomon DA et al. **Longitudinal course of bipolar I disorder: duration of mood episodes.** *Arch Gen Psychiatry* 2010. <https://pubmed.ncbi.nlm.nih.gov/20368510/> — median episode 13 weeks; mania recovers faster than depression (H7-H9)

7. Frank E et al. **Two-year outcomes for interpersonal and social rhythm therapy in individuals with bipolar I disorder.** *Arch Gen Psychiatry* 2005. <https://pubmed.ncbi.nlm.nih.gov/16143731/> — recurrence under social-rhythm therapy (circadian rationale)

## 3. Neurobiology and genetics

8. Manji HK et al. **The underlying neurobiology of bipolar disorder.** *World Psychiatry* 2003. <https://pubmed.ncbi.nlm.nih.gov/16946919/> — multi-system neurobiology underlying the map

9. Craddock N et al. **Genetics of bipolar disorder.** *Lancet* 2013. <https://pubmed.ncbi.nlm.nih.gov/23663951/> — genetics cluster of the map

10. Lichtenstein P et al. **Common genetic determinants of schizophrenia and bipolar disorder in Swedish families: a population-based study.** *Lancet* 2009. <https://pubmed.ncbi.nlm.nih.gov/19150704/> — shared genetic liability

11. Psychiatric GWAS Consortium Bipolar Disorder Working Group. **Large-scale genome-wide association analysis of bipolar disorder identifies a new susceptibility locus near ODZ4.** *Nat Genet* 2011. <https://pubmed.ncbi.nlm.nih.gov/21926972/> — GWAS risk loci (CACNA1C, ODZ4)

12. Nestler EJ et al. **The mesolimbic dopamine reward circuit in depression.** *Biol Psychiatry* 2006. <https://pubmed.ncbi.nlm.nih.gov/16566899/> — mesolimbic dopamine circuit

## 4. Signal transduction: GSK-3b, PKC, ERK

13. Klein PS et al. **A molecular mechanism for the effect of lithium on development.** *Proc Natl Acad Sci U S A* 1996. <https://pubmed.ncbi.nlm.nih.gov/8710892/> — lithium inhibits GSK-3b (GSK module)

14. Ryves WJ et al. **Lithium inhibits glycogen synthase kinase-3 by competition for magnesium.** *Biochem Biophys Res Commun* 2001. <https://pubmed.ncbi.nlm.nih.gov/11162580/> — lithium competes with Mg2+ at GSK-3b

15. Jope RS et al. **The glamour and gloom of glycogen synthase kinase-3.** *Trends Biochem Sci* 2004. <https://pubmed.ncbi.nlm.nih.gov/15102436/> — GSK-3 biology

16. Manji HK et al. **Ziskind-Somerfeld Research Award. Protein kinase C signaling in the brain: molecular transduction of mood stabilization in the treatment of manic-depressive illness.** *Biol Psychiatry* 1999. <https://pubmed.ncbi.nlm.nih.gov/10578449/> — PKC/MARCKS as shared target of lithium and valproate (PKC module)

17. Bebchuk JM et al. **A preliminary investigation of a protein kinase C inhibitor in the treatment of acute mania.** *Arch Gen Psychiatry* 2000. <https://pubmed.ncbi.nlm.nih.gov/10632242/> — PKC inhibitor tamoxifen is antimanic (PKC -> mania link)

18. Einat H et al. **The role of the extracellular signal-regulated kinase signaling pathway in mood modulation.** *J Neurosci* 2003. <https://pubmed.ncbi.nlm.nih.gov/12917364/> — ERK pathway in mood modulation

19. Einat H et al. **Possible involvement of the ERK signaling cascade in bipolar disorder: behavioral leads from the study of mutant mice.** *Drug News Perspect* 2003. <https://pubmed.ncbi.nlm.nih.gov/14668941/> — ERK cascade in bipolar disorder

## 5. Neuroplasticity and BDNF

20. Fernandes BS et al. **Peripheral brain-derived neurotrophic factor (BDNF) as a biomarker in bipolar disorder: a meta-analysis of 52 studies.** *BMC Med* 2015. <https://pubmed.ncbi.nlm.nih.gov/26621529/> — BDNF reduced in mania (g -0.57) and depression (g -0.93), normal in euthymia (H20)

21. Fukumoto T et al. **Chronic lithium treatment increases the expression of brain-derived neurotrophic factor in the rat brain.** *Psychopharmacology (Berl)* 2001. <https://pubmed.ncbi.nlm.nih.gov/11685390/> — chronic lithium raises brain BDNF (GSK -> BDNF link)

22. Castrén E et al. **The role of BDNF and its receptors in depression and antidepressant drug action: Reactivation of developmental plasticity.** *Dev Neurobiol* 2010. <https://pubmed.ncbi.nlm.nih.gov/20186711/> — BDNF and antidepressant action

23. Duman RS et al. **A neurotrophic model for stress-related mood disorders.** *Biol Psychiatry* 2006. <https://pubmed.ncbi.nlm.nih.gov/16631126/> — neurotrophic model of mood disorders

## 6. Neuroinflammation and HPA axis

24. Modabbernia A et al. **Cytokine alterations in bipolar disorder: a meta-analysis of 30 studies.** *Biol Psychiatry* 2013. <https://pubmed.ncbi.nlm.nih.gov/23419545/> — cytokines elevated in mania and depression (IL-6 module)

25. Munkholm K et al. **Cytokines in bipolar disorder: a systematic review and meta-analysis.** *J Affect Disord* 2013. <https://pubmed.ncbi.nlm.nih.gov/22749156/> — cytokine meta-analysis

26. Goldsmith DR et al. **A meta-analysis of blood cytokine network alterations in psychiatric patients: comparisons between schizophrenia, bipolar disorder and depression.** *Mol Psychiatry* 2016. <https://pubmed.ncbi.nlm.nih.gov/26903267/> — cytokine network across psychiatric disorders

27. Belvederi Murri M et al. **The HPA axis in bipolar disorder: Systematic review and meta-analysis.** *Psychoneuroendocrinology* 2016. <https://pubmed.ncbi.nlm.nih.gov/26547798/> — HPA axis hyperactivity in bipolar disorder (cortisol module)

## 7. Circadian system

28. Berson DM et al. **Phototransduction by retinal ganglion cells that set the circadian clock.** *Science* 2002. <https://pubmed.ncbi.nlm.nih.gov/11834835/> — retinal input to the SCN clock

29. Roybal K et al. **Mania-like behavior induced by disruption of CLOCK.** *Proc Natl Acad Sci U S A* 2007. <https://pubmed.ncbi.nlm.nih.gov/17379666/> — CLOCK disruption produces mania-like behaviour, reversed by lithium

30. McCarthy MJ et al. **Genetic and clinical factors predict lithium's effects on PER2 gene expression rhythms in cells from bipolar disorder patients.** *Transl Psychiatry* 2013. <https://pubmed.ncbi.nlm.nih.gov/24150227/> — lithium lengthens period / changes PER2 rhythm in patient cells (S8)

## 8. Lithium: PK, efficacy and safety

31. Grandjean EM et al. **Lithium: updated human knowledge using an evidence-based approach. Part II: Clinical pharmacology and therapeutic monitoring.** *CNS Drugs* 2009. <https://pubmed.ncbi.nlm.nih.gov/19374461/> — lithium PK: t1/2 18-36 h, renal handling (P1-P3)

32. Sproule B. **Lithium in bipolar disorder: can drug concentrations predict therapeutic effect?** *Clin Pharmacokinet* 2002. <https://pubmed.ncbi.nlm.nih.gov/12126457/> — concentration-effect for lithium

33. Geddes JR et al. **Long-term lithium therapy for bipolar disorder: systematic review and meta-analysis of randomized controlled trials.** *Am J Psychiatry* 2004. <https://pubmed.ncbi.nlm.nih.gov/14754766/> — maintenance RR 0.65 any, 0.62 mania, 0.72 depression (C9, C10, H10)

34. McKnight RF et al. **Lithium toxicity profile: a systematic review and meta-analysis.** *Lancet* 2012. <https://pubmed.ncbi.nlm.nih.gov/22265699/> — renal, thyroid and weight toxicity

35. Cipriani A et al. **Lithium in the prevention of suicide in mood disorders: updated systematic review and meta-analysis.** *BMJ* 2013. <https://pubmed.ncbi.nlm.nih.gov/23814104/> — anti-suicide effect

## 9. Valproate

36. Perucca E. **Pharmacological and therapeutic properties of valproate: a summary after 35 years of clinical experience.** *CNS Drugs* 2002. <https://pubmed.ncbi.nlm.nih.gov/12269862/> — PK and binding: t1/2 9-16 h, free fraction rises with concentration (P4-P7)

37. Allen MH et al. **Linear relationship of valproate serum concentration to response and optimal serum levels for acute mania.** *Am J Psychiatry* 2006. <https://pubmed.ncbi.nlm.nih.gov/16449481/> — linear level-response, best above 94 ug/mL (H19)

38. Bowden CL et al. **A randomized, placebo-controlled 12-month trial of divalproex and lithium in treatment of outpatients with bipolar I disorder. Divalproex Maintenance Study Group.** *Arch Gen Psychiatry* 2000. <https://pubmed.ncbi.nlm.nih.gov/10807488/> — 12-month divalproex vs lithium vs placebo maintenance

## 10. Quetiapine and receptor occupancy

39. DeVane CL et al. **Clinical pharmacokinetics of quetiapine: an atypical antipsychotic.** *Clin Pharmacokinet* 2001. <https://pubmed.ncbi.nlm.nih.gov/11510628/> — quetiapine PK: t1/2 ~6-7 h, tmax 1-2 h (P8, P9)

40. Kapur S et al. **A positron emission tomography study of quetiapine in schizophrenia: a preliminary finding of an antipsychotic effect with only transiently high dopamine D2 receptor occupancy.** *Arch Gen Psychiatry* 2000. <https://pubmed.ncbi.nlm.nih.gov/10839333/> — transient D2 occupancy 58-64 % at 2-3 h, 0-27 % at 12 h (P10, P11)

41. Gefvert O et al. **D(2) and 5HT(2A) receptor occupancy of different doses of quetiapine in schizophrenia: a PET study.** *Eur Neuropsychopharmacol* 2001. <https://pubmed.ncbi.nlm.nih.gov/11313155/> — D2 and 5-HT2A occupancy by dose (H6 discussion)

42. Nyberg S et al. **Norepinephrine transporter occupancy in the human brain after oral administration of quetiapine XR.** *Int J Neuropsychopharmacol* 2013. <https://pubmed.ncbi.nlm.nih.gov/23809226/> — NET occupancy by norquetiapine (NET module)

## 11. Lamotrigine

43. Rambeck B et al. **Lamotrigine clinical pharmacokinetics.** *Clin Pharmacokinet* 1993. <https://pubmed.ncbi.nlm.nih.gov/8119045/> — LTG PK, t1/2 and VPA interaction (P12-P14)

44. Yuen AW et al. **Sodium valproate acutely inhibits lamotrigine metabolism.** *Br J Clin Pharmacol* 1992. <https://pubmed.ncbi.nlm.nih.gov/1524964/> — valproate inhibits lamotrigine glucuronidation (P14)

45. Ketter TA et al. **Potential mechanisms of action of lamotrigine in the treatment of bipolar disorders.** *J Clin Psychopharmacol* 2003. <https://pubmed.ncbi.nlm.nih.gov/14520126/> — mechanisms: sodium-channel block, glutamate release (GLU module)

46. Geddes JR et al. **Lamotrigine for treatment of bipolar depression: independent meta-analysis and meta-regression of individual patient data from five randomised trials.** *Br J Psychiatry* 2009. <https://pubmed.ncbi.nlm.nih.gov/19118318/> — IPD meta-analysis of acute bipolar depression (C8)

47. Calabrese JR et al. **A double-blind placebo-controlled study of lamotrigine monotherapy in outpatients with bipolar I depression. Lamictal 602 Study Group.** *J Clin Psychiatry* 1999. <https://pubmed.ncbi.nlm.nih.gov/10084633/> — lamotrigine monotherapy in bipolar depression

## 12. Acute mania trials (calibration)

48. Bowden CL et al. **A randomized, double-blind, placebo-controlled efficacy and safety study of quetiapine or lithium as monotherapy for mania in bipolar disorder.** *J Clin Psychiatry* 2005. <https://pubmed.ncbi.nlm.nih.gov/15669897/> — quetiapine and lithium vs placebo: day 7/21/84 YMRS (C1-C3, H1-H4)

49. Bowden CL et al. **Efficacy of divalproex vs lithium and placebo in the treatment of mania. The Depakote Mania Study Group.** *JAMA* 1994. <https://pubmed.ncbi.nlm.nih.gov/8120960/> — divalproex = lithium > placebo (C4)

50. Sachs G et al. **Quetiapine with lithium or divalproex for the treatment of bipolar mania: a randomized, double-blind, placebo-controlled study.** *Bipolar Disord* 2004. <https://pubmed.ncbi.nlm.nih.gov/15117400/> — quetiapine added to lithium/divalproex (H5)

51. Cipriani A et al. **Comparative efficacy and acceptability of antimanic drugs in acute mania: a multiple-treatments meta-analysis.** *Lancet* 2011. <https://pubmed.ncbi.nlm.nih.gov/21851976/> — multiple-treatments meta-analysis of antimanic drugs

## 13. Acute bipolar depression trials (calibration)

52. Calabrese JR et al. **A randomized, double-blind, placebo-controlled trial of quetiapine in the treatment of bipolar I or II depression.** *Am J Psychiatry* 2005. <https://pubmed.ncbi.nlm.nih.gov/15994719/> — BOLDER I: quetiapine 300/600 vs placebo (C5, C6, H6)

53. Young AH et al. **A double-blind, placebo-controlled study of quetiapine and lithium monotherapy in adults in the acute phase of bipolar depression (EMBOLDEN I).** *J Clin Psychiatry* 2010. <https://pubmed.ncbi.nlm.nih.gov/20122369/> — EMBOLDEN I: quetiapine and lithium vs placebo (C5-C7, H6)

54. Selle V et al. **Treatments for acute bipolar depression: meta-analyses of placebo-controlled, monotherapy trials of anticonvulsants, lithium and antipsychotics.** *Pharmacopsychiatry* 2014. <https://pubmed.ncbi.nlm.nih.gov/24549862/> — meta-analysis of monotherapy trials in bipolar depression

55. Goldberg JF et al. **Adjunctive antidepressant use and symptomatic recovery among bipolar depressed patients with concomitant manic symptoms: findings from the STEP-BD.** *Am J Psychiatry* 2007. <https://pubmed.ncbi.nlm.nih.gov/17728419/> — adjunctive antidepressants do not add benefit (STEP-BD)

## 14. Maintenance trials (validation)

56. Goodwin GM et al. **A pooled analysis of 2 placebo-controlled 18-month trials of lamotrigine and lithium maintenance in bipolar I disorder.** *J Clin Psychiatry* 2004. <https://pubmed.ncbi.nlm.nih.gov/15096085/> — lamotrigine and lithium vs placebo, 18 months (C11, H17, H18, F1)

57. BALANCE investigators and collaborators et al. **Lithium plus valproate combination therapy versus monotherapy for relapse prevention in bipolar I disorder (BALANCE): a randomised open-label trial.** *Lancet* 2010. <https://pubmed.ncbi.nlm.nih.gov/20092882/> — BALANCE: lithium, valproate, combination (H11-H13)

58. Vieta E et al. **Efficacy and safety of quetiapine in combination with lithium or divalproex for maintenance of patients with bipolar I disorder (international trial 126).** *J Affect Disord* 2008. <https://pubmed.ncbi.nlm.nih.gov/18579216/> — Trial 126: quetiapine added to lithium/divalproex (H14, H21)

59. Weisler RH et al. **Continuation of quetiapine versus switching to placebo or lithium for maintenance treatment of bipolar I disorder (Trial 144: a randomized controlled study).** *J Clin Psychiatry* 2011. <https://pubmed.ncbi.nlm.nih.gov/22054050/> — Trial 144: quetiapine vs lithium vs placebo (H15, H16, H22)

## 15. Comorbidity, biomarkers and modelling

60. McIntyre RS et al. **Bipolar disorder and metabolic syndrome: an international perspective.** *J Affect Disord* 2010. <https://pubmed.ncbi.nlm.nih.gov/20541810/> — metabolic syndrome in bipolar disorder (weight module)

61. Bousman CA et al. **Commercial pharmacogenetic-based decision-support tools in psychiatry.** *Lancet Psychiatry* 2016. <https://pubmed.ncbi.nlm.nih.gov/27133546/> — pharmacogenetic decision-support tools

62. Gadkar K et al. **A Six-Stage Workflow for Robust Application of Systems Pharmacology.** *CPT Pharmacometrics Syst Pharmacol* 2016. <https://pubmed.ncbi.nlm.nih.gov/27299936/> — six-stage QSP workflow followed in this rebuild

Total: 62 references, all PMIDs verified against PubMed on 2026-12-13.
