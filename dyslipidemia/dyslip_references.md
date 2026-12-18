# Dyslipidemia (이상지질혈증) QSP Model — References (v2.0)

Rebuilt during the 2026-12-18 validation. v1.0 listed 60 references, and 40 of their PMIDs pointed to unrelated papers (myomas, Barrett's oesophagus, fungal systematics, insecticide anosmia, and others).
Several v1 entries were also fabricated modelling citations (e.g., an inclisiran PK model attributed to "Chapagain & Bhatt 2019").
Every entry below was retrieved from NCBI E-utilities on 2026-12-18. Titles are copied verbatim from PubMed and checked with `python3 scripts/validate_refs.py`.
Calibration numbers are quoted from the abstracts. Entries marked **[CAL]** supply a target or parameter in `dyslip_validation_checks.R` / `dyslip_mrgsolve_model.R`.


## 1. Cholesterol homeostasis, SREBP-2, LDLR and PCSK9 biology

1. Brown MS, Goldstein JL. **A receptor-mediated pathway for cholesterol homeostasis.** *Science*. 1986. [PMID: 3513311](https://pubmed.ncbi.nlm.nih.gov/3513311/)
   — Nobel lecture (no abstract in PubMed): LDL receptor-mediated endocytosis, feedback suppression of HMG-CoA reductase and LDLR by delivered cholesterol; (content from paper, not abstract).
2. Goldstein JL, Brown MS. **Regulation of the mevalonate pathway.** *Nature*. 1990. [PMID: 1967820](https://pubmed.ncbi.nlm.nih.gov/1967820/)
   — Review: multivalent feedback regulation of LDLR and two mevalonate-pathway enzymes (HMG-CoA synthase/reductase) keeps mevalonate supply sufficient for sterol and non-sterol end-products (qualitative, no numbers).
3. Horton JD, Goldstein JL, Brown MS. **SREBPs: activators of the complete program of cholesterol and fatty acid synthesis in the liver.** *J Clin Invest*. 2002. [PMID: 11994399](https://pubmed.ncbi.nlm.nih.gov/11994399/)
   — Review (no abstract in PubMed): SREBP-2 drives cholesterol synthesis genes and LDLR, SREBP-1c drives fatty acid synthesis in liver; basis for SREBP-2 feedback node.
4. Goldstein JL, Brown MS. **A century of cholesterol and coronaries: from plaques to genes to statins.** *Cell*. 2015. [PMID: 25815993](https://pubmed.ncbi.nlm.nih.gov/25815993/)
   — Review: LDL is the causal agent of CHD; hepatic LDLR controls LDL clearance; LDLR loss raises LDL and childhood MI, LDLR gain lowers LDL and CHD.
5. Horton JD, Cohen JC, Hobbs HH. **Molecular biology of PCSK9: its role in LDL metabolism.** *Trends Biochem Sci*. 2007. [PMID: 17215125](https://pubmed.ncbi.nlm.nih.gov/17215125/)
   — Review: PCSK9 is a secreted serine protease that destroys hepatic LDLRs; gain-of-function -> hypercholesterolemia/CHD, loss-of-function -> low LDL and reduced CHD.
6. Abifadel M et al.. **Mutations in PCSK9 cause autosomal dominant hypercholesterolemia.** *Nat Genet*. 2003. [PMID: 12730697](https://pubmed.ncbi.nlm.nih.gov/12730697/)
   — Two PCSK9 missense mutations cause autosomal dominant hypercholesterolemia (third ADH locus HCHOLA3 at 1p32, after LDLR and APOB).
7. Cohen JC et al.. **Sequence variations in PCSK9, low LDL, and protection against coronary heart disease.** *N Engl J Med*. 2006. [PMID: 16554528](https://pubmed.ncbi.nlm.nih.gov/16554528/)
   — ARIC: PCSK9 nonsense variants (2.6% of blacks) -> 28% lower LDL-C and 88% lower CHD risk (HR 0.11); R46L in whites (3.2%) -> 15% lower LDL-C, 47% lower CHD (HR 0.50) over 15 y.
8. Seidah NG et al.. **The secretory proprotein convertase neural apoptosis-regulated convertase 1 (NARC-1): liver regeneration and neuronal differentiation.** *Proc Natl Acad Sci U S A*. 2003. [PMID: 12552133](https://pubmed.ncbi.nlm.nih.gov/12552133/)
   — Original description of NARC-1 (later PCSK9), autocatalytically processed proteinase K-like subtilase expressed in liver, kidney, intestine and developing brain.
9. Lagace TA et al.. **Secreted PCSK9 decreases the number of LDL receptors in hepatocytes and in livers of parabiotic mice.** *J Clin Invest*. 2006. [PMID: 17080197](https://pubmed.ncbi.nlm.nih.gov/17080197/)
   — Purified PCSK9 reduces cell-surface LDLR dose/time-dependently in HepG2 (D374Y ~10-fold more potent); parabiosis shows circulating PCSK9 lowers hepatic LDLR to near-undetectable levels.
10. Zhang DW et al.. **Binding of proprotein convertase subtilisin/kexin type 9 to epidermal growth factor-like repeat A of low density lipoprotein receptor decreases receptor recycling and increases degradation.** *J Biol Chem*. 2007. [PMID: 17452316](https://pubmed.ncbi.nlm.nih.gov/17452316/)
   — PCSK9 binds EGF-A repeat of LDLR; binding is calcium-dependent and increases dramatically from pH 7 to 5.2, rerouting LDLR from endosome to lysosome (prevents recycling).
11. Grefhorst A et al.. **Plasma PCSK9 preferentially reduces liver LDL receptors in mice.** *J Lipid Res*. 2008. [PMID: 18354138](https://pubmed.ncbi.nlm.nih.gov/18354138/)
   — Mouse PK of plasma PCSK9: half-life ~5 min; 32 ug bolus cut hepatic LDLR ~90% within 60 min with recovery by 6 h; liver-selective (adrenal LDLR unchanged).
12. Dietschy JM, Turley SD, Spady DK. **Role of liver in the maintenance of cholesterol and low density lipoprotein homeostasis in different animal species, including humans.** *J Lipid Res*. 1993. [PMID: 8245716](https://pubmed.ncbi.nlm.nih.gov/8245716/)
   — Review (no abstract in PubMed): across species incl. humans, liver dominates whole-body sterol synthesis/LDL clearance; framework for hepatic LDLR-dependent vs independent LDL transport rates.
13. Dietschy JM, Turley SD. **Thematic review series: brain Lipids. Cholesterol metabolism in the central nervous system during early development and in the mature animal.** *J Lipid Res*. 2004. [PMID: 15254070](https://pubmed.ncbi.nlm.nih.gov/15254070/)
   — CNS holds 23% of whole-body sterol in 2.1% of body weight (~23 mg/g); brain cholesterol is synthesized locally with no net import from plasma, efflux via 24(S)-hydroxycholesterol.
14. Grundy SM, Ahrens EH Jr, Davignon J. **The interaction of cholesterol absorption and cholesterol synthesis in man.** *J Lipid Res*. 1969. [PMID: 5819156](https://pubmed.ncbi.nlm.nih.gov/5819156/)
   — Human sterol balance: cholesterol feeding expanded body pools by up to 20 g without detectable suppression of whole-body synthesis; plant sterols reduced absorption and caused compensatory synthesis increase.
15. Altmann SW et al.. **Niemann-Pick C1 Like 1 protein is critical for intestinal cholesterol absorption.** *Science*. 2004. [PMID: 14976318](https://pubmed.ncbi.nlm.nih.gov/14976318/)
   — NPC1L1 in enterocyte brush border is required for intestinal cholesterol absorption; NPC1L1-knockout mice show substantial absorption reduction and are insensitive to ezetimibe.
16. Garcia-Calvo M et al.. **The target of ezetimibe is Niemann-Pick C1-Like 1 (NPC1L1).** *Proc Natl Acad Sci U S A*. 2005. [PMID: 15928087](https://pubmed.ncbi.nlm.nih.gov/15928087/)
   — NPC1L1 is the direct ezetimibe target: ezetimibe-glucuronide KD 12,000, 540, 40 and 220 nM for mouse, rat, rhesus and human NPC1L1; no binding in NPC1L1-null membranes.
17. Davis HR Jr et al.. **Niemann-Pick C1 Like 1 (NPC1L1) is the intestinal phytosterol and cholesterol transporter and a key modulator of whole-body cholesterol homeostasis.** *J Biol Chem*. 2004. [PMID: 15173162](https://pubmed.ncbi.nlm.nih.gov/15173162/)
   — NPC1L1-null mice resist diet-induced hypercholesterolemia (phenocopy ezetimibe), with reduced cholesterol/sitosterol uptake and compensatory rise in intestinal cholesterol synthesis.
18. Tall AR. **Plasma cholesteryl ester transfer protein.** *J Lipid Res*. 1993. [PMID: 8409761](https://pubmed.ncbi.nlm.nih.gov/8409761/)
   — Review (no abstract in PubMed): CETP mediates transfer of cholesteryl ester from HDL to apoB lipoproteins in exchange for triglyceride; relevant to HDL-to-LDL CE flux node.
19. Rader DJ et al.. **The role of reverse cholesterol transport in animals and humans and relationship to atherosclerosis.** *J Lipid Res*. 2009. [PMID: 19064999](https://pubmed.ncbi.nlm.nih.gov/19064999/)
   — Review of reverse cholesterol transport: macrophage efflux via ABCA1/ABCG1 to HDL, LCAT esterification, hepatic uptake via SR-BI or CETP transfer to apoB lipoproteins; macrophage RCT methods.
20. Acton S et al.. **Identification of scavenger receptor SR-BI as a high density lipoprotein receptor.** *Science*. 1996. [PMID: 8560269](https://pubmed.ncbi.nlm.nih.gov/8560269/)
   — SR-BI identified as high-affinity HDL receptor, expressed mainly in liver and steroidogenic tissues, mediating selective cholesteryl ester uptake distinct from LDLR pathway.
21. Bodzioch M et al.. **The gene encoding ATP-binding cassette transporter 1 is mutated in Tangier disease.** *Nat Genet*. 1999. [PMID: 10431237](https://pubmed.ncbi.nlm.nih.gov/10431237/)
   — Tangier disease (absent HDL) caused by ABC1 (ABCA1) mutations on 9q22-31; seven mutations in five kindreds; establishes ABCA1 role in HDL formation/cholesterol efflux.
22. Wang H, Eckel RH. **Lipoprotein lipase: from gene to obesity.** *Am J Physiol Endocrinol Metab*. 2009. [PMID: 19318514](https://pubmed.ncbi.nlm.nih.gov/19318514/)
   — Review: LPL is rate-limiting enzyme for hydrolysis of chylomicron/VLDL triglyceride core; tissue-specific transcriptional/post-translational regulation by nutrition and hormones.
23. Ginsberg HN. **Insulin resistance and cardiovascular disease.** *J Clin Invest*. 2000. [PMID: 10953019](https://pubmed.ncbi.nlm.nih.gov/10953019/)
   — Perspective (no abstract in PubMed): insulin resistance increases hepatic VLDL apoB secretion and causes atherogenic dyslipidemia (high TG, low HDL, small dense LDL).

## 2. Lipoprotein and PCSK9 kinetics in humans (model structure and rate constants)

24. Langer T, Strober W, Levy RI. **The metabolism of low density lipoprotein in familial type II hyperlipoproteinemia.** *J Clin Invest*. 1972. [PMID: 4336943](https://pubmed.ncbi.nlm.nih.gov/4336943/) **[CAL]**
   — (NUM) 131I-LDL turnover: LDL FCR 0.462/day in normals vs 0.237/day in FH (type II); LDL-apoB synthesis ~14.4 vs 15.0 mg/kg/day; LDL half-life 3.08 vs 4.68 days; ~70% intravascular.
25. Bilheimer DW et al.. **Mevinolin and colestipol stimulate receptor-mediated clearance of low density lipoprotein from plasma in familial hypercholesterolemia heterozygotes.** *Proc Natl Acad Sci U S A*. 1983. [PMID: 6575399](https://pubmed.ncbi.nlm.nih.gov/6575399/) **[CAL]**
   — (NUM) FH heterozygotes on mevinolin: LDL-C 262 -> 191 mg/dL (-27%), LDL FCR 0.30 -> 0.41 pools/day (+37%) with unchanged LDL synthesis; receptor-independent clearance unchanged.
26. Grundy SM, Bilheimer DW. **Inhibition of 3-hydroxy-3-methylglutaryl-CoA reductase by mevinolin in familial hypercholesterolemia heterozygotes: effects on cholesterol balance.** *Proc Natl Acad Sci U S A*. 1984. [PMID: 6371816](https://pubmed.ncbi.nlm.nih.gov/6371816/) **[CAL]**
   — (NUM) Mevinolin in FH heterozygotes lowered total-C 23% and LDL-C 24% without a severe fall in whole-body cholesterol synthesis (fecal steroid output stayed within normal range).
27. Packard CJ, Shepherd J. **Lipoprotein heterogeneity and apolipoprotein B metabolism.** *Arterioscler Thromb Vasc Biol*. 1997. [PMID: 9437204](https://pubmed.ncbi.nlm.nih.gov/9437204/)
   — Review: metabolic channelling within VLDL->IDL->LDL delipidation cascade; quantitative model for small dense LDL generation from VLDL1/VLDL2 apoB turnover data.
28. Packard CJ. **Apolipoprotein B metabolism in dyslipidaemia and the effect of drugs.** *Diabetes Nutr Metab*. 1999. [PMID: 10741344](https://pubmed.ncbi.nlm.nih.gov/10741344/)
   — Review (no abstract in PubMed): apoB kinetics in dyslipidaemia and the effects of statins, fibrates and resins on VLDL/IDL/LDL apoB production and catabolism.
29. Packard CJ et al.. **Apolipoprotein B metabolism and the distribution of VLDL and LDL subfractions.** *J Lipid Res*. 2000. [PMID: 10681415](https://pubmed.ncbi.nlm.nih.gov/10681415/) **[CAL]**
   — (NUM) D3-leucine apoB kinetics in 20 men: VLDL1 apoB production 5.4-26.6 mg/kg/d, VLDL2 0.18-8.4 mg/kg/d; direct IDL+LDL production up to half of total apoB input; LDL apoB correlates with LDL FCR (r=-0.77).
30. Millar JS, Packard CJ. **Heterogeneity of apolipoprotein B-100-containing lipoproteins: what we have learnt from kinetic studies.** *Curr Opin Lipidol*. 1998. [PMID: 9645501](https://pubmed.ncbi.nlm.nih.gov/9645501/)
   — Review: apoB-100 lipoprotein assembly by MTP; large TG-rich VLDL1 generates small dense LDL, which is cleared slowly and accumulates.
31. Adiels M et al.. **Overproduction of VLDL1 driven by hyperglycemia is a dominant feature of diabetic dyslipidemia.** *Arterioscler Thromb Vasc Biol*. 2005. [PMID: 15947244](https://pubmed.ncbi.nlm.nih.gov/15947244/) **[CAL]**
   — (NUM) Stable-isotope VLDL1/VLDL2 apoB and TG kinetics: VLDL overproduction in T2D is due to VLDL1 secretion; glucose, insulin and FFA explain 55% of VLDL1-TG production variance.
32. Gaw A et al.. **Effects of colestipol alone and in combination with simvastatin on apolipoprotein B metabolism.** *Arterioscler Thromb Vasc Biol*. 1996. [PMID: 8620338](https://pubmed.ncbi.nlm.nih.gov/8620338/) **[CAL]**
   — (NUM) Colestipol + simvastatin apoB kinetics: LDL-C -52%, LDL apoB FCR +37%, IDL clearance +214%, total LDL input -39%; colestipol alone LDL-C -23%.
33. Barrett PH, Watts GF. **Shifting the LDL-receptor paradigm in familial hypercholesterolemia: novel insights from recent kinetic studies of apolipoprotein B-100 metabolism.** *Atheroscler Suppl*. 2002. [PMID: 11923121](https://pubmed.ncbi.nlm.nih.gov/11923121/)
   — Review: in FH, hepatic apoB oversecretion adds to impaired LDLR clearance; statins may both lower apoB secretion and upregulate LDLR.
34. Ooi EM et al.. **Dose-dependent effect of rosuvastatin on apolipoprotein B-100 kinetics in the metabolic syndrome.** *Atherosclerosis*. 2008. [PMID: 17416370](https://pubmed.ncbi.nlm.nih.gov/17416370/) **[CAL]**
   — (NUM) Rosuvastatin 10 and 40 mg in metabolic syndrome dose-dependently increased VLDL, IDL and LDL apoB FCR; LDL apoB production fell only at 40 mg/day (no quantitative % given in abstract).
35. Watts GF et al.. **Factorial Effects of Evolocumab and Atorvastatin on Lipoprotein Metabolism.** *Circulation*. 2017. [PMID: 27941065](https://pubmed.ncbi.nlm.nih.gov/27941065/) **[CAL]**
   — (NUM) 2x2 factorial (n=81): atorvastatin 80 mg and evolocumab 420 mg Q2W each accelerated VLDL, IDL and LDL apoB FCR; only evolocumab lowered IDL and LDL apoB production; combination additive (P values only).
36. Reyes-Soffer G et al.. **Effects of PCSK9 Inhibition With Alirocumab on Lipoprotein Metabolism in Healthy Humans.** *Circulation*. 2017. [PMID: 27986651](https://pubmed.ncbi.nlm.nih.gov/27986651/) **[CAL]**
   — (NUM) Alirocumab 150 mg Q2W: LDL-C -55.1%, LDL-apoB -56.3%, Lp(a) -18.7%; LDL-apoB FCR +80.4%, LDL-apoB PR -23.9%; IDL-apoB FCR +46.1%, IDL->LDL conversion -27.2%; no VLDL kinetic change.
37. Lakoski SG et al.. **Genetic and metabolic determinants of plasma PCSK9 levels.** *J Clin Endocrinol Metab*. 2009. [PMID: 19351729](https://pubmed.ncbi.nlm.nih.gov/19351729/) **[CAL]**
   — (NUM) Dallas Heart Study (n=3138): plasma PCSK9 33-2988 ng/mL, median 487 ng/mL (women 517, men 450); PCSK9 explains <8% of LDL-C variance (r=0.24).
38. Persson L et al.. **Circulating proprotein convertase subtilisin kexin type 9 has a diurnal rhythm synchronous with cholesterol synthesis and is reduced by fasting in humans.** *Arterioscler Thromb Vasc Biol*. 2010. [PMID: 20884874](https://pubmed.ncbi.nlm.nih.gov/20884874/) **[CAL]**
   — Human circulating PCSK9 shows a diurnal rhythm paralleling cholesterol synthesis (lathosterol); >18 h fasting strongly lowers PCSK9; cholestyramine abolishes the rhythm; LDL-C stays stable.
39. Lambert G et al.. **Plasma PCSK9 concentrations correlate with LDL and total cholesterol in diabetic patients and are decreased by fenofibrate treatment.** *Clin Chem*. 2008. [PMID: 18436719](https://pubmed.ncbi.nlm.nih.gov/18436719/) **[CAL]**
   — (NUM) FIELD substudy: PCSK9 correlates with LDL-C (r=0.54); fenofibrate 200 mg/day for 6 weeks lowered plasma PCSK9 by 8.5%.

## 3. Statins: dose-response, pharmacokinetics, PCSK9 and Lp(a) effects

40. Jones PH et al.. **Comparison of the efficacy and safety of rosuvastatin versus atorvastatin, simvastatin, and pravastatin across doses (STELLAR* Trial).** *Am J Cardiol*. 2003. [PMID: 12860216](https://pubmed.ncbi.nlm.nih.gov/12860216/) **[CAL]**
   — (NUM) STELLAR (n=2431, 6 wk): across doses rosuvastatin lowered LDL-C 8.2% more than atorvastatin, 26% more than pravastatin, 12-18% more than simvastatin; per-dose % reductions are not in the abstract (in paper tables).
41. McKenney JM et al.. **Comparison of the efficacy of rosuvastatin versus atorvastatin, simvastatin, and pravastatin in achieving lipid goals: results from the STELLAR trial.** *Curr Med Res Opin*. 2003. [PMID: 14687438](https://pubmed.ncbi.nlm.nih.gov/14687438/) **[CAL]**
   — (NUM) STELLAR secondary analysis: LDL-C <100 mg/dL achieved in 53-80% on rosuvastatin 10-40 mg vs 18-70% atorvastatin, 8-53% simvastatin, 1-8% pravastatin.
42. Jones P et al.. **Comparative dose efficacy study of atorvastatin versus simvastatin, pravastatin, lovastatin, and fluvastatin in patients with hypercholesterolemia (the CURVES study).** *Am J Cardiol*. 1998. [PMID: 9514454](https://pubmed.ncbi.nlm.nih.gov/9514454/) **[CAL]**
   — (NUM) CURVES (n=534, 8 wk): atorvastatin 10, 20, 40 mg lowered LDL-C by 38%, 46% and 51%, more than mg-equivalent simvastatin, pravastatin, lovastatin, fluvastatin.
43. Law MR, Wald NJ, Rudnicka AR. **Quantifying effect of statins on low density lipoprotein cholesterol, ischaemic heart disease, and stroke: systematic review and meta-analysis.** *BMJ*. 2003. [PMID: 12829554](https://pubmed.ncbi.nlm.nih.gov/12829554/) **[CAL]**
   — (NUM) Meta-analysis of 164 trials: LDL-C -60% rosuvastatin 80 mg, -55% atorvastatin 80 mg, -40% atorvastatin 10/simvastatin 40/rosuvastatin 5 mg from 4.8 mmol/L; IHD risk -36% per 1 mmol/L after year 2.
44. Lennernäs H. **Clinical pharmacokinetics of atorvastatin.** *Clin Pharmacokinet*. 2003. [PMID: 14531725](https://pubmed.ncbi.nlm.nih.gov/14531725/) **[CAL]**
   — (NUM) Atorvastatin PK review: oral bioavailability 14%, Vd 381 L, protein binding >98%, CL 625 mL/min, t1/2 ~7 h, renal <1%; log-linear dose-response; CYP3A4/OATP substrate.
45. Martin PD et al.. **Metabolism, excretion, and pharmacokinetics of rosuvastatin in healthy adult male volunteers.** *Clin Ther*. 2003. [PMID: 14693307](https://pubmed.ncbi.nlm.nih.gov/14693307/) **[CAL]**
   — (NUM) [14C]-rosuvastatin 20 mg: Cmax 6.06 ng/mL at median 5 h; ~90% recovered in feces, 76.8% unchanged; absolute bioavailability 20%, absorption ~50%.
46. Luvai A et al.. **Rosuvastatin: a review of the pharmacology and clinical effectiveness in cardiovascular disease.** *Clin Med Insights Cardiol*. 2012. [PMID: 22442638](https://pubmed.ncbi.nlm.nih.gov/22442638/)
   — Review of rosuvastatin pharmacology: hydrophilic, low CYP3A4 involvement, low extrahepatic penetration, potent LDL-C lowering (qualitative abstract).
47. Careskey HE et al.. **Atorvastatin increases human serum levels of proprotein convertase subtilisin/kexin type 9.** *J Lipid Res*. 2008. [PMID: 18033751](https://pubmed.ncbi.nlm.nih.gov/18033751/) **[CAL]**
   — (NUM) Atorvastatin 40 mg/day for 16 weeks increased circulating PCSK9 by 34% while lowering LDL-C by 42%.
48. Endo A. **The discovery and development of HMG-CoA reductase inhibitors.** *J Lipid Res*. 1992. [PMID: 1464741](https://pubmed.ncbi.nlm.nih.gov/1464741/)
   — Historical review (no abstract in PubMed): discovery of compactin (ML-236B) and development of HMG-CoA reductase inhibitors.
49. Tsimikas S et al.. **Statin therapy increases lipoprotein(a) levels.** *Eur Heart J*. 2020. [PMID: 31111151](https://pubmed.ncbi.nlm.nih.gov/31111151/) **[CAL]**
   — (NUM) Patient-level meta-analysis (n=5256): statins raise Lp(a); statin/placebo geometric mean ratio 1.11; mean change +8.5% to +19.6% on statins vs -0.4% to -2.3% on placebo.
50. Bellosta S, Paoletti R, Corsini A. **Safety of statins: focus on clinical pharmacokinetics and drug interactions.** *Circulation*. 2004. [PMID: 15198967](https://pubmed.ncbi.nlm.nih.gov/15198967/)
   — Review: statin PK (lipophilicity, CYP3A4/2C9 metabolism, OATP transport) and drug interactions underlying myopathy risk.

## 4. Ezetimibe, bempedoic acid and fibrates

51. Sudhop T et al.. **Inhibition of intestinal cholesterol absorption by ezetimibe in humans.** *Circulation*. 2002. [PMID: 12370217](https://pubmed.ncbi.nlm.nih.gov/12370217/) **[CAL]**
   — (NUM) Ezetimibe 10 mg: fractional cholesterol absorption 49.8% -> 22.7% (-54%); cholesterol synthesis +89% (931 -> 1763 mg/d); LDL-C -20.4%; bile acid synthesis not significantly changed.
52. Kosoglou T et al.. **Ezetimibe: a review of its metabolism, pharmacokinetics and drug interactions.** *Clin Pharmacokinet*. 2005. [PMID: 15871634](https://pubmed.ncbi.nlm.nih.gov/15871634/) **[CAL]**
   — (NUM) Ezetimibe PK: >80% glucuronidated to active ezetimibe-glucuronide; Tmax 1-2 h; enterohepatic recycling; terminal t1/2 ~22 h; ~2-fold accumulation; ~78% fecal excretion.
53. Pandor A et al.. **Ezetimibe monotherapy for cholesterol lowering in 2,722 people: systematic review and meta-analysis of randomized controlled trials.** *J Intern Med*. 2009. [PMID: 19141093](https://pubmed.ncbi.nlm.nih.gov/19141093/) **[CAL]**
   — (NUM) Meta-analysis of 8 RCTs (12 wk): ezetimibe monotherapy LDL-C -18.58% vs placebo, total-C -13.46%, HDL-C +3.00%, TG -8.06%.
54. Cannon CP et al.. **Ezetimibe Added to Statin Therapy after Acute Coronary Syndromes.** *N Engl J Med*. 2015. [PMID: 26039521](https://pubmed.ncbi.nlm.nih.gov/26039521/) **[CAL]**
   — (NUM) IMPROVE-IT (n=18,144): time-weighted LDL-C 53.7 vs 69.5 mg/dL; 7-y primary endpoint 32.7% vs 34.7%, HR 0.936 (0.89-0.99).
55. Pinkosky SL et al.. **Liver-specific ATP-citrate lyase inhibition by bempedoic acid decreases LDL-C and attenuates atherosclerosis.** *Nat Commun*. 2016. [PMID: 27892461](https://pubmed.ncbi.nlm.nih.gov/27892461/)
   — Bempedoic acid is a liver-activated prodrug (ACSVL1) inhibiting ATP-citrate lyase -> LDLR upregulation, lower LDL-C, less atherosclerosis; ACSVL1 absent in skeletal muscle.
56. Ray KK et al.. **Safety and Efficacy of Bempedoic Acid to Reduce LDL Cholesterol.** *N Engl J Med*. 2019. [PMID: 30865796](https://pubmed.ncbi.nlm.nih.gov/30865796/) **[CAL]**
   — (NUM) CLEAR Harmony (n=2230, on max statin): week-12 LDL-C -16.5% from baseline 103.2 mg/dL; placebo-corrected -18.1 percentage points; gout 1.2% vs 0.3%.
57. Laufs U et al.. **Efficacy and Safety of Bempedoic Acid in Patients With Hypercholesterolemia and Statin Intolerance.** *J Am Heart Assoc*. 2019. [PMID: 30922146](https://pubmed.ncbi.nlm.nih.gov/30922146/) **[CAL]**
   — (NUM) CLEAR Serenity (statin-intolerant, n=345): placebo-corrected LDL-C -21.4% at week 12 (baseline 157.6 mg/dL); non-HDL-C -17.9%, apoB -15.0%, hsCRP -24.3%.
58. Goldberg AC et al.. **Effect of Bempedoic Acid vs Placebo Added to Maximally Tolerated Statins on Low-Density Lipoprotein Cholesterol in Patients at High Risk for Cardiovascular Disease: The CLEAR Wisdom Randomized Clinical Trial.** *JAMA*. 2019. [PMID: 31714986](https://pubmed.ncbi.nlm.nih.gov/31714986/) **[CAL]**
   — (NUM) CLEAR Wisdom (n=779): LDL-C -15.1% vs +2.4% (difference -17.4%) at week 12 from baseline 120.4 mg/dL; apoB difference -13.0%.
59. Ballantyne CM et al.. **Bempedoic acid plus ezetimibe fixed-dose combination in patients with hypercholesterolemia and high CVD risk treated with maximally tolerated statin therapy.** *Eur J Prev Cardiol*. 2020. [PMID: 31357887](https://pubmed.ncbi.nlm.nih.gov/31357887/) **[CAL]**
   — (NUM) Bempedoic acid + ezetimibe FDC (n=301): week-12 LDL-C -36.2% (placebo-corrected -38.0%) vs ezetimibe -23.2% and bempedoic acid -17.2%; baseline 149.8 mg/dL.
60. Nissen SE et al.. **Bempedoic Acid and Cardiovascular Outcomes in Statin-Intolerant Patients.** *N Engl J Med*. 2023. [PMID: 36876740](https://pubmed.ncbi.nlm.nih.gov/36876740/) **[CAL]**
   — (NUM) CLEAR Outcomes (n=13,970 statin-intolerant): LDL-C 139 mg/dL baseline, 21.1-percentage-point greater reduction at 6 mo; MACE-4 HR 0.87 (0.79-0.96); MI HR 0.77.
61. Keech A et al.. **Effects of long-term fenofibrate therapy on cardiovascular events in 9795 people with type 2 diabetes mellitus (the FIELD study): randomised controlled trial.** *Lancet*. 2005. [PMID: 16310551](https://pubmed.ncbi.nlm.nih.gov/16310551/) **[CAL]**
   — (NUM) FIELD (n=9795 T2D): fenofibrate primary coronary events HR 0.89 (NS); total CVD events 13.9% -> 12.5% (HR 0.89); non-fatal MI -24%; lipid changes not in this abstract.
62. Scott R et al.. **Fenofibrate Intervention and Event Lowering in Diabetes (FIELD) study: baseline characteristics and short-term effects of fenofibrate [ISRCTN64783481].** *Cardiovasc Diabetol*. 2005. [PMID: 16111499](https://pubmed.ncbi.nlm.nih.gov/16111499/) **[CAL]**
   — (NUM) FIELD run-in: 6 weeks of fenofibrate 200 mg lowered total and LDL-C by 10% and TG by 26%, and raised HDL-C by 6.5%.
63. ACCORD Study Group et al.. **Effects of combination lipid therapy in type 2 diabetes mellitus.** *N Engl J Med*. 2010. [PMID: 20228404](https://pubmed.ncbi.nlm.nih.gov/20228404/) **[CAL]**
   — (NUM) ACCORD Lipid (n=5518 T2D on simvastatin): fenofibrate add-on primary outcome 2.2% vs 2.4%/y, HR 0.92 (0.79-1.08); possible benefit if high TG + low HDL.
64. Staels B et al.. **Mechanism of action of fibrates on lipid and lipoprotein metabolism.** *Circulation*. 1998. [PMID: 9808609](https://pubmed.ncbi.nlm.nih.gov/9808609/)
   — Review: fibrates act via PPAR-alpha to raise apoA-I/A-II, lower apoC-III, increase LPL-mediated lipolysis and fatty acid oxidation, and reduce VLDL production.

## 5. PCSK9 antibodies and inclisiran

65. Sabatine MS et al.. **Evolocumab and Clinical Outcomes in Patients with Cardiovascular Disease.** *N Engl J Med*. 2017. [PMID: 28304224](https://pubmed.ncbi.nlm.nih.gov/28304224/) **[CAL]**
   — (NUM) FOURIER (n=27,564): LDL-C -59% at 48 wk, median 92 -> 30 mg/dL; primary endpoint HR 0.85 (0.79-0.92), key secondary HR 0.80 (0.73-0.88); median follow-up 2.2 y.
66. O'Donoghue ML et al.. **Lipoprotein(a), PCSK9 Inhibition, and Cardiovascular Risk.** *Circulation*. 2019. [PMID: 30586750](https://pubmed.ncbi.nlm.nih.gov/30586750/) **[CAL]**
   — (NUM) FOURIER Lp(a) analysis: baseline median Lp(a) 37 nmol/L; evolocumab reduced Lp(a) by median 26.9% at 48 wk; coronary risk HR 0.77 if Lp(a) > median vs 0.93 if <= median.
67. Giugliano RP et al.. **Clinical efficacy and safety of achieving very low LDL-cholesterol concentrations with the PCSK9 inhibitor evolocumab: a prespecified secondary analysis of the FOURIER trial.** *Lancet*. 2017. [PMID: 28859947](https://pubmed.ncbi.nlm.nih.gov/28859947/) **[CAL]**
   — (NUM) FOURIER achieved LDL-C: 10% reached <0.5 mmol/L at 4 wk; monotonic decline in CV risk down to <0.2 mmol/L with no safety signal.
68. Raal FJ et al.. **PCSK9 inhibition-mediated reduction in Lp(a) with evolocumab: an analysis of 10 clinical trials and the LDL receptor's role.** *J Lipid Res*. 2016. [PMID: 27102113](https://pubmed.ncbi.nlm.nih.gov/27102113/) **[CAL]**
   — (NUM) Pooled 10 trials (n=3278): evolocumab Q2W and monthly lowered Lp(a) by median 24.7% and 21.7% at week 12, correlated with LDL-C reduction; LDLR-mediated Lp(a) uptake in HepG2.
69. Kuchimanchi M et al.. **Population pharmacokinetics and exposure-response modeling and simulation for evolocumab in healthy volunteers and patients with hypercholesterolemia.** *J Pharmacokinet Pharmacodyn*. 2018. [PMID: 29736889](https://pubmed.ncbi.nlm.nih.gov/29736889/) **[CAL]**
   — (NUM) Evolocumab popPK (5474 patients, 11 studies, 7-420 mg IV/SC): linear + target-mediated nonlinear clearance; E-R model predicts maximal 66% LDL-C reduction at 140 mg Q2W/420 mg QM; CL, V, ka, F values not stated in abstract.
70. Gibbs JP et al.. **Impact of Target-Mediated Elimination on the Dose and Regimen of Evolocumab, a Human Monoclonal Antibody Against Proprotein Convertase Subtilisin/Kexin Type 9 (PCSK9).** *J Clin Pharmacol*. 2017. [PMID: 27861991](https://pubmed.ncbi.nlm.nih.gov/27861991/) **[CAL]**
   — (NUM) Evolocumab TMDD model: linear CL 0.256 L/day, V 2.66 L; unbound PCSK9 IC50 for LDL-C elimination 1.46 nM; 140 mg Q2W and 420 mg QM predicted ~69% time-averaged LDL-C reduction.
71. Kasichayanula S et al.. **Clinical Pharmacokinetics and Pharmacodynamics of Evolocumab, a PCSK9 Inhibitor.** *Clin Pharmacokinet*. 2018. [PMID: 29353350](https://pubmed.ncbi.nlm.nih.gov/29353350/) **[CAL]**
   — (NUM) Evolocumab clinical PK/PD review: nonlinear kinetics, effective t1/2 11-17 days; PCSK9 maximally suppressed within 4 h; LDL-C nadir ~1 wk (140 mg Q2W) or ~2 wk (420 mg QM); LDL-C -55-75%.
72. Dias CS et al.. **Effects of AMG 145 on low-density lipoprotein cholesterol levels: results from 2 randomized, double-blind, placebo-controlled, ascending-dose phase 1 studies in healthy volunteers and hypercholesterolemic subjects on statins.** *J Am Coll Cardiol*. 2012. [PMID: 23083772](https://pubmed.ncbi.nlm.nih.gov/23083772/) **[CAL]**
   — (NUM) Evolocumab (AMG 145) phase 1: LDL-C reduced up to 64% after single dose >=21 mg and up to 81% with repeated doses >=35 mg QW.
73. Stein EA et al.. **Effect of a monoclonal antibody to PCSK9 on LDL cholesterol.** *N Engl J Med*. 2012. [PMID: 22435370](https://pubmed.ncbi.nlm.nih.gov/22435370/) **[CAL]**
   — (NUM) Alirocumab (REGN727) phase 1: 50, 100, 150 mg SC lowered LDL-C by 39.2, 53.7 and 61.0 percentage points vs placebo on atorvastatin.
74. Robinson JG et al.. **Effect of evolocumab or ezetimibe added to moderate- or high-intensity statin therapy on LDL-C lowering in patients with hypercholesterolemia: the LAPLACE-2 randomized clinical trial.** *JAMA*. 2014. [PMID: 24825642](https://pubmed.ncbi.nlm.nih.gov/24825642/) **[CAL]**
   — (NUM) LAPLACE-2 (n=1899): evolocumab on statins lowered LDL-C 66-75% (Q2W) and 63-75% (monthly) vs placebo; high-intensity statin groups reached 33-38 mg/dL.
75. Koren MJ et al.. **Anti-PCSK9 monotherapy for hypercholesterolemia: the MENDEL-2 randomized, controlled phase III clinical trial of evolocumab.** *J Am Coll Cardiol*. 2014. [PMID: 24691094](https://pubmed.ncbi.nlm.nih.gov/24691094/) **[CAL]**
   — (NUM) MENDEL-2 monotherapy (n=614): evolocumab lowered LDL-C 55-57% more than placebo and 38-40% more than ezetimibe.
76. Blom DJ et al.. **A 52-week placebo-controlled trial of evolocumab in hyperlipidemia.** *N Engl J Med*. 2014. [PMID: 24678979](https://pubmed.ncbi.nlm.nih.gov/24678979/) **[CAL]**
   — (NUM) DESCARTES (n=901, 52 wk): evolocumab 420 mg Q4W placebo-corrected LDL-C -57.0%; -55.7% diet, -61.6% atorva 10, -56.8% atorva 80, -48.5% atorva 80 + ezetimibe.
77. Nicholls SJ et al.. **Effect of Evolocumab on Progression of Coronary Disease in Statin-Treated Patients: The GLAGOV Randomized Clinical Trial.** *JAMA*. 2016. [PMID: 27846344](https://pubmed.ncbi.nlm.nih.gov/27846344/) **[CAL]**
   — (NUM) GLAGOV (n=968, 76 wk): time-weighted LDL-C 93.0 vs 36.6 mg/dL; PAV +0.05% placebo vs -0.95% evolocumab (difference -1.0%); regression 64.3% vs 47.3%.
78. Sabatine MS et al.. **Efficacy and safety of evolocumab in reducing lipids and cardiovascular events.** *N Engl J Med*. 2015. [PMID: 25773607](https://pubmed.ncbi.nlm.nih.gov/25773607/) **[CAL]**
   — (NUM) OSLER-1/2 (n=4465): evolocumab LDL-C -61%, median 120 -> 48 mg/dL; 1-y CV events 2.18% -> 0.95% (HR 0.47, exploratory).
79. Schwartz GG et al.. **Alirocumab and Cardiovascular Outcomes after Acute Coronary Syndrome.** *N Engl J Med*. 2018. [PMID: 30403574](https://pubmed.ncbi.nlm.nih.gov/30403574/) **[CAL]**
   — (NUM) ODYSSEY OUTCOMES (n=18,924 post-ACS): alirocumab 75/150 mg Q2W titrated to LDL-C 25-50 mg/dL; primary endpoint 9.5% vs 11.1%, HR 0.85 (0.78-0.93); death HR 0.85.
80. Robinson JG et al.. **Efficacy and safety of alirocumab in reducing lipids and cardiovascular events.** *N Engl J Med*. 2015. [PMID: 25773378](https://pubmed.ncbi.nlm.nih.gov/25773378/) **[CAL]**
   — (NUM) ODYSSEY LONG TERM (n=2341): alirocumab 150 mg Q2W LDL-C -62 percentage points vs placebo at week 24, sustained to 78 wk; post hoc MACE HR 0.52.
81. Fitzgerald K et al.. **A Highly Durable RNAi Therapeutic Inhibitor of PCSK9.** *N Engl J Med*. 2017. [PMID: 27959715](https://pubmed.ncbi.nlm.nih.gov/27959715/) **[CAL]**
   — (NUM) Inclisiran phase 1: single doses >=300 mg lowered PCSK9 up to 74.5% and LDL-C up to 50.6%; multiple doses up to 83.8% PCSK9 and 59.7% LDL-C reduction at day 84; durable to day 180.
82. Ray KK et al.. **Inclisiran in Patients at High Cardiovascular Risk with Elevated LDL Cholesterol.** *N Engl J Med*. 2017. [PMID: 28306389](https://pubmed.ncbi.nlm.nih.gov/28306389/) **[CAL]**
   — (NUM) ORION-1 (n=501): day-180 LDL-C -27.9% to -41.9% after one dose and -35.5% to -52.6% after two doses; 300 mg x2 gave greatest reduction (48% reached <50 mg/dL).
83. Ray KK et al.. **Two Phase 3 Trials of Inclisiran in Patients with Elevated LDL Cholesterol.** *N Engl J Med*. 2020. [PMID: 32187462](https://pubmed.ncbi.nlm.nih.gov/32187462/) **[CAL]**
   — (NUM) ORION-10/11 (n=1561/1617): inclisiran 284 mg day 1, 90, then q6mo; day-510 placebo-corrected LDL-C -52.3% and -49.9%; time-adjusted -53.8% and -49.2%; PCSK9 change not in abstract.
84. Raal FJ et al.. **Inclisiran for the Treatment of Heterozygous Familial Hypercholesterolemia.** *N Engl J Med*. 2020. [PMID: 32197277](https://pubmed.ncbi.nlm.nih.gov/32197277/) **[CAL]**
   — (NUM) ORION-9 HeFH (n=482): day-510 LDL-C -39.7% vs +8.2% placebo (difference -47.9 points); time-averaged difference -44.3 points; baseline 153 mg/dL.
85. Ray KK et al.. **Long-term efficacy and safety of inclisiran in patients with high cardiovascular risk and elevated LDL cholesterol (ORION-3): results from the 4-year open-label extension of the ORION-1 trial.** *Lancet Diabetes Endocrinol*. 2023. [PMID: 36620965](https://pubmed.ncbi.nlm.nih.gov/36620965/) **[CAL]**
   — (NUM) ORION-3 4-year extension: LDL-C -47.5% at day 210, 4-year average -44.2%; PCSK9 reductions 62.2% to 77.8%.
86. Wright RS et al.. **Effects of Renal Impairment on the Pharmacokinetics, Efficacy, and Safety of Inclisiran: An Analysis of the ORION-7 and ORION-1 Studies.** *Mayo Clin Proc*. 2020. [PMID: 31630870](https://pubmed.ncbi.nlm.nih.gov/31630870/) **[CAL]**
   — (NUM) Inclisiran 300 mg (ORION-7/ORION-1): PCSK9 -68% to -80% at day 60 across renal function; ORION-1 2-dose 300 mg PCSK9 -67.3% to -73.0%, LDL-C -50.9% to -58.0% at day 180; plasma drug undetectable at 48 h.
87. Kallend D et al.. **Pharmacokinetics and pharmacodynamics of inclisiran, a small interfering RNA therapy, in patients with hepatic impairment.** *J Clin Lipidol*. 2022. [PMID: 35168913](https://pubmed.ncbi.nlm.nih.gov/35168913/) **[CAL]**
   — (NUM) Inclisiran 300 mg single dose PK: Cmax at 4-6 h, undetectable in plasma by 48 h; exposure 1.24-fold (mild) and 2.03-fold (moderate) higher in hepatic impairment.
88. Tomlinson B et al.. **An evaluation of the pharmacokinetics of inclisiran in the treatment of atherosclerotic cardiovascular disease.** *Expert Opin Drug Metab Toxicol*. 2021. [PMID: 35025707](https://pubmed.ncbi.nlm.nih.gov/35025707/)
   — Inclisiran PK review: GalNAc-conjugated siRNA, rapid hepatic uptake, cleared from circulation within ~24 h; 300 mg day 1, 90, then q6mo gives ~50% durable LDL-C reduction.

## 6. Atherosclerosis imaging (IVUS) and cardiovascular outcomes

89. Nissen SE et al.. **Effect of intensive compared with moderate lipid-lowering therapy on progression of coronary atherosclerosis: a randomized controlled trial.** *JAMA*. 2004. [PMID: 14996776](https://pubmed.ncbi.nlm.nih.gov/14996776/) **[CAL]**
   — (NUM) REVERSAL (n=502 IVUS): LDL-C 150.2 -> 110 (pravastatin 40) vs 79 mg/dL (atorvastatin 80); atheroma volume +2.7% vs -0.4%; CRP -5.2% vs -36.4%.
90. Nissen SE et al.. **Effect of very high-intensity statin therapy on regression of coronary atherosclerosis: the ASTEROID trial.** *JAMA*. 2006. [PMID: 16533939](https://pubmed.ncbi.nlm.nih.gov/16533939/) **[CAL]**
   — (NUM) ASTEROID (n=349): rosuvastatin 40 mg LDL-C 130.4 -> 60.8 mg/dL (-53.2%), HDL-C +14.7%; PAV -0.98% (median -0.79%); most-diseased 10-mm atheroma -6.1 mm3.
91. Nicholls SJ et al.. **Effect of two intensive statin regimens on progression of coronary disease.** *N Engl J Med*. 2011. [PMID: 22085316](https://pubmed.ncbi.nlm.nih.gov/22085316/) **[CAL]**
   — (NUM) SATURN (n=1039, 104 wk): LDL-C 62.6 (rosuva 40) vs 70.2 mg/dL (atorva 80); PAV -1.22% vs -0.99% (P=0.17); TAV -6.39 vs -4.42 mm3.
92. Nicholls SJ et al.. **Statins, high-density lipoprotein cholesterol, and regression of coronary atherosclerosis.** *JAMA*. 2007. [PMID: 17284700](https://pubmed.ncbi.nlm.nih.gov/17284700/) **[CAL]**
   — (NUM) Pooled 4 IVUS trials (n=1455): LDL-C 124.0 -> 87.5 mg/dL, HDL-C +7.5%; PAV +0.5%; LDL-C beta 0.11 and HDL-C increase beta -0.26 independently predict regression.
93. Cholesterol Treatment Trialists’ (CTT) Collaboration et al.. **Efficacy and safety of more intensive lowering of LDL cholesterol: a meta-analysis of data from 170,000 participants in 26 randomised trials.** *Lancet*. 2010. [PMID: 21067804](https://pubmed.ncbi.nlm.nih.gov/21067804/) **[CAL]**
   — (NUM) CTT 2010 (26 trials, ~170,000): major vascular events RR 0.78 per 1.0 mmol/L LDL-C reduction (i.e., ~22%); all-cause mortality RR 0.90 per mmol/L; intensive vs less intensive -15%.
94. Baigent C et al.. **Efficacy and safety of cholesterol-lowering treatment: prospective meta-analysis of data from 90,056 participants in 14 randomised trials of statins.** *Lancet*. 2005. [PMID: 16214597](https://pubmed.ncbi.nlm.nih.gov/16214597/) **[CAL]**
   — (NUM) CTT 2005 (14 trials, 90,056): per 1 mmol/L LDL-C reduction, major vascular events RR 0.79, all-cause mortality RR 0.88, coronary mortality RR 0.81.
95. Silverman MG et al.. **Association Between Lowering LDL-C and Cardiovascular Risk Reduction Among Different Therapeutic Interventions: A Systematic Review and Meta-analysis.** *JAMA*. 2016. [PMID: 27673306](https://pubmed.ncbi.nlm.nih.gov/27673306/) **[CAL]**
   — (NUM) Meta-regression (49 trials, 312,175): major vascular events RR 0.77 per 1 mmol/L for statins and 0.75 for other LDLR-upregulating therapies; PCSK9i observed RR 0.49 vs expected 0.61.
96. Ference BA et al.. **Low-density lipoproteins cause atherosclerotic cardiovascular disease. 1. Evidence from genetic, epidemiologic, and clinical studies. A consensus statement from the European Atherosclerosis Society Consensus Panel.** *Eur Heart J*. 2017. [PMID: 28444290](https://pubmed.ncbi.nlm.nih.gov/28444290/)
   — EAS consensus: log-linear, dose-dependent relation between cumulative LDL-C exposure and ASCVD across >2 million participants and >150,000 events; LDL is causal.
97. Glass CK, Witztum JL. **Atherosclerosis. the road ahead.** *Cell*. 2001. [PMID: 11239408](https://pubmed.ncbi.nlm.nih.gov/11239408/)
   — Review (no abstract in PubMed): atherosclerosis as lipid-driven chronic inflammatory disease (oxidized LDL, macrophage foam cells, innate/adaptive immunity).
98. Tabas I, Williams KJ, Borén J. **Subendothelial lipoprotein retention as the initiating process in atherosclerosis: update and therapeutic implications.** *Circulation*. 2007. [PMID: 17938300](https://pubmed.ncbi.nlm.nih.gov/17938300/)
   — Response-to-retention: subendothelial retention of apoB lipoproteins initiates atherogenesis; lifelong low apoB associated with ~90% lower CAD risk.
99. [No authors listed]. **Randomised trial of cholesterol lowering in 4444 patients with coronary heart disease: the Scandinavian Simvastatin Survival Study (4S).** *Lancet*. 1994. [PMID: 7968073](https://pubmed.ncbi.nlm.nih.gov/7968073/) **[CAL]**
   — (NUM) 4S (n=4444): simvastatin changed total-C -25%, LDL-C -35%, HDL-C +8%; all-cause death RR 0.70; major coronary events RR 0.66 over 5.4 y.
100. Shepherd J et al.. **Prevention of coronary heart disease with pravastatin in men with hypercholesterolemia. West of Scotland Coronary Prevention Study Group.** *N Engl J Med*. 1995. [PMID: 7566020](https://pubmed.ncbi.nlm.nih.gov/7566020/) **[CAL]**
   — (NUM) WOSCOPS (n=6595): pravastatin 40 mg lowered total-C 20% and LDL-C 26%; definite coronary events -31%.
101. Heart Protection Study Collaborative Group. **MRC/BHF Heart Protection Study of cholesterol lowering with simvastatin in 20,536 high-risk individuals: a randomised placebo-controlled trial.** *Lancet*. 2002. [PMID: 12114036](https://pubmed.ncbi.nlm.nih.gov/12114036/) **[CAL]**
   — (NUM) HPS (n=20,536): simvastatin 40 mg, average LDL-C difference 1.0 mmol/L; major vascular events -24% (19.8% vs 25.2%); all-cause mortality 12.9% vs 14.7%.
102. Sever PS et al.. **Prevention of coronary and stroke events with atorvastatin in hypertensive patients who have average or lower-than-average cholesterol concentrations, in the Anglo-Scandinavian Cardiac Outcomes Trial--Lipid Lowering Arm (ASCOT-LLA): a multicentre randomised controlled trial.** *Lancet*. 2003. [PMID: 12686036](https://pubmed.ncbi.nlm.nih.gov/12686036/) **[CAL]**
   — (NUM) ASCOT-LLA (n=10,305): atorvastatin 10 mg primary endpoint HR 0.64 (0.50-0.83); total-C lowered ~1.3 mmol/L at 12 months.
103. Cannon CP et al.. **Intensive versus moderate lipid lowering with statins after acute coronary syndromes.** *N Engl J Med*. 2004. [PMID: 15007110](https://pubmed.ncbi.nlm.nih.gov/15007110/) **[CAL]**
   — (NUM) PROVE IT-TIMI 22 (n=4162 ACS): median LDL-C 95 (prava 40) vs 62 mg/dL (atorva 80); 2-y primary endpoint 26.3% vs 22.4% (16% hazard reduction).
104. LaRosa JC et al.. **Intensive lipid lowering with atorvastatin in patients with stable coronary disease.** *N Engl J Med*. 2005. [PMID: 15755765](https://pubmed.ncbi.nlm.nih.gov/15755765/) **[CAL]**
   — (NUM) TNT (n=10,001): mean LDL-C 77 (atorva 80) vs 101 mg/dL (atorva 10); major CV events 8.7% vs 10.9%, HR 0.78 (0.69-0.89).
105. Ridker PM et al.. **Rosuvastatin to prevent vascular events in men and women with elevated C-reactive protein.** *N Engl J Med*. 2008. [PMID: 18997196](https://pubmed.ncbi.nlm.nih.gov/18997196/) **[CAL]**
   — (NUM) JUPITER (n=17,802): rosuvastatin 20 mg lowered LDL-C 50% and hsCRP 37%; primary endpoint HR 0.56 (0.46-0.69).

## 7. Lp(a) and familial hypercholesterolaemia

106. Nordestgaard BG et al.. **Lipoprotein(a) as a cardiovascular risk factor: current status.** *Eur Heart J*. 2010. [PMID: 20965889](https://pubmed.ncbi.nlm.nih.gov/20965889/)
   — EAS consensus: Lp(a) causally and continuously associated with CVD; screen once in intermediate/high-risk patients; desirable Lp(a) <80th percentile (<~50 mg/dL).
107. Kamstrup PR et al.. **Genetically elevated lipoprotein(a) and increased risk of myocardial infarction.** *JAMA*. 2009. [PMID: 19509380](https://pubmed.ncbi.nlm.nih.gov/19509380/)
   — Mendelian randomization: Lp(a) >95th percentile HR 2.6 for MI; KIV-2 repeat number explains 21-27% of Lp(a) variation; mean Lp(a) 56 vs 15 mg/dL in lowest vs highest KIV-2 quartile.
108. Clarke R et al.. **Genetic variants associated with Lp(a) lipoprotein level and coronary disease.** *N Engl J Med*. 2009. [PMID: 20032323](https://pubmed.ncbi.nlm.nih.gov/20032323/)
   — LPA variants rs10455872 (OR 1.70) and rs3798220 (OR 1.92) for coronary disease, associated with higher Lp(a), fewer KIV-2 repeats and small isoforms.
109. Kronenberg F et al.. **Lipoprotein(a) in atherosclerotic cardiovascular disease and aortic stenosis: a European Atherosclerosis Society consensus statement.** *Eur Heart J*. 2022. [PMID: 36036785](https://pubmed.ncbi.nlm.nih.gov/36036785/)
   — 2022 EAS Lp(a) consensus: causal, continuous association with ASCVD and aortic stenosis across ethnicities; risk persists at very low LDL-C.
110. Tsimikas S. **A Test in Context: Lipoprotein(a): Diagnosis, Prognosis, Controversies, and Emerging Therapies.** *J Am Coll Cardiol*. 2017. [PMID: 28183512](https://pubmed.ncbi.nlm.nih.gov/28183512/)
   — Review: PCSK9 inhibitors and mipomersen lower Lp(a) 20-30%, RNA-targeted therapies >80%; statins tend to raise Lp(a).
111. Defesche JC et al.. **Familial hypercholesterolaemia.** *Nat Rev Dis Primers*. 2017. [PMID: 29219151](https://pubmed.ncbi.nlm.nih.gov/29219151/)
   — Primer: FH mostly autosomal dominant LDLR mutations (also APOB, PCSK9); lifelong LDL-C lowering improves CVD-free survival.
112. Nordestgaard BG et al.. **Familial hypercholesterolaemia is underdiagnosed and undertreated in the general population: guidance for clinicians to prevent coronary heart disease: consensus statement of the European Atherosclerosis Society.** *Eur Heart J*. 2013. [PMID: 23956253](https://pubmed.ncbi.nlm.nih.gov/23956253/)
   — EAS consensus: HeFH prevalence 1/500 to 1/200 (14-34 million worldwide), <1% diagnosed in most countries; up to 13-fold CHD risk; LDL-C targets <2.5 (adults) / <1.8 mmol/L (CHD).

## 8. Guidelines, LDL-C estimation and published QSP / mechanistic models

113. Grundy SM et al.. **2018 AHA/ACC/AACVPR/AAPA/ABC/ACPM/ADA/AGS/APhA/ASPC/NLA/PCNA Guideline on the Management of Blood Cholesterol: A Report of the American College of Cardiology/American Heart Association Task Force on Clinical Practice Guidelines.** *J Am Coll Cardiol*. 2019. [PMID: 30423393](https://pubmed.ncbi.nlm.nih.gov/30423393/)
   — 2018 AHA/ACC multisociety cholesterol guideline (no abstract in PubMed; content from guideline text, not abstract): statin-intensity framework and LDL-C >=70 mg/dL threshold for adding ezetimibe/PCSK9i in very-high-risk ASCVD.
114. Mach F et al.. **2019 ESC/EAS Guidelines for the management of dyslipidaemias: lipid modification to reduce cardiovascular risk.** *Eur Heart J*. 2020. [PMID: 31504418](https://pubmed.ncbi.nlm.nih.gov/31504418/)
   — 2019 ESC/EAS dyslipidaemia guideline (no abstract in PubMed; content from guideline text): LDL-C goal <1.4 mmol/L (55 mg/dL) and >=50% reduction for very-high-risk patients.
115. Visseren FLJ et al.. **2021 ESC Guidelines on cardiovascular disease prevention in clinical practice.** *Eur Heart J*. 2021. [PMID: 34458905](https://pubmed.ncbi.nlm.nih.gov/34458905/)
   — 2021 ESC CVD prevention guideline (no abstract in PubMed; content from guideline text): SCORE2/SCORE2-OP risk estimation and stepwise lipid targets.
116. Friedewald WT, Levy RI, Fredrickson DS. **Estimation of the concentration of low-density lipoprotein cholesterol in plasma, without use of the preparative ultracentrifuge.** *Clin Chem*. 1972. [PMID: 4337382](https://pubmed.ncbi.nlm.nih.gov/4337382/)
   — Friedewald equation (no abstract in PubMed; standard formula): LDL-C = total-C - HDL-C - TG/5 (mg/dL), valid for TG <400 mg/dL.
117. Martin SS et al.. **Comparison of a novel method vs the Friedewald equation for estimating low-density lipoprotein cholesterol levels from the standard lipid profile.** *JAMA*. 2013. [PMID: 24240933](https://pubmed.ncbi.nlm.nih.gov/24240933/)
   — Martin-Hopkins equation (n=1.35 million): median TG:VLDL-C ratio 5.2 (IQR 4.5-6.0); risk-class concordance 91.7% vs 85.4% for Friedewald.
118. Sampson M et al.. **A New Equation for Calculation of Low-Density Lipoprotein Cholesterol in Patients With Normolipidemia and/or Hypertriglyceridemia.** *JAMA Cardiol*. 2020. [PMID: 32101259](https://pubmed.ncbi.nlm.nih.gov/32101259/)
   — Sampson (NIH) equation: RMSE 15.2 vs 32 mg/dL (Friedewald) and 25.7 (Martin); accurate up to TG 800 mg/dL; 35% fewer misclassifications in hypertriglyceridemia.
119. Gadkar K et al.. **A Mechanistic Systems Pharmacology Model for Prediction of LDL Cholesterol Lowering by PCSK9 Antagonism in Human Dyslipidemic Populations.** *CPT Pharmacometrics Syst Pharmacol*. 2014. [PMID: 25426564](https://pubmed.ncbi.nlm.nih.gov/25426564/)
   — QSP model of LDL-LDLR-PCSK9 cross-regulation with statin and anti-PCSK9 mAb in virtual populations; predicts compromised response when functional LDLR <10% (HoFH).
120. Ming JE et al.. **A Quantitative Systems Pharmacology Platform to Investigate the Impact of Alirocumab and Cholesterol-Lowering Therapies on Lipid Profiles and Plaque Characteristics.** *Gene Regul Syst Bio*. 2017. [PMID: 28804243](https://pubmed.ncbi.nlm.nih.gov/28804243/)
   — QSP platform integrating hepatic/peripheral cholesterol metabolism and PCSK9 to simulate alirocumab, statins and combinations; includes exploratory plaque-dynamics model.
121. Mc Auley MT et al.. **A whole-body mathematical model of cholesterol metabolism and its age-associated dysregulation.** *BMC Syst Biol*. 2012. [PMID: 23046614](https://pubmed.ncbi.nlm.nih.gov/23046614/)
   — Whole-body ODE model of cholesterol metabolism explaining age-related LDL-C rise via increased absorption and reduced LDL clearance.
122. van de Pas NC et al.. **A physiologically based in silico kinetic model predicting plasma cholesterol concentrations in humans.** *J Lipid Res*. 2012. [PMID: 23024287](https://pubmed.ncbi.nlm.nih.gov/23024287/)
   — Human PBK model with 21 reactions and 8 cholesterol pools (incl. CETP); predicted total-C within 36% across 10 genetic mutations; HDL-C most sensitive to hepatic transport and CETP.
123. van de Pas NC et al.. **Predicting individual responses to pravastatin using a physiologically based kinetic model for plasma cholesterol concentrations.** *J Pharmacokinet Pharmacodyn*. 2014. [PMID: 25106950](https://pubmed.ncbi.nlm.nih.gov/25106950/)
   — PBK cholesterol model + pravastatin PK: predicted vs observed at 40 mg/d -15% vs -22% total-C; 7609 virtual subjects; hepatic/peripheral synthesis dominate non-HDL-C response.
124. Paalvast Y, Kuivenhoven JA, Groen AK. **Evaluating computational models of cholesterol metabolism.** *Biochim Biophys Acta*. 2015. [PMID: 26143380](https://pubmed.ncbi.nlm.nih.gov/26143380/)
   — Evaluation of 11 ODE cholesterol models: 10 used plausible assumptions but only 3 correctly predicted statin-induced decrease in plasma total/LDL-C or increased LDL uptake.
125. Pool F et al.. **A mathematical model of the mevalonate cholesterol biosynthesis pathway.** *J Theor Biol*. 2018. [PMID: 29355536](https://pubmed.ncbi.nlm.nih.gov/29355536/)
   — ODE model of mevalonate pathway in hepatocyte: HMG-CoA reductase and squalene synthase are rate limiting; SREBP-2 feedback governs overall dynamics.
126. Lu J et al.. **An in-silico model of lipoprotein metabolism and kinetics for the evaluation of targets and biomarkers in the reverse cholesterol transport pathway.** *PLoS Comput Biol*. 2014. [PMID: 24625468](https://pubmed.ncbi.nlm.nih.gov/24625468/)
   — ODE lipoprotein/RCT model with HDL geometry and apoA-I recycling, calibrated to literature and used in virtual populations to evaluate RCT targets and biomarkers.
127. Bhattacharya BS et al.. **A mathematical model of the sterol regulatory element binding protein 2 cholesterol biosynthesis pathway.** *J Theor Biol*. 2014. [PMID: 24444765](https://pubmed.ncbi.nlm.nih.gov/24444765/)
   — ODE model of SREBP-2-HMGCR negative feedback in hepatocyte; steady state can be monotonic, damped or purely oscillatory depending on parameters.
128. Wattis JA et al.. **Mathematical model for low density lipoprotein (LDL) endocytosis by hepatocytes.** *Bull Math Biol*. 2008. [PMID: 18716843](https://pubmed.ncbi.nlm.nih.gov/18716843/)
   — ODE model of receptor-mediated LDL endocytosis (binding, coated-pit internalization, endosome, lysosomal degradation, receptor recycling) validated against in vitro data.
129. Morgan AE, Mc Auley MT. **Cholesterol Homeostasis: An In Silico Investigation into How Aging Disrupts Its Key Hepatic Regulatory Mechanisms.** *Biology (Basel)*. 2020. [PMID: 33007859](https://pubmed.ncbi.nlm.nih.gov/33007859/)
   — Hepatic intracellular cholesterol model: age-related fall in ACAT2 activity impacts homeostasis more than increased HMGCR activity.
