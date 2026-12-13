# Behçet's Disease QSP model — references (v2, verified 2026-12-13)

Every PMID below was fetched from PubMed E-utilities and its title compared with the citation
(`python3 scripts/validate_refs.py behcet-disease/bd_references.md`). "Used for" says where the
paper enters the model: a fitted target, a held-out check, a falsifier, a fixed parameter, or context
only (map). Check IDs refer to `bd_calibration.csv`.

---

## 1. Disease definition, classification, epidemiology and natural history

1. **Yazici Y, et al. Behçet syndrome. Nat Rev Dis Primers. 2021;7(1):67.**
   <https://pubmed.ncbi.nlm.nih.gov/34531393/>
   Used for: Context (map): disease overview and organ phenotypes.

2. **Yazici H, et al. Behçet syndrome: a contemporary view. Nat Rev Rheumatol. 2018;14(2):107-119.**
   <https://pubmed.ncbi.nlm.nih.gov/29296024/>
   Used for: Context: clinical heterogeneity, sex and age effects on severity.

3. **Sakane T, et al. Behçet's disease. N Engl J Med. 1999;341(17):1284-91.**
   <https://pubmed.ncbi.nlm.nih.gov/10528040/>
   Used for: Context: overview of pathogenesis (neutrophil hyperfunction, Th1).

4. **International Study Group for Behçet's Disease. Criteria for diagnosis of Behçet's disease. International Study Group for Behçet's Disease. Lancet. 1990;335(8697):1078-80.**
   <https://pubmed.ncbi.nlm.nih.gov/1970380/>
   Used for: Context: ISG classification (recurrent oral ulceration plus two of genital ulcers, eye, skin, pathergy); trial entry criteria.

5. **International Team for the Revision of the International Criteria for Behçet's Disease (ITR-ICBD). The International Criteria for Behçet's Disease (ICBD): a collaborative study of 27 countries on the sensitivity and specificity of the new criteria. J Eur Acad Dermatol Venereol. 2014;28(3):338-47.**
   <https://pubmed.ncbi.nlm.nih.gov/23441863/>
   Used for: Context: ICBD criteria.

6. **Davatchi F, et al. Adult Behcet's disease in Iran: analysis of 6075 patients. Int J Rheum Dis. 2016;19(1):95-103.**
   <https://pubmed.ncbi.nlm.nih.gov/26258691/>
   Used for: Context: frequency of manifestations in 6075 patients (oral ulcers ~98 %, eye ~56 %).

7. **Kural-Seyahi E, et al. The long-term mortality and morbidity of Behçet syndrome: a 2-decade outcome survey of 387 patients followed at a dedicated center. Medicine (Baltimore). 2003;82(1):60-76.**
   <https://pubmed.ncbi.nlm.nih.gov/12544711/>
   Used for: Fixed structure: activity burns out over years; KBURN_NH (fitted, see Tugal-Tutkun 2004) represents this.

8. **Bhakta BB, et al. Behçet's disease: evaluation of a new instrument to measure clinical activity. Rheumatology (Oxford). 1999;38(8):728-33.**
   <https://pubmed.ncbi.nlm.nih.gov/10501420/>
   Used for: Endpoint definition: BDCAF items; the model's BDCAF5 is a 5-item expected count over 4 weeks.

## 2. Genetics and HLA-B51

9. **de Menthon M, et al. HLA-B51/B5 and the risk of Behçet's disease: a systematic review and meta-analysis of case-control genetic association studies. Arthritis Rheum. 2009;61(10):1287-96.**
   <https://pubmed.ncbi.nlm.nih.gov/19790126/>
   Used for: Context: HLA-B51 carriage OR ~5.8 for disease.

10. **Maldini C, et al. Relationships of HLA-B51 or B5 genotype with Behcet's disease clinical characteristics: systematic review and meta-analyses of observational studies. Rheumatology (Oxford). 2012;51(5):887-900.**
   <https://pubmed.ncbi.nlm.nih.gov/22240504/>
   Used for: Parameter RR_B51 = 1.13 (eye involvement RR 1.13; genital ulcers 1.07; skin 1.10). v1 used an unsupported x1.4 severity multiplier.

11. **Mizuki N, et al. Genome-wide association studies identify IL23R-IL12RB2 and IL10 as Behçet's disease susceptibility loci. Nat Genet. 2010;42(8):703-6.**
   <https://pubmed.ncbi.nlm.nih.gov/20622879/>
   Used for: Context: IL23R-IL12RB2 and IL10 loci (adaptive drive DA).

12. **Remmers EF, et al. Genome-wide association study identifies variants in the MHC class I, IL10, and IL23R-IL12RB2 regions associated with Behçet's disease. Nat Genet. 2010;42(8):698-702.**
   <https://pubmed.ncbi.nlm.nih.gov/20622878/>
   Used for: Context: MHC class I, IL10, IL23R-IL12RB2 loci.

13. **Kirino Y, et al. Genome-wide association analysis identifies new susceptibility loci for Behçet's disease and epistasis between HLA-B*51 and ERAP1. Nat Genet. 2013;45(2):202-7.**
   <https://pubmed.ncbi.nlm.nih.gov/23291587/>
   Used for: Context: ERAP1-HLA-B51 epistasis (antigen presentation, map).

14. **Takeuchi M, et al. The immunogenetics of Behçet's disease: A comprehensive review. J Autoimmun. 2015;64:137-48.**
   <https://pubmed.ncbi.nlm.nih.gov/26347074/>
   Used for: Context: immunogenetics review.

## 3. Immunopathogenesis (structure of the immune core)

15. **Gül A. Pathogenesis of Behçet's disease: autoinflammatory features and beyond. Semin Immunopathol. 2015;37(4):413-8.**
   <https://pubmed.ncbi.nlm.nih.gov/26068404/>
   Used for: Structure: autoinflammatory (innate drive D) plus adaptive (DA) components.

16. **Safi R, et al. Neutrophils contribute to vasculitis by increased release of neutrophil extracellular traps in Behçet's disease. J Dermatol Sci. 2018;92(2):143-150.**
   <https://pubmed.ncbi.nlm.nih.gov/30237006/>
   Used for: Structure: neutrophil NET release drives endothelial injury (NEU -> ENDO).

17. **Frassanito MA, et al. Th1 polarization of the immune response in Behçet's disease: a putative pathogenetic role of interleukin-12. Arthritis Rheum. 1999;42(9):1967-74.**
   <https://pubmed.ncbi.nlm.nih.gov/10513814/>
   Used for: Structure: Th1/IL-12 polarisation (TH1 -> TNF; ocular drive).

18. **Hamzaoui K. Th17 cells in Behçet's disease: a new immunoregulatory axis. Clin Exp Rheumatol. 2011;29(4 Suppl 67):S71-6.**
   <https://pubmed.ncbi.nlm.nih.gov/21968241/>
   Used for: Structure: Th17/IL-17 axis (TH17 -> IL17 -> neutrophils; mucosal drive).

19. **Lopalco G, et al. Putative Role of Serum Amyloid-A and Proinflammatory Cytokines as Biomarkers for Behcet's Disease. Medicine (Baltimore). 2015;94(42):e1858.**
   <https://pubmed.ncbi.nlm.nih.gov/26496336/>
   Used for: Context: serum cytokines and SAA as activity biomarkers; supports healthy level H ~1/3 of active disease (assumption).

20. **Pepys MB, et al. C-reactive protein: a critical update. J Clin Invest. 2003;111(12):1805-12.**
   <https://pubmed.ncbi.nlm.nih.gov/12813013/>
   Used for: Parameter K_CRP: CRP half-life ~19 h.

## 4. Uveitis and vision

21. **Tugal-Tutkun I, et al. Uveitis in Behçet disease: an analysis of 880 patients. Am J Ophthalmol. 2004;138(3):373-80.**
   <https://pubmed.ncbi.nlm.nih.gov/15364218/>
   Used for: Fitted targets F10-F12 and held-out H7: loss of useful vision at 5/10 y, males 21/30 %, females 10/17 %.

22. **Ozdal PC, et al. Posterior segment involvement in ocular Behçet's disease. Eur J Ophthalmol. 2002;12(5):424-31.**
   <https://pubmed.ncbi.nlm.nih.gov/12474927/>
   Used for: Context: posterior-segment (retinal vasculitis) involvement.

23. **Uke P, et al. Biologic therapy for Behçet's uveitis: a systematic review. Br J Ophthalmol. 2020;104(8):1045-1051.**
   <https://pubmed.ncbi.nlm.nih.gov/31676596/>
   Used for: Context: biologics in Behcet uveitis (systematic review).

24. **Jaffe GJ, et al. Adalimumab in Patients with Active Noninfectious Uveitis. N Engl J Med. 2016;375(10):932-43.**
   <https://pubmed.ncbi.nlm.nih.gov/27602665/>
   Used for: Context: adalimumab in non-infectious uveitis (VISUAL I).

## 5. Oral-ulcer trials (apremilast)

25. **Hatemi G, et al. Apremilast for Behçet's syndrome--a phase 2, placebo-controlled study. N Engl J Med. 2015;372(16):1510-8.**
   <https://pubmed.ncbi.nlm.nih.gov/25875256/>
   Used for: Fitted targets F1-F2: week-12 oral ulcers 0.5 (apremilast) vs 2.1 (placebo); entry >=2 ulcers.

26. **Hatemi G, et al. Trial of Apremilast for Oral Ulcers in Behçet's Syndrome. N Engl J Med. 2019;381(20):1918-1928.**
   <https://pubmed.ncbi.nlm.nih.gov/31722152/>
   Used for: Fitted targets F3-F7: RELIEF AUC 129.5 vs 222.1 (difference -92.6, 95 % CI -130.6 to -54.6); complete response 52.9 vs 22.3 % (full text).

## 6. Conventional therapy trials

27. **Yurdakul S, et al. A double-blind trial of colchicine in Behçet's syndrome. Arthritis Rheum. 2001;44(11):2686-92.**
   <https://pubmed.ncbi.nlm.nih.gov/11710724/>
   Used for: Held-out H8-H10: colchicine reduces genital ulcers and EN in women, not oral ulcers.

28. **Davatchi F, et al. Colchicine versus placebo in Behçet's disease: randomized, double-blind, controlled crossover trial. Mod Rheumatol. 2009;19(5):542-9.**
   <https://pubmed.ncbi.nlm.nih.gov/19597921/>
   Used for: Held-out H8/H10: colchicine improved IBDDAM, oral and genital aphthosis, EN.

29. **Yazici H, et al. A controlled trial of azathioprine in Behçet's syndrome. N Engl J Med. 1990;322(5):281-5.**
   <https://pubmed.ncbi.nlm.nih.gov/2404204/>
   Used for: Held-out H5, H6, H11, H12: azathioprine 2.5 mg/kg/d, hypopyon uveitis 1 vs 15, fewer oral and genital ulcers.

30. **Hamuryudan V, et al. Thalidomide in the treatment of the mucocutaneous lesions of the Behçet syndrome. A randomized, double-blind, placebo-controlled trial. Ann Intern Med. 1998;128(6):443-50.**
   <https://pubmed.ncbi.nlm.nih.gov/9499327/>
   Used for: Context (not modelled): thalidomide for mucocutaneous lesions.

31. **Hatemi G, et al. EULAR recommendations for the management of Behçet disease. Ann Rheum Dis. 2008;67(12):1656-62.**
   <https://pubmed.ncbi.nlm.nih.gov/18245110/>
   Used for: Context: 2008 EULAR recommendations.

32. **Hatemi G, et al. 2018 update of the EULAR recommendations for the management of Behçet's syndrome. Ann Rheum Dis. 2018;77(6):808-818.**
   <https://pubmed.ncbi.nlm.nih.gov/29625968/>
   Used for: Regimens: 2018 EULAR recommendations (colchicine, apremilast, azathioprine, anti-TNF, glucocorticoids).

33. **Leccese P, et al. Management of skin, mucosa and joint involvement of Behçet's syndrome: A systematic review for update of the EULAR recommendations for the management of Behçet's syndrome. Semin Arthritis Rheum. 2019;48(4):752-762.**
   <https://pubmed.ncbi.nlm.nih.gov/29954598/>
   Used for: Context: systematic review, skin/mucosa/joint therapy.

34. **Ozguler Y, et al. Management of major organ involvement of Behçet's syndrome: a systematic review for update of the EULAR recommendations. Rheumatology (Oxford). 2018;57(12):2200-2212.**
   <https://pubmed.ncbi.nlm.nih.gov/30107448/>
   Used for: Context: systematic review, major organ therapy.

## 7. Biologic therapy trials and falsifiers

35. **Ohno S, et al. Efficacy, safety, and pharmacokinetics of multiple administration of infliximab in Behçet's disease with refractory uveoretinitis. J Rheumatol. 2004;31(7):1362-8.**
   <https://pubmed.ncbi.nlm.nih.gov/15229958/>
   Used for: Held-out H2-H3: infliximab 5 vs 10 mg/kg, ocular attacks per 14 wk 3.96 -> 0.98 and 3.79 -> 0.16.

36. **Takeuchi M, et al. Evaluation of the long-term efficacy and safety of infliximab treatment for uveitis in Behçet's disease: a multicenter study. Ophthalmology. 2014;121(10):1877-84.**
   <https://pubmed.ncbi.nlm.nih.gov/24950593/>
   Used for: Fitted target F8: infliximab long-term, attacks 5.3 -> 1.0 per year.

37. **Sfikakis PP, et al. Effect of infliximab on sight-threatening panuveitis in Behçet's disease. Lancet. 2001;358(9278):295-6.**
   <https://pubmed.ncbi.nlm.nih.gov/11498218/>
   Used for: Fitted target F9: single infliximab infusion, complete suppression of panuveitis by day 7.

38. **Atienza-Mateo B, et al. Comparative Study of Infliximab Versus Adalimumab in Refractory Uveitis due to Behçet's Disease: National Multicenter Study of 177 Cases. Arthritis Rheumatol. 2019;71(12):2081-2089.**
   <https://pubmed.ncbi.nlm.nih.gov/31237427/>
   Used for: Held-out H4: adalimumab at least as effective as infliximab in refractory uveitis.

39. **Melikoglu M, et al. Short-term trial of etanercept in Behçet's disease: a double blind, placebo controlled study. J Rheumatol. 2005;32(1):98-105.**
   <https://pubmed.ncbi.nlm.nih.gov/15630733/>
   Used for: Held-out H13-H14: etanercept reduces oral ulcers and nodular/papulopustular lesions (anti-TNF class).

40. **Dick AD, et al. Secukinumab in the treatment of noninfectious uveitis: results of three randomized, controlled clinical trials. Ophthalmology. 2013;120(4):777-87.**
   <https://pubmed.ncbi.nlm.nih.gov/23290985/>
   Used for: Falsifier X1: secukinumab (SHIELD) did not reduce uveitis recurrence.

41. **Tugal-Tutkun I, et al. Use of Gevokizumab in Patients with Behçet's Disease Uveitis: An International, Randomized, Double-Masked, Placebo-Controlled Study and Open-Label Extension Study. Ocul Immunol Inflamm. 2018;26(7):1023-1033.**
   <https://pubmed.ncbi.nlm.nih.gov/29370572/>
   Used for: Falsifier X2: gevokizumab (EYEGUARD) did not reduce ocular exacerbations.

42. **Grayson PC, et al. Treatment of mucocutaneous manifestations in Behçet's disease with anakinra: a pilot open-label study. Arthritis Res Ther. 2017;19(1):69.**
   <https://pubmed.ncbi.nlm.nih.gov/28335798/>
   Used for: Held-out H15: anakinra gave partial control of oral and genital ulcers.

43. **Vitale A, et al. Inhibition of interleukin-1 by canakinumab as a successful mono-drug strategy for the treatment of refractory Behçet's disease: a case series. Dermatology. 2014;228(3):211-4.**
   <https://pubmed.ncbi.nlm.nih.gov/24642905/>
   Used for: Context: canakinumab case series in refractory disease.

44. **Bettiol A, et al. The right place of interleukin-1 inhibitors in the treatment of Behçet's syndrome: a systematic review. Rheumatol Int. 2019;39(6):971-990.**
   <https://pubmed.ncbi.nlm.nih.gov/30799530/>
   Used for: Context: IL-1 inhibitors in Behcet syndrome (systematic review).

45. **Kötter I, et al. Human recombinant interferon alfa-2a for the treatment of Behçet's disease with sight threatening posterior or panuveitis. Br J Ophthalmol. 2003;87(4):423-31.**
   <https://pubmed.ncbi.nlm.nih.gov/12642304/>
   Used for: Context (not modelled): interferon alfa-2a in ocular disease.

46. **Calamia KT, et al. Major vessel involvement in Behçet's disease: an update. Curr Opin Rheumatol. 2011;23(1):24-31.**
   <https://pubmed.ncbi.nlm.nih.gov/21124084/>
   Used for: Context (map): major vessel involvement.

## 8. Pharmacokinetics and drug mechanism

47. **Ferron GM, et al. Oral absorption characteristics and pharmacokinetics of colchicine in healthy volunteers after single and multiple doses. J Clin Pharmacol. 1996;36(10):874-83.**
   <https://pubmed.ncbi.nlm.nih.gov/8930773/>
   Used for: PK P1-P3: colchicine CL 8.5 L/h, Vss 419 L, t1/2 57.8 h, F 0.47, Cmax 6.5 ng/mL after 1 mg.

48. **Leung YY, et al. Colchicine--Update on mechanisms of action and therapeutic uses. Semin Arthritis Rheum. 2015;45(3):341-50.**
   <https://pubmed.ncbi.nlm.nih.gov/26228647/>
   Used for: Mechanism: colchicine inhibits neutrophil microtubules and NLRP3 (Icol on NEU and IL-1).

49. **Niel E, et al. Colchicine today. Joint Bone Spine. 2006;73(6):672-8.**
   <https://pubmed.ncbi.nlm.nih.gov/17067838/>
   Used for: Context: colchicine pharmacology review.

50. **Hoffmann M, et al. Disposition, metabolism and mass balance of [(14)C]apremilast following oral administration. Xenobiotica. 2011;41(12):1063-75.**
   <https://pubmed.ncbi.nlm.nih.gov/21859393/>
   Used for: PK P4-P6: apremilast 20 mg Cmax 333 ng/mL, AUC 1970 ng h/mL, tmax 1.5 h.

51. **Schafer PH, et al. Apremilast, a cAMP phosphodiesterase-4 inhibitor, demonstrates anti-inflammatory activity in vitro and in a model of psoriasis. Br J Pharmacol. 2010;159(4):842-55.**
   <https://pubmed.ncbi.nlm.nih.gov/20050849/>
   Used for: Parameter IC50_APR: TNF release IC50 110 nM (50.7 ng/mL).

52. **Frey BM, et al. Clinical pharmacokinetics of prednisone and prednisolone. Clin Pharmacokinet. 1990;19(2):126-46.**
   <https://pubmed.ncbi.nlm.nih.gov/2199128/>
   Used for: Parameters: prednisolone absorption, clearance and volume.

53. **Armstrong VW, et al. Analytic aspects of monitoring therapy with thiopurine medications. Ther Drug Monit. 2004;26(2):220-6.**
   <https://pubmed.ncbi.nlm.nih.gov/15228169/>
   Used for: Parameter scale: 6-TGN in pmol/8e8 RBC (therapeutic range ~230-450).

54. **den Broeder A, et al. A single dose, placebo controlled study of the fully human anti-tumor necrosis factor-alpha antibody adalimumab (D2E7) in patients with rheumatoid arthritis. J Rheumatol. 2002;29(11):2288-98.**
   <https://pubmed.ncbi.nlm.nih.gov/12415583/>
   Used for: PK P7-P8: adalimumab CL 0.012-0.017 L/h, Vss 4.7-5.5 L, t1/2 10-13.6 d.

55. **Fasanmade AA, et al. Population pharmacokinetic analysis of infliximab in patients with ulcerative colitis. Eur J Clin Pharmacol. 2009;65(12):1211-28.**
   <https://pubmed.ncbi.nlm.nih.gov/19756557/>
   Used for: PK P9: infliximab CL 0.407 L/d, V1 3.29 L, V2 4.13 L, Q 7.14 L/d.

56. **Bruin G, et al. Population Pharmacokinetic Modeling of Secukinumab in Patients With Moderate to Severe Psoriasis. J Clin Pharmacol. 2017;57(7):876-885.**
   <https://pubmed.ncbi.nlm.nih.gov/28273356/>
   Used for: PK P10: secukinumab CL 0.19 L/d, V1 3.61 L, V2 2.87 L, F 0.73, ka 0.18/d.

57. **Chakraborty A, et al. Pharmacokinetic and pharmacodynamic properties of canakinumab, a human anti-interleukin-1β monoclonal antibody. Clin Pharmacokinet. 2012;51(6):e1-18.**
   <https://pubmed.ncbi.nlm.nih.gov/22550964/>
   Used for: PK P11: canakinumab CL 0.174 L/d, Vss 6.0 L, t1/2 26 d, F 0.70; KD 1.07 nM (IC50_CAN).
