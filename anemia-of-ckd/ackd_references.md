# Anemia of Chronic Kidney Disease (ACKD) — References

Curated bibliography supporting the mechanistic map (`ackd_qsp_model.dot`), the
30-compartment mrgsolve model (`ackd_mrgsolve_model.R`) and the Shiny dashboard
in this directory. Organised by the section of the model each group of papers
supports. PubMed links are given directly where a specific PMID was confirmed,
and as a PubMed search query where only the citation (journal / volume / page)
was available — the convention used throughout this library.

---

## 1. Epidemiology, Definition & Natural History

1. Astor BC, Muntner P, Levin A, et al. Association of kidney function with anemia: the Third National Health and Nutrition Examination Survey (1988-1994). *Arch Intern Med*. 2002;162(12):1401-1408. [PMID 12076240](https://pubmed.ncbi.nlm.nih.gov/12076240/)
2. Stauffer ME, Fan T. Prevalence of anemia in chronic kidney disease in the United States. *PLoS One*. 2014;9(1):e84943. [PMID 24392162](https://pubmed.ncbi.nlm.nih.gov/24392162/)
3. Mercadal L, Metzger M, Casadevall N, et al. Timing and determinants of erythropoietin deficiency in chronic kidney disease. *Clin J Am Soc Nephrol*. 2012;7(1):35-42. [PMID 22096037](https://pubmed.ncbi.nlm.nih.gov/22096037/)
4. Babitt JL, Lin HY. Mechanisms of anemia in CKD. *J Am Soc Nephrol*. 2012;23(10):1631-1634. [PMID 22935483](https://pubmed.ncbi.nlm.nih.gov/22935483/)
5. Nangaku M, Eckardt KU. Pathogenesis of renal anemia. *Semin Nephrol*. 2006;26(4):261-268. [PMID 16949463](https://pubmed.ncbi.nlm.nih.gov/16949463/)
6. Fishbane S, Spinowitz B. Update on anemia in ESRD and earlier stages of CKD: core curriculum 2018. *Am J Kidney Dis*. 2018;71(3):423-435. [PMID 29336855](https://pubmed.ncbi.nlm.nih.gov/29336855/)
7. Hanna RM, Streja E, Kalantar-Zadeh K. Burden of anemia in chronic kidney disease: beyond erythropoietin. *Adv Ther*. 2021;38(1):52-75. [PMID 33123967](https://pubmed.ncbi.nlm.nih.gov/33123967/)

## 2. Guidelines & Target Setting

8. KDIGO Anemia Work Group. KDIGO clinical practice guideline for anemia in chronic kidney disease. *Kidney Int Suppl*. 2012;2(4):279-335 (the 10-11.5 g/dL band and the iron thresholds encoded in this model); superseded in part by the KDIGO 2026 guideline, executive summary [PMID 41485807](https://pubmed.ncbi.nlm.nih.gov/41485807/). 
9. Ku E, Del Vecchio L, Eckardt KU, et al. Novel anemia therapies in chronic kidney disease: conclusions from a Kidney Disease: Improving Global Outcomes (KDIGO) Controversies Conference. *Kidney Int*. 2023;104(4):655-680. [PMID 37236424](https://pubmed.ncbi.nlm.nih.gov/37236424/)
10. Drüeke TB, Parfrey PS. Summary of the KDIGO guideline on anemia and comment: reading between the (guide)line(s). *Kidney Int*. 2012;82(9):952-960. [PMID 22854645](https://pubmed.ncbi.nlm.nih.gov/22854645/)
11. Yap DYH, McMahon LP, Hao CM, et al. Recommendations by the Asian Pacific Society of Nephrology (APSN) on the appropriate use of HIF-PH inhibitors. *Nephrology (Carlton)*. 2021;26(2):105-118. [PMID 33222343](https://pubmed.ncbi.nlm.nih.gov/33222343/)

## 3. Oxygen Sensing: the PHD–VHL–HIF Axis (the HIF-PHI drug target)

12. Semenza GL, Wang GL. A nuclear factor induced by hypoxia via de novo protein synthesis binds to the human erythropoietin gene enhancer at a site required for transcriptional activation. *Mol Cell Biol*. 1992;12(12):5447-5454. [PMID 1448077](https://pubmed.ncbi.nlm.nih.gov/1448077/)
13. Jaakkola P, Mole DR, Tian YM, et al. Targeting of HIF-alpha to the von Hippel-Lindau ubiquitylation complex by O2-regulated prolyl hydroxylation. *Science*. 2001;292(5516):468-472. [PMID 11292861](https://pubmed.ncbi.nlm.nih.gov/11292861/)
14. Ivan M, Kondo K, Yang H, et al. HIFalpha targeted for VHL-mediated destruction by proline hydroxylation: implications for O2 sensing. *Science*. 2001;292(5516):464-468. [PMID 11292862](https://pubmed.ncbi.nlm.nih.gov/11292862/)
15. Epstein AC, Gleadle JM, McNeill LA, et al. C. elegans EGL-9 and mammalian homologs define a family of dioxygenases that regulate HIF by prolyl hydroxylation. *Cell*. 2001;107(1):43-54. [PMID 11595184](https://pubmed.ncbi.nlm.nih.gov/11595184/)
16. Kaelin WG Jr, Ratcliffe PJ. Oxygen sensing by metazoans: the central role of the HIF hydroxylase pathway. *Mol Cell*. 2008;30(4):393-402. [PMID 18498744](https://pubmed.ncbi.nlm.nih.gov/18498744/)
17. Lando D, Peet DJ, Gorman JJ, et al. FIH-1 is an asparaginyl hydroxylase enzyme that regulates the transcriptional activity of hypoxia-inducible factor. *Genes Dev*. 2002;16(12):1466-1471. [PMID 12080085](https://pubmed.ncbi.nlm.nih.gov/12080085/)
18. Haase VH. Regulation of erythropoiesis by hypoxia-inducible factors. *Blood Rev*. 2013;27(1):41-53. [PMID 23291219](https://pubmed.ncbi.nlm.nih.gov/23291219/)

## 4. Renal EPO-Producing (REP) Cells & the Blunted Hypoxic Drive

19. Rankin EB, Biju MP, Liu Q, et al. Hypoxia-inducible factor-2 (HIF-2) regulates hepatic erythropoietin in vivo. *J Clin Invest*. 2007;117(4):1068-1077. [PMID 17404621](https://pubmed.ncbi.nlm.nih.gov/17404621/)
20. Souma T, Nezu M, Nakano D, et al. Erythropoietin synthesis in renal myofibroblasts is restored by activation of hypoxia signaling. *J Am Soc Nephrol*. 2016;27(2):428-438. [PMID 26054543](https://pubmed.ncbi.nlm.nih.gov/26054543/)
21. Souma T, Suzuki N, Yamamoto M. Renal erythropoietin-producing cells in health and disease. *Front Physiol*. 2015;6:167. [PMID 26089800](https://pubmed.ncbi.nlm.nih.gov/26089800/)
22. Asada N, Takase M, Nakamura J, et al. Dysfunction of fibroblasts of extrarenal origin underlies renal fibrosis and renal anemia in mice. *J Clin Invest*. 2011;121(10):3981-3990. [PMID 21911936](https://pubmed.ncbi.nlm.nih.gov/21911936/)
23. Koury MJ, Haase VH. Anaemia in kidney disease: harnessing hypoxia responses for therapy. *Nat Rev Nephrol*. 2015;11(7):394-410. [PMID 26055355](https://pubmed.ncbi.nlm.nih.gov/26055355/)
24. Bernhardt WM, Wiesener MS, Scigalla P, et al. Inhibition of prolyl hydroxylases increases erythropoietin production in ESRD. *J Am Soc Nephrol*. 2010;21(12):2151-2156. [PMID 21115615](https://pubmed.ncbi.nlm.nih.gov/21115615/)

## 5. EPO Receptor Signalling & Erythropoiesis

25. Wu H, Liu X, Jaenisch R, Lodish HF. Generation of committed erythroid BFU-E and CFU-E progenitors does not require erythropoietin or the erythropoietin receptor. *Cell*. 1995;83(1):59-67. [PMID 7553874](https://pubmed.ncbi.nlm.nih.gov/7553874/)
26. Socolovsky M, Nam H, Fleming MD, et al. Ineffective erythropoiesis in Stat5a(-/-)5b(-/-) mice due to decreased survival of early erythroblasts. *Blood*. 2001;98(12):3261-3273. [PMID 11719363](https://pubmed.ncbi.nlm.nih.gov/11719363/)
27. Koulnis M, Porpiglia E, Porpiglia PA, et al. Contrasting dynamic responses in vivo of the Bcl-xL and Bim erythropoietic survival pathways. *Blood*. 2012;119(5):1228-1239. [PMID 22086418](https://pubmed.ncbi.nlm.nih.gov/22086418/)
28. Hattangadi SM, Wong P, Zhang L, et al. From stem cell to red cell: regulation of erythropoiesis at multiple levels by multiple proteins, RNAs, and chromatin modifications. *Blood*. 2011;118(24):6258-6268. [PMID 21998215](https://pubmed.ncbi.nlm.nih.gov/21998215/)

## 6. Red Cell Lifespan, Eryptosis & Blood Loss in CKD

29. Ly J, Marticorena R, Donnelly S. Red blood cell survival in chronic renal failure. *Am J Kidney Dis*. 2004;44(4):715-719. [PMID 15384023](https://pubmed.ncbi.nlm.nih.gov/15384023/)
30. Vos FE, Schollum JB, Coulter CV, et al. Red blood cell survival in long-term dialysis patients. *Am J Kidney Dis*. 2011;58(4):591-598. [PMID 21715072](https://pubmed.ncbi.nlm.nih.gov/21715072/)
31. Lang F, Lang E, Föller M. Physiology and pathophysiology of eryptosis. *Transfus Med Hemother*. 2012;39(5):308-314. [PMID 23801921](https://pubmed.ncbi.nlm.nih.gov/23801921/)
32. Ahmed MS, Langer H, Abed M, et al. The uremic toxin acrolein promotes suicidal erythrocyte death. *Kidney Blood Press Res*. 2013;37(2-3):158-167. [PMID 23712027](https://pubmed.ncbi.nlm.nih.gov/23712027/)
33. Vanholder R, De Smet R, Glorieux G, et al. Review on uremic toxins: classification, concentration, and interindividual variability. *Kidney Int*. 2003;63(5):1934-1943. [PMID 12675874](https://pubmed.ncbi.nlm.nih.gov/12675874/)

## 7. Hepcidin, Ferroportin & Systemic Iron Regulation

34. Nemeth E, Tuttle MS, Powelson J, et al. Hepcidin regulates cellular iron efflux by binding to ferroportin and inducing its internalization. *Science*. 2004;306(5704):2090-2093. [PMID 15514116](https://pubmed.ncbi.nlm.nih.gov/15514116/)
35. Nemeth E, Rivera S, Gabayan V, et al. IL-6 mediates hypoferremia of inflammation by inducing the synthesis of the iron regulatory hormone hepcidin. *J Clin Invest*. 2004;113(9):1271-1276. [PMID 15124018](https://pubmed.ncbi.nlm.nih.gov/15124018/)
36. Ganz T, Nemeth E. Iron homeostasis in host defence and inflammation. *Nat Rev Immunol*. 2015;15(8):500-510. [PMID 26160612](https://pubmed.ncbi.nlm.nih.gov/26160612/)
37. Babitt JL, Lin HY. Molecular mechanisms of hepcidin regulation: implications for the anemia of CKD. *Am J Kidney Dis*. 2010;55(4):726-741. [PMID 20189278](https://pubmed.ncbi.nlm.nih.gov/20189278/)
38. Wang RH, Li C, Xu X, et al. A role of SMAD4 in iron metabolism through the positive regulation of hepcidin expression. *Cell Metab*. 2005;2(6):399-409. [PMID 16330325](https://pubmed.ncbi.nlm.nih.gov/16330325/)
39. Silvestri L, Pagani A, Nai A, et al. The serine protease matriptase-2 (TMPRSS6) inhibits hepcidin activation by cleaving membrane hemojuvelin. *Cell Metab*. 2008;8(6):502-511. [PMID 18976966](https://pubmed.ncbi.nlm.nih.gov/18976966/)
40. Zaritsky J, Young B, Wang HJ, et al. Hepcidin — a potential novel biomarker for iron status in chronic kidney disease. *Clin J Am Soc Nephrol*. 2009;4(6):1051-1056. [PMID 19406957](https://pubmed.ncbi.nlm.nih.gov/19406957/)
41. Ashby DR, Gale DP, Busbridge M, et al. Plasma hepcidin levels are elevated but responsive to erythropoietin therapy in renal disease. *Kidney Int*. 2009;75(9):976-981. [PMID 19212416](https://pubmed.ncbi.nlm.nih.gov/19212416/)
42. Kautz L, Jung G, Valore EV, et al. Identification of erythroferrone as an erythroid regulator of iron metabolism. *Nat Genet*. 2014;46(7):678-684. [PMID 24880340](https://pubmed.ncbi.nlm.nih.gov/24880340/)
43. Arezes J, Foy N, McHugh K, et al. Erythroferrone inhibits the induction of hepcidin by BMP6. *Blood*. 2018;132(14):1473-1477. [PMID 30097509](https://pubmed.ncbi.nlm.nih.gov/30097509/)
44. Sheetz M, Barrington P, Callies S, et al. Targeting the hepcidin-ferroportin pathway in anaemia of chronic kidney disease. *Br J Clin Pharmacol*. 2019;85(5):935-948. [PMID 30677788](https://pubmed.ncbi.nlm.nih.gov/30677788/)

## 8. Functional Iron Deficiency & Iron Therapy

45. Macdougall IC, White C, Anker SD, et al. Intravenous iron in patients undergoing maintenance hemodialysis (PIVOTAL). *N Engl J Med*. 2019;380(5):447-458. [PMID 30365356](https://pubmed.ncbi.nlm.nih.gov/30365356/)
46. Macdougall IC, Bock AH, Carrera F, et al. FIND-CKD: a randomized trial of intravenous ferric carboxymaltose versus oral iron in patients with chronic kidney disease and iron deficiency anaemia. *Nephrol Dial Transplant*. 2014;29(11):2075-2084. [PMID 24891437](https://pubmed.ncbi.nlm.nih.gov/24891437/)
47. Block GA, Block MS, Smits G, et al. A pilot randomized trial of ferric citrate coordination complex for the treatment of advanced CKD. *J Am Soc Nephrol*. 2019;30(8):1495-1504. [PMID 31278194](https://pubmed.ncbi.nlm.nih.gov/31278194/)
48. Fishbane SN, Singh AK, Cournoyer SH, et al. Ferric pyrophosphate citrate (Triferic) administration via dialysate maintains hemoglobin and iron balance in chronic hemodialysis patients. *Nephrol Dial Transplant*. 2015;30(12):2019-2026. [PMID 26175145](https://pubmed.ncbi.nlm.nih.gov/26175145/)
49. Rozen-Zvi B, Gafter-Gvili A, Paul M, et al. Intravenous versus oral iron supplementation for the treatment of anemia in CKD: systematic review and meta-analysis. *Am J Kidney Dis*. 2008;52(5):897-906. [PMID 18845368](https://pubmed.ncbi.nlm.nih.gov/18845368/)
50. Moretti D, Goede JS, Zeder C, et al. Oral iron supplements increase hepcidin and decrease iron absorption from daily or twice-daily doses in iron-depleted young women. *Blood*. 2015;126(17):1981-1989. [PMID 26289639](https://pubmed.ncbi.nlm.nih.gov/26289639/)
51. Wolf M, Rubin J, Achebe M, et al. Effects of iron isomaltoside vs ferric carboxymaltose on hypophosphatemia in iron-deficiency anemia (PHOSPHARE-IDA). *JAMA*. 2020;323(5):432-443. [PMID 32016310](https://pubmed.ncbi.nlm.nih.gov/32016310/)
52. Schaefer B, Tobiasch M, Viveiros A, et al. Hypophosphataemia after treatment of iron deficiency with intravenous ferric carboxymaltose or iron isomaltoside — a systematic review and meta-analysis. *Br J Clin Pharmacol*. 2021;87(5):2256-2273. [PMID 33188534](https://pubmed.ncbi.nlm.nih.gov/33188534/)
53. David V, Martin A, Isakova T, et al. Inflammation and functional iron deficiency regulate fibroblast growth factor 23 production. *Kidney Int*. 2016;89(1):135-146. [PMID 26535997](https://pubmed.ncbi.nlm.nih.gov/26535997/)

## 9. ESA Pharmacology, PK/PD Models & Landmark Trials

54. Eschbach JW, Egrie JC, Downing MR, et al. Correction of the anemia of end-stage renal disease with recombinant human erythropoietin. *N Engl J Med*. 1987;316(2):73-78. [PMID 3537801](https://pubmed.ncbi.nlm.nih.gov/3537801/)
55. Besarab A, Bolton WK, Browne JK, et al. The effects of normal as compared with low hematocrit values in patients with cardiac disease who are receiving hemodialysis and epoetin (Normal Hematocrit Trial). *N Engl J Med*. 1998;339(9):584-590. [PMID 9718377](https://pubmed.ncbi.nlm.nih.gov/9718377/)
56. Singh AK, Szczech L, Tang KL, et al. Correction of anemia with epoetin alfa in chronic kidney disease (CHOIR). *N Engl J Med*. 2006;355(20):2085-2098. [PMID 17108343](https://pubmed.ncbi.nlm.nih.gov/17108343/)
57. Drüeke TB, Locatelli F, Clyne N, et al. Normalization of hemoglobin level in patients with chronic kidney disease and anemia (CREATE). *N Engl J Med*. 2006;355(20):2071-2084. [PMID 17108342](https://pubmed.ncbi.nlm.nih.gov/17108342/)
58. Pfeffer MA, Burdmann EA, Chen CY, et al. A trial of darbepoetin alfa in type 2 diabetes and chronic kidney disease (TREAT). *N Engl J Med*. 2009;361(21):2019-2032. [PMID 19880844](https://pubmed.ncbi.nlm.nih.gov/19880844/)
59. Szczech LA, Barnhart HX, Inrig JK, et al. Secondary analysis of the CHOIR trial epoetin-alpha dose and achieved hemoglobin outcomes. *Kidney Int*. 2008;74(6):791-798. [PMID 18596733](https://pubmed.ncbi.nlm.nih.gov/18596733/)
60. Solomon SD, Uno H, Lewis EF, et al. Erythropoietic response and outcomes in kidney disease and type 2 diabetes. *N Engl J Med*. 2010;363(12):1146-1155. [PMID 20843249](https://pubmed.ncbi.nlm.nih.gov/20843249/)
61. Uehlinger DE, Gotch FA, Sheiner LB. A pharmacodynamic model of erythropoietin therapy for uremic anemia. *Clin Pharmacol Ther*. 1992;51(1):76-89. [PMID 1732079](https://pubmed.ncbi.nlm.nih.gov/1732079/)
62. Ramakrishnan R, Cheung WK, Wacholtz MC, et al. Pharmacokinetic and pharmacodynamic modeling of recombinant human erythropoietin after single and multiple doses in healthy volunteers. *J Clin Pharmacol*. 2004;44(9):991-1002. [PMID 15317827](https://pubmed.ncbi.nlm.nih.gov/15317827/)
63. Krzyzanski W, Perez-Ruixo JJ. An assessment of recombinant human erythropoietin effect on reticulocyte production rate and lifespan distribution in healthy subjects. *Pharm Res*. 2007;24(4):758-772. [PMID 17318417](https://pubmed.ncbi.nlm.nih.gov/17318417/)
64. Woo S, Krzyzanski W, Jusko WJ. Target-mediated pharmacokinetic and pharmacodynamic model of recombinant human erythropoietin (rHuEPO). *J Pharmacokinet Pharmacodyn*. 2007;34(6):849-868. [PMID 17943422](https://pubmed.ncbi.nlm.nih.gov/17943422/)
65. Perez-Ruixo JJ, Kimko HC, Chow AT, et al. Population cell life span models for effects of drugs following indirect mechanisms of action. *J Pharmacokinet Pharmacodyn*. 2005;32(5-6):767-793. [PMID 16328102](https://pubmed.ncbi.nlm.nih.gov/16328102/)
66. Macdougall IC, Gray SJ, Elston O, et al. Pharmacokinetics of novel erythropoiesis stimulating protein compared with epoetin alfa in dialysis patients. *J Am Soc Nephrol*. 1999;10(11):2392-2395. [PMID 10541299](https://pubmed.ncbi.nlm.nih.gov/10541299/)
67. Fuertinger DH, Kappel F, Thijssen S, et al. A model of erythropoiesis in adults with sufficient iron availability. *J Math Biol*. 2013;66(6):1209-1240. [PMID 22526838](https://pubmed.ncbi.nlm.nih.gov/22526838/)
68. Fishbane S, Berns JS. Hemoglobin cycling in hemodialysis patients treated with recombinant human erythropoietin. *Kidney Int*. 2005;68(3):1337-1343. [PMID 16105069](https://pubmed.ncbi.nlm.nih.gov/16105069/)

## 10. ESA Hyporesponsiveness & Inflammation

69. Macdougall IC, Cooper AC. Erythropoietin resistance: the role of inflammation and pro-inflammatory cytokines. *Nephrol Dial Transplant*. 2002;17 Suppl 11:39-43. [PMID 12386257](https://pubmed.ncbi.nlm.nih.gov/12386257/)
70. Bamgbola OF. Pattern of resistance to erythropoietin-stimulating agents in chronic kidney disease. *Kidney Int*. 2011;80(5):464-474. [PMID 21697809](https://pubmed.ncbi.nlm.nih.gov/21697809/)
71. Johnson DW, Pollock CA, Macdougall IC. Erythropoiesis-stimulating agent hyporesponsiveness. *Nephrology (Carlton)*. 2007;12(4):321-330. [PMID 17635745](https://pubmed.ncbi.nlm.nih.gov/17635745/)
72. Allen DA, Breen C, Yaqoob MM, Macdougall IC. Inhibition of CFU-E colony formation in uremic patients with inflammatory disease: role of IFN-gamma and TNF-alpha. *J Investig Med*. 1999;47(5):204-211. [PMID 10361379](https://pubmed.ncbi.nlm.nih.gov/10361379/)
73. Kalantar-Zadeh K, Lee GH, Miller JE, et al. Predictors of hyporesponsiveness to erythropoiesis-stimulating agents in hemodialysis patients. *Am J Kidney Dis*. 2009;53(5):823-834. [PMID 19339087](https://pubmed.ncbi.nlm.nih.gov/19339087/)
74. Rossert J, Casadevall N, Eckardt KU. Anti-erythropoietin antibodies and pure red cell aplasia. *J Am Soc Nephrol*. 2004;15(2):398-406. [PMID 14747386](https://pubmed.ncbi.nlm.nih.gov/14747386/)

## 11. HIF-PHI Pharmacology & Phase 3 Programme

75. Chen N, Hao C, Liu BC, et al. Roxadustat treatment for anemia in patients undergoing long-term dialysis. *N Engl J Med*. 2019;381(11):1011-1022. [PMID 31340116](https://pubmed.ncbi.nlm.nih.gov/31340116/)
76. Chen N, Hao C, Peng X, et al. Roxadustat for anemia in patients with kidney disease not receiving dialysis. *N Engl J Med*. 2019;381(11):1001-1010. [PMID 31340089](https://pubmed.ncbi.nlm.nih.gov/31340089/)
77. Singh AK, Carroll K, McMurray JJV, et al. Daprodustat for the treatment of anemia in patients not undergoing dialysis (ASCEND-ND). *N Engl J Med*. 2021;385(25):2313-2324. [PMID 34739196](https://pubmed.ncbi.nlm.nih.gov/34739196/)
78. Singh AK, Carroll K, Perkovic V, et al. Daprodustat for the treatment of anemia in patients undergoing dialysis (ASCEND-D). *N Engl J Med*. 2021;385(25):2325-2335. [PMID 34739194](https://pubmed.ncbi.nlm.nih.gov/34739194/)
79. Chertow GM, Pergola PE, Farag YMK, et al. Vadadustat in patients with anemia and non-dialysis-dependent CKD (PRO2TECT). *N Engl J Med*. 2021;384(17):1589-1600. [PMID 33913637](https://pubmed.ncbi.nlm.nih.gov/33913637/)
80. Eckardt KU, Agarwal R, Aswad A, et al. Safety and efficacy of vadadustat for anemia in patients undergoing dialysis (INNO2VATE). *N Engl J Med*. 2021;384(17):1601-1612. [PMID 33913638](https://pubmed.ncbi.nlm.nih.gov/33913638/)
81. Provenzano R, Shutov E, Eremeeva L, et al. Roxadustat for anemia in patients with end-stage renal disease incident to dialysis. *Nephrol Dial Transplant*. 2021;36(9):1717-1730. [PMID 33629100](https://pubmed.ncbi.nlm.nih.gov/33629100/)
82. Barratt J, Andric B, Tataradze A, et al. Roxadustat for the treatment of anaemia in chronic kidney disease patients not on dialysis (DOLOMITES). *Nephrol Dial Transplant*. 2021;36(9):1616-1628. [PMID 34077510](https://pubmed.ncbi.nlm.nih.gov/34077510/)
83. Akizawa T, Nangaku M, Yamaguchi T, et al. A phase 3 study of enarodustat in anemic patients with CKD not requiring dialysis. *Kidney Int Rep*. 2021;6(7):1840-1849. [PMID 34307978](https://pubmed.ncbi.nlm.nih.gov/34307978/)
84. Haase VH. Hypoxia-inducible factor-prolyl hydroxylase inhibitors in the treatment of anemia of chronic kidney disease. *Kidney Int Suppl*. 2021;11(1):8-25. [PMID 33777492](https://pubmed.ncbi.nlm.nih.gov/33777492/)
85. Sanghani NS, Haase VH. Hypoxia-inducible factor activators in renal anemia: current clinical experience. *Adv Chronic Kidney Dis*. 2019;26(4):253-266. [PMID 31477256](https://pubmed.ncbi.nlm.nih.gov/31477256/)
86. Gupta N, Wish JB. Hypoxia-inducible factor prolyl hydroxylase inhibitors: a potential new treatment for anemia in patients with CKD. *Am J Kidney Dis*. 2017;69(6):815-826. [PMID 28242135](https://pubmed.ncbi.nlm.nih.gov/28242135/)
87. Chen H, Cheng Q, Wang J, et al. Long-term efficacy and safety of hypoxia-inducible factor prolyl hydroxylase inhibitors in anaemia of chronic kidney disease: a meta-analysis including 13,146 patients. *J Clin Pharm Ther*. 2021;46(4):999-1009. [PMID 33615523](https://pubmed.ncbi.nlm.nih.gov/33615523/)
88. Zheng Q, Yang H, Sun L, et al. Efficacy and safety of HIF prolyl-hydroxylase inhibitor vs epoetin and darbepoetin for anemia in chronic kidney disease patients not undergoing dialysis: a network meta-analysis. *Pharmacol Res*. 2020;159:105020. [PMID 32561478](https://pubmed.ncbi.nlm.nih.gov/32561478/)

## 12. HIF-PHI Off-Target & Metabolic Effects (LDL-C, VEGF, Safety Signals)

89. Provenzano R, Besarab A, Wright S, et al. Roxadustat (FG-4592) versus epoetin alfa for anemia in patients receiving maintenance hemodialysis: a phase 2, randomized, 6- to 19-week, open-label, active-comparator, dose-ranging, safety and exploratory efficacy study. *Am J Kidney Dis*. 2016;67(6):912-924. [PMID 26846333](https://pubmed.ncbi.nlm.nih.gov/26846333/)
90. Besarab A, Provenzano R, Hertel J, et al. Randomized placebo-controlled dose-ranging and pharmacodynamics study of roxadustat (FG-4592) to treat anemia in nondialysis-dependent CKD patients. *Nephrol Dial Transplant*. 2015;30(10):1665-1673. [PMID 26238121](https://pubmed.ncbi.nlm.nih.gov/26238121/)
91. Wang B, Yin Q, Han YC, et al. Effect of hypoxia-inducible factor-prolyl hydroxylase inhibitors on anemia in patients with CKD: a meta-analysis of randomized controlled trials including 2804 patients. *Ren Fail*. 2020;42(1):912-925. [PMID 32869703](https://pubmed.ncbi.nlm.nih.gov/32869703/)
92. Del Vecchio L, Locatelli F. Hypoxia response and acute lung and kidney injury: possible implications for therapy of COVID-19. *Clin Kidney J*. 2020;13(4):494-499. [PMID 32905208](https://pubmed.ncbi.nlm.nih.gov/32905208/)
93. Kaplan JM, Sharma N, Dikdan S. Hypoxia-inducible factor and its role in the management of anemia in chronic kidney disease. *Int J Mol Sci*. 2018;19(2):389. [PMID 29382128](https://pubmed.ncbi.nlm.nih.gov/29382128/)

## 13. Cardiorenal Consequences, Quality of Life & Transfusion

94. Foley RN, Parfrey PS, Harnett JD, et al. The impact of anemia on cardiomyopathy, morbidity, and mortality in end-stage renal disease. *Am J Kidney Dis*. 1996;28(1):53-61. [PMID 8712222](https://pubmed.ncbi.nlm.nih.gov/8712222/)
95. Levin A, Thompson CR, Ethier J, et al. Left ventricular mass index increase in early renal disease: impact of decline in hemoglobin. *Am J Kidney Dis*. 1999;34(1):125-134. [PMID 10401026](https://pubmed.ncbi.nlm.nih.gov/10401026/)
96. Finkelstein FO, Story K, Firanek C, et al. Health-related quality of life and hemoglobin levels in chronic kidney disease patients. *Clin J Am Soc Nephrol*. 2009;4(1):33-38. [PMID 18987300](https://pubmed.ncbi.nlm.nih.gov/18987300/)
97. Silverberg DS, Wexler D, Iaina A, Schwartz D. The interaction between heart failure and other heart diseases, renal failure, and anemia. *Semin Nephrol*. 2006;26(4):296-306. [PMID 16949468](https://pubmed.ncbi.nlm.nih.gov/16949468/)
98. Lawler EV, Bradbury BD, Fonda JR, et al. Transfusion burden among patients with chronic kidney disease and anemia. *Clin J Am Soc Nephrol*. 2010;5(4):667-672. [PMID 20299366](https://pubmed.ncbi.nlm.nih.gov/20299366/)

## 15. Sources added for the 2026-12-11 validation (quantitative calibration)

107. Cheung W, Minton N, Gunawardena K. Pharmacokinetics and pharmacodynamics of epoetin alfa once weekly and three times weekly. *Eur J Clin Pharmacol*. 2001;57(5):411-418. [PMID 11599659](https://pubmed.ncbi.nlm.nih.gov/11599659/) — the Cmax and AUC ratios used to fit the saturable ESA clearance (`VM_ESA`, `KM_ESA`).
108. Artunc F, Risler T. Serum erythropoietin concentrations and responses to anaemia in patients with or without chronic kidney disease. *Nephrol Dial Transplant*. 2007;22(10):2900-2908. [PMID 17556407](https://pubmed.ncbi.nlm.nih.gov/17556407/) — the "inappropriately normal" EPO check (NH1).
109. Kassianides X, Bhandari S. The differential effect of modern intravenous iron on fibroblast growth factor 23 and phosphate in non-dialysis dependent CKD (ExplorIRON-CKD). *BMC Nephrol*. 2024;25(1):54. [PMID 38347520](https://pubmed.ncbi.nlm.nih.gov/38347520/) — FCM vs ferric derisomaltose FGF23 split (FE8, FE9).
110. Macdougall IC, Bock AH, Carrera F, et al. FIND-CKD: a randomized trial of intravenous ferric carboxymaltose versus oral iron in patients with chronic kidney disease and iron deficiency anaemia. *Nephrol Dial Transplant*. 2014;29(11):2075-2084. [PMID 24891437](https://pubmed.ncbi.nlm.nih.gov/24891437/) — the oral-iron futility check (FE1).


## 14. Secondary Hyperparathyroidism, Nutrition & Other Contributors

99. Rao DS, Shih MS, Mohini R. Effect of serum parathyroid hormone and bone marrow fibrosis on the response to erythropoietin in uremia. *N Engl J Med*. 1993;328(3):171-175. [PMID 8417383](https://pubmed.ncbi.nlm.nih.gov/8417383/)
100. Drüeke TB, Eckardt KU. Role of secondary hyperparathyroidism in erythropoietin resistance of chronic renal failure patients. *Nephrol Dial Transplant*. 2002;17 Suppl 5:28-31. [PMID 12091604](https://pubmed.ncbi.nlm.nih.gov/12091604/)
101. Kalantar-Zadeh K, Ikizler TA, Block G, et al. Malnutrition-inflammation complex syndrome in dialysis patients: causes and consequences. *Am J Kidney Dis*. 2003;42(5):864-881. [PMID 14582032](https://pubmed.ncbi.nlm.nih.gov/14582032/)

## 15. QSP / Systems-Pharmacology Modelling of Erythropoiesis and Iron

102. Fuertinger DH, Topping A, Kappel F, et al. The virtual anemia trial: an assessment of model-based in silico clinical trials of anemia treatment algorithms. *CPT Pharmacometrics Syst Pharmacol*. 2018;7(4):219-227. [PMID 29368434](https://pubmed.ncbi.nlm.nih.gov/29368434/)
103. Sarkar CA, Lauffenburger DA. Cell-level pharmacokinetic model of granulocyte colony-stimulating factor: implications for ligand lifetime and potency in vivo. *Mol Pharmacol*. 2003;63(1):147-158. [PMID 12488547](https://pubmed.ncbi.nlm.nih.gov/12488547/)
104. Parmar JH, Mendes P. A computational model to understand mouse iron physiology and disease. *PLoS Comput Biol*. 2019;15(1):e1006680. [PMID 30608934](https://pubmed.ncbi.nlm.nih.gov/30608934/)
105. Groenendaal-van de Meent D, Kerbusch V, Kaspera R, et al. Effect of kidney function and dialysis on the pharmacokinetics and pharmacodynamics of roxadustat. *Eur J Drug Metab Pharmacokinet*. 2021;46(1):141-153. [PMID 33165773](https://pubmed.ncbi.nlm.nih.gov/33165773/)
106. Ait-Oudhia S, Scherrmann JM, Krzyzanski W. Simultaneous pharmacokinetics/pharmacodynamics modeling of recombinant human erythropoietin upon multiple intravenous dosing in rats. *J Pharmacol Exp Ther*. 2010;334(3):897-910. [PMID 20501635](https://pubmed.ncbi.nlm.nih.gov/20501635/)

---

## How these references map onto the model

| Model element | Supported by |
|---|---|
| `REP` pool, `HREP`, `FIB`, `BLUNT` (blunted hypoxic drive) | 19-24, 3, 5 |
| `HIF` / `phd_act` PHD–VHL axis, HIF-PHI mechanism | 12-18, 84-86 |
| `KIN_EPO_REN`, `KIN_EPO_HEP`, `GAM_HIF` | 19, 21, 23, 24 |
| `PROG` → `EB1` → `EB2` → `RET` → `RBC` transit chain | 25-28, 61-65, 67 |
| `LS0`, `LS_URE` (RBC lifespan, eryptosis) | 29-33 |
| `HEPC` ODE: BMP-SMAD store drive, IL-6-STAT3, renal clearance | 34-41 |
| `ERFE` and `KERFE` (hepcidin suppression by erythropoiesis) | 42, 43 |
| `FPN_FLOOR`, `MOB_FLOOR`, `rec_trp` (functional iron deficiency) | 34, 36, 37, 40 |
| `absfr` hepcidin-gated oral absorption ceiling | 50, 49, 46 |
| IV iron pool, `FIV_DIRECT`, `KPROC_IV` | 45-48 |
| `FGF23` / `PHOS` (post-FCM hypophosphatemia) | 51-53 |
| `KIL6_EPOR` (EPOR signal attenuation = hyporesponsiveness) | 69-73 |
| ESA PK switches (epoetin / darbepoetin / MPG-epoetin) | 54, 62, 66 |
| `KPHI_LDL` (HIF-PHI LDL-C lowering) | 89-91, 84 |
| Thrombotic hazard terms, `Hb_overshoot_13` | 55-60, 87, 88 |
| `LVMI`, `FACIT_fatigue` endpoints | 94-97 |
| `PTH_SEV`, `NUTR` marrow factors | 99-101 |
| KDIGO target band, titration logic, iron thresholds | 8-11 |

**Disclaimer.** This is an educational / research QSP model. Parameter values are
plausible literature-anchored approximations, not a validated fit to any
individual dataset, and the references above support the *structure* of each
mechanism rather than certifying the numerical value attached to it.
