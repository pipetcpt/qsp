# Crohn's Disease QSP Model — Verified References

> Literature behind the mechanistic map, the v2 mrgsolve model (`cd_mrgsolve_model.R`) and its
> calibration (`cd_validation_check.R`).

**Every PubMed ID below was re-fetched from NCBI E-utilities on 2026-12-16; the title, authors, journal and year printed here are taken from that record. 78 references, all verified.**

The previous file listed 62 references; 25 PMIDs pointed at unrelated papers (for example a rectal-cancer surgery trial for the European IBD-burden paper, a tardive-dyskinesia study for the Harvey-Bradshaw index, a left-main stent trial for the mrgsolve tutorial) and one had no PMID. Those were corrected or removed, and the trial and PK sources used for calibration were added.

---

## 1. Epidemiology, natural history and overviews

1. **Worldwide incidence and prevalence of inflammatory bowel disease in the 21st century: a systematic review of population-based studies**  
   Ng SC, Shi HY, Hamidi N, et al. *Lancet. 2017;390(10114):2769-2778.*  
   https://pubmed.ncbi.nlm.nih.gov/29050646/  
   Global incidence/prevalence; context for the disease burden.

2. **The burden of inflammatory bowel disease in Europe**  
   Burisch J, Jess T, Martinato M, et al. *J Crohns Colitis. 2013;7(4):322-37.*  
   https://pubmed.ncbi.nlm.nih.gov/23395397/  
   European burden of IBD.

3. **Clinical epidemiology of inflammatory bowel disease: Incidence, prevalence, and environmental influences**  
   Loftus EV Jr *Gastroenterology. 2004;126(6):1504-17.*  
   https://pubmed.ncbi.nlm.nih.gov/15168363/  
   Classic epidemiology review.

4. **The four epidemiological stages in the global evolution of inflammatory bowel disease**  
   Kaplan GG, Windsor JW *Nat Rev Gastroenterol Hepatol. 2021;18(1):56-66.*  
   https://pubmed.ncbi.nlm.nih.gov/33033392/  
   Four epidemiological stages of IBD.

5. **The natural history of adult Crohn's disease in population-based cohorts**  
   Peyrin-Biroulet L, Loftus EV Jr, Colombel JF, et al. *Am J Gastroenterol. 2010;105(2):289-97.*  
   https://pubmed.ncbi.nlm.nih.gov/19861953/  
   Population-based natural history: chronic relapsing course without spontaneous cure in most patients, the behaviour the model's unique fixed point encodes.

6. **Crohn's disease**  
   Torres J, Mehandru S, Colombel JF, et al. *Lancet. 2017;389(10080):1741-1755.*  
   https://pubmed.ncbi.nlm.nih.gov/27914655/  
   Lancet seminar: clinical features, CDAI/SES-CD endpoints and therapeutic ladder.

## 2. Pathogenesis: barrier, microbiota and genetics

7. **Unravelling the pathogenesis of inflammatory bowel disease**  
   Xavier RJ, Podolsky DK *Nature. 2007;448(7152):427-34.*  
   https://pubmed.ncbi.nlm.nih.gov/17653185/  
   Barrier-microbe-immune triad that the BAC -> APC loop represents.

8. **Mechanisms of disease: pathogenesis of Crohn's disease and ulcerative colitis**  
   Sartor RB *Nat Clin Pract Gastroenterol Hepatol. 2006;3(7):390-407.*  
   https://pubmed.ncbi.nlm.nih.gov/16819502/  
   Pathogenesis review: bacterial antigen drive of mucosal immunity.

9. **Inflammatory bowel disease: cause and immunobiology**  
   Baumgart DC, Carding SR *Lancet. 2007;369(9573):1627-40.*  
   https://pubmed.ncbi.nlm.nih.gov/17499605/  
   Cause and immunobiology of IBD.

10. **Immunity, inflammation, and allergy in the gut**  
   Macdonald TT, Monteleone G *Science. 2005;307(5717):1920-5.*  
   https://pubmed.ncbi.nlm.nih.gov/15790845/  
   Gut immunity and inflammation.

11. **Inflammatory bowel disease**  
   Kaser A, Zeissig S, Blumberg RS *Annu Rev Immunol. 2010;28:573-621.*  
   https://pubmed.ncbi.nlm.nih.gov/20192811/  
   Annual Review: epithelium, innate and adaptive arms.

12. **Association of NOD2 leucine-rich repeat variants with susceptibility to Crohn's disease**  
   Hugot JP, Chamaillard M, Zouali H, et al. *Nature. 2001;411(6837):599-603.*  
   https://pubmed.ncbi.nlm.nih.gov/11385576/  
   NOD2 variants (map: innate sensing).

13. **A frameshift mutation in NOD2 associated with susceptibility to Crohn's disease**  
   Ogura Y, Bonen DK, Inohara N, et al. *Nature. 2001;411(6837):603-6.*  
   https://pubmed.ncbi.nlm.nih.gov/11385577/  
   NOD2 frameshift (map: innate sensing).

14. **Immunological aspects of intestinal mucus and mucins**  
   Johansson ME, Hansson GC *Nat Rev Immunol. 2016;16(10):639-49.*  
   https://pubmed.ncbi.nlm.nih.gov/27498766/  
   Mucus layer (map: barrier cluster).

15. **Reduced diversity of faecal microbiota in Crohn's disease revealed by a metagenomic approach**  
   Manichanh C, Rigottier-Gois L, Bonnaud E, et al. *Gut. 2006;55(2):205-11.*  
   https://pubmed.ncbi.nlm.nih.gov/16188921/  
   Reduced faecal microbial diversity in CD.

16. **The treatment-naive microbiome in new-onset Crohn's disease**  
   Gevers D, Kugathasan S, Denson LA, et al. *Cell Host Microbe. 2014;15(3):382-392.*  
   https://pubmed.ncbi.nlm.nih.gov/24629344/  
   Treatment-naive microbiome in new-onset CD.

## 3. Cytokines and T-cell biology

17. **Proinflammatory cytokines in the pathogenesis of inflammatory bowel diseases**  
   Strober W, Fuss IJ *Gastroenterology. 2011;140(6):1756-1767.*  
   https://pubmed.ncbi.nlm.nih.gov/21530742/  
   Pro-inflammatory cytokines in IBD (TNF, IL-12/23, IL-6 roles in the network).

18. **Cytokines in inflammatory bowel disease**  
   Neurath MF *Nat Rev Immunol. 2014;14(5):329-42.*  
   https://pubmed.ncbi.nlm.nih.gov/24751956/  
   Cytokine network in IBD; source of the TNF / IL-12/23 / IL-6 wiring.

19. **Innate and adaptive immunity in inflammatory bowel disease**  
   Geremia A, Biancheri P, Allan P, et al. *Autoimmun Rev. 2014;13(1):3-10.*  
   https://pubmed.ncbi.nlm.nih.gov/23774107/  
   Innate and adaptive immunity in IBD.

20. **IL-23 drives a pathogenic T cell population that induces autoimmune inflammation**  
   Langrish CL, Chen Y, Blumenschein WM, et al. *J Exp Med. 2005;201(2):233-40.*  
   https://pubmed.ncbi.nlm.nih.gov/15657292/  
   IL-23 maintains pathogenic Th17 cells (A23 survival term).

21. **Th17 cells give rise to Th1 cells that are required for the pathogenesis of colitis**  
   Harbour SN, Maynard CL, Zindl CL, et al. *Proc Natl Acad Sci U S A. 2015;112(22):7061-6.*  
   https://pubmed.ncbi.nlm.nih.gov/26038559/  
   Th17 cells give rise to Th1 cells required for colitis.

22. **Phenotypic and functional features of human Th17 cells**  
   Annunziato F, Cosmi L, Santarlasci V, et al. *J Exp Med. 2007;204(8):1849-61.*  
   https://pubmed.ncbi.nlm.nih.gov/17635957/  
   Human Th17 phenotype.

23. **The orphan nuclear receptor RORgammat directs the differentiation program of proinflammatory IL-17+ T helper cells**  
   Ivanov II, McKenzie BS, Zhou L, et al. *Cell. 2006;126(6):1121-33.*  
   https://pubmed.ncbi.nlm.nih.gov/16990136/  
   RORgammat directs Th17 differentiation.

24. **Infliximab treatment induces apoptosis of lamina propria T lymphocytes in Crohn's disease**  
   ten Hove T, van Montfrans C, Peppelenbosch MP, et al. *Gut. 2002;50(2):206-11.*  
   https://pubmed.ncbi.nlm.nih.gov/11788561/  
   Infliximab induces apoptosis of lamina-propria T cells (AAPO: reverse signalling via membrane TNF).

25. **Anti tumour necrosis-alpha therapy increases the number of FOXP3 regulatory T cells in children affected by Crohn's disease**  
   Ricciardelli I, Lindley KJ, Londei M, et al. *Immunology. 2008;125(2):178-83.*  
   https://pubmed.ncbi.nlm.nih.gov/18422560/  
   Anti-TNF therapy increases FOXP3+ Treg in CD (GREG term).

26. **CD28-dependent Rac1 activation is the molecular target of azathioprine in primary human CD4+ T lymphocytes**  
   Tiede I, Fritz G, Strand S, et al. *J Clin Invest. 2003;111(8):1133-45.*  
   https://pubmed.ncbi.nlm.nih.gov/12697733/  
   Azathioprine acts through CD28-dependent Rac1 blockade and T-cell apoptosis (ATGN term).

## 4. Anti-TNF trials (calibration and held-out)

27. **A short-term study of chimeric monoclonal antibody cA2 to tumor necrosis factor alpha for Crohn's disease. Crohn's Disease cA2 Study Group**  
   Targan SR, Hanauer SB, van Deventer SJ, et al. *N Engl J Med. 1997;337(15):1029-35.*  
   https://pubmed.ncbi.nlm.nih.gov/9321530/  
   Targan 1997: single IFX infusion, week-4 response 81 % and remission 33 % vs 4 % (fitted).

28. **Maintenance infliximab for Crohn's disease: the ACCENT I randomised trial**  
   Hanauer SB, Feagan BG, Lichtenstein GR, et al. *Lancet. 2002;359(9317):1541-9.*  
   https://pubmed.ncbi.nlm.nih.gov/12047962/  
   ACCENT I: week-2 response 58 %; week-30 remission 39 % vs 21 % (held out).

29. **Infliximab for the treatment of fistulas in patients with Crohn's disease**  
   Present DH, Rutgeerts P, Targan S, et al. *N Engl J Med. 1999;340(18):1398-405.*  
   https://pubmed.ncbi.nlm.nih.gov/10228190/  
   IFX for fistulising CD (map node only).

30. **Human anti-tumor necrosis factor monoclonal antibody (adalimumab) in Crohn's disease: the CLASSIC-I trial**  
   Hanauer SB, Sandborn WJ, Rutgeerts P, et al. *Gastroenterology. 2006;130(2):323-33; quiz 591.*  
   https://pubmed.ncbi.nlm.nih.gov/16472588/  
   CLASSIC-I: ADA 160/80 week-4 remission 36 % vs 12 % (fitted).

31. **Adalimumab for maintenance treatment of Crohn's disease: results of the CLASSIC II trial**  
   Sandborn WJ, Hanauer SB, Rutgeerts P, et al. *Gut. 2007;56(9):1232-9.*  
   https://pubmed.ncbi.nlm.nih.gov/17299059/  
   CLASSIC II: ADA maintenance.

32. **Adalimumab for maintenance of clinical response and remission in patients with Crohn's disease: the CHARM trial**  
   Colombel JF, Sandborn WJ, Rutgeerts P, et al. *Gastroenterology. 2007;132(1):52-65.*  
   https://pubmed.ncbi.nlm.nih.gov/17241859/  
   CHARM: randomised responders, remission 40 % vs 17 % (w26) and 36 % vs 12 % (w56) (held out).

33. **Adalimumab induces deep remission in patients with Crohn's disease**  
   Colombel JF, Rutgeerts PJ, Sandborn WJ, et al. *Clin Gastroenterol Hepatol. 2014;12(3):414-22.e5.*  
   https://pubmed.ncbi.nlm.nih.gov/23856361/  
   EXTEND: adalimumab deep remission.

34. **Infliximab, azathioprine, or combination therapy for Crohn's disease**  
   Colombel JF, Sandborn WJ, Reinisch W, et al. *N Engl J Med. 2010;362(15):1383-95.*  
   https://pubmed.ncbi.nlm.nih.gov/20393175/  
   SONIC: w26 remission 56.8 / 44.4 / 30.0 %, mucosal healing 43.9 / 30.1 / 16.5 % (fitted).

35. **Influence of immunogenicity on the long-term efficacy of infliximab in Crohn's disease**  
   Baert F, Noman M, Vermeire S, et al. *N Engl J Med. 2003;348(7):601-8.*  
   https://pubmed.ncbi.nlm.nih.gov/12584368/  
   Baert 2003: antibodies to infliximab shorten response (ATI -> clearance).

36. **Postinduction serum infliximab trough level and decrease of C-reactive protein level are associated with durable sustained response to infliximab: a retrospective analysis of the ACCENT I trial**  
   Cornillie F, Hanauer SB, Diamond RH, et al. *Gut. 2014;63(11):1721-7.*  
   https://pubmed.ncbi.nlm.nih.gov/24474383/  
   Cornillie 2014: post-induction IFX trough and CRP fall predict durable response.

37. **Therapeutic drug monitoring of tumor necrosis factor antagonists in inflammatory bowel disease**  
   Ordás I, Feagan BG, Sandborn WJ *Clin Gastroenterol Hepatol. 2012;10(10):1079-87; quiz e85-6.*  
   https://pubmed.ncbi.nlm.nih.gov/22813440/  
   Therapeutic drug monitoring of anti-TNF agents.

## 5. Pharmacokinetics

38. **Pharmacokinetic properties of infliximab in children and adults with Crohn's disease: a retrospective analysis of data from 2 phase III clinical trials**  
   Fasanmade AA, Adedokun OJ, Blank M, et al. *Clin Ther. 2011;33(7):946-64.*  
   https://pubmed.ncbi.nlm.nih.gov/21741088/  
   Fasanmade 2011: IFX CL 5.39 mL/kg/d, V1 52.7 mL/kg, V2 19.0 mL/kg, Q 2.15 mL/kg/d, t1/2 12.4 d; ATI and low albumin raise CL (model values).

39. **Population pharmacokinetic analysis of infliximab in patients with ulcerative colitis**  
   Fasanmade AA, Adedokun OJ, Ford J, et al. *Eur J Clin Pharmacol. 2009;65(12):1211-28.*  
   https://pubmed.ncbi.nlm.nih.gov/19756557/  
   Fasanmade 2009: IFX population PK in UC; albumin and ATI covariates on clearance.

40. **Loss of Infliximab Into Feces Is Associated With Lack of Response to Therapy in Patients With Severe Ulcerative Colitis**  
   Brandse JF, van den Brink GR, Wildenberg ME, et al. *Gastroenterology. 2015;149(2):350-5.e2.*  
   https://pubmed.ncbi.nlm.nih.gov/25917786/  
   Faecal loss of infliximab in severe UC: inflammation-driven mAb loss (mechanism behind the albumin covariate).

41. **Population pharmacokinetics-pharmacodynamics of vedolizumab in patients with ulcerative colitis and Crohn's disease**  
   Rosario M, Dirks NL, Gastonguay MR, et al. *Aliment Pharmacol Ther. 2015;42(2):188-202.*  
   https://pubmed.ncbi.nlm.nih.gov/25996351/  
   Rosario 2015: VDZ CL_L 0.155 L/d (CD), Vc 3.19 L, Vp 1.66 L, linear and saturable elimination (model values).

42. **A Review of the Clinical Pharmacokinetics, Pharmacodynamics, and Immunogenicity of Vedolizumab**  
   Rosario M, Dirks NL, Milch C, et al. *Clin Pharmacokinet. 2017;56(11):1287-1301.*  
   https://pubmed.ncbi.nlm.nih.gov/28523450/  
   Rosario 2017: VDZ PK/PD review; alpha4beta7 saturation at therapeutic troughs.

43. **Pharmacokinetics and Exposure Response Relationships of Ustekinumab in Patients With Crohn's Disease**  
   Adedokun OJ, Xu Z, Gasink C, et al. *Gastroenterology. 2018;154(6):1660-1671.*  
   https://pubmed.ncbi.nlm.nih.gov/29409871/  
   Adedokun 2018: UST exposure-response in UNITI; q8w trough ~3x q12w (PK check).

44. **Pharmacokinetics of Upadacitinib in Healthy Subjects and Subjects With Rheumatoid Arthritis, Crohn's Disease, Ulcerative Colitis, or Atopic Dermatitis: Population Analyses of Phase 1 and 2 Clinical Trials**  
   Nader A, Stodtmann S, Friedel A, et al. *J Clin Pharmacol. 2020;60(4):528-539.*  
   https://pubmed.ncbi.nlm.nih.gov/31701537/  
   Nader 2020: upadacitinib PK across populations including CD.

45. **Pharmacokinetics and Exposure-Response Analyses to Support Dose Selection of Upadacitinib in Crohn's Disease**  
   Bhatnagar S, Schlachter L, Eckert D, et al. *Clin Pharmacol Ther. 2024;116(5):1240-1251.*  
   https://pubmed.ncbi.nlm.nih.gov/38982567/  
   Bhatnagar 2024: upadacitinib exposure-response and dose selection in CD.

## 6. IL-12/23, integrin and JAK trials

46. **Ustekinumab as Induction and Maintenance Therapy for Crohn's Disease**  
   Feagan BG, Sandborn WJ, Gasink C, et al. *N Engl J Med. 2016;375(20):1946-1960.*  
   https://pubmed.ncbi.nlm.nih.gov/27959607/  
   UNITI-1/-2 and IM-UNITI: w6 CR-100 33.7 / 55.5 % vs 21.5 / 28.7 %; w44 remission 53.1 % vs 35.9 % (fitted / held out).

47. **Ustekinumab induction and maintenance therapy in refractory Crohn's disease**  
   Sandborn WJ, Gasink C, Gao LL, et al. *N Engl J Med. 2012;367(16):1519-28.*  
   https://pubmed.ncbi.nlm.nih.gov/23075178/  
   CERTIFI: ustekinumab in refractory CD.

48. **Efficacy of Ustekinumab for Inducing Endoscopic Healing in Patients With Crohn's Disease**  
   Rutgeerts P, Gasink C, Chan D, et al. *Gastroenterology. 2018;155(4):1045-1058.*  
   https://pubmed.ncbi.nlm.nih.gov/29909019/  
   UNITI endoscopic substudy.

49. **Ustekinumab versus adalimumab for induction and maintenance therapy in biologic-naive patients with moderately to severely active Crohn's disease: a multicentre, randomised, double-blind, parallel-group, phase 3b trial**  
   Sands BE, Irving PM, Hoops T, et al. *Lancet. 2022;399(10342):2200-2211.*  
   https://pubmed.ncbi.nlm.nih.gov/35691323/  
   SEAVUE: UST 65 % vs ADA 61 % w52 remission (held out).

50. **Risankizumab as maintenance therapy for moderately to severely active Crohn's disease: results from the multicentre, randomised, double-blind, placebo-controlled, withdrawal phase 3 FORTIFY maintenance trial**  
   Ferrante M, Panaccione R, Baert F, et al. *Lancet. 2022;399(10340):2031-2046.*  
   https://pubmed.ncbi.nlm.nih.gov/35644155/  
   FORTIFY: risankizumab maintenance (map node only).

51. **Vedolizumab as induction and maintenance therapy for Crohn's disease**  
   Sandborn WJ, Feagan BG, Rutgeerts P, et al. *N Engl J Med. 2013;369(8):711-21.*  
   https://pubmed.ncbi.nlm.nih.gov/23964933/  
   GEMINI 2: VDZ w6 remission 14.5 % vs 6.8 %; w52 39.0 % vs 21.6 % (fitted / held out).

52. **Vedolizumab as induction and maintenance therapy for ulcerative colitis**  
   Feagan BG, Rutgeerts P, Sands BE, et al. *N Engl J Med. 2013;369(8):699-710.*  
   https://pubmed.ncbi.nlm.nih.gov/23964932/  
   GEMINI 1 (UC): vedolizumab mechanism and PK.

53. **Efficacy and Safety of Upadacitinib in a Randomized Trial of Patients With Crohn's Disease**  
   Sandborn WJ, Feagan BG, Loftus EV Jr, et al. *Gastroenterology. 2020;158(8):2123-2138.e8.*  
   https://pubmed.ncbi.nlm.nih.gov/32044319/  
   CELEST: phase 2 upadacitinib dose-ranging in CD.

54. **Upadacitinib Induction and Maintenance Therapy for Crohn's Disease**  
   Loftus EV Jr, Panés J, Lacerda AP, et al. *N Engl J Med. 2023;388(21):1966-1980.*  
   https://pubmed.ncbi.nlm.nih.gov/37224198/  
   U-EXCEL / U-EXCEED / U-ENDURE: w12 remission 49.5 / 38.9 % vs 29.1 / 21.1 %, w52 37.3 / 47.6 % vs 15.1 % (fitted / held out).

## 7. Thiopurines and corticosteroids

55. **The clinical pharmacology of 6-mercaptopurine**  
   Lennard L *Eur J Clin Pharmacol. 1992;43(4):329-39.*  
   https://pubmed.ncbi.nlm.nih.gov/1451710/  
   Lennard 1992: 6-MP / 6-TGN clinical pharmacology.

56. **Pharmacogenomics and metabolite measurement for 6-mercaptopurine therapy in inflammatory bowel disease**  
   Dubinsky MC, Lamothe S, Yang HY, et al. *Gastroenterology. 2000;118(4):705-13.*  
   https://pubmed.ncbi.nlm.nih.gov/10734022/  
   Dubinsky 2000: 6-TGN > 235 pmol/8e8 RBC associated with response (EC50_TGN).

57. **Association of 6-thioguanine nucleotide levels and inflammatory bowel disease activity: a meta-analysis**  
   Osterman MT, Kundu R, Lichtenstein GR, et al. *Gastroenterology. 2006;130(4):1047-53.*  
   https://pubmed.ncbi.nlm.nih.gov/16618398/  
   Osterman 2006: meta-analysis of 6-TGN level and remission.

58. **A controlled double blind study of azathioprine in the management of Crohn's disease**  
   Candy S, Wright J, Gerber M, et al. *Gut. 1995;37(5):674-8.*  
   https://pubmed.ncbi.nlm.nih.gov/8549944/  
   Candy 1995: azathioprine slow onset in CD (months).

59. **National Cooperative Crohn's Disease Study: results of drug treatment**  
   Summers RW, Switz DM, Sessions JT Jr, et al. *Gastroenterology. 1979;77(4 Pt 2):847-69.*  
   https://pubmed.ncbi.nlm.nih.gov/38176/  
   NCCDS 1979: prednisone superior to placebo for active CD.

60. **Frequency of glucocorticoid resistance and dependency in Crohn's disease**  
   Munkholm P, Langholz E, Davidsen M, et al. *Gut. 1994;35(3):360-2.*  
   https://pubmed.ncbi.nlm.nih.gov/8150347/  
   Munkholm 1994: first steroid course, 48 % complete and 32 % partial remission at 30 days; 45 % of responders relapse or become dependent (held out).

## 8. Endpoints, biomarkers and treatment targets

61. **Development of a Crohn's disease activity index. National Cooperative Crohn's Disease Study**  
   Best WR, Becktel JM, Singleton JW, et al. *Gastroenterology. 1976;70(3):439-44.*  
   https://pubmed.ncbi.nlm.nih.gov/1248701/  
   Best 1976: CDAI derivation; remission < 150.

62. **A simple index of Crohn's-disease activity**  
   Harvey RF, Bradshaw JM *Lancet. 1980;1(8167):514.*  
   https://pubmed.ncbi.nlm.nih.gov/6102236/  
   Harvey-Bradshaw index.

63. **Development and validation of a new, simplified endoscopic activity score for Crohn's disease: the SES-CD**  
   Daperno M, D'Haens G, Van Assche G, et al. *Gastrointest Endosc. 2004;60(4):505-12.*  
   https://pubmed.ncbi.nlm.nih.gov/15472670/  
   Daperno 2004: SES-CD (0-56).

64. **Fecal calprotectin correlates more closely with the Simple Endoscopic Score for Crohn's disease (SES-CD) than CRP, blood leukocytes, and the CDAI**  
   Schoepfer AM, Beglinger C, Straumann A, et al. *Am J Gastroenterol. 2010;105(1):162-9.*  
   https://pubmed.ncbi.nlm.nih.gov/19755969/  
   Schoepfer 2010: calprotectin tracks SES-CD more closely than CRP.

65. **Correlation of C-reactive protein with clinical, endoscopic, histologic, and radiographic activity in inflammatory bowel disease**  
   Solem CA, Loftus EV Jr, Tremaine WJ, et al. *Inflamm Bowel Dis. 2005;11(8):707-12.*  
   https://pubmed.ncbi.nlm.nih.gov/16043984/  
   Solem 2005: CRP correlation with endoscopic activity.

66. **C-reactive protein: a critical update**  
   Pepys MB, Hirschfield GM *J Clin Invest. 2003;111(12):1805-12.*  
   https://pubmed.ncbi.nlm.nih.gov/12813013/  
   Pepys 2003: CRP kinetics (t1/2 ~19 h; K_CRP).

67. **A meta-analysis of the placebo rates of remission and response in clinical trials of active Crohn's disease**  
   Su C, Lichtenstein GR, Krok K, et al. *Gastroenterology. 2004;126(5):1257-69.*  
   https://pubmed.ncbi.nlm.nih.gov/15131785/  
   Su 2004: pooled placebo remission 18 % (14-24 %) and response 19 %.

68. **Selecting Therapeutic Targets in Inflammatory Bowel Disease (STRIDE): Determining Therapeutic Goals for Treat-to-Target**  
   Peyrin-Biroulet L, Sandborn W, Sands BE, et al. *Am J Gastroenterol. 2015;110(9):1324-38.*  
   https://pubmed.ncbi.nlm.nih.gov/26303131/  
   STRIDE: treat-to-target endpoints.

69. **STRIDE-II: An Update on the Selecting Therapeutic Targets in Inflammatory Bowel Disease (STRIDE) Initiative of the International Organization for the Study of IBD (IOIBD): Determining Therapeutic Goals for Treat-to-Target strategies in IBD**  
   Turner D, Ricciuto A, Lewis A, et al. *Gastroenterology. 2021;160(5):1570-1583.*  
   https://pubmed.ncbi.nlm.nih.gov/33359090/  
   STRIDE-II: updated targets (clinical, CRP, calprotectin, endoscopic healing).

70. **Effect of tight control management on Crohn's disease (CALM): a multicentre, randomised, controlled phase 3 trial**  
   Colombel JF, Panaccione R, Bossuyt P, et al. *Lancet. 2017;390(10114):2779-2789.*  
   https://pubmed.ncbi.nlm.nih.gov/29096949/  
   CALM: tight control using CRP and calprotectin.

## 9. Systemic consequences

71. **The prevalence of extraintestinal diseases in inflammatory bowel disease: a population-based study**  
   Bernstein CN, Blanchard JF, Rawsthorne P, et al. *Am J Gastroenterol. 2001;96(4):1116-22.*  
   https://pubmed.ncbi.nlm.nih.gov/11316157/  
   Extraintestinal disease prevalence in IBD.

72. **Osteoporosis and other complications of inflammatory bowel disease**  
   Bernstein CN *Curr Opin Gastroenterol. 2002;18(4):428-34.*  
   https://pubmed.ncbi.nlm.nih.gov/17033317/  
   Osteoporosis and other complications of IBD (map: bone).

73. **Anemia of chronic disease**  
   Weiss G, Goodnough LT *N Engl J Med. 2005;352(10):1011-23.*  
   https://pubmed.ncbi.nlm.nih.gov/15758012/  
   Anaemia of chronic disease (HGB state).

74. **Anemia of inflammation**  
   Weiss G, Ganz T, Goodnough LT *Blood. 2019;133(1):40-50.*  
   https://pubmed.ncbi.nlm.nih.gov/30401705/  
   Anaemia of inflammation: IL-6 / hepcidin axis.

75. **IL-6 mediates hypoferremia of inflammation by inducing the synthesis of the iron regulatory hormone hepcidin**  
   Nemeth E, Rivera S, Gabayan V, et al. *J Clin Invest. 2004;113(9):1271-6.*  
   https://pubmed.ncbi.nlm.nih.gov/15124018/  
   Nemeth 2004: IL-6 induces hepcidin and hypoferraemia (IL6 -> HGB coupling).

## 10. Modelling methods

76. **Mathematical models of the acute inflammatory response**  
   Vodovotz Y, Clermont G, Chow C, et al. *Curr Opin Crit Care. 2004;10(5):383-90.*  
   https://pubmed.ncbi.nlm.nih.gov/15385756/  
   Mathematical models of acute inflammation (network-model background).

77. **Diversity of mechanism-based pharmacodynamic models**  
   Mager DE, Wyska E, Jusko WJ *Drug Metab Dispos. 2003;31(5):510-8.*  
   https://pubmed.ncbi.nlm.nih.gov/12695336/  
   Mechanism-based PD model classes (indirect-response structure used throughout).

78. **Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial**  
   Elmokadem A, Riggs MM, Baron KT *CPT Pharmacometrics Syst Pharmacol. 2019;8(12):883-893.*  
   https://pubmed.ncbi.nlm.nih.gov/31652028/  
   QSP/PBPK modelling with mrgsolve.
