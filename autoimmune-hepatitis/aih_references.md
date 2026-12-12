# Autoimmune hepatitis (AIH) QSP model — references

Rebuilt 2026-12-12 during the v2 validation. Every PMID below was fetched from PubMed E-utilities and its title checked with `scripts/validate_refs.py`. The note after each entry says where the paper is used in the model (fitted = used to set parameters; held-out = compared with model output after fitting).

## Disease overview, diagnosis and guidelines

1. European Association for the Study of the Liver. EASL Clinical Practice Guidelines: Autoimmune hepatitis. *J Hepatol*. 2015. [PubMed 26341719](https://pubmed.ncbi.nlm.nih.gov/26341719/) — Guideline: treatment targets, regimens
2. Mack CL et al. Diagnosis and Management of Autoimmune Hepatitis in Adults and Children: 2019 Practice Guidance and Guidelines From the American Association for the Study of Liver Diseases. *Hepatology*. 2020. [PubMed 31863477](https://pubmed.ncbi.nlm.nih.gov/31863477/) — AASLD guidance
3. Gleeson D et al. British Society of Gastroenterology guidelines for diagnosis and management of autoimmune hepatitis. *Gut*. 2025. [PubMed 40169244](https://pubmed.ncbi.nlm.nih.gov/40169244/) — BSG guideline
4. Manns MP et al. Diagnosis and management of autoimmune hepatitis. *Hepatology*. 2010. [PubMed 20513004](https://pubmed.ncbi.nlm.nih.gov/20513004/) — Earlier AASLD practice guideline
5. Mieli-Vergani G et al. Autoimmune hepatitis. *Nat Rev Dis Primers*. 2018. [PubMed 29644994](https://pubmed.ncbi.nlm.nih.gov/29644994/) — Disease overview
6. Lohse AW et al. Autoimmune hepatitis. *J Hepatol*. 2011. [PubMed 21167232](https://pubmed.ncbi.nlm.nih.gov/21167232/) — Review
7. Krawitt EL. Autoimmune hepatitis. *N Engl J Med*. 2006. [PubMed 16394302](https://pubmed.ncbi.nlm.nih.gov/16394302/) — Review
8. Hennes EM et al. Simplified criteria for the diagnosis of autoimmune hepatitis. *Hepatology*. 2008. [PubMed 18537184](https://pubmed.ncbi.nlm.nih.gov/18537184/) — Simplified diagnostic criteria; IgG at diagnosis (calibration)
9. Alvarez F et al. International Autoimmune Hepatitis Group Report: review of criteria for diagnosis of autoimmune hepatitis. *J Hepatol*. 1999. [PubMed 10580593](https://pubmed.ncbi.nlm.nih.gov/10580593/) — Revised IAIHG scoring system
10. Pape S et al. Systematic review of response criteria and endpoints in autoimmune hepatitis by the International Autoimmune Hepatitis Group. *J Hepatol*. 2022. [PubMed 35066089](https://pubmed.ncbi.nlm.nih.gov/35066089/) — IAIHG response criteria: CBR definition used for endpoints

## Epidemiology and natural history

11. Grønbæk L et al. Autoimmune hepatitis in Denmark: incidence, prevalence, prognosis, and causes of death. A nationwide registry-based cohort study. *J Hepatol*. 2014. [PubMed 24326217](https://pubmed.ncbi.nlm.nih.gov/24326217/) — Incidence, prognosis
12. Grønbaek L et al. Incidence, prevalence and mortality of autoimmune hepatitis in England 1997-2015. A population-based cohort study. *Liver Int*. 2020. [PubMed 32304617](https://pubmed.ncbi.nlm.nih.gov/32304617/) — Incidence and mortality, England
13. Werner M et al. Epidemiology and the initial presentation of autoimmune hepatitis in Sweden: a nationwide study. *Scand J Gastroenterol*. 2008. [PubMed 18609163](https://pubmed.ncbi.nlm.nih.gov/18609163/) — Initial presentation, Sweden
14. Hoeroldt B et al. Long-term outcomes of patients with autoimmune hepatitis managed at a nontransplant center. *Gastroenterology*. 2011. [PubMed 21396370](https://pubmed.ncbi.nlm.nih.gov/21396370/) — Long-term outcomes
15. Cook GC et al. Controlled prospective trial of corticosteroid therapy in active chronic hepatitis. *Q J Med*. 1971. [PubMed 4933363](https://pubmed.ncbi.nlm.nih.gov/4933363/) — Untreated controls (natural history check)
16. Kirk AP et al. Late results of the Royal Free Hospital prospective controlled trial of prednisolone therapy in hepatitis B surface antigen negative chronic active hepatitis. *Gut*. 1980. [PubMed 6988304](https://pubmed.ncbi.nlm.nih.gov/6988304/) — Untreated 10-year survival 27 % vs 63 % (natural history check)
17. Soloway RD et al. Clinical, biochemical, and histological remission of severe chronic active liver disease: a controlled study of treatments and early prognosis. *Gastroenterology*. 1972. [PubMed 4538724](https://pubmed.ncbi.nlm.nih.gov/4538724/) — Prednisone 60 mg vs pred + AZA vs AZA vs placebo (Soloway check)
18. Murray-Lyon IM et al. Controlled trial of prednisone and azathioprine in active chronic hepatitis. *Lancet*. 1973. [PubMed 4121073](https://pubmed.ncbi.nlm.nih.gov/4121073/) — AZA alone inferior to prednisone (falsifier)

## Immunopathogenesis

19. Longhi MS et al. Impairment of CD4(+)CD25(+) regulatory T-cells in autoimmune liver disease. *J Hepatol*. 2004. [PubMed 15246204](https://pubmed.ncbi.nlm.nih.gov/15246204/) — Treg impairment (TR state)
20. Liberal R et al. In autoimmune hepatitis type 1 or the autoimmune hepatitis-sclerosing cholangitis variant defective regulatory T-cell responsiveness to IL-2 results in low IL-10 production and impaired suppression. *Hepatology*. 2015. [PubMed 25953611](https://pubmed.ncbi.nlm.nih.gov/25953611/) — Treg IL-2 responsiveness
21. Grant CR et al. Dysfunctional CD39(POS) regulatory T cells and aberrant control of T-helper type 17 cells in autoimmune hepatitis. *Hepatology*. 2014. [PubMed 23787765](https://pubmed.ncbi.nlm.nih.gov/23787765/) — CD39+ Tregs and Th17
22. Liberal R et al. Regulatory T cells: Mechanisms of suppression and impairment in autoimmune liver disease. *IUBMB Life*. 2015. [PubMed 25850692](https://pubmed.ncbi.nlm.nih.gov/25850692/) — Treg suppression mechanisms
23. Weiler-Normann C et al. Drug induced liver injury and its relationship to autoimmune hepatitis. *J Hepatol*. 2011. [PubMed 21396413](https://pubmed.ncbi.nlm.nih.gov/21396413/) — Drug-induced AIH-like injury (context)

## Induction therapy trials and cohorts

24. Manns MP et al. Budesonide induces remission more effectively than prednisone in a controlled trial of patients with autoimmune hepatitis. *Gastroenterology*. 2010. [PubMed 20600032](https://pubmed.ncbi.nlm.nih.gov/20600032/) — Budesonide vs prednisone + AZA: CBR 60 % vs 38.8 % (fitted)
25. Woynarowski M et al. Budesonide versus prednisone with azathioprine for the treatment of autoimmune hepatitis in children and adolescents. *J Pediatr*. 2013. [PubMed 23810723](https://pubmed.ncbi.nlm.nih.gov/23810723/) — Budesonide in children
26. Snijders RJALM et al. An open-label randomised-controlled trial of azathioprine vs. mycophenolate mofetil for the induction of remission in treatment-naive autoimmune hepatitis. *J Hepatol*. 2024. [PubMed 38101756](https://pubmed.ncbi.nlm.nih.gov/38101756/) — CAMARO: MMF vs AZA, 56.4 % vs 29.0 % (fitted / held-out)
27. Snijders RJALM et al. Assessing the efficacy and safety of mycophenolate mofetil versus azathioprine in patients with autoimmune hepatitis (CAMARO trial): study protocol for a randomised controlled trial. *Trials*. 2022. [PubMed 36514163](https://pubmed.ncbi.nlm.nih.gov/36514163/) — CAMARO protocol
28. Zachou K et al. Mycophenolate for the treatment of autoimmune hepatitis: prospective assessment of its efficacy and safety for induction and maintenance of remission in a large cohort of treatment-naïve patients. *J Hepatol*. 2011. [PubMed 21238519](https://pubmed.ncbi.nlm.nih.gov/21238519/) — First-line MMF cohort
29. Hlivko JT et al. A single center review of the use of mycophenolate mofetil in the treatment of autoimmune hepatitis. *Clin Gastroenterol Hepatol*. 2008. [PubMed 18586559](https://pubmed.ncbi.nlm.nih.gov/18586559/) — MMF single-centre series
30. Hennes EM et al. Mycophenolate mofetil as second line therapy in autoimmune hepatitis?. *Am J Gastroenterol*. 2008. [PubMed 18853972](https://pubmed.ncbi.nlm.nih.gov/18853972/) — MMF second line
31. Pape S et al. Rapid Response to Treatment of Autoimmune Hepatitis Associated With Remission at 6 and 12 Months. *Clin Gastroenterol Hepatol*. 2020. [PubMed 31715274](https://pubmed.ncbi.nlm.nih.gov/31715274/) — Rapid response at 8 weeks predicts normalisation (held-out)
32. Lamers MM et al. Treatment options for autoimmune hepatitis: a systematic review of randomized controlled trials. *J Hepatol*. 2010. [PubMed 20400196](https://pubmed.ncbi.nlm.nih.gov/20400196/) — Systematic review of RCTs: monotherapy vs combination
33. Yeoman AD et al. Review article: the modern management of autoimmune hepatitis. *Aliment Pharmacol Ther*. 2010. [PubMed 20096018](https://pubmed.ncbi.nlm.nih.gov/20096018/) — Management review

## Maintenance, withdrawal and relapse

34. Johnson PJ et al. Azathioprine for long-term maintenance of remission in autoimmune hepatitis. *N Engl J Med*. 1995. [PubMed 7666914](https://pubmed.ncbi.nlm.nih.gov/7666914/) — AZA 2 mg/kg monotherapy: 83 % remission (held-out)
35. Stellon AJ et al. Randomised controlled trial of azathioprine withdrawal in autoimmune chronic active hepatitis. *Lancet*. 1985. [PubMed 2858619](https://pubmed.ncbi.nlm.nih.gov/2858619/) — AZA withdrawal RCT: 32 % vs 6 % relapse (held-out)
36. Stellon AJ et al. Maintenance of remission in autoimmune chronic active hepatitis with azathioprine after corticosteroid withdrawal. *Hepatology*. 1988. [PubMed 3292363](https://pubmed.ncbi.nlm.nih.gov/3292363/) — AZA maintenance after steroid withdrawal
37. van Gerven NM et al. Relapse is almost universal after withdrawal of immunosuppressive medication in patients with autoimmune hepatitis in remission. *J Hepatol*. 2013. [PubMed 22989569](https://pubmed.ncbi.nlm.nih.gov/22989569/) — Relapse after withdrawal 59/73/81 % (fitted/held-out)
38. Kanzler S et al. Duration of immunosuppressive therapy in autoimmune hepatitis. *J Hepatol*. 2001. [PubMed 11281572](https://pubmed.ncbi.nlm.nih.gov/11281572/) — Duration of therapy and relapse
39. Czaja AJ et al. Sustained remission after corticosteroid therapy for type 1 autoimmune hepatitis: a retrospective analysis. *Hepatology*. 2002. [PubMed 11915036](https://pubmed.ncbi.nlm.nih.gov/11915036/) — Sustained remission after corticosteroids
40. Czaja AJ. Review article: permanent drug withdrawal is desirable and achievable for autoimmune hepatitis. *Aliment Pharmacol Ther*. 2014. [PubMed 24628539](https://pubmed.ncbi.nlm.nih.gov/24628539/) — Drug withdrawal review

## Second-line therapy

41. Burak KW et al. Rituximab for the treatment of patients with autoimmune hepatitis who are refractory or intolerant to standard therapy. *Can J Gastroenterol*. 2013. [PubMed 23712302](https://pubmed.ncbi.nlm.nih.gov/23712302/) — Rituximab pilot: AST and IgG fall (held-out)
42. Than NN et al. Efficacy of rituximab in difficult-to-manage autoimmune hepatitis: Results from the International Autoimmune Hepatitis Group. *JHEP Rep*. 2019. [PubMed 32039395](https://pubmed.ncbi.nlm.nih.gov/32039395/) — Rituximab IAIHG cohort: 71 % flare-free at 2 y
43. Czaja AJ. Safety issues in the management of autoimmune hepatitis. *Expert Opin Drug Saf*. 2008. [PubMed 18462189](https://pubmed.ncbi.nlm.nih.gov/18462189/) — Safety of AIH drugs

## Fibrosis and liver stiffness

44. Czaja AJ et al. Decreased fibrosis during corticosteroid therapy of autoimmune hepatitis. *J Hepatol*. 2004. [PubMed 15030981](https://pubmed.ncbi.nlm.nih.gov/15030981/) — Fibrosis improved in 53 % (held-out)
45. Czaja AJ et al. Progressive fibrosis during corticosteroid therapy of autoimmune hepatitis. *Hepatology*. 2004. [PubMed 15185304](https://pubmed.ncbi.nlm.nih.gov/15185304/) — Progressive fibrosis during therapy
46. Hartl J et al. Usefulness of biochemical remission and transient elastography in monitoring disease course in autoimmune hepatitis. *J Hepatol*. 2018. [PubMed 29180000](https://pubmed.ncbi.nlm.nih.gov/29180000/) — LS -7.5 %/y in remission vs +1.7 %/y (held-out)
47. Hartl J et al. Transient elastography in autoimmune hepatitis: Timing determines the impact of inflammation and fibrosis. *J Hepatol*. 2016. [PubMed 27238753](https://pubmed.ncbi.nlm.nih.gov/27238753/) — Inflammation raises LS early in treatment (LSM term)

## Pharmacokinetics and pharmacogenetics

48. Rose JQ et al. Dose dependent pharmacokinetics of prednisone and prednisolone in man. *J Pharmacokinet Biopharm*. 1981. [PubMed 7310640](https://pubmed.ncbi.nlm.nih.gov/7310640/) — Prednisolone PK (CL, t1/2)
49. Edsbäcker S et al. Pharmacokinetics of budesonide (Entocort EC) capsules for Crohn's disease. *Clin Pharmacokinet*. 2004. [PubMed 15355126](https://pubmed.ncbi.nlm.nih.gov/15355126/) — Budesonide F 9-21 %, x2.5 in cirrhosis
50. Geier A et al. Side effects of budesonide in liver cirrhosis due to chronic autoimmune hepatitis: influence of hepatic metabolism versus portosystemic shunts on a patient complicated with HCC. *World J Gastroenterol*. 2003. [PubMed 14669312](https://pubmed.ncbi.nlm.nih.gov/14669312/) — Budesonide side effects in AIH cirrhosis (shunting)
51. Bullingham RE et al. Clinical pharmacokinetics of mycophenolate mofetil. *Clin Pharmacokinet*. 1998. [PubMed 9646007](https://pubmed.ncbi.nlm.nih.gov/9646007/) — MMF/MPA PK (AUC check)
52. Ng CM et al. Population pharmacokinetics of rituximab (anti-CD20 monoclonal antibody) in rheumatoid arthritis patients during a phase II clinical trial. *J Clin Pharmacol*. 2005. [PubMed 15951469](https://pubmed.ncbi.nlm.nih.gov/15951469/) — Rituximab population PK
53. Lennard L et al. Pharmacogenetics of acute azathioprine toxicity: relationship to thiopurine methyltransferase genetic polymorphism. *Clin Pharmacol Ther*. 1989. [PubMed 2758725](https://pubmed.ncbi.nlm.nih.gov/2758725/) — TPMT and 6-TGN
54. Lennard L. TPMT in the treatment of Crohn's disease with azathioprine. *Gut*. 2002. [PubMed 12117866](https://pubmed.ncbi.nlm.nih.gov/12117866/) — TPMT and AZA
55. Chocair PR et al. The importance of thiopurine methyltransferase activity for the use of azathioprine in transplant recipients. *Transplantation*. 1992. [PubMed 1585469](https://pubmed.ncbi.nlm.nih.gov/1585469/) — TPMT activity and AZA
56. Dhaliwal HK et al. Clinical significance of azathioprine metabolites for the maintenance of remission in autoimmune hepatitis. *Hepatology*. 2012. [PubMed 22488741](https://pubmed.ncbi.nlm.nih.gov/22488741/) — 6-TGN > 220 pmol associated with remission (TG50, held-out)
