# Dermatomyositis QSP Model — Verified References
# 피부근염 QSP 모델 참고문헌

> Literature supporting the dermatomyositis (DM) mechanistic map, the v2 mrgsolve ODE
> model and its calibration targets.

**Dated 2026-12-17. Every PubMed ID below was fetched from NCBI E-utilities on that date
and its title, first author, journal and year checked against the citation printed here.**

The previous version of this file carried 55 references of which 50 pointed at unrelated
papers — an atherosclerosis study in place of the Rosen autoantibody review, an Alzheimer
biomarker paper in place of the Gitiaux interferon paper, and so on. That list was discarded
and the file rebuilt from scratch; no identifier was carried over.

---

## 1. Classification, epidemiology and clinical phenotype

1. **Polymyositis and dermatomyositis (first of two parts)**  
   Bohan A, Peter JB. *N Engl J Med. 1975;292(7):344-7.*  
   https://pubmed.ncbi.nlm.nih.gov/1090839/  
   The original Bohan and Peter criteria — proximal weakness, enzyme elevation, EMG, biopsy, rash. Still the vocabulary the model's clinical outputs are expressed in.

2. **Inflammatory muscle diseases**  
   Dalakas MC. *N Engl J Med. 2015;372(18):1734-47.*  
   https://pubmed.ncbi.nlm.nih.gov/25923553/  
   The reference review separating DM from polymyositis and inclusion-body myositis. Source of the model's central design decision: in DM the muscle is injured through the vessel, not by direct CD8 cytotoxicity.

3. **2017 European League Against Rheumatism/American College of Rheumatology Classification Criteria for Adult and Juvenile Idiopathic Inflammatory Myopathies and Their Major Subgroups**  
   Lundberg IE, Tjärnlund A, Bottai M, et al. *Arthritis Rheumatol. 2017;69(12):2271-2282.*  
   https://pubmed.ncbi.nlm.nih.gov/29106061/  
   Current classification. Defines the DM subgroup the simulated patients belong to.

4. **Idiopathic inflammatory myopathies**  
   Lundberg IE, Fujimoto M, Vencovsky J, et al. *Nat Rev Dis Primers. 2021;7(1):86.*  
   https://pubmed.ncbi.nlm.nih.gov/34857798/  
   Primer covering epidemiology, serology, pathology and treatment; the background against which the model's parameter ranges were set.

5. **Incidence of dermatomyositis and clinically amyopathic dermatomyositis: a population-based study in Olmsted County, Minnesota**  
   Bendewald MJ, Wetter DA, Li X, et al. *Arch Dermatol. 2010;146(1):26-30.*  
   https://pubmed.ncbi.nlm.nih.gov/20083689/  
   Incidence about 9.6 per million per year, with roughly a fifth clinically amyopathic. Justifies carrying an amyopathic branch at all.

6. **Clinically amyopathic dermatomyositis: what can we now tell our patients?**  
   Sontheimer RD. *Arch Dermatol. 2010;146(1):76-80.*  
   https://pubmed.ncbi.nlm.nih.gov/20083698/  
   Defines clinically amyopathic DM — skin disease with normal or near-normal muscle. The phenotype the model reproduces when the anti-MDA5 switch is on: high CDASI, normal CK, lung-driven mortality.

---

## 2. Type I interferon in dermatomyositis

7. **Interferon-alpha/beta-mediated innate immune mechanisms in dermatomyositis**  
   Greenberg SA, Pinkus JL, Pinkus GS, et al. *Ann Neurol. 2005;57(5):664-78.*  
   https://pubmed.ncbi.nlm.nih.gov/15852401/  
   Plasmacytoid dendritic cells and interferon-inducible transcripts localise to perifascicular muscle. The paper that made type I interferon the organising principle of DM, and of this model's IFN state.

8. **An interferon signature in the peripheral blood of dermatomyositis patients is associated with disease activity**  
   Baechler EC, Bauer JW, Slattery CA, et al. *Mol Med. 2007;13(1-2):59-68.*  
   https://pubmed.ncbi.nlm.nih.gov/17515957/  
   Blood interferon score tracks activity over time. Calibration target for the model's ISG compartment as a longitudinal biomarker rather than a fixed trait.

9. **Interferon-stimulated gene 15 (ISG15) conjugates proteins in dermatomyositis muscle with perifascicular atrophy**  
   Salajegheh M, Kong SW, Pinkus JL, et al. *Ann Neurol. 2010;67(1):53-63.*  
   https://pubmed.ncbi.nlm.nih.gov/20186858/  
   ISGylation is concentrated in exactly the perifascicular fibres that atrophy. Supports coupling the model's ISG signal directly to the perifascicular myofibre loss term.

10. **Interferon and biologic signatures in dermatomyositis skin: specificity and heterogeneity across diseases**  
    Wong D, Kea B, Pesich R, et al. *PLoS One. 2012;7(1):e29161.*  
    https://pubmed.ncbi.nlm.nih.gov/22235269/  
    Interferon signature in lesional skin, distinct in degree from lupus and psoriasis. Basis for driving the CDASI compartment from ISG rather than from the muscle axis.

11. **Identification of distinctive interferon gene signatures in different types of myositis**  
    Pinal-Fernandez I, Casal-Dominguez M, Derfoul A, et al. *Neurology. 2019;93(12):e1193-e1204.*  
    https://pubmed.ncbi.nlm.nih.gov/31434690/  
    Type I interferon dominates DM while type II dominates antisynthetase and IBM. Reason the model carries a type I axis only.

12. **Sarcoplasmic MxA expression: A valuable marker of dermatomyositis**  
    Uruha A, Nishikawa A, Tsuburaya RS, et al. *Neurology. 2017;88(5):493-500.*  
    https://pubmed.ncbi.nlm.nih.gov/28039312/  
    Sarcoplasmic MxA is a sensitive and specific histological read-out of interferon signalling in DM muscle; the tissue-level counterpart of the model's ISG state.

---

## 3. Complement, the capillary bed and perifascicular atrophy

13. **Microvascular deposition of complement membrane attack complex in dermatomyositis**  
    Kissel JT, Mendell JR, Rammohan KW. *N Engl J Med. 1986;314(6):329-34.*  
    https://pubmed.ncbi.nlm.nih.gov/3945256/  
    C5b-9 on endomysial capillaries precedes inflammation. The observation the model's COMP to CAP coupling encodes.

14. **Microvascular changes in early and advanced dermatomyositis: a quantitative study**  
    Emslie-Smith AM, Engel AG. *Ann Neurol. 1990;27(4):343-56.*  
    https://pubmed.ncbi.nlm.nih.gov/2353792/  
    Quantifies capillary dropout and its perifascicular gradient. Source of the model's capillary density loss fraction and of the lag between vascular injury and measurable weakness.

15. **Microvascular alterations and the role of complement in dermatomyositis**  
    Lahoria R, Selcen D, Engel AG. *Brain. 2016;139(Pt 7):1891-903.*  
    https://pubmed.ncbi.nlm.nih.gov/27190020/  
    Modern re-examination of the capillary lesion and of complement deposition, including cases without classical perifascicular atrophy.

16. **High-dose intravenous immunoglobulin exerts its beneficial effect in patients with dermatomyositis by blocking endomysial deposition of activated complement fragments**  
    Basta M, Dalakas MC. *J Clin Invest. 1994;94(5):1729-35.*  
    https://pubmed.ncbi.nlm.nih.gov/7962520/  
    Mechanism of IVIG in DM: interception of C3b and reduced MAC deposition, with capillary recovery. Justifies the model's direct IVIG effect on the complement compartment alongside the FcRn effect on autoantibody.

---

## 4. Myositis-specific autoantibodies

17. **Autoantibodies in myositis**  
    McHugh NJ, Tansley SL. *Nat Rev Rheumatol. 2018;14(5):290-302.*  
    https://pubmed.ncbi.nlm.nih.gov/29674612/  
    Review of the myositis-specific antibody families and the phenotypes they mark. Source of the model's serology-as-covariate design.

18. **RNA helicase encoded by melanoma differentiation-associated gene 5 is a major autoantigen in patients with clinically amyopathic dermatomyositis: Association with rapidly progressive interstitial lung disease**  
    Sato S, Hoshino K, Satoh T, et al. *Arthritis Rheum. 2009;60(7):2193-200.*  
    https://pubmed.ncbi.nlm.nih.gov/19565506/  
    Identifies MDA5 as the CADM-140 antigen and ties it to rapidly progressive ILD. The MDA5 switch in the model moves the lung axis, not the muscle axis, because of this.

19. **A novel autoantibody to a 155-kd protein is associated with dermatomyositis**  
    Targoff IN, Mamyrova G, Trieu EP, et al. *Arthritis Rheum. 2006;54(11):3682-9.*  
    https://pubmed.ncbi.nlm.nih.gov/17075819/  
    Description of anti-p155, later anti-TIF1-gamma. The TIF1G covariate in the model derives from this specificity.

20. **The mucocutaneous and systemic phenotype of dermatomyositis patients with antibodies to MDA5 (CADM-140): a retrospective study**  
    Fiorentino D, Chung L, Zwerner J, et al. *J Am Acad Dermatol. 2011;65(1):25-34.*  
    https://pubmed.ncbi.nlm.nih.gov/21531040/  
    Cutaneous ulceration, palmar papules and arthritis in anti-MDA5 disease; the skin phenotype the model keeps severe while CK stays normal.

21. **Different phenotypes in dermatomyositis associated with anti-MDA5 antibody: Study of 121 cases**  
    Allenbach Y, Uzunhan Y, Toquet S, et al. *Neurology. 2020;95(1):e70-e78.*  
    https://pubmed.ncbi.nlm.nih.gov/32487712/  
    Three distinct anti-MDA5 clusters, with very different lung outcomes. Source of the spread in the model's MDA5-positive scenario rather than a single trajectory.

22. **Enhanced autoantigen expression in regenerating muscle cells in idiopathic inflammatory myopathy**  
    Casciola-Rosen L, Nagaraju K, Plotz P, et al. *J Exp Med. 2005;201(4):591-601.*  
    https://pubmed.ncbi.nlm.nih.gov/15728237/  
    Myositis autoantigens are expressed at high level in regenerating myoblasts, giving a feed-forward loop between damage, regeneration and antigen supply — the positive feedback between the model's muscle and autoantibody states.

---

## 5. Muscle injury, regeneration and creatine kinase

23. **Activation of the endoplasmic reticulum stress response in autoimmune myositis: potential role in muscle fiber damage and dysfunction**  
    Nagaraju K, Casciola-Rosen L, Lundberg I, et al. *Arthritis Rheum. 2005;52(6):1824-35.*  
    https://pubmed.ncbi.nlm.nih.gov/15934115/  
    Non-immune, MHC-class-I-driven ER stress contributes to weakness independently of cell killing. Supports the model's separation of fibre mass from fibre function.

24. **Cellular and molecular regulation of muscle regeneration**  
    Chargé SB, Rudnicki MA. *Physiol Rev. 2004;84(1):209-38.*  
    https://pubmed.ncbi.nlm.nih.gov/14715915/  
    Satellite-cell biology and the time course of regeneration. Source of the model's myofibre recovery rate and of the weeks-to-months lag behind enzyme normalisation.

25. **Glucocorticoid-induced skeletal muscle atrophy**  
    Schakman O, Kalista S, Barbé C, et al. *Int J Biochem Cell Biol. 2013;45(10):2163-72.*  
    https://pubmed.ncbi.nlm.nih.gov/23806868/  
    Mechanisms of steroid myopathy. The model's prednisolone exposure accumulator feeds an atrophy term from this, which is why very long high-dose scenarios lose MMT-8 again.

26. **Relationship between serum creatine kinase level and corticosteroid therapy in polymyositis-dermatomyositis**  
    Oddis CV, Medsger TA. *J Rheumatol. 1988;15(5):807-11.*  
    https://pubmed.ncbi.nlm.nih.gov/3172094/  
    CK falls ahead of strength under steroids and is an unreliable sole guide to tapering. Calibration target for the offset between the model's CK and MMT-8 trajectories.

27. **Predictors of survival in a cohort of patients with polymyositis and dermatomyositis: effect of corticosteroids, methotrexate and azathioprine**  
    Schiopu E, Phillips K, MacDonald PM, et al. *Arthritis Res Ther. 2012;14(1):R22.*  
    https://pubmed.ncbi.nlm.nih.gov/22284862/  
    Long-term cohort relating CK, treatment and survival in DM and PM.

---

## 6. Cutaneous disease and the CDASI

28. **Modification of the cutaneous dermatomyositis disease area and severity index, an outcome instrument**  
    Yassaee M, Fiorentino D, Okawa J, et al. *Br J Dermatol. 2010;162(3):669-73.*  
    https://pubmed.ncbi.nlm.nih.gov/19863510/  
    The revised CDASI, with activity and damage scored separately. The model's CDASI output is the activity score.

29. **Validation of the Cutaneous Dermatomyositis Disease Area and Severity Index: characterizing disease severity and assessing responsiveness to clinical change**  
    Anyanwu CO, Fiorentino DF, Chung L, et al. *Br J Dermatol. 2015;173(4):969-74.*  
    https://pubmed.ncbi.nlm.nih.gov/25994337/  
    Severity bands and the minimal clinically important difference. Source of the thresholds the Shiny app uses to label a simulated skin response.

30. **The validity and utility of the Cutaneous Disease Area and Severity Index (CDASI) as a clinical outcome instrument in dermatomyositis: A comprehensive review**  
    Ahmed S, Chen KL, Werth VP. *Semin Arthritis Rheum. 2020;50(3):458-462.*  
    https://pubmed.ncbi.nlm.nih.gov/32057402/  
    Review of CDASI performance against other skin instruments; supports using it as the single cutaneous endpoint.

31. **Development and Evaluation of the Dermatomyositis Outcomes for Muscle and Skin as an Outcome Measure in Dermatomyositis Clinical Trials**  
    Pandya R, Dan J, Kleitsch J, et al. *JID Innov. 2025;5(2):100337.*  
    https://pubmed.ncbi.nlm.nih.gov/39877684/  
    Combined muscle-and-skin outcome built from a large adult DM cohort; the empirical basis for scoring the model's two target tissues jointly rather than through muscle alone.

---

## 7. Interstitial lung disease, including anti-MDA5 rapidly progressive ILD

32. **Anti-MDA5 antibody, ferritin and IL-18 are useful for the evaluation of response to treatment in interstitial lung disease with anti-MDA5 antibody-positive dermatomyositis**  
    Gono T, Sato S, Kawaguchi Y, et al. *Rheumatology (Oxford). 2012;51(9):1563-70.*  
    https://pubmed.ncbi.nlm.nih.gov/22589330/  
    Serial antibody titre and ferritin track the lung. Calibration source for the model's biomarker tab in the MDA5 scenarios.

33. **KL-6: a serological biomarker for interstitial lung disease in patients with polymyositis and dermatomyositis**  
    Fathi M, Barbasso Helmers S, Lundberg IE. *J Intern Med. 2012;271(6):589-97.*  
    https://pubmed.ncbi.nlm.nih.gov/21950266/  
    KL-6 as an alveolar-epithelial injury marker; the observable the model's alveolitis compartment is mapped onto.

34. **Multicenter Prospective Study of the Efficacy and Safety of Combined Immunosuppressive Therapy With High-Dose Glucocorticoid, Tacrolimus, and Cyclophosphamide in Interstitial Lung Diseases Accompanied by Anti-Melanoma Differentiation-Associated Gene 5-Positive Dermatomyositis**  
    Tsuji H, Nakashima R, Hosono Y, et al. *Arthritis Rheumatol. 2020;72(3):488-498.*  
    https://pubmed.ncbi.nlm.nih.gov/31524333/  
    Prospective triple therapy; survival far better than historical step-up. The benchmark the model's MDA5 combination scenarios are judged against.

35. **A Matrix Prediction Model for the 6-Month Mortality Risk in Patients With Anti-Melanoma Differentiation-Associated Protein-5-Positive Dermatomyositis**  
    Ouyang ZM, Lin JZ, Tang AJ, et al. *Front Med (Lausanne). 2022;9:860798.*  
    https://pubmed.ncbi.nlm.nih.gov/35433730/  
    Six-month mortality as a function of baseline risk. Calibration target for the hazard the model integrates over the MDA5 lung axis.

36. **Different Multivariable Risk Factors for Rapid Progressive Interstitial Lung Disease in Anti-MDA5 Positive Dermatomyositis and Anti-Synthetase Syndrome**  
    Zuo Y, Ye L, Chen F, et al. *Front Immunol. 2022;13:845988.*  
    https://pubmed.ncbi.nlm.nih.gov/35320936/  
    Shows the risk structure of rapidly progressive ILD differs between MDA5 DM and antisynthetase disease; reason the model does not reuse one lung sub-model for both.

37. **Effectiveness and safety of tofacitinib versus calcineurin inhibitor in interstitial lung disease secondary to anti-MDA5-positive dermatomyositis: a multicentre cohort study**  
    Wu W, Guo B, Sun W, et al. *Eur Respir J. 2025;65(5).*  
    https://pubmed.ncbi.nlm.nih.gov/39884766/  
    JAK inhibition compared head to head with calcineurin inhibition in MDA5 ILD. Supports the model's JAK-inhibitor rescue scenario acting on alveolitis rather than on fibrosis.

---

## 8. Outcome measures: MMT-8, the IMACS core set and the 2016 ACR/EULAR Total Improvement Score

38. **International consensus on preliminary definitions of improvement in adult and juvenile myositis**  
    Rider LG, Giannini EH, Brunner HI, et al. *Arthritis Rheum. 2004;50(7):2281-90.*  
    https://pubmed.ncbi.nlm.nih.gov/15248228/  
    The IMACS core-set measures. The six domains the model emits at each visit.

39. **International consensus outcome measures for patients with idiopathic inflammatory myopathies. Development and initial validation of myositis activity and damage indices in patients with adult onset disease**  
    Isenberg DA, Allen E, Farewell V, et al. *Rheumatology (Oxford). 2004;43(1):49-54.*  
    https://pubmed.ncbi.nlm.nih.gov/12867580/  
    MDAAT and the Myositis Damage Index — the activity and damage split the model keeps in its lung and skin compartments.

40. **Validation of manual muscle testing and a subset of eight muscles for adult and juvenile idiopathic inflammatory myopathies**  
    Rider LG, Koziol D, Giannini EH, et al. *Arthritis Care Res (Hoboken). 2010;62(4):465-72.*  
    https://pubmed.ncbi.nlm.nih.gov/20391500/  
    Shows the eight-muscle subset performs as well as the full set. Defines the MMT-8 scale, 0 to 80, that the model's strength state is reported on.

41. **Measures of adult and juvenile dermatomyositis, polymyositis, and inclusion body myositis: Physician and Patient/Parent Global Activity, Manual Muscle Testing (MMT), Health Assessment Questionnaire (HAQ), Childhood Myositis Assessment Scale (CMAS), Myositis Disease Activity Assessment Tool (MDAAT), Disease Activity Score (DAS), Myositis Damage Index (MDI), Cutaneous Dermatomyositis Disease Area and Severity Index (CDASI), and others**  
    Rider LG, Werth VP, Huber AM, et al. *Arthritis Care Res (Hoboken). 2011;63 Suppl 11:S118-57.*  
    https://pubmed.ncbi.nlm.nih.gov/22588740/  
    Compendium of myositis instruments with their scoring and measurement properties; the reference for every endpoint the Shiny app reports.

42. **2016 American College of Rheumatology/European League Against Rheumatism criteria for minimal, moderate, and major clinical response in adult dermatomyositis and polymyositis: An International Myositis Assessment and Clinical Studies Group/Paediatric Rheumatology International Trials Organisation Collaborative Initiative**  
    Aggarwal R, Rider LG, Ruperto N, et al. *Ann Rheum Dis. 2017;76(5):792-801.*  
    https://pubmed.ncbi.nlm.nih.gov/28385805/  
    The Total Improvement Score. Implemented verbatim as the model's primary endpoint, with the 20, 40 and 60 point thresholds for minimal, moderate and major response.

---

## 9. Therapeutics: glucocorticoid, methotrexate, IVIG, rituximab, JAK inhibition

43. **Drug therapy of the idiopathic inflammatory myopathies: predictors of response to prednisone, azathioprine, and methotrexate and a comparison of their efficacy**  
    Joffe MM, Love LA, Leff RL, et al. *Am J Med. 1993;94(4):379-87.*  
    https://pubmed.ncbi.nlm.nih.gov/8386437/  
    The largest comparative experience with the three conventional agents. Source of the model's steroid response fraction and of the expected methotrexate increment.

44. **A controlled trial of high-dose intravenous immune globulin infusions as treatment for dermatomyositis**  
    Dalakas MC, Illa I, Dambrosia JM, et al. *N Engl J Med. 1993;329(27):1993-2000.*  
    https://pubmed.ncbi.nlm.nih.gov/8247075/  
    The first controlled IVIG trial in DM, with paired biopsies showing capillary recovery. Calibration anchor for the magnitude and onset of the model's IVIG effect.

45. **Prednisone versus prednisone plus ciclosporin versus prednisone plus methotrexate in new-onset juvenile dermatomyositis: a randomised trial**  
    Ruperto N, Pistorio A, Oliveira S, et al. *Lancet. 2016;387(10019):671-678.*  
    https://pubmed.ncbi.nlm.nih.gov/26645190/  
    PRINTO trial. Quantifies the steroid-sparing benefit of adding methotrexate, which the model reproduces as a lower cumulative prednisolone AUC at equal response.

46. **Rituximab in the treatment of refractory adult and juvenile dermatomyositis and adult polymyositis: a randomized, placebo-phase trial**  
    Oddis CV, Reed AM, Aggarwal R, et al. *Arthritis Rheum. 2013;65(2):314-24.*  
    https://pubmed.ncbi.nlm.nih.gov/23124935/  
    The RIM trial. Source of the model's rituximab scenario: 83 percent eventually meeting the definition of improvement, with a median time to response near 20 weeks.

47. **Predictors of clinical improvement in rituximab-treated refractory adult and juvenile dermatomyositis and adult polymyositis**  
    Aggarwal R, Bandos A, Reed AM, et al. *Arthritis Rheumatol. 2014;66(3):740-9.*  
    https://pubmed.ncbi.nlm.nih.gov/24574235/  
    Antisynthetase and anti-Mi-2 positivity and lower damage predict response. Supports the serology covariates attached to the model's rituximab arm.

48. **JAK inhibitor improves type I interferon induced damage: proof of concept in dermatomyositis**  
    Ladislau L, Suárez-Calvet X, Toquet S, et al. *Brain. 2018;141(6):1609-1621.*  
    https://pubmed.ncbi.nlm.nih.gov/29741608/  
    Ruxolitinib reverses interferon-induced endothelial and myotube damage in vitro and in patients. Mechanistic basis for the model's JAK inhibitor acting on transduction only, collapsing ISG without lowering IFN output.

49. **Study of Tofacitinib in Refractory Dermatomyositis: An Open-Label Pilot Study of Ten Patients**  
    Paik JJ, Casciola-Rosen L, Shin JY, et al. *Arthritis Rheumatol. 2021;73(5):858-865.*  
    https://pubmed.ncbi.nlm.nih.gov/33258553/  
    The STIR study. All ten patients improved, with CDASI falling further and faster than the muscle measures, and with a parallel fall in the interferon chemokine score. The skin-first JAK response profile the model generates.

50. **Janus kinase (JAK) inhibition with baricitinib in refractory juvenile dermatomyositis**  
    Kim H, Dill S, O'Brien M, et al. *Ann Rheum Dis. 2021;80(3):406-408.*  
    https://pubmed.ncbi.nlm.nih.gov/32843325/  
    Baricitinib specifically, with interferon-score suppression alongside clinical response. The agent used in the model's JAK-inhibitor arm.

51. **Trial of Intravenous Immune Globulin in Dermatomyositis**  
    Aggarwal R, Charles-Schoeman C, Schessl J, et al. *N Engl J Med. 2022;387(14):1264-1278.*  
    https://pubmed.ncbi.nlm.nih.gov/36198179/  
    ProDERM. 79 percent versus 44 percent reaching at least minimal improvement at week 16 on IVIG 2 g/kg every four weeks. The model's primary IVIG calibration target, including the dosing interval used in scenarios 4 and 7.

52. **Rapid Onset of Response in Adults with Dermatomyositis Receiving Dazukibart: A Phase 2, Double-Blind, Randomized, Placebo-Controlled Study**  
    Aggarwal R, Peeva E, Fiorentino DF, et al. *Clin Cosmet Investig Dermatol. 2026;19:581733.*  
    https://pubmed.ncbi.nlm.nih.gov/42273013/  
    Direct interferon-beta blockade produces a large, early CDASI response. External check on the model's claim that the cutaneous compartment is interferon-driven and separable from the muscle compartment.

---

## 10. Pharmacokinetics of the modelled drugs

53. **Pharmacokinetics of intravenous and oral prednisolone**  
    Al-Habet S, Rogers HJ. *Br J Clin Pharmacol. 1980;10(5):503-8.*  
    https://pubmed.ncbi.nlm.nih.gov/7437263/  
    Essentially complete oral bioavailability. Source of the model's prednisolone F of 0.95 and of its absorption rate.

54. **Dose dependent pharmacokinetics of prednisone and prednisolone in man**  
    Rose JQ, Yurchak AM, Jusko WJ. *J Pharmacokinet Biopharm. 1981;9(4):389-417.*  
    https://pubmed.ncbi.nlm.nih.gov/7310640/  
    Clearance and volume rise with dose through saturable protein binding. Source of the model's clearance of about 0.10 L/h/kg and Vss near 0.59 L/kg at the 1 mg/kg doses simulated.

55. **Pharmacokinetics and pharmacodynamics of systemically administered glucocorticoids**  
    Czock D, Keller F, Rasche FM, et al. *Clin Pharmacokinet. 2005;44(1):61-98.*  
    https://pubmed.ncbi.nlm.nih.gov/15634032/  
    Comprehensive glucocorticoid PK/PD review including potency ratios and receptor-mediated effect delays.

56. **Fifth-generation model for corticosteroid pharmacodynamics: application to steady-state receptor down-regulation and enzyme induction patterns during seven-day continuous infusion of methylprednisolone in rats**  
    Ramakrishnan R, DuBois DC, Almon RR, et al. *J Pharmacokinet Pharmacodyn. 2002;29(1):1-24.*  
    https://pubmed.ncbi.nlm.nih.gov/12194533/  
    Receptor-mediated, gene-mediated corticosteroid PD with receptor down-regulation. The structural template for the model's glucocorticoid effect, and the reason sustained high dosing loses efficacy in it.

57. **The population pharmacokinetics of long-term methotrexate in rheumatoid arthritis**  
    Godfrey C, Sweeney K, Miller K, et al. *Br J Clin Pharmacol. 1998;46(4):369-76.*  
    https://pubmed.ncbi.nlm.nih.gov/9803986/  
    Population clearance and volume at low weekly doses. Source of the model's methotrexate CL and V1.

58. **A comparison of low dose methotrexate bioavailability: oral solution, oral tablet, subcutaneous and intramuscular dosing**  
    Jundt JW, Browne BA, Fiocco GP, et al. *J Rheumatol. 1993;20(11):1845-9.*  
    https://pubmed.ncbi.nlm.nih.gov/8308768/  
    Tablet bioavailability near 0.85 with parenteral routes complete. Source of the model's MTX F and of the option to switch route in the Shiny app.

59. **Methotrexate and its mechanisms of action in inflammatory arthritis**  
    Cronstein BN, Aune TM. *Nat Rev Rheumatol. 2020;16(3):145-154.*  
    https://pubmed.ncbi.nlm.nih.gov/32066940/  
    Polyglutamation, adenosine release and the slow onset that follows. Basis for the model's separate polyglutamate compartment with a half-life of roughly twelve days.

60. **Antigenic burden and serum IgG concentrations influence rituximab pharmacokinetics in rheumatoid arthritis patients**  
    Lioger B, Edupuganti SR, Mulleman D, et al. *Br J Clin Pharmacol. 2017;83(8):1773-1781.*  
    https://pubmed.ncbi.nlm.nih.gov/28230269/  
    Population rituximab PK with target-mediated and IgG-competition terms. Source of the model's rituximab disposition parameters.

61. **Population Pharmacokinetic Modelling of Intravenous Immunoglobulin Treatment in Patients with Guillain-Barré Syndrome**  
    Fokkink WJR, van Tilburg SJ, de Winter BCM, et al. *Clin Pharmacokinet. 2022;61(9):1285-1296.*  
    https://pubmed.ncbi.nlm.nih.gov/35781631/  
    Two-compartment IgG model with saturable elimination. Source of the model's IVIG volumes, intercompartmental clearance and the Michaelis-Menten FcRn term.

62. **Pharmacokinetics of intravenous immunoglobulin and outcome in Guillain-Barré syndrome**  
    Kuitwaard K, de Gelder J, Tio-Gillen AP, et al. *Ann Neurol. 2009;66(5):597-603.*  
    https://pubmed.ncbi.nlm.nih.gov/19938102/  
    The IgG increment after a standard 2 g/kg course varies widely between patients and predicts outcome. Justifies carrying IVIG exposure, not IVIG dose, as the model's driver.

63. **The pharmacokinetics, pharmacodynamics, and safety of baricitinib, an oral JAK 1/2 inhibitor, in healthy volunteers**  
    Shi JG, Chen X, Lee F, et al. *J Clin Pharmacol. 2014;54(12):1354-61.*  
    https://pubmed.ncbi.nlm.nih.gov/24965573/  
    First-in-human baricitinib PK with pSTAT3 inhibition. Source of the model's baricitinib absorption, clearance and the exposure at which JAK signalling is suppressed.

64. **Dose/Exposure-Response Modeling to Support Dosing Recommendation for Phase III Development of Baricitinib in Patients with Rheumatoid Arthritis**  
    Zhang X, Chua L, Ernest C, et al. *CPT Pharmacometrics Syst Pharmacol. 2017;6(12):804-813.*  
    https://pubmed.ncbi.nlm.nih.gov/28891251/  
    Exposure-response supporting 4 mg once daily. The dose used in the model's JAK-inhibitor scenarios.

65. **Early exposure-response modeling of an interferon-beta monoclonal antibody (dazukibart) in adults with dermatomyositis**  
    Prybylski JP, Zhu J, Banfield C, et al. *J Pharmacokinet Pharmacodyn. 2026;53(3).*  
    https://pubmed.ncbi.nlm.nih.gov/41874840/  
    Quantitative exposure-response for interferon-beta neutralisation in DM; the closest published analogue to the interferon arm of this model.

---

## 11. B-cell depletion, plasma-cell biology and FcRn

66. **Reconstitution of peripheral blood B cells after depletion with rituximab in patients with rheumatoid arthritis**  
    Leandro MJ, Cambridge G, Ehrenstein MR, et al. *Arthritis Rheum. 2006;54(2):613-20.*  
    https://pubmed.ncbi.nlm.nih.gov/16447239/  
    Depletion and repopulation kinetics, with naive cells returning first. Source of the model's B-cell depletion rate and the six-to-twelve-month repopulation time.

67. **Autoantibody levels in myositis patients correlate with clinical response during B cell depletion with rituximab**  
    Aggarwal R, Oddis CV, Goudeau D, et al. *Rheumatology (Oxford). 2016;55(6):991-9.*  
    https://pubmed.ncbi.nlm.nih.gov/26888854/  
    Within the RIM trial, falling autoantibody titre tracked clinical improvement. Direct support for the model's autoantibody state as the link between B-cell depletion and endpoint change.

68. **Competence and competition: the challenge of becoming a long-lived plasma cell**  
    Radbruch A, Muehlinghaus G, Luger EO, et al. *Nat Rev Immunol. 2006;6(10):741-50.*  
    https://pubmed.ncbi.nlm.nih.gov/16977339/  
    Long-lived, CD20-negative plasma cells survive in niches. Reason the model keeps a plasma-cell compartment that rituximab cannot touch, and why autoantibody falls only partially after depletion.

69. **FcRn: the neonatal Fc receptor comes of age**  
    Roopenian DC, Akilesh S. *Nat Rev Immunol. 2007;7(9):715-25.*  
    https://pubmed.ncbi.nlm.nih.gov/17703228/  
    FcRn-mediated IgG recycling and its saturability. The mechanism behind the model's IVIG effect on autoantibody catabolism.

70. **The protection receptor for IgG catabolism is the beta2-microglobulin-containing neonatal intestinal transport receptor**  
    Junghans RP, Anderson CL. *Proc Natl Acad Sci U S A. 1996;93(11):5512-6.*  
    https://pubmed.ncbi.nlm.nih.gov/8643606/  
    Identifies FcRn as the receptor that protects IgG from catabolism. Source of the saturable elimination structure used for the model's IgG compartment.

---

## 12. Malignancy association

71. **Frequency of specific cancer types in dermatomyositis and polymyositis: a population-based study**  
    Hill CL, Zhang Y, Sigurgeirsson B, et al. *Lancet. 2001;357(9250):96-100.*  
    https://pubmed.ncbi.nlm.nih.gov/11197446/  
    The standard population estimate of cancer risk in DM and the tumour types involved.

72. **Usefulness of anti-p155 autoantibody for diagnosing cancer-associated dermatomyositis: a systematic review and meta-analysis**  
    Trallero-Araguás E, Rodrigo-Pendás JÁ, Selva-O'Callaghan A, et al. *Arthritis Rheum. 2012;64(2):523-32.*  
    https://pubmed.ncbi.nlm.nih.gov/21953614/  
    Pooled sensitivity and specificity of anti-TIF1-gamma for cancer-associated DM. Source of the risk multiplier attached to the model's TIF1G covariate.

73. **Evidence supports blind screening for internal malignancy in dermatomyositis: Data from 2 large US dermatology cohorts**  
    Leatham H, Schadt C, Chisolm S, et al. *Medicine (Baltimore). 2018;97(2):e9639.*  
    https://pubmed.ncbi.nlm.nih.gov/29480875/  
    Screening yield in unselected DM patients; the basis for the malignancy flag the Shiny app raises in TIF1-gamma positive profiles.

---

## 13. Quantitative systems pharmacology methods

74. **Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial**  
    Elmokadem A, Riggs MM, Baron KT. *CPT Pharmacometrics Syst Pharmacol. 2019;8(12):883-893.*  
    https://pubmed.ncbi.nlm.nih.gov/31652028/  
    The implementation reference for this model's mrgsolve code.

75. **Basic concepts in population modeling, simulation, and model-based drug development-part 2: introduction to pharmacokinetic modeling methods**  
    Mould DR, Upton RN. *CPT Pharmacometrics Syst Pharmacol. 2013;2(4):e38.*  
    https://pubmed.ncbi.nlm.nih.gov/23887688/  
    Compartmental modelling conventions followed by the PK block.

76. **General pharmacokinetic model for drugs exhibiting target-mediated drug disposition**  
    Mager DE, Jusko WJ. *J Pharmacokinet Pharmacodyn. 2001;28(6):507-32.*  
    https://pubmed.ncbi.nlm.nih.gov/11999290/  
    The target-mediated disposition framework behind the rituximab and IVIG elimination terms.

---

## How these were checked

```bash
# the identifiers in this file, re-fetched from NCBI
grep -o 'pubmed.ncbi.nlm.nih.gov/[0-9]*' dm_references.md | sed 's#.*/##' | sort -u > ids.txt
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=$(paste -sd, ids.txt)"

# or, from the repository root
python3 scripts/validate_refs.py dermatomyositis/dm_references.md
```

76 references, 13 sections.
