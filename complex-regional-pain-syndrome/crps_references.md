# CRPS QSP 모델 — 참고문헌 (References)

복합부위통증증후군(Complex Regional Pain Syndrome, CRPS)의 기계론적 지도,
mrgsolve ODE 모델, Shiny 대시보드 구축에 사용한 문헌 목록입니다.

모든 PMID는 PubMed E-utilities(esearch/esummary)로 제목·제1저자·학술지·연도를 대조하여 확인했습니다.
모델 파라미터가 특정 문헌에 정박(anchor)된 부분은 `crps_mrgsolve_model.R` 상단의
CALIBRATION ANCHORS 절과 이 문서 끝의 표에 대응 관계가 정리되어 있습니다.

---

## 1. 진단 기준 · 중증도 척도 (Diagnostic criteria & severity)

1. Harden NR, Bruehl S, Perez RSGM, Birklein F, et al. **Validation of proposed diagnostic criteria (the "Budapest Criteria") for Complex Regional Pain Syndrome.** *Pain.* 2010;150:268-274. PMID: 20493633
   <https://pubmed.ncbi.nlm.nih.gov/20493633/>
2. Harden RN, Maihofner C, Abousaad E, et al. **A prospective, multisite, international validation of the Complex Regional Pain Syndrome Severity Score.** *Pain.* 2017;158:1430-1436. PMID: 28715350
   <https://pubmed.ncbi.nlm.nih.gov/28715350/>
3. Harden RN, McCabe CS, Goebel A, et al. **Complex Regional Pain Syndrome: Practical Diagnostic and Treatment Guidelines, 5th Edition.** *Pain Med.* 2022;23:S1-S53. PMID: 35687369
   <https://pubmed.ncbi.nlm.nih.gov/35687369/>
4. Goebel A, Birklein F, Brunner F, et al. **The Valencia consensus-based adaptation of the IASP complex regional pain syndrome diagnostic criteria.** *Pain.* 2021;162:2346-2348. PMID: 33729210
   <https://pubmed.ncbi.nlm.nih.gov/33729210/>

## 2. 역학 · 자연경과 (Epidemiology & natural history)

5. de Mos M, de Bruijn AG, Huygen FJ, et al. **The incidence of complex regional pain syndrome: a population-based study.** *Pain.* 2007;129:12-20. (26.2/100,000 인-년) PMID: 17084977
   <https://pubmed.ncbi.nlm.nih.gov/17084977/>
6. Sandroni P, Benrud-Larson LM, McClelland RL, Low PA. **Complex regional pain syndrome type I: incidence and prevalence in Olmsted county, a population-based study.** *Pain.* 2003;103:199-207. (5.46/100,000) PMID: 12749974
   <https://pubmed.ncbi.nlm.nih.gov/12749974/>
7. Beerthuizen A, Stronks DL, Van't Spijker A, et al. **Demographic and medical parameters in the development of complex regional pain syndrome type 1 (CRPS1): prospective study on 596 patients with a fracture.** *Pain.* 2012;153:1187-1192. (골절 후 발생률) PMID: 22386473
   <https://pubmed.ncbi.nlm.nih.gov/22386473/>
8. Bean DJ, Johnson MH, Kydd RR. **The outcome of complex regional pain syndrome type 1: a systematic review.** *J Pain.* 2014;15:677-690. PMID: 24530407
   <https://pubmed.ncbi.nlm.nih.gov/24530407/>
9. Schwartzman RJ, Erwin KL, Alexander GM. **The natural history of complex regional pain syndrome.** *Clin J Pain.* 2009;25:273-280. (확산·진행) PMID: 19590474
   <https://pubmed.ncbi.nlm.nih.gov/19590474/>
10. Bruehl S. **Complex regional pain syndrome.** *BMJ.* 2015;351:h2730. (임상 개요) PMID: 26224572
    <https://pubmed.ncbi.nlm.nih.gov/26224572/>
11. Marinus J, Moseley GL, Birklein F, et al. **Clinical features and pathophysiology of complex regional pain syndrome.** *Lancet Neurol.* 2011;10:637-648. (기전 종설) PMID: 21683929
    <https://pubmed.ncbi.nlm.nih.gov/21683929/>

## 3. 신경성 염증 · 사이토카인 (Neurogenic inflammation & cytokines)

12. Birklein F, Schmelz M, Schifter S, Weber M. **The important role of neuropeptides in complex regional pain syndrome.** *Neurology.* 2001;57:2179-2184. (CGRP·substance P) PMID: 11756594
    <https://pubmed.ncbi.nlm.nih.gov/11756594/>
13. Huygen FJ, De Bruijn AG, De Bruin MT, et al. **Evidence for local inflammation in complex regional pain syndrome type 1.** *Mediators Inflamm.* 2002;11:47-51. (수포액 IL-6·TNF-α) PMID: 11930962
    <https://pubmed.ncbi.nlm.nih.gov/11930962/>
14. Parkitny L, McAuley JH, Di Pietro F, et al. **Inflammation in complex regional pain syndrome: a systematic review and meta-analysis.** *Neurology.* 2013;80:106-117. PMID: 23267031
    <https://pubmed.ncbi.nlm.nih.gov/23267031/>
15. Birklein F, Schmelz M. **Neuropeptides, neurogenic inflammation and complex regional pain syndrome (CRPS).** *Neurosci Lett.* 2008;437:199-202. PMID: 18423863
    <https://pubmed.ncbi.nlm.nih.gov/18423863/>
16. Birklein F, Drummond PD, Li W, et al. **Activation of cutaneous immune responses in complex regional pain syndrome.** *J Pain.* 2014;15:485-495. (각질세포 증식) PMID: 24462502
    <https://pubmed.ncbi.nlm.nih.gov/24462502/>

## 4. 소섬유 병변 · 말초 신경 (Small-fibre pathology)

17. Oaklander AL, Rissmiller JG, Gelman LB, et al. **Evidence of focal small-fiber axonal degeneration in complex regional pain syndrome-I (reflex sympathetic dystrophy).** *Pain.* 2006;120:235-243. (IENFD 감소) PMID: 16427737
    <https://pubmed.ncbi.nlm.nih.gov/16427737/>
18. Albrecht PJ, Hines S, Eisenberg E, et al. **Pathologic alterations of cutaneous innervation and vasculature in affected limbs from patients with complex regional pain syndrome.** *Pain.* 2006;120:244-266. PMID: 16427199
    <https://pubmed.ncbi.nlm.nih.gov/16427199/>
19. Oaklander AL, Fields HL. **Is reflex sympathetic dystrophy/complex regional pain syndrome type I a small-fiber neuropathy?** *Ann Neurol.* 2009;65:629-638. PMID: 19557864
    <https://pubmed.ncbi.nlm.nih.gov/19557864/>

## 5. 자가면역 기전 (Autoimmunity)

20. Kohr D, Singh P, Tschernatsch M, et al. **Autoimmunity against the β2 adrenergic receptor and muscarinic-2 receptor in complex regional pain syndrome.** *Pain.* 2011;152:2690-2700. PMID: 21816540
    <https://pubmed.ncbi.nlm.nih.gov/21816540/>
21. Tékus V, Hajna Z, Borbély É, et al. **A CRPS-IgG-transfer-trauma model reproducing inflammatory and positive sensory signs associated with complex regional pain syndrome.** *Pain.* 2014;155:299-308. (수동 이전) PMID: 24145209
    <https://pubmed.ncbi.nlm.nih.gov/24145209/>
22. Helyes Z, Tékus V, Szentes N, et al. **Transfer of complex regional pain syndrome to mice via human autoantibodies is mediated by interleukin-1-induced mechanisms.** *Proc Natl Acad Sci U S A.* 2019;116:13067-13076. PMID: 31182576
    <https://pubmed.ncbi.nlm.nih.gov/31182576/>
23. Goebel A, Baranowski A, Maurer K, et al. **Intravenous immunoglobulin treatment of the complex regional pain syndrome: a randomized trial.** *Ann Intern Med.* 2010;152:152-158. (소규모 양성) PMID: 20124231
    <https://pubmed.ncbi.nlm.nih.gov/20124231/>
24. Goebel A, Bisla J, Carganillo R, et al. **Low-Dose Intravenous Immunoglobulin Treatment for Long-Standing Complex Regional Pain Syndrome: A Randomized Trial.** *Ann Intern Med.* 2017;167:476-483. (음성 — 모델의 자가항체 경로 가중치 제약) PMID: 28973211
    <https://pubmed.ncbi.nlm.nih.gov/28973211/>

## 6. 산화 스트레스 · 자유라디칼 소거제 (Oxidative stress & scavengers)

25. Perez MRSG, Zuurmond AWW, Bezemer DP, et al. **The treatment of complex regional pain syndrome type I with free radical scavengers: a randomized controlled study.** *Pain.* 2003;102:297-307. (DMSO vs N-acetylcysteine) PMID: 12670672
    <https://pubmed.ncbi.nlm.nih.gov/12670672/>
26. Zollinger PE, Tuinebreijer WE, Breederveld RS, Kreis RW. **Can vitamin C prevent complex regional pain syndrome in patients with wrist fractures? A randomized, controlled, multicenter dose-response study.** *J Bone Joint Surg Am.* 2007;89:1424-1431. PMID: 17606778
    <https://pubmed.ncbi.nlm.nih.gov/17606778/>
27. Eisenberg E, Shtahl S, Geller R, et al. **Serum and salivary oxidative analysis in Complex Regional Pain Syndrome.** *Pain.* 2008;138:226-232. PMID: 18539395
    <https://pubmed.ncbi.nlm.nih.gov/18539395/>

## 7. 혈관 기능이상 · 온난/한랭 표현형 (Vascular dysfunction, warm vs cold)

28. Groeneweg JG, Huygen FJ, Heijmans-Antonissen C, et al. **Increased endothelin-1 and diminished nitric oxide levels in blister fluids of patients with intermediate cold type complex regional pain syndrome type 1.** *BMC Musculoskelet Disord.* 2006;7:91. PMID: 17137491
    <https://pubmed.ncbi.nlm.nih.gov/17137491/>
29. Groeneweg G, Huygen FJ, Niehof SP, et al. **Effect of tadalafil on blood flow, pain, and function in chronic cold complex regional pain syndrome: a randomized controlled trial.** *BMC Musculoskelet Disord.* 2008;9:143. PMID: 18937830
    <https://pubmed.ncbi.nlm.nih.gov/18937830/>
30. Wasner G, Schattschneider J, Heckmann K, et al. **Vascular abnormalities in reflex sympathetic dystrophy (CRPS I): mechanisms and diagnostic value.** *Brain.* 2001;124:587-599. PMID: 11222458
    <https://pubmed.ncbi.nlm.nih.gov/11222458/>
31. Eberle T, Doganci B, Krämer HH, et al. **Warm and cold complex regional pain syndromes: differences beyond skin temperature?** *Neurology.* 2009;72:505-512. PMID: 19204260
    <https://pubmed.ncbi.nlm.nih.gov/19204260/>
32. Koban M, Leis S, Schultze-Mosgau S, Birklein F. **Tissue hypoxia in complex regional pain syndrome.** *Pain.* 2003;104:149-157. PMID: 12855324
    <https://pubmed.ncbi.nlm.nih.gov/12855324/>

## 8. 교감신경-구심신경 결합 (Sympatho-afferent coupling)

33. Baron R, Levine JD, Fields HL. **Causalgia and reflex sympathetic dystrophy: does the sympathetic nervous system contribute to the generation of pain?** *Muscle Nerve.* 1999;22:678-695. PMID: 10366221
    <https://pubmed.ncbi.nlm.nih.gov/10366221/>
34. Drummond PD, Drummond ES, Dawson LF, et al. **Upregulation of α1-adrenoceptors on cutaneous nerve fibres after partial sciatic nerve ligation and in complex regional pain syndrome type II.** *Pain.* 2014;155:606-616. PMID: 24342464
    <https://pubmed.ncbi.nlm.nih.gov/24342464/>
35. Finch PM, Drummond ES, Dawson LF, et al. **Up-regulation of cutaneous α1-adrenoceptors in complex regional pain syndrome type I.** *Pain Med.* 2014;15:1945-1956. PMID: 25220453
    <https://pubmed.ncbi.nlm.nih.gov/25220453/>
36. O'Connell NE, Wand BM, Gibson W, et al. **Local anaesthetic sympathetic blockade for complex regional pain syndrome.** *Cochrane Database Syst Rev.* 2016;7:CD004598. PMID: 27467116
    <https://pubmed.ncbi.nlm.nih.gov/27467116/>

## 9. 중추 감작 · 교세포 (Central sensitisation & glia)

37. Ji RR, Berta T, Nedergaard M. **Glia and pain: is chronic pain a gliopathy?** *Pain.* 2013;154(Suppl 1):S10-S28. (교세포 잠금 구조의 근거) PMID: 23792284
    <https://pubmed.ncbi.nlm.nih.gov/23792284/>
38. Ji RR, Donnelly CR, Nedergaard M. **Astrocytes in chronic pain and itch.** *Nat Rev Neurosci.* 2019;20:667-685. PMID: 31537912
    <https://pubmed.ncbi.nlm.nih.gov/31537912/>
39. Coull JAM, Beggs S, Boudreau D, et al. **BDNF from microglia causes the shift in neuronal anion gradient underlying neuropathic pain.** *Nature.* 2005;438:1017-1021. (BDNF-KCC2 탈억제) PMID: 16355225
    <https://pubmed.ncbi.nlm.nih.gov/16355225/>
40. Latremoliere A, Woolf CJ. **Central sensitization: a generator of pain hypersensitivity by central neural plasticity.** *J Pain.* 2009;10:895-926. PMID: 19712899
    <https://pubmed.ncbi.nlm.nih.gov/19712899/>
41. Seifert F, Kiefer G, DeCol R, et al. **Differential endogenous pain modulation in complex-regional pain syndrome.** *Brain.* 2009;132:788-800. (하행 조절 손실) PMID: 19153154
    <https://pubmed.ncbi.nlm.nih.gov/19153154/>

## 10. NMDA 차단 · 케타민 (NMDA antagonism)

42. Sigtermans MJ, van Hilten JJ, Bauer MCR, et al. **Ketamine produces effective and long-term pain relief in patients with Complex Regional Pain Syndrome Type 1.** *Pain.* 2009;145:304-311. (100시간 주입, 11주 후 소실) PMID: 19604642
    <https://pubmed.ncbi.nlm.nih.gov/19604642/>
43. Schwartzman RJ, Alexander GM, Grothusen JR, et al. **Outpatient intravenous ketamine for the treatment of complex regional pain syndrome: a double-blind placebo controlled study.** *Pain.* 2009;147:107-115. PMID: 19783371
    <https://pubmed.ncbi.nlm.nih.gov/19783371/>
44. Dahan A, Olofsen E, Sigtermans M, et al. **Population pharmacokinetic-pharmacodynamic modeling of ketamine-induced pain relief of chronic pain.** *Eur J Pain.* 2011;15:258-267. PMID: 20638877
    <https://pubmed.ncbi.nlm.nih.gov/20638877/>
45. Noppers I, Niesters M, Aarts L, et al. **Ketamine for the treatment of chronic non-cancer pain.** *Expert Opin Pharmacother.* 2010;11:2417-2429. PMID: 20828267
    <https://pubmed.ncbi.nlm.nih.gov/20828267/>

## 11. 골 재형성 · 비스포스포네이트 (Bone remodelling & bisphosphonates)

46. Varenna M, Adami S, Rossini M, et al. **Treatment of complex regional pain syndrome type I with neridronate: a randomized, double-blind, placebo-controlled study.** *Rheumatology (Oxford).* 2013;52:534-542. PMID: 23204550
    <https://pubmed.ncbi.nlm.nih.gov/23204550/>
47. Varenna M, Braga V, Gatti D, et al. **Predictors of Responsiveness to Bisphosphonate Treatment in Patients with Complex Regional Pain Syndrome Type I: A Retrospective Chart Analysis.** *Pain Med.* 2017;18:1131-1138. PMID: 27651505
    <https://pubmed.ncbi.nlm.nih.gov/27651505/>
48. Robinson JN, Sandom J, Chapman PT. **Efficacy of pamidronate in complex regional pain syndrome type I.** *Pain Med.* 2004;5:276-280. PMID: 15367305
    <https://pubmed.ncbi.nlm.nih.gov/15367305/>
49. Manicourt DH, Brasseur JP, Boutsen Y, et al. **Role of alendronate in therapy for posttraumatic complex regional pain syndrome type I of the lower extremity.** *Arthritis Rheum.* 2004;50:3690-3697. PMID: 15529370
    <https://pubmed.ncbi.nlm.nih.gov/15529370/>
50. Chevreau M, Romand X, Gaudin P, et al. **Bisphosphonates for treatment of Complex Regional Pain Syndrome type 1: A systematic literature review and meta-analysis of randomized controlled trials versus placebo.** *Joint Bone Spine.* 2017;84:393-399. PMID: 28408275
    <https://pubmed.ncbi.nlm.nih.gov/28408275/>

## 12. 대뇌 재구성 · 재활 · 심리 (Cortical reorganisation, rehabilitation, psychology)

51. Maihöfner C, Handwerker HO, Neundörfer B, Birklein F. **Cortical reorganization during recovery from complex regional pain syndrome.** *Neurology.* 2004;63:693-701. PMID: 15326245
    <https://pubmed.ncbi.nlm.nih.gov/15326245/>
52. Moseley GL. **Graded motor imagery is effective for long-standing complex regional pain syndrome: a randomised controlled trial.** *Pain.* 2004;108:192-198. PMID: 15109523
    <https://pubmed.ncbi.nlm.nih.gov/15109523/>
53. Moseley GL. **Graded motor imagery for pathologic pain: a randomized controlled trial.** *Neurology.* 2006;67:2129-2134. PMID: 17082465
    <https://pubmed.ncbi.nlm.nih.gov/17082465/>
54. McCabe CS, Haigh RC, Ring EF, et al. **A controlled pilot study of the utility of mirror visual feedback in the treatment of complex regional pain syndrome (type 1).** *Rheumatology (Oxford).* 2003;42:97-101. PMID: 12509620
    <https://pubmed.ncbi.nlm.nih.gov/12509620/>
55. Lewis JS, Kersten P, McCabe CS, et al. **Body perception disturbance: a contribution to pain in complex regional pain syndrome (CRPS).** *Pain.* 2007;133:111-119. PMID: 17509761
    <https://pubmed.ncbi.nlm.nih.gov/17509761/>
56. de Jong JR, Vlaeyen JWS, Onghena P, et al. **Reduction of pain-related fear in complex regional pain syndrome type I: the application of graded exposure in vivo.** *Pain.* 2005;116:264-275. PMID: 15964686
    <https://pubmed.ncbi.nlm.nih.gov/15964686/>
57. Barnhoorn KJ, van de Meent H, van Dongen RT, et al. **Pain exposure physical therapy (PEPT) compared to conventional treatment in complex regional pain syndrome type 1: a randomised controlled trial.** *BMJ Open.* 2015;5:e008283. PMID: 26628523
    <https://pubmed.ncbi.nlm.nih.gov/26628523/>
58. Bean DJ, Johnson MH, Heiss-Dunlop W, Kydd RR. **Do psychological factors influence recovery from complex regional pain syndrome type 1? A prospective study.** *Pain.* 2015;156:2310-2318. PMID: 26133727
    <https://pubmed.ncbi.nlm.nih.gov/26133727/>

## 13. 신경조절 · 중재 (Neuromodulation & interventions)

59. Kemler MA, Barendse GA, van Kleef M, et al. **Spinal cord stimulation in patients with chronic reflex sympathetic dystrophy.** *N Engl J Med.* 2000;343:618-624. PMID: 10965008
    <https://pubmed.ncbi.nlm.nih.gov/10965008/>
60. Kemler MA, de Vet HC, Barendse GA, et al. **Effect of spinal cord stimulation for chronic complex regional pain syndrome Type I: five-year final follow-up of patients in a randomized controlled trial.** *J Neurosurg.* 2008;108:292-298. (5년 차 군간 차이 소실) PMID: 18240925
    <https://pubmed.ncbi.nlm.nih.gov/18240925/>
61. Deer TR, Levy RM, Kramer J, et al. **Dorsal root ganglion stimulation yielded higher treatment success rate for complex regional pain syndrome and causalgia at 3 and 12 months: a randomized comparative trial.** *Pain.* 2017;158:669-681. (ACCURATE) PMID: 28030470
    <https://pubmed.ncbi.nlm.nih.gov/28030470/>
62. van Rijn MA, Munts AG, Marinus J, et al. **Intrathecal baclofen for dystonia of complex regional pain syndrome.** *Pain.* 2009;143:41-47. PMID: 19232828
    <https://pubmed.ncbi.nlm.nih.gov/19232828/>
63. Duong S, Bravo D, Todd KJ, et al. **Treatment of complex regional pain syndrome: an updated systematic review and narrative synthesis.** *Can J Anaesth.* 2018;65:658-684. PMID: 29492826
    <https://pubmed.ncbi.nlm.nih.gov/29492826/>

## 14. 항염 · 대증 약물치료 (Anti-inflammatory & symptomatic pharmacotherapy)

64. Christensen K, Jensen EM, Noer I. **The reflex dystrophy syndrome response to treatment with systemic corticosteroids.** *Acta Chir Scand.* 1982;148:653-655. PMID: 6763435
    <https://pubmed.ncbi.nlm.nih.gov/6763435/>
65. Kalita J, Vajpayee A, Misra UK. **Comparison of prednisolone with piroxicam in complex regional pain syndrome following stroke: a randomized controlled trial.** *QJM.* 2006;99:89-95. PMID: 16428335
    <https://pubmed.ncbi.nlm.nih.gov/16428335/>
66. van de Vusse AC, Stomp-van den Berg SG, Kessels AH, Weber WE. **Randomised controlled trial of gabapentin in Complex Regional Pain Syndrome type 1.** *BMC Neurol.* 2004;4:13. PMID: 15453912
    <https://pubmed.ncbi.nlm.nih.gov/15453912/>
67. Wertli MM, Kessels AG, Perez RS, et al. **Rational pain management in complex regional pain syndrome 1 (CRPS 1) — a network meta-analysis.** *Pain Med.* 2014;15:1575-1589. PMID: 25234478
    <https://pubmed.ncbi.nlm.nih.gov/25234478/>
68. O'Connell NE, Wand BM, McAuley J, et al. **Interventions for treating pain and disability in adults with complex regional pain syndrome.** *Cochrane Database Syst Rev.* 2013;2013:CD009416. PMID: 23633371
    <https://pubmed.ncbi.nlm.nih.gov/23633371/>

## 15. QSP · 모델링 방법론 (QSP methodology)

69. Elmokadem A, Riggs MM, Baron KT. **Quantitative Systems Pharmacology and Physiologically-Based Pharmacokinetic Modeling With mrgsolve: A Hands-On Tutorial.** *CPT Pharmacometrics Syst Pharmacol.* 2019;8:883-893. (mrgsolve 사용법: <https://mrgsolve.org/>) PMID: 31652028
    <https://pubmed.ncbi.nlm.nih.gov/31652028/>
70. Gadkar K, Kirouac DC, Mager DE, et al. **A Six-Stage Workflow for Robust Application of Systems Pharmacology.** *CPT Pharmacometrics Syst Pharmacol.* 2016;5:235-249. PMID: 27299936
    <https://pubmed.ncbi.nlm.nih.gov/27299936/>
71. Goulooze SC, Krekels EHJ, van Dijk M, et al. **Towards personalized treatment of pain using a quantitative systems pharmacology approach.** *Eur J Pharm Sci.* 2017;109S:S32-S38. PMID: 28506867
    <https://pubmed.ncbi.nlm.nih.gov/28506867/>
72. Angeli D, Ferrell JE Jr, Sontag ED. **Detection of multistability, bifurcations, and hysteresis in a large class of biological positive-feedback systems.** *Proc Natl Acad Sci U S A.* 2004;101:1822-1827. (다중안정성 형식론) PMID: 14766974
    <https://pubmed.ncbi.nlm.nih.gov/14766974/>
73. Ferrell JE Jr. **Bistability, bifurcations, and Waddington's epigenetic landscape.** *Curr Biol.* 2012;22:R458-R466. PMID: 22677291
    <https://pubmed.ncbi.nlm.nih.gov/22677291/>

---

### 모델 파라미터 정박 요약 (calibration anchors → parameters)

| 문헌 근거 | 모델 파라미터 / 결과 |
|---|---|
| Sigtermans 2009 (케타민 100시간, 주입 중 NRS 7.2→2.7, ~11주 후 소실) | `A_KET`, `EC50_KET`, `EMAX_KET` → 모델 6.04→3.02 (d34), d44에 무치료와 0.3 이내로 복귀 |
| Kemler 2000 / 2008 (SCS 6개월 양성, 5년 차 차이 소실) | `A_SCS`, `SCS_EFF`, `SCS_HAB_K` → 7개월 +3.27, 60개월 +0.15 |
| Varenna 2013 (네리드로네이트 100 mg IV ×4, 1년까지 효과 지속) | `EMAX_NER`, `BONE50_NER`, `W_BONE_PS` → 1년 NRS −1.83, CTX-I −61%, BMD 보존 |
| Goebel 2017 LIPS (장기 CRPS에서 IVIG 음성) | `W_AAB_PS` 작게 유지 → 후기 IVIG 효과 ≈ 0 |
| Zollinger 2007 (비타민 C 예방), Perez 2003 (DMSO/NAC) | `EMAX_NAC`, `EC50_NAC`, `KOUT_ROS` |
| Ji 2013/2019, Coull 2005 (교세포 priming·BDNF-KCC2) | `W_GLIA_SELF`, `GLIA50`, `HILL_GLIA`, `KOUT_GLIA` (잠금 구조) |
| Moseley 2004/2006, Maihöfner 2004 (사용 의존적 피질 재지도화) | `REHAB_CTX`, `KOUT_CTX`, `W_DIS_CTX` |
| de Jong 2005, Bean 2015 (통증 관련 공포가 예후를 결정) | `KFEAR`, `PAIN50_FEAR`, `HILL_FEAR`, `REHAB_FEAR` (분기 파라미터) |
| Eberle 2009, Wasner 2001, Groeneweg 2006 (온난→한랭 전환) | `W_NP_PERF`, `W_A1_PERF`, `W_SS_PERF`, `W_ROS_PERF` |
| Harden 2010/2017 (Budapest 기준, CSS 0-16) | `$TABLE`의 `CSS` 4-도메인 합산 및 `ACTIVE_CRPS` 플래그 |
