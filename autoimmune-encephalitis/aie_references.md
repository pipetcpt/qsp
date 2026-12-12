# 자가면역 뇌염 (anti-NMDA receptor encephalitis, AIE) — 참고문헌 (v2)

All PMIDs below were fetched from PubMed E-utilities on 2026-12-12 and every citation was generated from the PubMed record, so the author list, journal, year, volume and pages match the record exactly (`python3 scripts/validate_refs.py autoimmune-encephalitis/aie_references.md` passes).

The v1 file listed 65 references, but only 12 of its 65 PubMed links pointed at the cited paper: most PMIDs had wrong digits and pointed at unrelated papers, and several entries (for example "QSP modeling in autoimmune encephalitis", "Mathematical modeling of BBB disruption" and "500 cases with overlapping antibodies") were fabricated. The list was rebuilt here from PubMed and the sources actually used by the model are marked.

Entries marked **calibration** or **PK** are used numerically in `aie_mrgsolve_model.R`; *held-out check* entries are compared with the model but were not fitted.

---

## 1. 임상 양상, 자연경과와 예후 (Clinical features, natural history and outcome)

1. Titulaer MJ, McCracken L, Gabilondo I, et al. Treatment and prognostic factors for long-term outcome in patients with anti-NMDA receptor encephalitis: an observational cohort study. *Lancet Neurol.* 2013;12:157-65.
   - [PubMed 23290630](https://pubmed.ncbi.nlm.nih.gov/23290630/) — **calibration**: n=577; 53 % improved within 4 weeks of first-line immunotherapy; second-line therapy after first-line failure improved outcome (OR 2.69); 81 % mRS 0-2 at 24 months; 30/501 died; relapses in 12 % within 2 years; improvement continued up to 18 months; median time to mRS ≤ 2 about 6 months

2. Dalmau J, Gleichman AJ, Hughes EG, et al. Anti-NMDA-receptor encephalitis: case series and analysis of the effects of antibodies. *Lancet Neurol.* 2008;7:1091-8.
   - [PubMed 18851928](https://pubmed.ncbi.nlm.nih.gov/18851928/) — **calibration**: 100 patients; 75 % recovered or had mild deficits; teratoma in 59 %; early tumour removal and immunotherapy associated with better outcome

3. Dalmau J, Tüzün E, Wu HY, et al. Paraneoplastic anti-N-methyl-D-aspartate receptor encephalitis associated with ovarian teratoma. *Ann Neurol.* 2007;61:25-36.
   - [PubMed 17262855](https://pubmed.ncbi.nlm.nih.gov/17262855/) — original description of paraneoplastic anti-NMDAR encephalitis with ovarian teratoma; NR1/NR2 heteromer as the antigen

4. Dalmau J, Lancaster E, Martinez-Hernandez E, et al. Clinical experience and laboratory investigations in patients with anti-NMDAR encephalitis. *Lancet Neurol.* 2011;10:63-74.
   - [PubMed 21163445](https://pubmed.ncbi.nlm.nih.gov/21163445/) — review of clinical experience and laboratory investigations; staged clinical course (prodrome, psychiatric, dyskinetic/autonomic)

5. Graus F, Titulaer MJ, Balu R, et al. A clinical approach to diagnosis of autoimmune encephalitis. *Lancet Neurol.* 2016;15:391-404.
   - [PubMed 26906964](https://pubmed.ncbi.nlm.nih.gov/26906964/) — clinical approach and diagnostic criteria for autoimmune encephalitis (probable/definite anti-NMDAR encephalitis)

6. Balu R, McCracken L, Lancaster E, et al. A score that predicts 1-year functional status in patients with anti-NMDA receptor encephalitis. *Neurology.* 2019;92:e244-e252.
   - [PubMed 30578370](https://pubmed.ncbi.nlm.nih.gov/30578370/) — *held-out check*: NEOS score; treatment delay > 4 weeks and no clinical improvement within 4 weeks predict poor 1-year functional status (3 % at score 0-1 vs 69 % at score 4-5)

7. Lim JA, Lee ST, Moon J, et al. Development of the clinical assessment scale in autoimmune encephalitis. *Ann Neurol.* 2019;85:352-358.
   - [PubMed 30675918](https://pubmed.ncbi.nlm.nih.gov/30675918/) — CASE score: clinical assessment scale in autoimmune encephalitis used as the model's severity read-out

8. Gabilondo I, Saiz A, Galán L, et al. Analysis of relapses in anti-NMDAR encephalitis. *Neurology.* 2011;77:996-9.
   - [PubMed 21865579](https://pubmed.ncbi.nlm.nih.gov/21865579/) — analysis of relapses: more frequent in patients without tumour and in those not given immunotherapy at first episode

9. Irani SR, Bera K, Waters P, et al. N-methyl-D-aspartate antibody encephalitis: temporal progression of clinical and paraclinical observations in a predominantly non-paraneoplastic disorder of both sexes. *Brain.* 2010;133:1655-67.
   - [PubMed 20511282](https://pubmed.ncbi.nlm.nih.gov/20511282/) — temporal progression of clinical and paraclinical findings in a predominantly non-paraneoplastic cohort of both sexes

10. Armangue T, Spatola M, Vlagea A, et al. Frequency, symptoms, risk factors, and outcomes of autoimmune encephalitis after herpes simplex encephalitis: a prospective observational study and retrospective analysis. *Lancet Neurol.* 2018;17:760-772.
   - [PubMed 30049614](https://pubmed.ncbi.nlm.nih.gov/30049614/) — autoimmune encephalitis after herpes simplex encephalitis: frequency, risk factors and outcome

11. Finke C, Kopp UA, Prüss H, et al. Cognitive deficits following anti-NMDA receptor encephalitis. *J Neurol Neurosurg Psychiatry.* 2012;83:195-8.
   - [PubMed 21933952](https://pubmed.ncbi.nlm.nih.gov/21933952/) — long-term cognitive deficits after anti-NMDAR encephalitis

12. Finke C, Kopp UA, Pajkert A, et al. Structural Hippocampal Damage Following Anti-N-Methyl-D-Aspartate Receptor Encephalitis. *Biol Psychiatry.* 2016;79:727-734.
   - [PubMed 25866294](https://pubmed.ncbi.nlm.nih.gov/25866294/) — structural hippocampal damage after anti-NMDAR encephalitis linked to memory impairment

13. Dalmau J, Graus F. Antibody-Mediated Encephalitis. *N Engl J Med.* 2018;378:840-851.
   - [PubMed 29490181](https://pubmed.ncbi.nlm.nih.gov/29490181/) — review of antibody-mediated encephalitis: antigens, mechanisms and treatment

14. Nosadini M, Eyre M, Molteni E, et al. Use and Safety of Immunotherapeutic Management of N-Methyl-d-Aspartate Receptor Antibody Encephalitis: A Meta-analysis. *JAMA Neurol.* 2021;78:1333-1344.
   - [PubMed 34542573](https://pubmed.ncbi.nlm.nih.gov/34542573/) — *held-out check*: meta-analysis of immunotherapy use and safety; earlier and second-line immunotherapy associated with better outcome

## 2. 항체, 척수강 내 생성과 뇌척수액 바이오마커 (Antibodies, intrathecal synthesis and CSF biomarkers)

15. Gresa-Arribas N, Titulaer MJ, Torrents A, et al. Antibody titres at diagnosis and during follow-up of anti-NMDA receptor encephalitis: a retrospective study. *Lancet Neurol.* 2014;13:167-77.
   - [PubMed 24360484](https://pubmed.ncbi.nlm.nih.gov/24360484/) — **calibration**: median CSF titre 1:614 → 1:76 and serum 1:5460 → 1:1564 over follow-up; higher titres in patients with poor outcome and with teratoma

16. Leypoldt F, Höftberger R, Titulaer MJ, et al. Investigations on CXCL13 in anti-N-methyl-D-aspartate receptor encephalitis: a potential biomarker of treatment response. *JAMA Neurol.* 2015;72:180-6.
   - [PubMed 25436993](https://pubmed.ncbi.nlm.nih.gov/25436993/) — CSF CXCL13 as a marker of intrathecal B-cell activity and treatment response

17. Martinez-Hernandez E, Horvath J, Shiloh-Malawsky Y, et al. Analysis of complement and plasma cells in the brain of patients with anti-NMDAR encephalitis. *Neurology.* 2011;77:589-93.
   - [PubMed 21795662](https://pubmed.ncbi.nlm.nih.gov/21795662/) — plasma cells and B cells in brain tissue with little complement deposition: intrathecal antibody production

18. Kreye J, Wenke NK, Chayka M, et al. Human cerebrospinal fluid monoclonal N-methyl-D-aspartate receptor autoantibodies are sufficient for encephalitis pathogenesis. *Brain.* 2016;139:2641-2652.
   - [PubMed 27543972](https://pubmed.ncbi.nlm.nih.gov/27543972/) — human monoclonal NMDAR antibodies cloned from CSF B cells/plasma cells are sufficient for pathogenesis

19. Malviya M, Barman S, Golombeck KS, et al. NMDAR encephalitis: passive transfer from man to mouse by a recombinant antibody. *Ann Clin Transl Neurol.* 2017;4:768-783.
   - [PubMed 29159189](https://pubmed.ncbi.nlm.nih.gov/29159189/) — passive transfer from patient to mouse with a recombinant human NMDAR antibody

20. Reiber H, Felgenhauer K. Protein transfer at the blood cerebrospinal fluid barrier and the quantitation of the humoral immune response within the central nervous system. *Clin Chim Acta.* 1987;163:319-28.
   - [PubMed 3581475](https://pubmed.ncbi.nlm.nih.gov/3581475/) — blood-CSF barrier protein transfer and quantitation of intrathecal IgG synthesis (normal CSF:serum IgG quotient on the order of 1/400 for passive transfer)

21. Reiber H. Flow rate of cerebrospinal fluid (CSF)--a concept common to normal blood-CSF barrier function and to dysfunction in neurological diseases. *J Neurol Sci.* 1994;122:189-203.
   - [PubMed 8021703](https://pubmed.ncbi.nlm.nih.gov/8021703/) — CSF flow-rate concept of blood-CSF barrier function used for the passive IgG transfer term

22. Kothur K, Wienholt L, Mohammad SS, et al. Utility of CSF Cytokine/Chemokines as Markers of Active Intrathecal Inflammation: Comparison of Demyelinating, Anti-NMDAR and Enteroviral Encephalitis. *PLoS One.* 2016;11:e0161656.
   - [PubMed 27575749](https://pubmed.ncbi.nlm.nih.gov/27575749/) — CSF cytokines/chemokines (incl. IL-6) as markers of intrathecal inflammation in anti-NMDAR encephalitis

23. Desestret V, Chefdeville A, Viaccoz A, et al. CSF IgA NMDAR antibodies are potential biomarkers for teratomas in anti-NMDAR encephalitis. *Neurol Neuroimmunol Neuroinflamm.* 2015;2:e166.
   - [PubMed 26568967](https://pubmed.ncbi.nlm.nih.gov/26568967/) — CSF IgA NMDAR antibodies as potential biomarkers of teratoma

## 3. NMDA 수용체 기전 (NMDAR mechanism)

24. Hughes EG, Peng X, Gleichman AJ, et al. Cellular and synaptic mechanisms of anti-NMDA receptor encephalitis. *J Neurosci.* 2010;30:5866-75.
   - [PubMed 20427647](https://pubmed.ncbi.nlm.nih.gov/20427647/) — **calibration**: titre-dependent, reversible loss of surface NMDAR clusters by antibody cross-linking and internalization

25. Moscato EH, Peng X, Jain A, et al. Acute mechanisms underlying antibody effects in anti-N-methyl-D-aspartate receptor encephalitis. *Ann Neurol.* 2014;76:108-19.
   - [PubMed 24916964](https://pubmed.ncbi.nlm.nih.gov/24916964/) — acute mechanisms: antibody-induced NMDAR internalization within hours and loss of NMDAR currents

26. Planagumà J, Leypoldt F, Mannara F, et al. Human N-methyl D-aspartate receptor antibodies alter memory and behaviour in mice. *Brain.* 2015;138:94-109.
   - [PubMed 25392198](https://pubmed.ncbi.nlm.nih.gov/25392198/) — **calibration**: 14-day intraventricular infusion of patient CSF in mice; memory and behavioural deficits peaked 4 days after infusion stopped and resolved over the following week, paralleling NMDAR clusters

27. Mikasova L, De Rossi P, Bouchet D, et al. Disrupted surface cross-talk between NMDA and Ephrin-B2 receptors in anti-NMDA encephalitis. *Brain.* 2012;135:1606-21.
   - [PubMed 22544902](https://pubmed.ncbi.nlm.nih.gov/22544902/) — antibodies disrupt NMDAR-EphB2 surface interaction and increase NMDAR lateral diffusion

28. Planagumà J, Haselmann H, Mannara F, et al. Ephrin-B2 prevents N-methyl-D-aspartate receptor antibody effects on memory and neuroplasticity. *Ann Neurol.* 2016;80:388-400.
   - [PubMed 27399303](https://pubmed.ncbi.nlm.nih.gov/27399303/) — ephrin-B2 prevents NMDAR antibody effects on memory and synaptic plasticity

29. Huh KH, Wenthold RJ. Turnover analysis of glutamate receptors identifies a rapidly degraded pool of the N-methyl-D-aspartate receptor subunit, NR1, in cultured cerebellar granule cells. *J Biol Chem.* 1999;274:151-7.
   - [PubMed 9867823](https://pubmed.ncbi.nlm.nih.gov/9867823/) — NR1 turnover in neurons: rapidly degraded pool vs stable surface receptor (basis for receptor synthesis/degradation rates)

30. Nakazawa K, Zsiros V, Jiang Z, et al. GABAergic interneuron origin of schizophrenia pathophysiology. *Neuropharmacology.* 2012;62:1574-83.
   - [PubMed 21277876](https://pubmed.ncbi.nlm.nih.gov/21277876/) — NMDAR hypofunction on GABAergic interneurons as a mechanism for psychosis

31. Kehrer C, Maziashvili N, Dugladze T, et al. Altered Excitatory-Inhibitory Balance in the NMDA-Hypofunction Model of Schizophrenia. *Front Mol Neurosci.* 2008;1:6.
   - [PubMed 18946539](https://pubmed.ncbi.nlm.nih.gov/18946539/) — altered excitatory-inhibitory balance in the NMDA-hypofunction model

## 4. 면역치료 근거 (Immunotherapy evidence)

32. Dale RC, Brilot F, Duffy LV, et al. Utility and safety of rituximab in pediatric autoimmune and inflammatory CNS disease. *Neurology.* 2014;83:142-50.
   - [PubMed 24920861](https://pubmed.ncbi.nlm.nih.gov/24920861/) — rituximab utility and safety in paediatric autoimmune/inflammatory CNS disease including anti-NMDAR encephalitis

33. Lee WJ, Lee ST, Byun JI, et al. Rituximab treatment for autoimmune limbic encephalitis in an institutional cohort. *Neurology.* 2016;86:1683-91.
   - [PubMed 27037228](https://pubmed.ncbi.nlm.nih.gov/27037228/) — rituximab in autoimmune encephalitis: institutional cohort; improved mRS and fewer relapses

34. Lee WJ, Lee ST, Moon J, et al. Tocilizumab in Autoimmune Encephalitis Refractory to Rituximab: An Institutional Cohort Study. *Neurotherapeutics.* 2016;13:824-832.
   - [PubMed 27215218](https://pubmed.ncbi.nlm.nih.gov/27215218/) — tocilizumab in autoimmune encephalitis refractory to rituximab

35. Lee WJ, Lee ST, Shin YW, et al. Teratoma Removal, Steroid, IVIG, Rituximab and Tocilizumab (T-SIRT) in Anti-NMDAR Encephalitis. *Neurotherapeutics.* 2021;18:474-487.
   - [PubMed 32880854](https://pubmed.ncbi.nlm.nih.gov/32880854/) — T-SIRT sequence (teratoma removal, steroid, IVIG, rituximab, tocilizumab) in anti-NMDAR encephalitis

36. Scheibe F, Prüss H, Mengel AM, et al. Bortezomib for treatment of therapy-refractory anti-NMDA receptor encephalitis. *Neurology.* 2017;88:366-370.
   - [PubMed 28003505](https://pubmed.ncbi.nlm.nih.gov/28003505/) — bortezomib for therapy-refractory anti-NMDAR encephalitis: plasma-cell-directed therapy

37. Kashyape P, Taylor E, Ng J, et al. Successful treatment of two paediatric cases of anti-NMDA receptor encephalitis with cyclophosphamide: the need for early aggressive immunotherapy in tumour negative paediatric patients. *Eur J Paediatr Neurol.* 2012;16:74-8.
   - [PubMed 21831679](https://pubmed.ncbi.nlm.nih.gov/21831679/) — cyclophosphamide in two paediatric tumour-negative cases: early aggressive immunotherapy

38. Heine J, Ly LT, Lieker I, et al. Immunoadsorption or plasma exchange in the treatment of autoimmune encephalitis: a pilot study. *J Neurol.* 2016;263:2395-2402.
   - [PubMed 27604620](https://pubmed.ncbi.nlm.nih.gov/27604620/) — immunoadsorption or plasma exchange in autoimmune encephalitis: pilot study

39. Zhang Y, Liu G, Jiang M, et al. Efficacy of Therapeutic Plasma Exchange in Patients with Severe Refractory Anti-NMDA Receptor Encephalitis. *Neurotherapeutics.* 2019;16:828-837.
   - [PubMed 30868469](https://pubmed.ncbi.nlm.nih.gov/30868469/) — therapeutic plasma exchange in severe refractory anti-NMDAR encephalitis

40. Abboud H, Probasco JC, Irani S, et al. Autoimmune encephalitis: proposed best practice recommendations for diagnosis and acute management. *J Neurol Neurosurg Psychiatry.* 2021;92:757-768.
   - [PubMed 33649022](https://pubmed.ncbi.nlm.nih.gov/33649022/) — proposed best-practice recommendations for diagnosis and acute management of autoimmune encephalitis

## 5. 약물 약동학과 형질세포 생물학 (Drug PK and plasma-cell biology)

41. Derendorf H, Möllmann H, Rohdewald P, et al. Kinetics of methylprednisolone and its hemisuccinate ester. *Clin Pharmacol Ther.* 1985;37:502-7.
   - [PubMed 3886255](https://pubmed.ncbi.nlm.nih.gov/3886255/) — **PK**: IV methylprednisolone and its hemisuccinate ester; clearance and half-life of the pulse-dose regimen

42. Ng CM, Bruno R, Combs D, et al. Population pharmacokinetics of rituximab (anti-CD20 monoclonal antibody) in rheumatoid arthritis patients during a phase II clinical trial. *J Clin Pharmacol.* 2005;45:792-801.
   - [PubMed 15951469](https://pubmed.ncbi.nlm.nih.gov/15951469/) — **PK**: rituximab population PK (two-compartment, clearance and half-life) in rheumatoid arthritis

43. Müller C, Murawski N, Wiesen MH, et al. The role of sex and weight on rituximab clearance and serum elimination half-life in elderly patients with DLBCL. *Blood.* 2012;119:3276-84.
   - [PubMed 22337718](https://pubmed.ncbi.nlm.nih.gov/22337718/) — **PK**: sex and weight effects on rituximab clearance and elimination half-life

44. Leandro MJ, Cambridge G, Ehrenstein MR, et al. Reconstitution of peripheral blood B cells after depletion with rituximab in patients with rheumatoid arthritis. *Arthritis Rheum.* 2006;54:613-20.
   - [PubMed 16447239](https://pubmed.ncbi.nlm.nih.gov/16447239/) — **PK**: peripheral B-cell reconstitution after rituximab depletion (time to repopulation)

45. Koleba T, Ensom MH. Pharmacokinetics of intravenous immunoglobulin: a systematic review. *Pharmacotherapy.* 2006;26:813-27.
   - [PubMed 16716135](https://pubmed.ncbi.nlm.nih.gov/16716135/) — **PK**: systematic review of IVIG pharmacokinetics (IgG half-life and dose-normalised exposure)

46. Junghans RP, Anderson CL. The protection receptor for IgG catabolism is the beta2-microglobulin-containing neonatal intestinal transport receptor. *Proc Natl Acad Sci U S A.* 1996;93:5512-6.
   - [PubMed 8643606](https://pubmed.ncbi.nlm.nih.gov/8643606/) — **PK**: FcRn as the IgG protection receptor; basis for saturable IgG catabolism under IVIG

47. Roopenian DC, Akilesh S. FcRn: the neonatal Fc receptor comes of age. *Nat Rev Immunol.* 2007;7:715-25.
   - [PubMed 17703228](https://pubmed.ncbi.nlm.nih.gov/17703228/) — FcRn review: IgG half-life and albumin/IgG recycling

48. Padmanabhan A, Connelly-Smith L, Aqui N, et al. Guidelines on the Use of Therapeutic Apheresis in Clinical Practice - Evidence-Based Approach from the Writing Committee of the American Society for Apheresis: The Eighth Special Issue. *J Clin Apher.* 2019;34:171-354.
   - [PubMed 31180581](https://pubmed.ncbi.nlm.nih.gov/31180581/) — ASFA evidence-based guidelines: apheresis indication category for anti-NMDAR encephalitis and standard TPE regimens

49. Kaplan AA. Therapeutic plasma exchange: a technical and operational review. *J Clin Apher.* 2013;28:3-10.
   - [PubMed 23420589](https://pubmed.ncbi.nlm.nih.gov/23420589/) — **PK**: technical review of therapeutic plasma exchange: first-order removal per plasma volume exchanged and IgG redistribution

50. Frey N, Grange S, Woodworth T. Population pharmacokinetic analysis of tocilizumab in patients with rheumatoid arthritis. *J Clin Pharmacol.* 2010;50:754-66.
   - [PubMed 20097931](https://pubmed.ncbi.nlm.nih.gov/20097931/) — **PK**: tocilizumab population PK with non-linear (target-mediated) clearance

51. Gibiansky L, Frey N. Linking interleukin-6 receptor blockade with tocilizumab and its hematological effects using a modeling approach. *J Pharmacokinet Pharmacodyn.* 2012;39:5-16.
   - [PubMed 22101760](https://pubmed.ncbi.nlm.nih.gov/22101760/) — **PK**: tocilizumab IL-6R blockade linked to haematological effects (PK/PD model)

52. de Jonge ME, Huitema AD, Rodenhuis S, et al. Clinical pharmacokinetics of cyclophosphamide. *Clin Pharmacokinet.* 2005;44:1135-64.
   - [PubMed 16231966](https://pubmed.ncbi.nlm.nih.gov/16231966/) — **PK**: clinical pharmacokinetics of cyclophosphamide and 4-hydroxycyclophosphamide

53. Reece DE, Sullivan D, Lonial S, et al. Pharmacokinetic and pharmacodynamic study of two doses of bortezomib in patients with relapsed multiple myeloma. *Cancer Chemother Pharmacol.* 2011;67:57-67.
   - [PubMed 20306195](https://pubmed.ncbi.nlm.nih.gov/20306195/) — **PK**: bortezomib PK/PD (proteasome inhibition) at two doses

54. Radbruch A, Muehlinghaus G, Luger EO, et al. Competence and competition: the challenge of becoming a long-lived plasma cell. *Nat Rev Immunol.* 2006;6:741-50.
   - [PubMed 16977339](https://pubmed.ncbi.nlm.nih.gov/16977339/) — long-lived plasma cell niches and survival (CD20-negative, rituximab-resistant compartment)

55. Hiepe F, Dörner T, Hauser AE, et al. Long-lived autoreactive plasma cells drive persistent autoimmune inflammation. *Nat Rev Rheumatol.* 2011;7:170-8.
   - [PubMed 21283146](https://pubmed.ncbi.nlm.nih.gov/21283146/) — long-lived autoreactive plasma cells drive persistent autoimmunity and resist conventional immunosuppression

## 6. 기형종과 유발요인 (Teratoma and triggers)

56. Chefdeville A, Treilleux I, Mayeur ME, et al. Immunopathological characterization of ovarian teratomas associated with anti-N-methyl-D-aspartate receptor encephalitis. *Acta Neuropathol Commun.* 2019;7:38.
   - [PubMed 30857565](https://pubmed.ncbi.nlm.nih.gov/30857565/) — immunopathology of ovarian teratomas: NMDAR-expressing neuroglial tissue with lymphoid infiltrates and germinal centres

57. Dabner M, McCluggage WG, Bundell C, et al. Ovarian teratoma associated with anti-N-methyl D-aspartate receptor encephalitis: a report of 5 cases documenting prominent intratumoral lymphoid infiltrates. *Int J Gynecol Pathol.* 2012;31:429-37.
   - [PubMed 22833082](https://pubmed.ncbi.nlm.nih.gov/22833082/) — ovarian teratomas with prominent intratumoral lymphoid infiltrates

58. Armangue T, Leypoldt F, Málaga I, et al. Herpes simplex virus encephalitis is a trigger of brain autoimmunity. *Ann Neurol.* 2014;75:317-23.
   - [PubMed 24318406](https://pubmed.ncbi.nlm.nih.gov/24318406/) — herpes simplex virus encephalitis as a trigger of NMDAR autoimmunity

59. Prüss H, Finke C, Höltje M, et al. N-methyl-D-aspartate receptor antibodies in herpes simplex encephalitis. *Ann Neurol.* 2012;72:902-11.
   - [PubMed 23280840](https://pubmed.ncbi.nlm.nih.gov/23280840/) — NMDAR antibodies in herpes simplex encephalitis

---

**59 references, all verified against PubMed on 2026-12-12.**
