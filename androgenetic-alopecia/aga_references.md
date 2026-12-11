# 남성형·여성형 탈모 (Androgenetic Alopecia) — 참고문헌

이 QSP 모델(기계론적 지도 · mrgsolve ODE · Shiny 앱)의 근거가 된 문헌 목록입니다.
**모든 PMID는 NCBI E-utilities로 조회하여 제목이 일치하는지 확인했습니다 (2026-12-11 재검증: 78/78, `scripts/validate_refs.py`).** 모델의 수치 보정에 직접 사용된 문헌은 ★로 표시했습니다.

---

## 1. 분류 · 역학 · 자연경과 (Classification, epidemiology, natural history)

1. Hamilton JB. Patterned loss of hair in man; types and incidence. *Ann N Y Acad Sci* 1951. — [PMID 14819896](https://pubmed.ncbi.nlm.nih.gov/14819896/)
2. Norwood OT. Male pattern baldness: classification and incidence. *South Med J* 1975. — [PMID 1188424](https://pubmed.ncbi.nlm.nih.gov/1188424/)
3. Ludwig E. Classification of the types of androgenetic alopecia (common baldness) occurring in the female sex. *Br J Dermatol* 1977. — [PMID 921894](https://pubmed.ncbi.nlm.nih.gov/921894/)
4. Sinclair R. Hair loss in women: medical and cosmetic approaches to increase scalp hair fullness. *Br J Dermatol* 2011. — [PMID 22171680](https://pubmed.ncbi.nlm.nih.gov/22171680/)
5. Cash TF. The psychosocial consequences of androgenetic alopecia: a review of the research literature. *Br J Dermatol* 1999. — [PMID 10583042](https://pubmed.ncbi.nlm.nih.gov/10583042/)
6. Ho CH, Sood T, Zito PM. Androgenetic Alopecia. *StatPearls*. — [PMID 28613674](https://pubmed.ncbi.nlm.nih.gov/28613674/)
7. Courtois M, Loussouarn G, Hourseau C, Grollier JF. Ageing and hair cycles. *Br J Dermatol* 1995. — [PMID 7756156](https://pubmed.ncbi.nlm.nih.gov/7756156/)
8. Ustuner ET. Baldness may be caused by the weight of the scalp: gravity as a proposed mechanism for hair loss. *Med Hypotheses* 2008. — [PMID 18667278](https://pubmed.ncbi.nlm.nih.gov/18667278/) *(모델이 채택하지 않은 대안 가설. 반증 대상으로 기재)*

## 2. 유전 (Genetics — 모델의 `GS` 파라미터)

9. Richards JB, et al. Male-pattern baldness susceptibility locus at 20p11. *Nat Genet* 2008. — [PMID 18849991](https://pubmed.ncbi.nlm.nih.gov/18849991/)
10. Cobb JE, et al. Evidence for two independent functional variants for androgenetic alopecia around the androgen receptor gene. *Exp Dermatol* 2010. — [PMID 21073542](https://pubmed.ncbi.nlm.nih.gov/21073542/)
11. Heilmann-Heimbach S, et al. Meta-analysis identifies novel risk loci and yields systematic insights into the biology of male-pattern baldness. *Nat Commun* 2017. — [PMID 28272467](https://pubmed.ncbi.nlm.nih.gov/28272467/)
12. Sawaya ME, Shalita AR. Androgen receptor polymorphisms (CAG repeat lengths) in androgenetic alopecia, hirsutism, and acne. *J Cutan Med Surg* 1998. — [PMID 9677254](https://pubmed.ncbi.nlm.nih.gov/9677254/)

## 3. 안드로겐 대사와 5α-환원효소 (Androgen metabolism, 5AR isozymes)

13. ★ Thigpen AE, et al. Tissue distribution and ontogeny of steroid 5α-reductase isozyme expression. *J Clin Invest* 1993. — [PMID 7688765](https://pubmed.ncbi.nlm.nih.gov/7688765/) — 모델의 `W_T1_LOC 0.30 / W_T2_LOC 0.70` 근거
14. ★ Sawaya ME, Price VH. Different levels of 5α-reductase type I and II, aromatase, and androgen receptor in hair follicles of women and men with androgenetic alopecia. *J Invest Dermatol* 1997. — [PMID 9284093](https://pubmed.ncbi.nlm.nih.gov/9284093/) — 여성 arm의 `LOC5AR 0.30`, `AROM 1.6`
15. Chen W, Zouboulis CC, et al. Cutaneous androgen metabolism: basic research and clinical perspectives. *J Invest Dermatol* 2002. — [PMID 12445184](https://pubmed.ncbi.nlm.nih.gov/12445184/)
16. Deplewski D, Rosenfield RL. Role of hormones in pilosebaceous unit development. *Endocr Rev* 2000. — [PMID 10950157](https://pubmed.ncbi.nlm.nih.gov/10950157/)
17. Randall VA. The hair follicle: a paradoxical androgen target organ. *Horm Res* 2000. — [PMID 11595812](https://pubmed.ncbi.nlm.nih.gov/11595812/)
18. Randall VA, et al. Androgen action in cultured dermal papilla cells from human hair follicles. *Skin Pharmacol* 1994. — [PMID 8003318](https://pubmed.ncbi.nlm.nih.gov/8003318/)
19. Hibberts NA, Howell AE, Randall VA. Balding hair follicle dermal papilla cells contain higher levels of androgen receptors than those from non-balding scalp. *J Endocrinol* 1998. — [PMID 9496234](https://pubmed.ncbi.nlm.nih.gov/9496234/)
20. Ryu HK, et al. Evaluation of androgens in the scalp hair and plasma of patients with male-pattern baldness before and after finasteride administration. *Br J Dermatol* 2006. — [PMID 16536818](https://pubmed.ncbi.nlm.nih.gov/16536818/)
21. ★ Dallob AL, et al. The effect of finasteride, a 5α-reductase inhibitor, on scalp skin testosterone and dihydrotestosterone concentrations. *J Clin Endocrinol Metab* 1994. — [PMID 8077349](https://pubmed.ncbi.nlm.nih.gov/8077349/)

## 4. 모낭 주기 생물학 (Hair cycle biology — 모델의 15개 모낭 구획)

22. Cotsarelis G, Sun TT, Lavker RM. Label-retaining cells reside in the bulge area of pilosebaceous unit. *Cell* 1990. — [PMID 2364430](https://pubmed.ncbi.nlm.nih.gov/2364430/)
23. Plikus MV, et al. Analyses of regenerative wave patterns in adult hair follicle populations. *Int J Dev Biol* 2009. — [PMID 19378257](https://pubmed.ncbi.nlm.nih.gov/19378257/)
24. ★ Whiting DA. Diagnostic and predictive value of horizontal sections of scalp biopsy specimens in male pattern androgenetic alopecia. *J Am Acad Dermatol* 1993. — [PMID 8496421](https://pubmed.ncbi.nlm.nih.gov/8496421/) — 모낭 총수·소형화 분포
25. ★ Whiting DA. Possible mechanisms of miniaturization during androgenetic alopecia or pattern hair loss. *J Am Acad Dermatol* 2001. — [PMID 11511857](https://pubmed.ncbi.nlm.nih.gov/11511857/) — 모델의 "래칫" 구조의 직접적 근거
26. Guarrera M, Rebora A. Kenogen in female androgenetic alopecia. A longitudinal study. *Dermatology* 2005. — [PMID 15604539](https://pubmed.ncbi.nlm.nih.gov/15604539/)
27. ★ Van Neste D, et al. Finasteride increases anagen hair in men with androgenetic alopecia. *Br J Dermatol* 2000. — [PMID 11069460](https://pubmed.ncbi.nlm.nih.gov/11069460/) — 성장기 비율 변화 = 모델의 `T_A` 항
28. Philpott MP, et al. Cultured human hair follicles and growth factors. *J Invest Dermatol* 1995. — [PMID 7738396](https://pubmed.ncbi.nlm.nih.gov/7738396/)

## 5. 모유두 파라크린 신호 (Dermal papilla paracrine signalling)

29. ★ Kwack MH, et al. Dihydrotestosterone-inducible dickkopf 1 from balding dermal papilla cells causes apoptosis in follicular keratinocytes. *J Invest Dermatol* 2008. — [PMID 17657240](https://pubmed.ncbi.nlm.nih.gov/17657240/) — 모델의 `DKK1` 상태
30. Inui S, Itami S. Molecular basis of androgenetic alopecia: from androgen to paracrine mediators through dermal papilla. *J Dermatol Sci* 2011. — [PMID 21167691](https://pubmed.ncbi.nlm.nih.gov/21167691/)
31. Hibino T, Nishiyama T. Role of TGF-β2 in the human hair cycle. *J Dermatol Sci* 2004. — [PMID 15194142](https://pubmed.ncbi.nlm.nih.gov/15194142/)
32. Upton JH, et al. Oxidative stress-associated senescence in dermal papilla cells of men with androgenetic alopecia. *J Invest Dermatol* 2015. — [PMID 25647436](https://pubmed.ncbi.nlm.nih.gov/25647436/)
33. Trüeb RM. Oxidative stress and its impact on skin, scalp and hair. *Int J Cosmet Sci* 2021. — [PMID 34424547](https://pubmed.ncbi.nlm.nih.gov/34424547/)
34. Jaworsky C, Kligman AM, Murphy GF. Characterization of inflammatory infiltrates in male pattern alopecia. *Br J Dermatol* 1992. — [PMID 1390168](https://pubmed.ncbi.nlm.nih.gov/1390168/)

## 6. 프로스타글란딘 축 (Prostaglandin arm — `PGD2`, `SETI`)

35. ★ Garza LA, et al. Prostaglandin D2 inhibits hair growth and is elevated in bald scalp of men with androgenetic alopecia. *Sci Transl Med* 2012. — [PMID 22440736](https://pubmed.ncbi.nlm.nih.gov/22440736/) — `PGD_GAIN 0.45`
36. Nieves A, Garza LA. Does prostaglandin D2 hold the cure to male pattern baldness? *Exp Dermatol* 2014. — [PMID 24521203](https://pubmed.ncbi.nlm.nih.gov/24521203/)
37. Khidhir KG, et al. The prostamide-related glaucoma therapy, bimatoprost, offers a novel approach for treating scalp alopecias. *FASEB J* 2013. — [PMID 23104985](https://pubmed.ncbi.nlm.nih.gov/23104985/)
38. Santos Z, Avci P, Hamblin MR. Drug discovery for alopecia: gone today, hair tomorrow. *Expert Opin Drug Discov* 2015. — [PMID 25662177](https://pubmed.ncbi.nlm.nih.gov/25662177/)

## 7. 피나스테리드 — 작용기전과 PK (Finasteride mechanism and pharmacokinetics)

39. ★ Faller B, Farley D, Nick H. Finasteride: a slow-binding 5α-reductase inhibitor. *Biochemistry* 1993. — [PMID 8389191](https://pubmed.ncbi.nlm.nih.gov/8389191/) — 모델의 준비가역적 포획(`KDISS 30 d`)의 직접 근거
40. ★ Steiner JF. Clinical pharmacokinetics and pharmacodynamics of finasteride. *Clin Pharmacokinet* 1996. — [PMID 8846625](https://pubmed.ncbi.nlm.nih.gov/8846625/) — `FIN_KE`, `FIN_V`, `FIN_F`
41. ★ **Drake L, et al. The effects of finasteride on scalp skin and serum androgen levels in men with androgenetic alopecia. *J Am Acad Dermatol* 1999.** — [PMID 10495374](https://pubmed.ncbi.nlm.nih.gov/10495374/) — **모델 용량-반응 보정의 1차 표적**: 두피 DHT −14.9 / −61.6 / −56.5 / −64.1 / −69.4%, 혈청 DHT −49.5 / −68.6 / −71.4 / −72.2% (0.01–5 mg)
42. ★ Roberts JL, et al. Clinical dose ranging studies with finasteride, a type 2 5α-reductase inhibitor, in men with male pattern hair loss. *J Am Acad Dermatol* 1999. — [PMID 10495375](https://pubmed.ncbi.nlm.nih.gov/10495375/)

## 8. 피나스테리드 — 임상시험 (Finasteride clinical trials)

43. ★ **Kaufman KD, et al. Finasteride in the treatment of men with androgenetic alopecia. Finasteride Male Pattern Hair Loss Study Group. *J Am Acad Dermatol* 1998.** — [PMID 9777765](https://pubmed.ncbi.nlm.nih.gov/9777765/) — **모델 임상 종점 보정의 1차 표적**: n=1553, 기저 876 hairs / 5.1 cm², 위약 대비 +107(1년) · +138(2년)
44. Leyden J, et al. Finasteride in the treatment of men with frontal male pattern hair loss. *J Am Acad Dermatol* 1999. — [PMID 10365924](https://pubmed.ncbi.nlm.nih.gov/10365924/)
45. ★ Price VH, et al. Changes in hair weight in men with androgenetic alopecia after treatment with finasteride (1 mg daily): three- and 4-year results. *J Am Acad Dermatol* 2006. — [PMID 16781295](https://pubmed.ncbi.nlm.nih.gov/16781295/) — 모발 **무게** 종점 = 모델의 `HMI`(d² 가중)
46. Kaufman KD, et al. Long-term treatment with finasteride 1 mg decreases the likelihood of developing further visible hair loss. *Eur J Dermatol* 2008. — [PMID 18573712](https://pubmed.ncbi.nlm.nih.gov/18573712/)
47. Olsen EA, et al. Global photographic assessment of men aged 18 to 60 years with male pattern hair loss receiving finasteride 1 mg or placebo. *J Am Acad Dermatol* 2012. — [PMID 22325459](https://pubmed.ncbi.nlm.nih.gov/22325459/)
48. Shapiro J, Kaufman KD. Use of finasteride in the treatment of men with androgenetic alopecia. *J Investig Dermatol Symp Proc* 2003. — [PMID 12894990](https://pubmed.ncbi.nlm.nih.gov/12894990/)
49. Sato A, Takeda A. Evaluation of efficacy and safety of finasteride 1 mg in 3177 Japanese men with androgenetic alopecia. *J Dermatol* 2012. — [PMID 21980923](https://pubmed.ncbi.nlm.nih.gov/21980923/)
50. ★ Price VH, et al. Lack of efficacy of finasteride in postmenopausal women with androgenetic alopecia. *J Am Acad Dermatol* 2000. — [PMID 11050579](https://pubmed.ncbi.nlm.nih.gov/11050579/) — 여성 arm의 `ARIND` 도입 근거

## 9. 두타스테리드 (Dutasteride)

51. ★ Clark RV, et al. Marked suppression of dihydrotestosterone in men with benign prostatic hyperplasia by dutasteride, a dual 5α-reductase inhibitor. *J Clin Endocrinol Metab* 2004. — [PMID 15126539](https://pubmed.ncbi.nlm.nih.gov/15126539/) — 혈청 DHT ~−94%, `KON_DUT1/2`
52. ★ **Gubelin Harcha W, et al. A randomized, active- and placebo-controlled study of the efficacy and safety of different doses of dutasteride versus placebo and finasteride in the treatment of male subjects with androgenetic alopecia. *J Am Acad Dermatol* 2014.** — [PMID 24411083](https://pubmed.ncbi.nlm.nih.gov/24411083/) — 24주 두타스테리드 0.5 mg > 피나스테리드 1 mg (p=0.003)

## 10. 미녹시딜 — 기전과 PK (Minoxidil mechanism and pharmacokinetics)

53. ★ Buhl AE, Waldon DJ, et al. Minoxidil sulfate is the active metabolite that stimulates hair follicles. *J Invest Dermatol* 1990. — [PMID 2230218](https://pubmed.ncbi.nlm.nih.gov/2230218/) — 모델이 `MXSF`를 활성종으로 두는 근거
54. ★ Baker CA, et al. Minoxidil sulfation in the hair follicle. *Skin Pharmacol* 1994. — [PMID 7946376](https://pubmed.ncbi.nlm.nih.gov/7946376/) — 모낭 SULT1A1
55. ★ Goren A, et al. Clinical utility and validity of minoxidil response testing in androgenetic alopecia. *Dermatol Ther* 2015. — [PMID 25112173](https://pubmed.ncbi.nlm.nih.gov/25112173/) — 반응군/비반응군 분리(`SULT` 2.0 vs 0.25)
56. Messenger AG, Rundegren J. Minoxidil: mechanisms of action on hair growth. *Br J Dermatol* 2004. — [PMID 14996087](https://pubmed.ncbi.nlm.nih.gov/14996087/)
57. ★ Ferry JJ, et al. Relationship between contact time of applied dose and percutaneous absorption of minoxidil from a topical solution. *J Pharm Sci* 1990. — [PMID 2395092](https://pubmed.ncbi.nlm.nih.gov/2395092/) — 국소 미녹시딜 전신 흡수 ~1%(`MX_KSYS`)
58. Suchonwanit P, Thammarucha S, Leerunyakul K. Minoxidil and its use in hair disorders: a review. *Drug Des Devel Ther* 2019. — [PMID 31496654](https://pubmed.ncbi.nlm.nih.gov/31496654/)

## 11. 미녹시딜 — 임상시험 (Minoxidil clinical trials)

59. Olsen EA, Weiner MS, et al. Topical minoxidil in early male pattern baldness. *J Am Acad Dermatol* 1985. — [PMID 3900155](https://pubmed.ncbi.nlm.nih.gov/3900155/)
60. ★ **Olsen EA, et al. A randomized clinical trial of 5% topical minoxidil versus 2% topical minoxidil and placebo in the treatment of androgenetic alopecia in men. *J Am Acad Dermatol* 2002.** — [PMID 12196747](https://pubmed.ncbi.nlm.nih.gov/12196747/) — n=393, 48주, 5% > 2% > 위약
61. Blume-Peytavi U, et al. Efficacy and safety of once-daily minoxidil foam 5% versus twice-daily minoxidil solution 2% in female pattern hair loss. *J Drugs Dermatol* 2016. — [PMID 27391640](https://pubmed.ncbi.nlm.nih.gov/27391640/)
62. Randolph M, Tosti A. Oral minoxidil treatment for hair loss: a review of efficacy and safety. *J Am Acad Dermatol* 2021. — [PMID 32622136](https://pubmed.ncbi.nlm.nih.gov/32622136/)
63. ★ Vañó-Galván S, et al. Safety of low-dose oral minoxidil for hair loss: a multicenter study of 1404 patients. *J Am Acad Dermatol* 2021. — [PMID 33639244](https://pubmed.ncbi.nlm.nih.gov/33639244/) — 다모증·부종 빈도 = 모델의 `HTR`, `MAP`
64. Jimenez-Cauhe J, et al. Safety of low-dose oral minoxidil treatment for hair loss: a systematic review and pooled-analysis of individual patient data. *Dermatol Ther* 2020. — [PMID 32757405](https://pubmed.ncbi.nlm.nih.gov/32757405/)

## 12. 국소 피나스테리드 · 병용요법 (Topical finasteride, combinations)

65. ★ Piraccini BM, et al. Efficacy and safety of topical finasteride spray solution for male androgenetic alopecia: a phase III, randomized, controlled clinical study. *J Eur Acad Dermatol Venereol* 2022. — [PMID 34634163](https://pubmed.ncbi.nlm.nih.gov/34634163/) — 0.25% 국소, 혈청 DHT 억제가 경구보다 훨씬 얕음
66. Gupta AK, et al. Relative efficacy of minoxidil and the 5-α reductase inhibitors in androgenetic alopecia treatment of male patients: a network meta-analysis. *JAMA Dermatol* 2022. — [PMID 35107565](https://pubmed.ncbi.nlm.nih.gov/35107565/)
67. Adil A, Godwin M. The effectiveness of treatments for androgenetic alopecia: a systematic review and meta-analysis. *J Am Acad Dermatol* 2017. — [PMID 28396101](https://pubmed.ncbi.nlm.nih.gov/28396101/)
68. Rossi A, et al. Multi-therapies in androgenetic alopecia: review and clinical experiences. *Dermatol Ther* 2016. — [PMID 27424565](https://pubmed.ncbi.nlm.nih.gov/27424565/)
69. Piérard-Franchimont C, et al. Ketoconazole shampoo: effect of long-term use in androgenic alopecia. *Dermatology* 1998. — [PMID 9669136](https://pubmed.ncbi.nlm.nih.gov/9669136/)

## 13. 여성형 탈모 (Female pattern hair loss)

70. Fabbrocini G, et al. Female pattern hair loss: a clinical, pathophysiologic, and therapeutic review. *Int J Womens Dermatol* 2018. — [PMID 30627618](https://pubmed.ncbi.nlm.nih.gov/30627618/)
71. Sinclair R, Wewerinke M, Jolley D. Treatment of female pattern hair loss with oral antiandrogens. *Br J Dermatol* 2005. — [PMID 15787815](https://pubmed.ncbi.nlm.nih.gov/15787815/)
72. Hoedemaker C, Sinclair R. Treatment of female pattern hair loss with a combination of spironolactone and minoxidil. *Australas J Dermatol* 2007. — [PMID 17222303](https://pubmed.ncbi.nlm.nih.gov/17222303/)

## 14. 안전성 (Safety)

73. Irwig MS, Kolukula S. Persistent sexual side effects of finasteride for male pattern hair loss. *J Sex Med* 2011. — [PMID 21418145](https://pubmed.ncbi.nlm.nih.gov/21418145/)
74. ★ D'Amico AV, Roehrborn CG. Effect of 1 mg/day finasteride on concentrations of serum prostate-specific antigen in men with androgenic alopecia: a randomised controlled trial. *Lancet Oncol* 2007. — [PMID 17196507](https://pubmed.ncbi.nlm.nih.gov/17196507/) — PSA −40 % / −50 % at 48 wk (v2 held-out check)

## 15. v2 검증에서 추가된 보정 문헌 (Added in the 2026-12-11 validation)

75. ★ Gardiner P, et al. Spironolactone metabolism: steady-state serum levels of the sulfur-containing metabolites. *J Clin Pharmacol* 1989. — [PMID 2723123](https://pubmed.ncbi.nlm.nih.gov/2723123/) — canrenone AUC0-24,ss 2173 ng·h/mL → `SPI_V` 780 L
76. ★ Olsen EA, et al. The importance of dual 5α-reductase inhibition in the treatment of male pattern hair loss: results of a randomized placebo-controlled study of dutasteride versus finasteride. *J Am Acad Dermatol* 2006. — [PMID 17110217](https://pubmed.ncbi.nlm.nih.gov/17110217/) — dutasteride scalp DHT (held-out)
77. ★ Lucky AW, et al. A randomized, placebo-controlled trial of 5% and 2% topical minoxidil solutions in the treatment of female pattern hair loss. *J Am Acad Dermatol* 2004. — [PMID 15034503](https://pubmed.ncbi.nlm.nih.gov/15034503/) — FPHL minoxidil > placebo (held-out)
78. Finasteride Male Pattern Hair Loss Study Group. Long-term (5-year) multinational experience with finasteride 1 mg in the treatment of men with androgenetic alopecia. *Eur J Dermatol* 2002. — [PMID 11809594](https://pubmed.ncbi.nlm.nih.gov/11809594/) — durable 5-year benefit, progressive placebo loss (qualitative)


---

## 모델 보정·검증 표적 (v2, 2026-12-11) · Calibration and validation targets

전체 51개 항목과 모델값은 `aga_calibration.csv`에 있습니다 (`main_aga()`가 생성). 주요 항목:

| 표적 | 출처 (PMID) | 관측값 | v2 모델 | 종류 |
|---|---|---|---|---|
| 피나스테리드 1 mg − 위약, 1년 (5.1 cm²) | Kaufman 1998 (9777765) | +107 | +95 | fitted |
| 피나스테리드 1 mg − 위약, 2년 | Kaufman 1998 | +138 | +147 | fitted |
| 위약 / 피나스테리드 192주 모발수 변화 | Price 2006 (16781295) | −13.0 % / +7.2 % | −15.7 % / +9.1 % | fitted |
| 피나스테리드 − 위약 모발 무게, 192주 | Price 2006 | +46.0 % | +63.3 % (miss) | held-out |
| 48주 총 모발수 순증가 | Van Neste 2000 (11069460) | +8.3 % | +10.2 % | held-out |
| 두피 DHT, 1 mg, 42일 (위약 −13 % 보정) | Drake 1999 (10495374) | −58.7 % | −63.6 % | fitted |
| 혈청 DHT, 0.05 / 0.2 / 1 / 5 mg | Drake 1999 | −49.5 / −68.6 / −71.4 / −72.2 % | −47.5 / −63.4 / −70.6 / −75.0 % | 1 mg fitted, 나머지 held-out |
| 혈청 DHT, 두타스테리드 0.5 mg 24주 | Clark 2004 (15126539) | −94.7 % | −97.6 % | held-out |
| 두타스테리드 − 피나스테리드, 24주 | Gupta 2022 NMA (35107565) | 7.1/cm² (×5.07 = 36) | +25 (miss, CI 26–47) | fitted |
| 국소/경구 피나스테리드 혈청 DHT 감소비 | Piraccini 2022 (34634163) | 34.5/55.6 = 0.62 | 0.62 | fitted |
| 국소 미녹시딜 5 % / 2 % 효과비, 48주 | Olsen 2002 (12196747) | 1.45 | 1.36 | fitted |
| 경구 미녹시딜 5 mg / 피나스테리드, 24주 | Gupta 2022 NMA | ≈1 | 1.00 | fitted |
| PSA, 피나스테리드 1 mg 48주 | D'Amico 2007 (17196507) | ×0.50–0.60 | ×0.57 | held-out |
| 폐경 후 FPHL 피나스테리드 − 위약 | Price 2000 (11050579) | 차이 없음 | +6 | held-out |
| 카레논 Cavg,ss (100 mg/d) | Gardiner 1989 (2723123) | 90.5 ng/mL | 91.6 | fitted |

### 모델이 문헌과 어긋나는 지점 (v2)

| 항목 | 문헌 | 모델 | 설명 |
|---|---|---|---|
| 두타스테리드 두피 DHT | −51 ~ −79 % | −91.7 % | 두피 5AR-비의존 경로(`W_ALT` 6 %)가 작다. v1부터 알려진 불일치. |
| 피나스테리드 0.01 / 0.05 mg 두피 DHT | −2.2 / −55.9 % (위약 보정) | −18.2 / −43.0 % | 질량작용 결합으로는 이 급격한 용량반응을 재현할 수 없다. |
| 말단모:연모 비율 | 1.7 (Whiting 1993 생검) | 6.7 | 모델의 연모 풀(132개)이 작다. Kaufman 대상자는 경증~중등도 정수리 탈모. |
| 휴지기(비성장기) 비율 | 38–40 % (phototrichogram) | 29.6 % | 사진 측정은 성장 지연 모발도 비성장기로 센다. |
| 모발 무게 순효과 | +46 % | +63 % | 무게/모발수 비(2.56 vs 2.27)는 범위 내. |
| 두타스테리드 − 피나스테리드 | +36 | +25 | 24주에는 두 약 모두 같은 회복 상한에 가깝다. |
