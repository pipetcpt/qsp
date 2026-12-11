# Alport Syndrome (알포트 증후군, AS) — QSP Model

> Integrated Quantitative Systems Pharmacology model linking COL4A3/A4/A5
> genotype-dependent type-IV collagen network failure (defective α-chain
> folding/ER retention, absent α3α4α5(IV) GBM network, mechanically inferior
> compensatory α1α2(IV) network) to glomerular basement membrane (GBM)
> structural progression (thinning → lamellation/basket-weave splitting →
> segmental/global glomerulosclerosis), podocyte foot-process effacement and
> apoptosis, proteinuria/hematuria, compensatory hyperfiltration and RAAS/
> endothelin-1-driven glomerular hypertension, and a TGF-β1/CTGF/miR-21
> fibrotic cascade culminating in progressive eGFR decline and ESRD — coupled
> to cochlear (progressive sensorineural hearing loss) and ocular (anterior
> lenticonus, dot-and-fleck retinopathy) basement-membrane phenotypes, and to
> RAAS blockade (ramipril/losartan), sparsentan (dual ETA/AT1 antagonist),
> bardoxolone methyl (Nrf2 activator), lademirsen (anti-miR-21 antisense
> oligonucleotide), dapagliflozin (SGLT2 inhibitor), and finerenone
> (nonsteroidal mineralocorticoid receptor antagonist) PK/PD.

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`alp_qsp_model.dot`](alp_qsp_model.dot) |
| 🖼️ Map (SVG)             | [`alp_qsp_model.svg`](alp_qsp_model.svg) |
| 🖼️ Map (PNG, 150 dpi)    | [`alp_qsp_model.png`](alp_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`alp_mrgsolve_model.R`](alp_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`alp_shiny_app.R`](alp_shiny_app.R) |
| 📚 References (55, verified) | [`alp_references.md`](alp_references.md) |
| ✅ Validation report      | [`alp_validation_report.md`](alp_validation_report.md) · [`alp_calibration.csv`](alp_calibration.csv) · [`alp_validation_output.txt`](alp_validation_output.txt) |

---

## 1. 질환 개요 (Disease in one paragraph)

알포트 증후군은 IV형 콜라겐 α3, α4, α5 사슬을 코딩하는 **COL4A5**(Xq22.3,
X연관, 전체의 ~80%), **COL4A3/COL4A4**(2q36.3, 상염색체) 유전자의 변이로
발생하는 유전성 사구체기저막(GBM) 질환이다. 결함이 있는 α사슬은 소포체에서
삼중나선 형성에 실패해 ERAD로 분해되며, 그 결과 성숙한 GBM에서 정상적인
α3α4α5(IV) network가 형성되지 못하고 태아형 α1α1α2(IV) network가 잔류한다.
이 대체 네트워크는 기계적 강도가 낮아 GBM이 점진적으로 얇아지고(thin GBM) →
층판화("basket-weave" 분리) → 미세 파열(microtear)로 진행하며, 이는 족세포
발돌기 소실과 사구체경화로 이어진다. 사구체 손실은 대상성 과여과와 사구체
내압 상승을 유발하고, 이는 RAAS(안지오텐신 II)와 엔도텔린-1(ET-1) 경로를
활성화시켜 메산지움세포 활성화 → TGF-β1/CTGF/miR-21 매개 섬유화 캐스케이드를
증폭시키는 악순환을 형성한다. 유전형에 따라 중증도가 크게 다르며, **X연관
남성**(반접합, 가장 중증, 평균 20-30대 말기신부전)과 **상염색체 열성**(양쪽
대립유전자 변이) 환자는 가장 빠르게 진행하고, **X연관 여성**(모자이크,
X-비활성화에 따라 다양)과 **상염색체 우성 이형접합**(thin basement membrane
nephropathy 스펙트럼)은 상대적으로 경미하다. GBM과 동일한 IV형 콜라겐이
와우(기저막/혈관조)와 수정체 전낭에도 존재하여, 진행성 고음역 감각신경성
난청과 전방수정체원추(anterior lenticonus)·점상-반점상 망막병증 등 신장외
표현형을 동반하는 것이 특징이다. 표준 치료는 **RAAS 차단제**(ACE
억제제/ARB)로 조기 투여 시 말기신부전 도달을 10년 이상 지연시키며, 최근에는
이중 ETA/AT1 길항제 **sparsentan**, Nrf2 활성화제 **bardoxolone methyl**(CARDINAL, 미승인),
항-miR-21 항센스올리고 **lademirsen**(HERA, 무익성으로 조기 종료), SGLT2 억제제, 비스테로이드성
미네랄로코르티코이드 수용체 길항제(**finerenone**) 등 표적치료가 임상에서
평가되고 있다.

## 2. 기계론적 지도 (13개 클러스터, 130개 노드)

유전 병인 → IV형 콜라겐 네트워크 → GBM 구조 진행(MMP 포함) → 족세포/단백뇨 →
사구체 혈류역학·RAAS·ET-1 → 섬유화 → 염증 → 와우 → 안구 → 약동학 → 약력학 →
임상 엔드포인트 → **v2 ODE 상태** 클러스터. 2026-12-11 검증에서 RAAS 경로의 방향
오류(H3→H4→H5 → Ang II → 수출세동맥 수축 → 사구체압), 입력이 없던 ET-1, 모델에
있으나 지도에 없던 MMP·AT1→족세포·SGLT2i 족세포/세뇨관 보호 경로를 수정하고,
65개 클러스터 간 엣지를 클러스터 밖으로 옮겼으며, 약동학 노드에 v2 파라미터를
표기했다. 그래프비즈 경고 0건.

## 3. mrgsolve 모델 v2 (31 ODE 상태, 시간 단위 = 출생 후 일)

| 그룹 | 상태 |
|---|---|
| PK (16) | ramipril→ramiprilat, losartan→E-3174, sparsentan, dapagliflozin(2구획), finerenone, bardoxolone + Nrf2 효과구획, lademirsen SC/혈장/신장조직 |
| 신장 (12) | GBM 손상, MMP, 족세포, 네프론, Ang II, ET-1, ROS, TGF-β1, miR-21, 간질 섬유화, UACR, eGFR |
| 신장외 (2) | 와우 손상(순음청력 평균, dB HL), 수정체/망막 손상 |

유전형은 기능적 α345(IV) 네트워크 분율 `COL`로 들어간다 (XLAS 남성 절단형 0, splice 0.27,
missense 0.41, ARAS 0.06, ADAS 0.79, XLAS 여성은 X-비활성화를 반영한 Beta(7, 2.3) 분포).
건강한 신장(COL = 1)은 80세까지 질환 상태 변화가 0인 정확한 정상상태이다.

### 15개 시나리오 (`alp_scenarios()`, 절단형 XLAS 남성 기준)

| # | 시나리오 | 말기신부전 나이 (y) |
|---|---|---|
| 1 | 자연경과 XLAS 남성 절단형 | 21.4 |
| 2 | 자연경과 XLAS 남성 missense | 31.9 |
| 3 | 자연경과 ARAS | 22.4 |
| 4 | 자연경과 XLAS 여성 (전형) | 53.6 |
| 5 | 자연경과 ADAS (전형) | 60세 이전 없음 |
| 6 | 현성 단백뇨부터 ramipril (11세) | 33.4 |
| 7 | 4세부터 선제적 ramipril (EARLY PRO-TECT) | 52.8 |
| 8 | 신기능 저하 후 ramipril (17세) | 23.7 |
| 9 | 11세부터 losartan | 31.9 |
| 10 | ramipril + dapagliflozin | 44.6 |
| 11 | ACEi 대신 sparsentan | 37.1 |
| 12 | ramipril + finerenone | 35.9 |
| 13 | ramipril + bardoxolone | 36.4 |
| 14 | ramipril + lademirsen | 34.4 |
| 15 | 선제적 ramipril + dapagliflozin + finerenone | 60세 이전 없음 |

시나리오 10-15의 장기 효과는 성인 시험(DAPA-CKD, FIDELIO, CARDINAL)에서 외삽한 **예측**이며, 소아 장기 자료로 검증되지 않았다.

## 4. Shiny 대시보드 (9탭)

환자 프로파일(유전형·COL·7개 약물 조합) · PK(농도·표적 결합) · 신장 PD(구조·매개체) ·
임상 엔드포인트(eGFR·UACR·CKD 병기) · 시나리오 비교 · 바이오마커 · 귀와 눈 · 가상 코호트
(Kaplan-Meier) · 검증 표. 앱은 `alp_mrgsolve_model.R`을 source하므로 항상 검증된 모델을 실행한다.

## 5. 실행 방법

```bash
# 1) 지도 렌더링
dot -Tsvg alp_qsp_model.dot -o alp_qsp_model.svg
dot -Tpng -Gdpi=150 alp_qsp_model.dot -o alp_qsp_model.png
# 2) 검증 스위트 (43개 점검, ~30초)
Rscript -e 'source("alp_mrgsolve_model.R"); main_alp(".")'
# 3) Shiny
Rscript -e 'shiny::runApp("alp_shiny_app.R")'
```

필요 패키지: mrgsolve, dplyr, ggplot2, shiny.

## 6. 보정 근거 요약

| 목표 | 관찰 | 모델 |
|---|---|---|
| XLAS 남성 30세 전 말기신부전 (절단형 / splice / missense) | 90 / 70 / 50 % | 94 / 64 / 38 % |
| XLAS 여성 중앙 신생존 / 40세 전 말기신부전 | 65세 / 12 % | 64.8세 / 11.7 % |
| ARAS 중앙 말기신부전 나이 | 22.5세 | 22.3세 |
| ADAS 중앙 신생존 / eGFR 기울기 | 67세 / -1.46 | 66.5세 / -2.3 |
| ACEi (Gross 2012): 단백뇨기 시작 시 지연 / 신기능 저하기 시작 | 13년 (형제쌍) / 25세 | 13.0년 / 24.6세 |
| EARLY PRO-TECT 진행 위험비 | 0.51 (0.19-1.39) | 0.34 |
| CARDINAL bardoxolone 48주 / 100주 / 휴약 52주 / 104주 | 9.2 / 7.4 / 5.4 / 4.4 | 7.9 / 7.4 / 4.7 / 4.5 |
| HERA lademirsen − 위약 기울기 | 0 (-5 vs -5) | 0.04 |
| DAPA-CKD (비당뇨) 초기 감소 / 만성 기울기 이득 | 2.01 / 1.29 | 2.03 / 1.27 |
| DUPLEX sparsentan − irbesartan 2년 eGFR 기울기 | 0.3 (-1.7~2.4) | 0.40 |

전체 43개 점검은 [`alp_calibration.csv`](alp_calibration.csv)에 있다.

## 7. 모델 검증 상태

**2026-12-11 검증: FAIL → PASS (v2).** v1은 R 파일이 아닌 mrgsolve 코드여서 `source()`가 실패했고,
$CMT/$INIT 중복으로 컴파일되지 않았으며, 패치 후에는 모든 유전형(ADAS 포함)이 0.4-0.8년 안에 말기신부전에
도달하고 ramipril 투여 시 solver가 중단되었다. 40개 참고문헌 중 28개 PMID가 틀렸다. 상세 내용은
[`alp_validation_report.md`](alp_validation_report.md) 참조.

> 본 모델은 연구·교육용이며 임상 의사결정에 사용해서는 안 된다.
