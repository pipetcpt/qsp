# DILI QSP 모델 검증 보고서 · Validation Report

| | |
|---|---|
| **대상 (Model)** | Drug-Induced Liver Injury — `drug-induced-liver-injury/` |
| **검증일 (Date, UTC)** | 2026-12-18 |
| **검증자 (Validated by)** | Claude Code · `claude-opus-5` (Claude Opus 5) |
| **검증 번호** | 137 / 416 |
| **판정 (Verdict)** | **FAIL → PASS (v1.1)** |
| **환경 (Environment)** | R 4.3.3 · mrgsolve 2.0.1 · shiny 1.12.0 · Graphviz 2.43 · Python 3.13 / SciPy |

---

## 요약 (Summary)

v1은 **R에서 한 번도 실행된 적이 없는 모델**이었습니다. `$PARAM @annotated`
블록 안에 주석 연속행(`: ...`로 시작하는 줄)이 세 군데 있어 `mcode()`가
`improper annotation format`으로 거부했고, 그 뒤의 어떤 코드도 실행될 수
없었습니다. Shiny 앱은 UTF-8 로케일이 아닌 환경에서는 **파싱조차 되지
않았으며**(`data.frame(지표 = ...)` — 따옴표 없는 비-ASCII 식별자),
탭 1의 대표 그림은 **자기 설명과 반대되는 그림**을 그리고 있었습니다.

그럼에도 이 모델은 지금까지 검증한 것 중 **내용 면에서는 가장 잘 만들어진
축에 속합니다**. 33개 ODE 중 31개가 t=0에서 정확한 고정점이었고, Python/SciPy
재구현(`dili_reference_check.py`)이 방정식 단위로 충실했으며, README의
모든 수치가 그 재구현으로 실제 계산된 값이었습니다. v1.1은 빌드·앱·그림·
기저선을 고치고, 모델이 **인용은 했으나 실제로는 맞추지 못한 PK 앵커**를
드러내어 기록했습니다.

---

## 1. 코드 — 빌드 (Code · build)

| 항목 | v1 | v1.1 |
|---|---|---|
| `mcode()` 컴파일 | **실패** | 성공 |
| Shiny 앱 파싱 (C 로케일) | **실패** | 성공 |
| Shiny 앱 파싱 (UTF-8 로케일) | 성공 | 성공 |

### 1.1 `$PARAM @annotated` 주석 연속행 (빌드 차단)

mrgsolve의 annotated 블록은 `name : value : description` 한 줄만 허용합니다.
v1에는 설명이 길어 다음 줄로 이어진 항목이 세 개 있었습니다
(`KM_CYP`, `STER_TAU`, `KBIL_ALT`):

```
KM_CYP   : 6000.0 : Km CYP bioactivation (uM) — near-linear, so it does NOT
                  : saturate while phase II does; the shunt to reactive
                  : metabolite therefore rises with dose ON ITS OWN
```

```
Error: improper annotation format
 input: : saturate while phase II does; the shunt to reactive
 context: parse annotated parameter block (PARAM)
```

→ 설명을 `//` 주석으로 올리고 파라미터 줄을 한 줄로 만들었습니다. 내용은
한 글자도 버리지 않았습니다.

### 1.2 비-ASCII 식별자 (로케일 의존 파싱 실패)

```r
data.frame(지표 = c(...), 값 = c(...))      # v1  — C 로케일에서 파싱 실패
data.frame("지표" = c(...), "값" = c(...),  # v1.1 — 어느 로케일에서나 동작
           check.names = FALSE)
```

R 파서는 UTF-8 로케일에서만 비-ASCII 식별자를 받아들입니다. 컨테이너 기본
로케일(POSIX)에서는 `dili_shiny_app.R:338:7: unexpected input`으로 죽었습니다.

---

## 2. ODE — 기저선과 질량 균형 (Steady state)

무투약 2,400시간(100일) 적분. **33개 중 31개 상태가 완전한 고정점**이었고,
담즙산 두 구획만 표류했습니다.

| 상태 | t=0 | t=2400 h (v1) | t=2400 h (v1.1) |
|---|---:|---:|---:|
| BAH (간세포 내 담즙산, µM) | 30 | **32.05 (+6.8%)** | 30.00 (0.0%) |
| BAP (혈청 담즙산, µM) | 3.0 | **3.29 (+9.7%)** | 3.00 (0.0%) |
| TBIL (mg/dL) | 0.6 | 0.604 | 0.600 |
| 나머지 30개 상태 | — | 표류 없음 | 표류 없음 |

손으로 풀어 보면 v1의 담즙산 수지는 닫히지 않습니다. BAH = 30 µM에서
`v_syn + v_upt = 388.9 + 9.0 = 397.9`, `v_bsep + v_mrp = 354.7 + 22.4 = 377.1`
→ **+20.8 µmol/h**. 두 파라미터를 고정점 조건에서 닫히도록 풀어 바꿨습니다
(구조·단위 변경 없음):

| 파라미터 | v1 | v1.1 | 근거 |
|---|---:|---:|---|
| `KSYN_BA` | 420.0 | **397.51** | `v_syn(1−0.6·fxr) + KUPT·BAP0 = v_bsep + v_mrp` at BAH0 |
| `FCONV_BA` | 0.0134 | **0.013369** | `FCONV·v_mrp·VLIV = KEL_BA·BAP0` |

두 값 모두 원래 어림수였고, 바뀐 값은 각각 5.4%와 0.2%입니다. 이 때문에
담즙정체형 결과가 약 5% 이동하여 README의 해당 수치를 전부 갱신했습니다
(예: Drug B R-비 0.65 → 0.58, 최고 ALP 648 → 614).

나머지 블록은 손으로도 정확히 닫힙니다: GSH 합성 0.325 = 소모 0.325 mM/h,
CYS 공급 0.325 = 소비 0.325, ROS 생성 5.0 = 제거 5.0, 빌리루빈 생성
0.08362 = 청소 0.08362 mg/dL·h.

---

## 3. 코드 — R과 Python의 일치 (Cross-implementation check)

`dili_reference_check.py`는 같은 계를 SciPy로 재구현한 파일입니다. v1까지는
**이 Python 구현만 실행된 적이 있었습니다**. 이번에 둘을 나란히 돌렸습니다.

| 비교 | 결과 |
|---|---|
| 13개 임상 시나리오 (peak ALT · TBIL · 소실질량 · peak JNK) | **13/13 일치** (출력 자릿수 내에서) |
| 기저선 · 용량-반응 · NAC 시간창 · 쌍안정성 · Hy's Law · Sab 결손 | 전부 일치 |

즉 ODE 구현 자체에는 오류가 없었고, 막혀 있던 것은 mrgsolve 사양 문법과
앱 코드였습니다. Python 파일에도 2절의 담즙산 파라미터를 반영하여
`dili_reference_output.txt`를 재생성했습니다.

---

## 4. 보정 — 임상 앵커 (Calibration)

### 4.1 맞는 것

| 앵커 | 출처 | 모델 |
|---|---|---|
| 대사 경로 배분 glucuronide : sulfate : CYP ≈ 55 : 30 : 6 | Prescott 1980 | **56.3 : 27.5 : 5.3** (신 배설 10.9%) |
| 고용량에서 황산포합이 먼저 포화 | Slattery 1987 | PAPS 고갈로 재현 (SULT 분율 12% → 33%) |
| NAC < 10 h → 간독성 거의 없음, 16–24 h 급증 | Smilkstein 1988 | 8 h 0.0% · 12 h 0.6% · 16 h 18.3% · 24 h 46.3% |
| 250 mg/kg 이상 위험 급증 | Rumack 2002 | OFF→ON 전이가 280–290 mg/kg |
| Sab 결손 시 보호 | Win 2011 | `KROS_SAB=0` → 310 mg/kg 소실 37.5% → 1.7% |
| ALT 반감기 47 h, AST 17 h, miR-122 3 h | Ozer 2008 | miR-122가 ALT를 3.5 h 선행 (별도 항 없음) |
| Hy's Law = 속도 팔 × 예비력 팔 | Temple 2006 | ALT 팔 280 mg/kg (4.15% 소실), TBIL 팔 350 mg/kg (64.75%) |

### 4.2 맞지 않는 것 — 새로 발견한 결함

**모델이 인용한 APAP 청소율 앵커를 실제로는 맞추지 못합니다.**

| 양 | 문헌 (Prescott 1980) | 모델 실측 (R) |
|---|---:|---:|
| 총 청소율 | 19–21 L/h | **13.3 L/h** |
| 치료용량 반감기 | 2–3 h | **4.9 h** |
| 정상 분포용적 | ~63 L (0.9 L/kg) | **88 L** (VC 63 + VP 25) |
| 1 g 단회 Cmax | 10–20 µg/mL | 7.8 µg/mL |

경로 **배분**은 맞는데 **크기**가 틀린 것으로, 세 `VMAX`와 `KM`의 비는
옳지만 절대값이 작습니다 (`CLint = 6 + 11 + 1 = 18 L/h`).

검증 세션에서 고쳐 보았습니다. `VC`=45, `VP`=18 (Vss 63 L), 세 `VMAX`를
1.8배 → 청소율 19.2 L/h, 반감기 2.3 h로 **문헌과 일치**. 그런데:

| 시나리오 | 현재 모델 | PK 수정 후 |
|---|---:|---:|
| 350 mg/kg + NAC 4 h | 0% 소실 | **56% 소실** |
| 350 mg/kg + NAC 8 h | 0% | **73%** |
| 250 mg/kg 무치료 | 0% | **77%** |
| 150 mg/kg 무치료 | 0% | 0% |

즉 PK만 고치면 Smilkstein 시간창과 Rumack 임계가 **동시에 무너집니다**.
GSH 회전을 문헌값(반감기 2–4 h)으로 함께 올리면 이번엔 반대로 350 mg/kg
에서도 손상이 사라집니다(소실 0–1%).

**결론:** 현재의 느린 PK는 생체활성화/티올 축의 과대평가를 상쇄하고
있습니다. 두 축을 동시에 재적합해야 하는 v2 작업이며, 이번 검증에서는
수행하지 않았습니다. 대신 모델 헤더와 README의 "청소율 19–21 L/h에 맞춤"
이라는 **주장 자체를 사실대로 고쳤습니다**(README 한계 4번 항목 신설).

같은 성격의 과장이 하나 더 있었습니다: GSH "회전 반감기 2–4시간"을 앵커로
인용했으나 `KDEGG = 0.05/h`는 풀 반감기 13.9시간을 뜻합니다. 모델이 실제로
앵커한 양은 **합성 능력**(`VMAX_GSH·VLIV` = 975 µmol/h, 측정된 간 범위 안)
이므로 그렇게 다시 적었습니다.

---

## 5. Shiny 앱

| 검사 | 결과 |
|---|---|
| `testServer` 강제 렌더 | 7개 입력 조합 × 29개 output = **173/173 성공, 0 실패** |
| headless Chromium (10개 탭 전체) | 전부 렌더, **JS 콘솔 오류 0건** |
| 커버한 조합 | 약물 A/B/C · 용량 0–400 mg/kg · 5가지 투여방식 · 취약 숙주 · NAC · 스테로이드 · BSEP 억제 · 탈공역 · 스윕 탭 3개 |

### 5.1 탭 1 대표 그림이 자기 설명을 반증하고 있었음

그림 설명: *"빨간 선(반응성 대사체 생성)이 초록 선(GSH 재합성 능력)을
넘어서는 면적이 곧 손상입니다."* 그런데 v1의 그림에서 **빨간 선은 초록 선을
한 번도 넘지 않으면서** 같은 실행이 간세포의 64.8%를 잃고 있었습니다.

원인은 두 가지였습니다.

```r
# v1
disp <- rep(p$VMAX_GSH * input$fgsh, nrow(d)) * (d$NRF2)
```

- **시스테인 율속항 `CYS/(KCYS+CYS)`가 빠져 있었습니다.** `$ODE`의 실제
  합성 flux는 `VMAX_GSH·FGSH·CYS/(KCYS+CYS)·NRF2`이고, 기저에서 CYS = 1이므로
  이 항은 정확히 **0.5배**입니다. 즉 그림은 실제 처리 속도의 두 배를,
  그것도 시스테인이 고갈되는 동안 **일정하게** 그리고 있었습니다 —
  하필 그림이 보여주려던 교차가 일어나는 바로 그 구간에서.
- `p$VMAX_CYP`를 기본 모델에서 읽어, 약물 B(150)·C(400) 원형에서 빨간 선이
  각각 40배·15배 과대평가되었습니다.

둘 다 고쳤습니다. 이제 350 mg/kg에서 빨간 선이 0.61 mM/h로 올라 초록 선
(기저 0.325, Nrf2 유도로 0.52까지 상승)을 초기 약 6시간 동안 넘습니다 —
설명대로입니다.

### 5.2 탭 2 대사 배분 그림의 빈 공간

`geom_area(position="fill")`는 약물이 사라진 뒤 0/0이 되어 패널의 오른쪽
1/3이 비어 있었습니다. 대사가 실제로 일어나는 구간으로 잘랐습니다.

---

## 6. 참고문헌 (References)

`python3 scripts/validate_refs.py` 로 107건 전부를 PubMed E-utilities에
조회하여 제목을 대조했습니다.

| | v1 | v1.1 |
|---|---:|---:|
| PMID 검증 통과 | 91 | **105** |
| 잘못된 PMID | 14 | 0 |
| PubMed 외 출처 | 2 | 2 (둘 다 별도 검증) |

- **14건은 PMID가 틀렸습니다.** 대부분 한두 자리 차이(예: #44 Goldring
  Nrf2 논문 `15122754` → `15122755`, #51 Woolbright 담즙정체 `23049205` →
  `23049206`, #53 `28249287` → `28249291`)로, 그대로 두면 전혀 다른 논문
  (SLE 비타민 D, 간신증후군, 외상 소생술 등)으로 연결되었습니다.
- #67은 제목까지 달랐습니다. 실제 논문은 Metushi 2015 Hepatology
  *"Treatment of PD-1(−/−) mice with amodiaquine and anti-CTLA4 leads to liver
  injury similar to idiosyncratic liver injury in patients"* (PMID 25283142).
- #47은 PubMed에 없는 교과서 장(Kaplowitz)을 인용하면서 PMID만 괄호 속
  다른 논문 것을 달아 두었습니다. 같은 주장을 담은 PubMed 수록 리뷰
  (Dara·Liu·Kaplowitz, *Liver Int* 2016, PMID 26484420)로 교체했습니다.
- #103은 mrgsolve 학회 초록이라 PMID가 없었습니다. 동일 저자군의 정식 논문
  (Elmokadem 2019 *CPT:PSP*, PMID 31652028)으로 교체했습니다.
- 남은 2건은 PubMed에 수록될 수 없는 출처입니다: FDA DILI 가이던스(#12,
  공식 URL)와 Watkins *Curr Opin Toxicol* 2020 DILIsym 논문(#98). 후자는
  Crossref로 DOI `10.1016/j.cotox.2020.06.003` — 저자·권·페이지까지
  확인했습니다. **날조된 문헌은 하나도 없었습니다.**

---

## 7. 기계론적 지도 (Map)

| 검사 | 결과 |
|---|---|
| `dot -Tsvg` 렌더 | 경고 없이 성공 |
| 노드 / 간선 / 클러스터 | 222 / 343 / 14 (+범례) — 헤더의 ">210, >330, 14"와 일치 |
| 억제 간선 표기 | 69개 전부 `arrowhead = tee` |
| ODE와의 정합성 | 점검한 핵심 경로 전부 일치 |

ODE와 대조한 경로: `PJNK → SAB → SHP1 ⊣ ETC`(정귀환 고리), `NRF2 ⊣ LOOP`
("이득 감소" = `redox_cap`), `ATP ⊣ MPT` 게이트, `DRUGBSEP ⊣ BSEP`,
`MPT → NECROSIS`. 지도에는 ODE에 없는 생물학도 있습니다(예: `FXR → BSEP`
전사 유도 — ODE의 FXR는 MRP3/4 유도와 CYP7A1 억제만 가집니다). 지도는
222개 노드로 33개 ODE의 상위 집합임을 명시하고 있으므로 오류로 보지
않았으나, 여기에 적어 둡니다. **지도 파일은 바뀌지 않았으므로 재렌더하지
않았습니다.**

---

## 8. 바뀐 파일 (Changed files)

| 파일 | 변경 |
|---|---|
| `dili_mrgsolve_model.R` | annotated 블록 주석 연속행 3곳 수정(빌드 차단), `KSYN_BA`·`FCONV_BA` 고정점 보정, 헤더의 PK·GSH 앵커 주장 정정 |
| `dili_shiny_app.R` | 비-ASCII 식별자 2곳 따옴표 처리, 탭 1 flux 그림의 시스테인 율속항·원형별 `VMAX_CYP` 수정, 탭 2 면적 그림 구간 제한 |
| `dili_reference_check.py` | 담즙산 두 파라미터 동기화 |
| `dili_reference_output.txt` | 재생성 |
| `dili_references.md` | PMID 14건 교정, 3건 교체 |
| `README.md` | 담즙산 보정으로 바뀐 수치 19곳 갱신, 앵커 표 정정, 한계 4번(PK) 신설 |
| `dili_qsp_model.dot` / `.svg` / `.png` | 변경 없음 |

---

## 9. 남은 한계 (Open items for a future v2)

1. **PK 재적합.** 4.2절. 청소율·반감기·분포용적을 문헌에 맞추고, 동시에
   생체활성화(`VMAX_CYP`)와 티올 축(`VMAX_GSH`, `KGST`, `KBIND`)을 다시
   적합해야 임상 엔드포인트를 유지할 수 있습니다. 2-파라미터 조정으로는
   되지 않음을 이번에 확인했습니다.
2. **정상 숙주 임계 285 mg/kg**가 임상 치료선 150 mg/kg보다 높습니다
   (v1부터 기록된 한계). 1번을 고치면 자연히 내려갈 가능성이 큽니다.
3. **NAC 시간창의 비단조성**(500 mg/kg·취약 숙주에서 2 h 개시가 6 h 개시보다
   약간 나쁨). v1이 이미 두 가설을 검정하고 하나를 기각한 채 정직하게
   보고하고 있습니다. 재현되며, 실험적 검증 없이 믿어서는 안 됩니다.
4. **결정론적 단일 개체** 시뮬레이션입니다. 가상 집단·불확실성 정량화 없음.
