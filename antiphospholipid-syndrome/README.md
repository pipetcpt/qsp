# 항인지질항체 증후군 (Antiphospholipid Syndrome, APS) — QSP 모델

> **한 줄 요약**: APS의 혈전은 한 종류가 아니다. **정맥 축**은 혈장 내 트롬빈
> 폭발(TF → FXa → ETP)을 읽고, **동맥 축**은 세포 표면 상태(aPL-β₂GPI가 올라탄
> 혈소판·NETs·활성화 내피)를 읽는다. 항응고제는 자기가 지우는 신호를, 하루 중
> 지우고 있는 시간만큼만 막아준다. 와파린의 억제는 골짜기가 없고, 리바록사반은
> 매일 몇 시간씩 FXa가 풀린다 — TRAPS에서 리바록사반군의 사건이 **전부 동맥
> 사건(뇌졸중 4·심근경색 3)이고 정맥 사건은 0**이었던 이유가 이것이다.

[![APS QSP Model](aps_qsp_model.png)](aps_qsp_model.svg)

| 파일 | 내용 |
|------|------|
| [`aps_qsp_model.dot`](aps_qsp_model.dot) · [`.svg`](aps_qsp_model.svg) · [`.png`](aps_qsp_model.png) | 기계론적 지도 — 15 클러스터 · 억제 엣지는 ⊣ 화살표(범례 포함) · v2 ODE 상태 클러스터 포함 |
| [`aps_mrgsolve_model.R`](aps_mrgsolve_model.R) | mrgsolve QSP 모델 (모델 블록 전용) — **36 ODE**, 시간 단위 = 일(day) |
| [`aps_sim.R`](aps_sim.R) | 시나리오 14종 + 가상 임상시험 11종 — **아래 모든 수치의 출처 (R/mrgsolve)** |
| [`aps_shiny_app.R`](aps_shiny_app.R) | Shiny 대시보드 — 10 탭 (`aps_sim.R`를 source 하여 동일 모델 사용) |
| [`aps_validation.R`](aps_validation.R) · [`output`](aps_validation_output.txt) · [`csv`](aps_calibration.csv) | 검증 스위트 |
| [`aps_validation_report.md`](aps_validation_report.md) | 2026-12-12 검증 보고서 (v1에서 무엇이 틀렸는지) |
| [`aps_references.md`](aps_references.md) | 참고문헌 112편 — 전부 PubMed E-utilities로 제목 대조 |

---

## 0. 이 모델이 설명해야 하는 네 가지

1. **와파린은 INR 2–3에서 듣고, INR을 3 위로 올려도 더 좋아지지 않는다.**
   (Crowther 2003: 3.4 % vs 10.7 %; Finazzi 2005: 5.5 % vs 11.1 %) 후향 연구는
   반대로 말했다(Khamashta 1995).
2. **리바록사반·아픽사반은 같은 환자에서 실패하는데, 실패하는 방식이 동맥이다.**
   TRAPS 7건 전부 동맥, Ordi-Ros 뇌졸중 9 vs 0, ASTRO-APS 뇌졸중 6 vs 0.
   그런데 RAPS에서 리바록사반은 **첨두 트롬빈을 와파린보다 더 낮춘다**(56 vs 86 nM).
3. **산과 APS에서 헤파린+아스피린은 생존출생률을 거의 두 배로 올린다**(Rai 1997:
   71 % vs 42 %). 이 여성들은 혈전증을 일으키고 있지 않다 — 이득은 보체 억제이지
   항응고가 아니다(Girardi 2004).
4. **리툭시맙은 B세포를 비우고도 aPL 역가를 바꾸지 못한다**(RITAPS: 24주·52주에
   전원 양성 유지). 반면 하이드록시클로로퀸은 수년에 걸쳐 역가를 내린다
   (Kravvariti 2020).

---

## 1. 모델의 세 가지 구조적 주장

### 주장 1 — 혈전은 두 축이고, 보호는 "무엇을" × "하루 중 얼마나"이다

정맥 축: `TF(내피·단핵구) → FXa → ETP`.
동맥 축: `aPL-β₂GPI × (벗겨진 annexin A5 방패) → 혈소판 활성 + NETs + 내피`.

```
PROT = Imax × (그 축의 신호를 얼마나 지우는가) × (하루 중 지우고 있는 시간)
```

* 와파린: 비타민 K 의존 인자(CF)를 **연속적으로** 고갈 → 골짜기가 없다.
  `WART_VKA = 0.92`로 동맥 축의 대부분을 덮는다.
* 리바록사반 20 mg 1일 1회: 모델이 계산한 Cmax 256 ng/mL, 최저 19 ng/mL
  (t½ ≈ 5.5 h). 정맥 축은 여전히 덮이지만(TF 폭발은 지속적 FXa를 요구),
  동맥 축은 최저점에서 풀린다 — `WART_XA = 0.38`에 **trough 보정**이 곱해진다.

이 하나의 기전으로 TRAPS(동맥 7·정맥 0)와 RAPS(첨두 트롬빈은 리바록사반이 더 낮음)가
**동시에** 재현된다. "DOAC은 APS에서 나쁘다"는 별도 항이 모델에 없다.

### 주장 2 — INR은 측정값이지 기전이 아니다

와파린은 CF를 내리고, INR은 CF에서 읽는다(`INR = INR_LA × CF^-1`). 보호는 CF에서
**포화**하므로 INR 2–3 구간은 이미 곡선의 평평한 꼭대기다 — Crowther의 결과가
적합(fitting)이 아니라 **결과**로 나온다. 루푸스 항응고인자가 있는 환자는 약 없이도
INR이 1.15에서 시작한다.

### 주장 3 — aPL은 두 형질세포 풀이 만들고, 태반은 혈전이 아니라 보체 표적이다

* 단수명 형질세포(t½ 4일)는 CD20⁺ B세포에서 나오고, 장수명 형질세포(t½ ≈ 1년)는
  CD20 음성이며 역가의 `FLLPC = 0.87`을 담당한다 → 항-CD20은 B세포를 며칠 만에
  비우지만 1년간 역가는 13 % 미만으로 움직인다(RITAPS).
* 임신 소실 위험은 `C5a × (2 − annexin A5) × 영양막 손상`으로 쓰여 있고, 헤파린은
  **보체 억제**(`KHEP_C`)로 들어간다 → 혈전을 일으키지 않는 여성에서 LMWH가 듣는
  이유, 그리고 APLASA 집단에서 아스피린 단독이 아무것도 더하지 못하는 이유.

---

## 2. 모델 구조 (36 ODE · 단위 = 일)

| 묶음 | 상태 |
|------|------|
| PK (17) | 와파린(WG·WC) + 응고인자 활성 CF · 에녹사파린(LD·LC) · HCQ(HG·HC) · 리바록사반(RG·RC) · 아스피린(AG·AC) + 혈소판 COX-1 · 리툭시맙(XC·XP) · 에쿨리주맙(EC·EP) · 시롤리무스(SC_) |
| aPL 축 (4) | BCELL → SLPC, LLPC → APL |
| 효과기 (7) | ANX(annexin A5) · C5A · ECA(내피 TF) · MTF(단핵구 TF) · PLTA · NET · PLTC(혈소판 수) |
| 위험 (2) | CUMV(정맥) · CUMA(동맥) — 발생률 = 1 − e^(−H) |
| 산과 (2) | TROPH · CUMP |
| 신병증 (3) | MTOR · VASC · CUMG(신장/이식신 소실 위험) |
| CAPS (1) | CAPSA |

읽어내는 값: INR · anti-Xa · ETP · 첨두 트롬빈 · aPL % · B세포 % · 생존출생 확률 ·
APS 신병증 병변 부담 · 신장 생존율 · CAPS 활성도.

무치료 상태는 **정확한 정상상태**다(10년간 표류 < 1e-6). APS의 자연경과는 역가가
움직이는 것이 아니라 **위험이 적분되는 것**이다.

---

## 3. 검증 — 공개 데이터와의 대조

모든 수치는 `aps_validation.R`이 `aps_sim.R`를 통해 산출한다(README에서 옮겨 적은
숫자는 없다). 전체 표는 [`aps_validation_output.txt`](aps_validation_output.txt).

| 영역 | 관측값 (출처) | 모델 |
|------|---------------|------|
| RAPS 42일 ETP | 548 / 1086 nM·min (와파린/리바록사반) | 558 / 1085 |
| RAPS 42일 첨두 트롬빈 | 86 / 56 nM | 87 / 56 |
| TRAPS 569일 혈전색전증 | 0/61 vs 7/59 (12 %), 전부 동맥 | 와파린 2–3 %, 리바록사반 13–15 % (동맥 비중 > 75 %) |
| Crowther 2003 (2.7년) | INR 2–3: 3.4 %, INR 3–4: 10.7 % (고강도 이점 없음) | 3.7–4.3 % vs 3.0–3.5 % — 이점 없음 |
| Khamashta 1995 | 아스피린 0.18/py, 고강도 와파린 0.013/py | 0.15 / 0.014 |
| Pengo 2011 (삼중양성 보균자) | 첫 사건 5.3/100py, 10년 37.1 % | 5.0–5.4 / 100py, 10년 ≈ 38 % |
| APLASA | 아스피린 2.75/100py, 일차예방 효과 없음 | 3.6 / 100py, HR ≈ 0.83 |
| Rai 1997 (산과) | 생존출생 42 % (ASA) vs 71 % (ASA+헤파린) | 42 % vs 69 % |
| Cochrane 2005 | 유산 RR 0.46 (0.29–0.71) | 0.53 |
| PROMISSE (Lockshin 2012) | LA 양성 39 % vs 음성 3 % 불량결과 | 58 % vs 1 % (비 ≈ 50) |
| RITAPS | B세포 고갈, aPL은 24·52주에 불변 | B세포 < 6 % (7일), aPL 최대 13 % 하락 |
| CAPS Registry 2016 | 에피소드 사망률 37 % | 38 % (항응고 단독) |
| 에쿨리주맙 CAPS | 29/39(74 %) 회복 | 조기 투여 99 %, 10일 구조요법 68 % |
| Canaud 2014 | 144개월 이식신 생존 11 % vs 70 % (시롤리무스) | 11 % vs 61 % |
| PK | 리바록사반 Cmax 215–290 / 최저 22–44 ng/mL · 에녹사파린 anti-Xa 정점 3–4 h · HCQ Css ≈ 1000 ng/mL | 모두 범위 내 |

### 통과하지 못한 것 (정직하게)

1. **Ordi-Ros 2019**: 모델은 혼합 프로파일 집단에서 리바록사반의 3년 재발을
   과대평가한다(모델 RR ≈ 6 vs 관측 1.83). 동맥 축이 TRAPS(삼중양성)에 맞춰져
   있어 덜 선별된 집단에서 과하게 작동한다.
2. **Pengo 2010 코호트**: 항응고 중 1년 12.2 %라는 파도바 의뢰 코호트 비율에는
   도달하지 못한다(모델 1.5–2 %). 모델은 시험(Crowther/TRAPS) 수준에 맞춰져 있다.
3. **Kravvariti 2020 HCQ**: 관측 HR 0.09(95 % CI 0.01–1.26)에 비해 모델은
   훨씬 보수적이다(HR ≈ 0.7). 50명 파일럿의 점추정을 재현하지 않는 쪽을 택했다.
4. **고강도 와파린의 해(harm)**: 출혈이 모델에 없으므로 Crowther·Finazzi에서
   고강도군이 **더 나빴던** 것은 재현되지 않는다. 모델이 말할 수 있는 것은
   "더 좋아지지 않는다"까지다.
5. **아스피린 COX-1 억제**: 최저점에서 약 91 % (문헌 혈청 TXB2 95–99 %).

---

## 4. 실행 방법

```r
# 모델만
library(mrgsolve)
mod <- mread(model = "aps", project = ".", file = "aps_mrgsolve_model.R")
out <- mrgsim(zero_re(mod), end = 3650, delta = 1)

# 시나리오·가상시험
source("aps_sim.R")
mod <- aps_model()
sim_scenario(mod, "WARFARIN", tend = 1095)
analysis_traps()        # TRAPS 가상시험
run_all()               # 전체 분석

# 검증 스위트
# Rscript aps_validation.R > aps_validation_output.txt

# 대시보드 (10탭)
shiny::runApp("aps_shiny_app.R")
```

```bash
dot -Tsvg aps_qsp_model.dot -o aps_qsp_model.svg
dot -Tpng -Gdpi=150 aps_qsp_model.dot -o aps_qsp_model.png
```

---

*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
