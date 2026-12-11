# Alpha-1 Antitrypsin Deficiency (AATD) — QSP Model

[![Disease](https://img.shields.io/badge/Disease-AATD%20%2F%20Alpha--1%20Antitrypsin%20Deficiency-red)]()
[![Category](https://img.shields.io/badge/Category-Rare%20Genetic%20%2F%20Pulmonary%20%2F%20Hepatic-orange)]()
[![Nodes](https://img.shields.io/badge/Mechanistic%20Map-171%20nodes%20%7C%2011%20clusters-blue)]()
[![ODE](https://img.shields.io/badge/ODE%20Model-26%20states%20%7C%209%20scenarios-green)]()
[![Shiny](https://img.shields.io/badge/Shiny%20App-8%20tabs-purple)]()
[![Refs](https://img.shields.io/badge/References-57%20verified%20PubMed-brightgreen)]()
[![Validated](https://img.shields.io/badge/Validated-2026--12--11%20%7C%2030%2F30%20checks-success)]()

> **v2.0 (2026-12-11).** v1.0 did not compile, and once patched its augmentation
> therapy had no effect on serum AAT at all. The model was rebuilt and
> recalibrated; see [`aatd_validation_report.md`](aatd_validation_report.md).

---

## 질환 개요 (Disease Overview)

**알파-1 항트립신 결핍증(AATD)**은 *SERPINA1* 유전자 돌연변이로 간과 폐를 동시에
침범하는 유전성 질환입니다. 가장 중증인 **ZZ 유전자형(PI\*ZZ)**은 유럽계에서 약
1/3,000–5,000명에서 나타납니다.

| 경로 | 기전 | 결과 |
|------|------|------|
| **간 (기능획득 독성)** | Glu342Lys → Z-AAT 루프-시트 중합체가 간세포 소포체에 축적 → ER 스트레스 | 섬유화, 간경변, HCC |
| **폐 (기능소실)** | 혈청 AAT 부족(항-NE 능력 <11 µM) → 폐포 중성구 엘라스타제 활성 → 탄력소 분해 | 범소엽성 폐기종, FEV1 감소 |

---

## 모델 구성 (Model Components)

| 산출물 | 파일 | 사양 |
|--------|------|------|
| 🗺️ 기계론적 지도 | [`aatd_qsp_model.dot`](aatd_qsp_model.dot) / [`.svg`](aatd_qsp_model.svg) / [`.png`](aatd_qsp_model.png) | **171 노드, 11 클러스터** |
| ⚙️ mrgsolve ODE 모델 | [`aatd_mrgsolve_model.R`](aatd_mrgsolve_model.R) | **26 ODE 상태, 9 시나리오, 30 보정 체크** |
| 📊 Shiny 대시보드 | [`aatd_shiny_app.R`](aatd_shiny_app.R) | **8탭 (모델 파일을 source)** |
| 📚 참고문헌 | [`aatd_references.md`](aatd_references.md) | **57개 PubMed 인용, 전부 검증됨** |
| ✅ 검증 보고서 | [`aatd_validation_report.md`](aatd_validation_report.md) · [`aatd_calibration.csv`](aatd_calibration.csv) · [`aatd_validation_output.txt`](aatd_validation_output.txt) | 2026-12-11, 30/30 통과 |

---

## 기계론적 지도 (Mechanistic Map)

[![AATD QSP Mechanistic Map](aatd_qsp_model.png)](aatd_qsp_model.svg)

11개 클러스터: ①유전학 ②ER 단백질 품질관리 ③간 병리 ④AAT 생물학·분포
⑤프로테아제-항프로테아제 균형 ⑥폐 병리 ⑦폐 염증 cascade ⑧약물 PK/PD
⑨치료 PD 효과 ⑩임상 엔드포인트 ⑪ODE 상태(모델 구현)

---

## mrgsolve ODE 모델 (v2.0)

시간 단위는 **일(day)**, AAT 농도는 **µM** (1 µM = 5.2 mg/dL), ELF 엘라스타제는 nM,
CT 폐밀도(PD15)는 g/L입니다.

### 26개 상태

| 그룹 | 상태 | 설명 |
|------|------|------|
| **내인성 PK** | `AAT_C`, `AAT_P`, `ELF_A` | 내인성 Z-AAT 중심/말초 구획과 ELF 풀 |
| **보충요법 PK** | `AUG_C`, `AUG_P`, `ELF_G` | 주입된 A1PI (항-NE 활성 분율이 다르므로 분리) |
| **약물** | `SIR_D`, `SIR_E`, `NEI_D`, `NEI_C`, `AAV_E` | 파지르시란 depot/RISC, 알벨레스타트, AAV |
| **폐** | `PMN`, `IL8`, `NE`, `MMP12`, `VAL360`, `DESM`, `DENS`, `FEV1`, `CUMEL` | 중성구-IL-8-NE 루프, 바이오마커, 폐밀도, FEV1 |
| **간** | `Z_ER`, `Z_POL`, `ERS`, `ALT`, `HSC`, `COLL`, `FIB` | Z-AAT 단량체/중합체, ER 스트레스, 섬유화 |

무치료 환자는 `$MAIN`에서 IL-8·중성구·NE 루프의 고정점을 풀어 초기화하므로
**5년간 표류가 0인 진짜 정상상태**입니다.

### 9개 시나리오

| # | 치료 | 비고 |
|---|------|------|
| S1 | 무치료 (PI\*ZZ 금연자) | 자연 경과 |
| S2 | A1PI 60 mg/kg 주 1회 | 표준 보충요법 (RAPID) |
| S3 | A1PI 120 mg/kg 주 1회 | 배증 용량 |
| S4 | A1PI 250 mg/kg 4주 1회 | Danish-Dutch 시험 설계 |
| S5 | 파지르시란 200 mg SC | 간 표적 siRNA |
| S6 | 알벨레스타트 240 mg BID | 경구 NE 억제제 |
| S7 | A1PI + 알벨레스타트 | ATALANTa 병용 (예측) |
| S8 | 파지르시란 + A1PI | 간 보호 + 폐 보호 (예측) |
| S9 | 흡연 지속, 무치료 | 흡연 가속 |

### 주요 보정 근거 (30개 체크 전부 통과)

| 항목 | 관측값 | 모델 | 출처 |
|------|--------|------|------|
| PI\*ZZ 혈청 AAT | 30 mg/dL | 30.1 | Wewers 1987 NEJM |
| PI\*ZZ 항-NE 능력 | 5.4 µM | 5.39 | Wewers 1987 |
| ELF AAT | 0.46 µM | 0.46 | Wewers 1987 |
| 60 mg/kg 주 1회 trough | 126 mg/dL / 13.3 µM | 128.6 / 13.5 | Wewers 1987 |
| 주입 6일 후 ELF AAT | 1.89 µM | 2.12 | Wewers 1987 |
| RAPID 위약 폐밀도 | −2.19 g/L/yr | −2.18 | Chapman 2015 Lancet |
| RAPID A1PI 폐밀도 | −1.45 g/L/yr | −1.36 | Chapman 2015 |
| RAPID-OLE 지연 시작 | −2.26 → −1.26 | −2.18 → −1.20 | McElvaney 2017 |
| Danish-Dutch 250 mg/kg | −1.5 g/L/yr | −1.37 | Dirksen 1999 |
| FEV1 연간 감소 | 54 mL/yr | 50 | NHLBI Registry 1998 |
| 파지르시란 혈청 Z-AAT nadir | −90 % | −87 % | Strnad 2022 NEJM |
| 파지르시란 간 Z-AAT | −83 % | −75 % | Strnad 2022 |
| 파지르시란 globule score | 7.4 → 2.3 | → 2.49 | Strnad 2022 |
| 알벨레스타트 240 mg BID NE 억제 | >90 % | 88 % | Wells 2025 ERJ |

---

## Shiny 앱 탭 구성

| 탭 | 내용 |
|----|------|
| 1. 환자 프로파일 | 기저 생화학·폐·간 상태 요약, 치료군 설정 |
| 2. 혈청/ELF AAT | 보충요법 PK, 항-NE 능력, 11 µM 역치 |
| 3. 폐 프로테아제 | 중성구, 자유 NE, MMP-12, Aα-Val360 |
| 4. 폐 구조·기능 | CT 폐밀도(PD15), FEV1, GOLD, 악화율 |
| 5. 간 | Z-AAT 중합체, globule score, ALT, Metavir |
| 6. 시나리오 비교 | 9개 시나리오 비교 및 최종 결과표 |
| 7. 가상 임상시험 | RAPID 형태의 2군 가상시험 (관측값과 대조) |
| 8. 보정 체크 | 30개 보정/held-out 체크 표 |

---

## 실행 방법 (Quick Start)

```bash
# 1. 기계론적 지도
dot -Tsvg aatd_qsp_model.dot -o aatd_qsp_model.svg
dot -Tpng -Gdpi=150 aatd_qsp_model.dot -o aatd_qsp_model.png
```

```r
# 2. mrgsolve 모델 + 전체 검증 실행
install.packages(c("mrgsolve", "dplyr"))
source("aatd_mrgsolve_model.R")
main_aatd(".")        # aatd_calibration.csv, aatd_validation_output.txt 생성

# 3. Shiny 대시보드 (shiny + mrgsolve 만 필요)
shiny::runApp("aatd_shiny_app.R")
```

---

## 한계 (Limits)

- 보충요법 PK에 맞춘 청소율(0.44 L/d, 말기 t½ ≈ 6일)은 통상 인용되는 4.5–5.2일보다 느립니다.
- RAPID(−2.19)와 Danish-Dutch(−2.6) 위약군을 동시에 맞출 수는 없으며 모델은 그 사이에 있습니다.
- 섬유화 단계 변화는 `COL_HOM` 설정값에 매우 민감하며, 파지르시란 회귀 속도는 15명 공개표지 생검에 맞춰졌습니다.
- 악화, DLCO, SGRQ, HCC, SZ/MZ 유전자형, 흡입형 NE 억제제·교정제·유전자치료는 지도에만 있습니다.

전체 내용은 [`aatd_validation_report.md`](aatd_validation_report.md) 참조.

---

*모델 생성: Claude Code Routine (CCR) 2026-06-24 · 재구축·검증: 2026-12-11 (`claude-opus-5-5`)*
