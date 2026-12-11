# 강직성 척추염 (Ankylosing Spondylitis, AS) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 자가면역·류마티스
> **v2 (2026-12-11 검증 재구축)** — v1은 컴파일되지 않았고, 고쳐서 돌리면 모든 군에서 CRP가 15 → 860 mg/L로 폭주했다. 상세는 [as_validation_report.md](as_validation_report.md).

[![AS QSP Model](as_qsp_model.png)](as_qsp_model.svg)

| 파일 | 설명 |
|------|------|
| [as_qsp_model.dot](as_qsp_model.dot) / [.svg](as_qsp_model.svg) / [.png](as_qsp_model.png) | 기계론적 지도 (190 노드 · 10 클러스터, 억제 = tee 화살표) |
| [as_mrgsolve_model.R](as_mrgsolve_model.R) | mrgsolve 모델 명세 (33 ODE 구획, 단위 = 일) |
| [as_sim.R](as_sim.R) | 투여 요법 · 가상 환자군 · ASAS20/40 판정 · 장기 구조 시뮬레이션 함수 |
| [as_validation.R](as_validation.R) | 42개 검증 항목 → [as_calibration.csv](as_calibration.csv), [as_validation_output.txt](as_validation_output.txt) |
| [as_shiny_app.R](as_shiny_app.R) | Shiny 대시보드 (7탭) |
| [as_references.md](as_references.md) | 참고문헌 77편 (전부 PubMed 대조 확인, ★ 28+3편은 보정·검증용) |

## 개요

AS는 HLA-B27 양성(85–95 %), 장내 미생물 불균형과 연관된 부착부(enthesis)의 제3형 면역 질환이다. v2 모델은 환자 수준의 질환 구동력 D가 IL-23과 대식세포 TNF를 올리고, IL-17A가 **IL-23 의존(Th17)** 과 **IL-23 비의존(γδ T · ILC3 · MAIT)** 두 경로에서 나온다고 본다. 척추 부착부에서는 후자가 지배적(모델 85 %)이어서 **IL-23 차단(리산키주맙)은 실패하고 IL-17A 차단은 성공**한다. TNF와 IL-17A는 부착부 골염 병변을 곱셈적으로 공동 구동하며, IL-6 → CRP, RANKL → 파골세포 → 요추 골밀도 감소, COX-2/PGE2 → 염증성 요통을 만든다. **IL-6 차단은 CRP만 낮추고 증상은 못 바꾼다**(BUILDER-1/ALIGN). 골염이 가라앉은 자리에 지방 변성(repair tissue)이 남고 Wnt/BMP·PGE2-EP4 신호로 골화되어 신데스모파이트(mSASSS)가 된다. TNF가 유도한 DKK1이 Wnt를 누르는 "TNF 브레이크" 가설도 포함한다. 그 결과 TNF 억제제는 **처음 2년간 mSASSS 진행을 늦추지 못하고 4년 이후 약 40 % 늦춘다**(Haroon 2013).

## mrgsolve 모델 (v2)

- **PK 15 구획**: 아달리무맙 · 에타너셉트 (SC 1구획), 세쿠키누맙 (SC 2구획, Bruin 2017), 리산키주맙, 토파시티닙 · 우파다시티닙 (경구), 나프록센.
- **PD 18 구획**: IL23, TH17, INN(선천 IL-17 생산세포), IL17, TNF, IL6, CRP(t½ 19 h), ENT(부착부 골염), PGE2, SYM(BASDAI 척도 증상), DKK1, LES(느린 병변 기억), FM(지방 변성), MSASSS, RANKL, OC, BMD, PLB(위약 반응).
- **정상상태**: 무치료 환자는 닫힌 형태의 정상상태에서 출발한다(10년 drift < 1e-13). 계속 변하는 상태는 정의상 누적되는 mSASSS뿐이다.
- **가상 시험**: 환자 간 변이(D, CRP 반응성, 비염증성 증상 바닥, 염증 증상 폭, 경로 의존도, 위약 반응, 구조 진행 인자)와 ASAS 4개 영역의 측정 잡음을 넣는다. 각 영역에 ASAS20/40 규칙을 그대로 적용한다.
- **치료 시나리오 10개**: 위약, 나프록센, 아달리무맙, 에타너셉트, 세쿠키누맙, 토파시티닙, 우파다시티닙, 리산키주맙, IL-6R 차단, 아달리무맙+나프록센.

### 주요 결과 (N = 800 가상 환자, `as_validation_output.txt`)

| 시험 | 지표 | 관찰값 | 모델 |
|---|---|---|---|
| ATLAS wk12 | ASAS20 / BASDAI50, 아달리무맙 | 58.2 / 45.2 % | 65.0 / 43.6 % |
| Davis 2003 wk12 | ASAS20, 에타너셉트 | 59 % | 63.3 % |
| MEASURE 2 wk16 | ASAS20, 세쿠키누맙 150 mg | 61 % | 65.0 % |
| Deodhar 2021 wk16 | ASAS20 / ASAS40, 토파시티닙 | 56.4 / 40.6 % | **69.4** / 34.9 % |
| SELECT-AXIS 1 wk14 | ASAS40, 우파다시티닙 (위약 대비 차이) | 52 % (+26) | 45.0 % (+36) |
| Baeten 2018 wk12 | ASAS40 차이, 리산키주맙 | −2.5 % p | +1.4 % p |
| BUILDER-1 wk12 | IL-6R 차단 | ASAS20 +9.8 % p (n.s.), CRP 정상화 | +0.0 % p, CRP ×0.18 |
| OASIS | 무치료 mSASSS / 2년 | 2.0 | 2.30 |
| Haroon 2013 | TNFi 진행 감소 (4년 이후) | OR 0.52 | 속도 비 0.60 (0–2년 0.98) |

검증 42개 중 40개 통과. 놓친 2개: 토파시티닙 ASAS20(+13 % p), 기저 ASDAS에 대한 mSASSS 기울기(0.16 vs 0.72).

## Shiny 대시보드

`shiny::runApp("as_shiny_app.R")` (이 디렉토리에서 실행). 탭: 환자 프로파일 · PK · 염증(PD) · 임상 엔드포인트(가상 시험, 공개 시험값 표시) · 시나리오 비교 · 바이오마커 · 구조(mSASSS/BMD 장기). 기전 스위치로 IL-23 의존 분율, TNF 브레이크, PGE2-EP4 골형성 기여, IL-6R 차단을 바꿀 수 있다.

## 실행

```r
setwd("ankylosing-spondylitis")
source("as_sim.R")
mod <- as_load_model()
vp  <- as_vpop(600)
as_rates(as_trial(mod, "SEC", vp, week = 16))
as_typical(mod, "ADA", days = 168)          # typical patient
source("as_validation.R"); tab <- AS_validate()
```

---
*교육·연구용 반정량적 QSP 모델이며 임상 의사결정에 직접 사용할 수 없다.*
