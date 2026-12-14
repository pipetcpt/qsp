# 만성 갑상선 기능 저하증 (Chronic Hypothyroidism, HYPO) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 내분비·대사
> **2026-12-14 재검증 (Claude Opus 5.5): FAIL → PASS (v2 재구축).** v1은 모델과 Shiny 앱 모두 컴파일되지 않았고,
> 고쳐서 돌리면 정상 상태부터 무너졌습니다 (LT4 100 µg → FT3 232 pmol/L). 상세: [hypo_validation_report.md](hypo_validation_report.md)

[![HYPO QSP Model](hypo_qsp_model.png)](hypo_qsp_model.svg)

## 개요 (Overview)

만성 갑상선 기능 저하증은 하시모토 갑상선염(자가면역)이나 갑상선 절제·방사성 요오드 치료 뒤에 갑상선 호르몬 분비가
줄어드는 질환입니다. TSH가 오르고 FT4가 떨어지며, 표준 치료는 레보티록신(LT4)입니다. v2 모델이 다루는 핵심 질문은
**"TSH가 정상이면 조직도 정상인가"** 입니다. LT4 단독요법 환자는 TSH가 정상이어도 FT4가 높고 FT3는 같거나 낮습니다
(Fish 1987, Jonklaas 2008, Gullo 2011). v2는 이를 말초 D2의 T4 유도 유비퀴틴화와 갑상선 T3 분비(20.6 %)의 상실로
설명하며, 두 기전 모두 지도와 ODE에 들어 있습니다.

## 모델 구성 (v2, 24 ODE · 시간 단위 h)

| 블록 | 상태 변수 | 근거 |
|---|---|---|
| 시상하부–뇌하수체 | TRH, PSIG(중추 T3 신호), TSH, CAPT(갑상선자극세포 분비능) | Werneck de Castro 2015, Leboeuf 2007 |
| 갑상선 | HTHY(기능 세포량), GHYP(비대), TPOAB | Dietrich 2016 (DT 2.75), Vanderpump 1995 |
| 호르몬 풀 | T4C, T4P, T3C, T3T, RT3, D2 | Nicoloff 1972, Pilo 1990, Maia 2005 |
| 약물 | GUT4, GUT3 (흡수된 LT4/LT3는 내인성 풀로 바로 유입) | Fish 1987 (F 0.81), Jonklaas 2015 |
| 판독값 | HR, LDL, REE, SYM, CTX, BMD, AFCUM, WT, TSHAUC | Biondi 1993, Danese 2000, al-Adsani 1997, Sawin 1994 |

- 정상 상태는 `$MAIN`에서 기준값을 역산해 정확히 맞춤 (2년 상대 드리프트 5.9e-10).
- 보정 파라미터 12개는 앵커 1개당 1개씩 맞춤 (`hypo_fit.R`). 검증은 `hypo_validate.R`: **34/42 적중** (보정 12/12 · 홀드아웃 16/24 · 구조 5/5).
- 기록된 불일치: 혈장 T3 방어가 실제보다 약함 (Biondi, al-Adsani), TRUST의 TSH 감소 과대, Arafah 에스트로겐 FT4, Bunevicius 맥박, TPOAb+ 정상 TSH 군의 진행.

## 시나리오 (`scenario_all(mod)`)

1. LT4 용량-반응 (갑상선 없음, 70 kg) · 2. 현성 하시모토: 전량 시작 vs 저용량 적정 · 3. TRUST형 무증상 갑저: LT4 50 µg vs 위약 ·
4. LT4 vs LT4+LT3 (Bunevicius 치환, 1회/2회 분할) · 5. 흡수: 칼슘·위염/PPI·주 1회 복용 · 6. TSH 억제 10년 (골밀도·심방세동) ·
7. LT4 중단 (방사성 요오드 준비, LT3 브리지) · 8. 하시모토 자연경과 20년 · 9. 경구 에스트로겐 (TBG ×1.7)

## 파일

| 파일 | 설명 |
|---|---|
| [hypo_mrgsolve_model.R](hypo_mrgsolve_model.R) | mrgsolve 모델 + `$ENV` 헬퍼·시나리오 (`mread()`로 읽음) |
| [hypo_fit.R](hypo_fit.R) | 보정 파라미터 12개 재현 |
| [hypo_validate.R](hypo_validate.R) → [hypo_validation_anchors.csv](hypo_validation_anchors.csv), [hypo_validation_output.txt](hypo_validation_output.txt) | 검증 하니스 |
| [hypo_shiny_app.R](hypo_shiny_app.R) / [hypo_shiny_test.R](hypo_shiny_test.R) | 9탭 대시보드 (모델 파일을 직접 읽음) / testServer 48/48 |
| [hypo_qsp_model.dot](hypo_qsp_model.dot) · [.svg](hypo_qsp_model.svg) · [.png](hypo_qsp_model.png) | 기계론적 지도: 119 노드 · 13 클러스터 · ODE 상태 24개 표시 |
| [hypo_references.md](hypo_references.md) | 참고문헌 52편 (PubMed 검증 52/52, 각 문헌의 역할 표기) |
| [hypo_validation_report.md](hypo_validation_report.md) | 검증 보고서 |

## 실행

```r
library(mrgsolve)
mod <- mread("hypo_mrgsolve_model.R")
e   <- mod@envir
pt  <- e$state_of(e$sim_patient(mod, list(HTHY0 = 0)))      # 갑상선 없음
out <- e$run_regimen(mod, pt, lt4 = 125, days = 180)         # LT4 125 µg/일
S   <- e$scenario_all(mod)                                   # 시나리오 9개
shiny::runApp("hypo_shiny_app.R")
```

```bash
Rscript hypo_validate.R && Rscript hypo_shiny_test.R
dot -Tsvg hypo_qsp_model.dot -o hypo_qsp_model.svg && dot -Tpng -Gdpi=150 hypo_qsp_model.dot -o hypo_qsp_model.png
```

---
*연구·교육용 모델입니다. 집단 평균에 보정되었으며 개별 환자의 용량 결정에 사용할 수 없습니다.*
