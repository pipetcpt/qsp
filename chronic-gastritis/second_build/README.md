# 만성 위염 (Chronic Gastritis) — 독립 2차 빌드 (cross-check)

> **독립 2차 빌드.** 같은 날 다른 세션이 공식(canonical) v2를 먼저 푸시했습니다([../README.md](../README.md)). 이 빌드는 그 결과를 보지 않고 v1에서 따로 다시 만든 것이며, 교차검증용으로 보관합니다. 공식 모델은 변경하지 않았습니다.
> An independent second rebuild written in a parallel run of the validation routine without seeing the canonical v2; kept as a cross-check. Report: [cgast_validation_report.md](cgast_validation_report.md).

[![CGAST QSP Model](cgast_qsp_model.png)](cgast_qsp_model.svg)

## 개요 (Overview)

*Helicobacter pylori* 감염에 의한 만성 위염을 다루는 모델입니다. 다음 네 층을 하나의 ODE 시스템(시간 단위: 시간, 28개 구획)으로 연결했습니다.

- 위산 억제제(PPI·vonoprazan)와 항생제의 PK/PD
- 위 내 pH에 따라 달라지는 균 증식과 살균
- 점막 염증(IL-8 → 호중구 활성, Th1/Treg → 단핵구 침윤)과 가스트린·펩시노겐
- Correa 연쇄(위축 → 장상피화생 → 위암 위험)

## 모델 구조 (v2)

| 블록 | 상태변수 | 기전 |
|---|---|---|
| PPI | PGUT, PCEN, PUMP | CYP2C19 유전형별 청소율. 활성 양성자펌프를 비가역적으로 억제하며, 펌프 반감기는 36 h. |
| Vonoprazan | VGUT, VCEN, VEFF | 가역적 K⁺-경쟁 차단(효과 구획). 반감기 7.7 h. |
| 항생제 | AGUT ACEN · CGUT CCEN · MGUT MCEN · TGUT TCEN · BIS | 아목시실린·클래리트로마이신·메트로니다졸·테트라사이클린·비스무트 |
| 균 | HPL | log10 균량. AMX·CLR·TET는 증식 중인 균만 살균하며, 증식 분율은 pH에 의존(pH 5.3에서 반최대). 균량이 log10 < 0이 되면 박멸로 판정(흡수 상태). |
| 점막 | IL8, ACT, IL1B, TREG, TH1, MNC | cagA·IL1B 유전형이 염증 강도를 조절 |
| 생리 | GAS, PGI, PGII | 가스트린–pH 음성 되먹임, 펩시노겐 I/II |
| Correa | ATR, IM | 위축은 염증 손상에 비례하며 나이가 들수록 빨라짐. 제균 후 IM 바닥까지 재생. IM은 거의 비가역. |
| 결과 | CUMGC | 위암 위험 ∝ 나이 × (위축 + 1.96 × IM) × (1 + 활동성 염증) |

감염자는 공변량별로 정확한 정상상태에서 시작합니다(5년 drift ≤ 2×10⁻¹⁶). 가상 인구는 두 가지입니다.
- 제균 임상시험용 `cgast_vpop()`: 지역별 CYP2C19 분포, 클래리트로마이신·메트로니다졸 내성, cagA 상태
- 자연경과용 `cgast_nhpop()`: 5세 감염, IL1B 유전형, 위축 감수성

## 보정과 검증

- 11개 파라미터를 각각 하나의 출처에 보정했습니다: Kagami 2016(pH), el-Omar 1993(가스트린), Furuta 1998(유전형별 2제요법), PHALCON-HP, Pylera 3상, Kuipers 1995, Kodama 2012, de Vries 2008.
- 보정에 쓰지 않은 검증 지표 49개 중 30개를 맞췄습니다(1.5배 이내 또는 95 % CI 이내).
  - 맞춘 것: pH 유지시간 비율(HTR) 7/7, 산 분비·가스트린, PHALCON-HP 비내성균 vonoprazan 3제·2제, 클래리트로마이신 내성균 vonoprazan 3제·2제, 펩시노겐 비 변화 등
  - 놓친 것: 7일 요법(일본 시험에서 25–40 %p 과소 예측), 제균 후 위축 회복 속도, IM 감소, 위암 예방 효과(RR 0.46 대 0.66, 과대 예측), 일본인 위암 발생률(과소 예측)
- 참고문헌 87편은 모두 PubMed로 확인했습니다.

| 시나리오 (서구, per-protocol, CLR 내성 18 %, MTZ 내성 35 %) | 제균율 |
|---|---|
| 무치료 · PPI 단독 | 0 % |
| 표준 3제 (OME+AMX+CLR 14일) | 79 % |
| 비스무트 4제 (OME+BIS+MTZ+TET 10일) | 96 % |
| 동시 4제 (OME+AMX+CLR+MTZ 14일) | 98.5 % |
| Vonoprazan 3제 14일 | 89.5 % |
| Vonoprazan 2제 14일 | 82 % |

## 파일 (Files)

| 파일 | 설명 |
|------|------|
| [cgast_mrgsolve_model.R](cgast_mrgsolve_model.R) | mrgsolve ODE 모델 v2, 요법 생성기, 가상 인구, 시나리오 |
| [cgast_calibrate.R](cgast_calibrate.R) / [output](cgast_calibration_output.txt) | 파라미터 보정 |
| [cgast_validate.R](cgast_validate.R) / [output](cgast_validation_output.txt) / [anchors.csv](cgast_validation_anchors.csv) | 검증 |
| [cgast_shiny_app.R](cgast_shiny_app.R) / [test](cgast_shiny_test.R) | Shiny 대시보드(7개 탭)와 testServer 테스트 |
| [cgast_qsp_model.dot](cgast_qsp_model.dot) · [svg](cgast_qsp_model.svg) · [png](cgast_qsp_model.png) | 기계론적 지도(175 노드, 11 클러스터) |
| [cgast_references.md](cgast_references.md) | 참고문헌 87편 |
| [cgast_validation_report.md](cgast_validation_report.md) | 검증 보고서 |

## 실행 방법 (Usage)

```r
source("cgast_mrgsolve_model.R")
mod <- cgast_model()
pop <- cgast_vpop(300, "west")
cgast_erad(mod, pop, regimen(vpz = c(20, 2), amx = c(1000, 2), clr = c(500, 2), days = 14))
shiny::runApp("cgast_shiny_app.R")
```
```bash
Rscript cgast_validate.R > cgast_validation_output.txt
dot -Tsvg cgast_qsp_model.dot -o cgast_qsp_model.svg; dot -Tpng -Gdpi=150 cgast_qsp_model.dot -o cgast_qsp_model.png
```

---
*교육·연구 목적의 QSP 모델이며 실제 임상 의사결정에 직접 사용할 수 없습니다.*
