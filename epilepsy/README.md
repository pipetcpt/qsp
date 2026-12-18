# Epilepsy (뇌전증) QSP Model

**분류**: 신경학 | 만성 신경계 질환
**버전**: 2.0 (2026-12-18 검증 재구축; v1.0 2026-06-21)
**검증**: [epi_validation_report.md](epi_validation_report.md) — 64개 정량 검증 중 56개 통과 (구조 6/6, 적합 14/14, 예측 36/44), 참고문헌 80/80 PMID 확인

---

## 개요

뇌전증은 비유발성 발작이 반복되는 만성 신경계 질환이며 (ILAE 2014), 전 세계 유병률은 약 0.6–0.8%입니다. 신규 진단 환자의 약 47%는 첫 항발작제로 발작이 소실되지만, 첫 약제에 반응하지 않은 환자가 이후 약제로 발작이 소실될 가능성은 크게 낮아집니다 (Kwan & Brodie 2000). 약 3분의 1은 약물 저항성입니다.

이 모델은 항발작제 4종(VPA, LEV, CBZ, LTG)과 IV 로라제팜, 에베롤리무스의 PK, 약물 상호작용, 표적 결합(Na 채널 차단, SV2A 점유, VPA 효과, mTORC1 억제)을 환자별 발작 위험도로 연결합니다. 가상 환자군으로 신규 진단 코호트, 보조요법 RCT, 뇌전증지속증(SE) 시험을 재현합니다.

## 기계론적 지도

[![Epilepsy QSP Model](epi_qsp_model.png)](epi_qsp_model.svg)

11개 클러스터, 147개 노드: 유전적 원인 · 후천적 원인 · 이온채널 · GABA 억제계 · 글루타메이트 흥분계 · 발작 네트워크 · 약동학 · 표적 결합 · 약물 저항성 · SE 모듈 · 임상 판독. 이중 테두리는 25개 ODE 상태, tee 화살표는 억제, 회색 점선은 모델링하지 않은 요소입니다.

## mrgsolve 모델 (`epi_mrgsolve_model.R`)

- **25 ODE**, 시간 단위는 hours입니다.
  - VPA: 알부민 포화 결합
  - LEV: 2구획 + 뇌 효과부위
  - CBZ: CBZ-E 대사체와 효소 유도 상태(자가유도, LTG·VPA 상호작용)
  - LTG: VPA 억제와 유도제 영향
  - 로라제팜, 에베롤리무스 + mTORC1
  - VPA 효과, BBB P-gp, 위약, 누적 발작, SUDEP 위험(예시값), GABA-A 수용체, SE 지속 확률
- **발작 위험도**: `rate = LAM0 · exp(−DTH/σ) · [(1−FMT)+FMT·MTOR] · (1−PLAC)`. σ는 모든 약물에 공통인 내재 중증도입니다.
- **무처치 환자는 정확한 고정점**입니다 (2년 표류 0). 질병 변형 항은 없습니다 (MESS).
- 헬퍼 함수: `oral()`, `ltg_titration()`, `cbz_titration()`, `iv()`, `sim1()`, `epi_vpop()`, `epi_trial()`, `epi_newdx()`, `epi_se()`, `epi_scenarios()`.
- 치료 시나리오 10개 (`Rscript epi_mrgsolve_model.R`): 무처치 · CBZ 600 · LTG 200 · LEV 2000 · VPA 1000 · VPA+LTG · CBZ+LTG · 약물 저항성 환자의 CBZ+LEV 3000 · TSC 환자의 CBZ+에베롤리무스 · TSC 환자의 CBZ 단독. SE 프로토콜 1개.

## 보정 요약

| 출처 | 관찰 | 모델 |
|---|---|---|
| Kwan 2000 첫 약물 발작소실 | 47% | 44% (적합) |
| Cereghino 2000 LEV 1000 / 3000 반응률 | 33.0 / 39.8% | 35.5 (적합) / 37.2% |
| Brodie 1995 LTG vs CBZ | 39 vs 38% | 차이 −0.4%p (적합) |
| EXIST-3 저/고노출 반응률 | 28.2 / 40.0% | 26.2 (적합) / 34.8% |
| Alldredge 2001 위약 / 로라제팜 | 21.1 / 59.1% | 21.3 / 55.5% (적합) |
| ESETT LEV 60 mg/kg | 47% | 48% (SE 가중치 적합; 만성 가중치를 그대로 쓰면 74%) |
| Matsuo 1993 LTG 500 mg 중앙값 감소 | 36% | 23% (미달: 같은 기전 병용의 포화) |

## Shiny 앱 (`epi_shiny_app.R`)

`shiny::runApp("epi_shiny_app.R")`로 실행합니다. 9개 탭: 환자 프로파일 · PK · 표적 결합 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커·TDM · 가상 임상시험 · 뇌전증지속증 · About. 모델 파일을 source하므로 검증된 모델만 실행됩니다. 검사 스크립트: `epi_shiny_testserver.R`, `epi_shiny_test.js`.

## 파일

| 파일 | 내용 |
|---|---|
| `epi_qsp_model.dot/.svg/.png` | 기계론적 지도 |
| `epi_mrgsolve_model.R` | ODE 모델, 가상 환자군, 시험 엔진 |
| `epi_shiny_app.R` | 대시보드 |
| `epi_validation_checks.R` → `epi_validation_results.txt` | 64개 정량 검증 |
| `epi_validation_report.md` | 검증 보고서 |
| `epi_references.md` | 참고문헌 80개 (PubMed 확인) |

## 한계

국소 뇌전증만 다룹니다. 부작용·내약성 모델이 없고, P-gp 기질 계수와 SUDEP 위험식은 가정값입니다. 연구·교육용이며 실제 투약 결정에 사용해서는 안 됩니다.
