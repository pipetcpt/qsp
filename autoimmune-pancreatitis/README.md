# 자가면역 췌장염 (Type 1 Autoimmune Pancreatitis, AIP) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 분류: 소화기·간담도 · 상위 라이브러리 → [../README.md](../README.md)
> **검증 (2026-12-12, Claude Code · `claude-opus-5-5`)**: v1은 컴파일되지 않았고, 패치하면 치료하지 않은 질환이 30일 안에 저절로 사라지는데도 외분비 기능은 0.15 %로 떨어졌으며, IgG4 단위가 정상치 이하였습니다. v2로 재구축했고 56개 검증 항목 중 54개를 통과합니다 → [aip_validation_report.md](aip_validation_report.md)

[![AIP QSP Model](aip_qsp_model.png)](aip_qsp_model.svg)

## 개요 (Overview)
1형 AIP는 IgG4 관련 질환(IgG4-RD)의 췌장 표현형입니다. 림프형질세포 침윤, 소용돌이(storiform) 섬유화, 폐쇄성 정맥염과 혈청 IgG4 상승(진단 기준 > 135 mg/dL)이 특징이고, 약 60 %에서 IgG4 관련 경화성 담관염(IgG4-SC)으로 폐쇄성 황달이 동반됩니다. 스테로이드에 거의 모두 반응하지만(관해율 98–99 %), 중단 후 재발이 흔합니다(3년 내 약 58 %). 재발 관리에는 저용량 유지 스테로이드, 아자티오프린, 리툭시맙(항-CD20), 이네빌리주맙(항-CD19, MITIGATE 2025)이 쓰입니다. 2형 AIP는 IgG4와 무관한 별개 질환이라 이 모델의 범위 밖입니다.

## 모델 구조 (v2, 24 ODE, 시간 단위 = 일)
| 모듈 | 상태변수 | 핵심 |
|------|----------|------|
| 약동학 | PG PC GCE · AG MP TGN · R1 R2 · I1 I2 | 프레드니솔론(효과 구획), AZA→6-MP→6-TGN(TPMT), 리툭시맙·이네빌리주맙 2구획 |
| 자가면역 | AT TM | 자가반응 CD4 T세포(Tfh2 + CD4 CTL)의 쌍안정 자기증폭. B세포가 항원제시세포로 필요하고(WB), 기억 저장소(TM)가 재파종하여 재발을 일으킵니다. TM은 B세포 고갈로 줄어듭니다. |
| B세포·IgG4 | BN PB LL IG4 | CD20+ B세포 → CD19low CD20− 형질모세포 → 장수 형질세포 → 혈청 IgG4 (mg/dL) |
| 췌장·담관 | INF BD BILI PSC FIB ACI | 염증/종대, 담관 염증과 빌리루빈, 성상세포, 섬유화, 선포 질량과 FE-1 |
| 내분비 | BET HBA | 베타세포 기능(가역적 염증 + 섬유화 손실), 스테로이드 인슐린 저항성, HbA1c |

## 주요 검증 결과 (전체: [aip_calibration.csv](aip_calibration.csv))
| 표적 | 문헌 | 모델 |
|------|------|------|
| 3년 재발: 26주 중단 / 5 mg 유지 (Masamune 2017 RCT) | 57.9 % / 23.3 % | 55.2 % / 16.7 % |
| 리툭시맙 유도만 / 2년 유지 시 3년 재발 (Majumder 2018) | 45 % / 11 % | 32.9 % / 11.4 % |
| 리툭시맙 단독: 반응률, IgG4 감소 (Carruthers 2015) | 97 %, −54 % | 98.6 %, −65.6 % |
| 이네빌리주맙 + 8주 감량: 52주 내 flare (MITIGATE) | 10 % (위약 60 %) | 2.8 % (위약 79.2 % ✗) |
| 스테로이드 12주 관해 / 2주 종대 50 % 감소 | 98 % / 전원 | 95.1 % / 100 % |
| FE-1 발병 시 → 스테로이드 후 (Frulloni 2010) | 107 → 237 µg/g | 81 → 271 µg/g |
| IgG4 1년 정상화 (Tabata 2011) | 46 % | 42 % |

미달 2건(MITIGATE 위약군 flare, Carruthers 완전관해)과 모델 한계는 [검증 보고서](aip_validation_report.md) 5절에 있습니다.

## 치료 시나리오 (기준 환자, 3년; [aip_scenarios.csv](aip_scenarios.csv))
① 무치료 ② 프레드니솔론 0.6 mg/kg 감량 + 5 mg 3년 유지 ③ 26주 중단 ④ 저용량 20 mg 유도 ⑤ 리툭시맙 1 g ×2 단독 ⑥ 리툭시맙 유도 + 3개월마다 2년 유지 ⑦ 이네빌리주맙 + 8주 감량 ⑧ 8주 감량 단독 ⑨ 재발 경향 환자: 중단 후 아자티오프린 ⑩ 스테로이드 저항 환자: 3개월에 리툭시맙 추가

## 파일
| 파일 | 설명 |
|------|------|
| [aip_mrgsolve_model.R](aip_mrgsolve_model.R) | mrgsolve 모델 v2, 가상 환자군, 임상시험 재현, `aip_validate()` |
| [aip_shiny_app.R](aip_shiny_app.R) | Shiny 대시보드 9탭 (환자 · PK · 면역 PD · 췌장·담관 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 코호트·보정 · 설명) |
| [aip_qsp_model.dot](aip_qsp_model.dot) / [svg](aip_qsp_model.svg) / [png](aip_qsp_model.png) | 기계론적 지도 (106 노드, 10 클러스터, 이중 테두리 = ODE 상태) |
| [aip_references.md](aip_references.md) | 참고문헌 46편 (PubMed 검증 완료) |
| [aip_validation_report.md](aip_validation_report.md) | 검증 보고서 |

## 실행 방법 (Usage)
```r
source("aip_mrgsolve_model.R")             # 모델 컴파일
v <- aip_validate(write = FALSE)            # 56개 검증 항목 (~25 초)
s <- aip_scenario_run(2)                    # 시나리오 2 (3년)
shiny::runApp("aip_shiny_app.R")            # 대시보드
```
```bash
Rscript aip_mrgsolve_model.R                # 전체 검증 + CSV/텍스트 출력
dot -Tsvg aip_qsp_model.dot -o aip_qsp_model.svg
dot -Tpng -Gdpi=150 aip_qsp_model.dot -o aip_qsp_model.png
```

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
