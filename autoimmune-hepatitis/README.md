# 자가면역 간염 (Autoimmune Hepatitis, AIH) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도

[![AIH QSP Model](aih_qsp_model.png)](aih_qsp_model.svg)

## 개요 (Overview)
자가면역 간염(AIH)은 자가반응 T세포가 간세포를 공격하고 자가항체(ANA, ASMA, LKM-1)와 고감마글로불린혈증을 동반하는 만성 자가면역 간질환입니다. 전 세계 유병률은 인구 10만 명당 약 10~17명으로 여성에서 더 흔하며, 치료하지 않으면 간경변·간부전으로 진행합니다. 핵심 발병기전은 자가반응 Th1/Th17 세포에 의한 간세포 직접 손상과 조절 T세포(Treg)의 기능 저하입니다. 1차 치료는 프레드니솔론 단독 또는 아자티오프린 병합이며, 난치성 환자에는 MMF 또는 리툭시맙이 사용됩니다.

## 핵심 병태생리 경로 (Key Pathways)
| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| 자가반응 T세포 활성화 | HLA-DR3/DR4, 분자 모방, CTLA-4 다형성 | 간세포 직접 세포독성 |
| Th1 주도 염증 | IFN-γ, TNF-α 과생성 | 간세포 괴사, ALT 급등 |
| Treg 기능 부전 | FoxP3 발현 감소, TGF-β 결핍 | 자가내성 소실, 만성 활성화 |
| B세포·자가항체 | ANA/ASMA/LKM-1, IgG 증가 | 간세포 추가 손상, 진단 마커 |
| 섬유화 진행 | TGF-β, stellate cell 활성화 | 간경변 위험 증가 |
| GR 매개 면역 억제 | 글루코코르티코이드 수용체, NF-κB 억제 | 스테로이드 유도 관해 |

## 주요 약물 표적 (Drug Targets)
- **프레드니솔론**: 글루코코르티코이드 수용체 → NF-κB·AP-1 억제, Treg 증진 — 1차 유도 치료
- **아자티오프린 → 6-TGN**: HGPRT 경로 → DNA 합성 억제, 림프구 증식 감소 — 유지 치료 표준
- **부데소니드**: 1차 통과 대사 고도 → 간 선택 작용, 전신 부작용 감소 — 비간경변 AIH
- **MMF/MPA**: IMPDH 억제 → T·B세포 증식 차단 — 아자티오프린 불내성 2차 치료
- **리툭시맙 (항-CD20)**: B세포 고갈 → 자가항체 감소 — 난치성·재발성 AIH

## 모델 구성 파일 (Model Files)
| 파일 | 설명 |
|------|------|
| [aih_qsp_model.dot](aih_qsp_model.dot) | Graphviz 기계론적 지도 소스 v2 (102 노드 / 10 클러스터 / 128 엣지, ODE 상태 26개 이중 테두리) |
| [aih_qsp_model.svg](aih_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [aih_qsp_model.png](aih_qsp_model.png) | PNG 이미지 (150 dpi) |
| [aih_mrgsolve_model.R](aih_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (26 상태, 시간 단위 일, 10개 시나리오, 가상환자 집단, 검증 함수) |
| [aih_shiny_app.R](aih_shiny_app.R) | Shiny 대시보드 (9 탭, 모델 파일을 source) |
| [aih_references.md](aih_references.md) | 참고문헌 56편 (PMID 전부 PubMed 대조 확인) |
| [aih_validation_report.md](aih_validation_report.md) | 2026-12-12 검증 보고서 (v1 FAIL → v2 PASS) |
| [aih_calibration.csv](aih_calibration.csv) · [aih_scenarios.csv](aih_scenarios.csv) · [aih_validation_output.txt](aih_validation_output.txt) | 보정·검증 결과 (47/47 통과) |

## mrgsolve 모델 (ODE Model, v2)
- **구획 구조 (26)**: 프레드니솔론(위장·혈장), 부데소니드(위장·전신, 문맥 초회통과), 간/전신 글루코코르티코이드 효과 구획, 아자티오프린 → 6-MP → 적혈구 6-TGN (TPMT가 6-MMP 쪽으로 우회시키므로 TPMT 저활성 시 6-TGN 증가), MMF → MPA, 리툭시맙 2구획 / 자가반응 T세포(역치형 자가증폭, 쌍안정), 조직상주 기억 T세포(약물 중단 후 재발의 원인), Treg, CD20+ B세포, 형질세포, 자가항체 역가, IgG, 괴사염증 활성, 간세포량, ALT, AST, 활성 성상세포, 섬유화 단계
- **시나리오 (10)**: 비치료, 프레드니솔론 단독(Soloway), 프레드니솔론+AZA(EASL), 부데소니드+AZA, 프레드니솔론+MMF(CAMARO), 2년 관해 후 전체 중단, AZA 2 mg/kg 단독 유지(Johnson), 스테로이드 불응 + 리툭시맙, TPMT 이형접합, 간경변 + 부데소니드
- **보정/검증 (47/47)**: Manns 2010 (부데소니드 60 % vs 프레드니손 38.8 %), CAMARO (MMF 56.4 % vs AZA 29.0 %), van Gerven 2013 (중단 후 재치료 59/73/81 %), Johnson 1995 (83 %), Stellon 1985, Dhaliwal 2012 (6-TGN), Hartl 2018 (간 탄성도), Czaja 2004 (섬유화 개선), Burak 2013 (리툭시맙), Soloway 1972. 한계는 검증 보고서 §5 참조

## Shiny 대시보드 (Dashboard)
환자 · PK · 면역 · 간·섬유화 · 임상 엔드포인트(완전 생화학 반응 CBR) · 시나리오 비교 · 바이오마커 · 코호트·보정 · 소개의 9개 탭. 기본 shiny + ggplot2만 사용합니다.

## 실행 방법 (Usage)
```r
source("aih_mrgsolve_model.R")          # 모델 컴파일 및 함수 로드
x0  <- aih_steady(aih_ref_par(), fib = 2) # 비치료 질환 정상상태
out <- aih_run(aih_ref_par(), events = aih_scenario_events(3), init = x0, end = 1095)
v   <- aih_validate(write = FALSE)        # 47개 검증 항목
shiny::runApp("aih_shiny_app.R")
```
```bash
Rscript aih_mrgsolve_model.R              # 전체 검증 재실행 (~40초)
dot -Tsvg aih_qsp_model.dot -o aih_qsp_model.svg
dot -Tpng -Gdpi=150 aih_qsp_model.dot -o aih_qsp_model.png
```

## 참고문헌 (References)
자세한 인용은 [aih_references.md](aih_references.md) 참조 (56편, 모두 PubMed 확인).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
