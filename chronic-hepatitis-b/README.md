# 만성 B형 간염 (Chronic Hepatitis B, CHB) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도

[![CHB QSP Model](chb_qsp_model.png)](chb_qsp_model.svg)

## 개요 (Overview)

만성 B형 간염(CHB)은 전 세계 약 2억 9,600만 명이 감염된 공중보건 문제로, 간경변 및 간세포암(HCC)의 주요 원인이다. HBV는 감염 간세포 핵 내에 cccDNA(공유결합 폐환형 DNA)를 형성하여 항바이러스제 치료 후에도 지속되며, 면역 관용기·면역 활성기·비활성기 등 자연경과가 복잡하다. 뉴클레오시드/뉴클레오타이드 유사체(엔테카비르·테노포비르)는 바이러스 복제를 억제하여 간섬유화 진행을 늦추고, 페그인터페론-α2a는 면역 조절과 직접 항바이러스 작용을 병행한다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| cccDNA 지속·전사 | 핵내 cccDNA → pgRNA → HBV DNA 복제 사이클 | 바이러스 지속, 면역 회피 |
| 면역 관용·T세포 소진 | CTL 소진, 면역 관문(PD-1/Tim-3) 발현 증가 | 만성화, 면역 활성기 전환 지연 |
| 선천 면역 억제 | HBV의 IFN 신호 차단(cGAS-STING) | 초기 바이러스 제거 실패 |
| 간세포 손상 | CTL 매개 세포용해, ALT 상승 | 간염 급성 악화 위험 |
| 간성상세포(HSC) 활성화 | TGF-β, TNF-α → HSC → 콜라겐 합성 | 간섬유화(F0→F4) 진행 |
| HCC 발생 위험 | 고바이러스혈증, 간경변, HBsAg 지속 | 연간 HCC 위험 0.5~3% |
| HBsAg 생산·분비 | cccDNA 전사 + 통합 HBV DNA | 혈청 HBsAg 양성 지속 |

## 주요 약물 표적 (Drug Targets)

- **엔테카비르(ETV)**: dNTP 경쟁 → HBV 역전사효소 억제, 내성 장벽 높음
- **테노포비르 디소프록실(TDF) / TAF**: 뉴클레오타이드 유사체 → HBV DNA 중합효소 억제
- **페그인터페론-α2a(Peg-IFN)**: 선천·적응 면역 활성화 + 직접 항바이러스, HBsAg 소실 가능성
- **siRNA/ASO (연구 중)**: HBsAg mRNA 분해 → HBsAg 혈청 농도 감소 → 면역 회복 유도
- **캡시드 조립 억제제(CAM)**: 새로운 기전, cccDNA 보충 차단

## 모델 구성 파일 (Model Files)

> **v2 (2026-12-14 재검증).** v1 모델은 컴파일되지 않았고, 패치 후에도 무치료 환자가 28일 만에
> HBV를 제거했으며 6개 시나리오가 모두 동일했습니다. 상세 내용은
> [chb_validation_report.md](chb_validation_report.md) 참조.

| 파일 | 설명 |
|------|------|
| [chb_qsp_model.dot](chb_qsp_model.dot) | Graphviz 기계론적 지도 소스 (129 노드 / 11 클러스터 / 43개 억제 엣지) |
| [chb_qsp_model.svg](chb_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [chb_qsp_model.png](chb_qsp_model.png) | PNG 이미지 (150 dpi) |
| [chb_mrgsolve_model.R](chb_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (26 구획, 단위 = 일, 가상환자 생성기 포함) |
| [chb_calibrate.R](chb_calibrate.R) | 전역 파라미터 보정 (출력: `chb_calibration_output.txt`) |
| [chb_validate.R](chb_validate.R) | 검증 실행 (출력: `chb_validation_output.txt`, `chb_validation_anchors.csv`) |
| [chb_shiny_app.R](chb_shiny_app.R) | Shiny 대시보드 (8개 탭, 모델 파일을 직접 source) |
| [chb_references.md](chb_references.md) | 참고문헌 57편 (전부 PubMed 기록에서 생성·검증) |
| [chb_validation_report.md](chb_validation_report.md) | v1 결함 목록과 v2 검증 결과 |

## mrgsolve 모델 (ODE Model)

- **시간 단위**: 모든 상태가 **일(day)** 단위 (v1은 시간/일 혼용으로 용량이 24일마다 투여됨).
- **PK (13 구획)**: 엔테카비르(ETV 중심·말초·간세포 ETV-TP), 테노포비르(TDF/TAF → TFV 중심·말초·TFV-DP),
  페그인터페론 알파-2a(SC·중심), 전사체 억제제(siRNA/ASO, SC·간).
- **바이러스·숙주 (10 구획)**: 비감염 간세포 H, 감염 간세포 I, 세포당 cccDNA C, 캡시드 rcDNA R,
  혈청 HBV DNA V, HBsAg S, 통합 DNA 유래 HBsAg 풀 Z, HBeAg, 효과 T세포 E, 소진 X.
- **임상 (3 구획)**: ALT, METAVIR 섬유화, 누적 HCC 위험.
- **정확한 정상상태**: 환자별 설정값(V0·I0·S0·FZ·EA0·E0·X0)으로부터 감염·생산·면역 상수를
  `$MAIN`에서 해석적으로 풀기 때문에, 무치료 환자는 10년간 표류가 0입니다. 비감염 간도 고정점입니다.
- **약물 작용**: 핵산유사체는 역전사만 차단(cccDNA·HBsAg에 직접 작용하지 않음), Peg-IFN은 cccDNA 전사
  억제 + cccDNA 분해 + 효과세포 증식 자극, 전사체 억제제는 cccDNA와 통합 DNA 유래 전사체를 모두 분해.
- **보정**: Chang 2006 / Lai 2006(ETV), Lau 2005(Peg-IFN), Hou 2024(xalnesiran), Tsiang 1999(동역학),
  Zoutendijk 2011(HBsAg 감소), REVEAL(Chen 2006 / Iloeje 2006). 보정에 쓰지 않은 검증 앵커는
  `chb_validate.R`에서 비교합니다.

## Shiny 대시보드 (Dashboard)

8개 탭: (1) 환자 프로파일 — 표현형·설정값·치료 레지멘; (2) PK — 실제 투여 간격의 약물 농도와 라벨 비교표;
(3) 바이러스·항원 동태 — HBV DNA·HBsAg·HBeAg·cccDNA; (4) 면역·간 — 효과세포·소진·ALT·감염세포·통합 풀;
(5) 임상 엔드포인트 — 섬유화·HCC 위험(무치료 대조 포함); (6) 시나리오 비교 — 가상 임상시험;
(7) 바이오마커 — 정량 HBsAg 변화와 Peg-IFN 반응 예측; (8) 검증 — 앵커 표.

## 실행 방법 (Usage)

```r
source("chb_mrgsolve_model.R")                 # 모델 + 가상환자 생성기
vp  <- chb_screen(chb_vp(200, "eplus"))        # HBeAg 양성 가상집단
out <- chb_run(vp, chb_dose("ETV", 0, 336), end = 336)
shiny::runApp("chb_shiny_app.R")               # 대시보드
```
```bash
Rscript chb_validate.R          # 검증 앵커 재계산
dot -Tsvg chb_qsp_model.dot -o chb_qsp_model.svg
dot -Tpng -Gdpi=150 chb_qsp_model.dot -o chb_qsp_model.png
```

## 참고문헌 (References)

[chb_references.md](chb_references.md) — 57편, 전부 PubMed E-utilities로 확인 (v1은 55편 중 9편만 일치).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
