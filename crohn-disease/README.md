# 크론병 (Crohn's Disease, CD) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도

[![CD QSP Model](cd_qsp_model.png)](cd_qsp_model.svg)

## 개요 (Overview)

크론병은 소장·대장을 포함한 소화관 어느 부위에도 발생할 수 있는 전층성(transmural) 만성 염증성 장 질환으로, 전 세계적으로 약 300만 명 이상이 이환되어 있으며 젊은 성인에서 호발한다. Th1/Th17 주도의 과도한 면역 반응이 TNF-α·IL-12/23·IL-17의 사이토카인 네트워크를 통해 장벽 투과성 증가와 전층성 육아종 형성을 유발한다. 항TNF 생물학제제(인플릭시맙·아달리무맙)가 생물학적 치료의 기반이며, 항IL-12/23(우스테키누맙), 항인테그린(베돌리주맙), JAK 억제제(우파다시티닙)가 추가 치료 옵션으로 확립되어 있다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| Th1 과활성화 | IL-12 → Th1 분화 → IFN-γ, TNF-α 분비 | 전층성 육아종 염증 |
| Th17 경로 | IL-23 → Th17 → IL-17, IL-22 분비 | 장벽 손상, 점막 면역 이상 |
| TNF-α 중심 염증 | TNF-α → NF-κB → 사이토카인 캐스케이드 | 궤양, 협착, 누공 형성 |
| 장벽 기능 저하 | 밀착연접 단백질(ZO-1·클로딘) 감소 | 세균 전위, 내독소혈증 |
| 골수 이동·호중구 침윤 | IL-8, MIP-1α → 호중구 모집 | 점막 손상, 분변 칼프로텍틴 ↑ |
| 장간막 지방조직 염증 | 크리핑 지방 → 아디포카인·사이토카인 분비 | 질환 위치 결정, 협착 촉진 |
| 골 대사 이상 | 스테로이드 + 만성 염증 → BMD 감소 | 골다공증 위험 |

## 주요 약물 표적 (Drug Targets)

- **항TNF 항체(인플릭시맙·아달리무맙·세르톨리주맙)**: TNF-α 중화 → NF-κB 억제, 점막 치유 촉진
- **우스테키누맙(항IL-12/23)**: p40 소단위 차단 → Th1/Th17 분화 억제 (UNITI/CERTIFI)
- **베돌리주맙(항α4β7 인테그린)**: 장 선택적 림프구 귀소 차단 (GEMINI 시험)
- **우파다시티닙(JAK1 억제제)**: IL-6·IL-12·IL-23 신호 억제 → 범사이토카인 억제 (U-EXCEL)
- **아자티오프린/6-MP(티오퓨린)**: 퓨린 합성 억제 → 증식 림프구 억제, 생물학제제와 병용으로 항체 형성 억제

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [cd_qsp_model.dot](cd_qsp_model.dot) | Graphviz 기계론적 지도 소스 (154 노드 / 11 클러스터, 억제는 T자 화살표) |
| [cd_qsp_model.svg](cd_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [cd_qsp_model.png](cd_qsp_model.png) | PNG 이미지 (150 dpi) |
| [cd_mrgsolve_model.R](cd_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (28 구획, 시간 단위 일, 10개 치료 시나리오, 가상 환자군·가상 임상시험 함수) |
| [cd_validation_check.R](cd_validation_check.R) | 검증 스크립트 — 구조·PK·보정·예측 79개 항목 (`Rscript cd_validation_check.R`) |
| [cd_validation_results.csv](cd_validation_results.csv) | 검증 결과 표 |
| [cd_validation_report.md](cd_validation_report.md) | 2026-12-16 재검증 보고서 |
| [cd_shiny_app.R](cd_shiny_app.R) | Shiny 대시보드 (8개 탭, 모델 파일을 source) |
| [cd_references.md](cd_references.md) | 참고문헌 78편 (PubMed 전수 확인) |

## mrgsolve 모델 v2 (ODE Model)

- **약물 PK (13 구획)**: 인플릭시맙 2구획 + 항인플릭시맙 항체(ATI), 아달리무맙·우스테키누맙 SC 저장소+중심, 베돌리주맙 2구획(선형+포화 소실), 우파다시티닙·프레드니솔론(1일 평균 PK), 아자티오프린 → 적혈구 6-TGN. 알부민 저하와 ATI가 인플릭시맙 청소율을 높임.
- **질환 (15 구획)**: 항원 전위(BAC), 활성 골수세포(APC), TNF, IL-12/23 p40, IL-6, 점막 Th1·Th17·Treg, 호중구, 궤양 부담(→ SES-CD), 증상 상태(→ CDAI), CRP, 분변 칼프로텍틴, 알부민, 헤모글로빈.
- 무치료 상태는 모든 환자 표현형에서 정확한 평형점이며, 피드백 고리는 쌍안정성이 없도록 조정되어 약물 중단 시 질환이 재발함.
- **보정**: Targan 1997, CLASSIC-I, SONIC(관해·점막치유·ATI), UNITI-1/-2, GEMINI 2, U-EXCEL에 맞춤. ACCENT I, CHARM, IM-UNITI, GEMINI 2 유지, U-EXCEED, U-ENDURE, SEAVUE, Munkholm 1994는 예측으로만 비교.
- **결과**: 79개 중 61개 통과 (구조 10/10, PK 14/14, 보정 21/28, 예측 16/27). 기록된 미달 항목: 높은 위약 관해율과 위약 유지군(자연 관해가 모델에 없음), 우스테키누맙의 시간 경과(6주 반응 과대, 52주 관해 과소), 우파다시티닙 내시경 반응 과대. 자세한 내용은 [cd_validation_report.md](cd_validation_report.md).

## Shiny 대시보드 (Dashboard)

8개 탭: (1) 환자 프로파일 — TNF/IL-23 의존도, 귀소 비율, 면역원성, 기저 CDAI·SES-CD·CRP·칼프로텍틴; (2) PK — 항체·소분자 농도, TNF 중화율·α4β7 점유율, ATI; (3) 면역 네트워크 — 사이토카인, T세포, 선천면역, 궤양; (4) 임상 엔드포인트 — CDAI, HBI; (5) 시나리오 비교 — 10개 치료 전략; (6) 바이오마커 — CRP, 칼프로텍틴, 알부민, 헤모글로빈; (7) 가상 임상시험 — 집단별 관해율; (8) 모델 설명.

## 실행 방법 (Usage)

```r
source("cd_mrgsolve_model.R")          # 모델 빌드 + 대표 환자 10개 시나리오 출력
CD_SOURCE_ONLY <- TRUE; source("cd_mrgsolve_model.R")   # 모델만 로드
out <- cd_run(cd_reg$ifx(364))          # 인플릭시맙 5 mg/kg q8w, 1년
shiny::runApp("cd_shiny_app.R")         # 대시보드
```
```bash
Rscript cd_validation_check.R           # 79개 검증 항목
dot -Tsvg cd_qsp_model.dot -o cd_qsp_model.svg
dot -Tpng -Gdpi=150 cd_qsp_model.dot -o cd_qsp_model.png
```

## 참고문헌 (References)

자세한 인용은 [cd_references.md](cd_references.md) 참조 (78편, 2026-12-16 PubMed 전수 확인).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
