# 셀리악병 (Celiac Disease, CD) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 소화기·간담도

[![CD QSP Model](cd_qsp_model.png)](cd_qsp_model.svg)

## 개요 (Overview)
셀리악병은 HLA-DQ2/DQ8 양성 유전적 소인을 가진 개인에서 글루텐(밀·보리·호밀의 글리아딘/글루테닌)이 소장 점막의 자가면역 반응을 유발하여 융모 위축과 흡수 불량을 초래하는 전신 자가면역 질환입니다. 서양에서 유병률은 인구의 약 1%(진단율은 훨씬 낮음)에 달하며, 조직 트랜스글루타미나제(tTG)에 의한 탈아미드 글루텐 펩타이드(DGP)가 HLA-DQ에 제시되어 CD4 Th1/Th17 반응을 촉발합니다. 완전한 글루텐 제거식(GFD)이 유일한 승인 치료이며, 장벽 투과성 차단제(라라조타이드), tTG2 억제제(ZED1227), 항-IL-15 항체(AMG714) 등 신약이 개발 중입니다.

## 핵심 병태생리 경로 (Key Pathways)
| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| 장 투과성 증가 | 조누린 상향 조절, 밀착연접 손상 → 글리아딘 통과 | 고유판 글루텐 유입 |
| tTG2 탈아미드화 | tTG2 → 글리아딘 Gln→Glu → 항원성 극대화 | HLA-DQ2/8 결합 효율 증가 |
| HLA-DQ2/8 제시 | DC → CD4+ Th1/Th17 활성화 | IFN-γ·IL-17 기반 점막 손상 |
| IL-15 매개 IEL 활성화 | IL-15 → NK-T 유사 IEL → 상피세포 직접 세포독성 | 융모 상피 파괴 |
| B세포·자가항체 생성 | tTG2 IgA 자가항체, 항DGP IgA/IgG | 진단 바이오마커, 추가 조직 손상 |
| 영양소 흡수 불량 | 융모 위축 → 흡수 면적 감소 | 철·엽산·칼슘·비타민D 결핍 |

## 주요 약물 표적 (Drug Targets)
- **글루텐 제거식 (GFD)**: 항원 제거 → 면역 반응 소실 — 유일한 표준 치료
- **라라조타이드 아세테이트 (장벽 보호제)**: 밀착연접 조절 → 장 투과성 감소 — 0.5 mg TID 증상 개선(2015), 3상(CedLara)은 2022년 무익성으로 중단(회사 발표)
- **ZED1227 (TG2 억제제)**: TG2 공유결합 비활성화 → DGP 생성 차단 — 2상(CEC-3, 10–100 mg)에서 글루텐 유발 점막 손상 완화
- **AMG 714 (항-IL-15)**: IL-15 중화 → IEL 증가 억제 — 2a상에서 VH:CrD 일차 평가변수 미충족

## 검증 상태 (Validation status)
**2026-12-13 검증 — FAIL → PASS (v2.0), 35/41 checks.** v1은 컴파일되지 않았고(`$CAPTURE`에 구획 포함), 수정 후에도 무치료 항-tTG가 무한 증가(2년 2×10⁷ U/mL)하고 건강 대조의 철·골밀도가 매년 증가했으며 모든 치료군이 정상 점막에서 시작해 회복을 보여줄 수 없었습니다. v2는 일 단위 24-상태 모델로 재구축했습니다. 상세: [cd_validation_report.md](cd_validation_report.md) · 루트 [validation.md](../validation.md).

## 모델 구성 파일 (Model Files)
| 파일 | 설명 |
|------|------|
| [cd_qsp_model.dot](cd_qsp_model.dot) | Graphviz 기계론적 지도 소스 (130 노드 / 10 클러스터; 억제 = tee 화살표) |
| [cd_qsp_model.svg](cd_qsp_model.svg) · [cd_qsp_model.png](cd_qsp_model.png) | 렌더링 (PNG 150 dpi) |
| [cd_mrgsolve_model.R](cd_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (24 상태, 시간 단위 day, 9개 시나리오) |
| [cd_fit.R](cd_fit.R) · [cd_fit.csv](cd_fit.csv) · [cd_fit_output.txt](cd_fit_output.txt) | 파라미터 보정 (각 파라미터 ↔ 문헌 수치 1개) |
| [cd_validation.R](cd_validation.R) · [cd_calibration.csv](cd_calibration.csv) · [cd_validation_output.txt](cd_validation_output.txt) | 구조·보정·외부(held-out) 검증 41항목 |
| [cd_shiny_app.R](cd_shiny_app.R) · [cd_shiny_test.R](cd_shiny_test.R) | Shiny 대시보드 (7탭) 및 testServer 테스트 |
| [cd_references.md](cd_references.md) | 참고문헌 66편 (PubMed 전수 확인) |

## mrgsolve 모델 v2.0 (ODE Model)
- **구획**: 약물(라라조타이드 장관강, ZED1227 점막, AMG 714 피하→혈청) · 항원(장관 펩타이드, 고유판 천연/탈아미드 펩타이드, 투과성, 활성 TG2) · 면역(글루텐 특이 기억 CD4 풀, 효과 CD4, IFN-γ, IL-15, IEL, TG2 특이 B세포 도움, 형질세포, 혈청 항-tTG IgA) · 조직(융모 높이, 음와 깊이, 만성 리모델링) · 후유증(저장철, Hb, 요추 T-score, 위장관 증상)
- **시나리오**: ① 비치료(10 g/일) ② 엄격 GFD ③ 비의도 노출 150 mg/일 ④ 순응 불량 1 g/일 ⑤ 3 g×14일 글루텐 챌린지(Leffler 2013) ⑥ 50 mg×90일 미세 챌린지(Catassi 2007) ⑦ ZED1227 100 mg + 3 g×6주(CEC-3) ⑧ AMG 714 300 mg q2w + 챌린지(Lähdeaho 2019) ⑨ 라라조타이드 1 mg TID + 2.7 g×6주(Kelly 2013)
- **보정**: Leffler 2013(챌린지 동역학), Catassi 2007(10/50 mg), Rubio-Tapia 2010(성인 점막 회복 2년 34 %, 5년 66 %; 가상 집단), Gidrewicz 2017(혈청 정상화), Annibale 2001(Hb·페리틴 회복), CEC-3(ZED1227), Lähdeaho 2019(AMG 714)
- **주요 한계**: 소아의 빠른 회복(Wahab 2002) 미재현, 라라조타이드 효과 미재현(항원 포화), CEC-3 IEL 용량반응 과소 — 보고서 참조

## Shiny 대시보드 (Dashboard)
환자 프로파일 · PK · 면역 PD · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 임상시험/보정 (7탭). shiny, mrgsolve, dplyr, tidyr, ggplot2만 사용합니다.

## 실행 방법 (Usage)
```r
# celiac-disease/ 에서
source("cd_mrgsolve_model.R")          # cd_mod, cd_diagnosis(), cd_treated(), cd_run(), cd_run_scenarios()
res <- cd_run_scenarios()
shiny::runApp("cd_shiny_app.R")
```
```bash
Rscript cd_fit.R > cd_fit_output.txt               # 약 4분
Rscript cd_validation.R > cd_validation_output.txt # 약 5초
Rscript cd_shiny_test.R
dot -Tsvg cd_qsp_model.dot -o cd_qsp_model.svg && dot -Tpng -Gdpi=150 cd_qsp_model.dot -o cd_qsp_model.png
```

## 참고문헌 (References)
자세한 인용은 [cd_references.md](cd_references.md) 참조 (66편, 2026-12-13 PubMed 전수 확인).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
