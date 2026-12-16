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
- **우스테키누맙(항IL-12/23)**: p40 소단위 차단 → Th1/Th17 분화 억제 (UNIFI/CERTIFI)
- **베돌리주맙(항α4β7 인테그린)**: 장 선택적 림프구 귀소 차단 (GEMINI 시험)
- **우파다시티닙(JAK1 억제제)**: IL-6·IL-12·IL-23 신호 억제 → 범사이토카인 억제 (U-EXCEL)
- **아자티오프린/6-MP(티오퓨린)**: 퓨린 합성 억제 → 증식 림프구 억제, 생물학제제와 병용으로 항체 형성 억제

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [cd_qsp_model.dot](cd_qsp_model.dot) | Graphviz 기계론적 지도 소스 (141 노드 / 223 엣지 / 10 클러스터, 억제 화살표 32개) |
| [cd_qsp_model.svg](cd_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [cd_qsp_model.png](cd_qsp_model.png) | PNG 이미지 (150 dpi) |
| [cd_model_code.R](cd_model_code.R) | mrgsolve 모델 사양 (30 구획). 아래 세 파일이 모두 이 파일을 source 합니다 |
| [cd_mrgsolve_model.R](cd_mrgsolve_model.R) | 시뮬레이션 드라이버 (9개 치료 시나리오 · 가상 집단 · 반응자 보강) |
| [cd_validation_check.R](cd_validation_check.R) | 검증 배터리 (PASS/MISS/FAIL) |
| [cd_validation_report.md](cd_validation_report.md) | 2026-12-16 검증 보고서 |
| [cd_shiny_app.R](cd_shiny_app.R) | Shiny 대시보드 |
| [cd_references.md](cd_references.md) | 참고문헌 (62편, PubMed 링크 61/61 검증) |

## mrgsolve 모델 (ODE Model)

- **구획 구조 (30 상태)**: 약물 PK 15구획 — 인플릭시맙(2구획 + 항약물항체 ATI), 아달리무맙(SC 데포 + 중심), 우스테키누맙(SC 데포 + 2구획), 베돌리주맙, 아자티오프린 데포 → 6-TGN, 프레드니손 데포 → 프레드니솔론, 우파다시티닙 데포 + 중심 / 질환 PD 15구획 — 상피 장벽, TNF-α, IL-12/23 p40, IL-17A, IL-6, Th1, Th17, Treg, 점막 호중구, 점막 염증 지수(MI), CRP, 분변 칼프로텍틴, 헤모글로빈, 골밀도, 위약 항
- **질환은 파라미터 하나다**: 건강한 점막과 중증 크론병을 가르는 것은 관강 항원 부하 `AGL` 하나뿐입니다. CDAI·CRP·칼프로텍틴·헤모글로빈을 포함한 모든 기저치는 그 부하에서 네트워크가 수렴하는 **정상상태 해**이며, 초기조건에 써 넣은 숫자가 아닙니다. 따라서 '무치료' 곡선은 모델이 그렇게 말하기 때문에 평평합니다.
- **주요 치료 시나리오 (9개)**: 무치료 · 프레드니손 감량요법 · 인플릭시맙 · 아달리무맙 · 우스테키누맙 · 베돌리주맙 · 우파다시티닙 · 아자티오프린 · 인플릭시맙+AZA
- **보정/근거**: PK는 Fasanmade 2011(IFX), Ternant 2015(ADA), Adedokun 2022(UST), Rosario 2017(VDZ), Osterman 2006(6-TGN). 관해율은 가상 집단(N=500)에서 ACCENT I · CHARM · IM-UNITI · GEMINI 2 · U-ENDURE · SONIC의 **반응자 보강 유지 요법 지표**에 보정했고, 유도 요법 지표(Targan 1997 · CLASSIC-I · UNITI-2 · U-EXCEL)는 검증용으로 남겨 두었습니다. 자세한 내용은 [검증 보고서](cd_validation_report.md) 참조

## Shiny 대시보드 (Dashboard)

8개 탭으로 구성: (1) 환자 프로파일 — 중증도 파라미터 하나가 모든 지표에 어떻게 반영되는지; (2) 약동학 — 혈중 농도·표적 점유율·항약물항체; (3) 사이토카인과 T세포 — 유리 TNF-α, 유리 p40, IL-17A/IL-6, Th1/Th17/Treg, 상피 장벽; (4) 임상 엔드포인트 — CDAI, SES-CD, HBI, 점막 염증; (5) 시나리오 비교 — 9가지 치료 전략; (6) 바이오마커 — CRP, 칼프로텍틴, 헤모글로빈, 골밀도; (7) 가상 집단 — 관해율·반응률·CDAI 분포 밴드; (8) 모델과 보정 — 보정 표적과 한계

앱은 `cd_mrgsolve_model.R`을 source 하므로 대시보드·시뮬레이션·검증이 **같은 방정식**을 사용합니다.

## 실행 방법 (Usage)

```r
# 모든 시나리오 실행 + 가상 집단 요약 (스크립트 모드)
# CD_SCRIPT=1 Rscript cd_mrgsolve_model.R

source("cd_mrgsolve_model.R")        # mod, cd_patient(), cd_population() 등을 제공
bl  <- cd_baseline(5.0)              # 중등도-중증 환자의 정상상태 해
out <- cd_run(cd_regimens(52)[["Infliximab"]], agl = 5.0, weeks = 52)
plot(out$time / 7, out$cdai, type = "l", xlab = "Week", ylab = "CDAI")

# 검증 배터리
# Rscript cd_validation_check.R

# Shiny 대시보드
shiny::runApp("cd_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링
dot -Tsvg cd_qsp_model.dot -o cd_qsp_model.svg
```

## 참고문헌 (References)

자세한 인용은 [cd_references.md](cd_references.md) 참조 (62편; PubMed 링크가 있는 61편은 2026-12-16에 제목 대조로 전수 확인, 나머지 1편은 PubMed에 등재되지 않은 ODEPACK 단행본 장).

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다. 2026-12-16 검증 내역과 알려진 한계는 [cd_validation_report.md](cd_validation_report.md)에 있습니다.*
