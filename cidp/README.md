# 만성 염증성 탈수초성 다발신경병증 (Chronic Inflammatory Demyelinating Polyneuropathy, CIDP) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 신경

[![CIDP QSP Model](cidp_qsp_model.png)](cidp_qsp_model.svg)

## 개요 (Overview)

CIDP는 말초신경 말이집(수초)을 자가면역 기전으로 파괴하는 진행성/재발성 신경병증으로, 인구 10만 명당 약 1~8명에서 발생한다. 병원성 자가항체(항-노도파라노딘, 항-컨탁틴 등)와 T세포 매개 염증이 협력하여 슈반세포와 수초를 공격하며, 축삭 손상이 누적되면 비가역적 장애로 이어진다. IVIG(정맥 내 면역글로불린)가 1차 표준 치료이며, 스테로이드·혈장교환·리툭시맙이 대안이고, FcRn 억제제(에프가르티지모드)가 최신 승인 치료제이다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| 자가항체 생성·보체 활성화 | 병원성 IgG → 보체 경로 → 막 공격 복합체 | 수초 손상, 신경 전도 차단 |
| T세포(Th1/Th17) 침윤 | IFN-γ, IL-17 → 내피 투과성 ↑ → 신경내막 침윤 | 탈수초, 부종 |
| FcRn 매개 IgG 항상성 | FcRn ↑ → 병원성 IgG 반감기 연장 | 자가항체 지속 |
| 수초 손상·탈락 | 슈반세포 손상 → 수초 분절 탈락 | 신경전도속도(NCV) 감소 |
| 재수초화 억제 | 염증 지속 → 슈반세포 분화 억제 | 비가역적 장애 진행 |
| 축삭 변성 | 만성 탈수초 → 축삭 허혈·에너지 고갈 | 근력 저하, 위축 |
| 신경섬유 손상 마커 | NfL(혈청 신경필라멘트 경쇄) 상승 | 질환 활성도·치료 반응 모니터링 |

## 주요 약물 표적 (Drug Targets)

- **IVIG(정맥 내 면역글로불린)**: FcγR 차단, Fc-FcRn 경쟁 → 자가항체 분해 촉진, Treg 증가, 보체 억제
- **코르티코스테로이드(프레드니솔론)**: T세포·B세포 억제, 혈액신경장벽 투과성 감소
- **혈장교환(PLEX)**: 직접 자가항체·보체 제거
- **리툭시맙(RTX)**: CD20 표적 → B세포 고갈 → 항체 생산 감소 (난치성 CIDP)
- **에프가르티지모드(Efgartigimod)**: FcRn 차단 → 전체 IgG(자가항체 포함) 반감기 단축 (ADHERE 시험)

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [cidp_qsp_model.dot](cidp_qsp_model.dot) | Graphviz 기계론적 지도 소스 (205 노드 / 14 클러스터, 억제 간선은 `arrowhead=tee`) |
| [cidp_qsp_model.svg](cidp_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [cidp_qsp_model.png](cidp_qsp_model.png) | PNG 이미지 (150 dpi) |
| [cidp_mrgsolve_model.R](cidp_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (34 구획 / 13개 시나리오 / 300명 가상 임상시험) |
| [cidp_shiny_app.R](cidp_shiny_app.R) | Shiny 대시보드 (8개 탭, 모델 파일을 직접 source) |
| [cidp_references.md](cidp_references.md) | 참고문헌 (61편, PubMed 전수 검증) |
| [cidp_validation_report.md](cidp_validation_report.md) | 검증 보고서 (2026-12-15, v1 FAIL → v2 PASS) |

## mrgsolve 모델 v2 (ODE Model)

2026-12-15 검증 과정에서 v1이 **컴파일조차 되지 않았고**, 수동으로 고친 뒤에도
무치료 환자가 저절로 회복하는 문제가 확인되어 전면 재작성했습니다. 자세한 내용은
[검증 보고서](cidp_validation_report.md) 참조.

**세 가지 핵심 구조**

1. **쌍안정(bistable) 자가반응 T세포 클론** — 신경 손상 → 신생 항원(neo-epitope) 방출 →
   클론 증식 → 추가 손상의 양성 되먹임 고리. 환자는 `$MAIN`에서 해석적으로 계산한
   **만성 질환 고정점(fixed point) 위에 정확히 초기화**되므로, 무치료 시뮬레이션은
   완만한 축삭 소실을 제외하면 정상 상태를 유지합니다. 치료가 분리선(separatrix)을
   넘기면 약물 없는 관해가 되고, 하류 효과기만 억제하면 중단 시 재발합니다.
2. **두 개의 독립적 체액성 축** — 보체 고정형 IgG1/IgG3 항수초 항체(고전적 CIDP,
   CD20 음성 장수명 형질세포 유래)와 비보체 고정형 IgG4 항결절 항체(항-NF155/CNTN1
   결절병증, CD20 양성 단수명 형질모세포 유래). 리툭시맙이 IgG4 결절병증에는 듣고
   고전적 CIDP에는 실망스러운 이유가 이 구조에서 자동으로 따라 나옵니다.
3. **가역적 전도 차단 vs 비가역적 축삭 소실** — 전도 차단(τ ≈ 3일)이 IVIG·혈장교환의
   빠른 반응과 중단 후 빠른 재발을 담당하고, 축삭 밀도(수개월~수년)가 회복되지 않는
   장애의 바닥을 정합니다.

**구획 구조 (34개)**: IgG PK(중심·말초·SC 저장소) + 프레드니솔론 경구 PK + 리툭시맙 +
에프가르티지모드(SC 저장소·혈장) + 아자티오프린 6-TGN + 혈장교환 상태 / 자가반응 T세포,
Treg, CD20+ 기억 B세포, 단수명 형질모세포, 장수명 형질세포, IgG1-IgG3 항체, IgG4 항체 /
보체, 대식세포, 혈액신경장벽 / 수초, 결절, 슈반세포 복구능, 전도 차단, 축삭 밀도, NfL /
CMAP, 운동신경전도속도 / MRC 합산점수, 조정 INCAT, I-RODS, 악력, 누적 악화, 치료 노출일

**치료 시나리오 (13개)**: 무치료(고전형·결절병증) · IVIG 2 g/kg 후 1 g/kg q3주(지속/24주
중단) · SCIG 0.4 및 0.2 g/kg 매주 · 프레드니솔론 60 mg 테이퍼 · 펄스 덱사메타손 ×6 ·
혈장교환 ×5 후 IVIG · 에프가르티지모드 PH20 SC 매주 · 아자티오프린 병용 ·
리툭시맙(항-NF155 결절병증 및 고전형)

**보정 근거**: ICE (Hughes 2008 *Lancet Neurol*), PATH (van Schaik 2018 *Lancet Neurol*),
ADHERE (Allen 2024 *Lancet Neurol*), PREDICT (van Schaik 2010 *Lancet Neurol*),
Hahn 1996 *Brain*, Querol 2015. 300명 가상 환자군에서 임상시험의 공개표지 도입기
반응 기준을 그대로 적용해 평가했으며, 35개 점검 중 24개 통과·6개 부분 통과·5개 실패
(실패는 대부분 "치료 지속 중 재발률 0 %"라는 하나의 체계적 한계에서 비롯 — 결정론적
모델이라 병발 감염·복약 비순응·투여 간 변동을 표현하지 못함).

## Shiny 대시보드 (Dashboard)

8개 탭: (1) 환자 프로파일 (2) 약물 PK (3) 면역 경로 (4) 신경 병리·전기생리 
(5) 임상 엔드포인트 (6) 시나리오 비교 (7) 바이오마커 (8) 임상시험 보정 기준.

v1 앱은 deSolve로 모델을 **두 번째로 다시 구현한 뒤 어떤 약물도 투여하지 않아**
6개 시나리오가 전부 동일한 곡선이었습니다. v2 앱은 `cidp_mrgsolve_model.R`의
모델 정의를 직접 source하고 모든 요법을 실제 mrgsolve dosing event로 투여하므로
앱과 모델이 서로 어긋날 수 없습니다.

## 실행 방법 (Usage)

```r
# 모델 + 13개 시나리오 + 가상 임상시험 전체 실행
source("cidp/cidp_mrgsolve_model.R")

# Shiny 대시보드 (저장소 루트에서)
shiny::runApp("cidp/cidp_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링
dot -Tsvg cidp/cidp_qsp_model.dot -o cidp/cidp_qsp_model.svg
dot -Tpng -Gdpi=150 cidp/cidp_qsp_model.dot -o cidp/cidp_qsp_model.png

# 참고문헌 PubMed 검증
python3 scripts/validate_refs.py cidp/cidp_references.md
```

## 참고문헌 (References)

자세한 인용은 [cidp_references.md](cidp_references.md) 참조 (61편, PubMed 61/61 검증 완료).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
