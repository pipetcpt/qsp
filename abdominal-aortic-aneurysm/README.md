# 복부 대동맥류 (Abdominal Aortic Aneurysm, AAA) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 심혈관

[![AAA QSP Model](aaa_qsp_model.png)](aaa_qsp_model.svg)

## 개요 (Overview)

복부 대동맥류(AAA)는 복부 대동맥의 최대 직경이 3 cm 이상으로 비정상적으로 확장된 상태로, 70세 이상 남성에서 유병률이 약 4–8%에 달한다. 핵심 발병기전은 대동맥 중막의 평활근세포(VSMC) 소실, 엘라스틴·콜라겐 등 세포외기질(ECM)의 MMP(기질금속단백분해효소) 매개 분해, 그리고 대식세포·T세포 주도의 만성 벽내 염증이다. 대동맥 직경이 5.5 cm를 초과하거나 급속 확장(>1 cm/년)이 있으면 파열 위험이 현저히 증가하며, 파열 시 사망률은 80% 이상이다. 독시사이클린(MMP 억제), 스타틴(항염증·ROS 저감), 베타차단제(혈역학적 부하 완화)가 주요 약물 개입 표적이다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| ECM 분해 | MMP-9, MMP-2 활성화 → 엘라스틴·콜라겐 분해 | 대동맥 벽 강도 저하, 직경 확장 |
| 만성 염증 | 대식세포 활성, TNF-α, ROS 생성 | VSMC 세포사멸, 벽내 염증 지속 |
| VSMC 소실 | 세포사멸 가속 · 증식 저하 | 중막 약화 |
| 혈역학적 스트레스 | 혈류 난류, 복강내압 전달 | 벽 응력 증가, ILT 형성 |
| 산화 스트레스 | ROS → NF-κB 활성 | MMP 전사 촉진, VSMC 손상 |
| 혈전내강 형성 | 혈소판 활성, 피브린 축적 | ILT 성장, 벽 영양 결핍 |
| 스타틴 효과 | NF-κB 억제, ROS 저감, MMP 하향 | 진행 억제 |

## 주요 약물 표적 (Drug Targets)

- **독시사이클린 (Doxycycline)**: MMP-2/9 억제·벽내 호중구 감소. 동물모델에서는 AAA 진행을 억제했으나 사람 RCT(PHAST 2013, N-TA3CT 2020)에서는 성장 억제 효과 없음
- **스타틴 (Statins)**: 플레이오트로픽 항염증 효과, NF-κB 억제 및 ROS 감소 (메타분석상 성장 억제 유의하지 않음; 심혈관 사망 감소 목적으로 권고)
- **베타차단제 (Beta-blockers, 예: Propranolol)**: 수축기 혈압 및 ΔP/Δt 감소 → 벽 응력 저감 (PAT 2002: 성장 차이 유의하지 않음, 내약성 불량)
- **ACE 억제제/ARB**: 안지오텐신 II 매개 MMP 유도 억제, 혈압 관리 (TEDY 2020: 텔미사르탄 SBP −8.9 mmHg, 성장 차이 유의하지 않음)
- **항혈소판제/항응고제**: ILT 확장 억제

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [aaa_qsp_model.dot](aaa_qsp_model.dot) | Graphviz 기계론적 지도 소스 (149 노드 / 14 클러스터, 방향성 그래프, 활성 → / 억제 ⊣) |
| [aaa_qsp_model.svg](aaa_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [aaa_qsp_model.png](aaa_qsp_model.png) | PNG 이미지 (150 dpi) |
| [aaa_mrgsolve_model.R](aaa_mrgsolve_model.R) | mrgsolve ODE 모델 v2 (21 구획 / 8 시나리오 / 임상시험 재현) |
| [aaa_shiny_app.R](aaa_shiny_app.R) | Shiny 대시보드 (8 탭; 모델 파일을 직접 source) |
| [aaa_references.md](aaa_references.md) | 참고문헌 55편 (모든 PMID를 PubMed E-utilities로 검증) |
| [aaa_validation_report.md](aaa_validation_report.md) | 2026-12-09 검증 보고서 (발견된 결함·수정·재현 결과) |

## mrgsolve 모델 (ODE Model, v2)

- **구획 구조 (21개, 시간 단위 = 시간[h])**: 독시사이클린 4구획(장·중심·말초·대동맥벽), 심바스타틴산 2, 프로프라놀롤 2, 텔미사르탄 3 + 대동맥벽 대식세포·ROS·MMP-9·MMP-2·VSMC·엘라스틴·콜라겐·벽재 혈전(ILT)·최대직경·누적 파열 위험 10개 PD 구획
- **핵심 성장 법칙**: dD/dt = G40 · (LOAD/CAPACITY)^0.84 (+ 흡연 +0.35, 당뇨 −0.51 mm/년). LOAD = 라플라스 벽응력(SBP × 반지름) × 맥동항, CAPACITY = 콜라겐 85 % + 잔여 엘라스틴 15 % (확립된 AAA에서는 중막 엘라스틴 대부분이 이미 소실)
- **치료 시나리오 (8개)**: ① 자연경과 ② 독시사이클린 100 mg BID (N-TA3CT) ③ 독시사이클린 100 mg QD (PHAST) ④ 프로프라놀롤 (PAT) ⑤ 심바스타틴 ⑥ 텔미사르탄 (TEDY) ⑦ 스타틴+텔미사르탄 ⑧ 3제 병용
- **보정/검증**: RESCAN 성장률(30 mm 1.28 → 50 mm 3.61 mm/년)과 파열 위험(5 mm당 ×1.91), Sweeting 2012 공변량(여성 파열 ×4, 흡연 ×2), 그리고 음성 결과 RCT(N-TA3CT·PHAST·PAT·TEDY)와 스타틴 메타분석을 재현. 모델은 "MMP를 억제해도 성장이 거의 줄지 않는" 임상 결과를 구조적으로 설명함 — 확립된 AAA의 하중 지지 능력은 독시사이클린 감수성이 낮은 대식세포 유래 콜라겐 분해(MMP-1/-8/-12/-13·카텝신)에 좌우되기 때문

## Shiny 대시보드 (Dashboard)

8개 탭: 환자 프로파일(직경·혈압·심박·흡연·당뇨·성별) · PK(4개 약물, 정상상태 Cmax/Cmin) · PD 벽 생물학 · 임상 엔드포인트(직경·성장률·SBP·누적 파열) · 시나리오 비교 · 바이오마커 · 임상시험 검증(모델 vs 관찰 성장비) · 모델 설명.

## 실행 방법 (Usage)

```r
# 저장소 루트 또는 이 디렉토리에서
source("abdominal-aortic-aneurysm/aaa_mrgsolve_model.R")     # 보정 표·시험 재현·시나리오 출력
shiny::runApp("abdominal-aortic-aneurysm/aaa_shiny_app.R")
```
```bash
dot -Tsvg aaa_qsp_model.dot -o aaa_qsp_model.svg
dot -Tpng -Gdpi=150 aaa_qsp_model.dot -o aaa_qsp_model.png
```

## 참고문헌 (References)

자세한 인용은 [aaa_references.md](aaa_references.md) 참조 (55편, 전부 PubMed 검증).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
