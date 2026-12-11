# 원형 탈모증 (Alopecia Areata, AA) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 피부
> **v2 — 2026-12-11 재검증 완료** (Claude Code · `claude-opus-5-5`). 상세: [aa_validation_report.md](aa_validation_report.md)

[![AA QSP Model](aa_qsp_model.png)](aa_qsp_model.svg)

## 개요 (Overview)

원형 탈모증(AA)은 모낭을 표적으로 하는 T세포 매개 자가면역 질환으로, 평생 누적 발생 위험은 약 2%이다. 성장기 모낭 구(bulb)의 면역 특권(MHC-I 발현 억제)이 붕괴되면 CD8⁺NKG2D⁺ T세포가 모낭을 공격한다. 핵심 증폭 고리는 **IFN-γ → (JAK1/JAK2) → 모낭 pSTAT1 → IL-15·MHC-I·CXCL10 ↑ → (JAK1/JAK3) → CD8 pSTAT5 → CD8 이펙터 증식 → IFN-γ**이다(Xing 2014). 비반흔성이어서 공격이 멈추면 모낭은 다시 성장기로 들어가지만, 피부에 남은 상주 기억 CD8 T세포 때문에 약을 끊으면 재발한다. 바리시티닙(JAK1/2), 리틀레시티닙(JAK3/TEC 공유결합), 데우룩솔리티닙(JAK1/2)이 승인되었다.

## mrgsolve 모델 v2 (ODE, 시간 단위 = 시간)

| 블록 | 상태 변수 (20) |
|------|----------------|
| PK | 바리시티닙 GUT/CEN/PER, 리틀레시티닙 GUT/CEN, **JAK3 자유 분율(공유결합 비활성화)**, 토파시티닙 GUT/CEN |
| JAK-STAT 고리 | IFN-γ, 모낭 pSTAT1, IL-15, CD8 pSTAT5, CXCL10, MHC-I/NKG2DL, CD8⁺NKG2D⁺ 이펙터, 상주 기억 CD8 (모두 무치료=1) |
| 모낭 | 이영양성/정지 모낭, 재성장 1단계, 재성장 2단계 (정상 성장기 = 나머지), AUC 추적 |

- **SALT = 100 × (정지 + 재성장1 + 0.5 × 재성장2)**. 환자의 기저 SALT로부터 손상률 KD를 `$MAIN`에서 이분법으로 구해, 무치료 상태가 정확한 고정점이 된다(3년 드리프트 0).
- 반응률(SALT ≤20)은 가상 환자군(`aa_pop`)으로 계산: 기저 SALT 50–100(45%는 95 이상), 약물 청소율·JAK 경로 의존도·공격 역치의 개인차, 일부 환자의 자연 관해.
- 치료 시나리오 9개: 위약, 바리시티닙 2/4 mg, 리틀레시티닙 10/30/50 mg 및 200 mg 4주 부하 후 30/50 mg, 토파시티닙 5 mg bid. 중단·재치료 시뮬레이션 포함.

### 보정·검증 요약 (22/25 통과)

| 지표 | 모델 | 관찰 | 역할 |
|------|------|------|------|
| BRAVE-AA1 36주 SALT≤20 (위약/2 mg/4 mg) | 4.0 / 21.0 / 38.0 % | 6.2 / 22.8 / 38.8 % | 보정 |
| BRAVE-AA2 36주 SALT≤20 | 6.8 / 24.3 / 41.3 % | 3.3 / 19.4 / 35.9 % | 검증 |
| ALLEGRO 24주 SALT≤20 (50 mg) | 23.8 % | 23 % | 보정 |
| ALLEGRO 30 mg · 200→50 · 200→30 · 위약 | 13.8 · 29.0 · 18.5 · 2.0 % | 14 · 31 · 22 · 2 % | 검증 |
| BRAVE-AA1 중단 후 혜택 소실 (4주/8주/152주) | 0 / 7.9 / 86 % | 0 / 10–11 / 80 % | 보정 |
| 토파시티닙 3개월 ≥50% 개선 | 48 % | 32 % | 검증 — **미달(과대 예측)** |
| 토파시티닙 중단 후 재발까지 | 15주 | 8.5주 | 검증 — **미달(느림)** |
| ALLEGRO 2a상 SALT30 (200→50) | 67 % | 50 % (90% CI 38–62) | 분포 보정 — **미달** |

## 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [aa_qsp_model.dot](aa_qsp_model.dot) / [.svg](aa_qsp_model.svg) / [.png](aa_qsp_model.png) | 기계론적 지도 (168 노드, 12 클러스터 + 범례, 150 dpi) |
| [aa_mrgsolve_model.R](aa_mrgsolve_model.R) | mrgsolve v2 모델 + 가상 임상시험·검증 함수 |
| [aa_shiny_app.R](aa_shiny_app.R) | Shiny 대시보드 (7 탭; 모델 파일을 직접 source) |
| [aa_calibration.csv](aa_calibration.csv) · [aa_validation_output.txt](aa_validation_output.txt) | 보정·검증 결과 |
| [aa_validation_report.md](aa_validation_report.md) | 검증 보고서 (v1 결함, v2 변경, 남은 한계) |
| [aa_references.md](aa_references.md) | 참고문헌 54편 (PMID 전부 확인) |

## 실행 방법 (Usage)

```r
source("aa_mrgsolve_model.R")
o <- aa_run("bari4", weeks = 36)               # 단일 환자
aa_trial("bari4", week = 36, idata = aa_pop(400))  # 가상 임상시험
main_aa()                                      # 전체 검증 → aa_calibration.csv
shiny::runApp("aa_shiny_app.R")
```
```bash
Rscript aa_mrgsolve_model.R
dot -Tsvg aa_qsp_model.dot -o aa_qsp_model.svg && dot -Tpng -Gdpi=150 aa_qsp_model.dot -o aa_qsp_model.png
```

---
*본 모델은 교육·연구 목적의 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
