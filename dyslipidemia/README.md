# 이상지질혈증 (Dyslipidemia, DYSLIP) — QSP 모델 v2.0

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 내분비·대사
> **검증 기록 → [dyslip_validation_report.md](dyslip_validation_report.md)** (2026-12-18, v1.0 FAIL → v2.0 PASS)

[![DYSLIP QSP Model](dyslip_qsp_model.png)](dyslip_qsp_model.svg)

## 개요 (Overview)

이상지질혈증(Dyslipidemia)은 LDL 콜레스테롤 상승, HDL 감소, 중성지방 상승 등 지질 항상성의 이상으로 정의되며,
죽상동맥경화증과 심혈관질환의 핵심 위험인자입니다. 전 세계 성인의 약 40%가 이상지질혈증을 보유하며,
고LDL혈증은 심근경색 위험을 2~3배 높입니다.

핵심 병태생리는 간의 HMG-CoA 환원효소 활성, SREBP-2에 의한 스테롤 감지, LDL 수용체(LDLR)의 재순환,
PCSK9에 의한 LDLR 리소좀 분해, 장관 콜레스테롤 흡수, 담즙산 장간 순환입니다.

**이 모델의 핵심 구조**는 PCSK9가 LDL 수용체의 *흡수*를 막는 것이 아니라, 내재화된 수용체가
재순환되지 않고 리소좀으로 가는 **비율 φ(PCSK9)** 를 높인다는 점입니다 (Zhang 2007 JBC).
모든 PCSK9 표적 약물(에볼로쿠맙·알리로쿠맙·인클리시란)은 이 단일 노드를 통해 작용합니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 모델에서의 구현 |
|------|----------------|-----------------|
| 콜레스테롤 생합성 | ACL → HMG-CoA 환원효소 → 메발론산 → 콜레스테롤 | 스타틴·벰페도산이 억제하는 단일 합성 플럭스 |
| 스테롤 감지 | 간 스테롤 ↓ → SCAP/Insig 해리 → SREBP-2 절단 | `SREBP2` 상태변수가 LDLR·PCSK9를 **동시에** 유도 |
| LDL 수용체 재순환 | 표면 → 엔도솜 → 재순환 또는 리소좀 분해 | 질량보존이 닫힌 2구획 순환 (`LDLR_S`, `LDLR_E`) |
| PCSK9 경로 | PCSK9 → LDLR EGF-A 결합 → 리소좀 분해 촉진 | φ(PCSK9) Hill 함수 — 모든 PCSK9 약물의 공통 작용점 |
| 지단백 연쇄 | VLDL → IDL → LDL, LPL·간 리파아제 | 수용체 의존 청소율 85 % / 비수용체 15 % |
| 역콜레스테롤 수송 | ApoA1/HDL → CETP → 간 배출 | apoB 입자수가 HDL 이화를 조절 (CETP 기전) |
| 장관 흡수 | NPC1L1 → 담즙·식이 콜레스테롤 흡수 | 에제티미브가 차단, 미흡수분은 분변 배출 |
| 담즙산 장간 순환 | CYP7A1 → 담즙산 → 회장 재흡수, FXR 음성되먹임 | 담즙산 수지가 FXR 억제를 풀어 간 스테롤 소모 |
| 죽상경화 진행 | 내막 LDL → 산화 → 거품세포 → 플라크 | PAV(%)로 출력, GLAGOV·ASTEROID에 보정 |

## 주요 약물 표적 (Drug Targets)

- **스타틴** (아토르바·로수바·심바·프라바스타틴): HMG-CoA 환원효소 억제. 간 선택적 효과구획(`STAT_H`)이
  OATP1B1 초회통과 흡수로 구동됨
- **에제티미브**: NPC1L1 억제 → 장관 콜레스테롤 흡수 억제 (장세포 구획이 작용 부위)
- **PCSK9 단클론항체** (에볼로쿠맙·알리로쿠맙): 표적매개성 체내동태(TMDD)로 유리 PCSK9 결합
- **인클리시란**: GalNAc-siRNA. 혈장 반감기는 9시간이지만 **간 RISC 적재 풀의 반감기가 약 70일**이라
  6개월 1회 투여가 가능 — v1에서 가장 크게 잘못된 부분
- **벰페도산**: ATP-시트르산 분해효소(ACL) 억제 — HMG-CoA 환원효소 상류
- **페노피브레이트**: PPAR-α 활성화 → LPL ↑, ApoC-III ↓, TG ↓, HDL ↑
- **담즙산 수지** (콜레세벨람): 담즙산 분변 손실 ↑ → FXR 억제 해제 → 간 스테롤 소모

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [dyslip_qsp_model.dot](dyslip_qsp_model.dot) | Graphviz 기계론적 지도 소스 (129 노드 / 14 클러스터 / 170 엣지 / 억제 26개) |
| [dyslip_qsp_model.svg](dyslip_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [dyslip_qsp_model.png](dyslip_qsp_model.png) | PNG 이미지 (150 dpi) |
| [dyslip_mrgsolve_model.R](dyslip_mrgsolve_model.R) | mrgsolve ODE 모델 (35 구획 / 16 치료 시나리오) |
| [dyslip_calibration_checks.R](dyslip_calibration_checks.R) | 임상시험 대조 보정 검증 스크립트 |
| [dyslip_calibration_results.csv](dyslip_calibration_results.csv) | 보정 결과표 (모델 vs 관측값) |
| [dyslip_shiny_app.R](dyslip_shiny_app.R) | Shiny 대시보드 (8개 탭, ODE 모델을 직접 구동) |
| [dyslip_references.md](dyslip_references.md) | 참고문헌 74편 (전부 PubMed 대조 검증됨) |
| [dyslip_validation_report.md](dyslip_validation_report.md) | 2026-12-18 검증 보고서 |

## mrgsolve 모델 (ODE Model)

**35개 ODE 구획**

| 그룹 | 구획 |
|------|------|
| 스타틴 PK (4) | `STAT_GUT` `STAT_C` `STAT_P` `STAT_H` (간 효과구획) |
| PCSK9 항체 PK (3) | `MAB_SC` `MAB_C` `MAB_P` (nmol 단위, TMDD 결합) |
| 에제티미브 PK (3) | `EZE_GUT` `EZE_ENT` `EZE_C` |
| 인클리시란 PK (3) | `INCL_SC` `INCL_C` `INCL_LIV` (간 RISC 풀) |
| 벰페도산 (2) | `BEMP_GUT` `BEMP_C` |
| 페노피브레이트 (2) | `FENO_GUT` `FENO_C` |
| 간 스테롤 조절 (2) | `CHOL_HEP` `SREBP2` |
| LDL 수용체 순환 (2) | `LDLR_S` `LDLR_E` |
| PCSK9 (3) | `PCSK9_M` `PCSK9_P` `PCSK9_CX` |
| 지단백 (5) | `VLDL_C` `IDL_C` `LDL_C` `HDL_C` `VLDL_TG` |
| 장관·담즙 (3) | `CHOL_GUT` `CHYLO` `BILE` |
| 동맥벽 (3) | `LDL_WALL` `FOAM` `PAV` |

**기저 상태가 정확한 고정점(exact fixed point)입니다.** 모든 합성·분비 속도상수는 `$MAIN`에서
선택한 기저값으로부터 대수적으로 역산되므로, 무치료 시 365일 동안 상태변수 변동이 10⁻⁷ % 미만입니다.
어떤 기저 LDL-C 값(예: 가족성 고콜레스테롤혈증 260 mg/dL)을 넣어도 그 값이 그대로 고정점이 됩니다.

**16개 치료 시나리오**: 무치료 · 아토르바스타틴 40/80 · 로수바스타틴 20 · 스타틴+에제티미브 ·
에제티미브 단독 · 에볼로쿠맙 단독 · 스타틴+에볼로쿠맙 · 스타틴+알리로쿠맙 · 3제 병합 ·
인클리시란 단독(ORION 일정) · 스타틴+인클리시란 · 벰페도산 단독/병합 · 페노피브레이트 · 담즙산 수지

## Shiny 대시보드 (Dashboard)

8개 탭 — **모든 수치가 ODE 모델의 출력입니다** (v1처럼 하드코딩된 표가 아님):

① 환자 프로파일 · ② 약동학 · ③ 지질 반응 · ④ 기전(LDLR·SREBP-2·PCSK9·φ) ·
⑤ 임상 엔드포인트(목표 달성·PCE 10년 위험·CTT 위험감소·NNT) · ⑥ 시나리오 비교 ·
⑦ 죽상경화(PAV·거품세포·Lp(a)) · ⑧ 보정 결과표

## 실행 방법 (Usage)

```r
# ODE 모델 실행 (16개 시나리오 + 기저 고정점 검사)
Rscript dyslip_mrgsolve_model.R

# 임상시험 대조 보정 검증
Rscript dyslip_calibration_checks.R

# Shiny 대시보드
shiny::runApp("dyslip_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링
dot -Tsvg dyslip_qsp_model.dot -o dyslip_qsp_model.svg
dot -Tpng -Gdpi=150 dyslip_qsp_model.dot -o dyslip_qsp_model.png
```

## 참고문헌 (References)

[dyslip_references.md](dyslip_references.md) — 74편, 2026-12-18 기준 **74/74 PubMed 대조 검증 완료**.

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
