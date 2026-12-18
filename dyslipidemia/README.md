# 이상지질혈증 (Dyslipidemia, DYSLIP) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 내분비·대사

[![DYSLIP QSP Model](dyslip_qsp_model.png)](dyslip_qsp_model.svg)

## 개요 (Overview)

이상지질혈증(Dyslipidemia)은 LDL 콜레스테롤 상승, HDL 감소, 중성지방 상승 등 지질 항상성의 이상으로 정의되며, 죽상동맥경화증과 심혈관질환의 핵심 위험인자입니다. 전 세계 성인의 약 40%가 이상지질혈증을 보유하며, 고LDL혈증은 심근경색 위험을 2~3배 높입니다. 핵심 병태생리는 간의 HMG-CoA 환원효소 활성, LDL 수용체(LDLR) 발현 조절, PCSK9에 의한 LDLR 분해, 역콜레스테롤 수송(RCT) 경로의 항상성 이상입니다. 스타틴·에제티미브·PCSK9 억제제·인클리시란이 주요 치료제입니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| HMG-CoA 환원효소 경로 | 간 콜레스테롤 합성 → VLDL 분비 | LDL-C 상승 |
| LDL 수용체 경로 | LDLR → LDL 간 흡수 → PCSK9에 의한 분해 | 혈중 LDL-C 농도 결정 |
| PCSK9 경로 | PCSK9 → LDLR 리소좀 분해 촉진 | LDL-C 상승, 심혈관 위험 증가 |
| 역콜레스테롤 수송 | ApoA1/HDL → 말초 콜레스테롤 → 간 배출 | HDL 보호 기전 |
| 장관 콜레스테롤 흡수 | NPC1L1 → 식이·담즙 콜레스테롤 흡수 | LDL-C 기여 |
| 죽상경화 진행 | 산화LDL → 대식세포 거품세포 → 플라크 | 심근경색·뇌졸중 |
| 중성지방 경로 | VLDL 과분비·LPL 감소 → TG 상승 | 췌장염, 잔류 위험 |

## 주요 약물 표적 (Drug Targets)

- **스타틴** (아토르바스타틴, 로수바스타틴): HMG-CoA 환원효소 억제 → 간 콜레스테롤 합성 감소, LDLR 발현 증가
- **에제티미브**: NPC1L1 억제 → 장관 콜레스테롤 흡수 억제
- **PCSK9 억제제** (에볼로쿠맙, 알리로쿠맙): PCSK9 결합 차단 → LDLR 보호 → LDL-C 50~60% 추가 감소
- **인클리시란**: PCSK9 mRNA siRNA → 간 PCSK9 합성 억제 (2회/년 피하주사)
- **피브레이트**: PPARα 활성화 → TG 감소, HDL 증가

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [dyslip_qsp_model.dot](dyslip_qsp_model.dot) | Graphviz 기계론적 지도 소스 (214 노드 / 13 클러스터) |
| [dyslip_qsp_model.svg](dyslip_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [dyslip_qsp_model.png](dyslip_qsp_model.png) | PNG 이미지 (150 dpi) |
| [dyslip_mrgsolve_model.R](dyslip_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (31 구획, 시간 단위 = 일, 12 치료 시나리오) |
| [dyslip_shiny_app.R](dyslip_shiny_app.R) | Shiny 대시보드 (7 탭, 모델 파일을 source) |
| [dyslip_validation_checks.R](dyslip_validation_checks.R) | 검증 스위트 71개 (구조 8 · 보정 31 · 독립 32) → `dyslip_calibration_results.csv` |
| [dyslip_shiny_test.R](dyslip_shiny_test.R) | Shiny testServer 하네스 (90/90 출력) |
| [dyslip_validation_report.md](dyslip_validation_report.md) | 2026-12-18 검증 보고서 (v1 → v2) |
| [dyslip_references.md](dyslip_references.md) | 참고문헌 129편 (모두 PubMed 확인) |

## mrgsolve 모델 v2.0 (ODE Model)

- **구획 구조 (31 ODE)**: 약물 PK 17개(아토르바스타틴·로수바스타틴·에제티미브·벰페도산·페노피브르산 각 2, 항-PCSK9 항체 SC/중심/말초 + PCSK9-항체 복합체, 인클리시란 SC/혈장/간 RISC) + 간 SREBP-2 축 4개(간 콜레스테롤·HMGCR·LDLR·PCSK9 mRNA) + 혈장 6개(유리 PCSK9·VLDL-C·IDL-C·LDL-C·HDL-C·Lp(a)) + 동맥벽/사건 4개(내막 LDL·PAV·유효 LDL·누적 MACE 위험)
- **무치료 기준 환자는 정확한 정상상태**이며 전신 스테롤 질량수지가 닫힘 (합성 + 식이 = 분변 중성 스테롤 + 담즙산)
- **치료 시나리오 12개**: 무치료 · 아토르바스타틴 40 · 로수바스타틴 20 · +에제티미브 · +에볼로쿠맙 · +알리로쿠맙 · +인클리시란 · +벰페도산 · 스타틴 불내성(벰페도산+에제티미브) · 3제 · +페노피브레이트 · 에볼로쿠맙 단독
- **보정**: STELLAR 용량-반응, Careskey 2008 (PCSK9 +34 %), Sudhop 2002, FOURIER (−59 %, Lp(a) −27 %), ORION-1/3/10/11, CLEAR Serenity, FIELD, IVUS 6개 군(GLAGOV·SATURN·ASTEROID). 독립 검증: CLEAR Harmony/Wisdom/Outcomes, Ballantyne 2020, MENDEL-2, LAPLACE-2, ODYSSEY LONG TERM, ORION-9, FOURIER·IMPROVE-IT·TNT·PROVE-IT 위험비, Langer 1972 FH 동역학
- **알려진 한계**: 인클리시란 LDL-C 감소를 4–8 %p 과소예측 (상세: 검증 보고서)

## Shiny 대시보드 (Dashboard)

7개 탭: ① 환자 프로파일(표현형 프리셋·LDLR 용량·PCSK9 활성·VLDL 분비·Lp(a)·위험도) ② PK(경구약·항체·인클리시란) ③ 지질 PD(LDL-C·HDL-C·TG·non-HDL-C·VLDL-C·ApoB) ④ 임상 엔드포인트(누적 MACE 위험·IVUS PAV·목표 달성) ⑤ 시나리오 비교(12개) ⑥ 바이오마커·기전(유리/총 PCSK9·Lp(a)·LDLR·HMGCR·SREBP-2·간 스테롤 플럭스) ⑦ 모델·보정표.

## 실행 방법 (Usage)

```r
# dyslipidemia/ 폴더에서
source("dyslip_mrgsolve_model.R")
mod <- dyslip_model()
out <- run_scenario(mod, SCENARIOS[["5. Atorvastatin 40 + evolocumab Q2W"]], days = 365)
# 검증 스위트 / 대시보드
# Rscript dyslip_validation_checks.R
shiny::runApp("dyslip_shiny_app.R")
```
```bash
dot -Tsvg dyslip_qsp_model.dot -o dyslip_qsp_model.svg
dot -Tpng -Gdpi=150 dyslip_qsp_model.dot -o dyslip_qsp_model.png
```

## 참고문헌 (References)

자세한 인용은 [dyslip_references.md](dyslip_references.md) 참조 (129편, 2026-12-18 전수 확인).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
