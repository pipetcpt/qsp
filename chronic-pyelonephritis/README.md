# 만성 신우신염 (Chronic Pyelonephritis / Reflux Nephropathy) — QSP Model

> **분류**: 신장·비뇨 / 만성 감염성 신손상
> **약어**: CPN · **최초 작성**: 2026-06-20 · **v2 재구축(검증)**: 2026-12-15
> **검증 보고서**: [`cpn_validation_report.md`](cpn_validation_report.md) — FAIL → PASS (64개 검사 중 60개 통과)

---

## 개요 (Overview)

반복적인 상부 요로 감염 또는 방광요관역류(VUR)가 신피질에 비가역적 반흔을 남기고,
남은 네프론의 과여과·단백뇨·고혈압을 거쳐 만성 신부전으로 진행하는 과정을 모델링합니다.
v2는 **급성 신우신염 한 번의 경과**와 **수년에 걸친 재발·반흔·신기능 소실**을 같은
방정식계(단위: 일)에서 다룹니다.

| 항목 | 내용 |
|------|------|
| 주요 원인균 | *E. coli* (UPEC, ~75 %), *Klebsiella*, *Proteus* |
| 발병 기전 | 방광 집락화 → (역류) 상행 감염 → 호중구 침윤 → 산화 손상 → TGF-β1/근섬유모세포 → 피질 반흔 → 과여과·단백뇨 → CKD |
| 주요 위험인자 | VUR 등급, 잔뇨, 폐색/결석, 당뇨병, 치료 지연, 내성균 |
| 핵심 치료 | 조기 항생제, 예방적 항생제, 역류 교정 수술, 단백뇨 단계의 RAAS 차단 |

---

## 모델 파일 (Files)

| 파일 | 설명 |
|------|------|
| [`cpn_qsp_model.dot`](cpn_qsp_model.dot) / [`.svg`](cpn_qsp_model.svg) / [`.png`](cpn_qsp_model.png) | 기계론적 지도 (11 클러스터, 220 엣지, 억제는 `arrowhead=tee`) |
| [`cpn_mrgsolve_model.R`](cpn_mrgsolve_model.R) | mrgsolve ODE 모델 **28 구획**, 12개 치료 시나리오 |
| [`cpn_vp.R`](cpn_vp.R) | 가상 환자군 · 파라미터 3개 보정 · 임상시험 18개 재현 |
| [`cpn_validate.R`](cpn_validate.R) | 구조/PK/임상/시험 검사 64개 → `cpn_validation_results.csv` |
| [`cpn_shiny_app.R`](cpn_shiny_app.R) | Shiny 대시보드 8탭 (모델 파일을 `source` 하여 동일 모델 사용) |
| [`cpn_shiny_test.R`](cpn_shiny_test.R) | `testServer` 스모크 테스트 (66/66 출력) |
| [`cpn_references.md`](cpn_references.md) | 참고문헌 **65편, PMID 전수 검증** |
| [`cpn_validation_report.md`](cpn_validation_report.md) | v1 결함·v2 설계·보정·미달 항목 기록 |

---

## ODE 구조 (28 compartments, time = days)

```
PK (9)        CGUT CCEN CPER CURI | TGUT TCEN TURI | NGUT NURI
              (혈장·신조직·방광뇨 농도를 각각 계산)
Infection (3) BB  방광 세균뇨 (log10 CFU/mL)
              BK  신실질 세균 부하 (log10 CFU/g)
              BIO 세포내/생물막 저장고 (항생제 보호)
Host (6)      NEU MAC IL6 CRP · RES 내성 분율 · IMM 점막 면역
Fibrosis (4)  TGFB → MYO → COL → SCAR (비가역)
Kidney (4)    FM 기능 네프론 질량 · UPR 단백뇨 · MAP · CUMAKI
Risk (2)      SURV 무재발 확률 · CUMEP 기대 재발 횟수
```

감염이 없는 신장은 **모든 상태가 정확한 고정점**이며(50년 drift = 0), 멸균된 구획은
흡수상태(absorbing)여서 세균이 저절로 다시 자라지 않습니다. 반흔과 네프론 소실은
비가역이고, 콜라겐 분해는 MMP 포화형입니다.

---

## 치료 시나리오 (12)

| # | 시나리오 | 2년 후 반흔 | 2년 후 GFR | 2년 재발위험 |
|---|---------|-----------|-----------|-----------|
| 1 | 미치료 | 9.9 % | 101 | 11.4 % |
| 2 | Ciprofloxacin 500 mg bid × 7일 | 2.5 % | 101 | 11.8 % |
| 3 | Ciprofloxacin × 14일 | 2.5 % | 101 | 11.7 % |
| 4 | TMP-SMX 160/800 bid × 14일 | 3.5 % | 101 | 11.7 % |
| 5 | TMP-SMX × 14일, 내성균 (제균 실패) | 8.6 % | 101 | 10.2 % |
| 6 | Cipro × 7일, 4일 지연 투여 | 7.6 % | 102 | 11.4 % |
| 7 | Cipro 7일 + 니트로푸란토인 예방 6개월 | 2.5 % | 101 | 10.9 % |
| 8 | Cipro 7일 + TMP-SMX 예방 12개월 | 2.5 % | 101 | 8.3 % |
| 9 | VUR 4등급, Cipro 7일만 | 5.3 % | 102 | 28.1 % |
| 10 | VUR 4등급 + TMP-SMX 예방 12개월 | 5.3 % | 102 | 20.4 % |
| 11 | VUR 4등급 + 요관 재이식술 | 5.3 % | 102 | 12.1 % |
| 12 | Cipro 7일 + ACE 억제제 | 2.5 % | 101 | 11.8 % |

(값은 기본 가상환자 1명의 결정론적 경과입니다. 모집단 수준 결과는 `cpn_vp.R` 참조.)

별도로 `run_progression()` 은 이미 반흔이 있는 신장의 장기 경과를 계산합니다:
피질 50 % 반흔 → 연 4.8 mL/min 감소, ACE 억제 시 40 % 둔화.

---

## 보정과 검증 (Calibration)

보정 파라미터는 **3개**뿐이며 각각 하나의 임상 앵커에 대응합니다 (H0 ← RIVUR 위약군
재발 25.4 %, KSEL ← RIVUR 내성 분리주 63 %, KSA ← Shaikh 2010 반흔 15 %).
나머지 15개 시험 지표는 전부 held-out이며 그중 11개가 관측값의 1.5배 이내입니다.
맞지 않은 4개(Cochrane 예방 rate ratio, PRIVENT 예방군, RIVUR 예방군 반흔, 스웨덴
역류시험 관찰군)는 보고서에 원인과 함께 기록해 두었습니다.

---

## 기계론적 지도

[![CPN QSP Mechanistic Map](cpn_qsp_model.png)](cpn_qsp_model.svg)

*클릭하면 확대 가능한 SVG로 이동합니다.*

---

## Shiny 앱 탭 (8)

① 환자 프로파일 · ② 항생제 PK(혈장·신조직·요중) · ③ 감염과 숙주반응 ·
④ 신기능 엔드포인트 · ⑤ 시나리오 비교 · ⑥ 바이오마커 · ⑦ 재발과 내성 ·
⑧ 검증 결과 표
