# 급성 심근경색 (STEMI) — QSP 모델 v2
## Acute Myocardial Infarction · Quantitative Systems Pharmacology

<p align="center">
  <a href="ami_qsp_model.svg">
    <img src="ami_qsp_model.png" width="900" alt="AMI QSP mechanistic map">
  </a><br>
  <sub><a href="ami_qsp_model.svg">전체 해상도 SVG 보기</a> · 256 노드 · 420 간선 · 17 클러스터 (15 기전 + ODE 상태변수 + 범례)</sub>
</p>

> **2026-12-10 검증 (v1 → v2).** v1은 mrgsolve에서 컴파일되지 않았고, 고쳐서 돌리면
> 전체 GDMT를 받은 환자의 6개월 EF가 0.7 %, EDV가 681 mL로 발산했습니다. v2는 ODE를
> 다시 쓰고 54개 임상·약동학 목표 중 48개를 재현합니다. 자세한 내용은
> [`ami_validation_report.md`](ami_validation_report.md)와
> [`ami_calibration.csv`](ami_calibration.csv)에 있습니다.

---

## 모델이 표현하는 것

1. **괴사 파면 (분–시간).** 위험 영역(AAR)을 5개 관통벽 층으로 나누고, 층 사이의
   차이는 부수혈류 배수(`GC1–GC5`)뿐입니다. 공급이 **기초 대사 요구**(정상의 20 %)를
   못 채우는 층부터 죽으므로 심내막 → 심외막 진행과 생존하는 심외막 테두리가
   결과로 나옵니다. 영구 폐색 시 AAR의 80 %가 괴사합니다(Reimer–Jennings).
2. **재관류 손상 (재관류 후 수십 분).** 허혈 중 쌓인 산(H⁺)은 mPTP를 닫아 두고,
   숙신산은 산소가 돌아오는 순간 산화제 폭발을 만듭니다. 재관류는 산을 씻어내면서
   동시에 숙신산을 태웁니다. 3시간 재관류 시 경색의 약 16 %가 재관류성 괴사입니다.
3. **관상동맥 혈전 (시간–일).** 혈전은 자기촉매적으로 자라고, 내인성 섬유소용해는
   작은 잔류 혈전만 제거합니다(쌍안정). 판은 수일에 걸쳐 안정화되고, 스텐트는
   혈전원성을 낮춥니다. 플라스민은 혈소판을 활성화하므로 용해제는 재폐색을
   부분적으로 스스로 유발하며, P2Y₁₂ 억제가 이를 막습니다.
4. **미세혈관 폐색 (MVO).** 괴사 핵의 모세혈관은 허혈 중 서서히 죽고(`ENDO`),
   재관류 순간 MVO로 드러납니다. 늦은 재관류일수록 MVO/경색 비가 커집니다
   (Francone 2009). MVO는 생존 심근의 공급이 아니라 표지자 세척과 백혈구 유입을
   막습니다.
5. **재형성 (주–개월).** 구조적 용적 `EDVS`가 Laplace 벽응력에 따라 정해지는 목표로
   천천히(반감기 약 10주) 이동하고, 미성숙 흉터의 팽창은 `EDVB`에 누적됩니다.
   신경호르몬(교감·안지오텐신 II·알도스테론)이 확장을 증폭하며, GDMT는 이 증폭과
   혈장량을 줄입니다. 감지량은 일회박출량이고, 베타차단은 레닌을 억제합니다.

## 파일

| 파일 | 내용 |
|---|---|
| [`ami_mrgsolve_model.R`](ami_mrgsolve_model.R) | mrgsolve 모델 v2 — **91 ODE**(시간 단위 h), 투여 사건 생성기 `ami_events()`, 8개 참조 시나리오, 가상 집단, 검증 함수 `ami_validate()` |
| [`ami_calibration.csv`](ami_calibration.csv) | `Rscript ami_mrgsolve_model.R`이 쓰는 54개 보정 목표 결과 |
| [`ami_shiny_app.R`](ami_shiny_app.R) | Shiny 대시보드 — 11개 탭, 모델 파일을 `source()` |
| [`ami_qsp_model.dot`](ami_qsp_model.dot) / [`.svg`](ami_qsp_model.svg) / [`.png`](ami_qsp_model.png) | 기계론적 지도 (`dot -Tpng -Gdpi=150`) |
| [`ami_references.md`](ami_references.md) | 문헌 112편 (모두 PubMed 확인) + 모델이 문헌과 어긋나는 지점 §14 |
| [`ami_validation_report.md`](ami_validation_report.md) | 2026-12-10 검증 보고서 |

```bash
cd acute-myocardial-infarction
Rscript ami_mrgsolve_model.R                      # 54개 목표 검증, 약 1분
Rscript -e 'shiny::runApp("ami_shiny_app.R")'      # 대시보드
```

```r
source("ami_mrgsolve_model.R")
mod <- ami_load()
o <- ami_scenario(mod, "S3")          # 일차 PCI 3 h + DAPT + 전체 GDMT, 180일
ami_metrics(o)
# 직접 지정: 절차는 파라미터, 약물은 투여 사건
o <- ami_run(mod, par = list(AAR = 0.35, T_PCI = 3, T_ASA = 2.5, T_HEP = 2.5),
             reg = list(tic = 2.5, met_po = 24, ram = 24, epl = 72, emp = 24), tend = 24 * 180)
```

## 구조 (91 ODE)

| 블록 | 상태변수 |
|---|---|
| 관통벽 5층 × 8 (40) | E 에너지 · G 글리코겐 · H 산 · C Ca²⁺ · P mPTP · NI 허혈성 괴사 · NR 재관류성 괴사 · SU 숙신산 |
| 관상동맥 (8) | THR 혈전 · PLN 플라스민 · PLG · FIB · PAI-1 · ENDO 사멸 모세혈관 · MVO · ROS |
| 염증·치유 (12) | DAMP · NEU 호중구 · NST 기절 호중구 · M1 · M2 · IL-1β · IL-6 (pg/mL) · CRP (mg/L) · TGF-β · 근섬유모세포 · 콜라겐 · MMP |
| 역학·신경호르몬 (10) | EDVS · EDVB · MASS · THIN · STUN · NE · ANG · ALD · BNP · VOL |
| 표지자 (4) | 조직 cTnI → 혈장 cTnI · 조직 CK-MB → 혈장 CK-MB |
| 약동학 (17) | 테넥테플라제(2) · 티카그렐러 · 메토프롤롤(IV/경구) · 라미프릴랏 · 에플레레논 · 엠파글리플로진 · 콜히친 · 아나킨라(SC) · 사이클로스포린 |

정상 심장(`T_OCC = 1e6`)은 정확한 정상상태입니다(1년 표류 0 %). 벽응력 설정점과
수축력은 기저 기하에서 유도합니다.

## 참조 시나리오 (`ami_scenarios`)

| | 시나리오 | 경색 (%LV) | MVO 3일 (%LV) | cTnI 정점 (ng/mL, h) | EF 3일 → 6개월 (%) | EDV 3일 → 6개월 (mL) | NT-proBNP 6개월 |
|---|---|---:|---:|---|---|---|---:|
| S1 | 늦은 내원, 재관류 치료 없음 (2주째 자발 재개통) | 28.0 | 5.2 | 83, 27 h | 36.7 → 49.1 | 137 → 141 | 183 |
| S2 | 일차 PCI 3 h + DAPT, GDMT 없음 | 24.2 | 1.3 | 116, 13 h | 44.9 → 50.7 | 131 → 136 | 151 |
| S3 | 일차 PCI 3 h + DAPT + 전체 GDMT | 24.0 | 1.3 | 116, 13 h | 48.2 → 52.0 | 124 → 121 | 72 |
| S4 | 병원 전 TNK 1.5 h + DAPT, 12 h 정규 PCI, GDMT | 16.3 | 0.5 | 77, 12 h | 52.8 → 54.9 | 121 → 116 | 45 |
| S5 | S3 + 정맥 메토프롤롤 + CsA + 콜히친 | 23.3 | 1.3 | 114, 12 h | 48.7 → 52.3 | 124 → 120 | 69 |
| S6 | 큰 전벽 AAR 0.45, PCI 5 h, GDMT | 35.2 | 3.6 | 173, 14 h | 35.7 → 46.1 | 132 → 130 | 128 |
| S7 | 하벽 AAR 0.20, PCI 2 h, GDMT | 9.6 | 0.3 | 47, 12 h | 56.2 → 57.2 | 118 → 115 | 36 |
| S8 | S3 + 아나킨라 14일 | 24.0 | 1.3 | 116, 13 h | 48.2 → 52.0 | 124 → 121 | 72 |

S8은 경색 크기를 바꾸지 않고 CRP AUC(14일)를 188 → 73 mg·day/L로 줄입니다(VCU-ART3와 같은 방향).

## 보정 요약 (48/54)

재현하는 것: 영구 폐색 시 AAR의 80 % 괴사; 재관류 시간별 MVO(Francone 2009);
재관류·비재관류 표지자 정점 시각; 테넥테플라제 TIMI-3 용량 반응(TIMI 10B);
용해 후 재폐색과 P2Y₁₂ 억제 효과(CLARITY); VCU-ART3 CRP 감소; CIRCUS·CYCLE·COVERT-MI의
중립 결과; EARLY-BAMI 중립; Pfeffer 1988의 위약 대 captopril 확장(+36 vs +18 mL,
문헌 +21 vs +10); CAPRICORN-Echo ESV 감소; EMMY NT-proBNP 감소; 약동학 6항목.

재현하지 못하는 것 (자세한 내용은 [`ami_references.md`](ami_references.md) §14):
재관류 90–150분 구제 지수(51 vs 21 %), METOCARD-CNIC의 경색 감소 크기(−2.5 vs −20 %),
CAPRICORN-Echo EF 개선(+0.9 vs +3.9 %p), EMMY EF 개선(−0.7 vs +1.5 %p),
PCI 시대 불량 재형성 비율(0 vs 30 %), MVO가 검출되지 않는 환자 비율(12 vs 43 %).

## Shiny 앱 (11 탭)

환자 프로파일 · PK · 파면 · 관상동맥과 MVO · 염증과 치유 · 재형성(PD 주요지표) ·
임상 종말점 · 시나리오 비교 · 바이오마커 · 구제 곡선 · 보정 표.
필요한 패키지: `shiny`, `mrgsolve`, `dplyr`, `tidyr`, `ggplot2`.

## 모델이 하지 않는 것

- 사망·심부전 입원 같은 **사건률을 계산하지 않습니다.**
- 관상동맥 해부(LAD/RCA/LCx), 우심실 경색, 다혈관 질환, 부정맥, 기계적 합병증이 없습니다.
- 동반질환과 연령 효과가 없습니다. 개인차는 `AAR`·`COLL`·`CLOTR`·`THRG`·`REMS`와 재관류 시각뿐입니다.

## 면책 (Disclaimer)

교육 및 연구 목적의 반정량적 QSP 모델입니다. 공개 문헌과 임상시험 요약 수치에
보정했으며 개별 환자 자료로 검증되지 않았습니다. **실제 임상 의사결정, 처방,
규제 제출에 사용해서는 안 됩니다.**
