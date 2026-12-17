# 확장성 심근병증 (Dilated Cardiomyopathy, DCM) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 심혈관

[![DCM QSP Model](dcm_qsp_model.png)](dcm_qsp_model.svg)

## 개요 (Overview)

확장성 심근병증(Dilated Cardiomyopathy, DCM)은 심실 확장과 수축기능 저하(EF < 40%)를 특징으로 하는 심근 질환으로, 심부전의 가장 흔한 원인 중 하나입니다. 유병률은 인구 10만 명당 약 36명이며, 유전성(티틴 변이 등), 바이러스성, 독성, 자가면역성 등 다양한 원인이 존재합니다. 핵심 병태생리는 심근 손상 후 신경호르몬(RAAS·교감신경) 활성화가 심실 역리모델링을 유발하는 악순환으로, GDMT(ARNI·베타차단제·MRA·SGLT2i)가 신경호르몬 억제를 통해 역리모델링을 유도합니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| RAAS 활성화 | 안지오텐신 II → AT1R → 심근 비대·섬유화 | LV 확장, LVEDP 상승 |
| 교감신경 활성화 | 노르에피네프린 → β1AR → 심박수·수축력 증가 | 심근 산소소비 증가, 세포사 |
| 알도스테론 과잉 | 나트륨 저류·심근 섬유화 촉진 | 심실 경직, 부정맥 위험 |
| 나트리우레틱 펩타이드 | ANP/BNP → 혈관확장·나트륨 배설 | BNP 상승(심부전 진행 지표) |
| 심근 섬유화 | TGF-β → 콜라겐 합성 | 심실 경직, 박출 기능 저하 |
| 미토콘드리아 기능장애 | 에너지 대사 이상, ROS 증가 | 심근세포 자멸사 |
| 전신 염증 | TNF-α, IL-6 → 심근 억압 효과 | 심부전 진행 가속 |

## 주요 약물 표적 (Drug Targets)

- **ARNI** (사쿠비트릴/발사르탄): 네프릴리신 억제(BNP 증가) + ARB(AT1R 차단) → 이중 신경호르몬 억제
- **베타차단제** (카르베딜올, 메토프롤롤): β1AR 차단 → 심박수 감소, 심근 보호
- **MRA** (스피로노락톤, 에플레레논): 알도스테론 수용체 차단 → 섬유화 억제
- **SGLT2억제제** (다파글리플로진, 엠파글리플로진): 오스몰 삼투압·에너지 대사 개선
- **ACE억제제** (에날라프릴): 안지오텐신 II 생성 억제, 브라디키닌 축적

## 검증 상태 (Validation status)

> **2026-12-17 재검증 완료 — v1.0 FAIL → v2.0 PASS.**
> v1.0은 한 번도 실행된 적이 없었습니다(R 파싱 실패 → 컴파일 실패 → 적분 실패).
> 강제로 실행시키자 무치료 환자의 LVEF가 이틀 만에 5 %로 떨어지고 LVEDV가 30일에
> 1.2 × 10¹² mL에 도달했으며 6분 보행 거리가 −63 m가 되었습니다. v2.0은 32개
> ODE로 전면 재작성되었습니다. 상세 내용은
> [dcm_validation_report.md](dcm_validation_report.md)를 보십시오.

| 항목 | 결과 |
|------|------|
| 정상 심장이 정확한 고정점인가 | 예 — 약물 없이 20년간 LVEF 변화 2.7 × 10⁻¹⁰ 포인트 |
| 임상 보정 (72개 검사) | 60개 통과, 그중 미피팅 test anchor 28개 중 26개 통과 |
| 참고문헌 (PubMed 대조) | 90/90 확인 (이전 32/52) |
| Shiny 출력 | 102/102 렌더링, 헤드리스 Chromium에서 8개 탭 모두 정상 |
| 미달 항목 | 12개 — 보고서 4.2절에 전부 기록 |

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [dcm_qsp_model.dot](dcm_qsp_model.dot) | Graphviz 기계론적 지도 소스 (약 150 노드 / 12 클러스터, v2.0 ODE 주석 포함) |
| [dcm_qsp_model.svg](dcm_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [dcm_qsp_model.png](dcm_qsp_model.png) | PNG 이미지 (150 dpi) |
| [dcm_mrgsolve_model.R](dcm_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (32 구획 / 15 시나리오 / 10 표현형) |
| [dcm_calibration_checks.R](dcm_calibration_checks.R) | 72개 문헌 대조 검사 (PASS/MISS 출력) |
| [dcm_shiny_app.R](dcm_shiny_app.R) | Shiny 대시보드 8탭 (모델 파일을 source 함) |
| [dcm_references.md](dcm_references.md) | 참고문헌 90편, 전부 PubMed 대조 확인 |
| [dcm_validation_report.md](dcm_validation_report.md) | 2026-12-17 검증 보고서 |

## mrgsolve 모델 (ODE Model v2.0)

- **시간 단위**: 전부 시간(hour). v1.0처럼 PK는 시간, 질환은 일 단위로 섞지 않습니다.
- **구획 32개**
  - PK 14개: 에날라프릴, 카르베딜올, 스피로노락톤(canrenone), 사쿠비트릴(LBQ657),
    발사르탄, 다파글리플로진, 이바브라딘 — 각 depot + 중심구획
  - 신경호르몬 5개: 레닌, 안지오텐신 II, 알도스테론, 노르에피네프린, β1 수용체 밀도
  - 심근 4개: 수축 기능(CF), 확장기말 용적(EDV), 콜라겐 분율(FIB), TGF-β
  - 신호 4개: IL-6, BNP, NT-proBNP, cGMP
  - 전신 3개: 세포외액량, eGFR, 6분 보행 거리
  - 위험 2개: 심부전 입원 / 심혈관 사망 누적 위험도
- **LVEF는 상태변수가 아닙니다.** 심실-동맥 결합식에서 파생됩니다:
  `SV = (LVEDV − V0) / (1 + Ea/Ees)`, `LVEF = 100 · SV / LVEDV`.
- **환자는 입력하지 않고 생성합니다.** 정상 심장(모델의 정확한 고정점)에서 출발해
  유전성·염증성·독성·주산기 1차 손상을 표현형별 기간 동안 무약물로 가한 뒤,
  그 상태를 기저치로 씁니다.
- **BNP와 NT-proBNP를 분리**했습니다. BNP는 neprilysin 기질이고 NT-proBNP는
  아닙니다. 그래서 ARNI에서 BNP는 오르고 NT-proBNP는 내려가는 PARADIGM-HF의
  양상을 모델이 표현할 수 있습니다.
- **시나리오 15개**: 정상 대조 · 무치료 자연경과 · 이뇨제 단독 · ACEi 단독 ·
  ACEi+BB · ACEi+BB+MRA · ARNI+BB+MRA · 4제 요법 · 4제+이바브라딘 ·
  ARB 기반 3제 · 중증 DCM 4제 · 심근염 후 DCM · 주산기 심근병증 ·
  빈맥 동반 3제 · 빈맥 동반 3제+이바브라딘
- **보정**: CONSENSUS, SOLVD-Treatment, CIBIS-II, MERIT-HF, COPERNICUS,
  Australia/New Zealand carvedilol, MOCHA, RALES, EMPHASIS-HF, PARADIGM-HF,
  PROVE-HF, EVALUATE-HF, SHIFT, DAPA-HF, EMPEROR-Reduced, IPAC, IMAC.
  각 검사의 출처는 `dcm_references.md` 14절에 검사 ID와 함께 정리되어 있습니다.

## Shiny 대시보드 (Dashboard)

8개 탭: ① 환자 프로파일 ② 약동학(혈중 농도·수용체 점유율) ③ 신경호르몬 PD
④ 좌심실 역학(LVEF·용적·Ees/Ea·충만압) ⑤ 임상 엔드포인트(6MWT·KCCQ·무사건 생존)
⑥ 시나리오 비교(15개) ⑦ 바이오마커 ⑧ 보정 결과(72개 검사 PASS/MISS).

앱은 더 이상 자체 ODE 사본을 갖지 않고 `dcm_mrgsolve_model.R`을 source 합니다.

## 실행 방법 (Usage)

```r
source("dcm_mrgsolve_model.R")
mod <- dcm_model()
res <- run_all(mod)                 # 15개 시나리오
# 단일 환자:
m <- dcm_patient(mod, "paradigm")
```
```bash
Rscript dcm_mrgsolve_model.R        # 시나리오 요약표
Rscript dcm_calibration_checks.R    # 72개 문헌 대조 검사
Rscript -e 'shiny::runApp("dcm_shiny_app.R")'
dot -Tsvg dcm_qsp_model.dot -o dcm_qsp_model.svg
dot -Tpng -Gdpi=150 dcm_qsp_model.dot -o dcm_qsp_model.png
```

## 알려진 한계 (Known limitations)

- 약물 미사용 환자에서 **ACE억제제 단독 효과가 과대평가**됩니다(SOLVD 사망
  위험비 모델값 0.41 대 실제 0.84). 배경 치료가 있는 비교는 문헌에 훨씬
  가깝습니다.
- **MRA 추가 효과가 과소평가**됩니다(RALES 위험비 모델값 0.93 대 실제 0.70).
  RALES의 항섬유화·항부정맥 기전을 콜라겐 분율로만 표현하기 때문입니다.
- ARNI의 **BNP 상승 방향이 재현되지 않습니다**(모델 0.70, 실제 1.20).
- 전체 미달 항목 12개는 [dcm_validation_report.md](dcm_validation_report.md)
  4.2절에 수치와 함께 기록되어 있습니다.

## 참고문헌 (References)

[dcm_references.md](dcm_references.md) — 90편, 전부 PubMed E-utilities로 제목
대조 확인(2026-12-17).

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
