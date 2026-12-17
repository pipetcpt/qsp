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

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [dcm_qsp_model.dot](dcm_qsp_model.dot) | Graphviz 기계론적 지도 소스 (152 노드 / 12 클러스터) |
| [dcm_qsp_model.svg](dcm_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [dcm_qsp_model.png](dcm_qsp_model.png) | PNG 이미지 (150 dpi) |
| [dcm_mrgsolve_model.R](dcm_mrgsolve_model.R) | mrgsolve ODE 모델 v2.0 (35 구획 / 10 치료 시나리오 / 가상 임상시험 함수) |
| [dcm_calibration_checks.R](dcm_calibration_checks.R) | 보정·검증 앵커 58개 재현 스크립트 |
| [dcm_shiny_app.R](dcm_shiny_app.R) | Shiny 대시보드 (9개 탭, 모델 파일을 source) |
| [dcm_references.md](dcm_references.md) | 참고문헌 (PubMed 링크 전수 검증) |
| [dcm_validation_report.md](dcm_validation_report.md) | 2026-12-17 검증 보고서 (v1 결함 목록과 v2 앵커 결과) |

## mrgsolve 모델 v2.0 (ODE Model)

> 2026-12-17 검증에서 v1은 정상 상태가 존재하지 않아(알도스테론 200 → 3.8 pg/mL,
> BNP 800 → 16 pg/mL, LVEF는 하루 만에 5 %로 붕괴) 전면 재작성되었습니다.
> 자세한 내용은 [검증 보고서](dcm_validation_report.md) 참조.

- **시간 단위**: 시간(hour) 통일 (PK·PD 동일)
- **구획 구조 (35개)**
  - PK 16개: 에날라프릴→에날라프릴라트, 카르베딜올, 스피로노락톤→칸레논,
    사쿠비트릴→LBQ657, 발사르탄, 다파글리플로진, 이바브라딘, 푸로세마이드
  - 신경호르몬 4개: 레닌(차단제·이뇨제에 의한 반동성 상승 포함), 안지오텐신 II,
    알도스테론(탈출 분획 포함), 노르에피네프린(압수용체 반사)
  - 염증·섬유화 3개: IL-6, TGF-β, 간질 콜라겐 분율
  - 심장 5개: LVEDV, LVESV, 울혈 지수, BNP(네프릴리신 분해 → ARNI에서 상승),
    NT-proBNP(신장 제거 → ARNI에서 감소)
  - 전신 7개: eGFR, eGFR 구조적 기준값, 6MWT, KCCQ, 내인성 손상(INJ),
    누적 사망 위험, 누적 심부전 입원 위험
- **정상 상태 보장**: 모든 생성항을 `kout × (목표 − 상태)` 형태로 작성하여
  무치료 환자가 구조적으로 정상 상태이며, 진행은 INJ 상태 하나가 담당합니다.
  `PROG = 0`이면 10년간 LVEF·LVEDV·NT-proBNP 변화가 정확히 0입니다.
- **치료 시나리오 10종**: 무치료(이뇨제만) · ACEi · 베타차단제 · ACEi+BB ·
  ACEi+BB+MRA · ARNI+BB+MRA · 4제 요법 · 4제+이바브라딘 · ACEi 기반 4제 · MRA 단독
- **가상 임상시험**: `dcm_trial()` (도입기 후 무작위 배정, 누적 위험비로 HR 산출),
  `dcm_vpop()` (200명 가상 인구)
- **보정/검증**: PK 12개 + 임상 앵커 46개 중 55개가 허용 범위 이내
  (비보정 앵커 31개 중 29개). PARADIGM-HF · PROVE-HF · DAPA-HF · COPERNICUS ·
  CIBIS-II/MERIT-HF · RALES · SOLVD · CONSENSUS · SHIFT · ANZ 카르베딜올 ·
  TRED-HF 기준.

## Shiny 대시보드 (Dashboard)

9개 탭: ① 환자 프로파일 ② 약동학 ③ 표적 점유율 ④ 심실 리모델링
⑤ 신경호르몬·섬유화 ⑥ 임상 엔드포인트 ⑦ 시나리오 비교 ⑧ 가상 임상시험 ⑨ 설명.
앱은 모델 파일을 `source()` 하므로 모델과 대시보드가 분리되지 않습니다.

## 실행 방법 (Usage)

```bash
Rscript dcm_mrgsolve_model.R        # 10개 시나리오 요약표
Rscript dcm_calibration_checks.R    # 보정 앵커 58개 재현
Rscript -e 'shiny::runApp("dcm_shiny_app.R")'
dot -Tsvg dcm_qsp_model.dot -o dcm_qsp_model.svg
dot -Tpng -Gdpi=150 dcm_qsp_model.dot -o dcm_qsp_model.png
```

## 참고문헌 (References)

[dcm_references.md](dcm_references.md) 참조 — 모든 PMID는
`python3 scripts/validate_refs.py dilated-cardiomyopathy/dcm_references.md`
로 검증되었습니다.

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
