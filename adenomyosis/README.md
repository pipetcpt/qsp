# 자궁선근증 (Adenomyosis, ADENO) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 부인·생식
> **검증 완료 2026-12-10** (Claude Code · `claude-opus-5-5`): 75개 목표 중 70개 통과 → [검증 보고서](adeno_validation_report.md) · [보정표](adeno_calibration.csv)

[![ADENO QSP Model](adeno_qsp_model.png)](adeno_qsp_model.svg)

## 개요 (Overview)

자궁선근증은 자궁내막의 선(gland)과 간질이 자궁근층 안에 자리 잡고, 그 주위 평활근이 비대해지는 질환입니다. 주요 증상은 다음과 같습니다.

- **월경과다(HMB)**: 월경혈 80 mL/주기 이상. 철결핍성 빈혈로 이어집니다.
- **월경통과 만성 골반통**: 병변의 PGE2, 신경섬유 증식, 중추 감작이 원인입니다.
- **자궁 비대**: 자궁 부피가 커지고 접합부(junctional zone, JZ)가 12 mm 이상으로 두꺼워집니다.

병변은 에스트로겐에 의존합니다. 혈중 E2에 더해 병변 안의 아로마타제(PGE2가 유도)가 국소 E2를 만들고, 프로게스테론 저항성 때문에 프로게스틴 효과가 약해집니다. 폐경이 오면 병변은 퇴축합니다.

v2 모델은 다음을 하나의 ODE 시스템(일 단위, t = 0은 월경 첫날)으로 묶습니다.

- 약물 PK: GnRH 길항제 3종, GnRH 작용제 데포, 디에노게스트, LNG-IUS, 레트로졸, 미페프리스톤, 이부프로펜, 트라넥삼산, 경구 에스트로겐/프로게스틴(add-back·COC)
- 시상하부–뇌하수체–난소 축: GnRH 수용체 탈감작, E2 음성 되먹임, 배란 분율
- 자궁: 정상 내막, 정상 자궁체, 선근증 병변(선·간질), 병변 주위 근층 비대
- 병변 생물학: 아로마타제, COX-2/PGE2, 신경섬유 밀도, 중추 감작
- 월경혈 손실, 체내 철, 혈색소
- 요추 골밀도(에스트로겐 역치)

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [adeno_mrgsolve_model.R](adeno_mrgsolve_model.R) | mrgsolve ODE 모델(40개 상태), 투약 도우미, 20개 시나리오, 가상 환자군, `adeno_validate()`. `Rscript adeno_mrgsolve_model.R`로 약 15초에 실행됩니다. |
| [adeno_calibration.csv](adeno_calibration.csv) | 75개 보정·검증 목표: 모델값, 문헌값, 허용범위, 통과 여부, 출처 |
| [adeno_shiny_app.R](adeno_shiny_app.R) | 8개 탭의 Shiny 대시보드. 모델 파일을 그대로 `source`합니다. |
| [adeno_qsp_model.dot](adeno_qsp_model.dot) / [.svg](adeno_qsp_model.svg) / [.png](adeno_qsp_model.png) | 기계론적 지도: 138개 노드, 17개 클러스터(ODE 상태 클러스터 포함). 억제는 T자 화살표로 표시했습니다. |
| [adeno_references.md](adeno_references.md) | 참고문헌 75편, 9개 섹션. PubMed로 모두 검증했고, 항목마다 모델에서 어떻게 쓰였는지 적었습니다. |
| [adeno_validation_report.md](adeno_validation_report.md) | 2026-12-10 검증 보고서: v1 결함, v2 구조, 보정 결과, 실패 항목 |

## mrgsolve 모델 (40 ODE states)

| 블록 | 상태 | 핵심 |
|------|------|------|
| A 약물 PK (23) | GUT/C_REL, GUT/C_ELA, GUT/C_LNZ, LEU_B, LEU_S, C_LEU, GUT/C_DNG, IUS, C_LNG, GUT/C_LET, GUT/C_MIF, GUT/C_IBU, GUT/C_TXA, ABE, PGN | 경구 1구획(겉보기 CL/F, V/F). 류프롤라이드 데포는 초기 방출과 지속 방출로 나눕니다. LNG-IUS는 52 mg 저장소에서 20 µg/일(5년 후 10 µg/일)로 방출됩니다. |
| B HPO 축 (5) | RGN, LH, FSH, E2, OVU | 길항제는 GnRH 신호를 Hill 함수로 차단합니다. 작용제는 초기 flare 뒤 수용체를 소실시킵니다. E2는 FSH의 Hill 함수이며 음성 되먹임을 받습니다. 배란 분율은 LH와 프로게스틴/미페프리스톤 점유율로 정해집니다. |
| C 자궁 (4) | ENDO, UTN, LES, HYP | 병변은 로지스틱 성장을 합니다. 증식은 병변 내 E2(혈중 + 국소 아로마타제)의 가파른 Hill 함수이고, 프로게스틴(프로게스테론 저항 반영)이 억제합니다. 미페프리스톤은 세포자멸사를 늘립니다. 자궁 부피 = UTN + LES + HYP. |
| D 병변 생물학 (4) | AROM, PG, NFD, CS | PGE2 → 아로마타제 → 국소 E2 → COX-2의 양성 되먹임(Bulun 고리), 신경섬유(τ ≈ 80일), 중추 감작(τ ≈ 170일) |
| E 출혈·철 (3) | BLC, FE, HB | 월경 창(0–5일)에만 출혈합니다. 출혈량은 내막 상태, 배란, 병변 크기, PGE2에 비례하고 트라넥삼산·NSAID가 줄입니다. 철 흡수는 저장철에 따라 조절되고, 철·혈색소는 질량 보존을 따릅니다. |
| F 골 (1) | BMD | E2 역치(EB50 34 pg/mL, Hill 6.9) 이하에서 골소실이 일어납니다. NETA는 E2 등가 보호 효과를 냅니다. |

**미치료 상태는 정확한 정상상태입니다.** 모든 목표값을 발현 상태로 정규화했고, Hb와 철은 `$MAIN`에서 이분법으로 풉니다. 2년 동안 출력의 변화(drift)는 0입니다. Hb만 월경 주기에 따라 0.25 g/dL 주기 진동합니다.

**20개 시나리오**:

- 무치료
- 대증: NSAID + 트라넥삼산(월경일)
- 호르몬: 주기형 COC, 디에노게스트 2 mg, LNG-IUS
- GnRH 작용제: 류프롤라이드 데포 단독, NETA 5 mg add-back 병용
- GnRH 길항제: 렐루골릭스 단독, 렐루골릭스-CT, 엘라골릭스 150 mg QD / 200 mg BID, 린자골릭스 200→100 mg
- 기타 약물: 레트로졸, 미페프리스톤 10 mg
- 시술: 자궁동맥색전술(UAE), HIFU, HIFU + LNG-IUS, 자궁적출술
- 린자골릭스 중단 후 재성장, 자연 폐경

## 주요 검증 결과 (70 / 75)

- **E2 약력학**:
  - 렐루골릭스 6.3 pg/mL(목표 6.2), 렐루골릭스-CT 27(31.5)
  - 엘라골릭스 150 QD 49(42), 200 BID 11(12)
  - 린자골릭스 200 mg 18(< 20), 100 mg 38(< 60)
  - 류프롤라이드 flare 1.45배 후 억제
- **골밀도**:
  - 류프롤라이드 52주 −5.8 %(−6.3), NETA 5 mg add-back 병용 시 보존
  - 렐루골릭스-CT −1.1 %(−0.74), 지연 CT −2.0 %(−1.95)
  - 엘라골릭스 −0.3 / −3.3 %(−0.32 / −2.49), 린자골릭스 −2.0 %(−2.4)
- **부피**:
  - GnRH 작용제 12주 −43 %(−49), 레트로졸 −42 %(−41)
  - 린자골릭스 12주 −41 %(−55), 24주 −29 %(−32), 중단 후 재성장
  - LNG-IUS 6/12개월 −14/−18 %(−17/−23)
  - 미페프리스톤 −30 mL(−29), UAE 6개월 −32 %(−18)
- **증상**:
  - 미페프리스톤 가상 RCT: VAS 변화 −6.6(−6.63), 완전관해 89 %(88.5 %), 위약 −0.7(−0.95)
  - LNG-IUS 36개월 VAS −84 %(−85 %)
  - COC 6개월 3.0(3.9), 트라넥삼산 MBL −41 %(−40.4 %)
  - 렐루골릭스-CT 무월경 63 %(64.9 %)
- **미달 5개**:
  - LNG-IUS 12→36개월 부피 반등 없음
  - 디에노게스트 부피 −20.5 %(Refaat −7.3 %, 범위 −20 %)
  - 빈혈 환자에서 미페프리스톤 Hb +0.9(+2.13)
  - 렐루골릭스-CT 반응률 100 %(83.8 %)
  - 위약 반응률 0 %(27.6 %)

자세한 내용은 [검증 보고서](adeno_validation_report.md)에 있습니다.

## 실행 (Run)

```r
# 모델 검증 + 시나리오 요약 (약 15초)
Rscript adenomyosis/adeno_mrgsolve_model.R

# Shiny 대시보드
shiny::runApp("adenomyosis/adeno_shiny_app.R")
```

필요 패키지: `mrgsolve`, `shiny`, `ggplot2`.

## 면책 (Disclaimer)

연구·교육용 모델입니다. 임상 진료 결정에 사용하지 마십시오.
