# 피부 T세포 림프종 QSP 모델 검증 보고서
# Cutaneous T-Cell Lymphoma (MF / Sézary) QSP Model — Validation Report

| 항목 | 내용 |
|------|------|
| 검증일 (UTC) | 2026-12-16 |
| 대상 디렉토리 | `cutaneous-t-cell-lymphoma/` |
| 검증자 | Claude Code (`claude-opus-5-5`, Claude Opus 5.5) · Claude Code Routine |
| 실행 환경 | R 4.3 · mrgsolve 2.0.1 · shiny 1.16.0 · Graphviz · headless Chromium (Playwright) |
| 판정 | **FAIL (v1) → PASS (v2 재구축, 기록된 예측 실패 9건)** |
| 자동 점검 | `ctcl_validation_check.R` → **89 / 98 PASS** (A–E·G절 0 실패; F절 보류 예측 9건 실패를 기록) |
| 문헌 점검 | `python3 scripts/validate_refs.py cutaneous-t-cell-lymphoma/ctcl_references.md` → **210 / 210 OK** (v1의 무관 항목 1편 교체, 보정 근거 29편 추가) |
| Shiny | `testServer` 7개 입력 조합 + 가상집단 탭 → **191 렌더 / 0 오류**; headless Chromium 14탭 / Shiny 오류 0 · JS 오류 0 |

---

## 1. v1에서 발견된 결함

### 1.1 한 번도 실행되지 않았음
v1 파일 머리말 자체가 "이 컨테이너에 R이 없어 한 번도 실행되지 않았다"고 적고 있었고, 실제로
`CTCL_RUN=1 Rscript ctcl_mrgsolve_model.R`은 첫 환자 생성에서 중단됐습니다.

```
Error: 'cmt' is not an exported object from 'namespace:mrgsolve'
```

이 한 줄(`mrgsolve::cmt()` → `names(init())`)을 고치면 24개 시나리오가 모두 돌아갔지만, 결과는 다음과 같았습니다.

### 1.2 정상상태가 없음, 자연경과 붕괴
* "감시 결손 0"인 환자조차 정상상태가 아님: IB MF의 mSWAT가 1년에 19 → 29. 면역적합도 `IMMF`를
  피부 풀의 **1일 변화량**만으로 이분법 탐색했기 때문에 혈액·림프절·사이토카인은 평형이 아니었습니다.
* 누적 위험 상태 `HZD`/`HZI`가 평형화 과정(≈1,200일) 동안 쌓인 값을 그대로 가지고 시작했고, 내장 클론
  `NVS`는 수용능이 없어 지수적으로 증가 → 누적 위험 **1e17**, 병기 **IA 10년 생존 0%** (Agar 2010: IA 5년 DSS 98%).
* 감시 결손 10%에서 IA mSWAT 7 → 86 (10년), IIB 64 → 141.
* 약물저항 아클론은 CTL 살해를 절반만 받아(`RESI = 0.5`) **약 없이도** 감수성 클론을 경쟁 배제했습니다.

### 1.3 PK·단위
* MMAE Cmax **0.35 ng/mL, tmax 13일** (관측 ≈5 ng/mL, 1–3일).
* 인터페론 용량이 `MU × 5`라는 정의 없는 단위였고, 로미뎁신은 4시간 주입이 아니라 볼루스.
* `MMAE2`, `ADA`는 도함수 0인 자리표시 상태.

### 1.4 병기·예측
* IVA1 Sézary가 959/µL로 **B2(≥1000) 정의를 충족하지 못함**.
* 보리노스타트가 SS에서 mSWAT −92%·Sézary −94% (MAVORIC: 보리노스타트 GLOBAL ORR 4.8%), TSEB 12 Gy −26%
  (Hoppe 2015 ORR 88%), 인터페론 0%, 메토트렉세이트 1%, 항생제 효과 없음.
* 머리말에서 "적합했다"고 한 모가물리주맙 혈액 반응(64.7%)이 시나리오 11에서 확인되지 않음.
* 구조 실험 E1에서 피부 NK를 늘리자 피부 반응이 오히려 **감소**(주장과 반대).

### 1.5 문헌
181편 중 165편이 스크립트 1차 통과. 나머지 16편 중 15편은 실제 레코드였고, 한 단어 제목(*Bexarotene* 등)을
스크립트가 읽지 못해 생긴 오탐이었습니다. 실제 결함은 159번(“(99m)Tc-anti-EGFR antibody” MICAD 항목, CTCL과
무관) 1편이었습니다. 다만 모델 보정에 쓴 핵심 시험 대부분(Olsen 2007, Whittaker 2010, Duvic 2001, Agar 2010,
Hoppe 2015, 각 약물의 PK 문헌)이 목록에 **없었습니다**.

---

## 2. v2에서 한 일

### 2.1 구조 (v1의 개념은 유지)
"한 클론 · 세 구획 · 두 숙주 변수"와 CD69/CCR7로 MF·SS를 같은 방정식에서 얻는 설계는 유지했습니다.

| 변경 | 내용 |
|------|------|
| 병기 = 안정 평형점 | KEVO = 0에서 66개 상태 모두 정확한 고정점 (연간 상대 표류 ≤ 6e-11). 병기별 `KSKF`·`IMMF`를 목표 피부부하·병변밀도에 수치적으로 맞춤 |
| 자연 진행 | 새 상태 `EVO`(클론 적합도, 분열 수 ∝ 부하)가 니치를 넓힘. 위험은 부하에 포화(`HD50`) |
| 중립 방향 | 저항성 아클론의 CTL 살해 동일(RESI = 1), CCR4 의존 귀소를 기저 발현으로 정규화 → FRES·CCR4·CD30·SENSF가 무치료 경과를 바꾸지 않음(가상집단 변동에 사용) |
| 전환 아클론 | 고유 니치(`FTRC`)를 주어 GTRF 2.1–2.2 사이에서 0% ↔ 38%로 뒤집히던 경쟁 배제 칼날을 제거 |
| 병변 형태 | 종양 분획을 Hill(n = 8, D50 = 0.65)로 바꿔 IB가 T3로 잘못 분류되던 문제 해결 |
| 혈액 재순환 | KHOME/KEGR을 일 단위 체류에 맞게 상향 |
| PK | 모가물리주맙(Mukai 2020), BV+MMAE(Suri 2018, Younes 2010), 로미뎁신 4시간 주입(Woo 2009), 보리노스타트(Kelly 2005), 인터페론 MU 단위, MTX 효과구획 |
| 독성 | 신경병증·발진을 0–4 등급으로 포화, 발진은 피부 점유율 × IRESP² |
| 채점 | Olsen 2011: B0/N0 기저 구획은 진행할 때만 GLOBAL을 제한(v1은 "CR"로 처리), 2회 연속 방문 확인, ORR4 |
| 가상 집단 | 시험별 병기 혼합; 전치료 실패 후 등록 시험은 클론이 평형점의 55–90%에서 재성장 중인 상태로 시작 |

### 2.2 병기 (C절 — 16/16)
10개 병기 모두 ISCL/EORTC TNMB 정의를 충족: IA T1N0M0B0 (mSWAT 7.5) · IB T2 (31) · IIA T2N1 · IIB T3 (93) · IIIA T4B0 ·
IIIB T4B1 (705/µL) · IVA1 T4N2B2 (2,229/µL) · IVA2 N3 · IVB M1. TARC는 병기와 함께 단조 증가(SS 9,356 pg/mL, Kakinuma 2003).

### 2.3 자연경과 (D절 — 11/11, `KEVO`·`HDIS`·`HD50` 적합)

| 병기 | IA | IB | IIA | IIB | IIIA | IIIB | IVA1 | IVA2 | IVB |
|---|---|---|---|---|---|---|---|---|---|
| 모델 5년 DSS | 0.98 | 0.90 | 0.83 | 0.63 | 0.54 | 0.47 | 0.37 | 0.25 | 0.21 |
| Agar 2010 | 0.98 | 0.89 | 0.89 | 0.56 | 0.57 | 0.48 | 0.41 | 0.23 | 0.18 |

### 2.4 PK (B절 — 12/12)
모가물리주맙 1 mg/kg Cmax 20.8 µg/mL · t½ 18.3일; BV Cmax 31.1 µg/mL · t½ 6.0일; MMAE 4.6 ng/mL @ 1.5일;
로미뎁신 327 ng/mL · AUC 1,554 ng·h/mL; 보리노스타트 356 ng/mL · AUC 1.59 µg·h/mL; 인터페론 3 MU 22 IU/mL @ 5 h.

### 2.5 약효 보정 (E절 — 14/14)
약제마다 효력 상수 하나를 시험 하나에 적합(`ctcl_calibration.R drugs`, 로그 척도 이분법, n = 60):
보리노스타트 피부 18%(16%) · 모가물리주맙 혈액 68%(68%) · BV ORR4 50%(50%) · 로미뎁신 33%(34%) · 벡사로텐 43%(45%) ·
젬시타빈 68%(68%) · 인터페론 60%(55%; 직접살해 하한, DC 경로만으로 도달) · nbUVB 75%(75%) · MTX 33%(33%) ·
TSEB 87%(88%) · 발진 25%(24%) · 클로르메틴 47%(47%) · ECP 53%(55%). 무치료 팔 반응 0%.

### 2.6 보류 예측 (F절 — 18/27)
**맞은 것**: GLOBAL ORR 모가 > 보리노스타트; 무치료 전치료실패 환자의 진행(PFS 중앙 196일); 모가 SS > MF;
ALCANZA 의사선택군 ORR4 20%(≈10%)·BV와의 차이; CD30 < 5%에서 BV 반응 감소(Kim 2015); 저용량 알렘투주맙 SS 77%;
ECP+IFN > ECP; TTNT 인터페론 > 젬시타빈(Hughes 2015); 피부 반응의 용량 비의존성(1 vs 3 mg/kg 차이 0.1%p) 및
NK 증가 시 피부 반응 증가(E1, v1과 달리 주장과 일치); TSEB의 피부 CD8 고갈(E5); CD69 → Sézary 단조성(E6);
벡사로텐 FT4 0.77 ng/dL·TG 432 mg/dL; BV 신경병증 2등급·ANC 최저 1.9.

**기록된 실패 (9건)**

| 점검 | 모델 | 문헌 |
|---|---|---|
| MAVORIC 모가 피부 ORR | 60% | 42% |
| MAVORIC 모가 GLOBAL ORR | 57% | 28% |
| MAVORIC 보리노스타트 GLOBAL ORR | 18% | 4.8% |
| MAVORIC 보리노스타트 혈액 ORR | 49% | ~18% |
| PFS 중앙값 보리노스타트 / 모가 | 546일 내 미도달 | 94 / 234일 |
| TSEB 지속기간 (TTNT) | 222일 | DOR ~490일 |
| 로미뎁신 선행 → BV 효과 증가 (E3) | −0.2%p (CD30 0.05 → 0.12) | v1의 가설 |
| 항생제 단기 투여 후 mSWAT 감소 | 4% | Lindahl 2019 ≥10% |

공통 원인: (1) SS에서 피부는 혈액과 빠르게 재순환하는 풀이라 피부·혈액 반응이 강하게 결합되어 있고
(GLOBAL ≈ 피부), (2) 평형점이 작은 추가 살해에 민감하며, (3) 지속 투여가 획득 내성 없이 새 평형을 유지해
PFS가 늦어집니다. 모가물리주맙의 Treg → CD8 방출(`KTRMOG`)을 피부 ORR에 맞추려 했으나 하한(0.01)에 닿았고,
Treg 효과가 0이어도 피부 ORR은 목표를 넘습니다. 따라서 발진–반응 연관(Trum 2022)은 재현되지 않습니다.

### 2.7 수치 강건성 (G절 — 2/2)
rtol 1e-6 vs 1e-10 + hmax 0.1에서 mSWAT 최대 상대차 ≤ 6e-7. 24개 시나리오 최소 상태 −2e-10.

### 2.8 Shiny
앱은 모델을 복제하지 않고 `source`합니다. v2 API로 갱신(병기 기본 표현형, CD69/CCR7 직접 지정 시 재평형화,
"감시 결손" 슬라이더 → IRESP·KEVO 슬라이더)했고, **⑭ 가상 집단 ORR 탭**을 추가했습니다.
`testServer` 191 렌더 / 0 오류, headless Chromium 14탭 Shiny 오류 0 · JS 오류 0. B0 환자에서 −500%까지 늘어나던
구획별 감소율 그래프의 y축을 ±100%로 고정했습니다.

### 2.9 지도
v2 구조를 반영해 PK 라벨(모가 t½ 17–18일, BV/MMAE, 로미뎁신 1구획), 발진 기전(점유율 × IRESP²), 부분 귀소 차단,
발진–반응 연관을 "v2에서 재현되지 않음"으로 표기하고, **21. 병기 평형점 · 클론 진화** 클러스터(STAGESP, EVO,
위험식, 전치료 실패, IRESP, 중립 방향, 전환 니치)를 추가했습니다. 194 노드 / 283 엣지 / 22 클러스터, SVG·150 dpi PNG 재생성.

### 2.10 문헌
210편 (181 + Q절 29). 159번을 Golden 2007(벡사로텐 TSH 억제)로 교체. `scripts/validate_refs.py`에서 세 가지
오탐 패턴을 고쳤습니다: (1) 연도 바로 뒤 이탤릭 제목(한 단어 제목), (2) 저자 "Anon", (3) 소문자 성 접두어
("van der Graaf"). Cushing's, chronic urticaria, Crohn's, colorectal cancer 파일로 회귀 확인.

---

## 3. 남은 한계
1. 위 9건의 보류 예측 실패 (2.6).
2. 벡사로텐 PK(F, V, CL)는 문헌 확인이 안 된 가정값입니다.
3. 전치료 실패 상태(FPRE)는 균등분포 가정이며 실제 등록 시 부하 분포는 알려져 있지 않습니다.
4. 대세포 전환·내장 침범은 결정론적이며, 확률적 전환 사건은 표현하지 않습니다.
5. 생존은 위험 적분이며 경쟁위험 모형이 아닙니다.

## 4. 재현
```bash
cd cutaneous-t-cell-lymphoma
Rscript ctcl_mrgsolve_model.R              # 병기·자연경과·24 시나리오·구조 실험 E1–E6
Rscript ctcl_validation_check.R            # 98개 점검 → ctcl_validation_results.csv (~1분)
Rscript ctcl_calibration.R stages|history|drugs [PAR]   # 적합 과정 재현
python3 ../scripts/validate_refs.py ctcl_references.md
LANG=C.UTF-8 Rscript -e "shiny::runApp('ctcl_shiny_app.R', port = 8080)"
dot -Tsvg ctcl_qsp_model.dot -o ctcl_qsp_model.svg
dot -Tpng -Gdpi=150 ctcl_qsp_model.dot -o ctcl_qsp_model.png
```
