# 급성 신손상 (Acute Kidney Injury, AKI) QSP Model

[![AKI Map](aki_qsp_model.png)](aki_qsp_model.svg)

**분류:** 신장학 / 중환자의학 (Nephrology / Critical Care)  
**디렉토리:** [`acute-kidney-injury/`](.)

---

## 병태생리 개요 (Pathophysiology)

급성 신손상(AKI)은 **48시간 이내 혈청 크레아티닌 ≥ 0.3 mg/dL 상승, 또는 7일 이내 기저치의 1.5배 이상 상승, 또는 6시간 이상 소변량 < 0.5 mL/kg/h** 로 정의되는 임상 증후군입니다(KDIGO 2012). 전 세계 입원 환자의 10–15%, ICU 환자의 50% 이상에서 발생하며 원내 사망률을 최대 5–10배 높입니다.

### 세 가지 주요 아형 (Three Subtypes)

| 아형 | 주요 기전 | 대표 원인 |
|------|----------|----------|
| **허혈-재관류 손상 (IRI)** | ATP 고갈 → 미토콘드리아 기능부전 → 아폽토시스/괴사/페롭토시스 | 대수술, 심인성 쇼크, 저혈량증 |
| **신독성 (NTX)** | 직접 세뇨관 세포 독성, 산화스트레스, GSH 고갈 | 시스플라틴, 아미노글리코시드, 조영제 |
| **패혈증 연관 (SA-AKI)** | LPS/DAMPs → TLR4 → NF-κB → 미세혈관 장애 + 사이토카인 폭풍 | 패혈증, 패혈성 쇼크 |

### 핵심 병태생리 경로

| 경로 | 메커니즘 |
|------|---------|
| **미세혈관 기능부전** | ET-1↑, Ang II↑, NO↓, TXA2↑ → 구심성 세동맥 수축 → GFR↓ → 수질 저산소증 |
| **세뇨관 세포 손상** | ATP 고갈 → mPTP 개방 → Cyt-c 방출 → Casp-9/3 → 아폽토시스; GPx4↓ → 지질과산화 → 페롭토시스 |
| **산화스트레스** | ROS↑ (미토콘드리아·NOX) → GSH 고갈 → Nrf2/HO-1 대항 부족 → 세포사멸 |
| **염증 폭풍** | DAMPs → TLR4 → NF-κB → IL-6, TNF-α, IL-1β↑ → 중성구 침윤 → NET형성 |
| **세뇨관 폐색 및 역류** | 솔가장자리 탈락 → 관내 캐스트 → 폐색 → filtrate backleak |
| **세뇨관 수복 실패** | G2/M 정지 → TGF-β1↑ → 근섬유모세포 활성화 → 섬유화 → AKI-to-CKD |

---

## KDIGO AKI 병기 (Staging)

| Stage | 혈청 크레아티닌 | 소변량 |
|-------|--------------|-------|
| **1** | ×1.5–1.9 기저치 또는 +0.3 mg/dL | < 0.5 mL/kg/h × 6–12h |
| **2** | ×2.0–2.9 | < 0.5 mL/kg/h × ≥12h |
| **3** | ×3.0 이상 또는 투석 | < 0.3 mL/kg/h × ≥24h 또는 무뇨 × ≥12h |

---

## 모델 산출물 (Deliverables)

| 파일 | 설명 |
|------|------|
| `aki_qsp_model.dot` | Graphviz 기계론적 지도 (13 클러스터, 269 노드, 199 엣지) |
| `aki_qsp_model.svg` | 벡터 그래픽 (인터랙티브 뷰) |
| `aki_qsp_model.png` | 래스터 이미지 (150 dpi) |
| `aki_mrgsolve_model.R` | mrgsolve ODE 모델 (27 구획, 12 시나리오, 보정 스크립트 포함) |
| `aki_shiny_app.R` | Shiny 인터랙티브 대시보드 (8 탭, 모델 파일을 source) |
| `aki_references.md` | 참고문헌 88개 (PubMed 검증 완료, 14개 섹션) |
| `aki_calibration.csv` | 문헌 대비 보정 결과 37개 항목 |
| `aki_validation_report.md` | 2026-12-10 검증 보고서 (v1 결함·v2 변경·남은 한계) |

---

## 모델 사양 (Model Specifications)

### 기계론적 지도
- **13 서브그래프 클러스터**: ①유발 인자·위험 요인, ②신장 미세혈관 기능부전, ③세뇨관 세포 손상 (아폽토시스/괴사/페롭토시스), ④산화스트레스 (ROS·GSH·Nrf2), ⑤선천 면역·염증 (NF-κB·NLRP3·IL-6·TNF-α), ⑥사구체 여과 및 소변 역학, ⑦AKI 바이오마커, ⑧Furosemide PK (OAT1/3·NKCC2), ⑨Vasopressors·NAC·CRRT PK/PD, ⑩세뇨관 수복·재생, ⑪부적응적 수복 → AKI-to-CKD, ⑫임상 결과, ⑬mrgsolve ODE 상태 대응표
- **269 노드 · 199 엣지** (억제 관계는 tee 화살표, `[state X]` 표기는 ODE 구획과 대응)

### mrgsolve ODE 모델 (27 구획, 시간 단위 = 시간)
| 모듈 | 구획 |
|------|------|
| **Drug PK (8)** | Furosemide gut/central/peripheral · Norepinephrine · NAC · 유리 백금 central/peripheral/신조직 |
| **에너지·산화환원 (4)** | ATP · Hypoxanthine(XO 기질) · ROS · GSH |
| **세뇨관 질량 (3)** | 생존(TUB) · 손상(INJ) · 소실(DEAD) — 합이 1로 보존 |
| **염증 (2)** | TNF-α · IL-6 |
| **기능·바이오마커 (5)** | NGAL · KIM-1 · 혈청 크레아티닌 · Cystatin C · 누적 소변량 |
| **수복·섬유화 (4)** | Repair capacity · TGF-β1 · Myofibroblast · Fibrosis |
| **독성 전달 (1)** | CISEFF (백금 손상 신호, 지연 전달) |

GFR은 상태가 아니라 신혈류 × 여과 가능 세뇨관 질량 × 세뇨관사구체 되먹임 항으로 계산되고,
크레아티닌은 생성(≈1.3 g/일)과 GFR·CRRT 청소율의 질량 균형으로 움직입니다.
무자극 기저 상태는 180일 동안 변화가 없는 진짜 정상상태입니다.

### 치료 시나리오 (12개)
1. **무자극 대조군** — 정상상태 확인
2. **중등도 IRI (심장수술형)** — KDIGO 1단계, 7일 내 회복
3. **중증 IRI** — KDIGO 2–3단계
4. **IRI + Furosemide 40 mg IV q12h** — 소변량↑, 회복은 변화 없음
5. **IRI + NAC 정주 프로토콜** — GSH 보충, 신기능 이득 없음
6. **중등도 패혈증 연관 AKI**
7. **패혈성 쇼크 (승압제 없음)**
8. **패혈성 쇼크 + Norepinephrine**
9. **패혈성 쇼크 + NE + CRRT**
10. **시스플라틴 75 mg/m² 1주기** — 7–10일째 크레아티닌 최고
11. **시스플라틴 3주기 (q3w)**
12. **중증 IRI 90일 추적** — AKI-to-CKD 전환 (eGFR 58, 섬유화 17 %)

### 임상시험 보정 파라미터
| 참고 임상시험 | 보정 데이터 |
|-------------|-----------|
| Mehta et al. Lancet 2015 | KDIGO staging criteria (sCr×1.5/2.0/3.0) |
| Gaudry et al. NEJM 2016 | Early CRRT vs delayed — 90d mortality ~48% |
| Zarbock et al. JAMA 2016 | Early RRT initiation benefit in AKI-3 |
| Mishra et al. JASN 2003 | NGAL rise within 2h of IRI |
| Han et al. Kidney Int 2002 | KIM-1 shedding kinetics |
| Meersch et al. ICM 2017 | TIMP-2·IGFBP7 prediction cutoff |
| Felker et al. NEJM 2011 | Furosemide dose-response in decongestion |

### Shiny 대시보드 (8 탭)
| 탭 | 내용 |
|----|------|
| ① 환자 프로파일 | 아형·중증도·치료 선택, KDIGO 병기 요약, 개요 그래프 |
| ② Drug PK | Furosemide · NAC · Norepinephrine · 백금(혈장/신조직) 농도 |
| ③ 세뇨관 생물학 | ATP · ROS · GSH · 복합 스트레스, 세뇨관 질량 3분획 |
| ④ 임상 엔드포인트 | eGFR · sCr · MAP, 6시간 소변량과 KDIGO 역치 |
| ⑤ 바이오마커 | NGAL · KIM-1 · Cystatin C · TNF-α · IL-6 |
| ⑥ 시나리오 비교 | 내장 12개 시나리오의 sCr 곡선과 요약표 |
| ⑦ AKI-to-CKD | TGF-β1 · 근섬유모세포 · 섬유화 · 수복능, 90일 결과 |
| ⑧ 보정 | `aki_calibration.csv` 문헌 대비 비교표 |

---

## 실행 방법 (Usage)

```r
# 1) mrgsolve 모델 실행
install.packages(c("mrgsolve", "dplyr", "ggplot2", "tidyr"))
source("aki_mrgsolve_model.R")

# 2) Shiny 앱 실행
install.packages(c("shiny", "mrgsolve", "ggplot2", "dplyr", "tidyr"))
shiny::runApp("aki_shiny_app.R")
```

```bash
# 3) 기계론적 지도 재렌더링
dot -Tsvg aki_qsp_model.dot -o aki_qsp_model.svg
dot -Tpng -Gdpi=150 aki_qsp_model.dot -o aki_qsp_model.png
```

---

## 핵심 약물 PK/PD 요약

| 약물 | 모델 특성 |
|------|---------|
| **Furosemide** | 2구획 PK (CL 8.4 L/h, t½ 2 h) · OAT1/3 분비로 결정되는 관내 전달 · 소변량은 늘지만 GFR·회복은 변화 없음 (Cantarovich 2004, Ho 2010) |
| **Norepinephrine** | 1구획 PK (t½ ~2.5분) · Emax로 MAP↑ → 자동조절 회복 (SEPSISPAM 목표 65–75 mmHg) |
| **N-Acetylcysteine** | 1구획 PK (150 mg/kg 후 최고 ~310 mg/L) · GSH 합성 촉진 · 신기능 이득 없음 (ACT, PRESERVE) |
| **Cisplatin** | 유리 백금 2구획 + OCT2 매개 신조직 축적 + 지연 손상 신호(CISEFF) → 7–10일째 크레아티닌 최고 |
| **CRRT** | 유출량(mL/kg/h) × 체중으로 계산한 크레아티닌 청소 · IL-6 제거 · 25 vs 40 mL/kg/h 차이 없음 (RENAL, ATN) |

---

## 참고문헌 요약 (References Summary)

88개 PubMed 문헌(전부 검증 완료), 14개 섹션으로 분류:
- 역학·부담(4), KDIGO 기준(2), IRI 병태생리(5), 신독성(3), 패혈증-AKI(3),
  산화스트레스·미토콘드리아(4), 염증(3), 바이오마커(5), Furosemide(3),
  Vasopressors(2), NAC(2), CRRT(3), AKI-to-CKD(5), QSP 모델링(4),
  임상시험·가이드라인(4), 바이오마커-유도 예방(3)

전체 목록: [`aki_references.md`](aki_references.md)

---

## 검증 상태 (Validation status)

2026-12-10에 `claude-opus-5-5` 모델로 재검증했습니다. v1은 **FAIL**(모델 객체 생성 불가, 정상상태 부재,
무자극에서도 신장이 완전히 소실, 문헌 링크 0/55)이었고, 이 디렉토리의 v2가 그 결과물입니다.
자세한 결함 목록·변경 내역·남은 한계는 [`aki_validation_report.md`](aki_validation_report.md)를 참고하세요.

---

## 면책 조항

본 모델은 교육 및 연구 목적의 정성적·반정량적 QSP 모델이며, 임상 의사결정에 직접 사용해서는 안 됩니다.
