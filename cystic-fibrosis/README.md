# 낭성 섬유증 (Cystic Fibrosis, CF) — QSP Model

> **2026-12-16 검증 완료 (v2).** v1은 한 번도 실행된 적이 없었습니다 (mrgsolve 컴파일
> 실패 4건). 약동학은 FDA 라벨 대비 3~12배 어긋나 있었고, 참고문헌 53편 중 30편이
> 잘못되어 있었으며 그중 4편은 PubMed에 존재하지 않는 가공 인용이었습니다.
> v2는 25개 ODE의 재구축입니다 — 전체 내역은 [`cf_validation_report.md`](cf_validation_report.md).

## 개요

낭성 섬유증은 **CFTR**(Cystic Fibrosis Transmembrane conductance Regulator) 유전자의
상염색체 열성 변이로 생기는 질환으로, 외분비선의 염소·중탄산 분비 장애가 기도 표면
액체(ASL) 탈수 → 점액섬모청소 장애 → 만성 세균 감염 → 호중구성 염증 → 비가역적 기도
파괴로 이어집니다. CFTR 조절제(특히 ELX/TEZ/IVA = Trikafta)의 등장으로 치료 패러다임이
근본적으로 바뀌었습니다.

---

## 핵심 기전

| 단계 | 기전 | 임상 결과 |
|------|------|---------|
| CFTR 변이 | 클래스 I–VI | 단백 부재 / 처리 장애 / 게이팅 결손 / 전도도 감소 |
| ΔF508 처리 장애 (II) | ER 품질관리 → ERAD로 약 99% 분해 | 정단막 CFTR < 1% |
| ASL 탈수 | CFTR 분비 ↓ + ENaC 과활성 | ASL 높이 7 µm → 약 2 µm |
| 점액섬모청소 장애 | 청소율이 ASL에 급격히 의존 | 점액 저류, Pa 집락화 |
| 만성 감염 | 부유균 + 바이오필름 저장소 | 객담 Pa 10^8–10^9 CFU/mL |
| 호중구성 염증 | IL-8 → 호중구 → 유리 엘라스타제 | 누적 구조 손상, ppFEV1 감소 |

---

## 모델 구성

### 1. 기계론적 지도 — [`cf_qsp_model.dot`](cf_qsp_model.dot)

**172 노드 · 253 엣지 · 12 클러스터.** CFTR 유전자·mRNA → 단백 처리(ER QC, 샤페론,
ERAD) → 채널 게이팅 → ENaC/이온수송 → ASL·점액섬모청소 → 염증 → 감염·바이오필름 →
폐 기능 → 조절제 PK/PD → 기타 치료 → 전신 영향 → 임상 엔드포인트.

v2에서 수정: 세 조절제의 PK 수치, 땀 염소 임계값(≥60이 CF 진단), 교정제 결합 부위,
그리고 **lumacaftor PK 사슬과 CYP3A 유도 → ivacaftor 노출 80% 감소** 경로 신설.

[![CF QSP Model](cf_qsp_model.png)](cf_qsp_model.svg)

### 2. mrgsolve ODE 모델 — [`cf_mrgsolve_model.R`](cf_mrgsolve_model.R)

**25개 상태변수** (PK 10 + 질환 15), 시간 단위는 시간(h).

| 영역 | 상태변수 |
|------|---------|
| 약동학 | ivacaftor 2구획, tezacaftor, elexacaftor, lumacaftor, 객담 토브라마이신 |
| CFTR | band B (미성숙) · band C (정단막) — **CFTR 기능은 이 구획에서 읽습니다** |
| 기도 | ASL 높이, 점액 부하 |
| 감염 | 부유 Pa, 바이오필름 Pa |
| 염증 | IL-8, 호중구, 유리 엘라스타제 |
| 결과 | 누적 구조 손상, ppFEV1, 누적 악화, BMI, CFQ-R |

무치료 환자는 `$MAIN`에서 풀린 자기 고정점에서 출발합니다 (5년 표류: ppFEV1 0.036 pp).

**8개 시나리오**: 무치료 · ivacaftor(G551D) · LUM/IVA(Orkambi) · TEZ/IVA(Symdeko) ·
ELX/TEZ/IVA(Trikafta) · 흡입 토브라마이신 · ETI+토브라마이신 · ETI+dornase alfa+고장식염수.

```bash
CF_RUN=1 Rscript cf_mrgsolve_model.R
```

### 3. 보정 — [`cf_calibration.R`](cf_calibration.R)

보정 대상을 의도적으로 좁게 잡았습니다.

| 단계 | 적합 대상 | 앵커 |
|------|----------|------|
| 1 | 네 조절제의 ka·V/F (CL/F는 용량/AUC로 해석적) | FDA 라벨 4종의 AUCss·tmax·유효 반감기 |
| 2 | 교정제·증강제 약력학, 땀 염소 곡선 (12개) | 땀 염소 변화 4건 + 양 끝점 2건 |
| 3 | 점액→기도폐쇄 매핑 (6개) | 기준선 ppFEV1·야생형 ppFEV1·기준선 악화율·ETI ΔppFEV1 |

**그 아래의 모든 임상 지표는 보정하지 않았습니다.**

### 4. Shiny 앱 — [`cf_shiny_app.R`](cf_shiny_app.R)

8개 탭 (환자 프로파일 · 조절제 PK · CFTR과 바이오마커 · 폐 기능 · 임상 엔드포인트 ·
기도 환경 · 시나리오 비교 · 검증). 모델 코드를 자체 복제하지 않고
`cf_mrgsolve_model.R`을 `source()` 합니다.

```bash
Rscript -e 'shiny::runApp("cf_shiny_app.R", port = 8080)'
```

### 5. 참고문헌 — [`cf_references.md`](cf_references.md)

**77편, 전부 PubMed E-utilities로 검증.**

---

## 약동학 (FDA 라벨 대조)

| 약물 | 용법 | CL/F (L/h) | V/F (L) | t½eff (h) | 모델 AUCss | 라벨 AUCss |
|-----|------|-----------|---------|----------|-----------|-----------|
| Ivacaftor | 150 mg q12h | 12.82 | 277 | 15.0 | 11.70 | 11.7 |
| Tezacaftor | 100 mg qd | 1.120 | 40.6 | 25.1 | 89.3 | 89.3 |
| Elexacaftor | 200 mg qd | 1.235 | 48.8 | 27.4 | 162.0 | 162 |
| Lumacaftor | 400 mg q12h | 2.020 | 73.4 | 25.2 | 198.0 | 198 |
| Tobramycin | 흡입 300 mg bid, 28일 on/off | — | — | — | 객담 Cmax 1218 µg/mL | ~1200 µg/g |

Lumacaftor 병용 시 ivacaftor CL/F는 CYP3A 유도로 **5.33배** 증가합니다 (ORKAMBI 라벨).

---

## 보정·검증 대상 임상시험

| 시험 | 치료 | 유전형 | ΔppFEV1 | ΔSweat Cl | 악화 |
|------|-----|-------|---------|-----------|------|
| STRIVE (Ramsey 2011) | ivacaftor | G551D | +10.6 pp | −48.1 | HR 0.46 |
| TRAFFIC/TRANSPORT (Wainwright 2015) | LUM/IVA | F508del/F508del | +2.6~+3.0 | ~−8 | RR 0.61–0.70 |
| EVOLVE (Taylor-Cousar 2017) | TEZ/IVA | F508del/F508del | +4.0 | −10.1 | RR 0.65 |
| VX-445-102 (Middleton 2019) | ELX/TEZ/IVA | F508del/MF | +14.3 | −41.8 | RR 0.37 |
| VX-445-103 (Heijerman 2019) | ETI vs TEZ/IVA | F508del/F508del | +10.0 | −45.1 | — |
| TOBI (Ramsey 1999) | 흡입 토브라마이신 | 만성 Pa | +10% 상대 | — | 입원 감소 |

v1은 VX-445-103을 "AURORA", EVOLVE를 "EVOLENT"라고 불렀습니다. 둘 다 존재하지 않는
이름입니다.

---

## 검증 결과 (2026-12-16)

```
Rscript cf_validation_check.R
  A–E·G절   64 / 64 PASS,  0 FAIL
  기록 항목  12 / 19 적중 (빗나간 7건은 보고서 §5에 기록)
  총 85개 점검 → cf_validation_results.csv
```

알려진 한계: 게이팅 변이(G551D)의 폐 기능 반응 과대추정, 조절제 초기 반응이
관측보다 느림, 악화율 감소 과대추정. 자세한 내용과 그 이유는
[`cf_validation_report.md`](cf_validation_report.md) §5·§9.

---

## 파일 목록

| 파일 | 설명 |
|------|------|
| [cf_qsp_model.dot](cf_qsp_model.dot) / [.svg](cf_qsp_model.svg) / [.png](cf_qsp_model.png) | 기계론적 지도 (172 노드, 12 클러스터) |
| [cf_mrgsolve_model.R](cf_mrgsolve_model.R) | mrgsolve ODE 모델 (25 상태, 8 시나리오) |
| [cf_calibration.R](cf_calibration.R) | 3단계 파라미터 보정 |
| [cf_validation_check.R](cf_validation_check.R) | 자동 검증 85개 점검 |
| [cf_shiny_app.R](cf_shiny_app.R) | Shiny 대시보드 (8탭) |
| [cf_references.md](cf_references.md) | 참고문헌 77편 (전부 PubMed 검증) |
| [cf_validation_report.md](cf_validation_report.md) | 2026-12-16 검증 보고서 |
