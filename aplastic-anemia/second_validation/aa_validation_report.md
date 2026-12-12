> **Second independent session (2026-12-12).** This folder keeps the rebuild made by a second session that validated
> the same v1 model in parallel with the canonical one in the parent folder. It is a stand-alone 36-state model with its
> own 54-check suite (48 pass); run it from this folder with `Rscript aa_validation.R`. The map, Shiny app and
> references referred to below were superseded by the canonical versions in `../`; the comparison is in
> `../aa_validation_report.md` (section 6).

# 재생불량성 빈혈 (AA) QSP 모델 검증 보고서

| 항목 | 내용 |
|------|------|
| 검증일 (UTC) | 2026-12-12 |
| 대상 | `aplastic-anemia/` (라이브러리 42번째 검증, 42/416) |
| 검증자 | Claude Code · `claude-opus-5-5` (Claude Opus 5.5) |
| 도구 | R 4.3.3 + mrgsolve, shiny `testServer` + headless Chromium (Playwright), Graphviz 2.43, PubMed E-utilities |
| 판정 | **FAIL → PASS (v2)** — 54개 체크 중 48개 통과, 통과 못한 6개는 보정 미달로 기록 |
| 검증 스위트 | [`aa_validation.R`](aa_validation.R) → [`aa_validation_output.txt`](aa_validation_output.txt) · [`aa_calibration.csv`](aa_calibration.csv) |

---

## 1. v1에서 무엇이 틀렸는가

| 영역 | 상태 | 내용 |
|------|------|------|
| 코드 | **로드 불가** | 20개 구획이 `$CMT`와 `$INIT`에 중복 선언되어 `mcode()`가 "Duplicated model names"로 실패했습니다. Shiny 앱은 미설치 패키지(`shinydashboard`, `plotly`)를 요구하고 같은 오류를 가진 두 번째 모델 사본을 내장했습니다. |
| 시나리오 | **실행 불가** | `$CMT`를 지워 패치해도 IST 시나리오는 `CsA_F` 미정의로 멈췄고, `rate = -2`(모델링된 지속시간)를 쓰면서 지속시간을 정의하지 않았습니다. 다나졸은 투약 이벤트가 없었고, HSCT는 시뮬레이션 뒤 `HSC` 열에 숫자를 더하는 후처리였습니다. |
| 단위 | **치명적** | 투약 이벤트는 시간(h) 단위, 질환 속도는 일(d) 단위, 시뮬레이션 끝은 365(일로 의도). PK 구획에는 흡수 구획이 없었고 경구 약물이 혈장에 직접 들어갔습니다. |
| 정상상태 | **없음** | 무치료 SAA에서 Hb가 7.7 → **11.6 g/dL (24일)** → **0.8 g/dL (1년)**, ANC 0.3 → 0.0007 (하루), 골수 세포충실도 −118 %, 자가반응 T 세포는 치료 없이 0으로 사라졌습니다. |
| 과학적 주장 | **계산된 적 없음** | README의 CR 비율과 "EPAG CR 68-74 %"는 실행된 적 없는 코드에서 나왔습니다. hATG가 rATG보다 우월한 이유(Scheinberg 2011)를 표현할 구조가 없었습니다. |
| 참고문헌 | **31/41 틀림** | 31개 PMID가 무관한 논문을 가리켰고(예: Killick 가이드라인 → 기수 낙마 보험비용), 약 10개(예: "Fetterly 2019 CsA PopPK in AA", "van der Straaten 2021 EPAG PopPK", "Zingman 1990 ATG PK")는 PubMed에서 찾을 수 없었습니다. |
| 지도 | 의미 오류 | 15개 억제 관계(ATG 고갈, CsA의 칼시뉴린 억제, 아폽토시스, 컨디셔닝)가 일반 화살표였고, CsA t½ 27 h, ATG Cmax 6.4 mg/L, "EPAG 트로프 ≥70 μg/mL", ARC < 20, "재발률 50 %", CR → PR → NR → 재발 같은 사실·논리 오류가 있었습니다. |

## 2. v2에서 한 일

1. **모델 재구축 (36 ODE, 일 단위).** PK 12개(hATG 1구획, rATG 2구획, 경구 2구획 CsA, 엘트롬보팍, 다나졸, 필그라스팀), T 세포 2개, 골수 4개(숙주 HSPC, PNH HSPC, 공여자 HSPC, 컨디셔닝), 혈구 계통 12개(적혈구는 3단계 노화 사슬), 결과 6개(생존, 누적 수혈 단위, 클론 진화, 텔로미어, 이식 독성).
2. **T 세포 스위치.** 자가반응 Teff는 로지스틱 증식, Treg는 Teff가 많을수록 설정점이 낮아지는 상호억제 구조입니다. ATG와 CsA가 스위치를 "관해" 쪽으로 넘기고, CsA를 빨리 끊으면 일부 환자에서 Teff가 다시 자라 재발합니다(천천히 감량하면 재발이 줄어듦).
3. **HSPC.** `dH = rH·S·H·(1−Htot/HCAP) − kK·TEFF·H`. `kK`는 진단 시 HSPC 분율에서 풀어 무치료 상태가 정확한 고정점이 됩니다(5년 드리프트 3e-11). 엘트롬보팍은 IFN-γ가 막지 못하는 경로로 자기재생 S를 올립니다(Alvarado 2019).
4. **수혈과 생존.** Hb·혈소판 트리거에 대한 연속 수혈 제어기, ANC 기반 감염 위험과 혈소판 기반 출혈 위험. 반응 정의는 NIH(SAA 기준 탈출), RACE형(수혈 비의존 PR), CR(Hb ≥10 수혈 없이, ANC ≥1, PLT ≥100) 세 가지를 모두 출력합니다.
5. **가상 집단.** HSPC 분율, 재생 속도, 잔여 용량, T 세포 증식 속도, Treg, PNH 클론(68 % 양성), 텔로미어, CsA·엘트롬보팍 청소율, 엘트롬보팍 감수성을 개인별로 뽑습니다.
6. **수치 결함 두 가지를 찾아 고침.** (a) 반올림으로 생긴 1e-34 크기의 공여자 HSPC가 지수적으로 자라 무치료 환자가 "자연 이식"되던 문제, (b) Treg 설정점 곡선(Hill 2)이 일부 환자에서 진단 고정점을 불안정하게 만든 문제 → 빈 풀은 성장하지 않도록 하한을 두고, Hill 4로 바꿨습니다.
7. **구동부 `aa_sim.R`**(시나리오 14개, 평형화, 가상 집단, 시험 헬퍼), **검증 스위트 `aa_validation.R`**(54 체크).
8. **Shiny 재작성** (8탭, 설치된 패키지만 사용, `aa_sim.R` 공유).
9. **지도**: 억제 27개를 tee 화살표로, 사실 오류 수정, 결과 논리 재구성, ODE 상태 클러스터와 범례 추가, `newrank=true`, SVG/PNG(150 dpi) 재생성.
10. **참고문헌** 47편으로 재작성, 47/47 PMID 일치 (검증 스크립트가 표시한 2건은 제목이 "Aplastic Anemia.", "Telomere diseases."로 짧아 점수가 낮게 나온 것이며 PubMed 제목과 정확히 같습니다).

## 3. 검증 결과 (54 checks, 48 pass)

| 블록 | 결과 | 핵심 |
|------|------|------|
| A 코드·수치 | 4/4 | 36 상태, 14 시나리오 3년 완주, 최소값 −1.5e-10, 허용오차 1e-6↔1e-10 차이 6e-7 |
| B 정상상태·질량보존 | 4/4 | SAA·VSAA 두 환자에서 5년 드리프트 ≤3e-11, CsA·엘트롬보팍 CL×AUC = F×dose |
| C PK | 10/10 | hATG t½ 5.7 d, 최고 1,661 μg/mL; EC50 초과 기간 hATG 19 d vs rATG 36 d (Feng 2014: 2주 vs 1개월); CsA 트로프 161 ng/mL, 최고 513, t½ 12.5 h; 엘트롬보팍 tmax 5.8 h, t½ 30 h, 75 mg AUC 167 (라벨 168), 동아시아 75 mg = 비아시아 150 mg; 필그라스팀 t½ 3.5 h |
| D 진단 시 | 6/6 | 지표 환자 ANC 0.40, PLT 18, ARC 17, 세포충실도 5 %; VSAA 27 %; 적혈구 수혈 3.1 단위/월; Treg 0.5 |
| E 면역억제 | 11/14 | hATG 66 % vs rATG 44 % (68 vs 37); 3년 생존 79 vs 70 %; 재발 37 %, 12개월 감량 시 20 %; G-CSF 반응 0.0점·생존 +1.3점, 호중구감소 일수 −36 %; PNH+ 70 % vs PNH− 47 %; 텔로미어 Q1 반응 차이 없음, 클론 진화 32 vs 10 % (24.5 vs 8.4); 전체 15 % (Rosenfeld 11 %) |
| F 엘트롬보팍 | 8/10 | Townsley 코호트1 83 %/42 % (80/33); 과거 NIH 66 %/14 % (66/10); RACE 수혈 비의존 반응 36 vs 65 % (41 vs 68), 첫 반응까지 8.3 vs 4.4개월 (8.8 vs 3.0), 2년 누적 CR 39 vs 57 % (35 vs 62), 2년 생존 82 vs 87 % (86 vs 91), 클론 진화 증가 없음; 불응성 SAA 41 % (44/40) |
| G 이식·무치료·다나졸 | 5/6 | HSCT 호중구 생착 19일, 완전 키메리즘, 3년 생존 82 % (MSD 10년 80 %), IST와 생존곡선 교차; 다나졸 24개월 텔로미어 +0.40 kb (+0.386) |

**통과하지 못한 6개 (적합으로 지우지 않고 기록)**
- **E4** Rosenfeld 2003: 3개월 반응 60 % vs 모델 41 % (6·12개월은 66·82 % vs 61·58 %). 모델은 RACE의 느린 반응(첫 반응 중앙값 8.8개월)에 맞춰져 있어 NIH의 빠른 3개월 반응과 동시에 맞추지 못합니다. 12개월에는 모델이 늦은 반응자를 더 많이 만듭니다.
- **E5** Frickhofen 1991: CsA 없는 ATG 단독 반응 31 % vs 모델 17 %. 모델에서는 CsA 없이 ATG 뒤 Teff가 빠르게 회복합니다.
- **E8** Marsh 1999 비중증 AA: CsA 단독 46 % vs 모델 76 %, ATG+CsA 74 % vs 87 %. 비중증 환자는 수혈 독립 기준에 가까워 작은 회복으로도 반응으로 분류됩니다. 비중증 환자의 면역 저항성은 집단에 반영되지 않았습니다.
- **F2** Townsley 코호트 3: 94 %/58 % vs 85 %/45 %. 모델에서 엘트롬보팍 1일 시작과 14일 시작의 차이는 작습니다(코호트 3의 높은 결과는 일부 코호트 효과로 보입니다).
- **F5** RACE 3개월 CR 10 vs 22 % → 모델 2 vs 10 %. 상대 효과(약 5배)는 재현하지만 3개월 안에 Hb ≥10·PLT ≥100에 도달하는 빠른 회복자가 부족합니다.
- **G1** Camitta 1976: 무치료 SAA 9개월 생존 39 % vs 모델 81 %. 감염·출혈 위험을 현대 IST 코호트(E3, F8)에 맞췄기 때문이며, 1970년대 보존적 치료의 사망률은 재현하지 않습니다.

**주의할 점.** rATG 열세는 두 가지 **가설**(Treg 고갈, rATG 항체의 전구세포 억제)로 보정했습니다. 실제 기전은 밝혀지지 않았고 in vitro에서는 rATG가 오히려 Treg를 늘립니다(Feng 2008). Scheinberg 2011·Rosenfeld 2003은 CsA 10 mg/kg/일(초록 기재), Townsley 2017은 6 mg/kg/일로 시뮬레이션했고, RACE·Tichelli는 5 mg/kg/일입니다. PNH 음성 환자의 낮은 재생 속도, 엘트롬보팍 감수성 분포, 클론 진화 위험 함수는 모두 보정값입니다.

## 4. Shiny 앱

`testServer`에서 13개 출력이 모두 렌더링되었고(hATG+CsA+엘트롬보팍 조합과, VSAA·rATG·CsA 10 mg/kg·감량·G-CSF·다나졸·HSCT·동아시아를 모두 켠 조합), headless Chromium으로 8개 탭을 열어 Shiny 오류 0건을 확인했습니다(브라우저 오류는 favicon 404 한 건). 가상 시험 탭은 팔당 150명 기준 10-20초가 걸립니다.

## 5. 한계

골수 미세환경·간질 손상, 체세포 돌연변이(BCOR, DNMT3A, PIGA)의 클론 동역학, HLA 결손 클론, 철 과부하, 감염의 종류, 이식편대숙주병, 이식편 실패, 2차 IST와 구제 HSCT는 모델에 없습니다. 무반응자는 2차 치료를 받지 않으므로 장기 생존은 실제보다 낮게 나옵니다. 클론 진화는 위험 함수이지 MDS 생물학 모델이 아닙니다. 소아 집단(Groarke 2021: 엘트롬보팍 이득 없음)은 보정하지 않았습니다.
