# CIO 모델 검증 보고서 · Cisplatin-Induced Ototoxicity — Validation Report

| | |
|---|---|
| 대상 (model) | `cisplatin-induced-ototoxicity/` — 73-ODE QSP 모델 |
| 검증일 (date, UTC) | 2026-12-15 |
| 검증 주체 | Claude Code · `claude-opus-5-5` (Claude Opus 5.5), 정기 루틴 |
| 런타임 | Ubuntu 24.04 · R 4.3.3 · mrgsolve 2.0.1 · shiny 1.16.0 · Graphviz `dot` · Chromium (Playwright) |
| 판정 (verdict) | **FAIL → PASS** (v1.1 수리; 2개 코드 결함 수정, 1개 held-out miss 기록) |

---

## 0. 요약 (Executive summary)

이 모델은 **과학적으로는 라이브러리에서 가장 건실한 축에 속한다.** 방정식은 단위가
일관되고, 무처치 기저선은 진짜 정상상태이며, 158개 PubMed 인용이 **단 하나의 오류도
없이** 전부 맞고, 독립적인 Python 참조 구현이 이미 존재한다.

문제는 **R 산출물이 한 번도 실행된 적이 없었다**는 것이다. README 가 스스로 "R 코드는
정적으로 검사했다"고 밝힌 대로, 이 디렉토리의 `cio_mrgsolve_model.R` 은 빌드조차 되지
않는 상태로 커밋되어 있었다. 이번 검증에서 R 런타임을 세워 처음 실행했고, 두 개의
결함을 고쳤다. 고친 뒤에는 **mrgsolve 결과가 Python 참조 출력과 소수점 한 자리까지
일치**한다 — 즉 과학은 옳았고, 전사만 깨져 있었다.

---

## 1. 발견된 결함과 수정 (Defects found and fixed)

### D1 — 모델이 컴파일되지 않는다 (치명, 수정함)

```
error: redefinition of 'double {anonymous}::AGEF'
   49 |   double AGEF;
note: 'double {anonymous}::AGEF' previously declared here
   27 |   double AGEF;
make: *** [cio-mread-source.o] Error 1
Error: the model build step failed.
```

`AGEF` (연령에 따른 항산화 예비능 성숙 계수)가 `$MAIN` 과 `$ODE` 양쪽에서 `double` 로
선언되어 있었다. mrgsolve 는 두 블록의 지역 선언을 하나의 익명 네임스페이스로
끌어올리므로 이는 C++ 수준의 재정의다. **모델 파일을 `source()` 하는 것만으로도
실패했으므로, 시나리오 라이브러리도 Shiny 앱도 단 한 번도 돌아간 적이 없다.**

수정: `$ODE` 쪽을 재선언이 아닌 대입으로 변경 (`cio_mrgsolve_model.R:272` 부근,
수정 이유를 주석으로 남김). 값은 `$MAIN` 의 것과 동일하므로 모델 거동은 바뀌지 않는다.

### D2 — Shiny 탭 9 (`t_amp`) 가 항상 오류 (수정함)

```
[param-update] all parameters must have names.
```

`output$t_amp` 의 내부 헬퍼가 `param(mod_r(), list())` 를 호출하는데, mrgsolve 는
이름 없는 빈 리스트를 거부한다. 신장-이독성 증폭 루프 비교표(탭 9 "신장·종양")가
브라우저에서 항상 빨간 오류 박스로 떴다. 같은 파일의 `cio_table()` 에는 이미
`if (length(s$param))` 가드가 있었으나 Shiny 쪽에는 없었다.

수정: 빈 리스트일 때 모델을 그대로 사용 (`cio_shiny_app.R:607`).

### D3 — README 지연 스윕 표의 전사 오류 (수정함)

README §2.1 의 "관류 불량 종양, 지연 4 h, log-kill 손실" 칸이 **14.5 %** 로 적혀
있었으나, Python 참조 출력(`cio_reference_output.txt:121`)과 mrgsolve 재계산이
모두 **4.6 %** 다. 본문의 "4시간으로 당기면 14.5%로 급증한다"는 서술도 같은 오류를
물려받았다 — 실제로 급증이 시작되는 지점은 **2시간 (17.9 %)** 이다. 표·본문·
`cio_references.md` 의 해당 항목을 모두 정정했다.

같은 표의 "이독성 보호" 열은 8 kHz 가 아니라 **PTA 기준** 값이다(옆 열이 8 kHz dB
이므로 오해를 부른다). 열 머리글에 `(PTA 기준)` 을 명시했다.

---

## 2. 항목별 검증 결과

### 2.1 코드 (Code)

| 항목 | 결과 |
|---|---|
| mrgsolve 빌드 | D1 수정 후 **성공** (73 ODE, 25 global + 8 밴드 × 6 상태) |
| `$CMT` ↔ `dxdt_` 대응 | 73/73 |
| 시나리오 라이브러리 20종 실행 | **21/21 완주** (S08b 포함), 전체 0.66 초 |
| Python 참조값 재현 | 전 시나리오에서 소수점 한 자리까지 일치 (아래 2.3) |
| 상태 음수 | 없음 (2년 추적 포함, 임계 −1e−6) |
| `OHC`/`IHC`/`SGN`/`SVF` ∈ [0,1] | 유지 |
| 허용오차 민감도 | `rtol` 1e−6 → 1e−10 에서 PTA 불변 |

### 2.2 미분방정식·단위 (ODEs and units)

| 검정 | 값 | 기준 | 판정 |
|---|---|---|---|
| 자유 혈장 백금 말단 반감기 | 22.2 분 | 20–30 분 | PASS |
| 자유 혈장 백금 Cmax (100 mg/m², 1 h) | 13.04 µM | 보고 범위 10–20 µM | PASS |
| 외림프 백금 Tmax | 6.91 h | 6–8 h | PASS |
| 외림프 백금 말단 반감기 | 5.02 h | README 4.9 h | PASS |
| 무처치 5년 PTA 표류 | +0.04 dB | 정상상태 | PASS |
| 무처치 5년 GFR 표류 | 100.0 mL/min | 100 | PASS |
| 용량 0 → 변화 0 | 0.005 dB | ≈ 0 | PASS |
| 누적용량 단조성 | 100→800 mg/m² 단조 증가 | 단조 | PASS |
| 청력도 기저부 단조성 | 0.25→12.5 kHz 단조 증가 | 단조 | PASS |

무처치 기저선의 +0.04 dB / 5년 표류는 상시 산화 플럭스 `RBASE` 에서 나오는 것으로,
의도된 느린 노화 항이다(초기 `GSH` 가 정상상태보다 0.6 % 높게 설정되어 있는 것도
같은 이유). 수치적으로 무시할 수준이며 결함으로 보지 않는다.

### 2.3 보정 (Calibration vs clinical data)

| 대조 | 모델 | 문헌 | 판정 |
|---|---|---|---|
| STS 6 h 이독성 보호, 소아 (SIOPEL-6, 63 %→33 %, RRR ≈ 48 %) | 52.7 % (8 kHz) / 55.6 % (PTA) | ≈ 48 % | PASS |
| STS 6 h 이독성 보호, 성인 (ACCL0431, 56.4 %→28.6 %) | 46.4 % | ≈ 49 % | PASS |
| 600 mg/m² 후 GFR 감소 | −20.1 % | 10–30 % | PASS |
| ≥20 dB (8 kHz) 도달 누적용량 | 500 mg/m² | 300–500 | PASS |
| 연령 기울기 (생후 6개월 : 성인) | 2.0 배 (41.7 vs 20.9 dB) | 소아가 더 취약 | PASS |
| 표준용량 카보플라틴 560 mg/m² × 6 | 1.2 dB, Brock 0 | 거의 비이독성 | PASS |
| STS 동시투여 시 종양 log-kill 손실 | 64 % | 동시투여 금기의 근거 | PASS |
| STS 6 h 지연 시 종양 log-kill 손실 (관류 양호) | 0.0 % | SIOPEL-6 에서 EFS 손실 없음 | PASS |
| **고용량 카보플라틴 1,500 mg/m² × 3** | **3.1 dB, Brock 0** | **난청 흔함 (PMID 11114707)** | **FAIL (held-out miss)** |

### 2.4 구조 검정 (Falsifiers)

| 검정 | 결과 | 해석 |
|---|---|---|
| `TRET_D` 30 d → 7,300 d (243배) | 8 kHz 변화 **0.000 dB** | 잔류 백금은 표지자일 뿐 손상 동인이 아니라는 §1(1) 주장이 성립 |
| `BGSH = 0` (예비능 기울기 제거) | 청력도 기울기의 **94.5 %** 소실 | 음조지형의 주 동인은 예비능 |
| `BUPT = 0` (유입 기울기 제거) | **49.0 %** 소실 | 부 동인 |
| STS 지연 0→24 h | 보호가 **단조 감소** | 시간창이 구조에서 나옴 |
| `KLOSS = KPERM = 0` (신장 루프 차단) | 45.3 → 43.6 dB | 신독성이 이독성의 증폭기라는 주장이 크기까지 재현 |

### 2.5 참고문헌 (References)

`python3 scripts/validate_refs.py` — **158/158 PMID 가 인용 제목과 일치 (score 1.0)**.
스크립트가 추가로 표시한 4건은 "모델이 문헌과 어긋나는 지점" 절의 번호 매긴 서술
항목으로, 인용이 아니므로 위양성이다. **오류·날조 인용 0건** — 라이브러리에서
이례적으로 깨끗하다. 이번 검증에서 고용량 카보플라틴 miss 를 같은 절의 5번 항목으로
추가했다(기존 인용 147·108번을 근거로 사용, 새 인용 추가 없음).

### 2.6 Shiny 앱

| 항목 | 결과 |
|---|---|
| `shiny::testServer` | 8개 입력 조합 × 28개 출력 = **224/224 렌더 성공** (D2 수정 후) |
| headless Chromium 실행 | 10개 탭 전부 표시, `shiny-output-error` 0건, JS 콘솔 오류 0건 |
| 입력 조합 | 기본 / STS(지연 0) / 고실내 / NAC / 카보플라틴 / 고위험(1세·GFR 30·소음·아미노글리코사이드·푸로세미드·주간요법·24개월 추적) / 구조 스위치 전부 ON |
| 남은 경고 | PK 로그축 플롯에서 0 값이 잘리는 `scale_y_log10` 경고 — 표시상 무해 |

### 2.7 기계론적 지도 (Map)

| 항목 | 값 | 기준 |
|---|---|---|
| 노드 | 140 | ≥ 100 |
| 클러스터 | 15 | ≥ 8 |
| 엣지 | 174 | — |
| 억제 표기 (`tee`) | 21 | — |
| `dot` 렌더 | 오류 없음 |
| 커밋된 SVG | DOT 재렌더와 일치 (최신) |
| 커밋된 PNG | 16887 × 5566, 150 dpi 재렌더와 동일 치수 (최신) |

지도 재작성은 **불필요** — 모델과 일치하고 산출물이 최신이다.

---

## 3. 남은 miss 와 권고

1. **고용량 카보플라틴 (held-out miss).** 카보플라틴을 `KINBL × 0.060` 이라는 고정
   선형 계수로 다루므로 어떤 용량에서도 이독성이 나올 수 없다. 표준용량은 맞지만
   골수파괴 용량은 틀린다. 유입의 포화/역치 구조가 빠져 있을 가능성이 높다.
   **이번 검증에서는 조정하지 않고 miss 로 기록했다** — 파라미터를 맞추면 표준용량
   예측이 깨지므로, 구조를 바꾸는 별도 작업이 맞다.
2. **주간 저용량 요법의 GFR 60.7 mL/min** 예측은 기존 README 가 이미 한계로
   명시했으며, 이번 검증에서도 재현되었다(임상적으로는 주간 저용량이 덜 신독성이다).
   `KREPT` 의 회복 반감기가 7일 간격보다 길다는 구조적 결과다.
3. **개체간 변이 부재.** 결정론적 대표 환자 모델이므로 "33 % 대 63 %" 같은 발생률은
   직접 낼 수 없다. 상대 보호율로 대조한 이유다. 가상 집단 추가가 다음 개선점.

---

## 4. 재현 방법

```bash
# 런타임
apt-get install -y r-base-core graphviz
Rscript -e 'install.packages(c("mrgsolve","shiny","dplyr","ggplot2","tidyr","DT"),
            repos="https://p3m.dev/cran/__linux__/noble/latest")'

# 모델 + 시나리오
cd cisplatin-induced-ototoxicity
Rscript -e 'source("cio_mrgsolve_model.R"); print(cio_table(mod))'

# 참고문헌
python3 scripts/validate_refs.py cisplatin-induced-ototoxicity/cio_references.md

# 대시보드
Rscript -e 'shiny::runApp("cio_shiny_app.R", port=7788, launch.browser=FALSE)'
```

---

*이 보고서는 연구·교육용 모델에 대한 기술 검증 기록이며, 임상 의사결정에 사용할 수
없습니다.*
