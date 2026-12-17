# DLB QSP 모델 검증 보고서 · Validation Report

**모델**: `dementia-with-lewy-bodies/` (Dementia with Lewy Bodies, DLB)
**검증일 (UTC)**: 2026-12-17 · 알파벳 순서 123/416
**검증자**: Claude Code (Claude Opus 5.5, `claude-opus-5-5`)
**환경**: R 4.5.2 · mrgsolve 2.0.1 · shiny 1.16.1 · Graphviz `dot` · headless Chromium (Playwright)
**판정**: **PASS (v1.1)** — 재구축 없음. 코드 결함 3건, 문헌 결함 4건, 문서 오류 4건을 수정했고,
문헌과 어긋나는 지점 6건을 `dlb_checks.R`에 영구 기록했습니다.

---

## 0. 요약 (Executive summary)

이 모델은 이 저장소에서 지금까지 재검증한 모델 가운데 **처음으로, 저자가 실제로
돌려 보고 그 결과를 README에 적은 모델**입니다. README의 자연경과 보정표와 PK/PD
보정표에 적힌 숫자 **전부**가 재현되었습니다 — MMSE 23.86, MDS-UPDRS III 19.32,
MIBG 1.663, DaTSCAN 0.363, EEG 8.13 → 5.62 Hz, 중간생존 4.59년, 리바스티그민
Cmax 19.41 ng/mL, 도네페질 Css 41.0–49.7 ng/mL, 피마반세린 5-HT2A 점유율 0.896,
리스페리돈 D2 점유율 0.662, 항체 CSF:혈장 0.296%, 앰브록솔 GCase +34.3%. 소수점
둘째 자리까지 일치합니다. 모델 헤더가 "초안이 문헌과 어긋날 때는 목표가 아니라
모델을 고쳤다", "GBA1 고리는 양안정이라고 쓰려 했으나 이득을 재어 보니 1에 못
미쳐 주장을 약화시켰다"고 적은 것도 사실로 확인되었습니다(검사 G5).

그러나 **네 개의 구조적 약속 가운데 하나는 측정해 보면 성립하지 않습니다.**
그리고 **Shiny 앱의 대표 그림 두 개가 조용히 망가져 있었습니다.**

| 영역 | 이전 | 이후 |
|------|------|------|
| mrgsolve 컴파일·실행 | 66-ODE, 23개 시나리오 전부 실행됨 | 변경 없음 (추가 수정만) |
| 검사 스위트 | 없음 | **101개 중 95개 통과** (`dlb_checks.R`) |
| 문헌 | 154개 전부 **제목 검색 URL** — 검증 불가 | **152개 고정 PMID 검증 완료**, 날조 4건 교정 |
| Shiny | 11탭 전부 렌더되나 핵심 그림 2개가 무효 | 결함 2건 수정, 11탭 재검증 |
| 지도 | 21클러스터 193노드, 변수명 미표기 | 5개 핵심 노드에 모델 변수명 추가, 재렌더 |

---

## 1. 치명적 결함 (수정됨)

### 1.1 Shiny 앱: 치료군과 대조군이 서로 다른 환자였다

`dlb_mrgsolve_model.R`의 `run_scn()`은 `zero_re(mod)`로 개인간 변이를 끄고
돌립니다. **Shiny 앱은 그렇게 하지 않았습니다.**

```r
m   <- param(mod, build_param())                       # ← OMEGA 살아 있음
...
ref <- mrgsim_df(param(mod, build_param()), ...)       # ← 또 한 번 새로 뽑음
```

`$OMEGA`가 0이 아니므로 `mrgsim()`은 호출할 때마다 **새 환자를 추출**합니다.
직접 재어 보면 무투약 DLB의 진단 시 MMSE가 추출마다 **22.78 / 23.87 / 22.85 /
24.71** 로 흔들립니다 — 폭 약 2점. 그런데 이 앱이 보여 주려는 ChEI 효과가
12주에 **+2.27점**입니다. 즉 **신호와 잡음이 같은 크기**였고, "치료 vs 무치료"
비교 곡선은 두 명의 서로 다른 사람을 겹쳐 그린 것이었습니다.

수정: 앱 안의 모든 시뮬레이션을 `zero_re(mod)` 위에서 돌리는 `tv_mod()`를 거치게
했고, 대조군은 치료군과 **같은 모델 객체**에서 뽑습니다. 검사 `I3`가 이를 고정합니다.

### 1.2 Shiny 앱: 세 표현형 그림이 같은 표현형을 세 번 그리고 있었다

탭 6의 대표 그림(`p_nsens`)은 "동일한 리스페리돈 노출, 세 개의 수용체 지형, 세
개의 결과"를 보여 주는, 이 모델 전체의 논증이 걸려 있는 그림입니다. 코드는

```r
m <- param(mod, c(build_param(), list(PHENO = ph)))
```

인데 `build_param()`이 이미 `PHENO`를 담고 있으므로 리스트에 `PHENO`가 **두 번**
들어가고, **mrgsolve는 경고 없이 첫 번째 값을 택합니다.** 직접 확인:

```
requested PHENO= 0  model PHENO= 0
requested PHENO= 1  model PHENO= 0     ← 무시됨
requested PHENO= 2  model PHENO= 0     ← 무시됨
```

결과적으로 세 곡선(AD·DLB·PD치매)이 **완전히 포개져** 그려졌습니다. 수정 전
스크린샷에서는 "후시냅스 예비능 (다르다)" 패널에 곡선이 하나뿐이고, 수정 후에는
AD 0.78 / DLB 0.27 / PD치매 0.17로 세 개가 갈라집니다. 검사 `I4`가 이를 고정합니다.

### 1.3 느린 수용체·리소좀 상태 4개가 평형에서 출발하지 않았다

`$MAIN`은 빠른 상태(`ACHS_0`, `M1R_0`, `ATTM_0`, `FLUC_0`, `COG_0` …)를 꼼꼼히
사전 평형화하면서, 느린 상태 넷은 `$INIT`의 값 **1.0** 그대로 두고 있었습니다.

| 상태 | 시정수 | 실제 평형값 (DLB / PDD / AD) | 출발값 |
|------|--------|------------------------------|--------|
| `HT2A` | 1/0.011 = 91일 | 1.162 / 1.072 / 1.066 | 1.000 |
| `D2R` | 1/0.012 = 83일 | 1.177 / 1.331 / 1.056 | 1.000 |
| `GCASE` | 1/0.30 = 3.3일 | 0.862 / 0.906 / 0.997 | 1.000 |
| `GLCCER` | — | 0.90 / 0.85 / 0.80 | 1.000 |

귀결이 두 가지였습니다. (a) 세 표현형의 **수용체 지형이 t = 0에서 정확히
동일**했고 — 모델의 중심 주장이 몇 달에 걸쳐 "켜지는" 모양이었습니다. (b) 더
나쁘게, **GBA1 N370S 보인자가 완전히 정상인 GCase(1.00)로 시작**해 1년에 걸쳐
0.278로 내려갔습니다. 시나리오 19(0일 투여)와 20(1095일 투여)의 비교가 바로 그
구간을 가로지릅니다. 수정 후 보인자는 GCase 0.474에서 출발합니다.

네 상태를 각자의 ODE가 정의하는 평형에서 열도록 `$MAIN`에 추가했습니다. 보정
기준점에 대한 대가는 작습니다: 진단 시 MDS-UPDRS III가 19.3 → 16.6 (문헌 범위
15–25 안), PD치매 26.4 → 20.4, D2 예비능 0.225 → 0.265. MMSE·생존·바이오마커·
PK·치료효과는 전부 그대로입니다.

---

## 2. 문헌 (References)

### 2.1 "검색 URL" 규약은 날조를 숨긴다

원본 `dlb_references.md`는 154개 항목 전부를 **고정 PMID가 아니라 제목 검색
URL**로 걸어 두고, 그 이유를 명시했습니다 — *"자동 생성 세션에서 잘못된 PMID가
섞여 들어가면 오히려 추적이 어렵다"*, *"a single mistyped accession number is
worse than a query that always resolves"*.

이 추론은 거꾸로입니다. **검색 URL은 존재하지 않는 논문에 대해서도 언제나
200을 돌려줍니다.** 사람이 클릭하면 그럴듯한 결과 목록이 나오므로 날조된 인용이
오히려 영구히 숨습니다. 실제로 154개 제목을 전부 PubMed E-utilities로 조회한
결과 네 건이 **존재하지 않는 논문**이었습니다.

| # | 원문 인용 | 실제 | PMID |
|---|-----------|------|------|
| 52 | Mesulam & Geula. *Butyrylcholinesterase-rich neurons of the human cerebral cortex.* Ann Neurol **1988** | 1988년 Ann Neurol 논문은 **아세틸**콜린에스터라제에 관한 것. BuChE 논문은 1994년의 *Butyrylcholinesterase reactivity differentiates the amyloid plaques of aging from those of dementia* | 7979218 |
| 64 | Ballard, Piggott, Johnson et al. *5-HT2A receptor binding in the ventral visual pathway and visual hallucinations in DLB* | 그런 제목의 논문 없음. 해당 근거는 Cheng et al. *Cortical serotonin-S2 receptor binding in Lewy body dementia, Alzheimer's and Parkinson's diseases* J Neurol Sci 1991 | 1779239 |
| 86 | Murakami et al. *Retinal thinning and visual hallucination in dementia with Lewy bodies* | 그런 제목의 논문 없음. *Clinical and cognitive correlates of selective regional retinal thinning in dementia with Lewy bodies* Mov Disord 2019 | 31769090 |
| 115 | Matsunaga, Kishi, Iwata. *Combination therapy with cholinesterase inhibitors and memantine for **Lewy body disorders*** | 실제 논문은 ***Alzheimer's disease*** 대상. 질환명이 바뀌어 있었음 | 25548104 |

이 밖에 #138(저자·제목 모두 미확인)은 실제 메타분석(32603415)으로, #154는 제목
오기(`cell fate decisions` → `cell fate specification`)를 교정했습니다.

### 2.2 수정 결과

- **152개 항목이 검증된 고정 PMID**로 교체되었습니다.
- #153(PF-04995274 systems-pharmacology 논문)은 PubMed에 색인되어 있지 않아
  그 사실과 DOI를 명기했습니다. #149(mrgsolve)는 CRAN 링크로 바꿨습니다.
- 나머지 "검증 실패" 7건은 전부 **인용이 아니라 선언된 가정 항목**
  (`FLUCTGT`의 함수 형태, `KSUPP`, `MOTNDA`, `KL*`, 앰브록솔 "기한")이며,
  PMID가 없는 것이 옳습니다.
- `python3 scripts/validate_refs.py dementia-with-lewy-bodies/dlb_references.md`
  → **152/159 verified**(나머지 7 = 위 가정 항목).

---

## 3. 문헌과 어긋나는 지점 — 기록된 미달 6건

`dlb_checks.R`의 101개 검사 중 6개가 의도적으로 FAIL로 남아 있습니다.

### 3.1 `F10` / `E13` — 구조적 약속 (1)의 절반은 성립하지 않는다

모델 헤더는 하나의 항 `UPCAP = exp(−KSUPP·OLIG_limbic)`이 **레보도파 반응
둔화와 신경이완제 민감성을 동시에** 만들어 낸다고 주장합니다. `KSUPP`를 0으로
놓고 다시 돌려 직접 재었습니다.

| | `KSUPP` = 3.20 | `KSUPP` = 0 | 주장과 부합? |
|---|---|---|---|
| 신경이완제 민감성 지수 | **0.502** | 0.281 | ✅ 그렇다 |
| 레보도파 ΔMDS-UPDRS III | **−5.04점** | −2.47점 | ❌ **부호가 반대** |

변연계 억제를 **없애면 레보도파가 더 잘 듣는 게 아니라 덜 듭니다.** 이유는
구조적입니다: `UPCAP`은 `DADRIVE`를 곱하고 `DADRIVE`는 포화하는 Hill을 거쳐
운동점수가 되므로, `UPCAP`이 온전한 환자는 이미 시그모이드의 평평한 쪽에 앉아
있어 같은 도파민 증분이 사 주는 점수가 적습니다. 이 모델에서 레보도파를 실제로
둔화시키는 것은 `MOTNDA·(FIBN + 0.5·FIBL)` — 어떤 도파민 약도 건드릴 수 없는
**비도파민성 축성 부담**입니다. 저자가 `MOTTGT` 주석에 써 둔 설명이 맞고,
헤더의 머리말이 틀렸습니다.

귀결로 `E13`도 실패합니다: 레보도파에 대한 DLB와 PD치매의 분리가 **3.4
퍼센트포인트**(−18.5% vs −21.9%)에 불과합니다. 방향은 맞지만, "레보도파가 DLB
에서 눈에 띄게 덜 듣는다"를 모델이 보여 준다고 말할 수는 없습니다.
(Molloy 2005/2006의 DLB 13.8% / PD 20.5%와 비교하면 절대값 자체는 무난합니다.)

모델 헤더와 `$ODE` 주석을 **측정한 대로** 고쳐 썼습니다. 두 검사가 이 결론이
다시 흐려지지 않도록 고정합니다.

### 3.2 `B5` / `B6` — 중기 운동 진행이 너무 빠르다

README는 "MDS-UPDRS III 연간 상승 +7.92, 문헌 +5~+9"로 보고합니다. 이것은
0년과 5년을 잇는 **현(chord)**이고, 그 사이의 실제 속도는 다음과 같습니다.

```
연차:  0     1     2     3     4     5     6     7     8
MOT : 16.6  25.4  37.5  47.7  53.6  56.2  57.4  57.9  58.1
증분:      +8.8 +12.1 +10.2  +5.9  +2.6  +1.2  +0.5  +0.2
```

1→2년 구간이 **+12.1**로 문헌 상한(+9)을 넘고, 8년 고원이 **58.1**로 진행된
DLB의 횡단면 값(30–50)을 넘습니다. 현 하나가 이 둘을 모두 가립니다.

`MOTNDA`를 16 → 13 → 10 → 8로 쓸어 보았으나 고원만 58 → 49로 내려가고 최악
단년 상승은 12.1 → 10.5에 머물렀으며, 대신 진단 시 점수가 13.8로 내려가고 DLB/
PD치매의 레보도파 분리가 0.9점으로 무너졌습니다. 즉 **원인은 비도파민성 항이
아니라 도파민성 Hill 항**(`K50M` = 0.155, `HMOT` = 2.2)입니다. `DADRIVE`가
0.225 → 0.07로 떨어지면서 Hill이 거의 계단이 됩니다. 이를 고치려면 SNc 소실
속도와 Hill을 함께 다시 맞춰야 하고, 그러면 DaTSCAN·생존 기준점이 흔들립니다.
**검증 패스의 범위를 넘으므로 재보정하지 않고 미달로 기록합니다.**

### 3.3 `B15` — 인지 변동에 바닥이 있다

`FLUCTGT = SIGN0·(FLBASE + BISTAB·NOISEG)`이고 `CAF = 4·FLUC`이므로 CAF의
하한은 `4 × 2.00 × 0.375 = 3.00`입니다. 말기 DLB도, 루이체 병리가 거의 없는
AD 표현형도 정확히 CAF 3.00을 보고합니다. **이 모델은 "인지 변동 없음"을 표현할
수 없습니다.** Mayo/CAF 척도에서 AD는 보통 0–2점입니다. 구조적 한계로 기록합니다.

### 3.4 `B16` — 환시가 늦게 나온다

환시 부담이 NPI 4를 넘는 시점이 **진단 후 26개월**입니다. 임상에서 환시는 보통
진단 시점에 이미 있습니다. README가 이미 §5에서 이 약점을 인정하고 있으며,
검증 패스에서도 재현되어 검사로 고정했습니다.

---

## 4. 통과한 것 — 특히 설득력 있는 것들

`dlb_checks.R` 101개 중 95개 통과. 42개는 **파라미터 설정에 쓰이지 않은
held-out** 검사입니다.

- **`F1`–`F8` 신경이완제 민감성.** 세 표현형의 D2 점유율이 소수점 이하까지
  동일(0.580)한 채로, 민감성 지수가 DLB 0.463 / PD치매 0.504 / AD 0.006으로
  갈립니다. 어디에도 "DLB는 신경이완제에 민감하다"고 쓰여 있지 않습니다.
  리스페리돈 노출군의 5년 생존이 무투약 대비 0.81배인 것도 문헌의 2–3배
  사망위험과 정합적입니다.
- **`C1`–`C3` 세 지표 바이오마커.** MIBG(1.66 vs 2.54), DaTSCAN(0.36 vs 0.78),
  EEG(8.13 vs 9.10 Hz)가 진단적으로 옳은 방향으로 갈라집니다. 전부 계산값입니다.
- **`E4`/`E5` ChEI 비율.** 변동 지표의 비례 개선이 MMSE의 **3.49배**(도네페질) /
  **3.41배**(리바스티그민). 모든 DLB ChEI 시험이 보고하는 비대칭을 모델이
  만들어 냅니다.
- **`E7` 항콜린제.** 같은 약·같은 용량에서 ChEI 효과가 +2.27 → +0.27로
  무너집니다(남은 비율 0.118). 임상에서 가장 흔한 의원성 오류의 정량화입니다.
- **`D7` 패치 vs 캡슐.** 같은 AChE 억제율에서 위장관 부작용 지표가 0.40배.
  IDEAL 연구 결과가 코딩되지 않은 채 Cmax/적분노출 분리에서 나옵니다.
- **`G5` GBA1 고리는 양안정이 아니다.** 앰브록솔을 2년 투여 후 중단하면 GCase가
  무치료군 값으로 정확히 되돌아옵니다(차이 0.000). 모델 카드가 스스로 "기한이
  아니라 지렛대 길이"라고 약화시킨 주장이 사실임을 확인합니다.
- **`A7`–`A9` 수치 안정성.** 100배 더 엄격한 허용오차에서 MMSE 최대 차이
  0.068점(995일, MMSE 14.1 — 상대 0.5%), MDS-UPDRS III 0.02점, 민감성 지수
  0.0000. 이 모델의 결론은 적분기 설정에 의존하지 않습니다.

---

## 5. Shiny 앱

- `shiny::testServer`에서 **22개 출력 전부** 오류 없이 평가됨.
- headless Chromium에서 앱을 띄워 **11개 탭 전부** 스크린샷: 빈 플롯 0개,
  콘솔 오류 0개, 표 행 정상, 탭 9의 "전체 시나리오 실행"(23개 시나리오) 동작 확인.
- 1.1·1.2의 두 결함을 고친 뒤 재촬영하여 탭 6의 세 표현형 곡선이 실제로
  갈라지는 것을 눈으로 확인했습니다.

> **실행 환경 주의.** 앱의 한글 레이블은 R이 소스를 **파싱하는 시점**의 로케일에
> 따라 깨집니다. `LC_CTYPE`가 `POSIX`/`C`이면 `selectInput`의 한글 선택지가
> `<U+C5C6><U+C74C> (none)`처럼 표시됩니다. 앱 결함이 아니라 로케일 문제이며,
> `LANG=C.UTF-8 Rscript -e 'shiny::runApp("dlb_shiny_app.R")'`로 실행하면
> 정상입니다. (파싱 후에 `Sys.setlocale`을 불러도 이미 늦으므로 앱 안에서
> 고칠 수 없습니다.)

---

## 6. 기계론적 지도

21개 클러스터 · 193개 노드 · 287개 엣지. `dot`로 오류 없이 렌더링됩니다.
방향과 억제(`arrowhead=tee`) 의미는 ODE와 일치했습니다.

다만 그림이 **모델 변수 이름을 하나도 적지 않아** 독자가 노드와 방정식을 대응
시킬 수 없었습니다. 다섯 개 핵심 노드에 변수명과 식을 적어 넣고 재렌더했습니다
(`D_D2` → `[D2R]` + `UPCAP = exp(−KSUPP·OLIG_limbic)`, `D_TRANS` → `[DADRIVE]`
+ `RESERVE`, `E_ATT` → `[ATTM]`, `E_FLUC` → `[FLUC → CAF]` + `FLUCTGT`,
`V_PAD` → `[VHDRIVE]` + 삼중곱). 검사 `J_*`가 대응을 고정합니다.

SVG와 150 dpi PNG를 다시 생성했습니다.

---

## 7. 재현 (Reproduce)

```bash
cd dementia-with-lewy-bodies
Rscript dlb_checks.R                     # 101개 검사, 결과는 dlb_check_results.csv
python3 ../scripts/validate_refs.py dlb_references.md
LANG=C.UTF-8 Rscript -e 'shiny::runApp("dlb_shiny_app.R")'
dot -Tsvg dlb_qsp_model.dot -o dlb_qsp_model.svg
dot -Tpng -Gdpi=150 dlb_qsp_model.dot -o dlb_qsp_model.png
```

---

## 8. 변경 파일

| 파일 | 변경 |
|------|------|
| `dlb_mrgsolve_model.R` | 느린 상태 4개 사전 평형화; 구조적 약속 (1)의 레보도파 주장 교정; 시나리오 번호 오기(8/9/16 → 12/13/14), `$PROB` 구획 수(64 → 66), 양 분기가 동일한 삼항연산자, 미사용 변수 정리 |
| `dlb_shiny_app.R` | 모든 시뮬레이션을 `zero_re` 위에서; 대조군을 치료군과 같은 객체에서; 중복 `PHENO` 버그 수정 |
| `dlb_references.md` | 154개 제목 검색 URL → 152개 검증 PMID; 날조 4건 교정; 링크 규약 설명 재작성 |
| `dlb_qsp_model.dot` / `.svg` / `.png` | 5개 핵심 노드에 모델 변수명·식 추가, 재렌더 |
| `dlb_checks.R` *(신규)* | 101개 검사 (FIT 30 · HELD OUT 42 · STRUCT 29) |
| `dlb_check_results.csv` *(신규)* | 검사 결과 |
| `README.md` | 사전 평형화로 바뀐 숫자 재측정 반영; 운동 진행 미달 2건 표에 명시 |
| `dlb_validation_report.md` *(신규)* | 이 문서 |

---

**교육·연구용.** 이 모델의 어떤 예측도 전향적으로 검증되지 않았으며, 임상
의사결정·처방·규제 제출에 사용해서는 안 됩니다.
