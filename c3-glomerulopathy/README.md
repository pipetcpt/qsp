# C3 Glomerulopathy (C3 신병증, C3G: DDD & C3GN) — QSP Model

> Integrated Quantitative Systems Pharmacology model linking genetic (CFH/
> CFI/CFB/C3/MCP variants, CFHR5 duplication) and acquired (C3 Nephritic
> Factor [C3NeF], anti-Factor H autoantibody) drivers of uncontrolled
> alternative-pathway (AP) C3-convertase (C3bBb) amplification to glomerular
> C3b deposition (mesangial/subendothelial in C3 glomerulonephritis [C3GN],
> intramembranous ribbon-like dense deposits in Dense Deposit Disease [DDD]),
> mesangial proliferation, podocyte injury, proteinuria, TGF-β-driven
> interstitial fibrosis, nephron loss, eGFR decline, ESKD and kidney
> transplant recurrence — coupled to upstream alternative-pathway inhibitor
> (iptacopan [Factor B], pegcetacoplan [C3/C3b], danicopan [Factor D]) and
> terminal-pathway inhibitor (eculizumab, ravulizumab [C5]) PK/PD.

| Deliverable | File |
|---|---|
| 🗺️ Mechanistic map (DOT) | [`c3g_qsp_model.dot`](c3g_qsp_model.dot) |
| 🖼️ Map (SVG)             | [`c3g_qsp_model.svg`](c3g_qsp_model.svg) |
| 🖼️ Map (PNG, 150 dpi)    | [`c3g_qsp_model.png`](c3g_qsp_model.png) |
| ⚙️ mrgsolve ODE model     | [`c3g_mrgsolve_model.R`](c3g_mrgsolve_model.R) |
| 📊 Shiny dashboard        | [`c3g_shiny_app.R`](c3g_shiny_app.R) |
| 📚 References             | [`c3g_references.md`](c3g_references.md) |
| 🧪 Virtual trials         | [`c3g_trials.R`](c3g_trials.R) |
| 🎯 Fit / validation       | [`c3g_fit.R`](c3g_fit.R) · [`c3g_validation.R`](c3g_validation.R) · [`c3g_calibration.csv`](c3g_calibration.csv) |
| ✅ Validation report      | [`c3g_validation_report.md`](c3g_validation_report.md) |

---

## 1. 질환 개요 (Disease in one paragraph)

C3 신병증(C3 Glomerulopathy, C3G)은 보체 **대안경로(Alternative Pathway,
AP)**의 유전적 또는 후천적 조절 이상으로 인해 C3 전환효소(C3bBb)가
과도하게 안정화되어 사구체에 C3 분해산물이 우세하게 침착되는 희귀 신장
질환군으로, 조직학적으로 막내 리본형 고전자밀도 침착을 특징으로 하는
**치밀침착병(Dense Deposit Disease, DDD)**과 사구체계막/내피하 침착을
특징으로 하는 **C3 사구체신염(C3GN)**의 두 아형으로 나뉜다. 핵심 병인은
**Factor H(CFH)/Factor I(CFI)의 기능소실 변이**로 인한 조절 저하,
**Factor B(CFB)/C3의 기능획득 변이**로 인한 전환효소 안정화, 또는 가장
흔하게는 **C3 신염인자(C3 Nephritic Factor, C3NeF)** — C3bBb 전환효소에
결합해 Factor H 매개 분해를 차단하는 자가항체 — 에 의한 후천적 조절이상이다.
이렇게 안정화된 전환효소는 유체상과 사구체 표면에서 C3를 지속적으로
분해하여 C3b를 침착시키고, 하류로 C5 전환효소 형성 및 막공격복합체
(C5b-9)를 통한 말단경로 활성화로 이어져 메산지움 증식, 족세포 손상,
단백뇨를 유발한다. 병리적으로 축적된 사구체 손상은 TGF-β 매개 세뇨관간질
섬유화와 네프론 소실을 가속화하여 72개월 추적에서 약 40%가 진행성 CKD/말기신부전
(ESKD)에 도달하며(Bomback 2018), 신장이식 후 약 2/3에서 재발한다(Zand 2014). 특징적인 신장외 병변으로 안구의 **드루젠(drusen)** 및 **후천성
부분 지방이상증(acquired partial lipodystrophy)**이 동반될 수 있다. 표준
치료(RAAS 차단제, 면역억제제)는 효과가 제한적이었으나, 최근 대안경로
상류를 직접 차단하는 경구 **Factor B 억제제 iptacopan**과 피하주사
**C3/C3b 억제제 pegcetacoplan**이 3상 임상에서 단백뇨를 유의하게
감소시켰으며, 말단경로만 차단하는 **C5 억제제(eculizumab, ravulizumab)**는
상류 C3 침착이 지속되어 반응이 이질적이라는 점이 기전적으로 중요한
차별점이다.

## 검증 상태 (Validation status, 2026-12-13)

v1은 컴파일되지 않았고(`$CMT`/`$INIT` 중복), 패치하면 치료 여부와 관계없이 모든 환자가 1년 안에 ESKD에 도달했습니다. v2로 재구축했습니다 — 상세: [c3g_validation_report.md](c3g_validation_report.md).
v1 did not compile and, once patched, every patient reached ESKD within a year on any treatment. v2 is a rebuild validated by Claude Code (`claude-opus-5-5`): **42/54 checks** pass on unseen virtual patients (structural 7/8, PK 11/11, fitted 5/5, held-out 16/26, falsifiers 3/4); references 59/59 PMID-verified; Shiny 112/112 outputs, 0 Chromium errors. Main recorded misses: the early proteinuria response is too slow (iptacopan 12 weeks −5 % vs −45 %; VALIANT pegcetacoplan −31 % vs −67 %), eculizumab responders are not represented, and danicopan works as well as iptacopan in the model.

An independent second build ([second_build/](second_build/), 41/58 checks) was written in a parallel session without seeing this one. It reproduces both phase 3 trials (APPEAR −33 % vs +8 %; VALIANT −65 % vs +6 %) through drug-specific glomerular efficacies, but misses the phase 2 iptacopan 12-month response and MMF/steroid remission. See report §6.

## 2. 기계론적 지도 (17개 클러스터, 135개 노드)

1–16번 클러스터는 소인·자가항체·대안경로·조절인자·말단경로·조직병리·세포손상·섬유화·신장외 병변·이식·약물(iptacopan, pegcetacoplan, C5 억제제, danicopan)·바이오마커·임상 엔드포인트이며, v2에서 17번 "ODE 모델 상태변수" 클러스터(MMF+스테로이드, avacopan, RAAS 차단 포함)를 추가했습니다. 억제 관계는 모두 T자 화살표(`arrowhead=tee`)로 표시합니다.

## 3. mrgsolve 모델 v2 (27 ODE, 일 단위)

* **약동학 (16 + 효과구획 1)** — iptacopan(경구, t½ 21 h, 표적 매개 Hill 억제), pegcetacoplan(피하, Css ~700 mg/L, t½ 8.5 d), eculizumab·ravulizumab(2구획, C5 차단), danicopan(경구; Factor D는 신배설이라 eGFR 저하 시 억제 감소), avacopan(C5aR1, C5a 몫만 차단), MMF(MPA)와 prednisone(유전체 효과구획).
* **질환 (10)** — C3NeF/후천 구동력(자연 소실, 면역억제로 생성 감소) · 혈청 C3 · sC5b-9 · 사구체 C3 침착 · 사구체 염증 · 여과장벽 손상 · UPCR · 간질 섬유화 · 네프론 분율 · eGFR.
* **가상 집단·임상시험** (`c3g_trials.R`) — APPEAR-C3G, 이프타코판 2상, VALIANT, 페그세타코플란 2상, EAGLE, Le Quintrec 2018, ACCOLADE, 다니코판 2상, Rabasco 2015 / Caravaca-Fontán 2020 / Bomback 2018 코호트, 신장이식 재발.
* **보정 (C0–C4)** — iptacopan 투여 24시간 후 AP 억제 67 %, 무치료 5년 신생존 72 %, APPEAR 6개월 UPCR −30.2 %, iptacopan 12개월 C3 비율 3.53, MMF+스테로이드 관해 79 %.

### 시나리오 (`c3g_scenarios()`)
지지요법(RAASi) · MMF+프레드니손 · iptacopan · pegcetacoplan · eculizumab · ravulizumab · danicopan · avacopan · iptacopan 2년 후 중단 · MMF 후 1년째 iptacopan 추가 (10개).

## 4. Shiny 대시보드 (8탭)
환자 프로파일 · 약동학 · 보체 PD · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 가상 임상시험 · 보정 결과. 모델 파일을 직접 `source`하며 shiny, ggplot2, mrgsolve, dplyr만 필요합니다.

## 5. 실행 방법

```r
setwd("c3-glomerulopathy")
source("c3g_mrgsolve_model.R")                        # mod, dosing helpers, c3g_scenarios()
out <- run_c3g(c3g_scenarios()[["Iptacopan 200 mg bid"]], end = 3650)
source("c3g_trials.R"); trial_appear(600, nmax = 150)  # virtual APPEAR-C3G
shiny::runApp("c3g_shiny_app.R")
```
```bash
Rscript c3g_fit.R > c3g_fit_output.txt                 # ~16 min (4 cores)
Rscript c3g_validation.R > c3g_validation_output.txt   # ~11 min
Rscript c3g_shiny_test.R
dot -Tsvg c3g_qsp_model.dot -o c3g_qsp_model.svg && dot -Tpng -Gdpi=150 c3g_qsp_model.dot -o c3g_qsp_model.png
```

## 6. 참고문헌
[c3g_references.md](c3g_references.md) — 59편, 모두 PubMed E-utilities로 PMID·제목 대조 확인.
