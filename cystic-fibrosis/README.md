# 낭성 섬유증 (Cystic Fibrosis, CF) — QSP Model

> **v2 (2026-12-17 검증 재작성).** v1은 컴파일되지 않았고, 수리한 뒤에도
> 질환이 없었습니다(무치료 ppFEV1 연간 −50점, ETI 효과 +54.6점). 전체 경위는
> [cf_validation_report.md](cf_validation_report.md) 참조.
>
> **v2 (2026-12-17 validation rebuild).** v1 never compiled, and once patched it
> had no cystic fibrosis in it. See the
> [validation report](cf_validation_report.md).

## 개요

낭성 섬유증은 **CFTR** 유전자 돌연변이로 생기는 상염색체 열성 다장기 질환입니다.
CFTR 음이온 통로의 기능 상실 → 기도 표면 액체(ASL) 탈수 → 점액 농축 → 점액섬모
청소 장애 → 만성 녹농균 감염 → 호중구성 염증 → 기관지 확장증 및 폐기능 소실로
이어집니다. CFTR 모듈레이터(특히 ELX/TEZ/IVA, Trikafta)가 이 연쇄의 맨 앞을
직접 교정하면서 치료 패러다임이 바뀌었습니다.

---

## 모델 구조 (v2)

### 인과 축

```
CFTR 처리효율(φ) × 개방확률(Po)  →  생체 내 CFTR 활성 f (야생형 대비 %)
   → 기도 표면 액체 높이 → 점액 고형분 → 점액섬모 청소율
   → 녹농균 (부유균 + 자가증식 바이오필름)
   → IL-8 → 호중구 → 유리 엘라스타제
   → 가역적 폐쇄 + 비가역적 구조 손상
   → ppFEV1 · 악화 위험 · BMI · CFQ-R
```

### 26개 ODE 구획

| 블록 | 구획 |
|------|------|
| 약물 PK (11) | Ivacaftor 3구획, Elexacaftor·Tezacaftor·Lumacaftor 각 2구획, CYP3A4 유도 상태, 기도 내 tobramycin |
| CFTR (2) | 미성숙 band B, 성숙 band C (막) |
| 기도 (2) | ASL 높이, 점액 고형분 |
| 감염 (2) | 부유 녹농균, 바이오필름 녹농균 |
| 염증 (3) | IL-8, 호중구, 유리 엘라스타제 |
| 손상 (1) | 구조 손상 지수 |
| 폐기능 (3) | 비가역 ppFEV1 손실, ppFEV1, 누적 악화 |
| 전신 (2) | BMI, CFQ-R 호흡기 영역 |

### 핵심 설계 결정

- **CFTR 활성은 시험관 band C가 아니라 땀 염소로 보정합니다.** 임상에서
  관찰된 다섯 가지 땀 염소 변화에 맞추면 무치료 F508del/F508del은 야생형의
  0.78 %, TEZ/IVA는 1.5 %, ETI는 6.3 %, G551D + ivacaftor는 8.5 %입니다.
- **Ivacaftor는 F508del을 약하게, G551D를 강하게 증강합니다**(최대 배수 0.40 대
  10.6). 그래서 F508del 동형접합에서 ivacaftor 단독요법이 무효(Flume 2012)인
  결과가 모델에서 그대로 재현됩니다.
- **Lumacaftor의 CYP3A4 유도**를 별도 상태로 두어 Orkambi에서 ivacaftor 노출이
  약 4배 감소하는 현상이 자동으로 나옵니다.
- **바이오필름은 스스로 증식하고 점액섬모 청소로 제거되지 않습니다.** 모듈레이터
  치료에도 만성 감염이 남는 이유입니다(ETI에서 녹농균 0.45 log 감소).
- **기도 파괴는 유리 엘라스타제의 3제곱에 비례합니다.** α1-antitrypsin 억제
  용량 아래에서는 거의 파괴되지 않습니다. ETI가 엘라스타제를 26 %만 낮추고도
  ppFEV1 감소를 1.5 → 0.65 점/년으로 늦추는 이유입니다.
- **무치료 환자는 정확한 고정점(fixed point)입니다.** 1년 시뮬레이션에서 ASL,
  점액, 세균, IL-8, 엘라스타제의 변동폭이 0입니다. 움직이는 것은 비가역 구조
  손실뿐이며, 그것이 자연경과 감소를 만듭니다.

---

## 시나리오 (10개)

| # | 시나리오 | 유전형 | 비고 |
|---|---------|-------|------|
| 1 | 무치료 | F508del/F508del | 자연경과 기준 |
| 2 | Ivacaftor 단독 | F508del/F508del | Flume 2012 — 무효 대조 |
| 3 | Ivacaftor | G551D/F508del | STRIVE |
| 4 | Lumacaftor/ivacaftor | F508del/F508del | TRAFFIC/TRANSPORT |
| 5 | Tezacaftor/ivacaftor | F508del/F508del | EVOLVE |
| 6 | ELX/TEZ/IVA | F508del/최소기능 | Middleton 2019 |
| 7 | ETI + 흡입 tobramycin 주기요법 | F508del/최소기능 | 28일 on/off |
| 8 | 기도 청소요법만 (dornase alfa + 고장식염수) | F508del/F508del | Fuchs 1994, Elkins 2006 |
| 9 | 조기 ETI (구조 손상 최소, 10년) | F508del/최소기능 | 장기 전망 |
| 10 | 무치료 (구조 손상 최소, 10년) | F508del/F508del | 9번의 대조 |

---

## 보정 결과

**41개 목표 중 39개가 범위 내.** 전체 표와 두 개의 미달 항목(G551D에서
ivacaftor의 기도 반응 과대예측)에 대한 설명은
[cf_validation_report.md](cf_validation_report.md) §3 참조.

대표 결과:

| 임상시험 | 지표 | 모델 | 발표값 |
|---------|------|-----|-------|
| Middleton 2019 (ETI) | ppFEV1 (24주) | +13.7 | +14.3 |
| Middleton 2019 (ETI) | 땀 염소 | −40.6 | −41.8 |
| Middleton 2019 (ETI) | 악화 위험비 | 0.40 | 0.37 |
| Middleton 2019 (ETI) | BMI | +0.95 | +1.04 |
| Ramsey 2011 (IVA, G551D) | 땀 염소 | −45.3 | −48.1 |
| Taylor-Cousar 2017 (TEZ/IVA) | ppFEV1 | +4.2 | +4.0 |
| Wainwright 2015 (LUM/IVA) | ppFEV1 | +3.4 | +2.6 ~ +4.0 |
| Flume 2012 (IVA, F508del 동형) | ppFEV1 | +1.5 | −0.3 (무효) |
| Konstan 2012 | 무치료 ppFEV1 감소 | −1.54 /년 | −1.5 ~ −2.0 /년 |

---

## 파일

| 파일 | 설명 |
|------|------|
| [cf_qsp_model.dot](cf_qsp_model.dot) | 기계론적 지도 (184 노드, 272 엣지, 13 클러스터) |
| [cf_qsp_model.svg](cf_qsp_model.svg) · [cf_qsp_model.png](cf_qsp_model.png) | 렌더링 (PNG 150 dpi) |
| [cf_mrgsolve_model.R](cf_mrgsolve_model.R) | mrgsolve ODE 모델 (26 구획, 10 시나리오, 41 보정 목표) |
| [cf_shiny_app.R](cf_shiny_app.R) | Shiny 대시보드 (8탭, 모델 파일을 source) |
| [cf_references.md](cf_references.md) | 참고문헌 67편, 67/67 PubMed 검증 |
| [cf_validation_report.md](cf_validation_report.md) | 2026-12-17 검증 보고서 |

## 실행

```bash
Rscript cf_mrgsolve_model.R          # 시나리오 + 고정점 확인 + 보정표
Rscript -e 'shiny::runApp("cf_shiny_app.R")'
dot -Tsvg cf_qsp_model.dot -o cf_qsp_model.svg
dot -Tpng -Gdpi=150 cf_qsp_model.dot -o cf_qsp_model.png
```

## 미리보기

[![CF QSP Model](cf_qsp_model.png)](cf_qsp_model.svg)
