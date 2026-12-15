# CKD-Mineral and Bone Disorder (CKD-MBD) QSP Model — v2

> **2026-12-15 재검증 결과 v1을 폐기하고 v2로 재구축했습니다.**
> v1은 컴파일은 되었지만 한 번도 실행된 적이 없었습니다 (`init()` 호출이
> 조용히 무시되어 모든 시나리오가 0에서 시작했고, lsoda가 144일째 중단).
> 초기값을 강제로 넣어 돌리면 20일 만에 혈청 인산염 132 mg/dL, 120일째
> 혈청 칼슘 124 mg/dL, Klotho는 음수가 되었습니다. 전체 경위는
> [`ckdmbd_validation_report.md`](ckdmbd_validation_report.md) 참조.

---

## 개요 (Overview)

만성신장병-미네랄골질환(CKD-MBD)은 FGF23-Klotho-PTH-비타민D 축의 조절 이상,
신성 골이영양증, 혈관 석회화를 포함하는 전신 증후군입니다.

v2 모델의 핵심 설계 원칙은 **"병태를 입력하지 않는다"** 입니다. 모든 조절
항은 정상 기준 피험자 대비 비율로 기술되고 합성 상수는 소실 상수와 설정점
으로부터 모델 내부에서 유도되므로, 정상인은 **정확한 고정점**(10년을 돌려도
변화 0.01 % 미만)입니다. CKD는 **GFR 하나의 섭동**으로만 주어지며,
인산염 축적 · 이차성 부갑상선기능항진증 · 부갑상선 과형성 · 칼시트리올 결핍 ·
FGF23 43배 상승 · 고회전 골질환 · 진행성 석회화가 모두 **창발적으로** 나타납니다.

This QSP model is built so that the CKD-MBD phenotype is *emergent*. Every
regulatory term is a ratio to the normal reference subject and every synthesis
constant is derived in-model from its loss constant, so the healthy subject is
an exact fixed point. CKD is applied as a perturbation of **GFR alone**.

---

## 파일 목록 (Files)

| 파일 | 설명 |
|------|------|
| `ckdmbd_qsp_model.dot` | Graphviz 기계론적 지도 (312 nodes, 11 clusters, 231 edges) |
| `ckdmbd_qsp_model.svg` / `.png` | 렌더링된 지도 (PNG 150 dpi) |
| `ckdmbd_mrgsolve_model.R` | mrgsolve ODE 모델 (22 구획, 10 시나리오, 가상 집단) |
| `ckdmbd_shiny_app.R` | Shiny 대시보드 (8탭) — 모델 파일을 `source` 하므로 사본이 없습니다 |
| `ckdmbd_validation.R` | 52개 정량 검증 (구조 · 보정 · 홀드아웃 · 반증) |
| `ckdmbd_validation_output.txt` / `_results.csv` | 검증 실행 결과 |
| `ckdmbd_validation_report.md` | 2026-12-15 검증 보고서 |
| `ckdmbd_references.md` | 참고문헌 49편 (49/49 PMID 검증 완료) |

---

## 기계론적 지도 (Mechanistic Map)

[![CKD-MBD QSP Mechanistic Map](ckdmbd_qsp_model.png)](ckdmbd_qsp_model.svg)

11개 클러스터: ① 신장 기능·인산염 처리 ② 인산염·FGF23 ③ 비타민D 축
④ 칼슘 항상성 ⑤ 부갑상선 ⑥ 골 재형성 ⑦ 혈관 석회화 ⑧ 약물 PK
⑨ 약물 PD ⑩ 임상 결과·바이오마커 ⑪ 혈액투석 및 v2 상태변수

---

## 22개 ODE 구획 (ODE states, time unit = hours)

| # | 구획 | 설명 |
|---|------|------|
| 1 | `Pi` | 혈청 인산염 (mg/dL) |
| 2 | `PiC` | 서서히 교환되는 인산염 풀 (ECF의 6배) |
| 3 | `Ca` | 혈청 총 칼슘 (mg/dL) |
| 4 | `CaC` | 빠르게 교환되는 칼슘 풀 (ECF의 8배) |
| 5 | `PTH` | 완전형 PTH (pg/mL, t½ 4분) |
| 6 | `PTG` | 부갑상선 질량 (정상 대비, 과형성) |
| 7 | `D25` | 25(OH)D (ng/mL) |
| 8 | `D125` | 1,25(OH)₂D 칼시트리올 (pg/mL) |
| 9 | `F23` | 완전형 FGF23 (pg/mL) |
| 10 | `KL` | 가용성 α-Klotho (정상 대비) |
| 11 | `OC` | 파골세포 (정상 대비) |
| 12 | `OB` | 골아세포 (OC에 결합) |
| 13 | `BMD` | 골 기질량 |
| 14 | `MINZ` | 광화도 — 측정 BMD = 기질량 × 광화도 |
| 15 | `VC` | 혈관 석회화 (비가역, Agatston 유사) |
| 16 | `CHOL_D` | 콜레칼시페롤 저장소 (IU) |
| 17–18 | `CIN_D`, `CIN_C` | 시나칼셋 경구 흡수 · 중심 |
| 19 | `ETEL_C` | 에텔칼세타이드 (투석으로도 제거됨) |
| 20 | `PAR_C` | 파리칼시톨 |
| 21–22 | `DEN_D`, `DEN_C` | 데노수맙 SC 저장소 · 중심 |

**혈액투석은 실제 세션으로 모사됩니다.** 주 3회 4시간 창(smoothed)이 투석기
청소율을 구동하므로 인산염은 임상에서 보는 톱니 파형을 그리고 세션 후
반동(rebound)을 보입니다. 검사 수치는 **긴 투석 간격 후 투석 전** 시점에서
보고합니다 (임상 채혈 시점).

---

## 치료 시나리오 (10 scenarios)

| | 시나리오 | 1년 후 iPTH | Pi 변화 | 보정 Ca 변화 | BMD | 석회화 |
|---|---------|---:|---:|---:|---:|---:|
| S1 | 정상 대조군 (GFR 90) | 0.0 % | 0.00 | 0.00 | 0.0 % | 0 % |
| S2 | CKD G5D, 결합제 중단 | +20.9 % | +2.16 | +0.02 | −2.9 % | +12.7 % |
| S3 | Sevelamer 4800 mg/d | −6.6 % | −0.56 | +0.03 | −2.7 % | +4.3 % |
| S4 | 탄산칼슘 1200 mg Ca/d | −14.5 % | −0.05 | +0.48 | −2.6 % | **+27.4 %** |
| S5 | Sevelamer + 시나칼셋 90 mg/d | −41.1 % | −0.58 | −1.12 | −2.0 % | +2.2 % |
| S6 | Sevelamer + 에텔칼세타이드 5 mg 3×/주 | −47.3 % | −0.58 | −1.21 | −2.0 % | +2.1 % |
| S7 | Sevelamer + 파리칼시톨 4 µg 3×/주 | −49.1 % | −0.23 | +0.32 | −1.1 % | +6.2 % |
| S8 | S6 + 콜레칼시페롤 2000 IU/d | −59.9 % | −0.28 | −0.79 | −1.6 % | +3.5 % |
| S9 | S8 + 데노수맙 60 mg SC q6mo | −56.7 % | −0.49 | −1.02 | **+5.6 %** | +2.2 % |
| S10 | CKD G4 비투석 (GFR 20) | +1.4 % | 0.00 | 0.00 | −2.1 % | +1.2 % |

S4 vs S3의 석회화 차이(+27.4 % vs +4.3 %)는 Treat-to-Goal(Chertow 2002)의
칼슘 결합제 +25 % / sevelamer 변화 없음을 재현합니다.

---

## 검증 (Validation) — 49 / 52

| 그룹 | 내용 | 통과 |
|------|------|------|
| A | 구조 — 고정점, 솔버 건전성, 단조성 | 12/13 |
| B | 보정 목표 (파라미터를 맞춘 대상) | 17/17 |
| C | 홀드아웃 — 아무도 맞추지 않은 거동 | 15/17 |
| D | 구조적 반증 — 기전을 끊고 모델이 알아채는지 | 5/5 |

기록된 3개의 미달과 그 이유는 보고서 §4에 있습니다 (투석 중 인산염 감소폭이
얕음, 식이 인·잔여 신기능에 대한 과민한 반응, 칼시미메틱의 칼슘 강하 과대).

```bash
Rscript ckdmbd_mrgsolve_model.R     # 10개 시나리오 + 요약표
Rscript ckdmbd_validation.R         # 52개 검증
R -e 'shiny::runApp("ckdmbd_shiny_app.R")'
```

---

## KDIGO 2017 치료 목표 (dialysis)

| 지표 | 목표 |
|------|------|
| 완전형 PTH | 정상 상한의 2–9배 (약 130–585 pg/mL) |
| 혈청 인산염 | 정상 범위를 향해 낮춤 (모델 플래그 ≤ 5.5 mg/dL) |
| 보정 칼슘 | 8.4–10.2 mg/dL, 고칼슘혈증 회피 |
| 인결합제 | 칼슘 기반 결합제 사용 제한 |

---

## Shiny 앱 탭 (8 tabs)

1. **환자 & 처방** — 투석 조건, 식이, 약물, 투석 전 검사 패널
2. **투석 주간** — 월 1회 검사로는 보이지 않는 톱니 파형
3. **약동학** — 4가지 약물 농도
4. **미네랄 축** — Pi, Ca, PTH, 칼시트리올, FGF23, Klotho
5. **부갑상선** — Ca-PTH 분비 곡선과 설정점 이동, 선 질량
6. **뼈** — 골회전 표지자, BMD, 광화도, PTH에 대한 U자 위험
7. **혈관 & 결과** — 석회화, KDIGO 목표 달성, 상대 위험
8. **시나리오 비교** — 10개 시나리오 라이브러리

---

## 참고문헌

49편 전부 PubMed E-utilities로 PMID 일치를 확인했습니다 (v1은 42편 중 15편만
일치). 전체 목록과 각 보정 파라미터의 출처 표:
[`ckdmbd_references.md`](ckdmbd_references.md)
