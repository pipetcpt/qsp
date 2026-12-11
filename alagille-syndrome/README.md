# 알라질 증후군 (Alagille Syndrome, ALGS) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 간·담도 (유전성 담즙정체)
> **2026-12-11 검증 완료 (v2)**: [검증 보고서](algs_validation_report.md), 보정 결과 [algs_calibration.csv](algs_calibration.csv) (47개 목표 중 44개 범위 내)

[![ALGS QSP Model](algs_qsp_model.png)](algs_qsp_model.svg)

## 개요 (Overview)

알라질 증후군은 JAG1(약 91 %) 또는 NOTCH2(약 4 %)의 반수부전으로 생기는 상염색체 우성 다기관 질환입니다. 간에서는 소엽간 담관이 부족해지고(담관 : 문맥역 비 DPR 감소), 담즙이 장으로 충분히 빠져나가지 못해 만성 담즙정체가 생깁니다. 그 결과 심한 소양증, 황색종, 지용성 비타민 결핍, 성장 부전, 담즙성 섬유화와 문맥압 항진이 나타납니다.

- **자연경과 (GALA, 1,433명)**: 자기 간으로 10세·18세에 도달하는 비율은 54.4 %·40.3 %입니다. 생후 6–12개월 총빌리루빈이 5–10 mg/dL이면 이식 위험이 4.8배, 10 mg/dL 이상이면 15.6배입니다.
- **나이에 따른 호전 (ChiLDReN)**: 중앙 빌리루빈은 1세 미만 6.9 mg/dL에서 13세 이상 1.3 mg/dL로 떨어집니다. 담관 성숙과, 중증 환자가 먼저 이식받는 생존자 편향이 함께 작용합니다.
- **IBAT(ASBT) 억제제**: odevixibat(ASSERT)는 24주에 혈청 담즙산을 −90 µmol/L(위약 +22), 긁기 점수를 −1.7(위약 −0.8) 낮췄습니다. maralixibat(ICONIC)은 48주에 −96 µmol/L, 소양증 −1.6점이었습니다.

## 모델의 핵심 구조

간은 담관이 실어 나를 수 있는 만큼만 담즙산을 내보냅니다. 담관 용량은 DPR³에 비례합니다. 담관이 나르지 못한 담즙산은 혈액으로 돌아가 소변으로 배설됩니다. IBAT 억제제는 장으로 내려온 담즙산의 재흡수를 막아 대변으로 버리게 하므로, **그 효과의 상한은 장에 도달하는 담즙의 양, 즉 담관 용량이 정합니다.** 기저 빌리루빈이 약 3 mg/dL를 넘으면(담관 용량 < 담즙산 합성량) 24주 혈청 담즙산 감소가 30 % 미만으로 떨어집니다.

## 모델 구조 (v2, 34개 ODE, 시간 단위 day, 담즙산 µmol/kg)

| 블록 | 상태변수 | 핵심 |
|------|----------|------|
| IBAT 억제제 (4) | DPROX, DILE, RO, DSYS | 매일 경구 투여(`ev()`), 회장 내강 약물 → ASBT 점유. 평균 차단율 odevixibat 120 µg/kg/d 0.21, maralixibat 380 µg/kg/d 0.17 (하루 2회 0.30) |
| 담즙산 (5) | BAH, BAL, BAI, BAC, BAS | 포화성 담관 배출(Vmax = 담관 용량), 기저측 유출 유도, 포화성 간 재흡수, 신장 배설 유도. 건강한 간은 정확한 정상상태(sBA 3 µmol/L) |
| 합성 조절 (2) | FGF19, CYP | 회장 FGF19 감소 → CYP7A1 탈억제(최대 3배), 간세포 FXR 억제 |
| 간 구조 (5) | DPR, DUCTR, HSC, FIB, BILI | 담관 성숙(t½ 2.5년), 담즙정체 × 손상 → 담관반응 → 섬유화. 빌리루빈은 생성·청소율 질량수지 |
| 생화학·소양증 (6) | GGTX, ALTX, LPX, ATX, ITCH, XAN | 소양증 = 담즙산(빠른 축) + autotaxin/LPA(느린 축)의 포화 함수, 위약 효과는 보고 점수에만 |
| 영양·성장 (6) | VITD, VITE, VITK, VITA, IGF1, HTZ | 십이지장 미셀 창(CMC 2 mM), 지방 흡수, 비타민, GH 저항성, 키 z 점수 |
| 문맥압·위험 (6) | PLT, HQ, HB, HP, HD, CUMEX | 소양증 유발 이식/전환술, 빌리루빈 × sBA 의존 이식, 섬유화 유발 문맥압 항진(CEPH), 비간 사망 |

가상 환자군은 생후 6개월부터 시작합니다. DPR(중앙 0.16), 담관 성숙 상한, 신장 담즙산 청소율, 섬유화 감수성, 소양증 감수성이 개인마다 다릅니다. 임상시험 기저값은 입력이 아니라 출력입니다. 자연경과 집단에서 시험 등록 나이에 sBA·소양증·빌리루빈으로 선별한 뒤 치료를 시뮬레이션합니다.

## 보정 결과 요약

| 영역 | 목표 | 모델 | 관찰 |
|------|------|------|------|
| GALA | 자기 간 생존 10 / 18세 | 52.4 / 43.4 % | 54.4 / 40.3 % |
| GALA | 이식 HR, TB 5–10 / ≥10 vs <5 mg/dL | 3.9 / 14.3 | 4.8 / 15.6 |
| ChiLDReN | 중앙 빌리루빈 <1세 / ≥13세 | 7.0 / 1.2 mg/dL | 6.9 / 1.3 |
| Perez 2025 | 생후 1년 sBA >102 vs ≤102, 7년 누적위험 비 | 2.1 | 2.2 |
| ASSERT | sBA 변화 odevixibat / 위약 | −92 / −4 µmol/L | −90 / +22 |
| ASSERT | 소양증 변화 odevixibat / 위약 | −1.63 / −0.84 | −1.7 / −0.8 |
| ICONIC | 48주 sBA / 소양증 | −93 / −1.69 | −96 / −1.6 |
| ITCH | maralixibat 140+280 vs 위약 ItchRO | −0.57 | −0.47 |
| PEBD | 수술 후 중증 소양증 | 6 % | 9 % |

**범위를 벗어난 목표 3개**는 [검증 보고서 §5](algs_validation_report.md)에 정리했습니다. maralixibat 대 GALA 무사건 생존 HR(0.77 vs 0.305, 비무작위 비교), ICONIC 무작위 중단기의 소양증 반등(+0.71 vs +1.7), PEBD 후 ALT 상승(−25 % vs +43 %)입니다.

## 시나리오 (전형적 시험 환자: 5.5세, DPR 0.35, 빌리루빈 3.1 mg/dL, 24주)

| 시나리오 | sBA 변화 | 24주 소양증 | 지방 흡수 | 비타민 D |
|---|---|---|---|---|
| 무치료 | +1 % | 2.52 | 0.69 | 0.55 |
| Odevixibat 120 µg/kg/d | −30 % | 1.82 | 0.69 | 0.55 |
| Maralixibat 380 µg/kg/d | −25 % | 1.95 | 0.69 | 0.55 |
| Maralixibat 380 µg/kg 하루 2회 | −42 % | 1.47 | 0.69 | 0.55 |
| UDCA 20 mg/kg/d | 0 % | 2.49 | 0.70 | 0.57 |
| Cholestyramine | −29 % | 1.86 | 0.64 | 0.48 |
| Rifampicin | −15 % | 2.14 | 0.69 | 0.55 |
| Naltrexone | +1 % | 1.89 | 0.69 | 0.55 |
| PEBD (담즙 50 % 외부 전환) | −67 % | 0.66 | 0.62 | 0.45 |
| Odevixibat + MCT·비타민 | −30 % | 1.82 | 0.69 | 1.18 |

## 파일

| 파일 | 내용 |
|------|------|
| [algs_mrgsolve_model.R](algs_mrgsolve_model.R) | 34-ODE 모델, 정상상태 점검, 시나리오, 가상 환자군, ASSERT·ICONIC·ITCH·EFS·PEBD 가상 시험, 보정표. `Rscript algs_mrgsolve_model.R` (~90초) → `algs_calibration.csv` |
| [algs_shiny_app.R](algs_shiny_app.R) | 10개 탭: 환자 프로파일 · PK/ASBT · 담즙산(PD) · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 자연경과 · 가상 임상시험 · 보정표 · 소개. 모델 파일을 그대로 source |
| [algs_qsp_model.dot](algs_qsp_model.dot) / [svg](algs_qsp_model.svg) / [png](algs_qsp_model.png) | 기계론적 지도 (185 노드, 22 클러스터, 257 엣지, ODE 상태 클러스터 포함) |
| [algs_references.md](algs_references.md) | 146개 참고문헌, 전부 PubMed로 확인. 보정 출처 표 포함 |
| [algs_validation_report.md](algs_validation_report.md) | 검증 보고서 |

```r
source("alagille-syndrome/algs_mrgsolve_model.R")
scenario_table()                 # 24주 시나리오 표
duct_sweep()                     # 담관 용량별 odevixibat 반응
tab <- calibration_table()       # 47개 보정 목표
shiny::runApp("alagille-syndrome/algs_shiny_app.R")
```

## 면책

연구·교육용 모델입니다. 임상 의사결정에 사용하지 마십시오.
