# 알레르기 비염 (Allergic Rhinitis, AR) — QSP Model

[![AR Mechanistic Map](ar_qsp_model.png)](ar_qsp_model.svg)

**분류:** 알레르기/면역학 (Allergy / Immunology)  
**디렉토리:** `allergic-rhinitis/`  
**ARIA 분류:** 간헐성/지속성 × 경증/중등도-중증  

---

## 병태생리 (Pathophysiology)

알레르기 비염(AR)은 **IgE 매개 제1형 과민반응**으로, 전 세계 인구의 약 10–40%에 영향을 미치며 연간 의료비 및 생산성 손실이 수백억 달러에 달하는 대표적인 만성 알레르기 질환입니다. 꽃가루·집먼지진드기·동물 비듬·곰팡이 포자 등 흡입 알레르겐에 반복 노출 시 발생하며, 천식·알레르기 결막염·만성 부비동염과 아토피 행진(atopic march)으로 연결됩니다.

| 핵심 병리 경로 | 세부 메커니즘 |
|-------------|------------|
| **감작 단계** | 알레르겐 → 수지상세포(DC) 포획 → MHC II 제시 → Th2 분화(GATA3+) → B세포 IgE 클래스 전환 |
| **IgE-비만세포 축** | 자유 IgE → FcεRI 결합 → 비만세포 감작; 재노출 시 IgE-항원 가교결합 → 탈과립 |
| **초기 반응 (0–60분)** | 히스타민·PGD2·LTC4/D4·PAF 방출 → H1R·CysLT1R 활성화 → 재채기·콧물·소양감 |
| **후기 반응 (4–24시간)** | Th2(IL-4/5/13)·ILC2 → 호산구 유입(Eotaxin/CCL11) → 비충혈·염증 지속 |
| **상피 알라민 경로** | 알레르겐 단백분해효소 → 장벽 손상 → TSLP·IL-33·IL-25 분비 → ILC2 활성화 |
| **신경염증** | H1R → 삼차신경 활성화 → 축삭 반사 → SP/CGRP 방출 → NANC 혈관확장·분비 |
| **만성 리모델링** | IL-13→배상세포 과형성; MBP/ECP(호산구 과립 단백질)→상피 손상 → 후각 저하 |

---

## 모델 구조 (Model Architecture)

### 기계론적 지도 (`ar_qsp_model.dot/.svg/.png`)

12개 서브그래프 클러스터 + 범례, **160개 이상 노드**:

| 클러스터 | 주요 내용 |
|---------|---------|
| 1. 알레르겐 노출 | 꽃가루/집먼지진드기/동물비듬/곰팡이, 비강 점막 접촉, 단백분해효소 활성 |
| 2. 상피 장벽/선천 알라민 | 상피세포 TSLP·IL-33·IL-25 분비, ILC2 활성화, NLRP3 인플라마솜 |
| 3. APC 감작/Th2 분화 | 형질세포양DC/골수성DC, MHC II 제시, OX40L, Th2/Th1/Treg 분화 |
| 4. B세포/IgE 클래스전환 | IgE CSR, 형질세포, 자유 IgE, ImmunoCAP 특이 IgE |
| 5. 비만세포/호염기구 활성화 | FcεRI, IgE-항원 가교, 탈과립, Syk/PLCγ 신호전달 |
| 6. 초기 염증 매개물질 | 히스타민·트립타제·헤파린·PGD2·TXA2·LTC4/D4/E4·PAF·SP·CGRP·VIP |
| 7. 수용체 활성화 | H1/H2/H4R, DP1/CRTH2, CysLT1/2R, PAFR, TRKR, α1/α2R |
| 8. 후기 반응/호산구 | IL-4/5/13/9/31, Eotaxin-1/3/MCP-4/RANTES, MBP/ECP/EPX/EDN |
| 9. 비강 생리/증상 | 혈관확장·분비선·신경·비충혈, TNSS(0-12)/RQLQ |
| 10. PK: 경구 H1 항히스타민 | 세티리진·로라타딘·펙소페나딘·빌라스틴 (흡수→혈장→H1RO) |
| 11. PK: 비강 코르티코스테로이드 | 플루티카손·모메타손·부데소니드·트리암시놀론 (GR 전좌→전사억제) |
| 12. 생물학적 제제/LTRA/면역요법 | 몬텔루카스트·오말리주맙·두필루맙·메폴리주맙·SCIT/SLIT·옥시메타졸린 |

---

> **2026-12-11 검증 (v2).** v1 모델은 파싱·컴파일되지 않았고, 패치 후에도 정상상태가 없었으며
> 플루티카손·몬텔루카스트·오말리주맙이 TNSS에 효과가 없었습니다. 아래는 v2 기준입니다.
> 상세: [`ar_validation_report.md`](ar_validation_report.md) · 수치 출력: [`ar_validation_output.txt`](ar_validation_output.txt) · 보정표: [`ar_calibration.csv`](ar_calibration.csv)

### mrgsolve ODE 모델 (`ar_mrgsolve_model.R`, v2)

시간 단위 **시간(h)**, **23개 ODE 상태**. 비수확기(알레르겐 0, 약물 0) 상태는 구성상 정확한 고정점입니다.

| 영역 | 상태 | 설명 |
|------|------|------|
| PK | `CET_GUT`, `CET_C` | 세티리진 1구획 (CL/F 2.7 L/h, V/F 35 L, 비결합 7 %, H1 Ki 6.3 nM) |
| PK | `MLK_GUT`, `MLK_C` | 몬텔루카스트 1구획 + 흡수지연 1 h (CL/F 4.1 L/h) |
| PK | `FP_N`, `GRE` | 비점막 플루티카손 양, GR 유전체 효과(턴오버) |
| PK | `OMA_SC`, `OMA`, `IGE`, `CPX` | 오말리주맙 SC → 중심, 자유 IgE, 복합체 (Hayashi 2007 결합모델, KD 1.07 nM) |
| IgE | `FCE` | 비만세포 FcεRI 결합 IgE (자유 IgE에 따라 하향조절) |
| 비강 | `AG`, `GRAN`, `HIS`, `LT` | 알레르겐(주간 07–19시 노출), 과립 저장량, 히스타민, CysLT |
| 제2형 | `TH2`, `IL5` | 비강 IL-4/IL-13 지수, IL-5 |
| 호산구 | `EOSM`, `EOSB`, `EOSN` | 골수 생성, 혈액(/µL), 비강 조직 |
| 프라이밍 | `MCN` | 점막 비만세포 수 (수확기 프라이밍) |
| 임상 | `PLA`, `AUC_TNSS` | 위약(기대) 반응, 일일 반영 TNSS 적분 |

증상 4항목(재채기·가려움·콧물·코막힘, 각 0–3)은 H1 경로(세티리진으로 경쟁적 차단), 비-H1 비만세포 매개물질
(PGD2·키닌·신경펩타이드: 항히스타민이 막지 못함), CysLT1(몬텔루카스트), 후기 호산구 염증의 가중합으로 계산합니다.

### 치료 시나리오 (`AR_SCENARIOS`, 10개)

꽃가루 계절 56일, 7–14일 run-in, 14일째 무작위배정, 14–28일 TNSS 비교 (오말리주맙과 그 위약군은 계절 4주 전 시작, 계절 전체 평균 비교).

| 시나리오 | 위약 대비 TNSS (0–12, 1–2주) |
|---------|---------|
| 세티리진 10 mg | −0.91 |
| 플루티카손 200 µg | −1.94 |
| 몬텔루카스트 10 mg | −0.58 |
| 세티리진 + 몬텔루카스트 | −1.59 |
| 세티리진 + 플루티카손 | −2.76 |
| 3제 병합 | −3.33 |
| 오말리주맙 300 mg q4w | 계절 평균 −22.8 % (Casale 2001: −23 %) |
| (위약, 무처치 자연경과) | 기준 |

보정·검증: 27개 체크 중 26개 통과. 미달 1개 — 세티리진+플루티카손 병용이 플루티카손 단독보다 −0.82 더 좋음
(Ratner 1998: 유의차 없음, Carr 2012 아젤라스틴 병용: −0.3).

### Shiny 앱 (`ar_shiny_app.R`, v2)

모델 파일을 `source()`하여 검증된 모델을 그대로 실행합니다 (shiny + ggplot2만 사용).
7개 탭: ① 환자 프로파일 ② PK ③ PD/매개물질 ④ 임상 엔드포인트(TNSS·항목) ⑤ 시나리오 비교 ⑥ 바이오마커(자유/총 IgE·FcεRI·호산구) ⑦ 검증표·지도.

```r
shiny::runApp("ar_shiny_app.R")      # allergic-rhinitis/ 디렉토리에서
```

---

## 주요 임상시험 근거 (Key Evidence)

| 약물 | 근거 | 사용 |
|------|------|------|
| 세티리진 | Lefebvre 1988, Horsmans 1993 (PK); Gillard 2002 (H1 Ki); Purohit 2001 (24시간 팽진 억제) | PK 보정, 검증 |
| 몬텔루카스트 | Cheng 1996, Zhao 1997 (PK); Philip 2002 (SAR) | PK·효과 보정 |
| 플루티카손 | Carr 2012, Meltzer 2012, LaForce 1994 | 효과 크기·발현 |
| 계열 비교 | Wilson 2004 (LTRA 메타분석), Weiner 1998 (INCS vs 항히스타민) | 효과 크기·순서 |
| 병용 | Ratner 1998 | 독립 검증(미달) |
| 오말리주맙 | Casale 2001 JAMA; Hayashi 2007; MacGlashan 1997 | 효과·PK·FcεRI |

---

## 파일 목록 (Files)

| 파일 | 설명 |
|------|------|
| `ar_qsp_model.dot/.svg/.png` | 기계론적 지도 (13 클러스터, 범례 포함, 150 dpi) |
| `ar_mrgsolve_model.R` | mrgsolve v2 모델 (23 상태, 10 시나리오, `main_ar()` 검증) |
| `ar_shiny_app.R` | Shiny 대시보드 (7탭) |
| `ar_references.md` | 참고문헌 86편 (전부 PubMed 확인) |
| `ar_calibration.csv`, `ar_validation_output.txt` | 보정·검증 결과 |
| `ar_validation_report.md` | 2026-12-11 검증 보고서 |

---

## 면책 조항 (Disclaimer)

본 모델은 **교육 및 연구 목적**의 정성적·반정량적 QSP 모델입니다. 독립적으로 검증·인증되지 않았으며, 실제 임상 의사결정에 직접 사용해서는 안 됩니다.
