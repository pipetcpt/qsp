# 애디슨병 (자가면역 원발성 부신부전) (Addison's Disease, ADD) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 상위 라이브러리 → [../README.md](../README.md) · 분류: 내분비·대사
> **검증 완료 2026-12-10** (Claude Code · `claude-opus-5-5`): 73개 목표 중 70개 통과 → [검증 보고서](add_validation_report.md) · [보정표](add_calibration.csv)

[![ADD QSP Model](add_qsp_model.png)](add_qsp_model.svg)

## 개요 (Overview)

애디슨병은 21-수산화효소(CYP21A2)에 특이적인 T세포가 부신피질을 파괴해 생기는 원발성 부신부전입니다. 그 결과 코르티솔, 알도스테론, DHEA(S)가 모두 결핍됩니다.

- **음성 되먹임 소실**: ACTH가 정상 상한의 2배 이상으로 오르고, α-MSH 과다로 피부 색소가 침착됩니다.
- **알도스테론 결핍**: 나트륨을 잃고 세포외액이 줄어들며, 레닌이 상승하고 저혈압이 옵니다. 코르티솔 결핍으로 AVP가 탈억제되어 저나트륨혈증이 생기고(진단 시 70–80 %), 칼륨을 배설하지 못해 고칼륨혈증이 생깁니다(30–40 %).
- **부신위기**: 감염 등으로 스트레스가 걸려 수요가 늘 때 생명을 위협합니다. 교육받은 환자에서도 100인·년당 8.3건 발생합니다.

v2 모델은 다음을 하나의 ODE 시스템(시간 단위, t = 0은 자정)으로 묶습니다.

- 히드로코르티손 PK: CBG 포화 결합을 포함합니다.
- 일주기 HPA 축과 되먹임
- 자가면역 피질 파괴와 잔존 기능
- 레닌–알도스테론–플루드로코르티손과 체내 Na/수분/K 균형
- DHEA(S)
- 질병 시 부신위기 위험

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [add_mrgsolve_model.R](add_mrgsolve_model.R) | mrgsolve ODE 모델(35개 상태), 투약 도우미 함수, 18개 시나리오, `add_validate()`. `Rscript add_mrgsolve_model.R`로 약 30초에 실행됩니다. |
| [add_calibration.csv](add_calibration.csv) | 73개 보정·검증 목표: 모델값, 문헌값, 허용범위, 통과 여부, 출처 |
| [add_shiny_app.R](add_shiny_app.R) | 9개 탭의 Shiny 대시보드. 모델 파일을 그대로 `source`합니다. |
| [add_qsp_model.dot](add_qsp_model.dot) / [.svg](add_qsp_model.svg) / [.png](add_qsp_model.png) | 기계론적 지도: 119개 노드, 156개 엣지, 12개 클러스터. 억제는 빨간 T자 화살표로, ODE 상태는 괄호로 표시했습니다. |
| [add_references.md](add_references.md) | 참고문헌 54편, 11개 섹션. PubMed로 모두 검증했고, 항목마다 모델에서 어떻게 쓰였는지 적었습니다. |
| [add_validation_report.md](add_validation_report.md) | 2026-12-10 검증 보고서: v1 결함, v2 구조, 보정 결과, 실패 항목 |

## mrgsolve 모델 (35 ODE states)

| 블록 | 상태 | 핵심 |
|------|------|------|
| A 히드로코르티손 PK | HC_GUT, HC_MR, HC_SC, HC_IM, CORT | IR 정제, 이중방출 제형의 ER 코어, 피하 펌프, 근주, 정주. CBG 포화 결합 + 알부민 선형 결합을 이차방정식으로 풀어 유리 코르티솔을 구하고, 유리 코르티솔만 청소됩니다. 그래서 용량이 오르면 총 CL이 증가합니다. |
| B HPA 축 | CRH, ACTH, GRP, CE | 새벽(04:30)에 시작하는 일주기 구동, ACTH(t½ 15분), 지연된 되먹임, 조직 GR 효과 |
| C 피질과 자가면역 | ZF, ZG, TEFF, BC, AB, RTX, TCS_D, TCS | ACTH와 안지오텐신이 피질 재생을 구동하고, 21-OH 특이 T세포가 피질을 파괴합니다(ZG가 먼저 파괴됨). B세포의 도움, 항체, 리툭시맙, 테트라코삭티드도 포함합니다. |
| D 미네랄코르티코이드 | FC_GUT, FC_C, ALDO, PRC, MRE | 플루드로코르티손 PK(t½ 1.4 h). 알도스테론은 레닌과 K에 반응합니다. 신장 MR은 알도스테론, FC, 코르티솔이 공유합니다. |
| E 체액 | NAE, TBW, KS | 교환성 Na와 총 체수분(Edelman 식), 압력 나트륨이뇨, AVP, 갈증과 염분 욕구, 칼륨 |
| F 대사·조직 | GLU, HBA1C, BMDZ, MEL | 포도당과 HbA1c, 골밀도 Z-점수(과잉 GC에 따라 설정점 이동), 색소침착 |
| G 부신 안드로겐 | DHEA_GUT, DHEA, DHEAS | 경구 DHEA는 1차 통과에서 포화성으로 황산화됩니다. |
| H 질병·위기 | STRESS, GAVG, HCRIS | 질병이 수요를 늘리고, 12시간 평균 GC 보호가 수요에 못 미치면 위기 위험이 쌓입니다. |

**18개 시나리오**:

- 무치료
- 표준 HC 10/5/5 + FC 0.1, HC 하루 2회
- 이중방출 HC 1회, 일주기 피하 펌프
- FC 0.05 / 0.2 / 없음, HC 과량
- 발열 시 용량 유지 vs sick-day 2배
- 구토 동반 위장염: 경구 2배 vs 100 mg 근주
- 대수술: 200 mg/24 h 지속 주입 vs 6시간마다 50 mg
- DHEA 50 mg
- 리툭시맙 + 데포 테트라코삭티드, 테트라코삭티드 단독

## 주요 검증 결과 (Key validation results)

| 항목 | 모델 | 문헌 |
|------|------|------|
| 코르티솔 생산 / 08:00 / 자정 | 9.4 mg/일 / 305 / 73 nmol/L | 9.9 mg/일 (Esteban 1991) / 250–500 / < 100 |
| HC 20 mg 정주 CL·t½, 경구 Cmax | 17.9 L/h · 1.70 h, 845 nmol/L | 18 L/h · 1.7 h, 828 nmol/L (Derendorf 1991) |
| 무치료: 08:00 코르티솔, ACTH, 신속 ACTH 자극 검사 | 58 nmol/L, 460 pg/mL, 76 nmol/L | < 140, > 92, < 500 (Endocrine Society 2016) |
| 진단 시 저나트륨혈증 / 고칼륨혈증 (가상환자 200명) | 75 % / 40 % | 70–80 % / 30–40 % |
| 이중방출 HC 대 하루 3회: AUC0–24, 수축기 혈압, HbA1c | 0.81, −3.1 mmHg, −0.05 % | ≈0.81, −5.5 mmHg, −0.1 % (Johannsson 2012) |
| 피하 펌프: 아침 ACTH | 9.7 pg/mL (정상화) | 정상화 (Øksnes 2014) |
| DHEA 50/100 mg: DHEAS AUC0–12 | 140 / 214 µmol·h/L | 139.6 / 213.3 (Arlt 1998) |
| HC 30.8→21.4 / 18.7→25.9 mg: 2년 Z-점수 변화 | +0.29 / −0.27 | +0.28 / −0.22 (Schulz 2016) |
| 부신위기 발생률 | 8.2 /100인·년 | 8.3 (Hahner 2015) |
| 21-OH 항체 양성 성인: 10년 내 발병 / 장기 환자의 잔존 GC·MC 생산 | 25 % / 37 %·12 % | 30.1 % (Coco 2006) / 30 %·13.5 % (Sævik 2020) |

**실패 3개**:

- HC 5→20 mg 사이에서 CL이 1.9배 증가합니다(Toothaker 연구에서는 일정).
- 리툭시맙 + 테트라코삭티드 투여 후 자극 코르티솔이 상승한 비율(15 % vs 54 %)과 72주 잔존 기능(0 % vs 31 %)이 낮게 예측됩니다.

자세한 내용은 [검증 보고서](add_validation_report.md) §5를 참조하세요.

## 실행 방법 (Usage)

```r
source("add_mrgsolve_model.R")          # 모델과 도우미 함수
mod <- add_load()
out <- add_scenario(mod, "S04")         # 이중방출 HC 20 mg 1회 + FC 0.1 mg
add_validate(mod)                       # 73개 목표 → add_calibration.csv
shiny::runApp("add_shiny_app.R")        # 대시보드
```
```bash
Rscript add_mrgsolve_model.R            # 검증 + 시나리오 요약
dot -Tsvg add_qsp_model.dot -o add_qsp_model.svg && dot -Tpng -Gdpi=150 add_qsp_model.dot -o add_qsp_model.png
```

## Shiny 대시보드 (9 tabs)

1. 환자 프로파일(진단 기준 확인)
2. PK(정상인 코르티솔 곡선과 겹쳐 비교)
3. PD 주요지표(ACTH·GR·레닌·알도스테론)
4. 전해질·혈압
5. 임상 엔드포인트(위기 위험 대 수요, HbA1c, 골, 색소침착)
6. 시나리오 비교
7. 바이오마커 패널
8. 자가면역(피질 질량, T/B세포, 항체)
9. 검증표

---
*본 모델은 교육·연구 목적이며 실제 임상 의사결정에 사용할 수 없습니다. (Educational / research use only.)*
