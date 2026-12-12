# 자가면역 다발성 내분비병증 1형 (APS-1 / APECED) — QSP 모델 v2

> **QSP 질환 모델 라이브러리** · 분류: 내분비·대사 · 상위 라이브러리 → [../README.md](../README.md)
> **검증 (2026-12-12, Claude Code · `claude-opus-5-5`)**: v1은 실행되지 않았습니다(모델 문자열 안의 아포스트로피로 R 구문 오류, `$CMT`/`$INIT` 중복, 존재하지 않는 필드명, `rate = -2`). 패치하면 "정상" 초기 상태가 1주 안에 무너져 칼슘 3.0 mg/dL, 혈당 9 mg/dL, 유리 T4 19 ng/dL이 되었고, 어떤 시나리오에서도 내분비샘이 파괴되지 않았습니다. v2로 재구축했고 65개 검증 항목을 모두 통과합니다 → [aps_validation_report.md](aps_validation_report.md)

[![APS-1 QSP Model](aps_qsp_model.png)](aps_qsp_model.svg)

## 개요 (Overview)
APS-1(APECED)은 *AIRE* 유전자의 양대립 변이로 흉선 수질 상피세포가 조직 특이 항원을 발현하지 못해 자가반응 T세포가 음성선택을 피해 말초로 나오는 상염색체 열성 질환입니다. 고전적 삼징은 만성 피부점막 칸디다증(CMC), 부갑상선기능저하증, 원발성 부신피질기능저하증(애디슨병)이며 둘 이상이면 진단합니다. 갑상선기능저하증, 1형 당뇨병, 생식샘 부전, 간염, 장염, 탈모, 백반증 등이 나이가 들며 추가됩니다. 거의 모든 환자가 IFN-ω 중화 자가항체(선별 검사)를, 약 90 %가 IL-22/IL-17F 항체를 가집니다. 조직 손상은 IFN-γ를 내는 T세포가 매개합니다(Oikonomou 2024). 치료는 결핍된 호르몬의 대체(히드로코르티손 + 플루드로코르티손, 칼시트리올 + 칼슘 또는 PTH 대체, 레보티록신, 인슐린), 항진균제, 그리고 최근의 JAK 억제제(룩솔리티닙)입니다.

## 모델 구조 (v2, 44 ODE, 시간 단위 = 출생 후 일)
| 모듈 | 상태변수 | 핵심 |
|------|----------|------|
| 자가면역 | EA EP EB ET EM EIF BC | 흉선을 빠져나온 자가반응 클론(출생 시 1e-4)이 (1 − AIRE) × 환자별 속도로 로지스틱 증식. 부신·부갑상선·베타세포·갑상선·점막(IFN-γ) 반응이 각각 따로 증식하고, 활성 = E × (1 − 룩솔리티닙 억제) |
| 내분비샘 | ADR PTG BET THY | IFN-γ 의존 파괴와 느린 재생. 갑상선은 가역적 염증성 기능저하가 추가됨 |
| CMC | CAN | 점막 감수성 = IFN-γ 장벽 손상 + IL-22 중화. 플루코나졸이 균을 줄이지만 중단하면 재발 |
| 자가항체 | A21 ANL AGD ATPO AIFN AI22 | 표지자(작용인자가 아님). NALP5는 부갑상선 50 % 이상 파괴 후 노출, GAD65는 장 내분비세포 반응을 주로 반영, 항사이토카인 항체는 장수 형질세포 유래 |
| HPA·레닌 | COR ACTH REN | CBG 포화성 코르티솔 청소율, ACTH 음성 되먹임, 알도스테론 = 부신 × 레닌^0.7 |
| 부갑상선·무기질 | PTH CA PHO D3 | CaSR 설정점, PTH 의존 신장 칼슘 재흡수, 장 흡수(칼시트리올 의존), 뼈 순유출, 인, 1,25(OH)2D |
| 갑상선·혈당 | FT4 TSH HBA | T4–TSH 되먹임, 인슐린 공급(내인성 + 주사)과 HbA1c |
| 약물 | HCG FCC CTG PTHS PALO P34 LTG RXG RXC FLC RTX | 히드로코르티손, 플루드로코르티손, 칼시트리올, rhPTH(1-84), 팔로페그테리파라타이드, 레보티록신, 룩솔리티닙, 플루코나졸, 리툭시맙 |
| 진단 래치 | DXA DXP DXT DXB DXC | 진단 후 경과 시간. `SOC = 1`이면 진단 시 해당 호르몬 대체를 자동 시작 |

## 주요 검증 결과 (전체: [aps_calibration.csv](aps_calibration.csv))
| 표적 | 문헌 | 모델 (가상 환자 500명) |
|------|------|------|
| 40세까지 CMC / 부갑상선기능저하 / 부신부전 | 77–100 % / 73–79 % / 63–72 % | 87.8 % / 85.4 % / 77.8 % |
| 발병 중앙 연령 (부갑상선 / 부신 / 갑상선 / 당뇨) (Bruserud 2016) | 9 / 13 / 22 / 33세 | 9.2 / 16.9 / 26.9 / 26.7세 |
| 첫 증상이 CMC / 부갑상선 / 부신 (Perheentupa 2006) | 60 / 32 / 5 % | 54.0 / 32.2 / 12.2 % |
| 항 IFN-ω / 항 IL-22 양성 | 94–99 % / 91 % | 97.2 % / 90.2 % |
| 부갑상선기능저하 환자 중 NALP5 양성 (Alimohammadi 2008) | 49 % (비해당자 0 %) | 53.2 % (5.5 %) |
| 21-수산화효소 항체의 부신부전 OR (Söderbergh 2004) | 7.8 | 7.2 |
| 기존 치료: 칼슘 / 24시간 소변 칼슘 | 저정상 / 38 %에서 > 300 mg | 8.83 mg/dL / 271 mg |
| 팔로페그테리파라타이드 18 µg, 칼시트리올 없이 (PaTHway) | 정상 칼슘, 소변 칼슘 정상화 | 9.08 mg/dL, 147 mg/day |
| 룩솔리티닙 10 mg BID: 12주 CMC 관해 (Oikonomou 2024) | 치료한 전원 관해 | 100 % |

## 치료 시나리오 (기준 환자, 출생–40세; [aps_scenarios.csv](aps_scenarios.csv))
① 무치료 ② 진단 시 표준 대체요법 ③ 부갑상선기능저하에 rhPTH(1-84) ④ 팔로페그테리파라타이드 ⑤ 6세부터 룩솔리티닙(선제, 가설) ⑥ 20세부터 룩솔리티닙 ⑦ 6–10세 리툭시맙 ⑧ 5–10세 플루코나졸 ⑨ AIRE 정상 대조

기준 환자: CMC 6.3세, 부갑상선기능저하 11.0세, 부신부전 20.3세. 6세부터 룩솔리티닙을 쓰면 CMC와 부신부전이 40세까지 나타나지 않고 부갑상선기능저하는 18.9세로 늦어집니다(검증되지 않은 예측). 리툭시맙은 자가항체를 낮추지만 발병을 0.6년만 늦춥니다.

## 한계
CMC 외 비내분비 구성요소(간염, 장염, 폐렴, 생식샘 부전 등)는 지도에만 있습니다. 성장(소아 체중·용량)은 모델링하지 않아 호르몬 상태는 성인 기준 농도입니다. 장기 투여 시 아졸 내성, 부신 위기, 사망률은 없습니다. 자세한 내용은 [검증 보고서](aps_validation_report.md) 5절을 보세요.

## 파일
| 파일 | 설명 |
|------|------|
| [aps_mrgsolve_model.R](aps_mrgsolve_model.R) | mrgsolve 모델 v2, 가상 환자군, 시나리오, `aps_validate()`; `Rscript aps_mrgsolve_model.R` (~ 18초) |
| [aps_shiny_app.R](aps_shiny_app.R) | Shiny 대시보드 9탭 (환자 · PK · 면역 PD · 내분비 · 임상 엔드포인트 · 시나리오 비교 · 바이오마커 · 코호트·보정 · 설명) |
| [aps_qsp_model.dot](aps_qsp_model.dot) / [.svg](aps_qsp_model.svg) / [.png](aps_qsp_model.png) | 기계론적 지도 v2 (118 노드, 11 클러스터) |
| [aps_references.md](aps_references.md) | 검증된 참고문헌 44개 |
| [aps_calibration.csv](aps_calibration.csv) · [aps_scenarios.csv](aps_scenarios.csv) · [aps_validation_output.txt](aps_validation_output.txt) | 검증 결과 |
| [aps_validation_report.md](aps_validation_report.md) | 검증 보고서 |

```r
source("aps_mrgsolve_model.R")        # 모델 함수 로드 (대화형 세션)
v <- aps_validate()                   # 65개 검증 항목 실행
shiny::runApp("aps_shiny_app.R")
```

연구·교육용이며 임상 결정에 사용하면 안 됩니다.
