# 피부근염 (Dermatomyositis, DM) — QSP 모델

> **QSP 질환 모델 라이브러리** · Claude Code Routine으로 자동 생성된 정량적 시스템 약리학(QSP) 모델입니다.
> 상위 라이브러리 → [../README.md](../README.md) · 분류: 자가면역·류마티스

[![DM QSP Model](dm_qsp_model.png)](dm_qsp_model.svg)

## 개요 (Overview)

피부근염(Dermatomyositis, DM)은 I형 인터페론(IFN) 경로와 보체계가 주도하는 근육 및 피부의 염증성 자가면역 질환으로, 성인에서 연간 발생률은 인구 100만 명당 약 5~10명입니다. 근위부 근육 약화와 특징적 피부 발진(헬리오트로프 발진, Gottron 구진)이 동반되며, 근육 미세혈관의 보체 매개 손상이 핵심 병태생리입니다. 주요 치료 표적은 IFN-α/β 신호, B세포 매개 자가항체 생성, CD8+ T세포 활성화 및 보체 경로이며, 스테로이드·IVIG·리툭시맙·JAK억제제가 대표 치료제입니다.

## 핵심 병태생리 경로 (Key Pathways)

| 경로 | 핵심 분자/기전 | 임상 결과 |
|------|----------------|-----------|
| I형 IFN 신호 | pDC 유래 IFN-α/β → MxA, IFIT 과발현 | IFN 점수 상승, 근육 손상 지속 |
| 보체 매개 혈관병증 | C3b/MAC 형성 → 근육 미세혈관 내피 손상 | 모세혈관 소실, 근섬유 허혈 |
| B세포·자가항체 | 항Jo-1, 항Mi-2, 항MDA5 자가항체 생성 | 근육·폐 섬유화 유발 |
| CD8+ T세포 침윤 | 근육 내 세포독성 T세포 → 근섬유 직접 손상 | CK 상승, 근력 저하 |
| Th17/Treg 불균형 | IL-17 과발현, Treg 감소 | 만성 염증 지속 |
| JAK-STAT 경로 | JAK1/2 → STAT1 활성화 | IFN 반응 유전자 발현 증폭 |
| TGF-β 섬유화 | 만성 염증 → TGF-β → 근육·폐 섬유화 | FVC 저하, 기능 손실 |

## 주요 약물 표적 (Drug Targets)

- **코르티코스테로이드** (프레드니솔론): 광범위 면역억제, NF-κB 경로 억제
- **IVIG** (정맥 면역글로불린): 보체 억제, Fc수용체 봉쇄, 자가항체 중화
- **메토트렉세이트(MTX)**: 엽산 길항, T세포·B세포 증식 억제
- **리툭시맙(RTX)**: 항CD20 → B세포 고갈, 자가항체 생성 억제
- **JAK억제제** (룩소리티닙, 바리시티닙): JAK1/2 억제 → IFN 신호 차단
- **하이드록시클로로퀸(HCQ)**: toll-like receptor 신호 억제, 피부 병변 개선

## 모델 구성 파일 (Model Files)

| 파일 | 설명 |
|------|------|
| [dm_qsp_model.dot](dm_qsp_model.dot) | Graphviz 기계론적 지도 소스 (약 175 노드 / 13 클러스터) |
| [dm_qsp_model.svg](dm_qsp_model.svg) | SVG 벡터 이미지 (확대 가능) |
| [dm_qsp_model.png](dm_qsp_model.png) | PNG 이미지 (150 dpi) |
| [dm_mrgsolve_model.R](dm_mrgsolve_model.R) | mrgsolve ODE 모델 (28 구획 / 7 치료 시나리오) |
| [dm_shiny_app.R](dm_shiny_app.R) | Shiny 대시보드 |
| [dm_references.md](dm_references.md) | 참고문헌 (55편, PubMed 전수 검증 완료) |

## mrgsolve 모델 (ODE Model)

- **구획 구조 (28)**: 약물 PK 15구획(프레드니솔론 경구 2구획 + 효과구획(biophase), IVIG 2구획, MTX 중심+폴리글루타메이트, 리툭시맙 2구획 + CD20 점유, 바리시티닙 경구 2구획) + PD 13구획(IFN 점수, 보체, B세포, 자가항체, 근육 손상, CK, MMT8, CDASI, FVC, Treg, Th17, CD8 활성화, 모세혈관)
- **치료 시나리오 (7)**: ① 무치료(자연 경과) ② 프레드니손 1 mg/kg/일 + 감량 ③ 프레드니손 + MTX ④ 프레드니손 + MTX + IVIG ⑤ 프레드니손 + 리툭시맙 ⑥ 프레드니손 + 바리시티닙 4 mg ⑦ 항MDA5 양성 + 프레드니손 + IVIG
- **보정 기준**: 무치료 정상상태를 활동성 성인 DM(CK 2,500 U/L · MMT-8 40/80 · CDASI 30 · IFN 점수 4배 · 모세혈관 밀도 0.55)에 고정하고, 약물 노출은 각 라벨/문헌 PK에 맞춤 (프레드니솔론 Cmax 1.0 mg/L, 바리시티닙 4 mg AUC24 0.35 mg·h/L·t½ 12.7 h, 리툭시맙 1 g Cmax 345 mg/L·t½ 21일, IVIG 2 g/kg 증가분 28 g/L)
- **⚠️ 근거 수준 주의**: v1은 존재하지 않는 "CLEAR" 바리시티닙 DM 임상시험과 "Moghadam-Kia 2022 Lancet Rheumatol" 보고를 보정 근거로 인용했습니다. 실제 DM에서의 JAK억제제 근거는 공개 라벨 연구(Kim 2021 Ann Rheum Dis, PMID 32843325; Papadopoulou 2019 Brain, PMID 30715143)뿐이며, 무작위 BARJDM 시험은 아직 설계 단계입니다. 또한 RIM 시험(Oddis 2013, PMID 23124935)은 1차 평가변수를 충족하지 못했습니다 (조기/지연 리툭시맙 간 DOI 도달 시간 차이 없음). 시나리오 ⑤·⑥은 대조시험 효과크기가 아니라 개연성 모델입니다.

## Shiny 대시보드 (Dashboard)

6개 탭으로 구성: ① 환자 프로파일(인구통계·자가항체·기저 상태), ② PK 탭(각 약물 혈중 농도 + 프레드니솔론 효과구획), ③ 면역 PD 탭(IFN 점수·보체·모세혈관·B세포·자가항체·CD20 점유·Treg/Th17/CD8), ④ 근육·피부 엔드포인트(CK·MMT8·CDASI·TIS), ⑤ 시나리오 비교(6개 치료군 24주 동시 비교), ⑥ ILD·바이오마커(FVC·근손상 지수·바이오마커 참조표·바리시티닙 용량-반응).

대시보드는 자체 ODE 사본을 두지 않고 `dm_mrgsolve_model.R`을 직접 컴파일해 사용하므로, 저장소 안에 방정식은 단 한 벌만 존재합니다. 사이드바의 환자 기저값 슬라이더는 모델 파라미터로 매핑되어 전체 궤적에 반영됩니다.

## 실행 방법 (Usage)

```r
# 전체 7개 시나리오 시뮬레이션 + 그림 5종
source("dm_mrgsolve_model.R")

# Shiny 대시보드 (반드시 dermatomyositis/ 디렉토리에서 실행)
shiny::runApp("dm_shiny_app.R")
```
```bash
# 기계론적 지도 렌더링
dot -Tsvg dm_qsp_model.dot -o dm_qsp_model.svg
```

## 참고문헌 (References)

자세한 인용은 [dm_references.md](dm_references.md) 참조 (55편, 2026-12-17 PubMed 전수 재검증).

## 검증 이력 (Validation)

| 날짜 | 버전 | 결과 |
|------|------|------|
| 2026-06-18 | v1.0 | 최초 작성 |
| 2026-12-17 | v2.0 | **FAIL → PASS**. v1은 컴파일된 적이 없었고(3개 독립 컴파일 오류), 패치 후 실행하니 무치료군이 발산했습니다(52주차 CK 6.6×10¹⁷ U/L, MMT-8 −1.8×10¹⁴). 참고문헌 55편 중 50편의 PMID가 무관한 논문을 가리켰습니다. 상세 내역: [dm_validation_report.md](dm_validation_report.md) |

---
*본 모델은 교육·연구 목적의 정성적·반정량적 QSP 모델이며, 실제 임상 의사결정에 직접 사용할 수 없습니다.*
