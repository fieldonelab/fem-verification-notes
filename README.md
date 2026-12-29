# fem-verification-notes (`femverify`)

[![test](https://github.com/fieldonelab/fem-verification-notes/actions/workflows/test.yml/badge.svg)](https://github.com/fieldonelab/fem-verification-notes/actions/workflows/test.yml)
[![license: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)

오픈소스 유한요소 해석기 **CalculiX** 를 **해석해**와 맞춰 보는 검증 노트입니다. 외팔보(보 이론)와 구멍 뚫린 판(Kirsch)을 요소 종류와 격자 밀도를 바꿔 풀고, 어느 설정에서 해를 믿을 수 있는지 숫자와 그림으로 남겼습니다. 입력 생성·실행·결과 읽기·시험이 모두 스크립트이고 CI 가 실제 해석기를 설치해 돌립니다.

> 필드원랩이 직접 만든 **견본**입니다. 형상·재료·하중은 임의의 교과서형 값이며 특정 제품·고객과 무관합니다.

**3줄로 재현**

```sh
pip install -e ".[dev]"
pytest -q --cov=femverify   # 시험 + 커버리지
python scripts/run_all.py   # 해석 전부 + 결과 json + 그림
```

![외팔보 수렴](figures/01_beam_convergence.png)

## 무엇을 비교했나

| 문제 | 해석해 | 모델 | 바꾼 것 |
|---|---|---|---|
| 외팔보 100×10×10 mm, 끝단 100 N, 강(E 210 GPa, ν 0.3) | 티모셴코 처짐 0.19193 mm, x=L/2 윗면 σxx 30 MPa | 3 차원 육면체 | 요소 C3D8·C3D8R·C3D20·C3D20R × 높이 방향 요소 수 1·2·4·8 |
| 구멍 뚫린 판(d=10, W=200, S=100 MPa) | Kirsch 곡선, 유한 폭 최대 응력 300.2 MPa | 1/4 평면 응력 CPS8, 정합 하중 | 구멍 1/4 호의 요소 수 2~32 |

## 결과

**외팔보 끝단 처짐(티모셴코 대비)**

| 높이 방향 요소 수 | C3D8 | C3D8R | C3D20 | C3D20R |
|---|---|---|---|---|
| 1 | −35.7 % | 불안정(모래시계 모드, +2650 %) | −2.0 % | −1.8 % |
| 2 | −13.1 % | +30.6 % | −1.0 % | −0.9 % |
| 4 | −4.2 % | +5.6 % | −0.8 % | −0.8 % |
| 8 | −1.6 % | +0.8 % | −0.7 % | −0.7 % |

- **1 차 육면체(C3D8)는 전단 잠김으로 너무 뻣뻣합니다.** 감차적분(C3D8R)은 반대로 너무 무르며, 요소 1 개는 풀이가 의미 없습니다. 굽힘이 중요한 부재는 2 차 요소(C3D20)를 쓰는 것이 낫습니다.
- 2 차 요소는 요소 1 개로도 윗면 응력이 해석해와 0.1 % 이내로 맞고, 처짐은 −0.7 % 로 수렴합니다. 남은 −0.7 % 는 **해의 오차가 아니라 기준의 차이**로 보입니다: 고정단에서 단면 변형(푸아송 수축·뒤틀림)을 모두 막은 3 차원 모델이 보 이론보다 조금 뻣뻣하기 때문입니다(높이 방향 4→8 개에서 −0.8→−0.7 % 로 거의 변하지 않는다는 것만 확인했고, 고정 조건을 바꿔 이 설명을 검증하는 시험은 하지 않았습니다).

![판 응력장](figures/04_plate_field.png)

**구멍 뚫린 판**

| 구멍 호 요소 수 | 2 | 4 | 8 | 16 | 32 | 기준 |
|---|---|---|---|---|---|---|
| 구멍 가장자리 최대 σyy [MPa] | 300.8 | 304.1 | 304.2 | 303.2 | 300.3 | 300.2(유한 폭), 300(Kirsch) |

- 모든 격자에서 기준과 **1.4 % 이내**입니다. 단, 값이 단조롭게 수렴하지 않습니다(절점 응력은 적분점 값을 외삽·평균한 것이라 요소 배치에 따라 흔들림). 이 크기의 오차는 **격자가 빽빽해졌다는 증거가 아닙니다**.
- 구멍에서 2~8 반지름 떨어진 구간에서는 Kirsch 곡선과 **0.2 % 이내**로 일치합니다(`03_plate_ligament.png`).

![판 최대 응력](figures/02_plate_peak.png)

## 보 진동(모달 해석) 예제

![보 모달 해석](figures/05_modal_beam.png)

CalculiX 없이(numpy 만) 외팔보의 고유진동수·모드 형상을 직접 만든 유한요소로 풀어 해석해와 맞춰 보는 예제입니다. 20개 요소에서 앞 3개 고유진동수가 해석해와 0.01 % 이내이고, 오차는 요소 수를 두 배로 할 때마다 약 1/16 로 줄어듭니다. 식·한계·시험은 [docs/modal.md](docs/modal.md), 코드는 `femverify/modal.py`.

## 써 보기

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install -e ".[dev]"
pytest -q                      # 27개(CalculiX 검증 15 + 모달 12). 해석해·입력 생성은 바로, ccx 가 있으면 실제로 다시 풀어 비교
python scripts/run_all.py      # 해석 전부 + results/*.json + figures/*.png
```

`ccx` 가 PATH 에 없으면 Docker 이미지 `fol-ccx`(ubuntu 24.04 + `calculix-ccx`; `FROM ubuntu:24.04` 에 `apt-get install calculix-ccx`)를 씁니다. 시험은 저장된 결과(`results/*.json`)가 해석해와 맞는지, 그리고 요소별 알려진 경향(잠김·모래시계)이 나왔는지를 확인하고, 해석기가 있으면 일부를 다시 풀어 저장 결과와 맞춰 봅니다.

## 한계 — 꼭 읽으세요

- **한 가지 재료·두 가지 형상**입니다. 이 결과가 다른 형상·요소·하중에서의 정확도를 보증하지 않습니다.
- 유한 폭 기준값은 문헌의 맞춤식(Peterson)이며 계수를 원문과 대조하지 못했습니다. 이 식 자체의 오차(1 % 안팎로 알려짐)가 위 비교에 섞여 있습니다.
- 외팔보 끝단 하중은 절점에 고르게 나눈 힘입니다(2 차 요소에서는 정합 하중이 아님). 끝단 부근 국소 응력은 믿지 않습니다.
- 응력은 절점 값(외삽·평균)이고 소성·접촉·비선형은 다루지 않습니다. 구멍 판은 1 개 격자 계열이라 불확도 평가가 아닙니다.
- 해석기 버전은 CalculiX 2.21, gmsh 5.0.0 입니다. 다른 버전에서 숫자가 조금 다를 수 있어 시험의 허용 오차를 넉넉히 잡았습니다.

## 라이선스와 벤치마킹

[docs/benchmark.md](docs/benchmark.md). 코드 [MIT](LICENSE), 그림·문서 [CC BY 4.0](LICENSE-CC-BY-4.0.md)(출처 「필드원랩 (Field One Lab)」). CalculiX(GPL-2)와 gmsh(GPL-2.0+)는 **실행만** 하며 코드를 포함하지 않습니다. `femverify/frd.py` 는 같은 작성자의 MIT 저장소 `analysis-postprocess-tools` 에서 가져왔습니다.
문의: contact@fieldonelab.com · https://fieldonelab.com
