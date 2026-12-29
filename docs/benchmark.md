# 벤치마킹과 출처 (2026-12-29)

## 도구와 라이선스

| 대상 | 라이선스 | 이 저장소와의 관계 |
|---|---|---|
| CalculiX `ccx` 2.21 (Ubuntu 24.04 `calculix-ccx` 패키지) | GPL-2 (패키지의 `/usr/share/doc/calculix-ccx/copyright` 확인) | **해석기. 실행만 하고 코드를 가져오지 않음.** 결과 파일을 읽는 부분은 직접 작성 |
| gmsh 5.0.0 (pip) | GPL-2.0+ (예외 조항 포함) | 격자 생성(구멍 뚫린 판)에만 사용. 코드 복사 없음 |
| NumPy · Matplotlib | BSD 계열 | 계산·그림 |
| FEniCSx `dolfinx` (`FEniCS/dolfinx`) | LGPL-3.0 | 다른 오픈소스 FEM 도구로 같은 문제를 풀 수 있다는 것만 확인. 쓰지 않음 |
| PyVista (`pyvista/pyvista`) | MIT | 이 저장소 그림은 Matplotlib 로 그려 쓰지 않음 |

「CalculiX 검증 예제」 공개 저장소를 GitHub 검색(`gh search repos "calculix verification benchmark"`)에서 찾지 못했다. 해석기 배포본에 딸린 시험 입력은 참고하지 않았다.

## 해석해(공개 문헌)

- **외팔보**: 오일러–베르누이 처짐 δ = PL³/(3EI), 전단 변형 보정 δs = PL/(κGA). 직사각 단면 전단 계수 κ = 10(1+ν)/(12+11ν) (Cowper, J. Appl. Mech. 33, 1966). Timoshenko & Goodier, *Theory of Elasticity*; Timoshenko, *Strength of Materials*.
- **구멍 뚫린 판(무한 판)**: Kirsch(1898) 해. 인장 방향에 수직인 선 위 σ = (S/2)(2 + a²/x² + 3a⁴/x⁴), 구멍 가장자리 3S.
- **유한 폭 판**: Kt(순단면 기준) = 3.00 − 3.14(d/W) + 3.667(d/W)² − 1.527(d/W)³ — Peterson 의 응력 집중 계수 문헌(Pilkey, *Peterson's Stress Concentration Factors*)에 실린 맞춤식으로 알고 있다.

> 위 문헌의 판본·쪽·식 번호는 이 환경에서 원문을 열어 확인하지 못했다. 식 자체는 `tests/test_theory.py` 에서 손계산 값과 맞춰 보았다(예: 무한 판 x=2a 에서 121.875 MPa). Peterson 맞춤식의 계수는 사용 전에 원문과 대조해야 한다.
