"""보 진동(모달 해석) 예제 — Euler–Bernoulli 보를 에르미트 3차 요소로 이산화해 고유진동수·모드 형상을 구하고 해석해와 비교.

교과서식(보 요소 강성·일관 질량 행렬, 예: Przemieniecki; Petyt *Introduction to Finite Element Vibration Analysis*):
    Ke = EI/h³ [[12, 6h, -12, 6h], [6h, 4h², -6h, 2h²], [-12, -6h, 12, -6h], [6h, 2h², -6h, 4h²]]
    Me = ρA h/420 [[156, 22h, 54, -13h], [22h, 4h², 13h, -3h²], [54, 13h, 156, -22h], [-13h, -3h², -22h, 4h²]]
자유도: 절점마다 (처짐 w, 회전 θ). 해석해: ω_n = (β_n L)² √(EI / (ρ A L⁴)).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# 특성 방정식의 근 β_n L (공개 교과서 값; 아래 함수가 식으로 다시 구해 시험에서 대조한다)
_BETAL = {
    "cantilever": [1.875104068711961, 4.694091132974175, 7.854757438237613, 10.995540734875467, 14.137168391046471],
    "free": [4.730040744862704, 7.853204624095838, 10.995607838001671, 14.137165491257464, 17.278759657399480],
}


@dataclass(frozen=True)
class Beam:
    L: float = 0.5          # 길이 [m]
    E: float = 210e9        # 영 계수 [Pa]
    rho: float = 7850.0     # 밀도 [kg/m³]
    b: float = 0.020        # 단면 폭 [m]
    t: float = 0.010        # 단면 두께(굽힘 방향) [m]

    @property
    def A(self) -> float:
        return self.b * self.t

    @property
    def I(self) -> float:
        return self.b * self.t**3 / 12.0

    def analytic_freq_hz(self, n: int, bc: str = "cantilever") -> np.ndarray:
        """해석해 고유진동수 [Hz] 앞 n 개(강체 모드 제외)."""
        k = np.sqrt(self.E * self.I / (self.rho * self.A * self.L**4))
        if bc == "simply_supported":
            bl = np.pi * np.arange(1, n + 1)
        else:
            bl = np.array(_BETAL[bc][:n]) if n <= 5 else _roots(bc, n)
        return bl**2 * k / (2 * np.pi)


def _roots(bc: str, n: int) -> np.ndarray:
    """특성 방정식 cos(x)cosh(x) = ∓1 의 근(점근식 + 뉴턴법)."""
    sign = 1.0 if bc == "cantilever" else -1.0   # 외팔보 cos·cosh = -1, 자유-자유 cos·cosh = +1
    out = []
    for k in range(1, n + 1):
        x = (2 * k - 1) * np.pi / 2 if bc == "cantilever" else (2 * k + 1) * np.pi / 2   # 점근식 시작값
        for _ in range(60):
            f = np.cos(x) * np.cosh(x) + sign
            df = -np.sin(x) * np.cosh(x) + np.cos(x) * np.sinh(x)
            x -= f / df
        out.append(x)
    return np.array(out)


def assemble(beam: Beam, n_el: int):
    """전체 강성·질량 행렬(자유도 2(n_el+1))."""
    h = beam.L / n_el
    EI, rA = beam.E * beam.I, beam.rho * beam.A
    ke = EI / h**3 * np.array([[12, 6*h, -12, 6*h], [6*h, 4*h*h, -6*h, 2*h*h], [-12, -6*h, 12, -6*h], [6*h, 2*h*h, -6*h, 4*h*h]])
    me = rA * h / 420 * np.array([[156, 22*h, 54, -13*h], [22*h, 4*h*h, 13*h, -3*h*h], [54, 13*h, 156, -22*h], [-13*h, -3*h*h, -22*h, 4*h*h]])
    n = 2 * (n_el + 1)
    K, M = np.zeros((n, n)), np.zeros((n, n))
    for e in range(n_el):
        s = slice(2 * e, 2 * e + 4)
        K[s, s] += ke
        M[s, s] += me
    return K, M


def fixed_dofs(n_el: int, bc: str) -> list[int]:
    last = 2 * n_el
    return {"cantilever": [0, 1], "simply_supported": [0, last], "free": []}[bc]


def modal_analysis(beam: Beam, n_el: int, bc: str = "cantilever", n_modes: int = 5):
    """일반화 고유값 문제 K φ = ω² M φ. 반환: (고유진동수 [Hz] 배열, 모드 형상 (자유도, 모드) — 질량 정규화 φᵀMφ=1).
    free 는 강체 모드(≈0 Hz) 2개를 버리고 그 뒤 n_modes 개를 돌려 준다."""
    K, M = assemble(beam, n_el)
    fixed = fixed_dofs(n_el, bc)
    free = [i for i in range(K.shape[0]) if i not in fixed]
    Kf, Mf = K[np.ix_(free, free)], M[np.ix_(free, free)]
    Lc = np.linalg.cholesky(Mf)                      # Mf = Lc Lcᵀ → 표준 고유값 문제로 바꿈(numpy 만 사용)
    Li = np.linalg.inv(Lc)
    w2, Y = np.linalg.eigh(Li @ Kf @ Li.T)
    V = Li.T @ Y                                       # φ = L⁻ᵀ y, φᵀ M φ = I
    skip = 2 if bc == "free" else 0
    w2, V = w2[skip:skip + n_modes], V[:, skip:skip + n_modes]
    full = np.zeros((K.shape[0], V.shape[1]))
    full[free] = V
    return np.sqrt(np.maximum(w2, 0)) / (2 * np.pi), full


def cantilever_mode_shape(beam: Beam, n: int, x: np.ndarray) -> np.ndarray:
    """외팔보 n 번째 모드의 해석해 형상(끝단 값 1 로 정규화)."""
    bl = _BETAL["cantilever"][n - 1]
    sigma = (np.cosh(bl) + np.cos(bl)) / (np.sinh(bl) + np.sin(bl))
    bx = bl * x / beam.L
    phi = np.cosh(bx) - np.cos(bx) - sigma * (np.sinh(bx) - np.sin(bx))
    return phi / phi[-1]


def mac(a: np.ndarray, b: np.ndarray) -> float:
    """모드 보증 기준(Modal Assurance Criterion): 1 이면 같은 형상."""
    return float((a @ b) ** 2 / ((a @ a) * (b @ b)))


def tip_free_response(beam: Beam, n_el: int, f_hz: np.ndarray, zeta: float = 0.01):
    """끝단에 단위 힘을 가했을 때 끝단 처짐의 주파수 응답(모드 중첩, 모드 감쇠비 zeta). 외팔보."""
    f, Phi = modal_analysis(beam, n_el, "cantilever", n_modes=8)
    w, wi = 2 * np.pi * np.asarray(f_hz), 2 * np.pi * f
    tip = 2 * n_el
    H = np.zeros(len(w), complex)
    for k in range(len(f)):
        H += Phi[tip, k] ** 2 / (wi[k] ** 2 - w**2 + 2j * zeta * wi[k] * w)
    return H
