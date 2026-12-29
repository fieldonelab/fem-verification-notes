"""보 모달 해석(자체 유한요소)을 해석해와 맞춰 보는 시험 — CalculiX 없이 돈다."""
import numpy as np
import pytest

from femverify.modal import Beam, _roots, assemble, cantilever_mode_shape, mac, modal_analysis, tip_free_response

B = Beam()


@pytest.mark.parametrize("bc", ["cantilever", "simply_supported", "free"])
def test_frequencies_match_analytic(bc):
    f, _ = modal_analysis(B, 40, bc, 4)
    a = B.analytic_freq_hz(4, bc)
    assert np.allclose(f, a, rtol=2e-4)


def test_first_cantilever_frequency_closed_form():
    f1 = modal_analysis(B, 20, "cantilever", 1)[0][0]
    expect = 1.875104**2 / (2 * np.pi) * np.sqrt(B.E * B.I / (B.rho * B.A * B.L**4))
    assert f1 == pytest.approx(expect, rel=1e-4)


def test_convergence_from_above_and_monotone():
    """일관 질량 + 에르미트 요소는 고유진동수를 위에서 접근한다(오차 ≥ 0, 요소를 늘리면 줄어듦)."""
    a = B.analytic_freq_hz(3, "cantilever")
    errs = [np.abs(modal_analysis(B, n, "cantilever", 3)[0] / a - 1) for n in (2, 4, 8, 16)]
    for e_prev, e in zip(errs, errs[1:]):
        assert np.all(e <= e_prev + 1e-12)
    assert np.all(modal_analysis(B, 4, "cantilever", 3)[0] >= a * (1 - 1e-9))   # 위에서 접근
    assert errs[-1][0] < 1e-6


def test_free_free_has_two_rigid_body_modes():
    K, M = assemble(B, 10)
    w2 = np.sort(np.linalg.eigvals(np.linalg.solve(M, K)).real)
    assert np.allclose(w2[:2], 0, atol=1e-3 * w2[2])
    assert w2[2] > 1e3


def test_mass_normalised_and_orthogonal():
    n = 12
    f, Phi = modal_analysis(B, n, "cantilever", 4)
    K, M = assemble(B, n)
    G = Phi.T @ M @ Phi
    assert np.allclose(G, np.eye(4), atol=1e-9)
    assert np.allclose(Phi.T @ K @ Phi, np.diag((2 * np.pi * f) ** 2), rtol=1e-8, atol=1e-3)


def test_total_mass():
    K, M = assemble(B, 10)
    # 병진(w=1, θ=0) 강체 변위에 대한 질량 = ρ A L
    v = np.zeros(M.shape[0]); v[0::2] = 1.0
    assert v @ M @ v == pytest.approx(B.rho * B.A * B.L, rel=1e-12)


def test_mode_shapes_match_analytic_mac():
    n = 40
    _, Phi = modal_analysis(B, n, "cantilever", 3)
    x = np.linspace(0, B.L, n + 1)
    for k in range(3):
        assert mac(Phi[0::2, k], cantilever_mode_shape(B, k + 1, x)) > 0.9999


def test_characteristic_root_solver():
    assert np.allclose(_roots("cantilever", 3), [1.8751040687, 4.6940911330, 7.8547574382], atol=1e-8)
    assert np.allclose(_roots("free", 3), [4.7300407449, 7.8532046241, 10.9956078380], atol=1e-8)


def test_stiffer_and_heavier_scaling():
    f = modal_analysis(B, 10, "cantilever", 1)[0][0]
    assert modal_analysis(Beam(t=0.020), 10, "cantilever", 1)[0][0] == pytest.approx(2 * f, rel=1e-9)          # f ∝ t
    assert modal_analysis(Beam(rho=4 * 7850.0), 10, "cantilever", 1)[0][0] == pytest.approx(f / 2, rel=1e-9)   # f ∝ 1/√ρ
    assert modal_analysis(Beam(L=1.0), 10, "cantilever", 1)[0][0] == pytest.approx(f / 4, rel=1e-9)            # f ∝ 1/L²


def test_frf_peaks_at_natural_frequencies():
    f = np.linspace(5, 800, 20000)
    H = np.abs(tip_free_response(B, 20, f, zeta=0.005))
    peaks = f[1:-1][(H[1:-1] > H[:-2]) & (H[1:-1] > H[2:])]
    fn = B.analytic_freq_hz(3, "cantilever")
    assert np.allclose(peaks[:3], fn, rtol=5e-3)
    # 정적 처짐 근사: 낮은 주파수에서 H ≈ L³/(3EI)
    assert np.abs(tip_free_response(B, 20, np.array([0.1]))[0]) == pytest.approx(B.L**3 / (3 * B.E * B.I), rel=1e-3)
