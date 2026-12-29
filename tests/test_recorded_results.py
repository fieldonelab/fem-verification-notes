"""저장소에 둔 해석 결과(results/*.json)가 해석해와 맞는지, 요소별 알려진 경향이 나왔는지 확인한다."""
import json
from pathlib import Path
import numpy as np
from femverify import plate

R = Path(__file__).resolve().parent.parent / "results"
bm = json.loads((R / "beam.json").read_text())
pl = json.loads((R / "plate.json").read_text())
T = bm["theory"]


def err(et, nz):
    return bm["runs"][f"{et}_{nz}"]["tip_deflection"] / T["delta_timoshenko"] - 1


def test_quadratic_hex_converges_within_two_percent_of_timoshenko():
    for et in ("C3D20", "C3D20R"):
        for nz in (1, 2, 4, 8):
            assert abs(err(et, nz)) < 0.025
        assert abs(err(et, 8)) < 0.01


def test_quadratic_hex_reproduces_bending_stress_exactly():
    for et in ("C3D20", "C3D20R"):
        for nz in (1, 2, 4, 8):
            assert abs(bm["runs"][f"{et}_{nz}"]["sigma_x50_top"] / T["sigma_x50_top"] - 1) < 1e-3


def test_linear_hex_shear_locking_and_hourglass_trends():
    assert err("C3D8", 1) < -0.30 and err("C3D8", 2) < -0.10        # 너무 뻣뻣함(전단 잠김)
    assert [err("C3D8", n) for n in (1, 2, 4, 8)] == sorted(err("C3D8", n) for n in (1, 2, 4, 8))
    assert err("C3D8R", 2) > 0.20                                    # 너무 무름(모래시계 모드)
    assert abs(err("C3D8R", 8)) < 0.02


def test_plate_peak_within_two_percent_of_reference():
    for r in pl["runs"].values():
        assert abs(r["peak"] / pl["finite_width_peak"] - 1) < 0.02


def test_plate_ligament_matches_kirsch_away_from_hole():
    r = pl["runs"]["32"]
    x, s = np.array(r["x"]), np.array(r["syy"])
    m = (x > 2 * plate.A) & (x < 8 * plate.A)
    rel = s[m] / plate.kirsch_sigma_yy(x[m]) - 1
    assert np.max(np.abs(rel)) < 0.01


def test_reference_values_recorded():
    assert pl["kirsch_peak"] == 300.0 and abs(pl["finite_width_peak"] - 300.2) < 0.1
