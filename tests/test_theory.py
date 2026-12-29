import math
import numpy as np
from femverify import beam, plate


def test_beam_theory_hand_numbers():
    t = beam.theory()
    assert abs(t["I"] - 833.3333) < 1e-3
    assert abs(t["delta_eb"] - 0.190476) < 1e-6              # P L³ /(3 E I) = 1e8 / 5.25e8
    assert abs(t["kappa"] - 13 / 15.3) < 1e-12               # Cowper: 10(1+ν)/(12+11ν)
    assert abs(t["delta_shear"] - 0.0014571) < 1e-6
    assert t["sigma_x50_top"] == 30.0 and t["sigma_root_top"] == 60.0


def test_kirsch_closed_form():
    assert abs(plate.kirsch_sigma_yy(plate.A) - 3 * plate.S) < 1e-9
    assert abs(plate.kirsch_sigma_yy(2 * plate.A) - 121.875) < 1e-9     # 50 (2 + 1/4 + 3/16)
    assert abs(plate.kirsch_sigma_yy(1e6) - plate.S) < 1e-6


def test_peterson_fit_limits():
    assert abs(plate.peterson_kt_net(0.0) - 3.0) < 1e-12
    assert abs(plate.finite_width_peak() - 300.2) < 0.1


def n_nodes_of(inp):
    head = inp.split("*ELEMENT")[0].splitlines()[1:]
    return len(head)


def test_beam_inp_counts_and_load():
    inp = beam.build_inp("C3D8", 2)
    assert inp.count("\n") > 0
    lines = inp.splitlines()
    assert n_nodes_of(inp) == 21 * 3 * 3
    # 끝면 절점 9 개 × 하중 = P
    cl = [l for l in lines if l.startswith("NLOAD, 3,")][0]
    assert abs(float(cl.split(",")[-1]) * 9 + beam.P) < 1e-6
    q = beam.build_inp("C3D20", 2)
    assert "TYPE=C3D20" in q and n_nodes_of(q) == 621


def test_invalid_element_type():
    import pytest
    with pytest.raises(ValueError):
        beam.build_inp("C3D4", 2)


def test_plate_inp_load_balance_and_symmetry():
    inp, info = plate.build_inp(4)
    assert abs(info["total_load"] - plate.S * plate.THK * plate.W / 2) < 1e-6
    assert "NXSYM, 1, 1, 0." in inp and "NYSYM, 2, 2, 0." in inp
