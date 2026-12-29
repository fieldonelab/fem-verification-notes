"""ccx 가 있으면 실제로 다시 돌려 저장된 결과와 맞춰 본다(없으면 건너뜀). CI 는 apt 의 calculix-ccx 를 설치해 돌린다."""
import json
import tempfile
from pathlib import Path
import pytest
from femverify import beam, plate
from femverify.runner import available, run_ccx

pytestmark = [pytest.mark.solver, pytest.mark.skipif(not available(), reason="ccx 없음")]
R = Path(__file__).resolve().parent.parent / "results"


@pytest.mark.parametrize("et", ["C3D8", "C3D20"])
def test_beam_rerun_matches_recorded(et):
    d = Path(tempfile.mkdtemp()); (d / "b.inp").write_text(beam.build_inp(et, 2))
    got = beam.extract(run_ccx(d, "b"))
    rec = json.loads((R / "beam.json").read_text())["runs"][f"{et}_2"]
    assert got["tip_deflection"] == pytest.approx(rec["tip_deflection"], rel=0.01)


def test_plate_rerun_peak_close_to_reference():
    inp, _ = plate.build_inp(8)
    d = Path(tempfile.mkdtemp()); (d / "p.inp").write_text(inp)
    got = plate.extract(run_ccx(d, "p"))
    assert got["peak"] == pytest.approx(plate.finite_width_peak(), rel=0.03)
