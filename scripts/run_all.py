"""모든 해석을 돌려 results/*.json 과 figures/*.png 를 만든다: python scripts/run_all.py
(ccx 가 PATH 에 있거나 Docker 이미지 fol-ccx 가 있어야 한다. 결과 json 은 저장소에 두어 시험이 읽는다.)"""
import json
import tempfile
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from femverify import beam, plate
from femverify.frd import read_frd
from femverify.runner import run_ccx

ROOT = Path(__file__).resolve().parent.parent
RES, FIG = ROOT / "results", ROOT / "figures"
RES.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 130, "axes.grid": True, "grid.alpha": .3, "axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
NAVY, AMBER, GREY, RED, BLUE = "#13314D", "#E8A317", "#868C95", "#B5402F", "#4C7A9B"
NZ = [1, 2, 4, 8]


def run_beam():
    out = {"theory": beam.theory(), "runs": {}}
    for et in beam.ELEMENT_TYPES:
        for nz in NZ:
            d = Path(tempfile.mkdtemp()); (d / "b.inp").write_text(beam.build_inp(et, nz))
            out["runs"][f"{et}_{nz}"] = {"etype": et, "nz": nz, **beam.extract(run_ccx(d, "b"))}
    return out


def run_plate(keep_field=False):
    out = {"kirsch_peak": 3 * plate.S, "finite_width_peak": plate.finite_width_peak(), "runs": {}}
    field = None
    for n in (2, 4, 8, 16, 32):
        inp, info = plate.build_inp(n)
        d = Path(tempfile.mkdtemp()); (d / "p.inp").write_text(inp)
        frd = run_ccx(d, "p")
        r = plate.extract(frd)
        out["runs"][str(n)] = {"n_arc": n, "n_nodes": info["n_nodes"], "n_elements": info["n_elements"], "peak": r["peak"], "x": r["x"], "syy": r["syy"]}
        if n == 32:
            f = read_frd(frd); s = f.block("STRESS"); xy = f.coords_for(s)
            field = (xy[:, 0], xy[:, 1], s["SYY"])
    return out, field


def figures(bm, pl, field):
    th = bm["theory"]
    colors = {"C3D8": RED, "C3D8R": AMBER, "C3D20": NAVY, "C3D20R": BLUE}
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for et in beam.ELEMENT_TYPES:
        rs = [bm["runs"][f"{et}_{nz}"] for nz in NZ]
        ax[0].plot(NZ, [100 * (r["tip_deflection"] / th["delta_timoshenko"] - 1) for r in rs], "o-", color=colors[et], label=et)
        ax[1].plot(NZ, [100 * (r["sigma_x50_top"] / th["sigma_x50_top"] - 1) for r in rs], "o-", color=colors[et], label=et)
    for a, t in zip(ax, ("Tip deflection vs Timoshenko beam theory", "Surface stress at x = L/2 vs beam theory")):
        a.axhline(0, color=GREY, ls=":"); a.set_xscale("log", base=2); a.set_xticks(NZ); a.set_xticklabels(NZ)
        a.set(xlabel="elements through the height", ylabel="error [%]", title=t)
    ax[0].legend(); ax[0].set_ylim(-40, 40); ax[1].set_ylim(-40, 40)
    fig.tight_layout(); fig.savefig(FIG / "01_beam_convergence.png"); plt.close(fig)

    ns = [int(k) for k in pl["runs"]]
    peaks = [pl["runs"][str(n)]["peak"] for n in ns]
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    ax.plot(ns, peaks, "o-", color=NAVY, label="FEM (nodal, CPS8)")
    ax.axhline(pl["kirsch_peak"], color=GREY, ls="--", label=f"Kirsch (infinite plate) {pl['kirsch_peak']:.0f} MPa")
    ax.axhline(pl["finite_width_peak"], color=AMBER, ls="-", label=f"Peterson fit (d/W=0.05) {pl['finite_width_peak']:.1f} MPa")
    ax.set_xscale("log", base=2); ax.set_xticks(ns); ax.set_xticklabels(ns)
    ax.set(xlabel="elements along the quarter hole arc", ylabel="peak σyy at hole edge [MPa]", title="Plate with a hole: stress concentration (S = 100 MPa)")
    ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(FIG / "02_plate_peak.png"); plt.close(fig)

    r = pl["runs"]["32"]; x = np.array(r["x"]); xx = np.linspace(plate.A, 60, 300)
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    ax.plot(xx / plate.A, plate.kirsch_sigma_yy(xx), color=GREY, ls="--", label="Kirsch (infinite plate)")
    m = x <= 60
    ax.plot(x[m] / plate.A, np.array(r["syy"])[m], "o", color=NAVY, ms=3, label="FEM, finest mesh")
    ax.set(xlabel="distance from hole center / hole radius", ylabel="σyy along the ligament [MPa]", title="Stress decay away from the hole")
    ax.legend(); fig.tight_layout(); fig.savefig(FIG / "03_plate_ligament.png"); plt.close(fig)

    X, Y, Z = field
    tri = mtri.Triangulation(X, Y)
    # 구멍 안쪽을 가로지르는 삼각형 제거
    cx, cy = X[tri.triangles].mean(axis=1), Y[tri.triangles].mean(axis=1)
    tri.set_mask(np.hypot(cx, cy) < plate.A)
    fig, ax = plt.subplots(figsize=(6.2, 6.0))
    cs = ax.tricontourf(tri, Z, levels=np.linspace(0, 300, 16), cmap="viridis", extend="max")
    ax.set(xlim=(0, 25), ylim=(0, 25), aspect="equal", xlabel="x [mm]", ylabel="y [mm]", title="σyy near the hole (quarter model, load along y)")
    fig.colorbar(cs, label="σyy [MPa]"); ax.grid(False)
    fig.tight_layout(); fig.savefig(FIG / "04_plate_field.png"); plt.close(fig)


if __name__ == "__main__":
    bm = run_beam(); pl, field = run_plate()
    (RES / "beam.json").write_text(json.dumps(bm, indent=1))
    (RES / "plate.json").write_text(json.dumps(pl, indent=1))
    figures(bm, pl, field)
    th = bm["theory"]
    for k, v in bm["runs"].items():
        print(k, f"{v['tip_deflection']:.5f} ({100 * (v['tip_deflection'] / th['delta_timoshenko'] - 1):+.1f}%)", f"{v['sigma_x50_top']:.2f}")
    print({k: round(v["peak"], 1) for k, v in pl["runs"].items()}, pl["finite_width_peak"])
