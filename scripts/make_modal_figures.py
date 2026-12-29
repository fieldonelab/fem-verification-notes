"""보 모달 해석 그림: python scripts/make_modal_figures.py → figures/05_modal_*.png"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from femverify.modal import Beam, cantilever_mode_shape, modal_analysis, tip_free_response

OUT = Path(__file__).resolve().parent.parent / "figures"
plt.rcParams.update({"figure.dpi": 130, "axes.grid": True, "grid.alpha": .3, "axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
NAVY, AMBER, GREY = "#13314D", "#E8A317", "#868C95"
B = Beam()


def fig_all():
    n = 10
    f, Phi = modal_analysis(B, n, "cantilever", 3)
    fa = B.analytic_freq_hz(3, "cantilever")
    x = np.linspace(0, B.L, 400)
    xn = np.linspace(0, B.L, n + 1)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.7))
    for k, c in enumerate([NAVY, AMBER, GREY]):
        ax[0].plot(x / B.L, cantilever_mode_shape(B, k + 1, x), color=c, lw=1.4, label=f"mode {k+1}: {fa[k]:.1f} Hz (analytic)")
        s = Phi[0::2, k] / Phi[-2, k]
        ax[0].plot(xn / B.L, s, "o", color=c, ms=4)
    ax[0].set(xlabel="x / L", ylabel="mode shape (tip = 1)", title="Mode shapes (line: analytic, dots: FE x10)"); ax[0].legend(fontsize=8)
    ns = np.array([2, 3, 4, 6, 8, 12, 16, 24, 32])
    for k, c in enumerate([NAVY, AMBER, GREY]):
        e = [modal_analysis(B, int(m), "cantilever", 3)[0][k] / fa[k] - 1 for m in ns]
        ax[1].loglog(ns, np.maximum(e, 1e-12), "o-", color=c, ms=3, label=f"mode {k+1}")
    ax[1].loglog(ns, 3e-1 * (ns / 2.0) ** -4.0, "k--", lw=.8, label="slope −4")
    ax[1].set(xlabel="number of elements", ylabel="frequency error", title="Convergence (from above)"); ax[1].set_xticks([2, 4, 8, 16, 32], ["2", "4", "8", "16", "32"]); ax[1].minorticks_off(); ax[1].legend(fontsize=8)
    fr = np.linspace(5, 1300, 6000)
    H = np.abs(tip_free_response(B, 20, fr, zeta=0.005))
    ax[2].semilogy(fr, H, color=NAVY)
    for v in B.analytic_freq_hz(4, "cantilever"):
        ax[2].axvline(v, color=GREY, ls=":", lw=.8)
    ax[2].set(xlabel="frequency [Hz]", ylabel="|tip defl. / force| [m/N]", title="Tip receptance (ζ = 0.5 %)")
    ax[2].text(0.98, 0.95, "dotted: analytic fn", transform=ax[2].transAxes, ha="right", va="top", fontsize=8, color=GREY)
    fig.tight_layout(); fig.savefig(OUT / "05_modal_beam.png"); plt.close(fig)


if __name__ == "__main__":
    fig_all(); print("saved")
