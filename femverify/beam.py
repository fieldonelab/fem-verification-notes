"""외팔보: 해석해(오일러–베르누이·티모셴코)와 육면체 요소 4 종 비교.

단위 mm, N, MPa. 길이 L=100(x), 폭 b=10(y), 높이 h=10(z). x=0 면의 모든 절점 고정,
x=L 면에 −z 방향 합계 P=100 N 을 절점에 고르게 분배(정합 하중이 아니라 정역학적으로 같은 힘).
"""
from __future__ import annotations
import itertools
import numpy as np
from .frd import read_frd

L, B, H, P = 100.0, 10.0, 10.0, 100.0
E, NU = 210000.0, 0.3
ELEMENT_TYPES = ("C3D8", "C3D8R", "C3D20", "C3D20R")


def theory() -> dict:
    I = B * H**3 / 12.0
    A = B * H
    G = E / (2 * (1 + NU))
    kappa = 10 * (1 + NU) / (12 + 11 * NU)          # Cowper(1966) 직사각 단면 전단 계수
    eb = P * L**3 / (3 * E * I)
    sh = P * L / (kappa * G * A)
    return {"I": I, "kappa": kappa, "delta_eb": eb, "delta_shear": sh, "delta_timoshenko": eb + sh,
            "sigma_x50_top": P * (L - 50.0) * (H / 2) / I, "sigma_root_top": P * L * (H / 2) / I}


def build_inp(etype: str, nz: int, nx: int | None = None, ny: int | None = None) -> str:
    if etype not in ELEMENT_TYPES:
        raise ValueError(etype)
    ny = ny or nz
    nx = nx or 10 * nz
    quad = etype.startswith("C3D20")
    s = 2 if quad else 1                       # 격자 간격 배수(2 차 요소는 반 간격 절점)
    def pos(i, j, k):
        return (L * i / (s * nx), B * j / (s * ny) - B / 2, H * k / (s * nz) - H / 2)
    elems, used = [], {}
    for ex, ey, ez in itertools.product(range(nx), range(ny), range(nz)):
        i, j, k = s * ex, s * ey, s * ez
        d = s  # 요소 한 변의 격자 길이
        corner = lambda a, b_, c_: (i + a * d, j + b_ * d, k + c_ * d)
        cs = [corner(0, 0, 0), corner(1, 0, 0), corner(1, 1, 0), corner(0, 1, 0),
              corner(0, 0, 1), corner(1, 0, 1), corner(1, 1, 1), corner(0, 1, 1)]
        if quad:
            h_ = d // 2
            mid = lambda a, b_, c_: (i + a * h_, j + b_ * h_, k + c_ * h_)
            ms = [mid(1, 0, 0), mid(2, 1, 0), mid(1, 2, 0), mid(0, 1, 0), mid(1, 0, 2), mid(2, 1, 2), mid(1, 2, 2), mid(0, 1, 2),
                  mid(0, 0, 1), mid(2, 0, 1), mid(2, 2, 1), mid(0, 2, 1)]
            cs = cs + ms
        elems.append(cs)
    for conn in elems:
        for p in conn:
            used.setdefault(p, None)
    nodes = {}
    for n, p in enumerate(sorted(used), start=1):
        used[p] = n
        nodes[n] = pos(*p)
    out = ["*NODE, NSET=NALL"] + [f"{n}, {x:.6f}, {y:.6f}, {z:.6f}" for n, (x, y, z) in nodes.items()]
    out.append(f"*ELEMENT, TYPE={etype}, ELSET=EALL")
    for e, conn in enumerate(elems, start=1):
        ids = [used[p] for p in conn]
        if quad:
            out += [f"{e}, " + ", ".join(map(str, ids[:8])) + ",", ", ".join(map(str, ids[8:16])) + ",", ", ".join(map(str, ids[16:]))]
        else:
            out.append(f"{e}, " + ", ".join(map(str, ids)))
    fix = [n for n, (x, _, _) in nodes.items() if abs(x) < 1e-9]
    load = [n for n, (x, _, _) in nodes.items() if abs(x - L) < 1e-9]
    for name, ids in (("NFIX", fix), ("NLOAD", load)):
        out.append(f"*NSET, NSET={name}")
        out += [", ".join(map(str, ids[i:i + 10])) for i in range(0, len(ids), 10)]
    out += ["*MATERIAL, NAME=STEEL", "*ELASTIC", f"{E:.1f}, {NU}", "*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL",
            "*STEP", "*STATIC", "*BOUNDARY", "NFIX, 1, 3, 0.", "*CLOAD", f"NLOAD, 3, {-P / len(load):.8f}",
            "*NODE FILE", "U", "*EL FILE", "S", "*END STEP"]
    return "\n".join(out) + "\n"


def extract(frd_path) -> dict:
    """끝단 처짐(끝면 절점 평균)과 x=50 윗면 절점 σxx 평균."""
    f = read_frd(frd_path)
    u = f.block("DISP")
    s = f.block("STRESS")
    xyz_u = f.coords_for(u)
    tip = np.abs(xyz_u[:, 0] - L) < 1e-6
    defl = float(-u["D3"][tip].mean()) if "D3" in u.comps else float(-u.values[tip, 2].mean())
    xyz_s = f.coords_for(s)
    sel = (np.abs(xyz_s[:, 0] - 50.0) < 1e-6) & (np.abs(xyz_s[:, 2] - H / 2) < 1e-6)
    return {"tip_deflection": defl, "sigma_x50_top": float(s["SXX"][sel].mean()), "n_nodes": int(len(f.node_ids)), "n_elements": len(f.elements)}
