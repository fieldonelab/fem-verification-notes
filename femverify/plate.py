"""구멍 뚫린 판의 인장: Kirsch 해석해(무한 판)·Heywood/Peterson 유한 폭 식과 비교.

1/4 모델(평면 응력, CPS8). 구멍 반지름 a, 반폭 W/2, 반높이 Hh, 구멍 중심이 원점.
하중은 위 변(y=Hh)에 S(MPa)의 균일 인장 — 정합 절점 하중은 *DLOAD 로 준다. 대칭: x=0 에서 ux=0, y=0 에서 uy=0.
"""
from __future__ import annotations
import math
import numpy as np
from .frd import read_frd

A, W, HH, THK = 5.0, 200.0, 200.0, 1.0        # mm. 구멍 지름 d=10, d/W=0.05
S = 100.0                                      # MPa(총단면 기준 공칭 응력)
E, NU = 210000.0, 0.3


def kirsch_sigma_yy(x, a=A, s=S):
    """무한 판, y 방향 단축 인장 s, 구멍 가장자리의 가로선(y=0, x≥a)의 σyy.
    σyy(x) = s/2 · (2 + a²/x² + 3a⁴/x⁴).  x=a 에서 3s."""
    x = np.asarray(x, float)
    return s / 2 * (2 + a**2 / x**2 + 3 * a**4 / x**4)


def peterson_kt_net(d_over_w: float) -> float:
    """유한 폭 판 중앙 구멍 인장, 순단면 기준: Kt = 3.00 − 3.14(d/W) + 3.667(d/W)² − 1.527(d/W)³ (Peterson 의 맞춤식)."""
    r = d_over_w
    return 3.00 - 3.14 * r + 3.667 * r**2 - 1.527 * r**3


def finite_width_peak(a=A, w=W, s=S) -> float:
    """총단면 공칭 응력 s 에 대한 최대 응력 = Kt_net · s/(1 − d/W)."""
    r = 2 * a / w
    return peterson_kt_net(r) * s / (1 - r)


def build_mesh(n_arc: int, lc_far: float = 25.0):
    """gmsh 로 4 변형 2 차(8 절점) 요소 격자를 만든다. n_arc: 구멍 1/4 호의 요소 수."""
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("plate")
    occ = gmsh.model.occ
    rect = occ.addRectangle(0, 0, 0, W / 2, HH)
    disk = occ.addDisk(0, 0, 0, A, A)
    out, _ = occ.cut([(2, rect)], [(2, disk)])
    occ.synchronize()
    lc_hole = (math.pi / 2 * A) / n_arc
    f = gmsh.model.mesh.field
    f.add("Distance", 1)
    curves = [c[1] for c in gmsh.model.getEntities(1) if _is_arc(c[1])]
    assert curves, '구멍 호를 찾지 못함'
    f.setNumbers(1, "CurvesList", curves); f.setNumber(1, "Sampling", 200)
    f.add("Threshold", 2)
    f.setNumber(2, "InField", 1); f.setNumber(2, "SizeMin", lc_hole); f.setNumber(2, "SizeMax", lc_far)
    f.setNumber(2, "DistMin", A * 0.3); f.setNumber(2, "DistMax", W / 2)
    f.setAsBackgroundMesh(2)
    gmsh.option.setNumber("Mesh.MeshSizeMin", lc_hole * 0.5); gmsh.option.setNumber("Mesh.MeshSizeMax", lc_far)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0); gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.RecombineAll", 1); gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 2)
    gmsh.option.setNumber("Mesh.ElementOrder", 2); gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
    gmsh.model.mesh.generate(2)
    ntags, coords, _ = gmsh.model.mesh.getNodes()
    coords = np.asarray(coords).reshape(-1, 3)
    types, etags, enodes = gmsh.model.mesh.getElements(2)
    quads, tris = [], []
    for t, nt in zip(types, enodes):
        if t == 16:
            quads = np.asarray(nt, int).reshape(-1, 8)
        elif t == 9:
            tris = np.asarray(nt, int).reshape(-1, 6)
    gmsh.finalize()
    return dict(zip(map(int, ntags), map(tuple, coords[:, :2]))), quads, tris


def _is_arc(tag):
    import gmsh
    x0, y0, _, x1, y1, _ = gmsh.model.getBoundingBox(1, tag)
    return max(x1, y1) <= A + 1e-6       # 구멍 호만 반지름 A 안에 들어간다


def build_inp(n_arc: int) -> tuple[str, dict]:
    nodes, quads, tris = build_mesh(n_arc)
    used = sorted({n for q in quads for n in q} | {n for t in tris for n in t})
    ren = {n: i for i, n in enumerate(used, start=1)}
    out = ["*NODE, NSET=NALL"] + [f"{ren[n]}, {nodes[n][0]:.8f}, {nodes[n][1]:.8f}, 0." for n in used]
    top_edges = []
    def write(eltype, arr, start, name):
        out.append(f"*ELEMENT, TYPE={eltype}, ELSET={name}")
        for k, conn in enumerate(arr, start=start):
            ids = [ren[n] for n in conn]
            out.append(f"{k}, " + ", ".join(map(str, ids[:8 if eltype == 'CPS8' else 6])))
    ne = 0
    if len(quads):
        write("CPS8", quads, 1, "EQ"); ne = len(quads)
    if len(tris):
        write("CPS6", tris, ne + 1, "ET")
    allsets = ["EQ"] if len(quads) and not len(tris) else (["ET"] if len(tris) and not len(quads) else ["EQ", "ET"])
    out.append("*ELSET, ELSET=EALL"); out += [", ".join(allsets)]
    pos = {ren[n]: nodes[n] for n in used}
    xs = [n for n, (x, y) in pos.items() if abs(x) < 1e-9]
    ys = [n for n, (x, y) in pos.items() if abs(y) < 1e-9]
    top = [n for n, (x, y) in pos.items() if abs(y - HH) < 1e-9]
    for name, ids in (("NXSYM", xs), ("NYSYM", ys), ("NTOP", top)):
        out.append(f"*NSET, NSET={name}"); out += [", ".join(map(str, ids[i:i + 10])) for i in range(0, len(ids), 10)]
    # 위 변의 균일 인장을 정합 절점 하중으로: 8 절점 요소 변은 (1/6, 4/6, 1/6) × 변 길이 × S × 두께
    topn = sorted(top, key=lambda n: pos[n][0])
    cload = {n: 0.0 for n in topn}
    # 변 단위로 나눈다: 이웃한 세 절점 (모서리-중간-모서리) 묶음
    corner_set = set()
    conns = list(quads) + list(tris)
    for conn in conns:
        ids = [ren[n] for n in conn]
        ncorner = 4 if len(conn) == 8 else 3
        for k in range(ncorner):
            a_, b_, m_ = ids[k], ids[(k + 1) % ncorner], ids[ncorner + k]
            if a_ in cload and b_ in cload and m_ in cload:
                length = abs(pos[a_][0] - pos[b_][0])
                f = S * THK * length
                cload[a_] += f / 6; cload[b_] += f / 6; cload[m_] += 4 * f / 6
    out += ["*MATERIAL, NAME=STEEL", "*ELASTIC", f"{E:.1f}, {NU}", f"*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL", f"{THK}",
            "*STEP", "*STATIC", "*BOUNDARY", "NXSYM, 1, 1, 0.", "NYSYM, 2, 2, 0.", "*CLOAD"]
    out += [f"{n}, 2, {v:.8f}" for n, v in cload.items()]
    out += ["*NODE FILE", "U", "*EL FILE", "S", "*END STEP"]
    info = {"n_nodes": len(used), "n_elements": len(conns), "total_load": sum(cload.values())}
    return "\n".join(out) + "\n", info


def extract(frd_path) -> dict:
    f = read_frd(frd_path)
    s = f.block("STRESS")
    xyz = f.coords_for(s)
    line = np.abs(xyz[:, 1]) < 1e-9
    order = np.argsort(xyz[line, 0])
    x = xyz[line, 0][order]; syy = s["SYY"][line][order]
    return {"x": x.tolist(), "syy": syy.tolist(), "peak": float(syy[0]), "n_nodes": int(len(f.node_ids))}
