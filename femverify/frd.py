# 필드원랩 analysis-postprocess-tools(MIT, 같은 작성자)의 apost/frd.py 를 그대로 가져온 것.
"""CalculiX 결과 파일(.frd, ASCII) 읽기. 형식 설명은 CalculiX 공개 문서(CGX 사용자 매뉴얼 「Frd file format」)를 보고 직접 구현했다.

줄 머리 기호: 모두 1열부터
    ` -1`  데이터 줄: 절점 번호(I10) + 12칸 숫자들(E12.5). 음수가 붙어 나와도 칸 폭으로 자른다.
    ` -2`  이어짐 줄(요소 연결·값이 6개를 넘을 때)
    ` -3`  블록 끝
    `    2C` 절점 좌표 블록, `    3C` 요소 블록, ` 100C` 결과 블록(머리 줄에 시간)
    ` -4  이름 성분수 형식`, ` -5  성분이름 …`  결과 블록의 이름·성분 목록
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Block:
    name: str            # 예: DISP, STRESS, TOSTRAIN, FORC
    time: float
    comps: list          # 성분 이름 (저장된 값 수에 맞춤)
    ids: np.ndarray      # 절점 번호
    values: np.ndarray   # (절점 수, 성분 수)

    def __getitem__(self, comp: str) -> np.ndarray:
        return self.values[:, self.comps.index(comp)]


@dataclass
class Frd:
    node_ids: np.ndarray
    coords: np.ndarray                      # (N, 3)
    elements: dict = field(default_factory=dict)   # 요소 번호 → (frd 요소 형식 코드, 절점 번호 목록)
    blocks: list = field(default_factory=list)

    def block(self, name: str, step: int = -1) -> Block:
        found = [b for b in self.blocks if b.name == name]
        if not found:
            raise KeyError(f"결과 블록 '{name}' 이(가) 없습니다. 있는 것: {sorted({b.name for b in self.blocks})}")
        return found[step]

    def index_of(self, ids) -> np.ndarray:
        """절점 번호 → coords 행 번호."""
        lookup = {int(n): i for i, n in enumerate(self.node_ids)}
        return np.array([lookup[int(i)] for i in ids])

    def coords_for(self, block: Block) -> np.ndarray:
        return self.coords[self.index_of(block.ids)]


_RESULT_HEAD = re.compile(r"^\s*100C\w?\s+\d+\s+([-+0-9.EeDd]+)")


def _fields(line: str, start: int, width: int = 12) -> list:
    return [float(line[i:i + width]) for i in range(start, len(line.rstrip("\n")), width) if line[i:i + width].strip()]


def read_frd(path) -> Frd:
    node_ids, coords = [], []
    elements: dict = {}
    blocks: list = []
    mode = None
    cur = None
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        if re.match(r"^\s+2C\b", ln):
            mode = "nodes"
        elif re.match(r"^\s+3C\b", ln):
            mode = "elems"
        elif _RESULT_HEAD.match(ln):
            mode = "result_head"
            cur = dict(time=float(_RESULT_HEAD.match(ln).group(1).replace("D", "E")), name=None, comps=[], ids=[], vals=[])
        elif ln.startswith(" -4") and mode in ("result_head", "result"):
            cur["name"] = ln[5:13].strip()
        elif ln.startswith(" -5") and mode in ("result_head", "result"):
            cur["comps"].append(ln[5:13].strip())
        elif ln.startswith(" -1"):
            if mode == "nodes":
                node_ids.append(int(ln[3:13])); coords.append(_fields(ln, 13)[:3])
            elif mode == "elems":
                eid, etype = int(ln[3:13]), int(ln[13:18])
                conn = []
                while i + 1 < len(lines) and lines[i + 1].startswith(" -2"):
                    i += 1
                    conn += [int(lines[i][j:j + 10]) for j in range(3, len(lines[i]), 10) if lines[i][j:j + 10].strip()]
                elements[eid] = (etype, conn)
            elif mode in ("result_head", "result"):
                mode = "result"
                vals = _fields(ln, 13)
                while i + 1 < len(lines) and lines[i + 1].startswith(" -2"):
                    i += 1
                    vals += _fields(lines[i], 3)
                cur["ids"].append(int(ln[3:13])); cur["vals"].append(vals)
        elif ln.startswith(" -3"):
            if mode == "result" and cur is not None:
                v = np.asarray(cur["vals"], dtype=float)
                comps = cur["comps"][:v.shape[1]] if v.size else cur["comps"]
                blocks.append(Block(cur["name"], cur["time"], comps, np.asarray(cur["ids"], dtype=int), v))
                cur = None
            mode = None
        i += 1
    if not node_ids:
        raise ValueError(f"{path}: 절점 좌표 블록(2C)이 없습니다 — .frd 파일이 맞는지 확인하세요")
    return Frd(np.asarray(node_ids, dtype=int), np.asarray(coords, dtype=float), elements, blocks)
