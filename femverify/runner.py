"""ccx 실행. PATH 의 ccx 가 있으면 그것을, 없으면 Docker 이미지 fol-ccx(ubuntu + calculix-ccx)를 쓴다."""
from __future__ import annotations
import shutil
import subprocess
from pathlib import Path


def ccx_command(workdir: Path, job: str) -> list[str] | None:
    if shutil.which("ccx"):
        return ["ccx", job]
    if shutil.which("ccx_2.21"):
        return ["ccx_2.21", job]
    if shutil.which("docker"):
        r = subprocess.run(["docker", "image", "inspect", "fol-ccx"], capture_output=True)
        if r.returncode == 0:
            return ["docker", "run", "--rm", "-v", f"{workdir.resolve()}:/w", "-w", "/w", "fol-ccx", "ccx", job]
    return None


def available() -> bool:
    return ccx_command(Path("."), "x") is not None


def run_ccx(workdir: Path, job: str) -> Path:
    """workdir/job.inp 를 풀어 workdir/job.frd 를 돌려준다."""
    cmd = ccx_command(workdir, job)
    if cmd is None:
        raise RuntimeError("ccx 가 없습니다(PATH 의 ccx, 또는 Docker 이미지 fol-ccx)")
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)
    frd = workdir / f"{job}.frd"
    if r.returncode != 0 or not frd.exists():
        raise RuntimeError(f"ccx 실패({r.returncode}):\n{r.stdout[-1500:]}\n{r.stderr[-500:]}")
    return frd
