"""Compiles and runs sim.c, then reads its results."""

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

import params

HERE = Path(__file__).resolve().parent

# Columns of one record, in the order of record() in sim.c
COLUMNS = [
    ("t", 1), ("w", 3), ("w_est", 3), ("A_BL", 9), ("A_BN", 9), ("A_est", 9), ("S_B", 3), ("M_gg", 3),
    ("M_srp", 3), ("M_drag", 3), ("M_mag", 3), ("dipole", 3), ("h", 1), ("valid", 1), ("det_done", 1),
    ("p3", 1), ("err", 1), ("r_N", 3),
]  # fmt: skip


def run():
    """Returns the results of the 10 orbits (a dictionary) and the map of the field strength."""
    gcc = shutil.which("gcc")
    if gcc is None:
        sys.exit("gcc was not found: install a C compiler and add it to the PATH.")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        params.write_header(tmp / "params.h")
        exe = tmp / "sim.exe"
        subprocess.run([gcc, "-O2", "-I", str(tmp), "-o", str(exe), str(HERE / "sim.c"), "-lm"], check=True)
        subprocess.run([str(exe), "run", str(tmp / "run.bin")], check=True)
        subprocess.run([str(exe), "grid", str(tmp / "grid.bin")], check=True)
        data = np.fromfile(tmp / "run.bin", np.float32).reshape(-1, sum(k for _, k in COLUMNS)).astype(float)
        field = np.fromfile(tmp / "grid.bin", np.float32).reshape(181, 361)

    out, i = {}, 0
    for name, k in COLUMNS:
        block = data[:, i : i + k]
        out[name] = block[:, 0] if k == 1 else block.reshape(-1, 3, 3) if k == 9 else block
        i += k
    out["rate_err"] = np.linalg.norm(out["w"] - out["A_BL"] @ params.w_L, axis=1)  # [rad/s] with respect to LVLH
    out["t_det"] = out["t"][np.argmax(out["det_done"] > 0.5)]  # [s] end of detumbling
    out["t_p3"] = out["t"][np.argmax(out["p3"] > 0.5)] + 1  # [s] start of targeting (one step after the flag)
    return out, field
