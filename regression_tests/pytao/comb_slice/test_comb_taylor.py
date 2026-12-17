"""
Tests that beam tracking through a Taylor element does not depend on comb_ds_save (issue #2315).
A Taylor map has no length dependence, so the element must be tracked as a whole and not sliced
at comb points (otherwise the full map is applied once per slice).
"""

import shutil
from pathlib import Path

import pytest
from pytao import SubprocessTao

ROOT = Path(__file__).resolve().parent
INPUT_FILES = ("comb_taylor.bmad", "comb_taylor.init")

X_EXPECT = 0.540302e-3  # cos(kL) * x0 with x0 = 1 mm.
PX_EXPECT = -0.420735e-3  # -k sin(kL) * x0.


@pytest.fixture
def tao(tmp_path, monkeypatch):
    for name in INPUT_FILES:
        shutil.copy(ROOT / name, tmp_path / name)
    monkeypatch.chdir(tmp_path)
    with SubprocessTao(init_file="comb_taylor.init", noplot=True) as tao:
        yield tao


def centroid(tao, ix: int) -> float:
    """Model value of datum beam.centroid[ix] (beam centroid at M1)."""
    for line in tao.cmd(f"pipe data beam.centroid[{ix}]"):
        name, _type, _settable, value = line.split(";", 3)
        if name == "model_value":
            return float(value)
    raise KeyError("model_value")


@pytest.mark.parametrize("ds_save", [-1, 2.0, 1.0, 0.5, 0.1])
def test_taylor_beam_independent_of_comb(tao, ds_save):
    tao.cmd(f"set beam comb_ds_save = {ds_save}")
    x, px = centroid(tao, 1), centroid(tao, 2)
    assert x == pytest.approx(X_EXPECT, abs=1e-10)
    assert px == pytest.approx(PX_EXPECT, abs=1e-10)
