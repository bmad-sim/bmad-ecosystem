"""
Check that the octupole kick of a periodic wiggler does not depend on the number of steps (issue #2346).

bmad_standard tracks a wiggler in one step unless there are multipoles or kicks. Then the steps are those of
ds_step. Here a multipole that is too small to matter turns the steps on.

The wiggler is weak, so y hardly changes inside, and the nonlinear part of the kick is

    py = -(2/3) L k kz^2 y^3    with    k = (c B / P0c)^2 / 2,    kz = 2 pi / l_period

in a planar wiggler with kx = 0, and in both planes of a helical one.
"""

from __future__ import annotations

import math

import pytest
from pytao import SubprocessTao

C_LIGHT = 2.99792458e8
P0C = 1e9
LENGTH, L_PERIOD, B_MAX = 1.0, 0.05, 0.05
Y0 = 3e-3
SMALL = 1e-3  # Scale of the offset at which the kick is linear.

LATTICE = """\
parameter[particle] = electron
parameter[geometry] = open
parameter[p0c] = {p0c}
beginning[beta_a] = 10
beginning[beta_b] = 10
WW: wiggler, l = {length}, l_period = {l_period}, b_max = {b_max}, field_calc = {model}, ds_step = {ds_step},
    tracking_method = bmad_standard, a5 = {a5}
lat: line = (WW)
use, lat
"""


@pytest.mark.parametrize("model", ["planar_model", "helical_model"])
@pytest.mark.parametrize("a5, ds_step", [(0, 1.0), (1e-20, 1.0), (1e-20, 0.5), (1e-20, 0.05)])
def test_octupole_kick(tmp_path, model: str, a5: float, ds_step: float):
    lattice_file = tmp_path / "lat.bmad"
    lattice_file.write_text(
        LATTICE.format(p0c=P0C, length=LENGTH, l_period=L_PERIOD, b_max=B_MAX, model=model, ds_step=ds_step, a5=a5)
    )
    k = 0.5 * (C_LIGHT * B_MAX / P0C) ** 2
    want = -2 / 3 * LENGTH * k * (2 * math.pi / L_PERIOD) ** 2 * Y0**3

    with SubprocessTao(lattice_file=str(lattice_file), noplot=True) as tao:

        def kick(plane: str, offset: float) -> float:
            for p in ("x", "y"):
                tao.cmd(f"set particle_start {p} = {offset if p == plane else 0}")
            return tao.ele_orbit("WW")["p" + plane]

        for plane in ("x", "y") if model == "helical_model" else ("y",):
            got = kick(plane, Y0) - kick(plane, SMALL * Y0) / SMALL
            assert got == pytest.approx(want, rel=2e-3), f"{model} {plane} ds_step = {ds_step}"
