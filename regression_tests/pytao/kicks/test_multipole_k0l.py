"""
Check bmad_standard tracking through a multipole element with a dipole component K0L (issue #2349).

With k0l_status = straight_reference, K0L is a dipole kick like the b0 of an ab_multipole. With bends_reference the
reference orbit bends too, so the kick is proportional to pz and z changes with the position.

The lattices are written to one file in quick succession, so digested files must not be used.
"""

from __future__ import annotations

import math

import pytest
from pytao import SubprocessTao

C_LIGHT = 2.99792458e8
X, Y, Z, PZ = 1e-3, 2e-3, 3e-4, 0.01
K0L = 0.01

LATTICE = f"""\
no_digested
parameter[particle] = electron
parameter[geometry] = open
parameter[p0c] = 1e7
beginning[beta_a] = 10
beginning[beta_b] = 10
particle_start[x] = {X}
particle_start[y] = {Y}
particle_start[z] = {Z}
particle_start[pz] = {PZ}
"""


def track(tmp_path, definition: str) -> dict:
    lattice_file = tmp_path / "lat.bmad"
    lattice_file.write_text(f"{LATTICE}\nMM: {definition}\nlat: line = (MM)\nuse, lat\n")
    with SubprocessTao(lattice_file=str(lattice_file), noplot=True) as tao:
        return tao.ele_orbit("MM")


@pytest.mark.parametrize("tilt", [0.0, 0.3])
def test_straight_reference(tmp_path, tilt: float):
    want = track(tmp_path, f"ab_multipole, b0 = {K0L}, b1 = 0.1, tilt = {tilt}")
    got = track(tmp_path, f"multipole, k0l = {K0L}, k1l = 0.1, k0l_status = straight_reference, tilt = {tilt}")
    for name in ("x", "px", "y", "py", "z", "pz"):
        assert got[name] == pytest.approx(want[name], abs=1e-15), name
    assert got["t"] == pytest.approx(want["t"], abs=1e-24)


@pytest.mark.parametrize("tilt", [0.0, 0.3])
def test_bends_reference(tmp_path, tilt: float):
    orb = track(tmp_path, f"multipole, k0l = {K0L}, k0l_status = bends_reference, tilt = {tilt}")
    c, s = math.cos(tilt), math.sin(tilt)
    assert orb["px"] == pytest.approx(K0L * c * PZ, abs=1e-15)
    assert orb["py"] == pytest.approx(K0L * s * PZ, abs=1e-15)
    assert orb["z"] == pytest.approx(Z - K0L * (c * X + s * Y), abs=1e-15)
    # The reference time is zero here.
    assert -orb["beta"] * C_LIGHT * orb["t"] == pytest.approx(orb["z"], abs=1e-15)
