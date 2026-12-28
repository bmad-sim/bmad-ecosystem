"""
Check that the element tilt of a multipole element is used if there are skew components (issue #2348).

Each multipole is compared with the ab_multipole of the same strength, bn = KnL / n! and an = KnSL / n!, and the
same tilt. A tilt that comes from a girder must have the same effect as one of the element.

The lattices are written to one file in quick succession, so digested files must not be used.
"""

from __future__ import annotations

import pytest
from pytao import SubprocessTao

LATTICE = """\
no_digested
parameter[particle] = electron
parameter[geometry] = open
parameter[p0c] = 1e9
beginning[beta_a] = 10
beginning[beta_b] = 10
particle_start[x] = 1e-3
particle_start[y] = 2e-3
MM: {definition}
{girder}
lat: line = (MM)
use, lat
"""

# The multipole and the same as an ab_multipole
CASES = {
    "normal": ("k1l = 0.1", "b1 = 0.1"),
    "skew": ("k1sl = 0.1", "a1 = 0.1"),
    "both": ("k1l = 0.1, k1sl = 0.05", "b1 = 0.1, a1 = 0.05"),
    "skew_of_other_order": ("k1l = 0.1, k2sl = 6", "b1 = 0.1, a2 = 3"),
    "negative": ("k1l = -0.1, k1sl = -0.05, k2l = 4", "b1 = -0.1, a1 = -0.05, b2 = 2"),
}


def kick(tmp_path, definition: str, girder: str = "") -> tuple[float, float]:
    lattice_file = tmp_path / "lat.bmad"
    lattice_file.write_text(LATTICE.format(definition=definition, girder=girder))
    with SubprocessTao(lattice_file=str(lattice_file), noplot=True) as tao:
        orb = tao.ele_orbit("MM")
        return orb["px"], orb["py"]


@pytest.mark.parametrize("tilt", [0.0, 0.2, -1.4])
@pytest.mark.parametrize("case", CASES)
def test_tilt(tmp_path, case: str, tilt: float):
    multipole, ab_multipole = CASES[case]
    want = kick(tmp_path, f"ab_multipole, {ab_multipole}, tilt = {tilt}")
    assert kick(tmp_path, f"multipole, {multipole}, tilt = {tilt}") == pytest.approx(want, abs=1e-15)
    on_girder = kick(tmp_path, f"multipole, {multipole}", f"gg: girder = {{MM}}, tilt = {tilt}")
    assert on_girder == pytest.approx(want, abs=1e-15)
