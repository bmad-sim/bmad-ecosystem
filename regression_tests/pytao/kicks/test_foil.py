"""
Check tracking through a foil with energy loss and stripping (issue #2322).

A foil does not change the time t of a particle. Since z = beta * c * (t_ref - t), z must be scaled when the energy
loss, or the change in mass with a change in the charge state, changes beta. The reference energy must also be changed
when the mass of the reference particle changes, or else t and z will drift apart after the foil.

The lattices are written to one file in quick succession, so digested files must not be used.
"""

from __future__ import annotations

import pytest
from pytao import SubprocessTao

C_LIGHT = 2.99792458e8
ELEMENTS = ("D0", "FOIL1", "D1", "Q1", "Q2", "LC1", "D2")


def lattice(particle: str, p0c: float, foil: str, line: str = ", ".join(ELEMENTS)) -> str:
    return f"""\
no_digested
parameter[particle] = {particle}
parameter[geometry] = open
parameter[p0c] = {p0c}
beginning[beta_a] = 10
beginning[beta_b] = 10
particle_start[x] = 0.001
particle_start[px] = 0.002
particle_start[z] = 0.01
D0: drift, l = 0.5
D1: D0
D2: D0
FOIL1: foil, material_type = "Cu", scatter_method = off, {foil}
Q1: quadrupole, l = 0.3, k1 = 0.5
Q2: Q1, tracking_method = runge_kutta
LC1: lcavity, l = 0.2, voltage = 1e5, rf_frequency = 1e8
lat: line = ({line})
use, lat
"""


def start_tao(tmp_path, text: str) -> SubprocessTao:
    lattice_file = tmp_path / "lat.bmad"
    lattice_file.write_text(text)
    return SubprocessTao(lattice_file=str(lattice_file), noplot=True)


@pytest.mark.parametrize(
    ("particle", "p0c", "foil"),
    [
        pytest.param("proton", 1.4e8, "thickness = 1e-5", id="energy-loss"),
        pytest.param("proton", 1.4e8, "thickness = 5e-5, num_steps = 10", id="steps"),
        pytest.param("proton", 1.4e8, "thickness = 1e-5, x1_edge = 0.1", id="miss"),
        pytest.param("#12C+1", 3e9, "thickness = 1e-6", id="stripping"),
        pytest.param("#12C+1", 3e9, "thickness = 1e-6, final_charge = 3", id="partial-stripping"),
        pytest.param("#12C+1", 3e9, "thickness = 1e-6, x_offset = 1e-3, x_pitch = 0.1", id="misaligned"),
    ],
)
def test_z_consistent_with_time(tmp_path, particle: str, p0c: float, foil: str):
    with start_tao(tmp_path, lattice(particle, p0c, foil)) as tao:
        for name in ELEMENTS:
            orb = tao.ele_orbit(name)
            ref_time = tao.lat_list(name, "ele.ref_time")[0]  # ele_param has less precision.
            assert orb["state"] == "Alive", name
            assert orb["z"] == pytest.approx(orb["beta"] * C_LIGHT * (ref_time - orb["t"]), abs=1e-13), name


def test_reference_energy_after_stripping(tmp_path):
    """After the foil, the reference energy must be the same as in a lattice that starts with the stripped ion."""
    energy = {}
    for particle in ("#12C+1", "#12C+6"):
        with start_tao(tmp_path, lattice(particle, 3e9, "thickness = 1e-6")) as tao:
            energy[particle] = {name: tao.ele_gen_attribs(name) for name in ELEMENTS}

    assert energy["#12C+1"]["FOIL1"]["P0C"] == energy["#12C+1"]["D0"]["P0C"]
    for name in ELEMENTS[1:]:
        for param in ("E_TOT", "P0C"):
            want = energy["#12C+6"][name][param]
            assert energy["#12C+1"][name][param] == pytest.approx(want, rel=1e-12), (name, param)


def test_reference_energy_after_set_of_final_charge(tmp_path):
    with start_tao(tmp_path, lattice("#12C+1", 3e9, "thickness = 1e-6, final_charge = 3")) as tao:
        want = {name: tao.ele_gen_attribs(name)["E_TOT"] for name in ELEMENTS}
    with start_tao(tmp_path, lattice("#12C+1", 3e9, "thickness = 1e-6")) as tao:
        assert tao.ele_gen_attribs("FOIL1")["E_TOT"] != pytest.approx(want["FOIL1"], rel=1e-6)
        tao.cmd("set ele FOIL1 final_charge = 3")
        for name in ELEMENTS:
            assert tao.ele_gen_attribs(name)["E_TOT"] == pytest.approx(want[name], rel=1e-12), name


@pytest.mark.parametrize("num_steps", [1, 10])
def test_stopped_particle_is_lost(tmp_path, num_steps: int):
    foil = f"thickness = 2e-3, num_steps = {num_steps}"
    with start_tao(tmp_path, lattice("proton", 1.4e8, foil)) as tao:
        assert tao.ele_orbit("D0")["state"] == "Alive"
        assert tao.ele_orbit("FOIL1")["state"] == "Lost_Pz"
