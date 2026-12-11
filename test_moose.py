#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""What can be checked about this package, with and without MOOSE in the room.

Without it: the input files each analysis writes, the CSV readers, that a
machine with no MOOSE is told what to do, the measurements each analysis
reports, and which of its findings name a `limit`. With it -- in this package's
image, or on a workstation with MOOSE, gmsh and build123d -- the example
cantilever is analysed three ways and compared with its closed forms, the
example pipe's flow is checked for what its measurements must agree on, and a
solve stopped short is checked to come back as a finding.

Run with `pytest` from this directory, beside an installed `partcad` (for the
sandbox helpers the scripts import; see `conftest.py`).
"""

import math
import os
import sys

import pytest

support = pytest.importorskip("cae_support", reason="needs a partcad with wrappers/cae_support.py")

import cfd_moose  # noqa: E402
import dynamic_moose  # noqa: E402
import fea_moose  # noqa: E402
import moose_common as moose  # noqa: E402
import thermal_moose  # noqa: E402


def test_a_machine_with_no_moose_is_told_what_to_install(monkeypatch):
    monkeypatch.delenv(moose.EXECUTABLE_ENV, raising=False)
    monkeypatch.setattr(moose.shutil, "which", lambda _name: None)
    monkeypatch.setattr(moose, "DIRECTORIES", ())
    monkeypatch.setattr(moose.sys, "prefix", "/nonexistent")
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    with pytest.raises(support.ToolMissing) as raised:
        moose.find_moose()
    message = str(raised.value)
    assert "dockerImage:" in message
    assert "conda.software.inl.gov" in message
    assert moose.EXECUTABLE_ENV in message


def test_the_tables_are_read_by_column(tmp_path):
    (tmp_path / "case_out.csv").write_text("time,hottest,coldest\n0,0,0\n1,40,20\n")
    (tmp_path / "case_out_nodes_0001.csv").write_text("id,x,y,z,T\n0,0,0,0,20\n1,0.1,0,0,40\n")
    assert moose.postprocessors(str(tmp_path)) == {"time": 1.0, "hottest": 40.0, "coldest": 20.0}
    assert moose.vector(str(tmp_path), "nodes")[1]["T"] == 40.0


def test_a_load_is_a_traction_along_minus_z():
    text = fea_moose._input({"self_weight": False}, {"fix0": [1]}, {"load0": [2]}, [{"load": 100.0, "area": 100.0}], 2)
    assert "value = -1000000" in text
    assert "boundary = 'fix0'" in text
    assert "order = SECOND" in text
    # No gravity: every component of it nought.
    assert "[weight_z]\n    type = Gravity\n    variable = disp_z\n    value = 0\n" in text


def test_a_load_with_a_direction_is_a_traction_along_it():
    text = fea_moose._input(
        {"self_weight": False},
        {"fix0": [1]},
        {"load0": [2]},
        [{"load": 5.0, "force": [3.0, 0.0, -4.0], "area": 1.0}],
        2,
    )
    # 3 N and -4 N over 1 mm^2; nothing along Y, so no condition on it.
    assert "[pull_load0_x]\n    type = NeumannBC\n    variable = disp_x\n    value = 3000000\n" in text
    assert "[pull_load0_z]\n    type = NeumannBC\n    variable = disp_z\n    value = -4000000\n" in text
    assert "pull_load0_y" not in text


def test_the_part_is_weighed_under_the_gravity_it_states():
    text = fea_moose._input({"gravity": [0.0, -8.0, -6.0]}, {"fix0": [1]}, {}, [], 2)
    assert "variable = disp_y\n    value = -8\n" in text and "variable = disp_z\n    value = -6\n" in text
    text = fea_moose._input({}, {"fix0": [1]}, {}, [], 2)
    assert "variable = disp_z\n    value = -9.81\n" in text


def test_the_fea_file_type_says_it_reads_a_direction_and_a_gravity():
    import yaml

    with open(os.path.join(os.path.dirname(__file__), "partcad.yaml"), encoding="utf-8") as f:
        declared = yaml.safe_load(f)["cae"]["fea"]
    assert sorted(declared["reads"]) == ["force", "gravity"]


def test_the_modal_problem_tags_the_mass_for_the_eigen_side():
    text = dynamic_moose._input({"density": 7850}, {"fix0": [1]}, 4, 2)
    assert "extra_vector_tags = 'eigen'" in text and "coefficient = -7850" in text
    assert "n_eigen_pairs = 4" in text
    assert "EigenDirichletBC" in text


def test_heat_is_a_flux_and_convection_meets_the_ambient():
    text = thermal_moose._input(
        {"ambient_temperature": 25.0},
        2,
        [("temperature0", {"temperature": 20.0})],
        [("heat0", {"heat": 1.0, "area": 100.0})],
        [("convection0", {"convection": 10.0})],
    )
    assert "value = 20" in text
    assert "value = 10000" in text
    assert "coefficient = 10" in text and "T_infinity = 25" in text


def test_a_flow_through_an_axis_aligned_face_is_held_normal_to_it():
    assert cfd_moose._normal_only({"faces": [{"normal": [0, 0, -1]}]}) == "0 0 NA"
    assert cfd_moose._normal_only({"faces": [{"normal": [0.6, 0.8, 0]}]}) is None
    assert cfd_moose._normal_only({"faces": []}) is None


def test_nothing_held_is_said_rather_than_solved():
    for module in (fea_moose, dynamic_moose):
        result = module.process("/nonexistent.glb", {"boundary": []})
        assert result["success"] is False and "holds nothing" in result["exception"]


def _here():
    try:
        moose.find_moose()
        return True
    except support.ToolMissing:
        return False


needs_moose = pytest.mark.skipif(not _here(), reason="needs MOOSE")


def _cantilever(analysis, **changes):
    build123d = pytest.importorskip("build123d")
    pytest.importorskip("gmsh")
    root = {"port": "root", "location": [[-50, 0, 0], [0, 0, 1], 0]}
    tip = {"port": "tip", "location": [[50, 0, 0], [0, 0, 1], 0]}
    boundary = {
        "fea": [dict(root, fix=True, load=0.0), dict(tip, fix=False, load=100.0)],
        "dynamic": [dict(root, fix=True)],
        "thermal": [
            dict(root, temperature=20.0, heat=None, convection=None),
            dict(tip, temperature=None, heat=1.0, convection=None),
        ],
    }[analysis]
    request = {
        "analysis": analysis,
        "wrapped": build123d.Box(100, 10, 10).wrapped,
        "boundary": boundary,
        "youngs_modulus": 2.0e11,
        "poissons_ratio": 0.3,
        "density": 7850,
        "self_weight": False,
        "mesh_size": 0.03,
        "mesh_order": 2,
        "conductivity": 50.0,
        "modes": 2,
    }
    request.update(changes)
    assert support.prepare(request) == []
    return request


def _said(result):
    """The summary of a run that went fine is a note, which PartCAD logs as INFO, and nothing is a warning."""
    assert not result.get("warnings"), result.get("warnings")
    assert len(result["notes"]) == 1
    return result["notes"][0]


@needs_moose
def test_the_cantilever_deflects_as_a_beam(tmp_path):
    result = fea_moose.process(str(tmp_path / "c.glb"), _cantilever("fea"))
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    assert sorted(measured) == ["peak_displacement", "peak_von_mises", "reaction"]
    assert all(type(value) is float for value in measured.values())
    assert measured["peak_displacement"] == pytest.approx(0.2016, rel=0.01)
    # The bending stress at the root, M*c/I = 100 N * 0.1 m * 0.005 m / (0.01^4/12 m^4) = 60 MPa, give or take
    # what the clamp adds and the nodes miss.
    assert measured["peak_von_mises"] == pytest.approx(60.0, rel=0.1)
    # Weightless, the clamp holds the bar with exactly the 100 N it carries, whatever the mesh: equilibrium.
    assert measured["reaction"] == pytest.approx(100.0, rel=1e-6)
    # The summary says the same numbers.
    line = _said(result)
    assert "%.4g MPa" % measured["peak_von_mises"] in line
    assert "%.4g mm" % measured["peak_displacement"] in line


@needs_moose
def test_the_cantilever_is_held_with_its_load_and_its_weight(tmp_path):
    """Under gravity the clamp holds the bar's weight too -- including the share that lands on the clamped nodes."""
    result = fea_moose.process(str(tmp_path / "c.glb"), _cantilever("fea", self_weight=True))
    assert result["success"], result.get("exception")
    weight = 7850 * (0.1 * 0.01 * 0.01) * 9.81
    assert result["measurements"]["reaction"] == pytest.approx(100.0 + weight, rel=1e-6)


@needs_moose
def test_a_node_two_fixed_ports_share_is_held_once(tmp_path):
    """Two ports on the one clamped face: every held node is on both boundaries, and the load is still 100 N.

    MOOSE lists such a node once per boundary, and its own NodalSum over both
    adds it twice -- which is what this would read, 200 N, if '_reaction' did
    not sum by node.
    """
    root = {"port": "root", "location": [[-50, 0, 0], [0, 0, 1], 0], "fix": True, "load": 0.0}
    tip = {"port": "tip", "location": [[50, 0, 0], [0, 0, 1], 0], "fix": False, "load": 100.0}
    request = _cantilever("fea", boundary=[root, dict(root, port="again"), tip])
    result = fea_moose.process(str(tmp_path / "c.glb"), request)
    assert result["success"], result.get("exception")
    assert result["measurements"]["reaction"] == pytest.approx(100.0, rel=1e-6)


@needs_moose
def test_the_cantilever_rings_as_a_beam(tmp_path):
    result = dynamic_moose.process(str(tmp_path / "c.glb"), _cantilever("dynamic", modes=4))
    assert result["success"], result.get("exception")
    assert result["findings"] == []
    measured = result["measurements"]
    assert sorted(measured) == ["first_frequency", "frequencies"]
    frequencies = measured["frequencies"]
    assert len(frequencies) == 4 and frequencies == sorted(frequencies)
    assert all(type(value) is float for value in frequencies)
    assert measured["first_frequency"] == frequencies[0]
    expected = 1.875104**2 / (2 * math.pi * 0.1**2) * math.sqrt(2.0e11 * 0.01**4 / 12 / (7850 * 1e-4))
    assert measured["first_frequency"] == pytest.approx(expected, rel=0.01)
    # The square section bends the same way in both planes: the first two are a pair.
    assert frequencies[1] == pytest.approx(frequencies[0], rel=1e-3)
    assert _said(result).startswith("Natural frequencies %.5g, " % frequencies[0])


@needs_moose
def test_the_cantilever_warms_as_a_rod(tmp_path):
    result = thermal_moose.process(str(tmp_path / "c.glb"), _cantilever("thermal"))
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    assert sorted(measured) == ["min_temperature", "peak_temperature"]
    assert all(type(value) is float for value in measured.values())
    # Celsius, as the root is held: P*L/(k*A) = 1 W * 0.1 m / (50 W/(m*K) * 1e-4 m^2) = 20 K over the 20 C root.
    assert measured["peak_temperature"] == pytest.approx(40.0, rel=1e-3)
    assert measured["min_temperature"] == pytest.approx(20.0, abs=1e-6)
    assert measured["peak_temperature"] >= measured["min_temperature"]
    assert _said(result).startswith("Temperature from %.4g C to %.4g C" % (20.0, measured["peak_temperature"]))


def _pipe(**changes):
    """The example's pipe: oil through a 10 mm bore 100 mm long, driven by 5 mN -- coarser, for a test."""
    build123d = pytest.importorskip("build123d")
    pytest.importorskip("gmsh")
    inlet = {"port": "inlet", "location": [[0, 0, -50], [0, 0, 1], 0]}
    outlet = {"port": "outlet", "location": [[0, 0, 50], [0, 0, 1], 0]}
    request = {
        "analysis": "cfd",
        "wrapped": build123d.Cylinder(5, 100).wrapped,
        "boundary": [dict(inlet, load=0.005, outlet=None), dict(outlet, load=0.0, outlet=True)],
        "density": 900.0,
        "viscosity": 0.1,
        "mesh_size": 0.02,
        "iterations": 30,
    }
    request.update(changes)
    assert support.prepare(request) == []
    return request


@needs_moose
def test_the_pipe_flows_as_its_measurements_say(tmp_path):
    request = _pipe()
    result = cfd_moose.process(str(tmp_path / "p.glb"), request)
    assert result["success"], result.get("exception")
    assert result["findings"] == []
    measured = result["measurements"]
    assert sorted(measured) == ["flow_rate", "mean_speed", "peak_speed", "pressure_drop", "reynolds"]
    assert all(type(value) is float for value in measured.values())
    area = request["boundary"][1]["area"] * 1e-6
    driving = 0.005 / (request["boundary"][0]["area"] * 1e-6)
    # Hagen-Poiseuille, pi R^4 dp / (8 mu L), within what a mesh this coarse allows.
    assert measured["flow_rate"] == pytest.approx(math.pi * 0.005**4 * driving / (8 * 0.1 * 0.1), rel=0.05)
    assert measured["mean_speed"] == pytest.approx(measured["flow_rate"] / area, rel=1e-9)
    assert measured["peak_speed"] > measured["mean_speed"] > 0
    assert measured["pressure_drop"] == pytest.approx(driving, rel=1e-6)
    assert measured["reynolds"] == pytest.approx(900.0 * measured["mean_speed"] * math.sqrt(4 * area / math.pi) / 0.1)
    assert _said(result).startswith("Flow rate %.4g m^3/s" % measured["flow_rate"])


# A solve that stops short


@needs_moose
def test_a_flow_newton_did_not_settle_is_a_finding_and_still_measured(tmp_path):
    """MOOSE exits 1 for it, as for an error; it comes back as an answer that cannot be trusted, not as a failure."""
    result = cfd_moose.process(str(tmp_path / "p.glb"), _pipe(iterations=2))
    assert result["success"], result.get("exception")
    [finding] = result["findings"]
    assert "did not converge" in finding["message"] and "DIVERGED_MAX_IT" in finding["message"]
    assert "limit" not in finding
    # Where it stopped, two Newton steps in: a flow, if not the one.
    assert result["measurements"]["flow_rate"] > 0
    assert os.path.getsize(tmp_path / "p.glb") > 0


def _unreachable(monkeypatch):
    """One Newton step and tolerances no residual meets: a linear solve that is right, and said not to converge."""
    monkeypatch.setattr(
        moose, "DIRECT", moose.DIRECT + "  nl_max_its = 1\n  nl_rel_tol = 1e-300\n  nl_abs_tol = 1e-300\n"
    )


@needs_moose
def test_a_conduction_that_did_not_converge_is_a_finding_with_where_it_stopped(tmp_path, monkeypatch):
    _unreachable(monkeypatch)
    result = thermal_moose.process(str(tmp_path / "c.glb"), _cantilever("thermal"))
    assert result["success"], result.get("exception")
    [finding] = result["findings"]
    assert "did not converge" in finding["message"] and "limit" not in finding
    # The iterate it stopped on, not the initial guess: the one step a linear problem needs was taken.
    assert result["measurements"]["peak_temperature"] == pytest.approx(40.0, rel=1e-3)


@needs_moose
def test_a_stress_that_did_not_converge_is_a_finding_and_measures_nothing(tmp_path, monkeypatch):
    _unreachable(monkeypatch)
    result = fea_moose.process(str(tmp_path / "c.glb"), _cantilever("fea"))
    assert result["success"], result.get("exception")
    [finding] = result["findings"]
    assert "did not converge" in finding["message"] and "limit" not in finding
    assert result["measurements"] == {}
    assert os.path.getsize(tmp_path / "c.glb") > 0


@needs_moose
def test_an_eigensolve_that_found_too_few_modes_says_so(tmp_path, monkeypatch):
    """SLEPc stopped after one pass prints "Solve Converged!" over however few modes converged in it."""
    written = dynamic_moose._input

    def capped(*arguments):
        return written(*arguments).replace("  eigen_tol = 1e-9\n", "  eigen_tol = 1e-16\n  eigen_max_its = 1\n")

    monkeypatch.setattr(dynamic_moose, "_input", capped)
    result = dynamic_moose.process(str(tmp_path / "c.glb"), _cantilever("dynamic", modes=6))
    assert result["success"], result.get("exception")
    frequencies = result["measurements"]["frequencies"]
    assert 0 < len(frequencies) < 6
    [finding] = result["findings"]
    assert "of the 6 modes" in finding["message"] and "limit" not in finding


# What the colours stand for


def test_the_allowable_is_the_yield_strength_over_the_safety_factor():
    assert fea_moose._allowable({"yield_strength": 3.0e8, "safety_factor": 2.0}) == pytest.approx(1.5e8)
    assert fea_moose._allowable({}) == pytest.approx(2.5e8 / 1.5)


def test_by_default_the_colours_run_to_the_runs_own_peak():
    """The picture this implementation has always drawn."""
    assert fea_moose._top({"yield_strength": 5.0e7}) is None
    assert fea_moose._top({"yield_strength": 5.0e7, "scale_to_allowable": "false"}) is None


@pytest.mark.parametrize("flag", [True, "true", "yes", 1])
def test_scaled_to_the_allowable_the_top_of_the_ramp_is_the_allowable(flag):
    request = {"yield_strength": 5.0e7, "safety_factor": 1.25, "scale_to_allowable": flag}
    assert fea_moose._top(request) == pytest.approx(4.0e7)


def test_the_scale_is_declared_off_so_the_picture_does_not_change_under_anyone():
    import yaml

    config = yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml")))
    assert config["cae"]["fea"]["scale_to_allowable"] is False


def test_the_summary_gives_the_peak_as_a_share_of_the_allowable():
    line = fea_moose._summary(1.0e8, 0.5, 1234, {"yield_strength": 3.0e8, "safety_factor": 1.5})
    assert "50% of the allowable 200 MPa" in line
    assert "1234 elements" in line


def test_a_yield_strength_of_nought_is_said_rather_than_divided_by():
    """The summary is said after the solve: a ZeroDivisionError there would lose the run."""
    line = fea_moose._summary(1.0e8, 0.5, 1234, {"yield_strength": 0})
    assert "not positive" in line
    # Nothing to scale the colours against: the run's own peak, not one colour.
    assert fea_moose._top({"yield_strength": 0, "scale_to_allowable": True}) is None


# What a part's 'validation:' reads


def test_the_stress_measurements_are_partcads_names_in_partcads_units():
    """N, mm and MPa: the stress leaves the Pa the input works in, and the reaction is a magnitude."""
    measured = fea_moose._measurements(5.83e7, 0.1655, [3.0, 0.0, -4.0])
    assert measured == {
        "peak_von_mises": pytest.approx(58.3),
        "peak_displacement": pytest.approx(0.1655),
        "reaction": pytest.approx(5.0),
    }
    assert all(type(value) is float for value in measured.values())
    # No table of the held nodes is no reaction, rather than a reaction of nought.
    assert sorted(fea_moose._measurements(5.83e7, 0.1655, None)) == ["peak_displacement", "peak_von_mises"]


# What MOOSE samples of the residuals over 'fix0 fix1' when the two share nodes 1 and 2: a row per node per
# boundary, so those two come twice. Held, the bar is pulled by (4, 0, -10) N, which they balance.
HELD = [
    {"id": 0, "x": 0.0, "y": 0.0, "z": 0.0, "force_x": -0.5, "force_y": 0.25, "force_z": 1.5},
    {"id": 1, "x": 0.0, "y": 0.0, "z": 0.0, "force_x": -1.5, "force_y": -0.25, "force_z": 3.5},
    {"id": 2, "x": 0.0, "y": 0.0, "z": 0.0, "force_x": -1.5, "force_y": 0.5, "force_z": 3.5},
    {"id": 1, "x": 0.0, "y": 0.0, "z": 0.0, "force_x": -1.5, "force_y": -0.25, "force_z": 3.5},
    {"id": 2, "x": 0.0, "y": 0.0, "z": 0.0, "force_x": -1.5, "force_y": 0.5, "force_z": 3.5},
    {"id": 3, "x": 0.0, "y": 0.0, "z": 0.0, "force_x": -0.5, "force_y": -0.5, "force_z": 1.5},
]


def test_the_reaction_is_summed_once_per_held_node():
    assert fea_moose._reaction(HELD) == pytest.approx([-4.0, 0.0, 10.0])
    # A table with nothing in it is no reaction.
    assert fea_moose._reaction([]) is None


def test_the_residuals_are_saved_where_the_reaction_is_read_from():
    text = fea_moose._input(
        {"self_weight": True}, {"fix0": [1], "fix1": [2]}, {"load0": [3]}, [{"load": 10.0, "area": 1.0}], 2
    )
    # Every contribution to the residual at a node: the stress, the weight and the load, per direction.
    assert "save_in = 'force_x force_y force_z'" in text
    assert "[weight_z]\n    type = Gravity\n    variable = disp_z\n    value = -9.81\n    save_in = force_z\n" in text
    assert "boundary = 'load0'\n    save_in = force_z\n" in text
    # Of the displacements' own kind, which MOOSE requires of a variable saved into.
    assert "[force_x]\n    order = SECOND\n" in text
    # Sampled over every fixed boundary, for '_reaction' to sum.
    assert "variable = 'force_x force_y force_z'\n    boundary = 'fix0 fix1'\n" in text


def test_the_frequencies_are_sorted_lowest_first():
    squares = [(2 * math.pi * frequency) ** 2 for frequency in (300.0, 100.0, 200.0)]
    assert dynamic_moose._frequencies(squares, 6) == pytest.approx([100.0, 200.0, 300.0])
    # As many as were asked for, the lowest of them; round-off below nought is a frequency of nought.
    assert dynamic_moose._frequencies(squares + [-1e-3], 2) == pytest.approx([0.0, 100.0])
    measured = dynamic_moose._measurements([100.0, 200.0])
    assert measured == {"first_frequency": 100.0, "frequencies": [100.0, 200.0]}
    assert dynamic_moose._measurements([]) == {}


def test_the_temperatures_are_in_celsius_as_they_were_solved():
    import numpy

    measured = thermal_moose._measurements(numpy.float64(40.0), numpy.float64(20.0))
    assert measured == {"peak_temperature": 40.0, "min_temperature": 20.0}
    assert all(type(value) is float for value in measured.values())


def test_the_flow_measurements_follow_from_the_flow_and_the_outlet():
    import numpy

    area = math.pi * 0.005**2
    measured = cfd_moose._measurements(numpy.float64(1.5e-6), area, 0.04, 63.66, 900.0, 0.1)
    assert measured["flow_rate"] == pytest.approx(1.5e-6)
    assert measured["mean_speed"] == pytest.approx(1.5e-6 / area)
    assert measured["reynolds"] == pytest.approx(900.0 * (1.5e-6 / area) * 0.01 / 0.1)
    assert measured["peak_speed"] == 0.04 and measured["pressure_drop"] == 63.66
    assert all(type(value) is float for value in measured.values())
    # What the run could not work out is left out, not said as nought.
    assert sorted(cfd_moose._measurements(1.5e-6, 0.0, 0.04, None, 900.0, 0.1)) == ["flow_rate", "peak_speed"]
    assert cfd_moose._drop(63.66, 0.0) == pytest.approx(63.66)
    assert cfd_moose._drop(None, 0.0) is None


class _Triangles:
    """Enough of a mesh for 'mean_over': two triangles of the inlet, one four times the other's area."""

    node_tags = [1, 2, 3, 4, 5]
    coordinates = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (2.0, 0.0, 0.0), (0.0, 2.0, 0.0)]
    groups = {"inlet0": [[1, 2, 3], [1, 4, 5]], "outlet0": []}


def test_a_pressure_over_a_port_is_its_area_weighted_mean():
    pressure = [10.0, 10.0, 10.0, 60.0, 60.0]
    # (0.5 * 10 + 2 * (10 + 60 + 60) / 3) / 2.5
    expected = (0.5 * 10.0 + 2.0 * 130.0 / 3.0) / 2.5
    assert moose.mean_over(_Triangles(), ["inlet0"], lambda k: pressure[k]) == pytest.approx(expected)
    # A triangle with a corner the solver said nothing about is left out; a port with none left is no mean.
    assert moose.mean_over(_Triangles(), ["inlet0"], lambda k: None if k == 4 else pressure[k]) == pytest.approx(10.0)
    assert moose.mean_over(_Triangles(), ["outlet0"], lambda k: pressure[k]) is None


# Which findings a part's own validation replaces


@pytest.mark.parametrize(
    "request_, peak_stress, peak_displacement, limit",
    [
        ({"yield_strength": 2.5e8}, 3.0e8, 0.1, "yield_strength"),
        ({"yield_strength": 2.5e8, "safety_factor": 1.5}, 2.0e8, 0.1, "safety_factor"),
        ({"max_displacement": 0.5}, 1.0e6, 0.6, "max_displacement"),
    ],
)
def test_every_stress_threshold_s_finding_names_it(request_, peak_stress, peak_displacement, limit):
    findings = fea_moose._verdict(peak_stress, peak_displacement, request_)
    assert [finding["limit"] for finding in findings] == [limit]


def test_the_frequency_and_temperature_thresholds_name_themselves():
    assert [f["limit"] for f in dynamic_moose._verdict([50.0, 80.0], {"min_frequency": 100})] == ["min_frequency"]
    assert dynamic_moose._verdict([150.0], {"min_frequency": 100}) == []
    assert [f["limit"] for f in thermal_moose._verdict(90.0, {"max_temperature": 85})] == ["max_temperature"]
    assert thermal_moose._verdict(90.0, {}) == []


def test_a_flow_threshold_names_itself_and_a_turbulent_flow_names_none():
    findings = cfd_moose._verdict(10.0, 80.0, 1e-7, {"max_velocity": 50, "min_flow_rate": 1e-6})
    assert [finding.get("limit") for finding in findings] == ["max_velocity", "min_flow_rate"]
    # Past what a laminar model represents: the numbers cannot be trusted, whatever a validation says of them.
    [turbulent] = cfd_moose._verdict(5000.0, 1.0, 1.0, {})
    assert "turbulent" in turbulent["message"] and "limit" not in turbulent


def test_the_findings_that_say_the_numbers_cannot_be_trusted_name_no_limit():
    log = "  Nonlinear solve did not converge due to DIVERGED_MAX_IT iterations 30\n Solve Did NOT Converge!\n"
    unconverged = moose.not_converged(log, "Try harder.")
    assert "DIVERGED_MAX_IT iterations 30" in unconverged["message"] and "Try harder." in unconverged["message"]
    for finding in (unconverged, moose.nothing_covered({"port": "tip"}), dynamic_moose._unfinished(2, 6)):
        assert "limit" not in finding


# A solve that did not converge, told from an error


def _fake_moose(tmp_path, monkeypatch, printed, status):
    """An executable that prints what MOOSE would and exits as it would, standing in for it."""
    if os.name == "nt":
        pytest.skip("a script with a #! line")
    script = tmp_path / "fake-moose"
    script.write_text("#!%s\nimport sys\nsys.stdout.write(%r)\nsys.exit(%d)\n" % (sys.executable, printed, status))
    script.chmod(0o755)
    monkeypatch.setenv(moose.EXECUTABLE_ENV, str(script))


def test_a_solve_that_did_not_converge_is_returned_rather_than_raised(tmp_path, monkeypatch):
    _fake_moose(tmp_path, monkeypatch, " Solve Did NOT Converge!\n\nAborting as solve did not converge\n", 1)
    log = moose.run(str(tmp_path), "[Mesh]\n[]\n")
    assert not moose.converged(log)


def test_a_solve_that_converged_says_so(tmp_path, monkeypatch):
    _fake_moose(tmp_path, monkeypatch, " Solve Converged!\n", 0)
    assert moose.converged(moose.run(str(tmp_path), "[Mesh]\n[]\n"))


@pytest.mark.parametrize(
    "printed, status",
    [
        ("*** ERROR ***\nUnable to open file\n", 1),
        # An error that came after the solve gave up is still an error.
        (" Solve Did NOT Converge!\n*** ERROR ***\nSomething else\n", 1),
        # And a crash is not a solve that did not converge, whatever was printed before it.
        (" Solve Did NOT Converge!\n", 139),
        ("", 1),
    ],
)
def test_an_error_is_still_a_failure(tmp_path, monkeypatch, printed, status):
    _fake_moose(tmp_path, monkeypatch, printed, status)
    with pytest.raises(support.ToolFailed):
        moose.run(str(tmp_path), "[Mesh]\n[]\n")
