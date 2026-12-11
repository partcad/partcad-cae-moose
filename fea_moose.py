#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae fea`, by MOOSE: a linear static stress analysis of one part.

`fix:` holds the faces its ports cover still in every direction; `load:` spreads
its force evenly over the faces its ports cover: along the direction the part
states, a load written as `[x, y, z]` in its own frame, and along -Z, where a
weight goes, for a load written as a magnitude. Gravity acts on the part's own
mass too: the `gravity:` the part states, in its own frame -- what a simulation
found it under, `g - a` -- or 9.81 m/s^2 along -Z unless `self_weight` is off.
MOOSE's solid mechanics module solves it, small strain, on quadratic
tetrahedra with quadratic displacements.

What goes back is a glTF coloured by von Mises stress, `findings`, and
`measurements`: the numbers it arrived at, under PartCAD's names and in its
units --

    peak_von_mises      MPa   the highest von Mises stress anywhere in the part
    peak_displacement   mm    the furthest any point of the part moves
    reaction            N     the magnitude of the force the fixtures hold it with

A part that states a `validation:` is judged by those, against limits of its
own (`peak_von_mises <= 120 and reaction >= 45`), and the threshold findings
below are only reported beside it. A part that states none passes when
`findings` is empty, which is what `pc qual test`'s `fea` check requires of it.
"""

import math
import os
import sys
import tempfile

# `runpy.run_path()` leaves the script's directory off `sys.path`, so the
# sibling module below is not importable without saying where it is.
sys.path.append(os.path.dirname(__file__))
import moose_common as moose  # noqa: E402
from moose_common import ERROR, WARNING, support  # noqa: E402


def process(path, request):
    try:
        return _analyse(path, request)
    except (support.ToolMissing, support.ToolFailed) as e:
        return support.failed(e)


def _analyse(path, request):
    findings = []
    fixed, fixed_records, fixed_empty = support.condition_groups(request, "fix", "fix")
    loaded, loaded_records, loaded_empty = support.condition_groups(request, "load", "load")
    findings.extend(moose.nothing_covered(record) for record in fixed_empty + loaded_empty)
    if not fixed_records:
        raise support.ToolFailed(
            "'fea:' holds nothing, so the part is free to float: name at least one interface under 'fix:', "
            "on a port that covers a surface of the part"
        )

    order = int(request.get("mesh_order", 2))
    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_MOOSE_CASE") or work
        mesh = moose.mesh_part(request, {**fixed, **loaded}, work, order)
        log = moose.run(work, _input(request, fixed, loaded, loaded_records, order))
        if not moose.converged(log):
            # Linear elasticity solved by a direct factorization converges in
            # one Newton step or not at all, so this is the factorization
            # failing, and there is nothing of where it stopped to show: the
            # stress is projected to the nodes and the fixtures' forces summed
            # once a step is over, and a failed one never is. So the part is
            # drawn with no field and nothing is measured, rather than noughts
            # said as numbers -- and the finding fails the run.
            moose.draw(path, mesh, [None] * len(mesh.node_tags))
            findings.append(
                moose.not_converged(
                    log,
                    "Linear elasticity is solved by a direct factorization, so this is the factorization failing "
                    "rather than a solve that needed longer: keep the case with PARTCAD_MOOSE_CASE and read its log.",
                )
            )
            return {"success": True, "findings": findings, "measurements": {}}
        extremes = moose.postprocessors(work)
        nodes = moose.vector(work, "nodes")
        held = moose.vector(work, "held")

    # At the nodes, projected from the elements, which is where the other
    # implementations report it too: an element's own value is the average over
    # it, and reads lower wherever the stress changes fast -- at a clamp.
    peak_stress = max([row["stress"] for row in nodes], default=extremes["peak_stress"])
    peak_displacement = extremes["peak_displacement"] * moose.MM_PER_M
    stress = [value[0] if value else None for value in moose.at_mesh(mesh, nodes, "stress")]
    moose.draw(path, mesh, stress, low=0.0, high=_top(request))

    findings.extend(_verdict(peak_stress, peak_displacement, request))
    return {
        "success": True,
        "findings": findings,
        # What a part's 'validation:' reads, in PartCAD's units: the stress in
        # MPa, as the summary says it, rather than the Pa the input works in.
        # A PartCAD older than the one that reads it leaves it unread.
        "measurements": _measurements(peak_stress, peak_displacement, _reaction(held)),
        # Reported whether or not there is a finding: "it passed, at 62% of
        # yield" and "it passed, at 3%" are different answers. A note rather
        # than a warning, which PartCAD logs as INFO: a run that found nothing
        # has nothing to warn about.
        "notes": [_summary(peak_stress, peak_displacement, mesh.element_count, request)],
    }


def _measurements(peak_stress, peak_displacement, reaction):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    `peak_stress` in Pa, `peak_displacement` in mm (the caller has taken it
    from MOOSE's metres), `reaction` the force the fixtures hold the part with
    as a vector in newtons, or None where MOOSE wrote none -- which leaves
    `reaction` out rather than said as nought. PartCAD's units are N, mm and
    MPa, one consistent set: a newton per square millimetre is a megapascal.
    """
    measured = {"peak_von_mises": float(peak_stress) / 1e6, "peak_displacement": float(peak_displacement)}
    if reaction is not None:
        measured["reaction"] = math.sqrt(sum(float(component) ** 2 for component in reaction))
    return measured


def _reaction(held):
    """The force the fixtures hold the part with, as `[x, y, z]` newtons in the part's frame, or None.

    `held` is the `held` table (see '_input'): what every kernel and load left
    of the residual at each held node, per direction. Held still, a node's
    residual is not driven to nought, and what is left of it is the force the
    fixture has to put there -- so the sum balances what the part carries, its
    loads and its weight, which is what makes `reaction` worth stating a floor
    for: a load that landed on nothing is a reaction that comes back short.

    Summed here, once per node by its id, because MOOSE does not: a node two
    fixed ports share is a row of the table per boundary it is on, and MOOSE's
    own `NodalSum` over the same boundaries adds it once per boundary too,
    `unique_node_execute` or not -- which is what 2026.09.25 does.
    """
    once = {int(row["id"]): row for row in held}
    if not once:
        return None
    return [sum(row["force_%s" % axis] for row in once.values()) for axis in "xyz"]


def _input(request, fixed, loaded, loaded_records, order):
    density = float(request.get("density", 7850))
    gravity = _gravity_of(request)
    family = "SECOND" if order == 2 else "FIRST"
    held = "\n".join(
        "  [hold_%s]\n    type = DirichletBC\n    variable = disp_%s\n    value = 0\n    boundary = %s\n  []"
        % (axis, axis, moose.names(fixed))
        for axis in "xyz"
    )
    # A force on the port, spread over the area it covers: a traction, so a
    # finer mesh does not load the part harder -- one condition per direction it
    # has a component along. Each one's share of the residual is saved too (see
    # 'forces' below): a loaded port touching a fixed one puts some of its load
    # straight into the fixture.
    pulled = "\n".join(
        "  [pull_%s_%s]\n    type = NeumannBC\n    variable = disp_%s\n    value = %.10g\n    boundary = '%s'\n"
        "    save_in = force_%s\n  []"
        % (name, axis, axis, value / (float(record["area"]) * moose.M2_PER_MM2), name, axis)
        for name, record in zip(loaded, loaded_records)
        for axis, value in zip("xyz", _force_of(record))
        if value != 0.0
    )
    weight = "\n".join(
        "  [weight_%s]\n    type = Gravity\n    variable = disp_%s\n    value = %.10g\n    save_in = force_%s\n  []"
        % (axis, axis, value, axis)
        for axis, value in zip("xyz", gravity)
    )
    # The residual each kernel and load leaves at a node, saved per direction
    # in a variable of the displacements' own kind (MOOSE requires it). At a
    # free node they cancel; at a held one what is left is what the fixture
    # holds it with -- the stress the elements around it carry, less the share
    # of the weight and the load that lands on the node itself.
    forces = "\n".join("  [force_%s]\n    order = %s\n  []" % (axis, family) for axis in "xyz")
    return """
[Mesh]
  [file]
    type = FileMeshGenerator
    file = part.msh
  []
[]
[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]
[Variables]
  [disp_x]
    order = %(family)s
  []
  [disp_y]
    order = %(family)s
  []
  [disp_z]
    order = %(family)s
  []
[]
[Physics/SolidMechanics/QuasiStatic]
  [all]
    strain = SMALL
    generate_output = 'vonmises_stress'
    # Linear within each element rather than one value per element, so the
    # projection to the nodes keeps the peak at a clamp instead of averaging
    # it away.
    material_output_order = FIRST
    save_in = 'force_x force_y force_z'
  []
[]
[Kernels]
%(weight)s
[]
[AuxVariables]
  [moved]
  []
  [stress]
  []
%(forces)s
[]
[AuxKernels]
  [moved]
    type = VectorMagnitudeAux
    variable = moved
    x = disp_x
    y = disp_y
    z = disp_z
  []
  [stress]
    # At the end, after the stress it projects has been computed: MOOSE works
    # out nodal auxiliary variables before elemental ones, and the von Mises
    # stress is elemental, so in the same pass this would project zeros.
    type = ProjectionAux
    variable = stress
    v = vonmises_stress
    execute_on = final
  []
[]
[BCs]
%(held)s
%(pulled)s
[]
[Materials]
  [elasticity]
    type = ComputeIsotropicElasticityTensor
    youngs_modulus = %(youngs).10g
    poissons_ratio = %(poisson).10g
  []
  [stress]
    type = ComputeLinearElasticStress
  []
  [density]
    type = GenericConstantMaterial
    prop_names = 'density'
    prop_values = %(density).10g
  []
[]
[Postprocessors]
  [peak_displacement]
    type = NodalExtremeValue
    variable = moved
  []
  [peak_stress]
    type = ElementExtremeValue
    variable = vonmises_stress
  []
[]
[VectorPostprocessors]
  [nodes]
    type = NodalValueSampler
    variable = 'moved stress'
    sort_by = id
    execute_on = final
  []
  [held]
    # The residuals left at the held nodes, summed by '_reaction'.
    type = NodalValueSampler
    variable = 'force_x force_y force_z'
    boundary = %(fixed)s
    sort_by = id
  []
[]
[Executioner]
  type = Steady
%(direct)s
[]
[Outputs]
  [csv]
    type = CSV
    file_base = case_out
    execute_on = 'timestep_end final'
  []
[]
""" % {
        "family": family,
        "weight": weight,
        "held": held,
        "pulled": pulled,
        "forces": forces,
        "fixed": moose.names(fixed),
        "youngs": float(request.get("youngs_modulus", 2.1e11)),
        "poisson": float(request.get("poissons_ratio", 0.30)),
        "density": density,
        "direct": moose.DIRECT,
    }


def _force_of(record):
    """The force on one loaded port, newtons in the part's frame: as stated, or its magnitude straight down."""
    force = record.get("force")
    if isinstance(force, (list, tuple)) and len(force) == 3:
        return [float(component) for component in force]
    return [0.0, 0.0, -float(record["load"])]


def _gravity_of(request):
    """The acceleration of free fall the part is weighed under, m/s^2 in its own frame.

    The part's own `gravity:` where it stated one -- a gravity of nought weighs
    nothing -- and otherwise 9.81 m/s^2 along -Z, unless `self_weight` is off.
    """
    stated = request.get("gravity")
    if isinstance(stated, (list, tuple)) and len(stated) == 3:
        return [float(component) for component in stated]
    return [0.0, 0.0, -9.81 if request.get("self_weight", True) else 0.0]


def _summary(peak_stress, peak_displacement, elements, request):
    """The one line said of every run: its peaks, and the peak stress as a share of what the part is held to."""
    allowable = _allowable(request)
    if allowable > 0:
        share = "%.0f%% of the allowable %.3g MPa" % (100.0 * peak_stress / allowable, allowable / 1e6)
    else:
        # A yield strength of nought is a configuration nobody meant, and
        # '_verdict' says so; the summary still has to be said.
        share = "no allowable stress: 'yield_strength' is not positive"
    return "Peak von Mises stress %.4g MPa (%s), peak displacement %.4g mm, over %d elements" % (
        peak_stress / 1e6,
        share,
        peak_displacement,
        elements,
    )


def _allowable(request):
    """The stress a part is held to: its yield strength over the safety factor, in Pa."""
    yield_strength = float(request.get("yield_strength", 2.5e8))
    safety_factor = float(request.get("safety_factor", 1.5))
    return yield_strength / max(safety_factor, 1e-9)


def _flag(value):
    """A yes or a no, however a configuration wrote it."""
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "on")
    return bool(value)


def _top(request):
    """The stress the top of the colour ramp stands for: the allowable one, or None for this run's own peak.

    Against its own peak, every run's hottest node is the same red, which is the
    picture that shows *where* a part is loaded -- and the one in which a part
    of steel and the same part of PLA look identical. Against the allowable
    stress, red means "at what this part is held to" and anything past it stays
    red: the same part looks cooler for being stronger, and two runs read on one
    scale. The allowable is the `yield_strength` and `safety_factor` this run is
    handed, whoever stated them: the package, the part, the run, this
    implementation's default, or -- where PartCAD fills it -- the part's material.
    """
    if not _flag(request.get("scale_to_allowable", False)):
        return None
    allowable = _allowable(request)
    # Nothing to scale against: the run's own peak, rather than one colour.
    return allowable if allowable > 0 else None


def _verdict(peak_stress, peak_displacement, request):
    """What the numbers mean, as findings: the thresholds the package configured.

    Each finding names the one that decided it, as `limit`: a part that states
    a `validation:` has replaced these with limits of its own, and PartCAD does
    not fail it over one of them. A finding that names none -- a port that
    covers no surface, a solve that did not converge -- says the numbers cannot
    be trusted, and fails it all the same.
    """
    findings = []
    yield_strength = float(request.get("yield_strength", 2.5e8))
    safety_factor = float(request.get("safety_factor", 1.5))
    allowable = _allowable(request)
    if peak_stress > yield_strength:
        findings.append(
            {
                "severity": ERROR,
                "message": "The part yields under this load: peak stress %.3g MPa against a yield strength of %.3g MPa."
                % (peak_stress / 1e6, yield_strength / 1e6),
                "where": "peak von Mises stress",
                "limit": "yield_strength",
            }
        )
    elif peak_stress > allowable:
        findings.append(
            {
                "severity": WARNING,
                "message": "The part does not reach the safety factor of %.2f: peak stress %.3g MPa against an "
                "allowable %.3g MPa." % (safety_factor, peak_stress / 1e6, allowable / 1e6),
                "where": "peak von Mises stress",
                "limit": "safety_factor",
            }
        )
    limit = request.get("max_displacement")
    if limit is not None and peak_displacement > float(limit):
        findings.append(
            {
                "severity": WARNING,
                "message": "The part moves %.3g mm under this load, past the %.3g mm it is allowed."
                % (peak_displacement, float(limit)),
                "where": "peak displacement",
                "limit": "max_displacement",
            }
        )
    return findings


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
