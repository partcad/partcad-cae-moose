#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae dynamic`, by MOOSE: the natural frequencies of one part, held as it is.

`fix:` holds the faces its ports cover still; the rest is left to ring. The
generalized eigenproblem K u = omega^2 M u is solved by SLEPc through MOOSE's
`Eigenvalue` executioner, shift-and-invert about zero, which finds the lowest
`modes` frequencies -- the way MOOSE's own modal analysis test poses it, with
the mass as a reaction term tagged for the eigen side.

What goes back is a glTF of the first mode's shape, `findings`, and
`measurements`: the numbers it arrived at, under PartCAD's names and in its
units --

    first_frequency   Hz   the lowest natural frequency of the part, held as it is
    frequencies       Hz   the natural frequencies found, lowest first, as many as `modes` asks for

A part that states a `validation:` is judged by those, against limits of its
own (`first_frequency >= 200`), and the `min_frequency` finding is only
reported beside it.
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
    findings.extend(moose.nothing_covered(record) for record in fixed_empty)
    if not fixed_records:
        raise support.ToolFailed(
            "'dynamic:' holds nothing, so the part is free and its lowest modes are rigid-body motion at 0 Hz: "
            "name what holds it under 'fix:', on a port that covers a surface of the part"
        )
    modes = max(1, int(request.get("modes", 6)))
    order = int(request.get("mesh_order", 2))

    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_MOOSE_CASE") or work
        mesh = moose.mesh_part(request, fixed, work, order)
        log = moose.run(work, _input(request, fixed, modes, order))
        eigenvalues = moose.vector(work, "omega_squared")
        nodes = moose.vector(work, "nodes")

    frequencies = _frequencies([row["eigen_values_real"] for row in eigenvalues], modes)
    if not frequencies:
        raise support.ToolFailed("MOOSE found no modes")
    moved = [value[0] if value else None for value in moose.at_mesh(mesh, nodes, "moved")]
    peak = max([value for value in moved if value is not None], default=0.0) or 1.0
    moose.draw(path, mesh, [None if value is None else value / peak for value in moved], low=0.0)

    # SLEPc's Krylov-Schur reports what converged and says "Solve Converged!"
    # all the same, however few that was: a short table is how a solve that
    # did not finish shows here. Checked for the message too, in case an
    # eigensolver that does say so is ever the one used.
    if len(frequencies) < modes or not moose.converged(log):
        findings.append(_unfinished(len(frequencies), modes))
    findings.extend(_verdict(frequencies, request))
    return {
        "success": True,
        "findings": findings,
        # What a part's 'validation:' reads. Reported whether or not there is a
        # finding: the validation may be what replaces it.
        "measurements": _measurements(frequencies),
        # The one line said of every run, which PartCAD logs as INFO: a run
        # that found nothing has nothing to warn about.
        "notes": [
            "Natural frequencies %s Hz, over %d elements"
            % (", ".join("%.5g" % value for value in frequencies), mesh.element_count)
        ],
    }


def _frequencies(eigenvalues, modes):
    """The natural frequencies in Hz, lowest first, at most `modes` of them, from the eigenvalues omega^2.

    Sorted here whatever order they come in, so that the first is the lowest
    and the list is what PartCAD's `frequencies` promises. A negative
    eigenvalue -- round-off about a mode at nought -- is a frequency of nought.
    """
    return [math.sqrt(max(value, 0.0)) / (2.0 * math.pi) for value in sorted(eigenvalues)[:modes]]


def _measurements(frequencies):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    `frequencies` in Hz, lowest first ('_frequencies'), and as many as were
    found: a list shorter than `modes` asked for comes with the finding that
    says so ('_unfinished'), and nothing is made up to fill it.
    """
    if not frequencies:
        return {}
    return {"first_frequency": float(frequencies[0]), "frequencies": [float(value) for value in frequencies]}


def _unfinished(found, modes):
    """The finding for an eigensolve that converged fewer modes than were asked for.

    It names no `limit`: it says the answer is incomplete -- the frequencies it
    did find need not be the part's lowest -- which no limit on them makes
    right, so it fails the run whatever a `validation:` says.
    """
    return {
        "severity": ERROR,
        "message": "MOOSE's eigensolver converged %d of the %d modes asked for, so the lowest it found need not be "
        "the part's lowest. Ask for fewer 'modes', or keep the case with PARTCAD_MOOSE_CASE and read its log."
        % (found, modes),
        "where": "eigensolve",
    }


def _verdict(frequencies, request):
    """What the numbers mean, as findings: the threshold the package configured.

    The finding names the parameter that decided it, as `limit`: a part that
    states a `validation:` has replaced it with a limit of its own, and PartCAD
    does not fail it over this one.
    """
    findings = []
    limit = request.get("min_frequency")
    if limit is not None and frequencies[0] < float(limit):
        findings.append(
            {
                "severity": WARNING,
                "message": "The part's first natural frequency is %.4g Hz, under the %.4g Hz it has to stay above: "
                "it will resonate with anything driving it near that." % (frequencies[0], float(limit)),
                "where": "first natural frequency",
                "limit": "min_frequency",
            }
        )
    return findings


def _input(request, fixed, modes, order):
    family = "SECOND" if order == 2 else "FIRST"
    density = float(request.get("density", 7850))
    blocks = []
    for axis in "xyz":
        blocks.append(
            "  [mass_%s]\n    type = ADCoefReaction\n    variable = disp_%s\n    extra_vector_tags = 'eigen'\n"
            "    coefficient = %.10g\n  []" % (axis, axis, -density)
        )
        blocks.append(
            "  [stiffness_%s]\n    type = StressDivergenceTensors\n    variable = disp_%s\n    component = %d\n  []"
            % (axis, axis, "xyz".index(axis))
        )
    conditions = []
    for axis in "xyz":
        conditions.append(
            "  [hold_%s]\n    type = DirichletBC\n    variable = disp_%s\n    value = 0\n    boundary = %s\n  []"
            % (axis, axis, moose.names(fixed))
        )
        conditions.append(
            "  [hold_%s_eigen]\n    type = EigenDirichletBC\n    variable = disp_%s\n    boundary = %s\n  []"
            % (axis, axis, moose.names(fixed))
        )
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
[Kernels]
%(kernels)s
[]
[BCs]
%(conditions)s
[]
[AuxVariables]
  [moved]
  []
[]
[AuxKernels]
  [moved]
    type = VectorMagnitudeAux
    variable = moved
    x = disp_x
    y = disp_y
    z = disp_z
  []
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
  [strain]
    type = ComputeSmallStrain
  []
[]
[Executioner]
  type = Eigenvalue
  solve_type = KRYLOVSCHUR
  which_eigen_pairs = SMALLEST_MAGNITUDE
  n_eigen_pairs = %(modes)d
  n_basis_vectors = %(basis)d
  petsc_options_iname = '-st_type -eps_target -st_pc_type -st_pc_factor_mat_solver_type'
  petsc_options_value = 'sinvert 0 lu mumps'
  eigen_tol = 1e-9
[]
[Problem]
  type = EigenProblem
  # The mode the model is drawn in: the first SLEPc reports, which is the
  # lowest, since it orders what converged by 'which_eigen_pairs' -- smallest
  # first, and the table of eigenvalues comes out ascending -- so the picture
  # is of the mode 'first_frequency' is.
  active_eigen_index = 0
[]
[VectorPostprocessors]
  [omega_squared]
    type = Eigenvalues
    execute_on = TIMESTEP_END
  []
  [nodes]
    type = NodalValueSampler
    variable = 'moved'
    sort_by = id
    execute_on = TIMESTEP_END
  []
[]
[Outputs]
  [csv]
    type = CSV
    file_base = case_out
    execute_on = TIMESTEP_END
  []
[]
""" % {
        "family": family,
        "kernels": "\n".join(blocks),
        "conditions": "\n".join(conditions),
        "youngs": float(request.get("youngs_modulus", 2.1e11)),
        "poisson": float(request.get("poissons_ratio", 0.30)),
        "modes": modes,
        "basis": max(2 * modes + 1, modes + 4),
    }


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
