#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae thermal`, by MOOSE: steady heat conduction through one part.

`temperature:` holds the faces its ports cover at a temperature; `heat:` puts a
power in through them, spread over their area; `convection:` cools them by the
surrounding fluid against `ambient_temperature`. Every other surface is
insulated. MOOSE's heat transfer module solves it, in Celsius -- conduction and
convection do not care where the zero is.

What goes back is a glTF coloured by temperature, `findings`, and
`measurements`: the numbers it arrived at, under PartCAD's names and in its
units --

    peak_temperature   C   the highest temperature anywhere in the part
    min_temperature    C   the lowest temperature anywhere in the part

A part that states a `validation:` is judged by those, against limits of its
own (`peak_temperature <= 85`), and the `max_temperature` finding is only
reported beside it.
"""

import os
import sys
import tempfile

# `runpy.run_path()` leaves the script's directory off `sys.path`, so the
# sibling module below is not importable without saying where it is.
sys.path.append(os.path.dirname(__file__))
import moose_common as moose  # noqa: E402
from moose_common import WARNING, support  # noqa: E402


def process(path, request):
    try:
        return _analyse(path, request)
    except (support.ToolMissing, support.ToolFailed) as e:
        return support.failed(e)


def _analyse(path, request):
    findings = []
    held, held_records, held_empty = support.condition_groups(request, "temperature", "temperature")
    heated, heated_records, heated_empty = support.condition_groups(request, "heat", "heat")
    cooled, cooled_records, cooled_empty = support.condition_groups(request, "convection", "convection")
    findings.extend(moose.nothing_covered(record) for record in held_empty + heated_empty + cooled_empty)
    if not held_records and not cooled_records:
        raise support.ToolFailed(
            "'thermal:' gives the heat nowhere to go: hold a surface at a 'temperature:', or cool one by "
            "'convection:', on a port that covers a surface of the part. Without one there is no steady state"
        )
    order = int(request.get("mesh_order", 2))

    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_MOOSE_CASE") or work
        mesh = moose.mesh_part(request, {**held, **heated, **cooled}, work, order)
        log = moose.run(
            work,
            _input(request, order, zip(held, held_records), zip(heated, heated_records), zip(cooled, cooled_records)),
        )
        extremes = moose.postprocessors(work)
        nodes = moose.vector(work, "nodes")

    temperature = [value[0] if value else None for value in moose.at_mesh(mesh, nodes, "T")]
    moose.draw(path, mesh, temperature)

    if not moose.converged(log):
        findings.append(
            moose.not_converged(
                log,
                "Conduction is linear and solved by a direct factorization, so this is the factorization failing "
                "rather than a solve that needed longer: keep the case with PARTCAD_MOOSE_CASE and read its log.",
            )
        )
    hottest, coldest = extremes["hottest"], extremes["coldest"]
    findings.extend(_verdict(hottest, request))
    put_in = sum(float(record["heat"]) for record in heated_records)
    return {
        "success": True,
        "findings": findings,
        # What a part's 'validation:' reads. Reported whether or not there is a
        # finding: the validation may be what replaces it.
        "measurements": _measurements(hottest, coldest),
        # The one line said of every run, which PartCAD logs as INFO: a run
        # that found nothing has nothing to warn about.
        "notes": [
            "Temperature from %.4g C to %.4g C, %.4g W put in, over %d elements"
            % (coldest, hottest, put_in, mesh.element_count)
        ],
    }


def _measurements(hottest, coldest):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    Both in degrees Celsius as they come: PartCAD hands every temperature over
    in Celsius, the input file holds and cools the part in it, and nothing in
    a linear conduction with a convective flux proportional to a difference of
    temperatures depends on where the zero is -- so MOOSE answers in the unit
    it was asked in, and there is no kelvin to take away.
    """
    return {"peak_temperature": float(hottest), "min_temperature": float(coldest)}


def _verdict(hottest, request):
    """What the numbers mean, as findings: the threshold the package configured.

    The finding names the parameter that decided it, as `limit`: a part that
    states a `validation:` has replaced it with a limit of its own, and PartCAD
    does not fail it over this one.
    """
    findings = []
    limit = request.get("max_temperature")
    if limit is not None and hottest > float(limit):
        findings.append(
            {
                "severity": WARNING,
                "message": "The part reaches %.4g C, past the %.4g C it may." % (hottest, float(limit)),
                "where": "hottest point",
                "limit": "max_temperature",
            }
        )
    return findings


def _input(request, order, held, heated, cooled):
    ambient = float(request.get("ambient_temperature", 20.0))
    conditions = []
    for name, record in held:
        conditions.append(
            "  [hold_%s]\n    type = DirichletBC\n    variable = T\n    value = %.10g\n    boundary = '%s'\n  []"
            % (name, float(record["temperature"]), name)
        )
    for name, record in heated:
        # A power over the area it goes in through: a flux, into the part.
        flux = float(record["heat"]) / (float(record["area"]) * moose.M2_PER_MM2)
        conditions.append(
            "  [heat_%s]\n    type = NeumannBC\n    variable = T\n    value = %.10g\n    boundary = '%s'\n  []"
            % (name, flux, name)
        )
    for name, record in cooled:
        conditions.append(
            "  [cool_%s]\n    type = ConvectiveFluxFunction\n    variable = T\n    coefficient = %.10g\n"
            "    T_infinity = %.10g\n    boundary = '%s'\n  []" % (name, float(record["convection"]), ambient, name)
        )
    return """
[Mesh]
  [file]
    type = FileMeshGenerator
    file = part.msh
  []
[]
[Variables]
  [T]
    order = %(family)s
  []
[]
[Kernels]
  [conduction]
    type = HeatConduction
    variable = T
  []
[]
[BCs]
%(conditions)s
[]
[Materials]
  [conductivity]
    type = GenericConstantMaterial
    prop_names = 'thermal_conductivity'
    prop_values = %(conductivity).10g
  []
[]
[Postprocessors]
  [hottest]
    type = NodalExtremeValue
    variable = T
    value_type = max
    execute_on = '%(sampled)s'
  []
  [coldest]
    type = NodalExtremeValue
    variable = T
    value_type = min
    execute_on = '%(sampled)s'
  []
[]
[VectorPostprocessors]
  [nodes]
    type = NodalValueSampler
    variable = 'T'
    sort_by = id
    execute_on = '%(sampled)s'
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
    execute_on = '%(written)s'
  []
[]
""" % {
        "family": "SECOND" if order == 2 else "FIRST",
        "conditions": "\n".join(conditions),
        "conductivity": float(request.get("conductivity", 50.0)),
        "direct": moose.DIRECT,
        "sampled": moose.SAMPLED,
        "written": moose.WRITTEN,
    }


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
