#!/usr/bin/env python3
"""Verification cases of the FTCMS engine, one per ctest entry.

Each case is a project, the changes it makes to it, the mesh it replaces the
project's by, if any, and one statement about the result: a quantity, its expected value and a tolerance, or the refusal the
input must meet. A case copies its project into a fresh directory, applies its
changes, runs FTCMS there and checks the observation or field files. A failure prints
the case, the expected value and the actual value.

    verification.py CASE --ftcms bin/FTCMS --work DIR [--mpirun MPIRUN] [--ranks N]
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ElementTree
from pathlib import Path

PROJECTS = Path(__file__).resolve().parent / "data" / "projects"
DENSITY = 1000.0
GRAVITY = 9.80665
ZERO_FLUX = {"type": "flux", "value_type": "constant", "values": [0.0]}


def condition(boundary: int, thermal: dict, hydraulic: dict) -> dict:
    return {"id": boundary, "calculate_thermal": True, "calculate_hydraulic": True,
            "calculate_mechanical": False, "thermal": thermal, "hydraulic": hydraulic}


def discretization(space: str, degree: int, evaluation: str) -> dict:
    return {"space": space, "degree": degree, "coefficient_evaluation": evaluation}


WIDTH, HEIGHT = 0.08, 0.2
# What the cells of a replaced mesh are, how far its inner vertices are moved, in cells, and how often it is halved.
# `halves` has triangles below and quadrilaterals above, so some rank of a partition holds one shape alone.
MESHES = {"mixed": ("mixed", 0.0, 0), "distorted": ("mixed", 0.25, 0), "halves": ("halves", 0.0, 0),
          "quadrilaterals": ("quadrilaterals", 0.25, 0), "refined": ("mixed", 0.25, 2)}


def write_mesh(path: Path, cells: str, distortion: float, upper: int, nx: int = 4, nz: int = 10) -> None:
    """The column as a Gmsh 2.2 file; material 1, and `upper` in its upper half, whose bottom stays a straight line."""
    def number(i: int, j: int) -> int:
        return j * (nx + 1) + i + 1

    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str((nx + 1) * (nz + 1))]
    for j in range(nz + 1):
        for i in range(nx + 1):
            x, z = WIDTH * i / nx, HEIGHT * j / nz
            if 0 < i < nx:
                x += distortion * WIDTH / nx * math.sin(2.3 * j + 1.7 * i)
            if 0 < j < nz and 2 * j != nz:
                z += distortion * HEIGHT / nz * math.cos(1.9 * j - 2.1 * i)
            lines.append(f"{number(i, j)} {x:.17g} 0 {z:.17g}")
    elements = []
    for i in range(nx):
        elements += [(1, 3, [number(i, 0), number(i + 1, 0)]), (1, 5, [number(i, nz), number(i + 1, nz)])]
    for j in range(nz):
        elements += [(1, 2, [number(0, j), number(0, j + 1)]), (1, 4, [number(nx, j), number(nx, j + 1)])]
        for i in range(nx):
            material = upper if 2 * j >= nz else 1
            corners = [number(i, j), number(i + 1, j), number(i + 1, j + 1), number(i, j + 1)]
            turned = corners[(i + j) % 4:] + corners[:(i + j) % 4]
            if (cells == "mixed" and (i + 2 * j) % 3 == 0) or (cells == "halves" and 2 * j < nz):
                elements += [(2, material, turned[:3]), (2, material, [turned[0], turned[2], turned[3]])]
            else:
                elements.append((3, material, turned))
    lines += ["$EndNodes", "$Elements", str(len(elements))]
    lines += [f"{k} {kind} 2 {group} {group} " + " ".join(map(str, nodes))
              for k, (kind, group, nodes) in enumerate(elements, 1)]
    path.write_text("\n".join(lines + ["$EndElements", ""]))


def isothermal(space: str, degree: int, evaluation: str, top: dict, days: float) -> dict:
    """A closed column of water at 6.7 C, with `top` as the condition at z = 0.2 m."""
    return {
        "Basic.json": {"analysis_controls.calculate_thermal": False,
                       "discretization_settings.hydraulic": discretization(space, degree, evaluation)},
        "Conditions.json": {"time_controls.simulation_period": {"unit": "day", "start": 0.0, "end": days},
                            "time_controls.time_stepping.max_step": 1.0e5,
                            "boundary_conditions": [condition(2, ZERO_FLUX, ZERO_FLUX),
                                                    condition(3, ZERO_FLUX, ZERO_FLUX),
                                                    condition(4, ZERO_FLUX, ZERO_FLUX),
                                                    condition(5, ZERO_FLUX, top)]},
        "Output.json": {"history_output.output_interval": {"unit": "day", "value": days},
                        "field_output.output_interval": {"unit": "day", "value": days}},
    }


BASE_PRESSURE = -20000.0
BASE_DIRICHLET = {"type": "dirichlet", "value_type": "constant", "values": [BASE_PRESSURE]}


def water_table(space: str, degree: int, evaluation: str) -> dict:
    """A water column held at a pore pressure at its base, closed elsewhere."""
    case = isothermal(space, degree, evaluation, ZERO_FLUX, 60.0)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = BASE_DIRICHLET
    return case


LAYER_HEIGHTS = (0.19, 0.12, 0.08, 0.01)
LAYER_RATIO = 4.0


def layers(space: str, degree: int, evaluation: str) -> dict:
    """Steady saturated downward flow through two layers, the upper one LAYER_RATIO times less conductive."""
    inflow = {"type": "flux", "value_type": "constant", "values": [2.0e-7]}
    case = isothermal(space, degree, evaluation, inflow, 1.0)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = {
        "type": "dirichlet", "value_type": "constant", "values": [10000.0]}
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = 10000.0
    case["Output.json"]["history_output.coordinates"] = [{"x": 0.04, "y": 0.0, "z": z} for z in LAYER_HEIGHTS]
    return case


def layers_flux(space: str, degree: int, flux_space: str | None = None) -> dict:
    """The two-layer flow, whose flux is the same everywhere, so every space of any degree holds it exactly."""
    case = layers(space, degree, "quadrature")
    if flux_space is not None:
        case["Basic.json"]["discretization_settings.hydraulic"]["flux_space"] = flux_space
    case["Output.json"]["history_output.variables"] = ["pressure", "water_flux"]
    return case


def still_layers() -> dict:
    """The saturated two-layer column without inflow: hydrostatic above the 10 kPa of its base, in cell pressures."""
    case = layers_flux("mixed", 1)
    case["Conditions.json"]["boundary_conditions"][3]["hydraulic"] = ZERO_FLUX
    case["Output.json"]["field_output.file_format"] = "hdf5"
    return case


def conduction() -> dict:
    """Heat alone between 10 C at the top and 2 C at the bottom, the water held still."""
    return {
        "Basic.json": {"analysis_controls.calculate_hydraulic": False},
        "Conditions.json": {"time_controls.simulation_period": {"unit": "day", "start": 0.0, "end": 10.0},
                            "time_controls.time_stepping.max_step": 1.0e5,
                            "boundary_conditions": [
                                condition(2, ZERO_FLUX, ZERO_FLUX),
                                condition(3, {"type": "dirichlet", "value_type": "constant", "values": [2.0]},
                                          ZERO_FLUX),
                                condition(4, ZERO_FLUX, ZERO_FLUX),
                                condition(5, {"type": "dirichlet", "value_type": "constant", "values": [10.0]},
                                          ZERO_FLUX)]},
        "Output.json": {"history_output.output_interval": {"unit": "day", "value": 10.0},
                        "field_output.output_interval": {"unit": "day", "value": 10.0}},
    }


def heat(degree: int) -> dict:
    """The heat conduction in a Lagrange space of any degree."""
    case = conduction()
    case["Basic.json"]["discretization_settings.thermal"] = discretization("lagrange", degree, "quadrature")
    return case


def freezing(hydraulic: dict) -> dict:
    """The column cooled through its top until ice forms there."""
    return {"Basic.json": {"discretization_settings.hydraulic": hydraulic},
            "Conditions.json": {"time_controls.simulation_period": {"unit": "hour", "start": 0.0, "end": 8.0}},
            "Output.json": {"history_output.output_interval": {"unit": "hour", "value": 8.0},
                            "field_output.output_interval": {"unit": "hour", "value": 8.0}}}


def jacobian(hydraulic: dict) -> dict:
    """Two steps of the column started at the onset of freezing, each assembled Jacobian checked against differences."""
    case = freezing(hydraulic)
    case["Basic.json"]["solver_settings.linear_solver.petsc_options"] = "-snes_test_jacobian"
    case["Conditions.json"]["time_controls.simulation_period"] = {"unit": "second", "start": 0.0, "end": 600.0}
    # Well below zero the conductivity is too small for a wrong water block to show in the norm.
    case["Conditions.json"]["initial_conditions.thermal.value"] = -0.05
    return case


def no_advection(case: dict) -> dict:
    """The same case with the heat equation carrying no liquid sensible heat."""
    case["Basic.json"]["analysis_controls.enable_heat_advection"] = False
    return case


def radiation() -> dict:
    """Heat alone: 10 C at the bottom, long-wave exchange with a 0 C sky (the soil stays unfrozen) at the top."""
    case = conduction()
    case["Conditions.json"]["boundary_conditions"][3]["thermal"] = {
        "type": "radiation", "value_type": "constant", "values": [0.95, 0.0]}
    case["Conditions.json"]["boundary_conditions"][1]["thermal"] = {
        "type": "dirichlet", "value_type": "constant", "values": [10.0]}
    case["Output.json"]["history_output.variables"] = ["temperature", "thermal_conductivity"]
    return case


INFLOW = {"type": "flux", "value_type": "constant", "values": [1.0e-8]}

RAVIART_THOMAS, BREZZI_DOUGLAS_MARINI = "raviart_thomas", "brezzi_douglas_marini"

# name: (project, changes, check), or (project, changes, check, mesh of MESHES)
CASES: dict[str, tuple] = {
    "conduction": ("soil-column", [conduction()], "linear_temperature"),
    "radiation": ("soil-column", [radiation()], "radiation_balance"),
    "hydrostatic_mixed": ("soil-column", [isothermal("mixed", 0, "quadrature", ZERO_FLUX, 60.0)], "hydrostatic"),
    "hydrostatic_lagrange": ("soil-column", [isothermal("lagrange", 1, "quadrature", ZERO_FLUX, 60.0)],
                             "hydrostatic"),
    "water_table_mixed": ("soil-column", [water_table("mixed", 0, "quadrature")], "water_table"),
    "water_table_lagrange": ("soil-column", [water_table("lagrange", 1, "quadrature")], "water_table"),
    "layers_mixed": ("soil-layers", [layers("mixed", 0, "quadrature")], "layers"),
    "layers_lagrange": ("soil-layers", [layers("lagrange", 1, "quadrature")], "layers"),
    "inflow_mixed_lagrange": ("soil-column", [isothermal("mixed", 0, "quadrature", INFLOW, 1.0),
                                              isothermal("lagrange", 1, "quadrature", INFLOW, 1.0)],
                              "same_pressure"),
    "freezing_mixed": ("soil-column", [freezing(discretization("mixed", 0, "quadrature"))], "freezing"),
    "freezing_nodal": ("soil-column", [freezing(discretization("lagrange", 1, "nodal"))], "freezing"),
    "jacobian_mixed": ("soil-column", [jacobian(discretization("mixed", 0, "quadrature"))], "jacobian"),
    "jacobian_lagrange": ("soil-column", [jacobian(discretization("lagrange", 1, "quadrature"))], "jacobian"),
    "jacobian_nodal": ("soil-column", [jacobian(discretization("lagrange", 1, "nodal"))], "jacobian"),
    "jacobian_no_advection": ("soil-column", [no_advection(jacobian(discretization("mixed", 0, "quadrature")))],
                              "jacobian"),
    "atmosphere_surface": ("atmosphere-surface", [{}], "finite"),
    # Triangles and quadrilaterals in one mesh, cells that are no parallelograms, and degrees above the lowest.
    "cells_heat_1": ("soil-column", [heat(1)], "exact_temperature", "distorted"),
    "cells_heat_3": ("soil-column", [heat(3)], "exact_temperature", "distorted"),
    "cells_lagrange_1": ("soil-layers", [layers_flux("lagrange", 1)], "exact_flux", "distorted"),
    "cells_lagrange_2": ("soil-layers", [layers_flux("lagrange", 2)], "exact_flux", "halves"),
    "cells_mixed_0": ("soil-layers", [layers_flux("mixed", 0)], "exact_flux", "distorted"),
    "cells_mixed_1": ("soil-layers", [layers_flux("mixed", 1, RAVIART_THOMAS)], "exact_flux", "distorted"),
    "cells_mixed_2": ("soil-layers", [layers_flux("mixed", 2)], "exact_flux", "halves"),
    "refined_lagrange_2": ("soil-layers", [layers_flux("lagrange", 2)], "exact_flux", "refined"),
    "refined_mixed_1": ("soil-layers", [layers_flux("mixed", 1)], "exact_flux", "refined"),
    "cells_mixed_quadrilaterals": ("soil-layers", [layers_flux("mixed", 1)], "exact_flux", "quadrilaterals"),
    "triangles_bdm_1": ("soil-layers", [layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI)], "exact_flux"),
    "triangles_bdm_2": ("soil-layers", [layers_flux("mixed", 1, BREZZI_DOUGLAS_MARINI)], "exact_flux"),
    "cells_jacobian_mixed": ("soil-column", [jacobian(discretization("mixed", 1, "quadrature"))], "jacobian", "distorted"),
    "cells_jacobian_nodal": ("soil-column", [jacobian(discretization("lagrange", 1, "nodal"))], "jacobian", "distorted"),
    "cells_freezing_mixed": ("soil-column", [freezing(discretization("mixed", 0, "quadrature"))], "freezing", "distorted"),
    "cells_freezing_nodal": ("soil-column", [freezing(discretization("lagrange", 1, "nodal"))], "freezing", "distorted"),
    # What a field file says about its own mesh: point data in the default format, cell data in the one it names.
    "field_file_points": ("soil-column", [heat(1)], "field_file_points", "distorted"),
    "field_file_cells": ("soil-layers", [still_layers()], "field_file_cells", "distorted"),
    "refuse_bdm_quadrilaterals": ("soil-layers", [layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI)], "refused", "mixed"),
    "refuse_flux_space_lagrange": ("soil-layers", [layers_flux("lagrange", 1, RAVIART_THOMAS)], "refused"),
    "refuse_mixed_heat": ("soil-column", [{"Basic.json": {"discretization_settings.thermal":
                                                          discretization("mixed", 0, "quadrature")}}],
                          "refused"),
    "refuse_nodal_isothermal": ("soil-column", [isothermal("lagrange", 1, "nodal", ZERO_FLUX, 1.0)], "refused"),
    "refuse_vapour": ("soil-column", [{"Basic.json": {"analysis_controls.enable_vapor_transport": True}}],
                      "refused"),
    "refuse_segregation": ("soil-column", [{"Basic.json": {"materials": None}}], "refused_segregation"),
}


def set_path(document: dict, path: str, value) -> None:
    if path == "materials" and value is None:
        # Switch on segregation in every material of the project.
        for material in document["materials"]:
            material["phase_change"]["equilibrium_model"]["segregation"] = True
        return
    keys = path.split(".")
    for key in keys[:-1]:
        document = document.setdefault(key, {})
    document[keys[-1]] = value


def prepare(project: str, changes: dict, directory: Path) -> Path:
    if directory.exists():
        shutil.rmtree(directory)
    shutil.copytree(PROJECTS / project / "Input", directory / "Input")
    for file_name, edits in changes.items():
        path = directory / "Input" / file_name
        document = json.loads(path.read_text())
        for key, value in edits.items():
            set_path(document, key, value)
        path.write_text(json.dumps(document, indent=4))
    return directory


def run(directory: Path, arguments: argparse.Namespace, refinements: int = 0) -> subprocess.CompletedProcess:
    command = [arguments.mpirun, "-n", str(arguments.ranks), str(arguments.ftcms.resolve())]
    environment = dict(os.environ, FTCMS_PROJECT_PATH=str(directory))
    if refinements > 0:
        environment["PETSC_OPTIONS"] = f"-ftcms_refine {refinements}"
    with open(directory / "run.log", "w") as log:
        return subprocess.run(command, cwd=directory, env=environment, stdout=log, stderr=subprocess.STDOUT)


def last_row(directory: Path, code: str) -> list[float]:
    """The final line of Output/obsf_<code>.dat: time, then one value per observation."""
    rows = [line.split() for line in (directory / "Output" / f"obsf_{code}.dat").read_text().splitlines()
            if line and not line.startswith(("#", "Time"))]
    return [float(value) for value in rows[-1]]


class Hdf5:
    """The datasets of an HDF5 file, through the library FTCMS itself links: the tests use no Python package."""

    def __init__(self, path: Path, ftcms: Path) -> None:
        linked = subprocess.run(["ldd", str(ftcms)], capture_output=True, text=True, check=True).stdout.splitlines()
        self.library = ctypes.CDLL(next(line.split()[2] for line in linked if "libhdf5.so" in line))
        for name, result, arguments in (
                ("H5Fopen", ctypes.c_int64, [ctypes.c_char_p, ctypes.c_uint, ctypes.c_int64]),
                ("H5Dopen2", ctypes.c_int64, [ctypes.c_int64, ctypes.c_char_p, ctypes.c_int64]),
                ("H5Dget_space", ctypes.c_int64, [ctypes.c_int64]),
                ("H5Sget_simple_extent_dims", ctypes.c_int, [ctypes.c_int64, ctypes.c_void_p, ctypes.c_void_p]),
                ("H5Dread", ctypes.c_int, [ctypes.c_int64] * 5 + [ctypes.c_void_p])):
            function = getattr(self.library, name)
            function.restype, function.argtypes = result, arguments
        self.library.H5open()
        self.types = {ctypes.c_double: ctypes.c_int64.in_dll(self.library, "H5T_NATIVE_DOUBLE_g").value,
                      ctypes.c_int: ctypes.c_int64.in_dll(self.library, "H5T_NATIVE_INT_g").value}
        self.file = self.library.H5Fopen(str(path).encode(), 0, 0)
        if self.file < 0:
            raise OSError(f"{path} is not a readable HDF5 file")

    def read(self, name: str, kind=ctypes.c_double) -> tuple[list, list]:
        """The shape of a dataset and its values, in the order of the file."""
        dataset = self.library.H5Dopen2(self.file, name.encode(), 0)
        if dataset < 0:
            raise KeyError(name)
        extent = (ctypes.c_uint64 * 8)()
        rank = self.library.H5Sget_simple_extent_dims(self.library.H5Dget_space(dataset), extent, None)
        shape = list(extent[:rank])
        values = (kind * math.prod(shape))()
        if self.library.H5Dread(dataset, self.types[kind], 0, 0, 0, values) < 0:
            raise OSError(f"{name} could not be read")
        return shape, list(values)


XDMF_CORNERS = {4: 3, 5: 4}


def read_mesh(file: Hdf5) -> tuple[list, list]:
    """The points of a field file and the mean of the corners of each of its cells."""
    (_, width), values = file.read("/mesh/points")
    points = [values[k:k + width] for k in range(0, len(values), width)]
    _, stream = file.read("/mesh/cells", ctypes.c_int)
    centroids, k = [], 0
    while k < len(stream):
        corners = [points[vertex] for vertex in stream[k + 1:k + 1 + XDMF_CORNERS[stream[k]]]]
        centroids.append([sum(axis) / len(corners) for axis in zip(*corners)])
        k += 1 + len(corners)
    return points, centroids


def check_field_file(directory: Path, ftcms: Path, quantity: str, on_points: bool, value, tolerance: float) -> bool:
    """Every time of `Out.xdmf` is in `Out.h5`, and the last holds `value(z)` where the mesh of the file says it does."""
    files = directory / "Output" / "Files"
    grids = ElementTree.parse(files / "Out.xdmf").getroot().findall("./Domain/Grid/Grid")
    file = Hdf5(files / "Out.h5", ftcms)
    points, centroids = read_mesh(file)
    ok = expect("times", len(grids), 2, 0) and expect("last time [day]", float(grids[-1].find("Time").get("Value")),
                                                      last_row(directory, "T" if on_points else "P")[0], 1.0e-12)
    for grid in grids:
        ok = expect("cells", int(grid.find("Topology").get("NumberOfElements")), len(centroids), 0) and ok
        for item in grid.iter("DataItem"):
            name, dimensions = item.text.strip(), [int(size) for size in item.get("Dimensions").split()]
            shape, _ = file.read(name.removeprefix("Out.h5:"), ctypes.c_int if name.endswith("cells") else ctypes.c_double)
            if not name.startswith("Out.h5:") or shape != dimensions:
                print(f"{name}: {shape} in the file, {dimensions} in Out.xdmf -> FAIL")
                ok = False
    attribute = next(item for item in grids[-1].findall("Attribute") if item.get("Name") == quantity)
    where, group = (points, "points") if on_points else (centroids, "cells")
    values = file.read(f"/steps/{len(grids) - 1:06d}/{group}/{quantity}")[1]
    ok = expect("centre", attribute.get("Center") == ("Node" if on_points else "Cell"), True, 0) and ok
    ok = expect("values", len(values), len(where), 0) and ok
    worst = max(abs(actual - value(z)) for actual, (_, z) in zip(values, where))
    return expect(f"largest error of {quantity}", worst, 0.0, tolerance) and ok


def expect(name: str, actual: float, expected: float, tolerance: float) -> bool:
    ok = math.isfinite(actual) and abs(actual - expected) <= tolerance
    print(f"{name}: expected {expected:.6g} +- {tolerance:.3g}, actual {actual:.6g} -> {'pass' if ok else 'FAIL'}")
    return ok


def check(kind: str, directories: list[Path], results: list[subprocess.CompletedProcess], ftcms: Path) -> bool:
    if kind == "refused_segregation":
        kind = "refused"
    if kind == "refused":
        log = (directories[0] / "run.log").read_text()
        ok = results[0].returncode != 0 and ("Not implemented" in log or "not implemented" in log
                                             or "not solved" in log)
        print(f"refusal: exit {results[0].returncode}, message {'found' if ok else 'missing'} -> "
              f"{'pass' if ok else 'FAIL'}")
        return ok
    if any(result.returncode != 0 for result in results):
        print(f"run failed with exit {[result.returncode for result in results]}; see run.log")
        return False
    if kind == "linear_temperature":
        temperature = last_row(directories[0], "T")
        # Observations at z = 0.19, 0.10, 0.01 m between 10 C at 0.2 m and 2 C at 0 m.
        return all(expect(f"T(z={z})", temperature[k + 1], 2.0 + 8.0 * z / 0.2, 2.0e-3)
                   for k, z in enumerate((0.19, 0.10, 0.01)))
    if kind == "exact_temperature":
        temperature = last_row(directories[0], "T")
        return all(expect(f"T(z={z})", temperature[k + 1], 2.0 + 8.0 * z / HEIGHT, 1.0e-6)
                   for k, z in enumerate((0.19, 0.10, 0.01)))
    if kind == "field_file_points":
        return check_field_file(directories[0], ftcms, "temperature", True, lambda z: 2.0 + 8.0 * z / HEIGHT, 1.0e-6)
    if kind == "field_file_cells":
        return check_field_file(directories[0], ftcms, "pressure", False, lambda z: 1.0e4 - DENSITY * GRAVITY * z, 1.0e-6)
    if kind == "exact_flux":
        flux = last_row(directories[0], "Flux")[1:]
        # Three components per observation: none along the layers, the inflow of 2e-7 m/s down through them.
        return all([expect(f"q_{axis} at observation {k // 3 + 1} [m/s]", value, -2.0e-7 if axis == "z" else 0.0, 2.0e-17)
                    for k, value in enumerate(flux) for axis in ["xyz"[k % 3]]])
    if kind == "radiation_balance":
        temperature = last_row(directories[0], "T")
        conductivity = last_row(directories[0], "TC")
        # Observations at z = 0.19 and 0.10 m; the profile is linear at steady state.
        gradient = (temperature[1] - temperature[2]) / (0.19 - 0.10)
        surface = temperature[1] + gradient * (0.20 - 0.19)
        conducted = conductivity[1] * gradient
        radiated = -0.95 * 5.670374419e-8 * ((surface + 273.15) ** 4 - (0.0 + 273.15) ** 4)
        return expect("conducted heat at the surface [W/m2]", conducted, radiated, 0.02 * abs(radiated))
    if kind == "hydrostatic":
        pressure = last_row(directories[0], "P")
        head_difference = -DENSITY * GRAVITY * (0.19 - 0.01)
        return expect("p(0.19) - p(0.01) [Pa]", pressure[1] - pressure[3], head_difference,
                      0.02 * abs(head_difference))
    if kind == "water_table":
        pressure = last_row(directories[0], "P")
        # Hydrostatic above the base: p(z) = p_base - rho g z at z = 0.19, 0.10, 0.01 m.
        return all(expect(f"p(z={z}) [Pa]", pressure[k + 1], BASE_PRESSURE - DENSITY * GRAVITY * z, 0.03 * DENSITY
                          * GRAVITY * 0.2)
                   for k, z in enumerate((0.19, 0.10, 0.01)))
    if kind == "layers":
        pressure = last_row(directories[0], "P")
        head = [p / (DENSITY * GRAVITY) + z for p, z in zip(pressure[1:], LAYER_HEIGHTS)]
        # One flux through both layers, so the head gradients stand in the inverse ratio of the conductivities.
        upper = (head[0] - head[1]) / (LAYER_HEIGHTS[0] - LAYER_HEIGHTS[1])
        lower = (head[2] - head[3]) / (LAYER_HEIGHTS[2] - LAYER_HEIGHTS[3])
        return expect("upper / lower head gradient", upper / lower, LAYER_RATIO, 0.02 * LAYER_RATIO)
    if kind == "same_pressure":
        first, second = (last_row(directory, "P") for directory in directories)
        rise = abs(first[1] - (-44683.6901))
        return all(expect(f"pressure at observation {k}", first[k], second[k], 0.05 * rise + 1.0)
                   for k in range(1, len(first)))
    if kind == "freezing":
        temperature = last_row(directories[0], "T")
        ice = last_row(directories[0], "Qi")
        ok = all(math.isfinite(value) for value in temperature + ice)
        ok = ok and temperature[1] < temperature[3] and ice[1] > 0.0
        print(f"freezing: top T {temperature[1]:.4g} C below base {temperature[3]:.4g} C, top ice {ice[1]:.4g}"
              f" -> {'pass' if ok else 'FAIL'}")
        return ok
    if kind == "jacobian":
        # PETSc prints "||J - Jfd||_F/||J||_F = <ratio>, ||J - Jfd||_F = <norm>" per assembled Jacobian.
        log = (directories[0] / "run.log").read_text().splitlines()
        ratios = [float(line.split("=")[1].split(",")[0]) for line in log if "||J - Jfd||_F/||J||_F =" in line]
        # Agreement is to the truncation of the differences, 6e-9 for a mixed Jacobian, whose norm is that of its flux
        # rows, and 7e-5 for a Lagrange one; a missing water block is fifty times that.
        space = json.loads((directories[0] / "Input" / "Basic.json").read_text())["discretization_settings"]["hydraulic"]["space"]
        return bool(ratios) and expect(f"largest ||J - Jfd||/||J|| of {len(ratios)}", max(ratios), 0.0,
                                       5.0e-8 if space == "mixed" else 5.0e-4)
    if kind == "finite":
        temperature = last_row(directories[0], "T")
        ok = all(math.isfinite(value) for value in temperature)
        print(f"finite observations {temperature} -> {'pass' if ok else 'FAIL'}")
        return ok
    raise ValueError(kind)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case", choices=sorted(CASES))
    parser.add_argument("--ftcms", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--ranks", type=int, default=1)
    arguments = parser.parse_args()

    project, changes, kind, *mesh = CASES[arguments.case]
    directories, results = [], []
    for index, change in enumerate(changes):
        directory = prepare(project, change,
                            arguments.work.resolve() / f"{arguments.case}_np{arguments.ranks}_{index}")
        refinements = 0
        if mesh:
            cells, distortion, refinements = MESHES[mesh[0]]
            settings = json.loads((directory / "Input" / "Basic.json").read_text())
            write_mesh(directory / "Input" / settings["geometry_settings"]["mesh_file_name"], cells, distortion,
                       upper=settings["materials"][-1]["id"])
        directories.append(directory)
        results.append(run(directory, arguments, refinements))
    return 0 if check(kind, directories, results, arguments.ftcms) else 1


if __name__ == "__main__":
    sys.exit(main())
