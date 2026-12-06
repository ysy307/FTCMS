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
import collections
import copy
import ctypes
import itertools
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
          "quadrilaterals": ("quadrilaterals", 0.25, 0), "refined": ("mixed", 0.25, 2),
          "rectangles": ("quadrilaterals", 0.0, 0), "triangles": ("triangles", 0.25, 0),
          # Small enough for a difference of the residual per unknown: how many cells each way.
          "tiny": ("mixed", 0.25, 0, 2, 3), "tiny_triangles": ("triangles", 0.25, 0, 2, 3),
          # The column's axis: segments along z, unequal or as the rows of "rectangles".
          "line": ("line", 0.25, 0), "line_rows": ("line", 0.0, 0),
          # The plane's cells moved along y (G8c): hexahedra, the plane's triangles as prisms, six tetrahedra a hexahedron.
          "hexahedra": ("hexahedra", 0.25, 0), "boxes": ("hexahedra", 0.0, 0), "tetrahedra": ("tetrahedra", 0.0, 0),
          "prisms": ("prisms", 0.25, 0), "pyramids": ("pyramids", 0.0, 0),
          "tiny_hexahedra": ("hexahedra", 0.25, 0, 2, 3), "tiny_tetrahedra": ("tetrahedra", 0.0, 0, 2, 3),
          # One cell across: what the rates of errors of a flow along z need, at an eighth of the column's cost. PETSc's
          # regular refinement leaves tetrahedra six times flatter than Kuhn's, so finer boxes are split instead.
          "slab": ("hexahedra", 0.25, 0, 1, 10, 1),
          **{f"slab_tetrahedra_{k}": ("tetrahedra", 0.0, 0, 2 ** k, 10 * 2 ** k, 2 ** k) for k in range(3)}}


def write_mesh(path: Path, cells: str, distortion: float, upper: int, nx: int = 4, nz: int = 10, ny: int = 2) -> None:
    """The column as a Gmsh 2.2 file; material 1, and `upper` in its upper half, whose bottom stays a straight line.

    A line is the column's axis at x = WIDTH / 2, its segments as the rows of the plane's cells, their ends the bottom (3)
    and the top (5). A solid is the plane's cells moved along y over DEPTH in ny layers, a tetrahedron or a pyramid six
    of each hexahedron, and its faces the bottom (3), the top (5) and the sides (2 at x = 0 or y = 0, 4 at the others).
    """
    def number(i: int, j: int) -> int:
        return j * (nx + 1) + i + 1

    def height(i: int, j: int) -> float:
        z = HEIGHT * j / nz
        if 0 < j < nz and 2 * j != nz:
            z += distortion * HEIGHT / nz * math.cos(1.9 * j - 2.1 * i)
        return z

    def across(i: int, j: int) -> float:
        x = WIDTH * i / nx
        if 0 < i < nx:
            x += distortion * WIDTH / nx * math.sin(2.3 * j + 1.7 * i)
        return x

    def row(plane: str, j: int) -> list:
        """The plane's cells of row j, each turned to start at another corner."""
        elements = []
        for i in range(nx):
            material = upper if 2 * j >= nz else 1
            corners = [number(i, j), number(i + 1, j), number(i + 1, j + 1), number(i, j + 1)]
            turned = corners[(i + j) % 4:] + corners[:(i + j) % 4]
            if plane == "triangles" or (plane == "mixed" and (i + 2 * j) % 3 == 0) or (plane == "halves" and 2 * j < nz):
                elements += [(2, material, turned[:3]), (2, material, [turned[0], turned[2], turned[3]])]
            else:
                elements.append((3, material, turned))
        return elements

    if cells == "line":
        node_lines = [f"{j + 1} {WIDTH / 2:.17g} 0 {height(1, j):.17g}" for j in range(nz + 1)]
        elements = [(15, 3, [1]), (15, 5, [nz + 1])] + [(1, upper if 2 * j >= nz else 1, [j + 1, j + 2]) for j in range(nz)]
    elif cells in SOLIDS:
        node_lines, elements = solid(cells, row, nx, ny, nz, across, height)
    else:
        node_lines, elements = [], []
        for j in range(nz + 1):
            for i in range(nx + 1):
                node_lines.append(f"{number(i, j)} {across(i, j):.17g} 0 {height(i, j):.17g}")
        for i in range(nx):
            elements += [(1, 3, [number(i, 0), number(i + 1, 0)]), (1, 5, [number(i, nz), number(i + 1, nz)])]
        for j in range(nz):
            elements += [(1, 2, [number(0, j), number(0, j + 1)]), (1, 4, [number(nx, j), number(nx, j + 1)])]
            elements += row(cells, j)
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str(len(node_lines))] + node_lines
    lines += ["$EndNodes", "$Elements", str(len(elements))]
    lines += [f"{k} {kind} 2 {group} {group} " + " ".join(map(str, nodes))
              for k, (kind, group, nodes) in enumerate(elements, 1)]
    path.write_text("\n".join(lines + ["$EndElements", ""]))


DEPTH = WIDTH / 2
# The plane's cells a solid moves along y: hexahedra from quadrilaterals, prisms from triangles.
SOLIDS = {"hexahedra": "quadrilaterals", "prisms": "triangles", "tetrahedra": "quadrilaterals", "pyramids": "quadrilaterals"}
# Gmsh's faces of a tetrahedron (4), a hexahedron (5), a prism (6) and a pyramid (7), as positions of their nodes.
FACES = {4: [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)],
         5: [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],
         6: [(0, 1, 2), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
         7: [(0, 1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]}


def solid(cells: str, row, nx: int, ny: int, nz: int, across, height) -> tuple[list, list]:
    """Nodes and elements of the plane's cells moved along y, each turned to a positive volume, and the outer faces.

    Tetrahedra split every hexahedron of rectangles along its diagonal from the lowest corner (Kuhn), so that
    neighbours split a shared face alike; pyramids join its faces to its centre.
    """
    plane = SOLIDS[cells]
    layer = (nx + 1) * (nz + 1)
    points = {k * layer + j * (nx + 1) + i + 1: (across(i, j), DEPTH * k / ny, height(i, j))
              for k in range(ny + 1) for j in range(nz + 1) for i in range(nx + 1)}

    def positive(nodes: list, apex: int) -> list:
        # The volume of the first corner's three edges: to the second, the last of the base and the apex.
        a, b, c, d = (points[n] for n in (nodes[0], nodes[1], nodes[apex - 1], nodes[apex]))
        u, v, w = ([q - p for p, q in zip(a, e)] for e in (b, c, d))
        volume = (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
                  + u[2] * (v[0] * w[1] - v[1] * w[0]))
        if volume > 0.0:
            return nodes
        return nodes[:apex][::-1] + nodes[apex:][::-1] if len(nodes) > 4 else [nodes[1], nodes[0]] + nodes[2:]

    elements = []
    for k in range(ny):
        for j in range(nz):
            if cells in ("tetrahedra", "pyramids"):
                for i in range(nx):
                    material = row(plane, j)[i][1]
                    corner = {(a, b, c): (k + b) * layer + (j + c) * (nx + 1) + i + a + 1
                              for a in (0, 1) for b in (0, 1) for c in (0, 1)}
                    if cells == "pyramids":
                        centre = len(points) + 1
                        points[centre] = tuple(sum(points[n][d] for n in corner.values()) / 8 for d in range(3))
                        for axis, side in itertools.product(range(3), (0, 1)):
                            base = []
                            for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
                                key = [a, b]
                                key.insert(axis, side)
                                base.append(corner[tuple(key)])
                            elements.append((7, material, positive(base + [centre], 4)))
                        continue
                    for order in itertools.permutations(range(3)):
                        path, step = [(0, 0, 0)], [0, 0, 0]
                        for axis in order:
                            step[axis] = 1
                            path.append(tuple(step))
                        elements.append((4, material, positive([corner[q] for q in path], 3)))
                continue
            for kind, material, corners in row(plane, j):
                lower = [n + k * layer for n in corners]
                upper = [n + layer for n in lower]
                elements.append((6, material, positive(lower + upper, 3)) if kind == 2
                                else (5, material, positive(lower + upper, 4)))
    # A face of one cell is outer; its place names its group.
    count = collections.Counter(frozenset(nodes[q] for q in face) for kind, _, nodes in elements for face in FACES[kind])
    outer = []
    for kind, _, nodes in elements:
        for face in FACES[kind]:
            ends = [nodes[q] for q in face]
            if count[frozenset(ends)] > 1:
                continue
            x, y, z = (set(round(points[n][d], 12) for n in ends) for d in range(3))
            group = (3 if z == {0.0} else 5 if z == {HEIGHT} else 2 if {0.0} in (x, y)
                     else 4)
            outer.append((2 if len(ends) == 3 else 3, group, ends))
    return [f"{n} {x:.17g} {y:.17g} {z:.17g}" for n, (x, y, z) in points.items()], outer + elements


INNER, OUTER, ARC_DEPTH = 0.1, 0.2, 0.02
# Gmsh's element types of the cells of a curved mesh by shape and order, and of the lines and the quadrilaterals that
# bound them; a line of order 3 lists its ends, then its inner nodes from the first end.
ARC_TYPES = {("quadrilaterals", 1): 3, ("quadrilaterals", 2): 10, ("quadrilaterals", 3): 36, ("triangles", 1): 2,
             ("triangles", 2): 9, ("triangles", 3): 21, ("hexahedra", 1): 5, ("hexahedra", 2): 12}
LINE_TYPES, FACE_TYPES = {1: 1, 2: 8, 3: 26}, {1: 3, 2: 10}
# Gmsh's edges and faces of a hexahedron, as positions of its corners, in the order of its nodes of order 2.
HEXAHEDRON_EDGES = [(0, 1), (0, 3), (0, 4), (1, 2), (1, 5), (2, 3), (2, 6), (3, 7), (4, 5), (4, 7), (5, 6), (6, 7)]
HEXAHEDRON_FACES = [(0, 3, 2, 1), (0, 1, 5, 4), (0, 4, 7, 3), (1, 2, 6, 5), (2, 3, 7, 6), (4, 5, 6, 7)]


def write_annulus(path: Path, cells: str, order: int, level: int) -> None:
    """A quarter of the ring between the radii INNER and OUTER in the x-z plane, centred at the origin, as a Gmsh 2.2
    file of cells of `order`: 2 x 3 cells, radial by angular, halved `level` times, each of them two triangles if
    `cells` says so, or moved along y over ARC_DEPTH as hexahedra. Its nodes lie on a lattice of polar coordinates
    `order` times finer, so a cell of order 1 has straight sides between the points of the circles (`cells` mixed
    splits every other angular row into triangles); the inner arc is 3,
    the outer one 5, the sides 2 at z = 0 or y = 0 and 4 at the others."""
    nr, nt, ny = 2 * 2 ** level, 3 * 2 ** level, 1 if cells == "hexahedra" else 0
    lattice = (order * nr + 1, order * nt + 1, order * ny + 1)
    node = {}
    for k in range(lattice[2]):
        for j in range(lattice[1]):
            for i in range(lattice[0]):
                radius, angle = INNER + (OUTER - INNER) * i / (lattice[0] - 1), math.pi / 2 * j / (lattice[1] - 1)
                node[i, j, k] = (len(node) + 1, radius * math.cos(angle), ARC_DEPTH * k / max(1, lattice[2] - 1),
                                 radius * math.sin(angle))

    def number(*point) -> int:
        return node[tuple(point) + (0,) * (3 - len(point))][0]

    def along(a: tuple, b: tuple) -> list:
        """The lattice points from a to b, ends first, then the inner ones from a."""
        steps = [tuple(p + (q - p) * t // order for p, q in zip(a, b)) for t in range(order + 1)]
        return [steps[0], steps[-1]] + steps[1:-1]

    def polygon(corners: list) -> list:
        """The nodes of a triangle or a quadrilateral of lattice corners: corners, the inner nodes of each side, then
        the inside, which order 3 has as a quadrilateral of order 1 or the triangle's centre."""
        nodes = list(corners) + [p for a, b in zip(corners, corners[1:] + corners[:1]) for p in along(a, b)[2:]]
        if order == 2 and len(corners) == 4:
            nodes.append(tuple(sum(c) // 4 for c in zip(*corners)))
        elif order == 3 and len(corners) == 4:
            nodes += [tuple((2 * a + b) // 3 for a, b in zip(corners[q], corners[(q + 2) % 4])) for q in range(4)]
        elif order == 3:
            nodes.append(tuple(sum(c) // 3 for c in zip(*corners)))
        return nodes

    elements = []
    for k in range(max(1, ny)):
        for j in range(nt):
            for i in range(nr):
                quad = [(order * (i + a), order * (j + b), order * k) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]
                if cells == "hexahedra":
                    # Radial by angular is clockwise seen along +y: the base reversed has the volume above it.
                    corners = quad[::-1] + [(a, b, c + order) for a, b, c in quad[::-1]]
                    middle = [tuple((p + q) // 2 for p, q in zip(corners[a], corners[b])) for a, b in HEXAHEDRON_EDGES]
                    faces = [tuple(sum(corners[q][d] for q in face) // 4 for d in range(3)) for face in HEXAHEDRON_FACES]
                    centre = tuple(sum(c[d] for c in corners) // 8 for d in range(3))
                    elements.append((ARC_TYPES[cells, order], 1, corners + (middle + faces + [centre] if order == 2 else [])))
                elif cells == "triangles" or cells == "mixed" and j % 2:
                    kind = ARC_TYPES["triangles", order]
                    elements += [(kind, 1, polygon([quad[0], quad[1], quad[2]])),
                                 (kind, 1, polygon([quad[0], quad[2], quad[3]]))]
                else:
                    elements.append((ARC_TYPES["quadrilaterals", order], 1, polygon(quad)))
    edges = []
    for j in range(nt):
        for i, group in ((0, 3), (nr, 5)):
            a, b = (order * i, order * j, 0), (order * i, order * (j + 1), 0)
            if ny:
                edges.append((FACE_TYPES[order], group, polygon([a, b, b[:2] + (order,), a[:2] + (order,)])))
            else:
                edges.append((LINE_TYPES[order], group, along(a, b)))
    for i in range(nr):
        for j, group in ((0, 2), (nt, 4)):
            a, b = (order * i, order * j, 0), (order * (i + 1), order * j, 0)
            if ny:
                edges.append((FACE_TYPES[order], group, polygon([a, b, b[:2] + (order,), a[:2] + (order,)])))
            else:
                edges.append((LINE_TYPES[order], group, along(a, b)))
    for j in range(nt if ny else 0):
        for i in range(nr):
            for k in (0, order):
                edges.append((FACE_TYPES[order], 2, polygon([(order * (i + a), order * (j + b), k)
                                                             for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))])))
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str(len(node))]
    lines += [f"{n} {x:.17g} {y:.17g} {z:.17g}" for n, x, y, z in node.values()]
    lines += ["$EndNodes", "$Elements", str(len(edges) + len(elements))]
    lines += [f"{k} {kind} 2 {group} {group} " + " ".join(str(number(*p)) for p in nodes)
              for k, (kind, group, nodes) in enumerate(edges + elements, 1)]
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


def layers_in_form(form: str) -> dict:
    """The two-layer flow with the water in one of its forms."""
    case = layers_flux("lagrange", 1)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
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


def heat(degree: int, space: str = "lagrange") -> dict:
    """The heat conduction in a space of any degree."""
    case = conduction()
    case["Basic.json"]["discretization_settings.thermal"] = discretization(space, degree, "quadrature")
    return case


def freezing(hydraulic: dict) -> dict:
    """The column cooled through its top until ice forms there."""
    return {"Basic.json": {"discretization_settings.hydraulic": hydraulic},
            "Conditions.json": {"time_controls.simulation_period": {"unit": "hour", "start": 0.0, "end": 8.0}},
            "Output.json": {"history_output.output_interval": {"unit": "hour", "value": 8.0},
                            "field_output.output_interval": {"unit": "hour", "value": 8.0}}}


def jacobian_in_forms(thermal: str, hydraulic: str, initial: float = -0.05) -> dict:
    """The same check with each equation in one of its forms.

    One short step: a Lagrange pressure does not pass the freezing of a whole cell at once, in any form of the heat.
    """
    case = in_forms(chilled(jacobian(discretization("lagrange", 1, "quadrature")), -0.5), thermal, hydraulic)
    case["Conditions.json"] |= {"time_controls.simulation_period": {"unit": "second", "start": 0.0, "end": 60.0},
                                "time_controls.time_stepping.initial_step": 30.0,
                                "initial_conditions.thermal.value": initial}
    return case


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


def on_line(case: dict, mesh: str = "line") -> dict:
    """The same case on the column's axis: a one-dimensional analysis along z, on a mesh of MESHES."""
    case = copy.deepcopy(case)
    case.setdefault("Basic.json", {}).update({"simulation_settings.calculate_type": 1, "simulation_settings.axes": "z"})
    return case | {"mesh": mesh}


def on_solid(case: dict, mesh: str = "hexahedra") -> dict:
    """The same case on the column moved along y: a three-dimensional analysis, on a mesh of MESHES."""
    case = copy.deepcopy(case)
    case.setdefault("Basic.json", {}).update({"simulation_settings.calculate_type": 3, "simulation_settings.axes": "xyz"})
    return case | {"mesh": mesh}


def on_slab(case: dict) -> dict:
    """The same case on the slab of hexahedra, refined by PETSc."""
    return on_solid(case, "slab")


def on_tetrahedra(case: dict) -> dict:
    """The same case on the slab of tetrahedra, its refinements split from finer boxes."""
    return on_solid(case, f"slab_tetrahedra_{case.get('refinements', 0)}") | {"refinements": 0}


# Where the curved meshes are compared: a low-discrepancy set inside the ring, a tenth of its width off its circles, so
# that the coarsest straight mesh, whose sides cut the circles, holds them too.
ARC_PROBES = [(radius * math.cos(angle), radius * math.sin(angle))
              for radius, angle in ((INNER + (OUTER - INNER) * (0.1 + 0.8 * ((0.5 + 0.7548776662466927 * k) % 1.0)),
                                     math.pi / 2 * ((0.5 + 0.5698402909980532 * k) % 1.0)) for k in range(1, 41))]


ARC_INFLOW = 50.0


def on_arcs(case: dict, cells: str, order: int, inflow: bool = False) -> list[dict]:
    """The steady conduction of a case between 2 C on the inner circle and 10 C on the outer one, or ARC_INFLOW W/m2
    in through it, on the ring's mesh of cells of `order` halved none, one and two times, observed at ARC_PROBES."""
    case = copy.deepcopy(case)
    if inflow:
        case["Conditions.json"]["boundary_conditions"][3] = condition(5, {"type": "flux", "value_type": "constant",
                                                                          "values": [ARC_INFLOW]}, ZERO_FLUX)
    case = steady(observed(case, ["temperature"] + ["thermal_conductivity"] * inflow, ARC_PROBES))
    if cells == "hexahedra":
        case = on_solid(case)
    return [case | {"mesh": f"annulus_{cells}_{order}_{level}"} for level in range(3)]


def mesh_of(form: str) -> tuple:
    """The mesh of MESHES a form is verified on, none for the project's own triangles."""
    return {"volume": ("rectangles",), "crouzeix_raviart": ()}.get(form, ("distorted",))


INFLOW = {"type": "flux", "value_type": "constant", "values": [1.0e-8]}

RAVIART_THOMAS, BREZZI_DOUGLAS_MARINI = "raviart_thomas", "brezzi_douglas_marini"

# Each equation in one of its forms: the space and the degree.
FORMS = {"lagrange": ("lagrange", 1), "lagrange_2": ("lagrange", 2), "mixed": ("mixed", 0), "mixed_1": ("mixed", 1),
         "expanded": ("expanded_mixed", 0), "expanded_1": ("expanded_mixed", 1)}
# The forms that hold cells together across their faces, and Crouzeix-Raviart, whose cells share the means on them.
# An incomplete penalty form of an even degree converges one order short, so those of degree two are symmetric.
FACE_FORMS = {"discontinuous": ("discontinuous", 1), "discontinuous_2": ("discontinuous", 2, {"symmetry": "symmetric"}),
              "enriched": ("enriched_galerkin", 1), "enriched_2": ("enriched_galerkin", 2, {"symmetry": "symmetric"}),
              "local": ("local_discontinuous", 1),
              "local_2": ("local_discontinuous", 2), "volume": ("finite_volume", 0), "crouzeix_raviart": ("crouzeix_raviart", 1),
              "hybridized": ("hybridized", 0), "hybridized_1": ("hybridized", 1),
              "hybridized_tau": ("hybridized", 1, {"penalty": 1.0})}
# The face values of cell temperatures: the upwind cell's, the unlimited reconstruction and the six limited ones.
LIMITERS = ("upwind", "unlimited", "minmod", "van_leer", "van_albada", "superbee", "monotonized_central", "sine")
FACE_FORMS |= {f"volume_{limiter}": ("finite_volume", 0, {"limiter": limiter}) for limiter in LIMITERS}
ALL_FORMS = FORMS | FACE_FORMS
# The forms with an element of their own on a segment; the face values of a reconstruction are no element.
LINE_FORMS = [form for form in ALL_FORMS if form != "crouzeix_raviart" and not form.startswith("volume_")]


def settings_of(form: str) -> dict:
    """The discretization settings of an equation in one of its forms."""
    space, degree, *keys = ALL_FORMS[form]
    return discretization(space, degree, "quadrature") | (keys[0] if keys else {})


def in_forms(case: dict, thermal: str, hydraulic: str) -> dict:
    """The same case with the heat and the water equation in the forms named."""
    for equation, form in (("thermal", thermal), ("hydraulic", hydraulic)):
        case["Basic.json"][f"discretization_settings.{equation}"] = settings_of(form)
    return case


def chilled(case: dict, top: float) -> dict:
    """The same case with a prescribed temperature at its top and none of the exchange that depends on the state."""
    dirichlet = {"type": "dirichlet", "value_type": "constant", "values": [top]}
    case["Conditions.json"]["boundary_conditions"] = [condition(2, ZERO_FLUX, ZERO_FLUX), condition(3, ZERO_FLUX, ZERO_FLUX),
                                                      condition(4, ZERO_FLUX, ZERO_FLUX), condition(5, dirichlet, ZERO_FLUX)]
    return case


def at_rest(thermal: str, hydraulic: str) -> dict:
    """Hydrostatic water above 2 kPa of suction at the base, and heat conducted through the moisture it leaves."""
    case = in_forms(conduction(), thermal, hydraulic)
    case["Basic.json"]["analysis_controls.calculate_hydraulic"] = True
    case["Conditions.json"] |= {"boundary_conditions": [
        condition(2, ZERO_FLUX, ZERO_FLUX),
        condition(3, {"type": "dirichlet", "value_type": "constant", "values": [2.0]},
                  {"type": "dirichlet", "value_type": "constant", "values": [REST_PRESSURE]}),
        condition(4, ZERO_FLUX, ZERO_FLUX),
        condition(5, {"type": "dirichlet", "value_type": "constant", "values": [10.0]}, ZERO_FLUX)],
        "initial_conditions.hydraulic.value": REST_PRESSURE}
    return steady(case)


def steady(case: dict) -> dict:
    """The same case taken to its steady state in a few long steps."""
    case["Conditions.json"] |= {"time_controls.simulation_period": {"unit": "second", "start": 0.0, "end": 1.0e10},
                                "time_controls.time_stepping": {"unit": "second", "initial_step": 1.0e7, "min_step": 1.0,
                                                                "max_step": 1.0e10},
                                "time_controls.adaptive_stepping.iteration_control.time_step_scale_up": 4.0,
                                "time_controls.adaptive_stepping.error_control.is_active": False}
    interval = {"unit": "second", "value": 1.0e10}
    case["Output.json"] |= {"history_output.output_interval": interval, "field_output.output_interval": interval}
    return case


def observed(case: dict, variables: list[str], points: list[tuple[float, float]]) -> dict:
    case["Output.json"] |= {"history_output.variables": variables,
                            "history_output.coordinates": [{"x": x, "y": 0.0, "z": z} for x, z in points]}
    return case


REST_PRESSURE, INFILTRATION = -2000.0, 1.0e-7
# What the soil conducts with, sampled at the Chebyshev points of the column at rest, where the pressure is known.
NUM_NODES = 24
NODES = [HEIGHT / 2 * (1.0 - math.cos(math.pi * k / (NUM_NODES - 1))) for k in range(NUM_NODES)]
# Where the solutions are compared: a low-discrepancy set, so that no mesh holds its points at a special place of a cell.
PROBES = [(WIDTH * (0.5 + 0.7548776662466927 * k) % WIDTH, HEIGHT * ((0.5 + 0.5698402909980532 * k) % 1.0)) for k in range(1, 121)]
SAMPLING = observed(at_rest("lagrange", "lagrange"), ["pressure", "thermal_conductivity", "hydraulic_conductivity"],
                    [(WIDTH / 2, z) for z in NODES])


def refined(case: dict, times: int) -> dict:
    return case | {"refinements": times}


def heat_order(thermal: str, hydraulic: str) -> list[dict]:
    """The sampled column, and the heat conducted through it on three meshes."""
    return [SAMPLING] + [refined(observed(at_rest(thermal, hydraulic), ["temperature"], PROBES), k) for k in range(3)]


def infiltration(hydraulic: str) -> dict:
    """Water that infiltrates steadily above 2 kPa of suction at the base."""
    case = isothermal("lagrange", 1, "quadrature", {"type": "flux", "value_type": "constant", "values": [INFILTRATION]}, 1.0)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(hydraulic)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = {"type": "dirichlet", "value_type": "constant",
                                                                      "values": [REST_PRESSURE]}
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = REST_PRESSURE
    return observed(steady(case), ["pressure", "water_flux"], PROBES)


def water_order(hydraulic: str) -> list[dict]:
    """The sampled column, and the infiltration on three meshes."""
    return [SAMPLING] + [refined(infiltration(hydraulic), k) for k in range(3)]


def carried(thermal: str, hydraulic: str) -> dict:
    """Heat conducted between 2 C and 10 C against the water that flows down through the saturated column."""
    case = at_rest(thermal, hydraulic)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = {"type": "dirichlet", "value_type": "constant",
                                                                      "values": [10000.0]}
    case["Conditions.json"]["boundary_conditions"][3]["hydraulic"] = {"type": "flux", "value_type": "constant", "values": [2.0e-6]}
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = 10000.0
    return refined(observed(case, ["temperature", "pressure", "water_flux"], [(0.04, 0.19), (0.04, 0.10), (0.04, 0.01)]), 1)


def frozen(thermal: str, hydraulic: str) -> dict:
    """The column chilled to -2 C at its top for two hours."""
    case = in_forms(chilled(freezing(discretization("lagrange", 1, "quadrature")), -2.0), thermal, hydraulic)
    hours = {"unit": "hour", "value": 2.0}
    case["Conditions.json"]["time_controls.simulation_period"] = {"unit": "hour", "start": 0.0, "end": 2.0}
    case["Output.json"] |= {"history_output.output_interval": hours, "field_output.output_interval": hours}
    return case


def fixed_steps(case: dict, seconds: float) -> dict:
    """The same case in steps of one length: two solvers of one discrete problem take the same steps."""
    case["Conditions.json"] |= {"time_controls.adaptive_stepping.is_active": False,
                                "time_controls.time_stepping.initial_step": seconds}
    return case


def frozen_face(thermal: str, hydraulic: str) -> dict:
    """Water at rest over a frozen face that is held at a pressure and at a temperature below zero, 2 C at the top.

    At rest the liquid pressure is hydrostatic, and where nothing is frozen it is the pore pressure: the column hangs on
    the liquid pressure of the face, which a tenth of a kelvin moves by more than the weight of ten metres of water.
    """
    case = at_rest(thermal, hydraulic)
    case["Conditions.json"]["boundary_conditions"][3]["thermal"] = {"type": "dirichlet", "value_type": "constant", "values": [2.0]}
    case["Conditions.json"]["boundary_conditions"][1]["thermal"] = {"type": "dirichlet", "value_type": "constant",
                                                                    "values": [FACE_TEMPERATURE]}
    return observed(case, ["pressure", "temperature"], [(0.04, 0.19), (0.04, 0.10)])


FACE_TEMPERATURE = -0.02


def jacobian_drained(form: str) -> dict:
    """The check at the onset of freezing over a base that is held at a pressure and not at a temperature."""
    case = jacobian_in_forms(form, form, -0.04)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = BASE_DIRICHLET
    return case


def jacobian_onset(form: str = "lagrange") -> dict:
    """Water drawn out of the top of a column held at the onset of freezing, its Jacobians checked against differences."""
    case = isothermal("lagrange", 1, "quadrature", {"type": "dirichlet", "value_type": "constant", "values": [-60000.0]}, 1.0)
    case["Basic.json"]["solver_settings.linear_solver.petsc_options"] = "-snes_test_jacobian"
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
    case["Conditions.json"] |= {"initial_conditions.thermal.value": -0.036,
                                "time_controls.simulation_period": {"unit": "second", "start": 0.0, "end": 600.0}}
    return case


def jacobian_carried(thermal: str, hydraulic: str) -> dict:
    """One step of the heat the flowing water carries, its Jacobians checked against differences."""
    case = carried(thermal, hydraulic) | {"refinements": 0}
    case["Basic.json"]["solver_settings.linear_solver.petsc_options"] = "-snes_test_jacobian"
    case["Conditions.json"]["time_controls.simulation_period"] = {"unit": "second", "start": 0.0, "end": 1.0e7}
    return case


def whole_lu(case: dict) -> dict:
    """The same case solved by one factorization of the whole system, where the faces alone would be solved."""
    case["Basic.json"]["solver_settings.linear_solver.petsc_options"] = "-pc_type lu -pc_factor_mat_solver_type mumps"
    return case


def jacobian_carried_off_switch(thermal: str, hydraulic: str) -> dict:
    """The same, started where no face that carries nothing has a difference of temperature across it.

    A flux given on a face unknown starts at zero there, the switch of the upwind temperature, where differences
    cannot measure the slope: the top starts at its own 10 C and the base, held at 10 kPa, from 9 kPa.
    """
    case = jacobian_carried(thermal, hydraulic)
    case["Conditions.json"] |= {"initial_conditions.thermal.value": 10.0, "initial_conditions.hydraulic.value": 9000.0}
    return case


def deep(thermal: str, hydraulic: str) -> dict:
    """A column frozen at -0.3 C and chilled to -0.6 C at its top: the temperature gradient alone draws the water."""
    case = frozen(thermal, hydraulic)
    case["Conditions.json"]["initial_conditions.thermal.value"] = -0.3
    case["Conditions.json"]["boundary_conditions"][3]["thermal"] = {"type": "dirichlet", "value_type": "constant", "values": [-0.6]}
    case["Conditions.json"]["time_controls.simulation_period"] = {"unit": "minute", "start": 0.0, "end": 30.0}
    return observed(case, ["temperature", "water_flux"], [(0.04, 0.19)])


def inflow_in_form(form: str) -> dict:
    """A day of the inflow at the top, with the water in one of its forms."""
    case = isothermal("lagrange", 1, "quadrature", INFLOW, 1.0)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
    return case


def inflow_steps(form: str) -> dict:
    """The day of inflow in steps of an hour, observed everywhere: the column takes it in, so its flux changes with depth."""
    return fixed_steps(observed(inflow_in_form(form), ["pressure"], PROBES), 3600.0)


CENTRES = (0.19, 0.11, 0.09, 0.01)


def hung(form: str) -> dict:
    """Water at rest below a pressure held at the top."""
    case = isothermal("lagrange", 1, "quadrature", BASE_DIRICHLET, 1.0)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = BASE_PRESSURE
    return observed(steady(case), ["pressure"], [(0.04, z) for z in CENTRES])


def jacobian_layers(form: str) -> dict:
    """An inflow into two unsaturated layers, its Jacobians checked against differences: the sides of their face differ."""
    case = isothermal("lagrange", 1, "quadrature", INFLOW, 1.0)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
    case["Basic.json"]["solver_settings.linear_solver.petsc_options"] = "-snes_test_jacobian"
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = BASE_PRESSURE
    case["Conditions.json"]["time_controls.simulation_period"] = {"unit": "second", "start": 0.0, "end": 600.0}
    return case


def warming(form: str) -> dict:
    """Six hours of heat alone between 10 C and 2 C, in one of its forms."""
    case = conduction()
    case["Basic.json"]["discretization_settings.thermal"] = settings_of(form)
    hours = {"unit": "hour", "value": 6.0}
    case["Conditions.json"]["time_controls.simulation_period"] = {"unit": "hour", "start": 0.0, "end": 6.0}
    case["Output.json"] |= {"history_output.output_interval": hours, "field_output.output_interval": hours}
    return case


def radiating(thermal: str) -> dict:
    """The long-wave exchange of the top with the heat in one of its forms: a flux that depends on the temperature there."""
    case = radiation()
    case["Basic.json"]["discretization_settings.thermal"] = settings_of(thermal)
    return steady(case)


def with_keys(case: dict, equation: str, **keys) -> dict:
    """The same case with more keys for one equation."""
    for key, value in keys.items():
        case["Basic.json"][f"discretization_settings.{equation}.{key}"] = value
    return case


def infiltrating(case: dict) -> dict:
    """The column at rest under water infiltrating steadily through its top, every phase conducting heat alike."""
    case["Conditions.json"]["boundary_conditions"][3]["hydraulic"] = {"type": "flux", "value_type": "constant", "values": [1.0e-6]}
    case["Basic.json"] |= {"materials.0.thermal_conductivity.value": [1.5] * 4, "materials.0.thermal_conductivity.params": []}
    return observed(steady(case), ["temperature", "pressure", "water_flux"], PROBES)


def jacobian_infiltrating(case: dict) -> dict:
    """The same column taken to its steady state, every Jacobian checked against differences."""
    case = infiltrating(case)
    case["Basic.json"]["solver_settings.linear_solver.petsc_options"] = "-snes_test_jacobian"
    return case


def nodal_pair(case: dict, degree: int, nodes: str | None = None) -> dict:
    """The same case with both equations in Lagrange of one degree and nodes, the water's laws evaluated at its nodes."""
    placed = {} if nodes is None else {"nodes": nodes}
    case["Basic.json"]["analysis_controls.calculate_thermal"] = True
    case["Basic.json"]["discretization_settings.thermal"] = discretization("lagrange", degree, "quadrature") | placed
    case["Basic.json"]["discretization_settings.hydraulic"] = discretization("lagrange", degree, "nodal") | placed
    return case


def heated(thermal: str) -> dict:
    """Heat alone between 2 C at the base and an inflow of 20 W/m2 at the top."""
    case = conduction()
    case["Basic.json"]["discretization_settings.thermal"] = settings_of(thermal)
    case["Conditions.json"]["boundary_conditions"][3]["thermal"] = {"type": "flux", "value_type": "constant", "values": [20.0]}
    return steady(observed(case, ["temperature", "thermal_conductivity"], [(0.04, 0.19), (0.04, 0.10), (0.04, 0.01)]))


def sides_unlisted(case: dict) -> dict:
    """The same case with no condition for its sides, which are closed all the same."""
    case["Conditions.json"]["boundary_conditions"] = [entry for entry in case["Conditions.json"]["boundary_conditions"]
                                                      if entry["id"] not in (2, 4)]
    return case


SEEPING_BASE = 5000.0
# The drying pressure lies far below the column's: PETSc's semismooth solve rounds a dry face's row against the distance
# to that bound, and 1e9 Pa leaves 4e-13 m/s through the small faces of a solid.
SEEPAGE = {"type": "seepage", "value_type": "constant", "values": [0.0, -1.0e6, 0.0]}
SEEPAGE_TABLE = {"type": "seepage", "value_type": "table",
                 "values": [{"time": time, "value": SEEPAGE["values"]} for time in (0.0, 1.0e14)]}


def seeping(form: str, base: float, seepage: dict = SEEPAGE) -> dict:
    """Water alone between a pressure held at the base and a seepage face at the top, observed at the centres of cells.

    Above SEEPING_BASE the hydrostatic pressure would pass zero below the top: the face seeps, the column is saturated and
    its pressure falls linearly to zero there. Below it the face stays dry and the water rests.
    """
    case = isothermal("lagrange", 1, "quadrature", seepage, 1.0)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = {"type": "dirichlet", "value_type": "constant",
                                                                      "values": [base]}
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = base
    case = steady(case)
    # So long that what the dry column still stores is no flux. The late steps of the bounded solve start at its
    # solution.
    case["Conditions.json"]["time_controls.simulation_period"]["end"] = 1.0e14
    case["Conditions.json"]["time_controls.time_stepping"]["max_step"] = 1.0e14
    interval = {"unit": "second", "value": 1.0e14}
    case["Output.json"] |= {"history_output.output_interval": interval, "field_output.output_interval": interval}
    return observed(case, ["pressure", "water_flux", "hydraulic_conductivity"], [(0.04, z) for z in CENTRES])


def seepage_pairs(forms: tuple) -> list[dict]:
    """Each form with the face seeping and with it dry."""
    return [seeping(form, base) for form in forms for base in (SEEPING_BASE, REST_PRESSURE)]


def exchanging_water(form: str) -> dict:
    """Saturated water rising from 10 kPa at the base and leaving through a Robin face at the top."""
    robin = {"type": "robin", "value_type": "constant", "values": [3.0e-10, 1000.0]}
    case = isothermal("lagrange", 1, "quadrature", robin, 1.0)
    case["Basic.json"]["discretization_settings.hydraulic"] = settings_of(form)
    case["Conditions.json"]["boundary_conditions"][1]["hydraulic"] = {"type": "dirichlet", "value_type": "constant",
                                                                      "values": [10000.0]}
    case["Conditions.json"]["initial_conditions.hydraulic.value"] = 10000.0
    return observed(steady(case), ["pressure", "hydraulic_conductivity"], [(0.04, z) for z in CENTRES])


def exchanging_heat(form: str, kind: str = "robin") -> dict:
    """Heat alone between 2 C at the base and an exchange with air at 20 C at the top, observed at the centres of cells."""
    case = conduction()
    case["Basic.json"]["discretization_settings.thermal"] = settings_of(form)
    case["Conditions.json"]["boundary_conditions"][3]["thermal"] = {"type": kind, "value_type": "constant",
                                                                    "values": [5.0, 20.0]}
    return observed(steady(case), ["temperature", "thermal_conductivity"], [(0.04, z) for z in CENTRES])


def radiating_at_centres(form: str) -> dict:
    """The long-wave exchange of the top observed at the centres of cells, where a number per cell is the value."""
    return observed(radiating(form), ["temperature", "thermal_conductivity"], [(0.04, z) for z in CENTRES])


def jacobian_exchange(thermal: str, hydraulic: str, water: dict) -> dict:
    """One short step at the onset of freezing, the top radiating and `water` its water's condition, Jacobians checked."""
    case = jacobian_in_forms(thermal, hydraulic)
    case["Conditions.json"]["boundary_conditions"][3]["thermal"] = {"type": "radiation", "value_type": "constant",
                                                                    "values": [0.95, -10.0]}
    case["Conditions.json"]["boundary_conditions"][3]["hydraulic"] = water
    return case


WATER_ROBIN = {"type": "robin", "value_type": "constant", "values": [3.0e-10, -30000.0]}


def atmosphere_in_forms(thermal: str, hydraulic: str) -> dict:
    """The assimilated surface with each equation in one of its forms: the heat exchanged with the air, the water seeping."""
    return in_forms({"Basic.json": {}}, thermal, hydraulic)


# The centres of the cells of the refined rectangles, from the base up, beside the middle of the column.
FRONT_POINTS = [(0.035, 0.005 + 0.01 * k) for k in range(20)]


def front(limiter: str) -> dict:
    """Water at 10 C that flows down at 0.5 mm/s into the column at 2 C, until its front is halfway down.

    Steps of 4 s, a quarter of a cell's crossing, at first order in time, which keeps a monotone scheme monotone.
    """
    case = fixed_steps(carried("volume", "volume"), 4.0)
    case["Basic.json"] |= {"discretization_settings.thermal": settings_of(f"volume_{limiter}"), "solver_settings.bdf_order": 1}
    case["Conditions.json"]["boundary_conditions"][3]["hydraulic"]["values"] = [5.0e-4]
    case["Conditions.json"] |= {"initial_conditions.thermal.value": 2.0,
                                "time_controls.simulation_period": {"unit": "second", "start": 0.0, "end": 160.0}}
    interval = {"unit": "second", "value": 160.0}
    case["Output.json"] |= {"history_output.output_interval": interval, "field_output.output_interval": interval}
    return observed(case, ["temperature"], FRONT_POINTS)


def front_width(profile: list[float]) -> float:
    """How far apart the front reaches 10 % and 90 % of the rise from 2 C to 10 C, from the base up."""
    def height(level: float) -> float:
        for (_, z0), (_, z1), t0, t1 in zip(FRONT_POINTS, FRONT_POINTS[1:], profile, profile[1:]):
            if t0 < level <= t1:
                return z0 + (level - t0) / (t1 - t0) * (z1 - z0)
        return math.nan
    return height(9.2) - height(2.8)


def to_round_off(case: dict) -> dict:
    """The case with each step solved to round-off, to compare it across dimensions: a step whose iterate lands at the
    relative tolerance stops in one dimension and takes one more iteration in another, and PETSc's nleqerr adds its
    simplified Newton update only where the norm of that update, which grows with the number of cells, is below the
    step tolerance."""
    case["Basic.json"] |= {"solver_settings.linear_solver.petsc_options": "-snes_rtol 1e-12"}
    return case


def freezing_in_steps(hydraulic: dict) -> dict:
    """The freezing in steps of one length: the plane's flux across the column is part of what the step controller
    measures."""
    return to_round_off(fixed_steps(freezing(hydraulic), 100.0))


# name: (project, changes, check), or (project, changes, check, mesh of MESHES)
# The plane's column checks a line and a solid repeat: the name, the project and the case.
COLUMNS = (
    ("conduction", "soil-column", conduction()),
    ("hydrostatic_mixed", "soil-column", isothermal("mixed", 0, "quadrature", ZERO_FLUX, 60.0)),
    ("hydrostatic_lagrange", "soil-column", isothermal("lagrange", 1, "quadrature", ZERO_FLUX, 60.0)),
    ("water_table_mixed", "soil-column", water_table("mixed", 0, "quadrature")),
    ("water_table_lagrange", "soil-column", water_table("lagrange", 1, "quadrature")),
    ("layers_mixed", "soil-layers", layers("mixed", 0, "quadrature")),
    ("layers_lagrange", "soil-layers", layers("lagrange", 1, "quadrature")),
    ("freezing_mixed", "soil-column", freezing_in_steps(discretization("mixed", 0, "quadrature"))),
    ("freezing_nodal", "soil-column", freezing_in_steps(discretization("lagrange", 1, "nodal"))),
    ("seepage_mixed", "soil-column", seeping("mixed", SEEPING_BASE)),
    ("seepage_lagrange", "soil-column", seeping("lagrange", SEEPING_BASE)))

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
    # BDM1 of a quadrilateral is its own space, beside triangles, on cells that are no parallelograms.
    "cells_bdm_1": ("soil-layers", [layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI)], "exact_flux", "distorted"),
    "cells_expanded_bdm_1": ("soil-layers", [layers_flux("expanded_mixed", 0, BREZZI_DOUGLAS_MARINI)], "exact_flux",
                             "distorted"),
    "cells_jacobian_mixed": ("soil-column", [jacobian(discretization("mixed", 1, "quadrature"))], "jacobian", "distorted"),
    "cells_jacobian_nodal": ("soil-column", [jacobian(discretization("lagrange", 1, "nodal"))], "jacobian", "distorted"),
    "cells_freezing_mixed": ("soil-column", [freezing(discretization("mixed", 0, "quadrature"))], "freezing", "distorted"),
    "cells_freezing_nodal": ("soil-column", [freezing(discretization("lagrange", 1, "nodal"))], "freezing", "distorted"),
    # Each equation in each of its forms: the rate of its errors, its Jacobian, and the same answers from all of them.
    **{f"order_heat_{form}": ("soil-column", heat_order(form, form), "order_T", "distorted") for form in FORMS},
    **{f"order_water_{form}": ("soil-column", water_order(form), "order_P", "distorted") for form in FORMS},
    # A two-point flux is one where the lines between centres are normal to the faces, and Crouzeix-Raviart lives on triangles.
    **{f"order_heat_{form}": ("soil-column", heat_order(form, form), "order_T", *mesh_of(form)) for form in FACE_FORMS},
    **{f"order_water_{form}": ("soil-column", water_order(form), "order_P", *mesh_of(form)) for form in FACE_FORMS},
    **{f"jacobian_{thermal}_{hydraulic}": ("soil-column", [jacobian_in_forms(thermal, hydraulic)], "jacobian_forms")
       for thermal, hydraulic in (("lagrange", "expanded"), ("mixed", "lagrange"), ("mixed", "mixed"), ("mixed", "expanded"),
                                  ("expanded", "lagrange"), ("expanded", "mixed"), ("expanded", "expanded"))},
    # At the onset of freezing, where the slopes of the liquid pressure turn: the water alone, and the heat it carries.
    "jacobian_onset": ("soil-column", [jacobian_onset()], "jacobian_forms"),
    "jacobian_onset_carried": ("soil-column", [jacobian_in_forms("mixed", "lagrange", -0.04)], "jacobian"),
    # Where the water carries heat at a rate the norm shows.
    **{f"jacobian_carried_{form}": ("soil-column", [jacobian_carried(form, hydraulic)], "jacobian_carried")
       for form, hydraulic in (("mixed", "mixed"), ("expanded", "expanded"))},
    "layers_expanded": ("soil-layers", [layers("expanded_mixed", 0, "quadrature")], "layers"),
    "cells_expanded_0": ("soil-layers", [layers_flux("expanded_mixed", 0)], "exact_flux", "distorted"),
    "cells_expanded_1": ("soil-layers", [layers_flux("expanded_mixed", 1)], "exact_flux", "halves"),
    "triangles_expanded_bdm_1": ("soil-layers", [layers_flux("expanded_mixed", 0, BREZZI_DOUGLAS_MARINI)], "exact_flux"),
    "carried_forms": ("soil-column", [carried(*forms) for forms in (
        ("lagrange_2", "lagrange_2"), ("mixed_1", "mixed_1"), ("expanded_1", "expanded_1"), ("mixed_1", "lagrange_2"),
        ("lagrange_2", "expanded_1"))], "same_carried"),
    # What conducts is one number per cell in the lowest degree, so both forms with a flux have one discrete solution.
    "frozen_lowest": ("soil-column", [frozen(*forms) for forms in (
        ("mixed", "mixed"), ("expanded", "expanded"), ("expanded", "mixed"), ("mixed", "expanded"))]
        + [sides_unlisted(frozen("mixed", "mixed"))], "same_lowest"),
    "frozen_first": ("soil-column", [frozen(*forms) for forms in (
        ("lagrange_2", "mixed_1"), ("mixed_1", "mixed_1"))], "same_first"),
    "frozen_face": ("soil-column", [frozen_face(*forms) for forms in (
        ("lagrange", "mixed"), ("mixed", "mixed"), ("expanded", "expanded"))], "same_face"),
    "deep_forms": ("soil-column", [deep(form, "lagrange_2") for form in ("lagrange_2", "mixed_1", "expanded_1")], "same_deep"),
    "heated_forms": ("soil-column", [heated(form) for form in ("lagrange", "mixed_1", "expanded_1")], "heated", "distorted"),
    # Cells held together across their faces: exact fluxes through two layers, one rate and one answer whatever the form.
    **{f"cells_{form}": ("soil-layers", [layers_in_form(form)], "exact_flux", *(
        ("halves",) if form.endswith("_2") else mesh_of(form))) for form in FACE_FORMS},
    **{f"jacobian_{thermal}_{hydraulic}": ("soil-column", [jacobian_in_forms(thermal, hydraulic)], "jacobian_faces",
                                           "tiny_triangles" if thermal == "crouzeix_raviart" else "tiny")
       for thermal, hydraulic in (("discontinuous", "discontinuous"), ("discontinuous_2", "discontinuous_2"),
                                  ("enriched", "enriched"), ("local", "local"), ("volume", "volume"),
                                  ("crouzeix_raviart", "crouzeix_raviart"), ("mixed", "discontinuous"), ("discontinuous", "mixed"),
                                  ("lagrange", "enriched"), ("volume", "local"))},
    **{f"jacobian_carried_{thermal}_{hydraulic}": ("soil-column", [jacobian_carried(thermal, hydraulic)], "jacobian_faces",
                                                   "tiny")
       for thermal, hydraulic in (("discontinuous", "discontinuous"), ("enriched", "lagrange"), ("volume", "volume"),
                                  ("local", "discontinuous"), ("discontinuous", "mixed"))},
    "jacobian_onset_discontinuous": ("soil-column", [jacobian_onset("discontinuous")], "jacobian_faces", "tiny"),
    "jacobian_warm_discontinuous": ("soil-column", [jacobian_in_forms("discontinuous", "discontinuous", 0.5)], "jacobian_warm",
                                    "tiny"),
    "jacobian_drained_discontinuous": ("soil-column", [jacobian_drained("discontinuous")], "jacobian_faces", "tiny"),
    # A key that chooses among forms of one problem has to choose: the answers of a coarse mesh are not the same.
    "penalty_differs": ("soil-column", [with_keys(infiltration("discontinuous"), "hydraulic", penalty=penalty)
                                        for penalty in (2.0, 200.0)], "different", "mixed"),
    "reduced_basis_differs": ("soil-column", [with_keys(infiltration("discontinuous"), "hydraulic", basis=basis)
                                              for basis in ("full", "reduced")], "different", "distorted"),
    "carried_faces": ("soil-column", [carried(*forms) for forms in (
        ("lagrange_2", "lagrange_2"), ("discontinuous_2", "discontinuous_2"), ("enriched_2", "enriched_2"),
        ("local_2", "local_2"), ("discontinuous", "mixed_1"), ("lagrange_2", "discontinuous_2"), ("local", "enriched"),
        ("crouzeix_raviart", "crouzeix_raviart"), ("enriched", "lagrange"))], "same_carried"),
    # Transient, so that what a step keeps of the one before counts.
    "inflow_faces": ("soil-column", [inflow_in_form(form) for form in (
        "lagrange_2", "discontinuous_2", "enriched_2", "local_2", "crouzeix_raviart")], "same_inflow"),
    # The number per cell is small where the form is good: on a coarse mesh and with little penalty it shows.
    "inflow_enriched": ("soil-column", [inflow_in_form("lagrange_2"), inflow_in_form("enriched")], "same_inflow_coarse",
                        "distorted"),
    "inflow_enriched_2": ("soil-column", [inflow_in_form("lagrange_2"),
                                          with_keys(inflow_in_form("enriched_2"), "hydraulic", penalty=1.0)],
                          "same_inflow_fine", "distorted"),
    # Between the centres of cells a two-point flux through layers is exact, heads and all.
    "layers_volume": ("soil-layers", [observed(layers_in_form("volume"), ["pressure", "water_flux"],
                                               [(0.04, z) for z in CENTRES])], "layers_centres", "rectangles"),
    "hung_faces": ("soil-column", [hung(form) for form in ("volume", "discontinuous", "enriched", "local")], "hung",
                   "rectangles"),
    # Continuous, they would be one form: nothing is held at the boundary of this flow.
    "discontinuous_differs": ("soil-column", [inflow_in_form(form) for form in ("lagrange", "discontinuous")], "different",
                              "distorted"),
    "jacobian_layers_discontinuous": ("soil-layers", [jacobian_layers("discontinuous")], "jacobian_carried", "tiny"),
    "jacobian_layers_volume": ("soil-layers", [jacobian_layers("volume")], "jacobian_carried", "tiny"),
    # The rim of what a rank holds is no boundary, and a flux that is continuous must not be closed there.
    "unlisted_carried": ("soil-column", [sides_unlisted(carried(*forms)) for forms in (
        ("lagrange_2", "lagrange_2"), ("discontinuous", "mixed_1"), ("local", "mixed_1"), ("mixed_1", "local"))],
                         "same_carried"),
    "warming_faces": ("soil-column", [warming(form) for form in (
        "lagrange_2", "discontinuous_2", "enriched_2", "local_2", "crouzeix_raviart")], "same_warming"),
    "frozen_face_faces": ("soil-column", [frozen_face(*forms) for forms in (
        ("lagrange", "mixed"), ("discontinuous", "mixed"), ("enriched", "expanded"))], "same_face"),
    "frozen_face_volumes": ("soil-column", [frozen_face("volume", water) for water in ("mixed", "volume")], "same_face",
                            "rectangles"),
    "carried_volumes": ("soil-column", [carried("volume", water) for water in ("volume", "mixed", "local")], "same_volumes",
                        "rectangles"),
    "heated_faces": ("soil-column", [heated(form) for form in ("lagrange", "discontinuous", "enriched", "local")], "heated",
                     "distorted"),
    "radiating_faces": ("soil-column", [radiating(form) for form in ("lagrange", "discontinuous", "enriched", "local")],
                        "radiating", "distorted"),
    "unlisted_faces": ("soil-column", [sides_unlisted(observed(at_rest(form, form), ["temperature", "pressure", "water_flux"],
                                                               [(0.04, 0.19), (0.04, 0.10), (0.04, 0.01)]))
                                       for form in ("lagrange_2", "discontinuous_2", "enriched_2", "local_2")], "same_rest",
                       "distorted"),
    "reduced_basis": ("soil-layers", [with_keys(layers_in_form(form), "hydraulic", basis="reduced")
                                      for form in ("discontinuous", "local")], "exact_fluxes", "mixed"),
    "volume_no_advection": ("soil-column", [no_advection(at_rest("lagrange", "volume"))], "finite", "rectangles"),
    "freezing_volume": ("soil-column", [frozen("volume", "volume")], "freezing", "rectangles"),
    "field_file_discontinuous": ("soil-column", [with_keys(heat(1, "discontinuous"), "thermal", penalty=20.0)],
                                 "field_file_heat", "distorted"),
    "refuse_volume_lagrange": ("soil-column", [at_rest("volume", "lagrange")], "refused"),
    "refuse_lagrange_volume": ("soil-column", [at_rest("lagrange", "volume")], "refused"),
    "refuse_volume_degree": ("soil-layers", [layers_flux("finite_volume", 1)], "refused"),
    "refuse_crouzeix_raviart_quadrilaterals": ("soil-layers", [layers_in_form("crouzeix_raviart")], "refused", "mixed"),
    "refuse_symmetry_lagrange": ("soil-layers", [with_keys(layers_in_form("lagrange"), "hydraulic", symmetry="symmetric")],
                                 "refused"),
    "refuse_penalty_volume": ("soil-layers", [with_keys(layers_in_form("volume"), "hydraulic", penalty=10.0)], "refused"),
    "refuse_basis_mixed": ("soil-layers", [with_keys(layers_in_form("mixed"), "hydraulic", basis="reduced")], "refused"),
    # What a field file says about its own mesh: point data in the default format, cell data in the one it names.
    "field_file_points": ("soil-column", [heat(1)], "field_file_points", "distorted"),
    "field_file_cells": ("soil-layers", [still_layers()], "field_file_cells", "distorted"),
    "field_file_heat": ("soil-column", [heat(1, "mixed")], "field_file_heat", "distorted"),
    "refuse_bdm_quadrilaterals": ("soil-layers", [layers_flux("mixed", 1, BREZZI_DOUGLAS_MARINI)], "refused", "mixed"),
    "refuse_flux_space_lagrange": ("soil-layers", [layers_flux("lagrange", 1, RAVIART_THOMAS)], "refused"),
    "refuse_nodal_mixed_heat": ("soil-column", [chilled({"Basic.json": {
        "discretization_settings.thermal": discretization("mixed", 1, "quadrature")}, "Conditions.json": {}}, 2.0)], "refused"),
    "refuse_nodal_isothermal": ("soil-column", [isothermal("lagrange", 1, "nodal", ZERO_FLUX, 1.0)], "refused"),
    "refuse_vapour": ("soil-column", [{"Basic.json": {"analysis_controls.enable_vapor_transport": True}}],
                      "refused"),
    "refuse_segregation": ("soil-column", [{"Basic.json": {"materials": None}}], "refused_segregation"),
    # Every condition in every form: where a condition needs a potential on its faces that the form has no unknowns of
    # there, a face unknown carries it. Linear profiles, which every form of degree one holds, and lowest degrees at the
    # centres of rectangles, where their numbers are the values.
    "seepage_forms": ("soil-column", seepage_pairs(("lagrange", "discontinuous", "enriched", "local", "mixed_1",
                                                    "expanded_1")), "seepage", "distorted"),
    "seepage_cells": ("soil-column", seepage_pairs(("volume", "mixed", "expanded")), "seepage", "rectangles"),
    "seepage_triangles": ("soil-column", seepage_pairs(("crouzeix_raviart",)), "seepage"),
    "seepage_table": ("soil-column", [seeping("lagrange", base, SEEPAGE_TABLE) for base in (SEEPING_BASE, REST_PRESSURE)],
                      "seepage"),
    "exchanging_water_forms": ("soil-column", [exchanging_water(form) for form in (
        "lagrange", "discontinuous", "enriched", "local", "mixed_1", "expanded_1")], "exchanging", "distorted"),
    "exchanging_water_cells": ("soil-column", [exchanging_water(form) for form in ("volume", "mixed", "expanded")],
                               "exchanging", "rectangles"),
    "exchanging_water_triangles": ("soil-column", [exchanging_water("lagrange"), exchanging_water("crouzeix_raviart")],
                                   "exchanging"),
    "exchanging_heat_forms": ("soil-column", [exchanging_heat(form) for form in (
        "lagrange", "mixed_1", "expanded_1", "discontinuous")] + [exchanging_heat("mixed_1", "convective")],
                              "exchanging", "distorted"),
    "exchanging_heat_cells": ("soil-column", [exchanging_heat(form) for form in ("volume", "mixed", "expanded")],
                              "exchanging", "rectangles"),
    "radiating_flux_forms": ("soil-column", [radiating(form) for form in ("lagrange", "mixed_1", "expanded_1")],
                             "radiating", "distorted"),
    "radiating_cells": ("soil-column", [radiating_at_centres(form) for form in ("volume", "mixed", "expanded")],
                        "radiating", "rectangles"),
    # Pairs of discontinuous forms stop at the step floor on this surface with or without a face unknown (G3).
    "atmosphere_forms": ("atmosphere-surface", [atmosphere_in_forms(*forms) for forms in (
        ("mixed_1", "mixed_1"), ("mixed", "local"), ("lagrange", "expanded"))], "finite"),
    **{f"jacobian_exchange_{thermal}_{hydraulic}_{water['type']}": (
        "soil-column", [jacobian_exchange(thermal, hydraulic, water)], "jacobian_faces", "tiny")
       for thermal, hydraulic, water in (("mixed", "mixed", SEEPAGE), ("mixed", "mixed", WATER_ROBIN),
                                         ("expanded", "expanded", WATER_ROBIN), ("volume", "volume", WATER_ROBIN),
                                         ("volume", "volume", SEEPAGE), ("discontinuous", "discontinuous", SEEPAGE),
                                         ("local", "local", SEEPAGE), ("enriched", "mixed", SEEPAGE))},
    # Hybridized: with no penalty the discrete solution of the mixed form, with one its own (G5).
    "hybridized_layers": ("soil-layers", [layers_flux(space, degree) for degree in (0, 1, 2)
                                          for space in ("mixed", "hybridized")], "same_as_mixed", "halves"),
    "hybridized_layers_bdm": ("soil-layers", [layers_flux(space, 0, BREZZI_DOUGLAS_MARINI)
                                              for space in ("mixed", "hybridized")], "same_as_mixed"),
    "hybridized_cells_bdm": ("soil-layers", [layers_flux(space, 0, BREZZI_DOUGLAS_MARINI)
                                             for space in ("mixed", "hybridized")], "same_as_mixed", "distorted"),
    # In steps of one length, which the first degree needs short through the freezing of the top cells.
    "hybridized_frozen": ("soil-column", [fixed_steps(case, 100.0) for case in [frozen(*forms) for forms in (
        ("mixed", "mixed"), ("hybridized", "hybridized"), ("mixed", "hybridized"), ("hybridized", "mixed"))]
        + [sides_unlisted(frozen(form, form)) for form in ("mixed", "hybridized")]], "same_as_mixed", "distorted"),
    "hybridized_carried": ("soil-column", [carried(*forms) for forms in (
        ("mixed_1", "mixed_1"), ("hybridized_1", "hybridized_1"), ("discontinuous", "mixed_1"),
        ("discontinuous", "hybridized_1"))], "same_as_mixed"),
    "hybridized_seepage": ("soil-column", [seeping(form, base) for base in (SEEPING_BASE, REST_PRESSURE)
                                           for form in ("mixed_1", "hybridized_1")], "same_as_mixed", "distorted"),
    "hybridized_exchanging": ("soil-column", [exchange(form) for exchange in (exchanging_water, exchanging_heat)
                                              for form in ("mixed_1", "hybridized_1")], "same_as_mixed", "distorted"),
    "condensed_same_as_lu": ("soil-column", [whole_lu(build(*arguments)) if whole else build(*arguments)
                                             for build, arguments in ((frozen, ("hybridized", "hybridized")),
                                                                      (seeping, ("hybridized_1", SEEPING_BASE)),
                                                                      (seeping, ("hybridized_1", REST_PRESSURE)))
                                             for whole in (False, True)], "same_as_lu", "distorted"),
    "seepage_hybridized": ("soil-column", seepage_pairs(("hybridized_1", "hybridized_tau")), "seepage", "distorted"),
    "hybridized_penalty_differs": ("soil-column", [with_keys(infiltration("hybridized_1"), "hydraulic", penalty=penalty)
                                                   for penalty in (0.0, 1.0)], "different", "distorted"),
    **{f"jacobian_{thermal}_{hydraulic}": ("soil-column", [jacobian_in_forms(thermal, hydraulic)], "jacobian_faces", "tiny")
       for thermal, hydraulic in (("hybridized", "hybridized"), ("hybridized_tau", "hybridized_tau"),
                                  ("discontinuous", "hybridized_tau"), ("hybridized", "discontinuous"),
                                  ("mixed", "hybridized_1"))},
    "jacobian_carried_discontinuous_hybridized_tau": ("soil-column",
                                                      [jacobian_carried_off_switch("discontinuous", "hybridized_tau")],
                                                      "jacobian_faces", "tiny"),
    **{f"jacobian_exchange_{thermal}_{hydraulic}_{water['type']}": (
        "soil-column", [jacobian_exchange(thermal, hydraulic, water)], "jacobian_faces", "tiny")
       for thermal, hydraulic, water in (("hybridized", "hybridized", SEEPAGE), ("hybridized_tau", "hybridized_tau", WATER_ROBIN))},
    "refuse_symmetry_hybridized": ("soil-layers", [with_keys(layers_in_form("hybridized"), "hydraulic", symmetry="symmetric")],
                                   "refused"),
    "refuse_basis_hybridized": ("soil-layers", [with_keys(layers_in_form("hybridized"), "hydraulic", basis="reduced")],
                                "refused"),
    # Reconstructed: a front carried down stays within its temperatures and sharper than the upwind values (G6).
    "monotone_front": ("soil-column", [front(limiter) for limiter in LIMITERS], "monotone", "rectangles"),
    # Toward the steady temperature, whose differences between cells are well above those of the check: where they are
    # not, as ahead of the front, a limiter changes within the difference, and where a cell's gradient is one-sided
    # it sits on the kink at f = 1.
    **{f"jacobian_carried_volume_{limiter}": ("soil-column", [jacobian_carried(f"volume_{limiter}", "volume")],
                                               "jacobian_faces", "rectangles") for limiter in LIMITERS[1:]},
    "refuse_limiter_water": ("soil-column", [with_keys(front("minmod"), "hydraulic", limiter="minmod")], "refused"),
    "refuse_limiter_still": ("soil-column", [no_advection(front("minmod"))], "refused"),
    # Nodal coefficients on every placement of nodes of positive weights (G7): the two-layer flow at 6.7 C, saturated,
    # which every degree holds exactly, and the Jacobian at the onset of freezing.
    **{f"nodal_exact_{mesh}_{degree}": ("soil-layers", [nodal_pair(layers_flux("lagrange", degree), degree)], "exact_flux",
                                         mesh) for mesh, degree in (("quadrilaterals", 2), ("quadrilaterals", 3), ("triangles", 3))},
    "nodal_exact_equispaced_3": ("soil-layers", [nodal_pair(layers_flux("lagrange", 3), 3, "equispaced")], "exact_flux",
                                 "quadrilaterals"),
    **{f"jacobian_nodal_{mesh}_{degree}": ("soil-column", [nodal_pair(jacobian(discretization("lagrange", 1, "nodal")), degree)],
                                            "jacobian", mesh)
       for mesh, degree in (("quadrilaterals", 2), ("quadrilaterals", 3), ("triangles", 3))},
    # P_2 on a triangle weighs its vertices zero.
    "refuse_nodal_triangles_2": ("soil-layers", [nodal_pair(layers_flux("lagrange", 2), 2)], "refused", "triangles"),
    "refuse_nodes_mixed": ("soil-layers", [with_keys(layers_flux("mixed", 0), "hydraulic", nodes="equispaced")], "refused"),
    "refuse_nodal_nodes_pair": ("soil-layers", [with_keys(nodal_pair(layers_flux("lagrange", 3), 3), "thermal",
                                                          nodes="equispaced")], "refused", "quadrilaterals"),
    # A flux of the lowest degree resisting at the vertices: on rectangles RT0 and BDM1 are the two-point flux, where the
    # flux changes with depth (RT0 integrated exactly departs by 0.5 Pa); on any cells the two-layer flow is exact, BDM1
    # on triangles being the multipoint flux.
    **{f"nodal_{name}_rectangles": ("soil-column", [inflow_steps("volume"), with_keys(
        inflow_steps("mixed"), "hydraulic", coefficient_evaluation="nodal", **keys)], "same_as_mixed", "rectangles")
       for name, keys in (("mixed", {}), ("bdm", {"flux_space": BREZZI_DOUGLAS_MARINI}))},
    "nodal_mixed_distorted": ("soil-layers", [with_keys(layers_flux("mixed", 0), "hydraulic", coefficient_evaluation="nodal")],
                              "exact_flux", "distorted"),
    "nodal_bdm_triangles": ("soil-layers", [with_keys(layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI), "hydraulic",
                                                      coefficient_evaluation="nodal")], "exact_flux", "triangles"),
    **{f"jacobian_nodal_{name}": ("soil-column", [jacobian(discretization("mixed", 0, "nodal") | keys)], "jacobian", mesh)
       for name, keys, mesh in (("mixed", {}, "distorted"), ("bdm", {"flux_space": BREZZI_DOUGLAS_MARINI}, "triangles"),
                                ("bdm_quadrilaterals", {"flux_space": BREZZI_DOUGLAS_MARINI}, "rectangles"))},
    "refuse_nodal_mixed_1": ("soil-layers", [with_keys(layers_flux("mixed", 1), "hydraulic", coefficient_evaluation="nodal")],
                             "refused"),
    # The vertex rule integrates BDM1 on parallelograms only: elsewhere the two-layer flux is 9-11% off.
    "refuse_nodal_bdm_distorted": ("soil-layers", [with_keys(layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI), "hydraulic",
                                                             coefficient_evaluation="nodal")], "refused", "distorted"),
    # Steady infiltration down a column of rectangles crosses every cell with the flux at the top, in the nodal form as
    # in RT0, and heat that every phase conducts alike sees nothing else of the water: both carry the same heat only if
    # the heat row takes the water row's flux.
    "carried_nodal": ("soil-column", [infiltrating(at_rest("lagrange", "mixed")),
                                      infiltrating(nodal_pair(at_rest("lagrange", "lagrange"), 1))], "same_heat", "rectangles"),
    "jacobian_carried_nodal": ("soil-column", [jacobian_infiltrating(nodal_pair(at_rest("lagrange", "lagrange"), 1))],
                               "jacobian_infiltrating", "rectangles"),
    # One dimension (G8b), the column's axis. On the rows of rectangles the plane's cells of a flow that does not change
    # across them are products of the axis' segments, so the line holds the plane's discrete solution.
    **{f"line_{name}": (project, [case, on_line(case, "line_rows")], "same_as_mixed", "rectangles")
       for name, project, case in COLUMNS},
    # Every form with an element on a segment: the exact flux through two layers, and the rate of its errors.
    **{f"line_cells_{form}": ("soil-layers", [on_line(layers_in_form(form))], "exact_flux") for form in LINE_FORMS},
    **{f"line_order_heat_{form}": ("soil-column", [on_line(case) for case in heat_order(form, form)], "order_T")
       for form in LINE_FORMS},
    **{f"line_order_water_{form}": ("soil-column", [on_line(case) for case in water_order(form)], "order_P")
       for form in LINE_FORMS},
    **{f"line_jacobian_{name}": ("soil-column", [on_line(jacobian(discretization(space, degree, evaluation)))], "jacobian")
       for name, space, degree, evaluation in (("mixed", "mixed", 0, "quadrature"), ("lagrange", "lagrange", 1, "quadrature"),
                                               ("nodal", "lagrange", 1, "nodal"), ("nodal_mixed", "mixed", 0, "nodal"))},
    **{f"line_jacobian_{thermal}_{hydraulic}": ("soil-column", [on_line(jacobian_in_forms(thermal, hydraulic))],
                                                "jacobian_forms" if thermal in FORMS else "jacobian_faces")
       for thermal, hydraulic in (("lagrange", "expanded"), ("mixed", "mixed"), ("expanded", "expanded"),
                                  ("discontinuous", "discontinuous"), ("enriched", "enriched"), ("local", "local"),
                                  ("volume", "volume"), ("hybridized", "hybridized"), ("hybridized_tau", "hybridized_tau"))},
    "line_field_file_points": ("soil-column", [on_line(heat(1))], "field_file_points"),
    "line_field_file_cells": ("soil-layers", [on_line(still_layers())], "field_file_cells"),
    # On a segment BDM is RT one degree up, and the values at the middle of the faces are those at the vertices.
    "refuse_line_bdm": ("soil-layers", [on_line(layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI))], "refused"),
    "refuse_line_crouzeix_raviart": ("soil-layers", [on_line(layers_in_form("crouzeix_raviart"))], "refused"),
    # Three dimensions (G8c), the column moved along y. Boxes are products of the plane's rectangles and segments along y.
    **{f"solid_{name}": (project, [case, on_solid(case, "boxes")], "same_as_mixed", "rectangles")
       for name, project, case in COLUMNS},
    # Every form with an element on a hexahedron and on a tetrahedron: the exact flux through two layers, which the
    # two-point flux holds on boxes only, as on rectangles. The rate of the errors of the plane's elements, to degree two.
    **{f"solid_cells_{form}": ("soil-layers", [on_solid(layers_in_form(form), "boxes" if form == "volume" else "hexahedra")],
                               "exact_flux") for form in LINE_FORMS},
    **{f"solid_tetrahedra_{form}": ("soil-layers", [on_solid(layers_in_form(form), "tetrahedra")], "exact_flux")
       for form in LINE_FORMS + ["crouzeix_raviart"] if form != "volume"},
    **{f"solid_order_heat_{form}{suffix}": ("soil-column", [on(case) for case in heat_order(form, form)], "order_T")
       for form in FORMS for suffix, on in (("", on_slab), ("_tetrahedra", on_tetrahedra))},
    **{f"solid_order_water_{form}{suffix}": ("soil-column", [on(case) for case in water_order(form)], "order_P")
       for form in FORMS for suffix, on in (("", on_slab), ("_tetrahedra", on_tetrahedra))},
    **{f"solid_jacobian_{name}": ("soil-column", [on_solid(jacobian(discretization(space, degree, evaluation)), "tiny_hexahedra")],
                                  "jacobian")
       for name, space, degree, evaluation in (("mixed", "mixed", 0, "quadrature"), ("lagrange", "lagrange", 1, "quadrature"),
                                               ("nodal", "lagrange", 1, "nodal"), ("nodal_mixed", "mixed", 0, "nodal"))},
    **{f"solid_jacobian_{thermal}_{hydraulic}": (
        "soil-column", [on_solid(jacobian_in_forms(thermal, hydraulic),
                                 "tiny_tetrahedra" if thermal == "crouzeix_raviart" else "tiny_hexahedra")],
        "jacobian_forms" if thermal in FORMS else "jacobian_faces")
       for thermal, hydraulic in (("lagrange", "expanded"), ("mixed", "mixed"), ("expanded", "expanded"),
                                  ("discontinuous", "discontinuous"), ("enriched", "enriched"), ("local", "local"),
                                  ("volume", "volume"), ("hybridized", "hybridized"), ("hybridized_tau", "hybridized_tau"),
                                  ("crouzeix_raviart", "crouzeix_raviart"))},
    # Nodal coefficients (G7): nodes on hexahedra and tetrahedra, whose P_3 weighs some nodes below zero, and the lowest
    # fluxes resisting at the vertices.
    **{f"solid_nodal_exact_{mesh}_{degree}": ("soil-layers", [on_solid(nodal_pair(layers_flux("lagrange", degree), degree),
                                                                       mesh)], "exact_flux")
       for mesh, degree in (("hexahedra", 2), ("hexahedra", 3), ("tetrahedra", 1))},
    "refuse_solid_nodal_tetrahedra_3": ("soil-layers", [on_solid(nodal_pair(layers_flux("lagrange", 3), 3), "tetrahedra")],
                                        "refused"),
    **{f"solid_nodal_{name}_{mesh}": ("soil-layers", [on_solid(with_keys(layers_flux("mixed", 0, flux), "hydraulic",
                                                                         coefficient_evaluation="nodal"), mesh)], "exact_flux")
       for name, flux, mesh in (("mixed", None, "hexahedra"), ("mixed", None, "tetrahedra"),
                                ("bdm", BREZZI_DOUGLAS_MARINI, "tetrahedra"))},
    # The face values of every reconstruction of the heat of cells (G6): the front through the column of boxes.
    "solid_front": ("soil-column", [case for limiter in LIMITERS
                                    for case in (to_round_off(front(limiter)), on_solid(to_round_off(front(limiter)), "boxes"))],
                    "same_as_mixed", "rectangles"),
    "solid_field_file_points": ("soil-column", [on_solid(heat(1))], "field_file_points"),
    "solid_field_file_cells": ("soil-layers", [on_solid(still_layers(), "tetrahedra")], "field_file_cells"),
    # PETSc's prisms and pyramids (spec section 2), and the spaces that are not themselves on a hexahedron.
    "refuse_prisms": ("soil-layers", [on_solid(layers_in_form("lagrange"), "prisms")], "refused"),
    "refuse_pyramids": ("soil-layers", [on_solid(layers_in_form("lagrange"), "pyramids")], "refused"),
    "refuse_solid_bdm": ("soil-layers", [on_solid(layers_flux("mixed", 0, BREZZI_DOUGLAS_MARINI))], "refused"),
    "refuse_solid_crouzeix_raviart": ("soil-layers", [on_solid(layers_in_form("crouzeix_raviart"))], "refused"),
}


def on_solids(name: str) -> tuple:
    """A case of the plane on the solid its mesh moves to: rectangles to boxes, the other quadrilaterals to hexahedra
    and the project's triangles to tetrahedra."""
    project, changes, kind, *mesh = CASES[name]
    solid = {"rectangles": "boxes", "distorted": "hexahedra"}.get(mesh[0] if mesh else "triangles", "tetrahedra")
    return project, [on_solid(change, solid) for change in changes], kind


# Every condition in every form (G4), on solids.
CASES |= {f"solid_{name}": on_solids(name) for name in (
    "seepage_forms", "seepage_cells", "seepage_triangles", "seepage_table", "exchanging_water_forms", "exchanging_water_cells",
    "exchanging_water_triangles", "exchanging_heat_forms", "exchanging_heat_cells", "radiating_flux_forms", "radiating_cells",
    "atmosphere_forms")}


# Curved cells (G8d): the rate of the errors of every degree on cells mapped by polynomials of their degree, the rate of
# two of a straight mesh of the same points, and the refusal of PETSc's refinement, which straightens them.
CASES |= {
    **{f"curved_{cells}_{space}_{degree}_{order}": ("soil-column", on_arcs(heat(degree, space), cells, order), f"curved_{order}")
       for cells, space, degree, order in (("quadrilaterals", "lagrange", 1, 1), ("quadrilaterals", "lagrange", 2, 2),
                                           ("quadrilaterals", "lagrange", 3, 3), ("triangles", "lagrange", 2, 2),
                                           ("triangles", "lagrange", 3, 3), ("quadrilaterals", "lagrange", 2, 1),
                                           ("triangles", "lagrange", 3, 1), ("quadrilaterals", "mixed", 1, 2),
                                           ("triangles", "mixed", 1, 2), ("hexahedra", "lagrange", 2, 2),
                                           ("hexahedra", "lagrange", 2, 1))},
    # The flux in through the outer circle: the face integrals of a space of values, the face values of a flux.
    **{f"curved_inflow_{cells}_{space}_{degree}_{order}": ("soil-column", on_arcs(heat(degree, space), cells, order, True),
                                                          f"curved_{order}")
       for cells, space, degree, order in (("quadrilaterals", "lagrange", 2, 2), ("quadrilaterals", "mixed", 1, 2),
                                           ("triangles", "mixed", 1, 2))},
    "refuse_curved_mixed": ("soil-column", [on_arcs(heat(2), "mixed", 2)[0]], "refused"),
    "refuse_curved_straightened": ("soil-column", [on_arcs(heat(2), "mixed", 2)[0] | {"options": "-dm_plex_gmsh_highorder 0"}],
                                   "refused"),
    "refuse_curved_refinement": ("soil-column", [refined(on_arcs(heat(2), "quadrilaterals", 2)[0], 1)], "refused"),
}


def set_path(document: dict, path: str, value) -> None:
    if path == "materials" and value is None:
        # Switch on segregation in every material of the project.
        for material in document["materials"]:
            material["phase_change"]["equilibrium_model"]["segregation"] = True
        return
    keys = path.split(".")
    for key in keys[:-1]:
        document = document[int(key)] if isinstance(document, list) else document.setdefault(key, {})
    document[keys[-1]] = value


def prepare(project: str, changes: dict, directory: Path) -> Path:
    if directory.exists():
        shutil.rmtree(directory)
    shutil.copytree(PROJECTS / project / "Input", directory / "Input")
    for file_name, edits in changes.items():
        if file_name in ("refinements", "mesh", "options"):
            continue
        path = directory / "Input" / file_name
        document = json.loads(path.read_text())
        for key, value in edits.items():
            set_path(document, key, value)
        path.write_text(json.dumps(document, indent=4))
    return directory


def run(directory: Path, arguments: argparse.Namespace, refinements: int = 0, options: str = "") -> subprocess.CompletedProcess:
    command = [arguments.mpirun, "-n", str(arguments.ranks), str(arguments.ftcms.resolve())]
    environment = dict(os.environ, FTCMS_PROJECT_PATH=str(directory))
    if refinements > 0:
        options += f" -ftcms_refine {refinements}"
    if options:
        environment["PETSC_OPTIONS"] = options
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


# The corners of XDMF's triangle, quadrilateral, tetrahedron and hexahedron; a line of points (2) states its number.
XDMF_CORNERS = {4: 3, 5: 4, 6: 4, 9: 8}


def read_mesh(file: Hdf5) -> tuple[list, list, bool]:
    """The points of a field file, the mean of the corners of each of its cells, and whether every solid has its corners
    in VTK's order: the edges from the first corner to the second, to the last of the base (the third of a tetrahedron)
    and to the first of the top (the apex) span a positive volume."""
    (_, width), values = file.read("/mesh/points")
    points = [values[k:k + width] for k in range(0, len(values), width)]
    _, stream = file.read("/mesh/cells", ctypes.c_int)
    centroids, k, ordered = [], 0, True
    while k < len(stream):
        shape, k = stream[k], k + 1
        count = XDMF_CORNERS.get(shape)
        if count is None:
            count, k = stream[k], k + 1
        corners = [points[vertex] for vertex in stream[k:k + count]]
        centroids.append([sum(axis) / len(corners) for axis in zip(*corners)])
        if shape in (6, 9):
            u, v, w = ([q - p for p, q in zip(corners[0], corners[n])] for n in ((1, 2, 3) if shape == 6 else (1, 3, 4)))
            ordered = ordered and u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) \
                + u[2] * (v[0] * w[1] - v[1] * w[0]) > 0.0
        k += count
    return points, centroids, ordered


def check_field_file(directory: Path, ftcms: Path, quantity: str, on_points: bool, value, tolerance: float) -> bool:
    """Every time of `Out.xdmf` is in `Out.h5`, and the last holds `value(z)` where the mesh of the file says it does."""
    files = directory / "Output" / "Files"
    grids = ElementTree.parse(files / "Out.xdmf").getroot().findall("./Domain/Grid/Grid")
    file = Hdf5(files / "Out.h5", ftcms)
    points, centroids, ordered = read_mesh(file)
    ok = expect("solids in VTK's order", ordered, True, 0) and expect("times", len(grids), 2, 0) and expect("last time [day]", float(grids[-1].find("Time").get("Value")),
                                                      last_row(directory, "T" if quantity == "temperature" else "P")[0], 1.0e-12)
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
    vertical = json.loads((directory / "Input" / "Basic.json").read_text())["simulation_settings"]["axes"].index("z")
    worst = max(abs(actual - value(point[vertical])) for actual, point in zip(values, where))
    return expect(f"largest error of {quantity}", worst, 0.0, tolerance) and ok


def interpolate(nodes: list[float], values: list[float], x: float) -> float:
    """The polynomial through values at Chebyshev points of the second kind, by its barycentric form."""
    total, weight = 0.0, 0.0
    for k, (node, value) in enumerate(zip(nodes, values)):
        if x == node:
            return value
        part = (-1.0) ** k * (0.5 if k in (0, len(nodes) - 1) else 1.0) / (x - node)
        total, weight = total + part * value, weight + part
    return total / weight


def integrate(slope, start: float, heights: list[float], steps: int = 60) -> list[float]:
    """The solution of dy/dz = slope(z, y) from y(0) = start, at each height; fourth order, its error far below the meshes'."""
    result = []
    for height in heights:
        z, y, h = 0.0, start, height / steps
        for _ in range(steps):
            k1 = slope(z, y)
            k2 = slope(z + h / 2, y + h / 2 * k1)
            k3 = slope(z + h / 2, y + h / 2 * k2)
            k4 = slope(z + h, y + h * k3)
            z, y = z + h, y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        result.append(y)
    return result


def check_order(directories: list[Path], code: str) -> bool:
    """The errors of the three meshes fall at the rate of the equation's space, towards the solution of its own law.

    The exact solutions are ordinary differential equations in what the soil conducts with, which the first run gives at
    points where its pressure is known: the linear pressure of water at rest is in the space it is solved in.
    """
    sampled = [last_row(directories[0], name)[1:] for name in ("P", "TC", "K")]
    ok = all([expect(f"sampled pressure at z = {z:.3f} m", p, REST_PRESSURE - DENSITY * GRAVITY * z, 1.0e-5)
              for z, p in list(zip(NODES, sampled[0]))[::8]])
    if code == "T":
        resistance = integrate(lambda z, _: 1.0 / interpolate(NODES, sampled[1], z), 0.0, [HEIGHT] + [z for _, z in PROBES])
        exact = [2.0 + 8.0 * part / resistance[0] for part in resistance[1:]]
    else:
        def head(_, p):
            conductivity = interpolate(NODES, sampled[2], (REST_PRESSURE - p) / (DENSITY * GRAVITY))
            return DENSITY * GRAVITY * (INFILTRATION / conductivity - 1.0)
        exact = integrate(head, REST_PRESSURE, [z for _, z in PROBES])
    errors = []
    for directory in directories[1:]:
        actual = last_row(directory, code)[1:]
        errors.append(math.sqrt(sum((a - e) ** 2 for a, e in zip(actual, exact)) / len(exact)))
    settings = json.loads((directories[1] / "Input" / "Basic.json").read_text())["discretization_settings"]
    form = settings["thermal" if code == "T" else "hydraulic"]
    order = form["degree"] + 1
    measured = math.log2(errors[-2] / errors[-1])
    print(f"{form['space']} of degree {form['degree']}: rms errors {' '.join(f'{e:.3e}' for e in errors)}, order {measured:.2f}")
    return expect("least order", min(measured, order), order, 0.25) and ok


def check_curved_order(directories: list[Path], order: int) -> bool:
    """The errors of the three meshes towards T = 2 + 8 ln(r / INNER) / ln(OUTER / INNER), or 2 + q OUTER / k
    ln(r / INNER) for the inflow q through the outer circle and the conductivity k observed, fall at the rate of the
    smaller of the space's degree and the order of the cells' map, plus one: that of the space where the map is of its
    degree at least, two where the straight sides of a mesh of order 1 cut the circles."""
    rise = 8.0 / math.log(OUTER / INNER)
    if (directories[0] / "Output" / "obsf_TC.dat").exists():
        rise = ARC_INFLOW * OUTER / last_row(directories[-1], "TC")[1]
    exact = [2.0 + rise * math.log(math.hypot(x, z) / INNER) for x, z in ARC_PROBES]
    errors = []
    for directory in directories:
        actual = last_row(directory, "T")[1:]
        errors.append(math.sqrt(sum((a - e) ** 2 for a, e in zip(actual, exact)) / len(exact)))
    form = json.loads((directories[0] / "Input" / "Basic.json").read_text())["discretization_settings"]["thermal"]
    expected = min(form["degree"], order) + 1
    measured = math.log2(errors[-2] / errors[-1])
    print(f"{form['space']} of degree {form['degree']} on cells of order {order}: rms errors "
          f"{' '.join(f'{e:.3e}' for e in errors)}, order {measured:.2f}")
    if order >= form["degree"]:
        return expect("least order", min(measured, expected), expected, 0.25)
    return expect("order of the straight sides", measured, expected, 0.25)


def check_agreement(directories: list[Path], tolerances: dict[str, float]) -> bool:
    """Every form gives the observations of the first one."""
    ok = True
    for code, tolerance in tolerances.items():
        rows = [last_row(directory, code)[1:] for directory in directories]
        worst = max(abs(a - b) for row in rows[1:] for a, b in zip(row, rows[0]))
        print(f"{code}: first {' '.join(f'{v:.6g}' for v in rows[0])}")
        ok = expect(f"largest departure of {code}", worst, 0.0, tolerance) and ok
    return ok


def check_surface_balance(directory: Path, tolerance: float) -> bool:
    """What the column conducts through its top is the inflow its condition gives at the value there.

    The profile is linear at steady state: the two highest observations give its slope and the value at the top, and
    the conductivity observed beside them what that slope conducts, a temperature or a head.
    """
    inputs = directory / "Input"
    heights = [point["z"] for point in json.loads((inputs / "Output.json").read_text())["history_output"]["coordinates"]]
    water = not json.loads((inputs / "Basic.json").read_text())["analysis_controls"].get("calculate_thermal", True)
    top = next(entry for entry in json.loads((inputs / "Conditions.json").read_text())["boundary_conditions"]
               if entry["id"] == 5)["hydraulic" if water else "thermal"]
    values, conductivity = last_row(directory, "P" if water else "T"), last_row(directory, "K" if water else "TC")[1]
    slope = (values[1] - values[2]) / (heights[0] - heights[1])
    surface = values[1] + slope * (HEIGHT - heights[0])
    conducted = conductivity * (slope / (DENSITY * GRAVITY) + 1.0) if water else conductivity * slope
    coefficient, outside = top["values"][:2]
    if top["type"] == "radiation":
        inflow = -coefficient * 5.670374419e-8 * ((surface + 273.15) ** 4 - (outside + 273.15) ** 4)
    else:
        inflow = coefficient * (outside - surface)
    return expect("conducted inflow at the surface", conducted, inflow, tolerance * abs(inflow))


def check_seepage(wet: Path, dry: Path) -> bool:
    """A seeping face holds the pressure at zero and lets the rising water out; a dry one holds no water back."""
    conductivity = last_row(wet, "K")[1]
    rising = conductivity * (SEEPING_BASE / (DENSITY * GRAVITY * HEIGHT) - 1.0)
    return all([expect(f"seeping p(z={z}) [Pa]", p, SEEPING_BASE * (1.0 - z / HEIGHT), 1.0e-3)
                for z, p in zip(CENTRES, last_row(wet, "P")[1:])]
               + [expect(f"seeping q_z(z={z}) [m/s]", q, rising, 1.0e-6 * rising)
                  for z, q in zip(CENTRES, last_row(wet, "Flux")[3::3])]
               + [expect(f"dry p(z={z}) [Pa]", p, REST_PRESSURE - DENSITY * GRAVITY * z, 1.0e-3)
                  for z, p in zip(CENTRES, last_row(dry, "P")[1:])]
               + [expect(f"dry q_z(z={z}) [m/s]", q, 0.0, 1.0e-6 * rising)
                  for z, q in zip(CENTRES, last_row(dry, "Flux")[3::3])])


def expect(name: str, actual: float, expected: float, tolerance: float) -> bool:
    ok = math.isfinite(actual) and abs(actual - expected) <= tolerance
    print(f"{name}: expected {expected:.6g} +- {tolerance:.3g}, actual {actual:.6g} -> {'pass' if ok else 'FAIL'}")
    return ok


def check(kind: str, directories: list[Path], results: list[subprocess.CompletedProcess], ftcms: Path) -> bool:
    if kind.startswith("curved_"):
        return check_curved_order(directories, int(kind.split("_")[1]))
    if kind == "refused_segregation":
        kind = "refused"
    if kind == "refused":
        log = (directories[0] / "run.log").read_text()
        # PETSc's own refusals (PETSC_ERR_SUP) say "No support".
        ok = results[0].returncode != 0 and ("Not implemented" in log or "not implemented" in log
                                             or "not solved" in log or "No support" in log)
        print(f"refusal: exit {results[0].returncode}, message {'found' if ok else 'missing'} -> "
              f"{'pass' if ok else 'FAIL'}")
        return ok
    if any(result.returncode != 0 for result in results):
        print(f"run failed with exit {[result.returncode for result in results]}; see run.log")
        return False
    if kind in ("order_T", "order_P"):
        return check_order(directories, kind[-1])
    if kind == "same_carried":
        return check_agreement(directories, {"T": 1.0e-2, "P": 1.0, "Flux": 1.0e-12})
    if kind == "heated":
        conductivity = last_row(directories[0], "TC")[1]
        return all([expect(f"T(z={z})", last_row(directory, "T")[k + 1], 2.0 + 20.0 / conductivity * z, 1.0e-6)
                    for directory in directories for k, z in enumerate((0.19, 0.10, 0.01))])
    if kind == "different":
        rows = [last_row(directory, "P")[1:] for directory in directories]
        apart = max(abs(a - b) for a, b in zip(*rows))
        print(f"largest difference of P: {apart:.3g} Pa -> {'pass' if apart > 1.0e-4 else 'FAIL'}")
        return apart > 1.0e-4
    if kind == "same_inflow":
        return check_agreement(directories, {"P": 5.0})
    if kind == "same_inflow_coarse":
        return check_agreement(directories, {"P": 8.0})
    if kind == "same_inflow_fine":
        return check_agreement(directories, {"P": 0.15})
    if kind == "layers_centres":
        heads = [p / (DENSITY * GRAVITY) + z for p, z in zip(last_row(directories[0], "P")[1:], CENTRES)]
        upper, lower = (heads[0] - heads[1]) / 0.08, (heads[2] - heads[3]) / 0.08
        return all([expect("upper / lower head gradient", upper / lower, LAYER_RATIO, 1.0e-9),
                    expect("head over the layers' face", heads[1] - heads[2], 0.01 * (upper + lower), 1.0e-9)])
    if kind == "hung":
        # Hydrostatic below a pressure held at the top.
        return all([expect(f"p(z={z}) [Pa]", pressure, BASE_PRESSURE + DENSITY * GRAVITY * (HEIGHT - z), 1.0e-4)
                    for directory in directories for z, pressure in zip(CENTRES, last_row(directory, "P")[1:])])
    if kind == "same_heat":
        # The heat row taking Darcy's flux at the points departs by 1e-5 K.
        return check_agreement(directories, {"T": 1.0e-9})
    if kind == "same_warming":
        return check_agreement(directories, {"T": 5.0e-3})
    if kind == "same_volumes":
        # The values of cells, whose carried heat is that of the water's faces in every form of it.
        return check_agreement(directories, {"T": 1.0e-6, "Flux": 1.0e-12})
    if kind == "same_rest":
        return check_agreement(directories, {"T": 1.0e-6, "P": 1.0e-6, "Flux": 1.0e-15})
    if kind == "radiating":
        return check_agreement(directories, {"T": 1.0e-6}) and check("radiation_balance", directories, results, ftcms)
    if kind == "exchanging":
        # What crosses the top is the condition's flux at the value there, in every form, and the forms agree.
        code = "P" if "P" in {path.name[5:-4] for path in (directories[0] / "Output").glob("obsf_*.dat")} else "T"
        return all([check_surface_balance(directory, 1.0e-6) for directory in directories]) and \
            check_agreement(directories, {code: 1.0e-3 if code == "P" else 1.0e-6})
    if kind == "seepage":
        return all([check_seepage(wet, dry) for wet, dry in zip(directories[::2], directories[1::2])])
    if kind == "same_lowest":
        return check_agreement(directories, {"T": 1.0e-4, "Qi": 1.0e-5, "P": 1.0, "Flux": 1.0e-11})
    if kind == "same_first":
        return check_agreement(directories, {"T": 0.05, "Qi": 0.01, "P": 1.0e3})
    if kind == "same_face":
        return check_agreement(directories, {"P": 1.0e-3})
    if kind == "same_as_mixed":
        # Pairs of the same discrete solution: what the two solves leave between them, no more.
        tolerances = {"T": 1.0e-9, "P": 1.0e-6, "Flux": 1.0e-15, "Qi": 1.0e-9, "TC": 1.0e-9}
        return all([check_agreement(pair, {path.name[5:-4]: tolerances[path.name[5:-4]]
                                           for path in (pair[0] / "Output").glob("obsf_*.dat")
                                           if path.name[5:-4] in tolerances})
                    for pair in zip(directories[::2], directories[1::2])])
    if kind == "same_as_lu":
        # The faces solved alone and the whole system at once: the same steps, round-off between the solutions.
        logs = [(directory / "run.log").read_text().splitlines() for directory in directories]
        steps = [[line.split("INFO: ")[1] for line in log if "INFO: t = " in line] for log in logs]
        condensed = [any("the faces solved" in line for line in log) for log in logs]
        return all([expect("steps differ", float(first != second), 0.0, 0.0) for first, second in zip(steps[::2], steps[1::2])]
                   + [expect("not condensed, then whole", float(pair != (True, False)), 0.0, 0.0)
                      for pair in zip(condensed[::2], condensed[1::2])]
                   + [check("same_as_mixed", directories, results, ftcms)])
    if kind == "same_deep":
        # The flux is 2.6e-12 m/s; a tenth of it is what these meshes leave between the forms.
        return check_agreement(directories, {"T": 0.02, "Flux": 6.0e-13})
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
    if kind == "field_file_heat":
        return check_field_file(directories[0], ftcms, "temperature", False, lambda z: 2.0 + 8.0 * z / HEIGHT, 1.0e-6)
    if kind == "field_file_cells":
        return check_field_file(directories[0], ftcms, "pressure", False, lambda z: 1.0e4 - DENSITY * GRAVITY * z, 1.0e-6)
    if kind in ("exact_flux", "exact_fluxes"):
        # Three components per observation: none along the layers, the inflow of 2e-7 m/s down through them.
        return all([expect(f"q_{axis} at observation {k // 3 + 1} [m/s]", value, -2.0e-7 if axis == "z" else 0.0, 2.0e-17)
                    for directory in directories for k, value in enumerate(last_row(directory, "Flux")[1:])
                    for axis in ["xyz"[k % 3]]])
    if kind == "radiation_balance":
        return all([check_surface_balance(directory, 0.02) for directory in directories])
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
    if kind.startswith("jacobian"):
        # PETSc prints "||J - Jfd||_F/||J||_F = <ratio>, ||J - Jfd||_F = <norm>" per assembled Jacobian.
        log = (directories[0] / "run.log").read_text().splitlines()
        ratios = [float(line.split("=")[1].split(",")[0]) for line in log if "||J - Jfd||_F/||J||_F =" in line]
        # Agreement is to the truncation of the differences, 2e-8 for a mixed water equation, whose norm is that of its
        # flux rows, 1e-6 for an expanded one and 7e-5 for a Lagrange one (2e-6 over the one short step of the forms);
        # a missing block is fifty times that, where it is in the norm at all. On a line the flux rows are fifty times
        # smaller than the heat rows, so a mixed water equation agrees to the truncation of the heat rows, 1e-6.
        basic = json.loads((directories[0] / "Input" / "Basic.json").read_text())
        space = basic["discretization_settings"]["hydraulic"]["space"]
        mixed = 5.0e-6 if basic["simulation_settings"]["calculate_type"] == 1 else 5.0e-8
        if kind == "jacobian_carried":
            tolerance = 5.0e-7
        elif kind == "jacobian_infiltrating":
            # C_l of IAPWS is lagged: 4.5e-6 for a Lagrange pressure at the points as at the nodes; the heat row
            # without the slopes of the nodal flux departs by 0.15.
            tolerance = 2.0e-5
        elif kind == "jacobian_warm":
            # Unfrozen: no slope comes from differences of the closure, so the heat the flux carries agrees to 1e-8.
            tolerance = 5.0e-8
        elif kind == "jacobian_faces":
            tolerance = 2.0e-5
        else:
            tolerance = {"lagrange": 5.0e-4 if kind == "jacobian" else 1.0e-5, "mixed": mixed, "expanded_mixed": 5.0e-6}[space]
        return bool(ratios) and expect(f"largest ||J - Jfd||/||J|| of {len(ratios)}", max(ratios), 0.0, tolerance)
    if kind == "monotone":
        # The upwind values and every limiter stay within 2 C and 10 C, the unlimited reconstruction leaves them, and
        # the limited fronts are narrower than the upwind one.
        profiles = [last_row(directory, "T")[1:] for directory in directories]
        beyond = [max(0.0, 2.0 - min(profile), max(profile) - 10.0) for profile in profiles]
        widths = [front_width(profile) for profile in profiles]
        print(f"unlimited beyond 2 C to 10 C by {beyond[1]:.3g} K -> {'pass' if beyond[1] > 0.01 else 'FAIL'}")
        return all([beyond[1] > 0.01] + [expect(f"{name}: beyond 2 C to 10 C, K", beyond[k], 0.0, 1.0e-6)
                                          for k, name in enumerate(LIMITERS) if k != 1]
                   + [expect(f"{name}: front width over the upwind one", widths[k] / widths[0], 0.0, 0.8)
                      for k, name in enumerate(LIMITERS) if k > 1])
    if kind == "finite":
        temperatures = [last_row(directory, "T") for directory in directories]
        ok = all(math.isfinite(value) for temperature in temperatures for value in temperature)
        print(f"finite observations {temperatures} -> {'pass' if ok else 'FAIL'}")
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
        refinements = change.get("refinements", 0)
        name = change.get("mesh", mesh[0] if mesh else None)
        if name and name.startswith("annulus_"):
            _, cells, order, level = name.split("_")
            settings = json.loads((directory / "Input" / "Basic.json").read_text())
            write_annulus(directory / "Input" / settings["geometry_settings"]["mesh_file_name"], cells, int(order), int(level))
        elif name:
            cells, distortion, more, *counts = MESHES[name]
            refinements += more
            settings = json.loads((directory / "Input" / "Basic.json").read_text())
            write_mesh(directory / "Input" / settings["geometry_settings"]["mesh_file_name"], cells, distortion,
                       settings["materials"][-1]["id"], *counts)
            if cells == "line":
                # A line has no sides, which the conditions of 2 and 4 close in the plane.
                path = directory / "Input" / "Conditions.json"
                conditions = json.loads(path.read_text())
                conditions["boundary_conditions"] = [entry for entry in conditions["boundary_conditions"]
                                                     if entry["id"] not in (2, 4)]
                path.write_text(json.dumps(conditions, indent=4))
        directories.append(directory)
        results.append(run(directory, arguments, refinements, change.get("options", "")))
    return 0 if check(kind, directories, results, arguments.ftcms) else 1


if __name__ == "__main__":
    sys.exit(main())
