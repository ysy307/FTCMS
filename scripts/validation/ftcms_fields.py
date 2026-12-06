"""Read an FTCMS field file in the physical frame and with the analysis names.

FTCMS writes its fields to one HDF5 file of every output time, or to a VTU file
per output time: on the intrinsic 2D mesh of the analysis plane, with the
`Output.json` variable names, a Lagrange potential as point data and everything
else as cell data. The analysis scripts work in
the project's (x, y, z) and with the names the in-house writer used; this puts
a grid in that form once, so every script reads either kind of file alike.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pyvista as pv

#: Output.json name -> the name the analysis scripts use.
ALIASES = {
    "temperature": "Temperature",
    "pressure": "Pressure",
    "water_content": "WaterContent",
    "ice_content": "IceContent",
    "water_flux": "waterFlux",
}


def computation_axes(path: Path) -> str | None:
    """The coordinates of the mesh file the analysis of the project above `path` keeps, as "xz", if any.

    An input without `simulation_settings.axes` is of the earlier numbering, whose 1 and 2 were the planes x-y and x-z.
    """
    for parent in [Path(path).resolve(), *Path(path).resolve().parents]:
        basic = parent / "Input" / "Basic.json"
        if basic.is_file():
            settings = json.loads(basic.read_text())["simulation_settings"]
            return settings.get("axes", {1: "xy", 2: "xz", 3: "xyz"}[int(settings["calculate_type"])])
    return None


#: The number XDMF's mixed topology gives a cell shape: its corners and its VTK type.
_SHAPES = {4: (3, pv.CellType.TRIANGLE), 5: (4, pv.CellType.QUAD)}


def hdf5_steps(path: Path) -> list[int]:
    """The numbers of the output times an HDF5 field file holds."""
    import h5py

    with h5py.File(path, "r") as handle:
        return sorted(int(number) for number in handle["steps"])


def _read_hdf5(path: Path, step: int) -> pv.UnstructuredGrid:
    """One output time of an HDF5 field file, as a grid.

    The file holds /mesh/points, /mesh/cells (the number of the shape before
    the corners of each cell) and /steps/<number>/{points,cells}/<name>.
    """
    import h5py

    with h5py.File(path, "r") as handle:
        points = np.asarray(handle["mesh/points"], dtype=float)
        cells = np.asarray(handle["mesh/cells"], dtype=np.int64)
        fields = {(kind, name): np.asarray(data) for kind, group in handle[f"steps/{step:06d}"].items()
                  for name, data in group.items()}
    types, k = [], 0
    while k < len(cells):
        corners, cell_type = _SHAPES[int(cells[k])]
        types.append(cell_type)
        # VTK has the number of corners where XDMF has that of the shape.
        cells[k] = corners
        k += 1 + corners
    grid = pv.UnstructuredGrid(cells, np.asarray(types, dtype=np.uint8),
                               np.column_stack([points, np.zeros(len(points))]))
    for (kind, name), values in fields.items():
        (grid.point_data if kind == "points" else grid.cell_data)[name] = values
    return grid


def _to_mesh_axes(values: np.ndarray, kept: list[int]) -> np.ndarray:
    """Rows of the analysis' components first, in the columns `kept` of the mesh file's x, y, z, the others zero."""
    placed = np.zeros((len(values), 3))
    count = min(len(kept), values.shape[1])
    placed[:, kept[:count]] = values[:, :count]
    return placed


def read_fields(path: Path, step: int | None = None) -> pv.DataSet:
    """The grid of one output time, in physical coordinates and with both names of every field.

    `step` is the number of the time in an HDF5 file, by default its last.
    """
    if Path(path).suffix == ".h5":
        grid = _read_hdf5(path, hdf5_steps(path)[-1] if step is None else step)
    else:
        grid = pv.read(path)
    # The analysis writes its own coordinates first; those of a file already in the mesh's leave z.
    kept = ["xyz".index(axis) for axis in computation_axes(path) or "xy"]
    if grid.bounds[5] - grid.bounds[4] != 0.0:
        kept = [0, 1, 2]
    grid.points = _to_mesh_axes(np.asarray(grid.points), kept)
    for data in (grid.point_data, grid.cell_data):
        # PETSc names a one-component point field "<name>.0".
        for written in [key for key in data.keys() if key.endswith(".0") and key[:-2] in ALIASES]:
            data[written[:-2]] = np.asarray(data[written])
        for name, alias in ALIASES.items():
            if name not in data or alias in data:
                continue
            values = np.asarray(data[name])
            if values.ndim == 2 and values.shape[1] in (2, 3):
                # A vector of the analysis: PETSc pads its components with zeros.
                values = _to_mesh_axes(values, kept)
            data[alias] = values
    return grid
