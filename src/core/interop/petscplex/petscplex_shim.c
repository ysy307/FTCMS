/*
 * A DMPlex whose cells need not have one shape.
 *
 * PETSc's DMPlexCreateFromCellListPetsc takes one number of corners for every
 * cell. ftcms_plex_from_cells is the same construction with a number per cell.
 */
#include "../petscfe/petscfe_space.h"

/*
 * An interpolated mesh of the cells and vertices of the first rank.
 *
 *   corners     : num_cells, vertices of each cell
 *   cells       : their vertices, cell after cell, from zero
 *   coordinates : num_vertices * cdim, vertex-major
 *
 * Every rank but the first passes no cells and no vertices. Cells of one shape
 * must follow each other: PETSc's refinement numbers the points of a type as one range.
 */
PetscErrorCode ftcms_plex_from_cells(PetscInt dim, PetscInt num_cells, PetscInt num_vertices, const PetscInt corners[],
                                     const PetscInt cells[], PetscInt cdim, const PetscReal coordinates[], DM *dm)
{
  DM          interpolated;
  PetscInt   *cones, c, v, k = 0, size = 0;
  PetscMPIInt rank;

  PetscFunctionBegin;
  PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
  PetscCheck(rank == 0 || (num_cells == 0 && num_vertices == 0), PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "Only the first rank gives cells");
  PetscCall(DMCreate(PETSC_COMM_WORLD, dm));
  PetscCall(DMSetType(*dm, DMPLEX));
  PetscCall(DMSetDimension(*dm, dim));
  PetscCall(DMPlexSetChart(*dm, 0, num_cells + num_vertices));
  for (c = 0; c < num_cells; ++c) PetscCall(DMPlexSetConeSize(*dm, c, corners[c]));
  PetscCall(DMSetUp(*dm));
  PetscCall(DMPlexGetCones(*dm, &cones));
  for (c = 0; c < num_cells; ++c) size += corners[c];
  for (k = 0; k < size; ++k) {
    v = cells[k];
    PetscCheck(v >= 0 && v < num_vertices, PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE, "A cell names vertex %" PetscInt_FMT, v);
    cones[k] = v + num_cells;
  }
  PetscCall(DMPlexSymmetrize(*dm));
  PetscCall(DMPlexStratify(*dm));
  PetscCall(DMPlexInterpolate(*dm, &interpolated));
  PetscCall(DMDestroy(dm));
  *dm = interpolated;
  PetscCall(DMPlexBuildCoordinatesFromCellList(*dm, cdim, rank == 0 ? coordinates : NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Refine the mesh uniformly, once. Collective.
 *
 * PETSc gives the refined coordinates the element of one cell shape and maps every
 * cell by it afterwards. On a mesh of more than one shape that element is taken
 * away again, so each cell is mapped by its own vertices.
 */
PetscErrorCode ftcms_plex_refine(DM *dm)
{
  DM       refined, coordinates;
  PetscInt shapes[8], count = 8;

  PetscFunctionBegin;
  PetscCall(DMPlexSetRefinementUniform(*dm, PETSC_TRUE));
  PetscCall(DMRefine(*dm, PetscObjectComm((PetscObject)*dm), &refined));
  PetscCall(DMDestroy(dm));
  *dm = refined;
  PetscCall(ftcms_space_shapes(*dm, &count, shapes));
  if (count > 1) {
    PetscCall(DMGetCoordinateDM(*dm, &coordinates));
    PetscCall(DMClearDS(coordinates));
    PetscCall(DMClearFields(coordinates));
    PetscCall(DMSetNumFields(coordinates, 1));
    PetscCall(DMCreateDS(coordinates));
    PetscCall(DMSetCoordinateField(*dm, NULL));
    PetscCall(DMGetCoordinatesLocalSetUp(*dm));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * A copy of the mesh on which unknowns may be coupled across the faces of cells. Collective.
 *
 * Every rank gets the cells that touch its own besides them, and the label "vtk",
 * by which PETSc's VTU writer knows a rank's own cells. A matrix of it takes its
 * nonzeros from the first assembly: PETSc's own pattern either couples the unknowns
 * of one cell's points or those of two cells' interiors, and a method here may need both.
 */
PetscErrorCode ftcms_plex_couple(DM dm, DM *coupled)
{
  PetscMPIInt size;

  PetscFunctionBegin;
  PetscCallMPI(MPI_Comm_size(PetscObjectComm((PetscObject)dm), &size));
  if (size == 1) {
    PetscCall(DMClone(dm, coupled));
  } else {
    PetscInt c_start, c_end, c;

    PetscCall(DMPlexDistributeOverlap(dm, 1, NULL, coupled));
    PetscCall(DMCreateLabel(*coupled, "vtk"));
    PetscCall(DMPlexGetHeightStratum(*coupled, 0, &c_start, &c_end));
    for (c = c_start; c < c_end; ++c) {
      PetscBool remote;

      PetscCall(ftcms_is_remote(*coupled, c, &remote));
      if (!remote) PetscCall(DMSetLabelValue(*coupled, "vtk", c, 1));
    }
  }
  PetscCall(DMSetMatrixPreallocateSkip(*coupled, PETSC_TRUE));
  PetscFunctionReturn(PETSC_SUCCESS);
}
