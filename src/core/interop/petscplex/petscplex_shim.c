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

/* The vertices of a cell's closure, in its order, counted from the first vertex of the mesh. */
static PetscErrorCode closure_vertices(DM dm, PetscInt cell, PetscInt *count, PetscInt vertices[])
{
  PetscInt *closure = NULL, size, v_start, v_end, k;

  PetscFunctionBegin;
  PetscCall(DMPlexGetDepthStratum(dm, 0, &v_start, &v_end));
  PetscCall(DMPlexGetTransitiveClosure(dm, cell, PETSC_TRUE, &size, &closure));
  *count = 0;
  for (k = 0; k < size; ++k)
    if (closure[2 * k] >= v_start && closure[2 * k] < v_end) vertices[(*count)++] = closure[2 * k] - v_start;
  PetscCall(DMPlexRestoreTransitiveClosure(dm, cell, PETSC_TRUE, &size, &closure));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The affine map of the reference cell that takes each vertex of the target cell to the same vertex of the source
 * cell: xi_source = A xi_target + b. Its columns come from the edges at the target's first vertex, each along one
 * reference axis, as at the first vertex of every PETSc reference cell.
 */
static void reference_map(PetscInt dim, PetscInt count, const PetscScalar corners[], const PetscInt position[], PetscReal A[],
                          PetscReal b[])
{
  PetscInt k, d, e, nonzero, axis;

  for (k = 1; k < count; ++k) {
    nonzero = 0;
    axis    = 0;
    for (d = 0; d < dim; ++d)
      if (PetscAbsScalar(corners[k * dim + d] - corners[d]) > 0.5) {
        ++nonzero;
        axis = d;
      }
    if (nonzero != 1) continue;
    for (e = 0; e < dim; ++e)
      A[e * dim + axis] = PetscRealPart(corners[position[k] * dim + e] - corners[position[0] * dim + e]) /
                          PetscRealPart(corners[k * dim + axis] - corners[axis]);
  }
  for (e = 0; e < dim; ++e) {
    b[e] = PetscRealPart(corners[position[0] * dim + e]);
    for (d = 0; d < dim; ++d) b[e] -= A[e * dim + d] * PetscRealPart(corners[d]);
  }
}

/*
 * Give the target the curved map of the source: Lagrange coordinates of the source's degree, shared by neighbouring
 * cells, whose values are the source's map at the points the target element's functionals evaluate. Collective.
 *
 *   numbers : the target cell of each source cell, from zero
 *   axes    : the source coordinates the target keeps, from zero, one per target coordinate
 *
 * The target is the source, rebuilt from the same vertices in the same order, each cell's vertices maybe in another
 * order; or the source itself, whose coordinates are then made continuous in place (PETSc reads a curved simplex mesh
 * with coordinates of one cell each). Leaves a mesh of straight cells, and one curved in place already continuous, as
 * they are.
 */
PetscErrorCode ftcms_plex_carry_coordinates(DM source, DM target, const PetscInt numbers[], PetscInt num_axes, const PetscInt axes[])
{
  DM                 copy, coordinate_dm, reference_cell;
  PetscFE            element;
  PetscDualSpace     dual;
  Vec                coordinates;
  DMPolytopeType     shape;
  const PetscScalar *array;
  PetscScalar       *corners = NULL;
  PetscReal         *mapped, *physical, *values, A[9], b[3];
  PetscInt          *component, source_vertices[8], target_vertices[8], position[8];
  PetscInt           degree, dim, source_dim, c_start, c_end, c, cell, size, count, num_functionals, j, k, d, e;
  PetscBool          continuous = PETSC_TRUE, simplex, in_place = source == target ? PETSC_TRUE : PETSC_FALSE, is_dg;

  PetscFunctionBegin;
  PetscCall(ftcms_coordinate_degree(source, &degree));
  if (degree == 1) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(DMGetCoordinateDM(source, &coordinate_dm));
  {
    PetscFE source_element;

    PetscCall(DMGetField(coordinate_dm, 0, NULL, (PetscObject *)&source_element));
    PetscCall(PetscFEGetDualSpace(source_element, &dual));
    PetscCall(PetscDualSpaceLagrangeGetContinuity(dual, &continuous));
  }
  if (in_place && continuous) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(DMGetDimension(target, &dim));
  PetscCall(DMGetCoordinateDim(source, &source_dim));
  PetscCall(DMPlexIsSimplex(source, &simplex));
  /* Only the first rank holds cells: the others' element must still be the one distribution gives them. */
  PetscCallMPI(MPIU_Allreduce(MPI_IN_PLACE, &simplex, 1, MPI_C_BOOL, MPI_LOR, PetscObjectComm((PetscObject)source)));

  /* The source keeps its map in a copy while the target is given its own element. */
  PetscCall(DMClone(source, &copy));
  PetscCall(PetscFECreateLagrange(PetscObjectComm((PetscObject)target), dim, num_axes, simplex, degree, PETSC_DETERMINE, &element));
  PetscCall(DMSetCoordinateDim(target, num_axes));
  PetscCall(DMSetCoordinateDisc(target, element, PETSC_FALSE, PETSC_FALSE));
  PetscCall(DMGetCoordinateDM(target, &coordinate_dm));
  PetscCall(DMCreateLocalVector(coordinate_dm, &coordinates));
  PetscCall(PetscFEGetDualSpace(element, &dual));
  PetscCall(PetscDualSpaceGetDimension(dual, &num_functionals));
  PetscCall(PetscMalloc4(num_functionals * dim, &mapped, num_functionals * source_dim, &physical, num_functionals, &values,
                         num_functionals, &component));

  PetscCall(DMPlexGetHeightStratum(copy, 0, &c_start, &c_end));
  for (c = c_start; c < c_end; ++c) {
    cell = in_place ? c : numbers[c - c_start];
    PetscCall(DMPlexGetCellType(copy, c, &shape));
    PetscCall(DMPlexCreateReferenceCell(PETSC_COMM_SELF, shape, &reference_cell));
    PetscCall(DMPlexGetCellCoordinates(reference_cell, 0, &is_dg, &size, &array, &corners));
    PetscCall(closure_vertices(copy, c, &count, source_vertices));
    PetscCall(closure_vertices(target, cell, &count, target_vertices));
    for (k = 0; k < count; ++k) {
      position[k] = -1;
      for (j = 0; j < count; ++j)
        if (source_vertices[j] == target_vertices[k]) position[k] = j;
      PetscCheck(position[k] >= 0, PETSC_COMM_SELF, PETSC_ERR_PLIB, "A vertex of cell %" PetscInt_FMT " is not in its source", cell);
    }
    PetscCall(PetscArrayzero(A, 9));
    reference_map(dim, count, corners, position, A, b);
    PetscCall(DMPlexRestoreCellCoordinates(reference_cell, 0, &is_dg, &size, &array, &corners));
    PetscCall(DMDestroy(&reference_cell));
    /* The target element's values are those of the source's map at the points its functionals evaluate. */
    for (j = 0; j < num_functionals; ++j) {
      PetscQuadrature  functional;
      const PetscReal *point, *weight;
      PetscInt         num_components;

      PetscCall(PetscDualSpaceGetFunctional(dual, j, &functional));
      PetscCall(PetscQuadratureGetData(functional, NULL, &num_components, NULL, &point, &weight));
      for (d = 0; d < num_components; ++d)
        if (weight[d] != 0.0) component[j] = d;
      for (e = 0; e < dim; ++e) {
        mapped[j * dim + e] = b[e];
        for (d = 0; d < dim; ++d) mapped[j * dim + e] += A[e * dim + d] * point[d];
      }
    }
    PetscCall(DMPlexReferenceToCoordinates(copy, c, num_functionals, mapped, physical));
    for (j = 0; j < num_functionals; ++j) values[j] = physical[j * source_dim + axes[component[j]]];
    PetscCall(DMPlexVecSetClosure(coordinate_dm, NULL, coordinates, cell, values, INSERT_VALUES));
  }
  PetscCall(DMSetCoordinatesLocal(target, coordinates));
  PetscCall(PetscFree4(mapped, physical, values, component));
  PetscCall(VecDestroy(&coordinates));
  PetscCall(PetscFEDestroy(&element));
  PetscCall(DMDestroy(&copy));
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
  PetscCall(ftcms_coordinate_degree(*dm, &count));
  /* PETSc maps the children of a curved cell by the straight lines between their vertices. */
  PetscCheck(count == 1, PetscObjectComm((PetscObject)*dm), PETSC_ERR_SUP,
             "Not implemented: refining curved cells, whose children PETSc maps by straight lines; refine the mesh where it is made");
  count = 8;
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
