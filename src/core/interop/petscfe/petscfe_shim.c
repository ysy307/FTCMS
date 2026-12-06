/*
 * The fields of a DM, evaluated inside its cells and reachable from Fortran.
 */
#include "petscfe_space.h"

/*
 * The map of one cell at some of its reference points.
 *
 * An affine cell has one map, computed once; any other has its own Jacobian at
 * every point. v, J, invJ and detJ hold num_points entries either way.
 */
static PetscErrorCode cell_map(DM dm, PetscInt cell, PetscInt num_points, const PetscReal points[], PetscReal v[], PetscReal J[],
                               PetscReal invJ[], PetscReal detJ[])
{
  PetscQuadrature quadrature;
  PetscReal      *copy, *weights;
  PetscBool       affine;
  PetscInt        dim, p, d;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(ftcms_cell_is_affine(dm, cell, &affine));
  if (affine) {
    for (p = 0; p < num_points; ++p)
      PetscCall(DMPlexComputeCellGeometryAffineFEM(dm, cell, &v[p * dim], &J[p * dim * dim], &invJ[p * dim * dim], &detJ[p]));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  PetscCall(PetscMalloc1(num_points * dim, &copy));
  PetscCall(PetscMalloc1(num_points, &weights));
  for (d = 0; d < num_points * dim; ++d) copy[d] = points[d];
  for (p = 0; p < num_points; ++p) weights[p] = 1.0;
  PetscCall(PetscQuadratureCreate(PETSC_COMM_SELF, &quadrature));
  PetscCall(PetscQuadratureSetData(quadrature, dim, 1, num_points, copy, weights));
  PetscCall(DMPlexComputeCellGeometryFEM(dm, cell, quadrature, v, J, invJ, detJ));
  PetscCall(PetscQuadratureDestroy(&quadrature));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The physical value and divergence of one field inside one cell.
 *
 * This is a reconstruction, not an assembly: it reads the cell's own degrees of
 * freedom and maps the reference basis to physical space with PETSc's own
 * pushforward, which for an H(div) field is the contravariant Piola map. The
 * conservation audit needs a value that does not come from the same element
 * loop it is checking, and it needs the map to be the one the assembly used,
 * not a second implementation of it.
 *
 *   ref_points : num_points * dim, point-major, on the reference cell
 *   values     : num_points * num_components
 *   divergence : num_points                       (may be NULL)
 *
 * The closure carries PETSc's orientation flips, so a facet degree of freedom
 * shared by two cells is read with each cell's own sign.
 */
static PetscErrorCode evaluate_cell(DM dm, Vec local_x, PetscInt field, PetscInt cell, PetscInt num_points,
                                    const PetscReal ref_points[], PetscScalar values[], PetscScalar divergence[],
                                    PetscScalar gradients[])
{
  PetscDS         ds;
  PetscFE         fe;
  PetscSection    section;
  PetscTabulation tab;
  PetscFEGeom     fegeom;
  PetscScalar    *closure = NULL;
  PetscScalar     u[3], u_x[9];
  PetscReal      *v, *J, *invJ, *detJ;
  PetscInt        num_fields, Nb, Nc, closure_offset = 0, csize, dim, cdim, f, p, b, c, d;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMGetCoordinateDim(dm, &cdim));
  PetscCheck(dim == cdim, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP,
             "The reconstruction needs intrinsic coordinates: dim %" PetscInt_FMT " but coordinate dim %" PetscInt_FMT, dim, cdim);

  PetscCall(ftcms_cell_ds(dm, cell, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  PetscCheck(field >= 0 && field < num_fields, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_OUTOFRANGE,
             "Field %" PetscInt_FMT " is not one of the %" PetscInt_FMT " fields", field, num_fields);

  /* A closure is field-major, so this field starts past every earlier field. */
  for (f = 0; f < field; ++f) {
    PetscFE  fe_prev;
    PetscInt Nb_prev;

    PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&fe_prev));
    PetscCall(PetscFEGetDimension(fe_prev, &Nb_prev));
    closure_offset += Nb_prev;
  }
  PetscCall(PetscDSGetDiscretization(ds, field, (PetscObject *)&fe));
  PetscCall(PetscFEGetDimension(fe, &Nb));
  PetscCall(PetscFEGetNumComponents(fe, &Nc));
  PetscCheck(Nc <= 3, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP, "At most three components, not %" PetscInt_FMT, Nc);

  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(DMPlexVecGetClosure(dm, section, local_x, cell, &csize, &closure));
  PetscCall(PetscFECreateTabulation(fe, 1, num_points, ref_points, 1, &tab));
  PetscCall(PetscMalloc4(num_points * dim, &v, num_points * dim * dim, &J, num_points * dim * dim, &invJ, num_points, &detJ));
  PetscCall(cell_map(dm, cell, num_points, ref_points, v, J, invJ, detJ));

  PetscCall(PetscMemzero(&fegeom, sizeof(fegeom)));
  fegeom.mode       = PETSC_FEGEOM_BASIC;
  fegeom.isAffine   = PETSC_TRUE;
  fegeom.dim        = dim;
  fegeom.dimEmbed   = cdim;
  fegeom.numCells   = 1;
  fegeom.numPoints  = 1;

  for (p = 0; p < num_points; ++p) {
    fegeom.v    = &v[p * dim];
    fegeom.J    = &J[p * dim * dim];
    fegeom.invJ = &invJ[p * dim * dim];
    fegeom.detJ = &detJ[p];
    for (c = 0; c < Nc; ++c) {
      u[c] = 0.0;
      for (d = 0; d < cdim; ++d) u_x[c * cdim + d] = 0.0;
    }
    for (b = 0; b < Nb; ++b) {
      const PetscScalar coefficient = closure[closure_offset + b];

      for (c = 0; c < Nc; ++c) {
        u[c] += coefficient * tab->T[0][(p * Nb + b) * Nc + c];
        for (d = 0; d < cdim; ++d) u_x[c * cdim + d] += coefficient * tab->T[1][((p * Nb + b) * Nc + c) * cdim + d];
      }
    }
    PetscCall(PetscFEPushforward(fe, &fegeom, 1, u));
    PetscCall(PetscFEPushforwardGradient(fe, &fegeom, 1, u_x));

    for (c = 0; c < Nc; ++c) values[p * Nc + c] = u[c];
    if (gradients) {
      for (c = 0; c < Nc; ++c)
        for (d = 0; d < cdim; ++d) gradients[(p * Nc + c) * cdim + d] = u_x[c * cdim + d];
    }
    if (divergence) {
      PetscScalar div = 0.0;

      for (c = 0; c < Nc && c < cdim; ++c) div += u_x[c * cdim + c];
      divergence[p] = div;
    }
  }

  PetscCall(PetscFree4(v, J, invJ, detJ));
  PetscCall(PetscTabulationDestroy(&tab));
  PetscCall(DMPlexVecRestoreClosure(dm, section, local_x, cell, &csize, &closure));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_petscfe_evaluate_cell(DM dm, Vec local_x, PetscInt field, PetscInt cell,
                                           PetscInt num_points, const PetscReal ref_points[],
                                           PetscScalar values[], PetscScalar divergence[])
{
  PetscFunctionBegin;
  PetscCall(evaluate_cell(dm, local_x, field, cell, num_points, ref_points, values, divergence, NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The same evaluation with the physical gradient of every component:
 *   gradients : num_points * Nc * dim, point-major, then component, then direction
 */
PetscErrorCode ftcms_petscfe_evaluate_cell_gradient(DM dm, Vec local_x, PetscInt field, PetscInt cell,
                                                    PetscInt num_points, const PetscReal ref_points[],
                                                    PetscScalar values[], PetscScalar gradients[])
{
  PetscFunctionBegin;
  PetscCall(evaluate_cell(dm, local_x, field, cell, num_points, ref_points, values, NULL, gradients));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Whether a point lies in the bounding box of a cell's nodes, a little enlarged: by a millionth, and on a curved cell,
 * whose sides may bow out between its nodes, by a tenth.
 */
static PetscErrorCode point_is_near(DM dm, PetscInt cell, const PetscReal point[], PetscBool *near)
{
  const PetscScalar *array;
  PetscScalar       *x = NULL;
  PetscBool          is_dg;
  PetscInt           dim, size, i, d, degree;

  PetscFunctionBegin;
  PetscCall(DMGetCoordinateDim(dm, &dim));
  PetscCall(ftcms_coordinate_degree(dm, &degree));
  PetscCall(DMPlexGetCellCoordinates(dm, cell, &is_dg, &size, &array, &x));
  *near = PETSC_TRUE;
  for (d = 0; d < dim; ++d) {
    PetscReal low = PETSC_MAX_REAL, high = PETSC_MIN_REAL, slack;

    for (i = 0; i < size / dim; ++i) {
      low  = PetscMin(low, PetscRealPart(x[i * dim + d]));
      high = PetscMax(high, PetscRealPart(x[i * dim + d]));
    }
    slack = (degree > 1 ? 0.1 : 1.0e-6) * (high - low);
    if (point[d] < low - slack || point[d] > high + slack) *near = PETSC_FALSE;
  }
  PetscCall(DMPlexRestoreCellCoordinates(dm, cell, &is_dg, &size, &array, &x));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Reference coordinates of physical points inside one cell.
 *
 * The inverse of the map the evaluation above uses, so a caller that knows where
 * a point lies in the mesh can ask for the field there. A point far outside a
 * cell that is not affine may have no reference coordinates; they are then set
 * far outside the reference cell.
 *
 *   points     : num_points * dim, point-major, physical
 *   ref_points : num_points * dim, point-major, on the reference cell
 */
PetscErrorCode ftcms_petscfe_reference_coordinates(DM dm, PetscInt cell, PetscInt num_points,
                                                   const PetscReal points[], PetscReal ref_points[])
{
  PetscReal v0[3], J[9], invJ[9], detJ;
  PetscBool affine;
  PetscInt  dim, p, i, j;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(ftcms_cell_is_affine(dm, cell, &affine));
  if (affine) PetscCall(DMPlexComputeCellGeometryAffineFEM(dm, cell, v0, J, invJ, &detJ));
  for (p = 0; p < num_points; ++p) {
    if (affine) {
      for (i = 0; i < dim; ++i) {
        PetscReal xi = -1.0;

        for (j = 0; j < dim; ++j) xi += invJ[i * dim + j] * (points[p * dim + j] - v0[j]);
        ref_points[p * dim + i] = xi;
      }
    } else {
      PetscBool near;

      PetscCall(point_is_near(dm, cell, &points[p * dim], &near));
      if (near) PetscCall(DMPlexCoordinatesToReference(dm, cell, 1, &points[p * dim], &ref_points[p * dim]));
      else
        for (i = 0; i < dim; ++i) ref_points[p * dim + i] = PETSC_MAX_REAL;
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
