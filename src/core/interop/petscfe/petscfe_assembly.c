/*
 * The per-cell PETSc access of a cell-major volume assembly, reachable from Fortran.
 *
 * The assembly loop itself is Fortran. What it needs from PETSc for one cell
 * is here: the closure of the state, the physical basis at the quadrature
 * points, and the scatter of an element vector or matrix. The physical basis
 * is mapped with PETSc's own push-forward, so an H1 field and an H(div) field
 * (contravariant Piola) are mapped exactly as PETSc's pointwise assembly maps
 * them, and the closure carries PETSc's orientation flips.
 */
#include "petscfe_space.h"

/* The largest number of components one field may have: a 3 x 3 tensor. */
#define FTCMS_ASSEMBLY_MAX_COMPONENTS 9

/*
 * The cell shapes the DM has elements for, one block of an assembly each. On
 * entry count is the capacity of shapes.
 */
PetscErrorCode ftcms_assembly_shapes(DM dm, PetscInt *count, PetscInt shapes[])
{
  PetscInt num_ds, s;

  PetscFunctionBegin;
  PetscCall(DMGetNumDS(dm, &num_ds));
  PetscCheck(num_ds <= *count, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "The DM has elements for %" PetscInt_FMT " cell shapes", num_ds);
  for (s = 0; s < num_ds; ++s) {
    PetscDS        ds;
    PetscFE        fe;
    PetscDualSpace dual;
    DM             cell;
    DMPolytopeType shape;

    PetscCall(DMGetRegionNumDS(dm, s, NULL, NULL, &ds, NULL));
    PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&fe));
    PetscCall(PetscFEGetDualSpace(fe, &dual));
    PetscCall(PetscDualSpaceGetDM(dual, &cell));
    PetscCall(DMPlexGetCellType(cell, 0, &shape));
    shapes[s] = shape;
  }
  *count = num_ds;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The shape of every given cell. */
PetscErrorCode ftcms_assembly_cell_shapes(DM dm, PetscInt num_cells, const PetscInt cells[], PetscInt shapes[])
{
  PetscInt c;

  PetscFunctionBegin;
  for (c = 0; c < num_cells; ++c) {
    DMPolytopeType shape;

    PetscCall(DMPlexGetCellType(dm, cells[c], &shape));
    shapes[c] = shape;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The sizes of the assembly on cells of one shape.
 *
 * Every field must be a PetscFE holding the same quadrature object, which is
 * what PetscFECopyQuadrature arranges, and the cells must have intrinsic
 * coordinates.
 */
PetscErrorCode ftcms_assembly_sizes(DM dm, PetscInt shape, PetscInt *dim, PetscInt *num_points, PetscInt *num_dofs,
                                    PetscInt *num_components, PetscInt *max_components)
{
  PetscDS         ds;
  PetscQuadrature first = NULL;
  PetscInt        cdim, num_fields, f;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, dim));
  PetscCall(DMGetCoordinateDim(dm, &cdim));
  PetscCheck(*dim == cdim, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP,
             "The assembly needs intrinsic coordinates: dim %" PetscInt_FMT " but coordinate dim %" PetscInt_FMT, *dim, cdim);
  PetscCall(ftcms_shape_ds(dm, (DMPolytopeType)shape, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  *num_dofs       = 0;
  *num_components = 0;
  *max_components = 0;
  for (f = 0; f < num_fields; ++f) {
    PetscObject     discretisation;
    PetscClassId    id;
    PetscFE         fe;
    PetscQuadrature quadrature;
    PetscInt        Nb, Nc;

    PetscCall(PetscDSGetDiscretization(ds, f, &discretisation));
    PetscCall(PetscObjectGetClassId(discretisation, &id));
    PetscCheck(id == PETSCFE_CLASSID, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP, "Field %" PetscInt_FMT " is not a PetscFE", f);
    fe = (PetscFE)discretisation;
    PetscCall(PetscFEGetQuadrature(fe, &quadrature));
    if (!first) first = quadrature;
    PetscCheck(quadrature == first, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP,
               "Field %" PetscInt_FMT " holds another quadrature than field 0", f);
    PetscCall(PetscFEGetDimension(fe, &Nb));
    PetscCall(PetscFEGetNumComponents(fe, &Nc));
    PetscCheck(Nc <= FTCMS_ASSEMBLY_MAX_COMPONENTS, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP,
               "Field %" PetscInt_FMT " has %" PetscInt_FMT " components", f, Nc);
    *num_dofs += Nb;
    *num_components += Nc;
    *max_components = PetscMax(*max_components, Nc);
  }
  PetscCheck(first, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_WRONGSTATE, "The DS has no field");
  PetscCall(PetscQuadratureGetData(first, NULL, NULL, num_points, NULL, NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * For every closure dof, the components before its field and the field's
 * number of components. A closure is field-major and a field's dofs follow
 * its basis order.
 */
PetscErrorCode ftcms_assembly_dofs(DM dm, PetscInt shape, PetscInt num_dofs, PetscInt dof_offset[], PetscInt dof_components[])
{
  PetscDS  ds;
  PetscInt num_fields, f, b, k = 0, offset = 0;

  PetscFunctionBegin;
  PetscCall(ftcms_shape_ds(dm, (DMPolytopeType)shape, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  for (f = 0; f < num_fields; ++f) {
    PetscFE  fe;
    PetscInt Nb, Nc;

    PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&fe));
    PetscCall(PetscFEGetDimension(fe, &Nb));
    PetscCall(PetscFEGetNumComponents(fe, &Nc));
    PetscCheck(k + Nb <= num_dofs, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "The closure has more than %" PetscInt_FMT " dofs", num_dofs);
    for (b = 0; b < Nb; ++b, ++k) {
      dof_offset[k]     = offset;
      dof_components[k] = Nc;
    }
    offset += Nc;
  }
  PetscCheck(k == num_dofs, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "The closure has %" PetscInt_FMT " dofs, not %" PetscInt_FMT, k, num_dofs);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The local cells are c_start to c_end - 1. */
PetscErrorCode ftcms_assembly_cells(DM dm, PetscInt *c_start, PetscInt *c_end)
{
  PetscFunctionBegin;
  PetscCall(DMPlexGetHeightStratum(dm, 0, c_start, c_end));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Which of some points this rank owns: one if it does, zero if another rank does. */
PetscErrorCode ftcms_assembly_owned(DM dm, PetscInt num_points, const PetscInt points[], PetscInt owned[])
{
  PetscInt i;

  PetscFunctionBegin;
  for (i = 0; i < num_points; ++i) {
    PetscBool remote;

    PetscCall(ftcms_is_remote(dm, points[i], &remote));
    owned[i] = remote ? 0 : 1;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Where every closure dof of some cells is kept.
 *
 *   dofs  : num_cells * num_dofs, position in a local vector, from one
 *   signs : num_cells * num_dofs, the orientation's factor, one or minus one
 *   rows  : num_cells * num_dofs, row of a matrix from DMCreateMatrix, negative
 *           where constrained; not read when NULL
 *
 * The positions are read off the closure of a vector that counts its entries,
 * so they follow PETSc's own closure order and orientation flips. A closure
 * that is not a signed permutation of the vector is refused. A closure is
 * field-major, so the face fields that follow the fields of the elements come
 * last, and only the first num_dofs are read.
 */
PetscErrorCode ftcms_assembly_closure_map(DM dm, PetscInt num_cells, const PetscInt cells[], PetscInt num_dofs, PetscInt dofs[],
                                          PetscReal signs[], PetscInt rows[])
{
  PetscSection section, global_section = NULL;
  Vec          counter;
  PetscScalar *marks;
  PetscInt     n, i, c, k;

  PetscFunctionBegin;
  PetscCall(DMGetLocalSection(dm, &section));
  if (rows) PetscCall(DMGetGlobalSection(dm, &global_section));
  PetscCall(DMCreateLocalVector(dm, &counter));
  PetscCall(VecGetLocalSize(counter, &n));
  PetscCall(VecGetArrayWrite(counter, &marks));
  for (i = 0; i < n; ++i) marks[i] = i + 1;
  PetscCall(VecRestoreArrayWrite(counter, &marks));
  for (c = 0; c < num_cells; ++c) {
    PetscScalar *closure = NULL;
    PetscInt     size    = 0;

    PetscCall(DMPlexVecGetClosure(dm, section, counter, cells[c], &size, &closure));
    PetscCheck(size >= num_dofs, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
               "Cell %" PetscInt_FMT " has a closure of %" PetscInt_FMT " dofs, fewer than %" PetscInt_FMT, cells[c], size, num_dofs);
    for (k = 0; k < num_dofs; ++k) {
      const PetscReal mark     = PetscRealPart(closure[k]);
      const PetscInt  position = (PetscInt)(PetscAbsReal(mark) + 0.5);

      PetscCheck(position >= 1 && position <= n && PetscAbsReal(mark) == (PetscReal)position, PetscObjectComm((PetscObject)dm),
                 PETSC_ERR_SUP, "The closure of cell %" PetscInt_FMT " is not a signed permutation of the vector", cells[c]);
      dofs[c * num_dofs + k]  = position;
      signs[c * num_dofs + k] = mark < 0.0 ? -1.0 : 1.0;
    }
    PetscCall(DMPlexVecRestoreClosure(dm, section, counter, cells[c], &size, &closure));
    if (rows) {
      PetscInt *indices = NULL;

      PetscCall(DMPlexGetClosureIndices(dm, section, global_section, cells[c], PETSC_TRUE, &size, &indices, NULL, NULL));
      PetscCheck(size >= num_dofs, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
                 "Cell %" PetscInt_FMT " has %" PetscInt_FMT " matrix rows, fewer than %" PetscInt_FMT, cells[c], size, num_dofs);
      for (k = 0; k < num_dofs; ++k) rows[c * num_dofs + k] = indices[k];
      PetscCall(DMPlexRestoreClosureIndices(dm, section, global_section, cells[c], PETSC_TRUE, &size, &indices, NULL, NULL));
    }
  }
  PetscCall(VecDestroy(&counter));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Open a local vector for reading; close it with ftcms_assembly_close_read. */
PetscErrorCode ftcms_assembly_open_read(Vec vector, PetscInt *size, const PetscScalar **array)
{
  PetscFunctionBegin;
  PetscCall(VecGetLocalSize(vector, size));
  PetscCall(VecGetArrayRead(vector, array));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_assembly_close_read(Vec vector, const PetscScalar **array)
{
  PetscFunctionBegin;
  PetscCall(VecRestoreArrayRead(vector, array));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Open a local vector for adding; close it with ftcms_assembly_close. */
PetscErrorCode ftcms_assembly_open(Vec vector, PetscInt *size, PetscScalar **array)
{
  PetscFunctionBegin;
  PetscCall(VecGetLocalSize(vector, size));
  PetscCall(VecGetArray(vector, array));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_assembly_close(Vec vector, PetscScalar **array)
{
  PetscFunctionBegin;
  PetscCall(VecRestoreArray(vector, array));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Push one field's reference tabulation forward at every point of one cell.
 *
 * T is tabulated at the num_points points whose geometry J, invJ and detJ the
 * cell has there; k is the closure position of the field's first dof.
 */
static PetscErrorCode push_field(DM dm, PetscFE fe, PetscTabulation T, PetscInt k, PetscInt num_points, PetscInt num_dofs,
                                 PetscInt max_components, PetscReal coordinates[], PetscReal J[], PetscReal invJ[],
                                 PetscReal detJ[], PetscReal values[], PetscReal gradients[])
{
  PetscInt dim, Nb = T->Nb, Nc = T->Nc, q, b, c, d;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCheck(k + Nb <= num_dofs && Nc <= max_components, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "A field does not fit the caller's layout");
  for (q = 0; q < num_points; ++q) {
    PetscFEGeom geometry;

    /* One point at a time: a cell that is not affine has its own J at every point. */
    PetscCall(PetscMemzero(&geometry, sizeof(geometry)));
    geometry.mode      = PETSC_FEGEOM_BASIC;
    geometry.isAffine  = PETSC_TRUE;
    geometry.dim       = dim;
    geometry.dimEmbed  = dim;
    geometry.numCells  = 1;
    geometry.numPoints = 1;
    geometry.v         = &coordinates[q * dim];
    geometry.J         = &J[q * dim * dim];
    geometry.invJ      = &invJ[q * dim * dim];
    geometry.detJ      = &detJ[q];
    for (b = 0; b < Nb; ++b) {
      PetscScalar value[FTCMS_ASSEMBLY_MAX_COMPONENTS], gradient[FTCMS_ASSEMBLY_MAX_COMPONENTS * 3];
      PetscInt    row = (q * num_dofs + k + b) * max_components;

      for (c = 0; c < Nc; ++c) {
        value[c] = T->T[0][(q * Nb + b) * Nc + c];
        for (d = 0; d < dim; ++d) gradient[c * dim + d] = T->T[1][((q * Nb + b) * Nc + c) * dim + d];
      }
      PetscCall(PetscFEPushforward(fe, &geometry, 1, value));
      PetscCall(PetscFEPushforwardGradient(fe, &geometry, 1, gradient));
      for (c = 0; c < max_components; ++c) {
        values[row + c] = c < Nc ? PetscRealPart(value[c]) : 0.0;
        for (d = 0; d < dim; ++d) gradients[(row + c) * dim + d] = c < Nc ? PetscRealPart(gradient[c * dim + d]) : 0.0;
      }
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The physical basis of every closure dof of one cell at given points of its
 * reference cell. J, invJ and detJ are filled with the cell's map there.
 */
static PetscErrorCode basis_at(DM dm, PetscInt cell, PetscInt num_points, const PetscReal reference[], PetscInt num_dofs,
                               PetscInt max_components, PetscReal coordinates[], PetscReal J[], PetscReal invJ[], PetscReal detJ[],
                               PetscReal values[], PetscReal gradients[])
{
  PetscDS         ds;
  PetscQuadrature cell_points;
  PetscReal      *point_copy, *weight_copy;
  PetscInt        dim, num_fields, f, q, k = 0;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(ftcms_cell_ds(dm, cell, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  /* The cell's map at the points, through a quadrature that holds them. */
  PetscCall(PetscMalloc1(num_points * dim, &point_copy));
  PetscCall(PetscMalloc1(num_points, &weight_copy));
  for (q = 0; q < num_points * dim; ++q) point_copy[q] = reference[q];
  for (q = 0; q < num_points; ++q) weight_copy[q] = 1.0;
  PetscCall(PetscQuadratureCreate(PETSC_COMM_SELF, &cell_points));
  PetscCall(PetscQuadratureSetData(cell_points, dim, 1, num_points, point_copy, weight_copy));
  PetscCall(DMPlexComputeCellGeometryFEM(dm, cell, cell_points, coordinates, J, invJ, detJ));
  PetscCall(PetscQuadratureDestroy(&cell_points));
  for (f = 0; f < num_fields; ++f) {
    PetscFE         fe;
    PetscTabulation T;

    PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&fe));
    PetscCall(PetscFECreateTabulation(fe, 1, num_points, reference, 1, &T));
    PetscCall(push_field(dm, fe, T, k, num_points, num_dofs, max_components, coordinates, J, invJ, detJ, values, gradients));
    k += T->Nb;
    PetscCall(PetscTabulationDestroy(&T));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The vertices of a cell of one shape: the points of its vertex quadrature. */
PetscErrorCode ftcms_assembly_vertices(PetscInt shape, PetscInt *count)
{
  PetscFunctionBegin;
  *count = DMPolytopeTypeGetNumVertices((DMPolytopeType)shape);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The vertex quadrature of one cell, after its Nq quadrature points in the layouts of
 * ftcms_assembly_cell_basis: the vertices of the reference cell, each weighing an equal
 * share of its volume, which the weights of the quadrature sum to, times det J there.
 */
static PetscErrorCode add_vertex_points(DM dm, PetscInt cell, PetscFE first, PetscInt Nq, const PetscReal weights[],
                                        PetscInt num_vertices, PetscInt num_dofs, PetscInt max_components,
                                        PetscReal coordinates[], PetscReal measure[], PetscReal values[], PetscReal gradients[])
{
  PetscDualSpace     dual;
  DM                 reference_cell;
  Vec                corners;
  const PetscScalar *corner;
  PetscReal         *J, *invJ, *detJ, *reference, volume = 0.0;
  PetscInt           dim, size, q, v;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(PetscFEGetDualSpace(first, &dual));
  PetscCall(PetscDualSpaceGetDM(dual, &reference_cell));
  PetscCall(DMGetCoordinatesLocal(reference_cell, &corners));
  PetscCall(VecGetLocalSize(corners, &size));
  PetscCheck(size == num_vertices * dim, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "Cell %" PetscInt_FMT " has %" PetscInt_FMT " vertex points, its reference cell %" PetscInt_FMT " coordinates", cell,
             num_vertices, size);
  for (q = 0; q < Nq; ++q) volume += weights[q];
  PetscCall(DMGetWorkArray(dm, num_vertices * dim * dim, MPIU_REAL, &J));
  PetscCall(DMGetWorkArray(dm, num_vertices * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMGetWorkArray(dm, num_vertices, MPIU_REAL, &detJ));
  PetscCall(DMGetWorkArray(dm, num_vertices * dim, MPIU_REAL, &reference));
  PetscCall(VecGetArrayRead(corners, &corner));
  for (q = 0; q < num_vertices * dim; ++q) reference[q] = PetscRealPart(corner[q]);
  PetscCall(VecRestoreArrayRead(corners, &corner));
  PetscCall(basis_at(dm, cell, num_vertices, reference, num_dofs, max_components, &coordinates[Nq * dim], J, invJ, detJ,
                     &values[Nq * num_dofs * max_components], &gradients[Nq * num_dofs * max_components * dim]));
  for (v = 0; v < num_vertices; ++v) measure[Nq + v] = volume / num_vertices * detJ[v];
  PetscCall(DMRestoreWorkArray(dm, num_vertices * dim, MPIU_REAL, &reference));
  PetscCall(DMRestoreWorkArray(dm, num_vertices, MPIU_REAL, &detJ));
  PetscCall(DMRestoreWorkArray(dm, num_vertices * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMRestoreWorkArray(dm, num_vertices * dim * dim, MPIU_REAL, &J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The physical basis of every closure dof at every quadrature point of one cell, and
 * at its vertices after them when num_points counts them too.
 *
 *   coordinates : num_points * dim                              [q][d]
 *   measure     : num_points, quadrature weight times det J     [q]
 *   values      : num_points * num_dofs * max_components        [q][k][c]
 *   gradients   : num_points * num_dofs * max_components * dim  [q][k][c][d]
 *
 * Components past a field's own are zero.
 */
PetscErrorCode ftcms_assembly_cell_basis(DM dm, PetscInt cell, PetscInt num_points, PetscInt num_dofs, PetscInt max_components,
                                         PetscReal coordinates[], PetscReal measure[], PetscReal values[], PetscReal gradients[])
{
  PetscDS          ds;
  PetscFE          first;
  PetscQuadrature  quadrature;
  const PetscReal *weights;
  PetscReal       *J, *invJ, *detJ;
  DMPolytopeType   shape;
  PetscInt         dim, num_fields, Nq, Nv, f, q, k = 0;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(ftcms_cell_ds(dm, cell, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&first));
  PetscCall(PetscFEGetQuadrature(first, &quadrature));
  PetscCall(PetscQuadratureGetData(quadrature, NULL, NULL, &Nq, NULL, &weights));
  PetscCall(DMPlexGetCellType(dm, cell, &shape));
  Nv = DMPolytopeTypeGetNumVertices(shape);
  PetscCheck(num_points == Nq || num_points == Nq + Nv, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "The quadrature has %" PetscInt_FMT " points and the cell %" PetscInt_FMT " vertices, not %" PetscInt_FMT " points",
             Nq, Nv, num_points);
  if (num_points > Nq)
    PetscCall(add_vertex_points(dm, cell, first, Nq, weights, Nv, num_dofs, max_components, coordinates, measure, values, gradients));

  PetscCall(DMGetWorkArray(dm, Nq * dim * dim, MPIU_REAL, &J));
  PetscCall(DMGetWorkArray(dm, Nq * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMGetWorkArray(dm, Nq, MPIU_REAL, &detJ));
  PetscCall(DMPlexComputeCellGeometryFEM(dm, cell, quadrature, coordinates, J, invJ, detJ));
  for (q = 0; q < Nq; ++q) measure[q] = weights[q] * detJ[q];

  for (f = 0; f < num_fields; ++f) {
    PetscFE         fe;
    PetscTabulation T;

    PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&fe));
    PetscCall(PetscFEGetCellTabulation(fe, 1, &T));
    PetscCall(push_field(dm, fe, T, k, Nq, num_dofs, max_components, coordinates, J, invJ, detJ, values, gradients));
    k += T->Nb;
  }

  PetscCall(DMRestoreWorkArray(dm, Nq, MPIU_REAL, &detJ));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim * dim, MPIU_REAL, &J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The points of the face quadrature of cells of one shape, which every field shares through PetscFECopyQuadrature. */
PetscErrorCode ftcms_assembly_face_sizes(DM dm, PetscInt shape, PetscInt *num_points)
{
  PetscDS         ds;
  PetscFE         first;
  PetscQuadrature quadrature;

  PetscFunctionBegin;
  PetscCall(ftcms_shape_ds(dm, (DMPolytopeType)shape, &ds));
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&first));
  PetscCall(PetscFEGetFaceQuadrature(first, &quadrature));
  PetscCall(PetscQuadratureGetData(quadrature, NULL, NULL, num_points, NULL, NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The faces of one value of a label, and the cell each is integrated from.
 *
 * A face is a point of height one, and its cell is the first of its support,
 * as in PETSc's own boundary integration; one of another rank is that rank's to
 * integrate. On entry count is the capacity of faces and cells, zero to count
 * only; on return it is the number of faces.
 */
PetscErrorCode ftcms_assembly_label_faces(DM dm, const char label_name[], PetscInt value, PetscInt *count, PetscInt faces[],
                                          PetscInt cells[])
{
  DMLabel         label;
  IS              points;
  const PetscInt *indices;
  PetscInt        f_start, f_end, n = 0, i, k = 0, capacity = *count;
  PetscBool       remote;

  PetscFunctionBegin;
  PetscCall(DMGetLabel(dm, label_name, &label));
  PetscCheck(label, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_WRONG, "The DM has no label %s", label_name);
  PetscCall(DMPlexGetHeightStratum(dm, 1, &f_start, &f_end));
  PetscCall(DMLabelGetStratumIS(label, value, &points));
  if (points) {
    PetscCall(ISGetLocalSize(points, &n));
    PetscCall(ISGetIndices(points, &indices));
  }
  for (i = 0; i < n; ++i) {
    const PetscInt *support;
    PetscInt        size;

    if (indices[i] < f_start || indices[i] >= f_end) continue;
    PetscCall(DMPlexGetSupportSize(dm, indices[i], &size));
    if (size < 1) continue;
    PetscCall(DMPlexGetSupport(dm, indices[i], &support));
    PetscCall(ftcms_is_remote(dm, support[0], &remote));
    if (remote) continue;
    if (capacity > 0) {
      PetscCheck(k < capacity, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "More faces than the caller's %" PetscInt_FMT, *count);
      faces[k] = indices[i];
      cells[k] = support[0];
    }
    ++k;
  }
  if (points) {
    PetscCall(ISRestoreIndices(points, &indices));
    PetscCall(ISDestroy(&points));
  }
  *count = k;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_reference_face(DM dm, PetscInt face, PetscInt cell, DM reference_cell, PetscReal origin[], PetscReal face_map[],
                                    PetscReal centroid[])
{
  const PetscInt *cone, *reference_cone;
  PetscReal       face_det, volume;
  PetscInt        size, reference_size, local;

  PetscFunctionBegin;
  PetscCall(DMPlexGetConeSize(dm, cell, &size));
  PetscCall(DMPlexGetCone(dm, cell, &cone));
  for (local = 0; local < size; ++local)
    if (cone[local] == face) break;
  PetscCheck(local < size, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_WRONG,
             "Point %" PetscInt_FMT " is not a face of cell %" PetscInt_FMT, face, cell);
  PetscCall(DMPlexGetConeSize(reference_cell, 0, &reference_size));
  PetscCheck(size == reference_size, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_WRONG,
             "Cell %" PetscInt_FMT " has %" PetscInt_FMT " faces, its reference cell %" PetscInt_FMT, cell, size, reference_size);
  PetscCall(DMPlexGetCone(reference_cell, 0, &reference_cone));
  PetscCall(DMPlexComputeCellGeometryFEM(reference_cell, reference_cone[local], NULL, origin, face_map, NULL, &face_det));
  PetscCall(DMPlexComputeCellGeometryFVM(reference_cell, 0, &volume, centroid, NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

void ftcms_outward_frame(PetscInt dim, const PetscReal J[], const PetscReal face_map[], const PetscReal reference[],
                         const PetscReal centroid[], PetscReal *length, PetscReal normal[])
{
  PetscReal along[2][3] = {{0.0}}, outward = 0.0;
  PetscInt  d, e, f;

  if (dim == 1) {
    *length   = 1.0;
    normal[0] = 1.0;
  } else {
    for (e = 0; e < dim - 1; ++e)
      for (d = 0; d < dim; ++d)
        for (f = 0; f < dim; ++f) along[e][d] += J[d * dim + f] * face_map[f * dim + e];
    if (dim == 2) {
      normal[0] = along[0][1];
      normal[1] = -along[0][0];
    } else {
      normal[0] = along[0][1] * along[1][2] - along[0][2] * along[1][1];
      normal[1] = along[0][2] * along[1][0] - along[0][0] * along[1][2];
      normal[2] = along[0][0] * along[1][1] - along[0][1] * along[1][0];
    }
    *length = 0.0;
    for (d = 0; d < dim; ++d) *length += PetscSqr(normal[d]);
    *length = PetscSqrtReal(*length);
    for (d = 0; d < dim; ++d) normal[d] /= *length;
  }
  for (d = 0; d < dim; ++d)
    for (e = 0; e < dim; ++e) outward += normal[d] * J[d * dim + e] * (reference[e] - centroid[e]);
  if (outward < 0.0)
    for (d = 0; d < dim; ++d) normal[d] = -normal[d];
}

/*
 * The physical basis of every closure dof of a cell at the face quadrature
 * points of one of its faces.
 *
 *   coordinates : num_points * dim                              [q][d]
 *   normals     : num_points * dim, unit normals out of the cell [q][d]
 *   measure     : num_points, face quadrature weight times the face's area element
 *   values      : num_points * num_dofs * max_components        [q][k][c]
 *   gradients   : num_points * num_dofs * max_components * dim  [q][k][c][d]
 *
 * As in PETSc's own face tabulation, the face quadrature is laid on the
 * reference cell's face of the same number and mapped by the cell: a face sees
 * the closure, the orientation and the map the cell's volume terms see, and a
 * curved cell gives its own normal and area element at every point.
 */
PetscErrorCode ftcms_assembly_face_basis(DM dm, PetscInt face, PetscInt cell, PetscInt num_points, PetscInt num_dofs,
                                         PetscInt max_components, PetscReal coordinates[], PetscReal normals[],
                                         PetscReal measure[], PetscReal values[], PetscReal gradients[])
{
  PetscDS          ds;
  PetscFE          first;
  PetscDualSpace   dual;
  DM               reference_cell;
  PetscQuadrature  face_quadrature;
  const PetscReal *points, *weights;
  PetscReal       *J, *invJ, *detJ, *reference;
  PetscReal        origin[3], face_map[9], centroid[3];
  PetscInt         dim, Nq, q, d, e;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(ftcms_cell_ds(dm, cell, &ds));
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&first));
  PetscCall(PetscFEGetFaceQuadrature(first, &face_quadrature));
  PetscCall(PetscQuadratureGetData(face_quadrature, NULL, NULL, &Nq, &points, &weights));
  PetscCheck(Nq == num_points, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "The face quadrature has %" PetscInt_FMT " points, not %" PetscInt_FMT, Nq, num_points);
  PetscCall(PetscFEGetDualSpace(first, &dual));
  PetscCall(PetscDualSpaceGetDM(dual, &reference_cell));
  PetscCall(ftcms_reference_face(dm, face, cell, reference_cell, origin, face_map, centroid));

  PetscCall(DMGetWorkArray(dm, Nq * dim * dim, MPIU_REAL, &J));
  PetscCall(DMGetWorkArray(dm, Nq * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMGetWorkArray(dm, Nq, MPIU_REAL, &detJ));
  PetscCall(DMGetWorkArray(dm, Nq * dim, MPIU_REAL, &reference));
  for (q = 0; q < Nq; ++q)
    for (d = 0; d < dim; ++d) {
      reference[q * dim + d] = origin[d];
      for (e = 0; e < dim - 1; ++e) reference[q * dim + d] += face_map[d * dim + e] * (points[q * (dim - 1) + e] + 1.0);
    }
  PetscCall(basis_at(dm, cell, Nq, reference, num_dofs, max_components, coordinates, J, invJ, detJ, values, gradients));

  for (q = 0; q < Nq; ++q) {
    PetscReal length;

    ftcms_outward_frame(dim, &J[q * dim * dim], face_map, &reference[q * dim], centroid, &length, &normals[q * dim]);
    measure[q] = weights[q] * length;
  }

  PetscCall(DMRestoreWorkArray(dm, Nq * dim, MPIU_REAL, &reference));
  PetscCall(DMRestoreWorkArray(dm, Nq, MPIU_REAL, &detJ));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim * dim, MPIU_REAL, &J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The measure, the centroid and a unit normal of a face of a cell, or the measure and the centroid of a cell, as
 * PETSc's finite-volume geometry gives them. That geometry reads only the vertices; on curved cells they are
 * integrated by Gauss points exact for the map's degree k: the volume element and the coordinates multiply to degree 3k.
 * A curved face's normal is its mean, out of the first cell of its support.
 */
PetscErrorCode ftcms_point_geometry(DM dm, PetscInt point, PetscReal *measure, PetscReal centroid[], PetscReal normal[])
{
  DM               reference_cell = NULL;
  PetscQuadrature  quadrature = NULL, mapped;
  DMPolytopeType   shape;
  const PetscReal *points = NULL, *weights, one = 1.0;
  PetscReal       *x, *J, *invJ, *detJ, *reference, *unit;
  PetscReal        origin[3] = {0.0}, face_map[9] = {0.0}, inside[3] = {0.0}, length, sum[3] = {0.0};
  PetscInt         degree, dim, height, cell = point, Nq, q, d, e;

  PetscFunctionBegin;
  PetscCall(ftcms_coordinate_degree(dm, &degree));
  if (degree == 1) {
    PetscCall(DMPlexComputeCellGeometryFVM(dm, point, measure, centroid, normal));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMPlexGetPointHeight(dm, point, &height));
  if (height == 1) {
    const PetscInt *support;

    PetscCall(DMPlexGetSupport(dm, point, &support));
    cell = support[0];
  }
  /* The face of a segment is a point, of one point and unit weight. */
  PetscCall(DMPlexGetCellType(dm, point, &shape));
  Nq      = 1;
  weights = &one;
  if (DMPolytopeTypeGetDim(shape) > 0) {
    if (DMPolytopeTypeGetNumVertices(shape) == DMPolytopeTypeGetDim(shape) + 1)
      PetscCall(PetscDTSimplexQuadrature(DMPolytopeTypeGetDim(shape), 3 * degree, PETSCDTSIMPLEXQUAD_DEFAULT, &quadrature));
    else PetscCall(PetscDTGaussTensorQuadrature(DMPolytopeTypeGetDim(shape), 1, 3 * degree / 2 + 1, -1.0, 1.0, &quadrature));
    PetscCall(PetscQuadratureGetData(quadrature, NULL, NULL, &Nq, &points, &weights));
  }
  PetscCall(PetscMalloc5(Nq * dim, &x, Nq * dim * dim, &J, Nq * dim * dim, &invJ, Nq, &detJ, Nq * dim, &unit));
  /* The quadrature below takes the reference points as its own. */
  PetscCall(PetscMalloc1(Nq * dim, &reference));
  if (height == 1) {
    DMPolytopeType cell_shape;

    PetscCall(DMPlexGetCellType(dm, cell, &cell_shape));
    PetscCall(DMPlexCreateReferenceCell(PETSC_COMM_SELF, cell_shape, &reference_cell));
    PetscCall(ftcms_reference_face(dm, point, cell, reference_cell, origin, face_map, inside));
    PetscCall(DMDestroy(&reference_cell));
  }
  for (q = 0; q < Nq; ++q)
    for (d = 0; d < dim; ++d) {
      reference[q * dim + d] = height == 1 ? origin[d] : points[q * dim + d];
      for (e = 0; e < dim - 1 && height == 1; ++e) reference[q * dim + d] += face_map[d * dim + e] * (points[q * (dim - 1) + e] + 1.0);
    }
  PetscCall(PetscQuadratureCreate(PETSC_COMM_SELF, &mapped));
  PetscCall(PetscQuadratureSetData(mapped, dim, 1, Nq, reference, NULL));
  PetscCall(DMPlexComputeCellGeometryFEM(dm, cell, mapped, x, J, invJ, detJ));
  *measure = 0.0;
  for (d = 0; d < dim; ++d) centroid[d] = 0.0;
  for (q = 0; q < Nq; ++q) {
    PetscReal w;

    if (height == 1) ftcms_outward_frame(dim, &J[q * dim * dim], face_map, &reference[q * dim], inside, &length, &unit[q * dim]);
    w = weights[q] * (height == 1 ? length : detJ[q]);
    *measure += w;
    for (d = 0; d < dim; ++d) {
      centroid[d] += w * x[q * dim + d];
      if (height == 1) sum[d] += w * unit[q * dim + d];
    }
  }
  for (d = 0; d < dim; ++d) centroid[d] /= *measure;
  if (height == 1 && normal) {
    length = 0.0;
    for (d = 0; d < dim; ++d) length += PetscSqr(sum[d]);
    for (d = 0; d < dim; ++d) normal[d] = sum[d] / PetscSqrtReal(length);
  }
  PetscCall(PetscQuadratureDestroy(&mapped));
  PetscCall(PetscFree5(x, J, invJ, detJ, unit));
  PetscCall(PetscQuadratureDestroy(&quadrature));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The faces between two cells at least one of which this rank owns.
 *
 *   faces     : count
 *   cells     : count * 2, the cells of each face                  [i][side]
 *   assembled : count, one where this rank owns the face, zero otherwise
 *
 * Every face is assembled by the one rank that owns it, which holds both its cells
 * where the mesh overlaps by one layer of cells. On entry count is the capacity of
 * the arrays, zero to count only.
 */
PetscErrorCode ftcms_assembly_interior_faces(DM dm, PetscInt *count, PetscInt faces[], PetscInt cells[], PetscInt assembled[])
{
  PetscInt f_start, f_end, f, n = 0, capacity = *count;

  PetscFunctionBegin;
  PetscCall(DMPlexGetHeightStratum(dm, 1, &f_start, &f_end));
  for (f = f_start; f < f_end; ++f) {
    const PetscInt *support;
    PetscInt        size;
    PetscBool       remote, remote_cells[2];

    PetscCall(DMPlexGetSupportSize(dm, f, &size));
    PetscCall(ftcms_is_remote(dm, f, &remote));
    if (size != 2) continue;
    PetscCall(DMPlexGetSupport(dm, f, &support));
    PetscCall(ftcms_is_remote(dm, support[0], &remote_cells[0]));
    PetscCall(ftcms_is_remote(dm, support[1], &remote_cells[1]));
    if (remote_cells[0] && remote_cells[1]) continue;
    if (capacity > 0) {
      PetscCheck(n < capacity, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "More faces than the caller's %" PetscInt_FMT, capacity);
      faces[n]         = f;
      cells[2 * n]     = support[0];
      cells[2 * n + 1] = support[1];
      assembled[n]     = remote ? 0 : 1;
    }
    ++n;
  }
  *count = n;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The physical basis of every closure dof of a cell at given physical points, which
 * a face of the cell holds: what the cell on the other side of the face sees there.
 * The layouts are those of ftcms_assembly_face_basis.
 */
PetscErrorCode ftcms_assembly_trace_basis(DM dm, PetscInt cell, PetscInt num_points, const PetscReal coordinates[], PetscInt num_dofs,
                                          PetscInt max_components, PetscReal values[], PetscReal gradients[])
{
  PetscReal *J, *invJ, *detJ, *reference, *mapped;
  PetscInt   dim;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMGetWorkArray(dm, num_points * dim * dim, MPIU_REAL, &J));
  PetscCall(DMGetWorkArray(dm, num_points * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMGetWorkArray(dm, num_points, MPIU_REAL, &detJ));
  PetscCall(DMGetWorkArray(dm, num_points * dim, MPIU_REAL, &reference));
  PetscCall(DMGetWorkArray(dm, num_points * dim, MPIU_REAL, &mapped));
  PetscCall(DMPlexCoordinatesToReference(dm, cell, num_points, coordinates, reference));
  PetscCall(basis_at(dm, cell, num_points, reference, num_dofs, max_components, mapped, J, invJ, detJ, values, gradients));
  PetscCall(DMRestoreWorkArray(dm, num_points * dim, MPIU_REAL, &mapped));
  PetscCall(DMRestoreWorkArray(dm, num_points * dim, MPIU_REAL, &reference));
  PetscCall(DMRestoreWorkArray(dm, num_points, MPIU_REAL, &detJ));
  PetscCall(DMRestoreWorkArray(dm, num_points * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMRestoreWorkArray(dm, num_points * dim * dim, MPIU_REAL, &J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The fields of unknowns on faces alone: first is the number of the first, which
 * follows the fields of the elements, and count how many there are.
 */
PetscErrorCode ftcms_assembly_face_fields(DM dm, PetscInt *first, PetscInt *count)
{
  PetscSection section;
  PetscDS      ds;
  PetscInt     num_fields;

  PetscFunctionBegin;
  PetscCall(DMGetDS(dm, &ds));
  PetscCall(PetscDSGetNumFields(ds, first));
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(PetscSectionGetNumFields(section, &num_fields));
  *count = num_fields - *first;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The unknowns one face field has on one face, and the corners of the face.
 *
 *   positions   : count, position in a local vector, from one
 *   rows        : count, row of a matrix from DMCreateMatrix
 *   num_corners : the vertices of the face's closure: one for the point a face of a segment is, two for an edge,
 *                 three or four for a face of a solid
 *   corners     : num_corners * dim, in the order of the closure, which goes round a face   [corner][d]
 *
 * The unknowns are the values at points spaced evenly on the face, or at its middle
 * for one unknown. On entry count is the capacity of positions and rows; on return
 * it is the number of unknowns, zero where the field has none on the face.
 */
PetscErrorCode ftcms_assembly_face_unknowns(DM dm, PetscInt face, PetscInt field, PetscInt *count, PetscInt positions[], PetscInt rows[],
                                            PetscInt *num_corners, PetscReal corners[])
{
  PetscSection           section, coordinate_section;
  ISLocalToGlobalMapping map;
  Vec                    coordinates;
  const PetscScalar     *raw;
  PetscInt              *closure = NULL;
  PetscInt               dim, num_dof, offset, k, d, coordinate_offset, size, v_start, v_end, capacity = *count;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(PetscSectionGetFieldDof(section, face, field, &num_dof));
  *count = num_dof;
  if (!num_dof) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCheck(num_dof <= capacity, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "Face %" PetscInt_FMT " has %" PetscInt_FMT " unknowns of field %" PetscInt_FMT ", more than %" PetscInt_FMT, face, num_dof, field, capacity);
  PetscCall(PetscSectionGetFieldOffset(section, face, field, &offset));
  for (k = 0; k < num_dof; ++k) positions[k] = offset + k;
  PetscCall(DMGetLocalToGlobalMapping(dm, &map));
  PetscCall(ISLocalToGlobalMappingApply(map, num_dof, positions, rows));
  for (k = 0; k < num_dof; ++k) positions[k] += 1;
  PetscCall(DMPlexGetDepthStratum(dm, 0, &v_start, &v_end));
  PetscCall(DMGetCoordinatesLocal(dm, &coordinates));
  PetscCall(DMGetCoordinateSection(dm, &coordinate_section));
  PetscCall(VecGetArrayRead(coordinates, &raw));
  PetscCall(DMPlexGetTransitiveClosure(dm, face, PETSC_TRUE, &size, &closure));
  *num_corners = 0;
  for (k = 0; k < 2 * size; k += 2) {
    if (closure[k] < v_start || closure[k] >= v_end) continue;
    PetscCheck(*num_corners < 4, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP, "Face %" PetscInt_FMT " has more than four corners", face);
    PetscCall(PetscSectionGetOffset(coordinate_section, closure[k], &coordinate_offset));
    for (d = 0; d < dim; ++d) corners[*num_corners * dim + d] = PetscRealPart(raw[coordinate_offset + d]);
    ++*num_corners;
  }
  PetscCall(DMPlexRestoreTransitiveClosure(dm, face, PETSC_TRUE, &size, &closure));
  PetscCall(VecRestoreArrayRead(coordinates, &raw));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The centroids of the cells of one face and the mean of their measures per measure of the face.
 *
 *   centers : num_cells * dim
 */
PetscErrorCode ftcms_assembly_face_geometry(DM dm, PetscInt face, PetscInt num_cells, const PetscInt cells[], PetscReal centers[],
                                            PetscReal *extent)
{
  PetscReal measure, center[3], normal[3], total = 0.0;
  PetscInt  dim, c, d;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  for (c = 0; c < num_cells; ++c) {
    PetscCall(ftcms_point_geometry(dm, cells[c], &measure, center, NULL));
    for (d = 0; d < dim; ++d) centers[c * dim + d] = center[d];
    total += measure;
  }
  PetscCall(ftcms_point_geometry(dm, face, &measure, center, normal));
  *extent = total / (num_cells * measure);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Add a row-major element matrix to the given rows of a matrix; a negative row or column is skipped. */
PetscErrorCode ftcms_assembly_add_matrix(Mat matrix, PetscInt num_dofs, const PetscInt rows[], const PetscScalar element[])
{
  PetscFunctionBegin;
  PetscCall(MatSetValues(matrix, num_dofs, rows, num_dofs, rows, element, ADD_VALUES));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Finish the assembly of a matrix the element matrices were added to. */
PetscErrorCode ftcms_assembly_finish_matrix(Mat matrix)
{
  PetscFunctionBegin;
  PetscCall(MatAssemblyBegin(matrix, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(matrix, MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}
