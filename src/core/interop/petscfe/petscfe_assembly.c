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
#include <petscfe.h>
#include <petscds.h>
#include <petscdmplex.h>

/* The largest number of components one field may have: a 3 x 3 tensor. */
#define FTCMS_ASSEMBLY_MAX_COMPONENTS 9

/*
 * The sizes of the assembly of a DM's DS.
 *
 * Every field must be a PetscFE holding the same quadrature object, which is
 * what PetscFECopyQuadrature arranges, and the cells must have intrinsic
 * coordinates.
 */
PetscErrorCode ftcms_assembly_sizes(DM dm, PetscInt *dim, PetscInt *num_points, PetscInt *num_dofs,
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
  PetscCall(DMGetDS(dm, &ds));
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
PetscErrorCode ftcms_assembly_dofs(DM dm, PetscInt num_dofs, PetscInt dof_offset[], PetscInt dof_components[])
{
  PetscDS  ds;
  PetscInt num_fields, f, b, k = 0, offset = 0;

  PetscFunctionBegin;
  PetscCall(DMGetDS(dm, &ds));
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

/*
 * The closure of a local vector on one cell.
 *
 *   coefficients : num_dofs
 */
PetscErrorCode ftcms_assembly_cell_closure(DM dm, Vec local_x, PetscInt cell, PetscInt num_dofs, PetscScalar coefficients[])
{
  PetscSection section;
  PetscScalar *closure = NULL;
  PetscInt     size    = 0, k;

  PetscFunctionBegin;
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(DMPlexVecGetClosure(dm, section, local_x, cell, &size, &closure));
  PetscCheck(size == num_dofs, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "Cell %" PetscInt_FMT " has a closure of %" PetscInt_FMT " dofs, not %" PetscInt_FMT, cell, size, num_dofs);
  for (k = 0; k < num_dofs; ++k) coefficients[k] = closure[k];
  PetscCall(DMPlexVecRestoreClosure(dm, section, local_x, cell, &size, &closure));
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
 * The physical basis of every closure dof at every quadrature point of one cell.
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
  PetscInt         dim, num_fields, Nq, f, q, k = 0;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMGetDS(dm, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&first));
  PetscCall(PetscFEGetQuadrature(first, &quadrature));
  PetscCall(PetscQuadratureGetData(quadrature, NULL, NULL, &Nq, NULL, &weights));
  PetscCheck(Nq == num_points, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "The quadrature has %" PetscInt_FMT " points, not %" PetscInt_FMT, Nq, num_points);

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

/* The points of the face quadrature, which every field shares through PetscFECopyQuadrature. */
PetscErrorCode ftcms_assembly_face_sizes(DM dm, PetscInt *num_points)
{
  PetscDS         ds;
  PetscFE         first;
  PetscQuadrature quadrature;

  PetscFunctionBegin;
  PetscCall(DMGetDS(dm, &ds));
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&first));
  PetscCall(PetscFEGetFaceQuadrature(first, &quadrature));
  PetscCall(PetscQuadratureGetData(quadrature, NULL, NULL, num_points, NULL, NULL));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The faces of one value of a label, and the cell each is integrated from.
 *
 * A face is a point of height one, and its cell is the first of its support,
 * as in PETSc's own boundary integration. On entry count is the capacity of
 * faces and cells, zero to count only; on return it is the number of faces.
 */
PetscErrorCode ftcms_assembly_label_faces(DM dm, const char label_name[], PetscInt value, PetscInt *count, PetscInt faces[],
                                          PetscInt cells[])
{
  DMLabel         label;
  IS              points;
  const PetscInt *indices;
  PetscInt        f_start, f_end, n = 0, i, k = 0, capacity = *count;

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
    if (capacity > 0) {
      PetscCheck(k < capacity, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "More faces than the caller's %" PetscInt_FMT, *count);
      PetscCall(DMPlexGetSupport(dm, indices[i], &support));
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

/*
 * The physical basis of every closure dof of a cell at the face quadrature
 * points of one of its faces.
 *
 *   coordinates : num_points * dim                              [q][d]
 *   normal      : dim, the unit normal pointing out of the cell
 *   measure     : num_points, face quadrature weight times the face det J
 *   values      : num_points * num_dofs * max_components        [q][k][c]
 *   gradients   : num_points * num_dofs * max_components * dim  [q][k][c][d]
 *
 * The face points are mapped into the cell's reference coordinates and the
 * cell basis is tabulated and pushed forward there, so a face sees the same
 * closure, orientation and map as the cell's volume terms.
 */
PetscErrorCode ftcms_assembly_face_basis(DM dm, PetscInt face, PetscInt cell, PetscInt num_points, PetscInt num_dofs,
                                         PetscInt max_components, PetscReal coordinates[], PetscReal normal[],
                                         PetscReal measure[], PetscReal values[], PetscReal gradients[])
{
  PetscDS          ds;
  PetscFE          first;
  PetscQuadrature  face_quadrature, cell_points;
  const PetscReal *weights;
  PetscReal       *J, *invJ, *detJ, *reference, *point_copy, *weight_copy, *cell_coordinates;
  PetscReal        area, volume, face_centroid[3], cell_centroid[3], orientation = 0.0;
  PetscInt         dim, num_fields, Nq, f, q, d, k = 0;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMGetDS(dm, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&first));
  PetscCall(PetscFEGetFaceQuadrature(first, &face_quadrature));
  PetscCall(PetscQuadratureGetData(face_quadrature, NULL, NULL, &Nq, NULL, &weights));
  PetscCheck(Nq == num_points, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "The face quadrature has %" PetscInt_FMT " points, not %" PetscInt_FMT, Nq, num_points);

  PetscCall(DMGetWorkArray(dm, Nq * dim * dim, MPIU_REAL, &J));
  PetscCall(DMGetWorkArray(dm, Nq * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMGetWorkArray(dm, Nq, MPIU_REAL, &detJ));
  PetscCall(DMGetWorkArray(dm, Nq * dim, MPIU_REAL, &reference));
  PetscCall(DMGetWorkArray(dm, Nq * dim, MPIU_REAL, &cell_coordinates));

  /* The face points and measure, from the face's own geometry. */
  PetscCall(DMPlexComputeCellGeometryFEM(dm, face, face_quadrature, coordinates, J, NULL, detJ));
  for (q = 0; q < Nq; ++q) measure[q] = weights[q] * detJ[q];

  /* The unit normal, turned to point away from the cell. */
  PetscCall(DMPlexComputeCellGeometryFVM(dm, face, &area, face_centroid, normal));
  PetscCall(DMPlexComputeCellGeometryFVM(dm, cell, &volume, cell_centroid, NULL));
  for (d = 0; d < dim; ++d) orientation += normal[d] * (face_centroid[d] - cell_centroid[d]);
  if (orientation < 0.0)
    for (d = 0; d < dim; ++d) normal[d] = -normal[d];

  /* The cell's geometry at the face points, through a quadrature that holds them. */
  PetscCall(DMPlexCoordinatesToReference(dm, cell, Nq, coordinates, reference));
  PetscCall(PetscMalloc1(Nq * dim, &point_copy));
  PetscCall(PetscMalloc1(Nq, &weight_copy));
  for (q = 0; q < Nq * dim; ++q) point_copy[q] = reference[q];
  for (q = 0; q < Nq; ++q) weight_copy[q] = 1.0;
  PetscCall(PetscQuadratureCreate(PETSC_COMM_SELF, &cell_points));
  PetscCall(PetscQuadratureSetData(cell_points, dim, 1, Nq, point_copy, weight_copy));
  PetscCall(DMPlexComputeCellGeometryFEM(dm, cell, cell_points, cell_coordinates, J, invJ, detJ));
  PetscCall(PetscQuadratureDestroy(&cell_points));

  for (f = 0; f < num_fields; ++f) {
    PetscFE         fe;
    PetscTabulation T;

    PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&fe));
    PetscCall(PetscFECreateTabulation(fe, 1, Nq, reference, 1, &T));
    PetscCall(push_field(dm, fe, T, k, Nq, num_dofs, max_components, cell_coordinates, J, invJ, detJ, values, gradients));
    k += T->Nb;
    PetscCall(PetscTabulationDestroy(&T));
  }

  PetscCall(DMRestoreWorkArray(dm, Nq * dim, MPIU_REAL, &cell_coordinates));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim, MPIU_REAL, &reference));
  PetscCall(DMRestoreWorkArray(dm, Nq, MPIU_REAL, &detJ));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim * dim, MPIU_REAL, &invJ));
  PetscCall(DMRestoreWorkArray(dm, Nq * dim * dim, MPIU_REAL, &J));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Add an element vector to a local vector, constrained dofs included, as PETSc's assembly does. */
PetscErrorCode ftcms_assembly_add_vector(DM dm, Vec local_f, PetscInt cell, const PetscScalar element[])
{
  PetscSection section;

  PetscFunctionBegin;
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(DMPlexVecSetClosure(dm, section, local_f, cell, element, ADD_ALL_VALUES));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Add a row-major element matrix to a matrix from DMCreateMatrix. */
PetscErrorCode ftcms_assembly_add_matrix(DM dm, Mat matrix, PetscInt cell, const PetscScalar element[])
{
  PetscSection section, global_section;

  PetscFunctionBegin;
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(DMGetGlobalSection(dm, &global_section));
  PetscCall(DMPlexMatSetClosure(dm, section, global_section, matrix, cell, element, ADD_VALUES));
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
