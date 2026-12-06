/*
 * The finite-element spaces of a DMPlex whose cells may have more than one shape.
 *
 * A DM field holds one PetscFE, and a PetscFE lives on one cell shape. Every
 * shape of the mesh therefore has its own PetscDS here, the first as the DM's
 * default and the others on the region of their cells, and one section holds
 * the unknowns of all of them: the points cells share, edges and vertices, carry
 * the same unknowns whatever the shape of the cell.
 *
 * The section is built here rather than by DMCreateLocalSection for a second
 * reason. PETSc's asks for the symmetries of the unknowns interior to a cell,
 * which no other cell shares and which therefore never permute, and refuses the
 * spaces where these are not signed permutations: RT of degree one and more on
 * triangles, among others. Only the symmetries of the shared points are given.
 */
#include "petscfe_space.h"
#include <petscsf.h>
#include <petscsnes.h>
/* A space type of its own sets the operations of a PetscSpace, which only the private header declares. */
#include <petsc/private/petscfeimpl.h>

/* The kinds of element, as in petscfe_space.F90: what the degrees of freedom are. */
#define FTCMS_ELEMENT_VALUE       0 /* point values of a scalar */
#define FTCMS_ELEMENT_FLUX        1 /* normal components, H(div) */
#define FTCMS_ELEMENT_CIRCULATION 2 /* tangential components, H(curl) */
#define FTCMS_ELEMENT_FACET       3 /* values at the middle of the faces, Crouzeix-Raviart */

/* The most DSs a DM has: the default and one region per further cell shape. */
#define FTCMS_MAX_DS 8

/*
 * The label that holds the number of each constrained point of a field, NULL
 * where no condition has constrained it.
 *
 * It is composed with the DM and is not one of its labels: those pass to a clone,
 * whose fields are other ones and are not constrained by it.
 */
static PetscErrorCode get_constraint_label(DM dm, PetscInt field, PetscBool create, DMLabel *label)
{
  char name[64];

  PetscFunctionBegin;
  PetscCall(PetscSNPrintf(name, sizeof(name), "ftcms_essential_%" PetscInt_FMT, field));
  PetscCall(PetscObjectQuery((PetscObject)dm, name, (PetscObject *)label));
  if (!*label && create) {
    PetscCall(DMLabelCreate(PETSC_COMM_SELF, name, label));
    PetscCall(PetscObjectCompose((PetscObject)dm, name, (PetscObject)*label));
    PetscCall(PetscObjectDereference((PetscObject)*label));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The label that marks with one the faces that carry face field `index`, NULL where none does; composed like the constraints. */
static PetscErrorCode get_face_field_label(DM dm, PetscInt index, PetscBool create, DMLabel *label)
{
  char name[64];

  PetscFunctionBegin;
  PetscCall(PetscSNPrintf(name, sizeof(name), "ftcms_face_field_%" PetscInt_FMT, index));
  PetscCall(PetscObjectQuery((PetscObject)dm, name, (PetscObject *)label));
  if (!*label && create) {
    PetscCall(DMLabelCreate(PETSC_COMM_SELF, name, label));
    PetscCall(PetscObjectCompose((PetscObject)dm, name, (PetscObject)*label));
    PetscCall(PetscObjectDereference((PetscObject)*label));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode ds_shape(PetscDS ds, DMPolytopeType *shape)
{
  PetscFE        fe;
  PetscDualSpace dual;
  DM             cell;

  PetscFunctionBegin;
  PetscCall(PetscDSGetDiscretization(ds, 0, (PetscObject *)&fe));
  PetscCall(PetscFEGetDualSpace(fe, &dual));
  PetscCall(PetscDualSpaceGetDM(dual, &cell));
  PetscCall(DMPlexGetCellType(cell, 0, shape));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_shape_ds(DM dm, DMPolytopeType shape, PetscDS *ds)
{
  PetscInt num_ds, s;

  PetscFunctionBegin;
  PetscCall(DMGetNumDS(dm, &num_ds));
  for (s = 0; s < num_ds; ++s) {
    DMPolytopeType found;

    PetscCall(DMGetRegionNumDS(dm, s, NULL, NULL, ds, NULL));
    PetscCall(ds_shape(*ds, &found));
    if (found == shape) PetscFunctionReturn(PETSC_SUCCESS);
  }
  SETERRQ(PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG, "The DM has no element for cells of shape %s", DMPolytopeTypes[shape]);
}

PetscErrorCode ftcms_is_remote(DM dm, PetscInt point, PetscBool *remote)
{
  PetscSF         sf;
  const PetscInt *leaves;
  PetscInt        num_roots, num_leaves, position;

  PetscFunctionBegin;
  *remote = PETSC_FALSE;
  PetscCall(DMGetPointSF(dm, &sf));
  PetscCall(PetscSFGetGraph(sf, &num_roots, &num_leaves, &leaves, NULL));
  if (num_roots < 0) PetscFunctionReturn(PETSC_SUCCESS);
  if (!leaves) {
    *remote = point < num_leaves ? PETSC_TRUE : PETSC_FALSE;
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  PetscCall(PetscFindInt(point, num_leaves, leaves, &position));
  *remote = position >= 0 ? PETSC_TRUE : PETSC_FALSE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_cell_ds(DM dm, PetscInt cell, PetscDS *ds)
{
  DMPolytopeType shape;

  PetscFunctionBegin;
  PetscCall(DMPlexGetCellType(dm, cell, &shape));
  PetscCall(ftcms_shape_ds(dm, shape, ds));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Whether a quadrilateral, a cell or a face, has diagonals that share their middle. */
static PetscErrorCode is_parallelogram(DM dm, PetscInt point, PetscBool *parallelogram)
{
  PetscBool          is_dg;
  const PetscScalar *array;
  PetscScalar       *x = NULL;
  PetscInt           dim, size, d;
  PetscReal          gap = 0.0, extent = 0.0;

  PetscFunctionBegin;
  PetscCall(DMGetCoordinateDim(dm, &dim));
  PetscCall(DMPlexGetCellCoordinates(dm, point, &is_dg, &size, &array, &x));
  PetscCheck(size == 4 * dim, PETSC_COMM_SELF, PETSC_ERR_SUP, "Quadrilateral %" PetscInt_FMT " has %" PetscInt_FMT " coordinates", point, size);
  for (d = 0; d < dim; ++d) {
    gap    = PetscMax(gap, PetscAbsScalar(x[d] - x[dim + d] + x[2 * dim + d] - x[3 * dim + d]));
    extent = PetscMax(extent, PetscMax(PetscAbsScalar(x[2 * dim + d] - x[d]), PetscAbsScalar(x[3 * dim + d] - x[dim + d])));
  }
  PetscCall(DMPlexRestoreCellCoordinates(dm, point, &is_dg, &size, &array, &x));
  /* Mesh files carry coordinates rounded near 1e-14. */
  *parallelogram = gap <= 1.0e-9 * extent ? PETSC_TRUE : PETSC_FALSE;
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode ftcms_coordinate_degree(DM dm, PetscInt *degree)
{
  DM          cdm;
  PetscObject discretization;
  PetscClassId id;
  PetscInt    num_fields;

  PetscFunctionBegin;
  *degree = 1;
  PetscCall(DMGetCoordinateDM(dm, &cdm));
  PetscCall(DMGetNumFields(cdm, &num_fields));
  if (!num_fields) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(DMGetField(cdm, 0, NULL, &discretization));
  PetscCall(PetscObjectGetClassId(discretization, &id));
  if (id == PETSCFE_CLASSID) {
    PetscSpace space;

    PetscCall(PetscFEGetBasisSpace((PetscFE)discretization, &space));
    PetscCall(PetscSpaceGetDegree(space, degree, NULL));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * A simplex is affine; a product of simplices and segments is when every quadrilateral of its closure, itself in the
 * plane, is a parallelogram: the map's terms of more than one reference coordinate then vanish. A curved cell is not.
 */
PetscErrorCode ftcms_cell_is_affine(DM dm, PetscInt cell, PetscBool *affine)
{
  DMPolytopeType shape;
  PetscInt      *closure = NULL, size, n, degree;

  PetscFunctionBegin;
  PetscCall(ftcms_coordinate_degree(dm, &degree));
  *affine = degree == 1 ? PETSC_TRUE : PETSC_FALSE;
  if (degree > 1) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(DMPlexGetCellType(dm, cell, &shape));
  if (DMPolytopeTypeGetNumVertices(shape) == DMPolytopeTypeGetDim(shape) + 1) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(DMPlexGetTransitiveClosure(dm, cell, PETSC_TRUE, &size, &closure));
  for (n = 0; n < size && *affine; ++n) {
    PetscCall(DMPlexGetCellType(dm, closure[2 * n], &shape));
    if (shape == DM_POLYTOPE_QUADRILATERAL) PetscCall(is_parallelogram(dm, closure[2 * n], affine));
  }
  PetscCall(DMPlexRestoreTransitiveClosure(dm, cell, PETSC_TRUE, &size, &closure));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The cell shapes the mesh holds, on any rank, in the order of their polytope
 * numbers. On entry count is the capacity of shapes.
 */
PetscErrorCode ftcms_space_shapes(DM dm, PetscInt *count, PetscInt shapes[])
{
  PetscInt  c_start, c_end, c, k, n = 0;
  PetscInt  found[DM_NUM_POLYTOPES];

  PetscFunctionBegin;
  for (k = 0; k < DM_NUM_POLYTOPES; ++k) found[k] = 0;
  PetscCall(DMPlexGetHeightStratum(dm, 0, &c_start, &c_end));
  for (c = c_start; c < c_end; ++c) {
    DMPolytopeType shape;

    PetscCall(DMPlexGetCellType(dm, c, &shape));
    found[shape] = 1;
  }
  PetscCallMPI(MPIU_Allreduce(MPI_IN_PLACE, found, DM_NUM_POLYTOPES, MPIU_INT, MPI_MAX, PetscObjectComm((PetscObject)dm)));
  /* PETSc 3.25 maps an affine prism with a wrong Jacobian (DMPlexComputeCellGeometryAffineFEM), cannot map a point back
     into one (DMPlexCoordinatesToReference) and fails to set up its H(div) dual space. */
  PetscCheck(!found[DM_POLYTOPE_TRI_PRISM], PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP,
             "Not implemented: prisms, on which PETSc has a wrong affine map, no inverse map and no H(div) element");
  PetscCheck(!found[DM_POLYTOPE_PYRAMID], PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP,
             "Not implemented: pyramids, on which PETSc has no space, dual space or element");
  for (k = 0; k < DM_NUM_POLYTOPES; ++k) {
    if (!found[k]) continue;
    PetscCheck(n < *count, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ, "The mesh has more than %" PetscInt_FMT " cell shapes", *count);
    shapes[n++] = k;
  }
  *count = n;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Whether cells of one shape are products of segments: one if so, zero otherwise. */
PetscInt ftcms_space_is_tensor(PetscInt shape)
{
  return shape == DM_POLYTOPE_QUADRILATERAL || shape == DM_POLYTOPE_HEXAHEDRON ? 1 : 0;
}

/* Whether one map with one Jacobian carries the reference cell to every cell of the mesh, on every rank. Collective. */
PetscErrorCode ftcms_space_is_affine(DM dm, PetscInt *affine)
{
  PetscInt c_start, c_end, c;

  PetscFunctionBegin;
  *affine = 1;
  PetscCall(DMPlexGetHeightStratum(dm, 0, &c_start, &c_end));
  for (c = c_start; c < c_end && *affine; ++c) {
    PetscBool cell_affine;

    PetscCall(ftcms_cell_is_affine(dm, c, &cell_affine));
    if (!cell_affine) *affine = 0;
  }
  PetscCallMPI(MPIU_Allreduce(MPI_IN_PLACE, affine, 1, MPIU_INT, MPI_MIN, PetscObjectComm((PetscObject)dm)));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The scalar space of one component of a tensor cell: degree degrees[d] in direction d. */
static PetscErrorCode create_tensor_component(PetscInt dim, const PetscInt degrees[], PetscSpace *space)
{
  PetscInt d;

  PetscFunctionBegin;
  PetscCall(PetscSpaceCreate(PETSC_COMM_SELF, space));
  PetscCall(PetscSpaceSetType(*space, PETSCSPACETENSOR));
  PetscCall(PetscSpaceSetNumComponents(*space, 1));
  PetscCall(PetscSpaceSetNumVariables(*space, dim));
  PetscCall(PetscSpaceTensorSetNumSubspaces(*space, dim));
  for (d = 0; d < dim; ++d) {
    PetscSpace line;

    PetscCall(PetscSpaceCreate(PETSC_COMM_SELF, &line));
    PetscCall(PetscSpaceSetType(line, PETSCSPACEPOLYNOMIAL));
    PetscCall(PetscSpaceSetNumVariables(line, 1));
    PetscCall(PetscSpaceSetNumComponents(line, 1));
    PetscCall(PetscSpaceSetDegree(line, degrees[d], PETSC_DETERMINE));
    PetscCall(PetscSpaceSetUp(line));
    PetscCall(PetscSpaceTensorSetSubspace(*space, d, line));
    PetscCall(PetscSpaceDestroy(&line));
  }
  PetscCall(PetscSpaceSetDegree(*space, degrees[0], PETSC_DETERMINE));
  PetscCall(PetscSpaceSetUp(*space));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * BDM_1 of a quadrilateral: [P_1]^2 and the curls of x^2 y and x y^2, eight functions
 * whose divergence is constant and whose normal component is linear on every edge
 * (Brezzi, Douglas and Marini 1985). The normal components at the ends of the
 * edges fix them: the dual space of PETSc's [Q_1]^2, Wheeler and Yotov's multipoint flux.
 */
#define FTCMS_SPACE_BDM_QUADRILATERAL "ftcms_bdm_quadrilateral"

static PetscErrorCode bdm_quadrilateral_dimension(PetscSpace space, PetscInt *dim)
{
  PetscFunctionBegin;
  *dim = 8;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The functions and their derivatives at the points, in PetscSpaceEvaluate's layout [point][function][component][d][e]. */
static PetscErrorCode bdm_quadrilateral_evaluate(PetscSpace space, PetscInt num_points, const PetscReal points[], PetscReal B[], PetscReal D[],
                                                 PetscReal H[])
{
  PetscInt p, i, c;

  PetscFunctionBegin;
  for (p = 0; p < num_points; ++p) {
    const PetscReal x = points[2 * p], y = points[2 * p + 1];
    /* Each component: its value, d/dx, d/dy, d2/dx2, d2/dxdy, d2/dy2. */
    const PetscReal table[8][2][6] = {
      {{1, 0, 0, 0, 0, 0},                 {0, 0, 0, 0, 0, 0}                     },
      {{x, 1, 0, 0, 0, 0},                 {0, 0, 0, 0, 0, 0}                     },
      {{y, 0, 1, 0, 0, 0},                 {0, 0, 0, 0, 0, 0}                     },
      {{0, 0, 0, 0, 0, 0},                 {1, 0, 0, 0, 0, 0}                     },
      {{0, 0, 0, 0, 0, 0},                 {x, 1, 0, 0, 0, 0}                     },
      {{0, 0, 0, 0, 0, 0},                 {y, 0, 1, 0, 0, 0}                     },
      {{x * x, 2 * x, 0, 2, 0, 0},         {-2 * x * y, -2 * y, -2 * x, 0, -2, 0} },
      {{2 * x * y, 2 * y, 2 * x, 0, 2, 0}, {-y * y, 0, -2 * y, 0, 0, -2}          },
    };

    for (i = 0; i < 8; ++i) {
      for (c = 0; c < 2; ++c) {
        const PetscReal *f = table[i][c];
        const PetscInt   k = (p * 8 + i) * 2 + c;

        if (B) B[k] = f[0];
        if (D) {
          D[2 * k]     = f[1];
          D[2 * k + 1] = f[2];
        }
        if (H) {
          H[4 * k]     = f[3];
          H[4 * k + 1] = f[4];
          H[4 * k + 2] = f[4];
          H[4 * k + 3] = f[5];
        }
      }
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* PETSc asks every type to destroy what it holds; this one holds nothing. */
static PetscErrorCode bdm_quadrilateral_destroy(PetscSpace space)
{
  PetscFunctionBegin;
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode set_bdm_quadrilateral(PetscSpace space)
{
  PetscFunctionBegin;
  space->ops->destroy      = bdm_quadrilateral_destroy;
  space->ops->getdimension = bdm_quadrilateral_dimension;
  space->ops->evaluate     = bdm_quadrilateral_evaluate;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The vector space of an H(div) or H(curl) element.
 *
 * trimmed : P_k plus the part of P_(k+1) that keeps the divergence or the curl
 *           in P_k (Raviart-Thomas, first Nedelec); otherwise the full
 *           polynomials of degree k (BDM, second Nedelec), which on a tensor
 *           cell are [Q_k]^d, BDM_1 of a quadrilateral excepted.
 */
static PetscErrorCode create_vector_space(PetscInt dim, PetscBool simplex, PetscInt form, PetscBool trimmed, PetscInt degree,
                                          PetscSpace *space)
{
  PetscSpace component[3];
  PetscInt   degrees[3], c, d;

  PetscFunctionBegin;
  if (!simplex && !trimmed && form == 1 - dim && dim == 2 && degree == 1) {
    /* Registering again replaces the entry. */
    PetscCall(PetscSpaceRegister(FTCMS_SPACE_BDM_QUADRILATERAL, set_bdm_quadrilateral));
    PetscCall(PetscSpaceCreate(PETSC_COMM_SELF, space));
    PetscCall(PetscSpaceSetType(*space, FTCMS_SPACE_BDM_QUADRILATERAL));
    PetscCall(PetscSpaceSetNumVariables(*space, dim));
    PetscCall(PetscSpaceSetNumComponents(*space, dim));
    PetscCall(PetscSpaceSetDegree(*space, 1, 2));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  if (simplex || !trimmed) {
    PetscCall(PetscSpaceCreate(PETSC_COMM_SELF, space));
    PetscCall(PetscSpaceSetType(*space, trimmed ? PETSCSPACEPTRIMMED : PETSCSPACEPOLYNOMIAL));
    if (!trimmed) PetscCall(PetscSpacePolynomialSetTensor(*space, simplex ? PETSC_FALSE : PETSC_TRUE));
    PetscCall(PetscSpaceSetNumVariables(*space, dim));
    PetscCall(PetscSpaceSetNumComponents(*space, dim));
    if (trimmed) PetscCall(PetscSpacePTrimmedSetFormDegree(*space, form));
    PetscCall(PetscSpaceSetDegree(*space, degree, PETSC_DETERMINE));
    PetscCall(PetscSpaceSetUp(*space));
    PetscFunctionReturn(PETSC_SUCCESS);
  }
  /* On a tensor cell component c is one degree higher along c in H(div), across c in H(curl). */
  for (c = 0; c < dim; ++c) {
    for (d = 0; d < dim; ++d) degrees[d] = degree + (((d == c) == (form < 0)) ? 1 : 0);
    PetscCall(create_tensor_component(dim, degrees, &component[c]));
  }
  PetscCall(PetscSpaceCreateSum(dim, component, PETSC_TRUE, space));
  for (c = 0; c < dim; ++c) PetscCall(PetscSpaceDestroy(&component[c]));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* A Lagrange dual space of one form degree; a scalar has form degree zero. Its nodes are PETSc's unless equispaced. */
static PetscErrorCode create_dual_space(DMPolytopeType shape, PetscInt components, PetscInt form, PetscInt order, PetscBool trimmed,
                                        PetscBool continuous, PetscBool tensor, PetscBool equispaced, PetscDualSpace *dual)
{
  DM cell;

  PetscFunctionBegin;
  PetscCall(PetscDualSpaceCreate(PETSC_COMM_SELF, dual));
  PetscCall(PetscDualSpaceSetType(*dual, PETSCDUALSPACELAGRANGE));
  PetscCall(DMPlexCreateReferenceCell(PETSC_COMM_SELF, shape, &cell));
  PetscCall(PetscDualSpaceSetDM(*dual, cell));
  PetscCall(DMDestroy(&cell));
  PetscCall(PetscDualSpaceSetNumComponents(*dual, components));
  PetscCall(PetscDualSpaceSetFormDegree(*dual, form));
  PetscCall(PetscDualSpaceSetOrder(*dual, order));
  PetscCall(PetscDualSpaceLagrangeSetTrimmed(*dual, trimmed));
  PetscCall(PetscDualSpaceLagrangeSetContinuity(*dual, continuous));
  PetscCall(PetscDualSpaceLagrangeSetTensor(*dual, tensor));
  if (equispaced) PetscCall(PetscDualSpaceLagrangeSetNodeType(*dual, PETSCDTNODES_EQUISPACED, PETSC_TRUE, 0.0));
  PetscCall(PetscDualSpaceSetUp(*dual));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * A scalar with point values, Q_k on a tensor cell; discontinuous where cells do not share those on their faces.
 * PETSc places the nodes at Gauss-Lobatto points; equispaced ones take the same polynomials and quadrature.
 */
static PetscErrorCode create_value_element(MPI_Comm comm, DMPolytopeType shape, PetscInt components, PetscInt degree, PetscBool continuous,
                                           PetscBool equispaced, PetscInt order, PetscFE *fe)
{
  PetscFE         broken;
  PetscSpace      space;
  PetscDualSpace  dual;
  PetscQuadrature quadrature, face_quadrature;

  PetscFunctionBegin;
  PetscCall(PetscFECreateLagrangeByCell(comm, DMPolytopeTypeGetDim(shape), components, shape, degree, order, fe));
  if (equispaced) {
    PetscCall(PetscFEGetBasisSpace(*fe, &space));
    PetscCall(PetscFEGetQuadrature(*fe, &quadrature));
    PetscCall(PetscFEGetFaceQuadrature(*fe, &face_quadrature));
    PetscCall(PetscObjectReference((PetscObject)space));
    PetscCall(PetscObjectReference((PetscObject)quadrature));
    PetscCall(PetscObjectReference((PetscObject)face_quadrature));
    PetscCall(create_dual_space(shape, components, 0, degree, PETSC_FALSE, PETSC_TRUE, ftcms_space_is_tensor(shape) ? PETSC_TRUE : PETSC_FALSE,
                                PETSC_TRUE, &dual));
    PetscCall(PetscFEDestroy(fe));
    PetscCall(PetscFECreateFromSpaces(space, dual, quadrature, face_quadrature, fe));
  }
  /* PETSc's element of degree zero is discontinuous already. */
  if (!continuous && degree > 0) {
    PetscCall(PetscFECreateBrokenElement(*fe, &broken));
    PetscCall(PetscFEDestroy(fe));
    *fe = broken;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The polynomials of total degree k, on any shape of cell. */
static PetscErrorCode create_polynomials(PetscInt dim, PetscInt components, PetscInt degree, PetscSpace *space)
{
  PetscFunctionBegin;
  PetscCall(PetscSpaceCreate(PETSC_COMM_SELF, space));
  PetscCall(PetscSpaceSetType(*space, PETSCSPACEPOLYNOMIAL));
  PetscCall(PetscSpacePolynomialSetTensor(*space, PETSC_FALSE));
  PetscCall(PetscSpaceSetNumVariables(*space, dim));
  PetscCall(PetscSpaceSetNumComponents(*space, components));
  PetscCall(PetscSpaceSetDegree(*space, degree, PETSC_DETERMINE));
  PetscCall(PetscSpaceSetUp(*space));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The values at the middle of the faces, which fix a linear function of a simplex.
 *
 * PETSc's dual space of functionals given one by one keeps all of them inside the
 * cell; element_dofs tells the section that each belongs to its face.
 */
static PetscErrorCode create_facet_functionals(DMPolytopeType shape, PetscDualSpace *dual)
{
  const PetscInt dim = DMPolytopeTypeGetDim(shape);
  DM             cell;
  PetscInt       f_start, f_end, f;

  PetscFunctionBegin;
  PetscCall(DMPlexCreateReferenceCell(PETSC_COMM_SELF, shape, &cell));
  PetscCall(DMPlexGetHeightStratum(cell, 1, &f_start, &f_end));
  PetscCall(PetscDualSpaceCreate(PETSC_COMM_SELF, dual));
  PetscCall(PetscDualSpaceSetType(*dual, PETSCDUALSPACESIMPLE));
  PetscCall(PetscDualSpaceSetDM(*dual, cell));
  PetscCall(PetscDualSpaceSetNumComponents(*dual, 1));
  PetscCall(PetscDualSpaceSetOrder(*dual, 1));
  PetscCall(PetscDualSpaceSimpleSetDimension(*dual, f_end - f_start));
  for (f = f_start; f < f_end; ++f) {
    PetscQuadrature middle;
    PetscReal      *point, *weight, measure;

    PetscCall(PetscMalloc1(dim, &point));
    PetscCall(PetscMalloc1(1, &weight));
    PetscCall(DMPlexComputeCellGeometryFVM(cell, f, &measure, point, NULL));
    weight[0] = 1.0;
    PetscCall(PetscQuadratureCreate(PETSC_COMM_SELF, &middle));
    PetscCall(PetscQuadratureSetData(middle, dim, 1, 1, point, weight));
    PetscCall(PetscDualSpaceSimpleSetFunctional(*dual, f - f_start, middle));
    PetscCall(PetscQuadratureDestroy(&middle));
  }
  PetscCall(PetscDualSpaceSetUp(*dual));
  PetscCall(DMDestroy(&cell));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * One element on cells of one shape.
 *
 *   kind       : FTCMS_ELEMENT_*
 *   degree     : of the polynomials; k for RT_k and the first Nedelec family
 *   components : of a scalar element, one per copy; a vector element has dim
 *   trimmed    : see create_vector_space
 *   continuous : whether cells share the degrees of freedom on their faces
 *   tensor     : whether a scalar of a tensor cell is Q_k; otherwise P_k, which
 *                only a discontinuous element can be
 *   order      : of the quadrature
 *   name       : of the field
 */
PetscErrorCode ftcms_space_create_element(DM dm, PetscInt shape, PetscInt kind, PetscInt degree, PetscInt components, PetscInt is_trimmed,
                                          PetscInt is_continuous, PetscInt is_tensor, PetscInt is_equispaced, PetscInt order, const char name[],
                                          PetscFE *fe)
{
  const DMPolytopeType ct         = (DMPolytopeType)shape;
  const PetscInt       dim        = DMPolytopeTypeGetDim(ct);
  const PetscBool      simplex    = ftcms_space_is_tensor(shape) ? PETSC_FALSE : PETSC_TRUE;
  const PetscBool      continuous = is_continuous ? PETSC_TRUE : PETSC_FALSE, trimmed = is_trimmed ? PETSC_TRUE : PETSC_FALSE;
  MPI_Comm             comm       = PetscObjectComm((PetscObject)dm);
  PetscSpace           space      = NULL;
  PetscDualSpace       dual       = NULL;
  PetscQuadrature      quadrature, face_quadrature;

  PetscFunctionBegin;
  /* What is refused is refused before PETSc's floating point traps are touched. */
  switch (kind) {
  case FTCMS_ELEMENT_VALUE:
    PetscCheck(is_tensor || simplex || !continuous, comm, PETSC_ERR_SUP, "A P_k space on a tensor cell is discontinuous");
    PetscCheck(!is_equispaced || (continuous && degree > 0), comm, PETSC_ERR_SUP, "Equispaced nodes belong to a continuous Lagrange element");
    break;
  case FTCMS_ELEMENT_FLUX:
  case FTCMS_ELEMENT_CIRCULATION:
    PetscCheck(components == dim, comm, PETSC_ERR_ARG_WRONG, "A vector element has %" PetscInt_FMT " components, not %" PetscInt_FMT, dim, components);
    PetscCheck(trimmed || degree > 0, comm, PETSC_ERR_SUP, "A full vector element needs a degree of at least one");
    break;
  case FTCMS_ELEMENT_FACET:
    /* P_1 on a quadrilateral has three values to four faces. */
    PetscCheck(simplex, comm, PETSC_ERR_SUP, "A Crouzeix-Raviart element lives on a simplex, not on a %s", DMPolytopeTypes[ct]);
    PetscCheck(degree == 1 && components == 1, comm, PETSC_ERR_SUP, "A Crouzeix-Raviart element is a scalar of degree one");
    break;
  default:
    SETERRQ(comm, PETSC_ERR_ARG_OUTOFRANGE, "There is no element of kind %" PetscInt_FMT, kind);
  }

  /* Building a trimmed dual space touches an inert floating point exception inside PETSc. */
  PetscCall(PetscFPTrapPush(PETSC_FP_TRAP_OFF));
  if (kind == FTCMS_ELEMENT_FLUX && dim == 1) {
    /* On a segment H(div) is H^1: RT_k is P_(k+1) of the one component, its functional at a vertex the value there. */
    PetscCall(create_value_element(comm, ct, 1, trimmed ? degree + 1 : degree, continuous, PETSC_FALSE, order, fe));
  } else if (kind == FTCMS_ELEMENT_VALUE && (is_tensor || simplex)) {
    PetscCall(create_value_element(comm, ct, components, degree, continuous, is_equispaced ? PETSC_TRUE : PETSC_FALSE, order, fe));
  } else {
    if (kind == FTCMS_ELEMENT_VALUE) {
      PetscCall(create_polynomials(dim, components, degree, &space));
      PetscCall(create_dual_space(ct, components, 0, degree, PETSC_FALSE, PETSC_FALSE, PETSC_FALSE, PETSC_FALSE, &dual));
    } else if (kind == FTCMS_ELEMENT_FACET) {
      PetscCall(create_polynomials(dim, 1, 1, &space));
      PetscCall(create_facet_functionals(ct, &dual));
    } else {
      /* A flux is the star of a (dim - 1)-form, a circulation a one-form. */
      const PetscInt form = kind == FTCMS_ELEMENT_FLUX ? 1 - dim : 1;

      PetscCall(create_vector_space(dim, simplex, form, trimmed, degree, &space));
      PetscCall(create_dual_space(ct, dim, form, trimmed ? degree + 1 : degree, trimmed, continuous, simplex ? PETSC_FALSE : PETSC_TRUE, PETSC_FALSE,
                                  &dual));
    }
    PetscCall(PetscDTCreateDefaultQuadrature(ct, order, &quadrature, &face_quadrature));
    PetscCall(PetscFECreateFromSpaces(space, dual, quadrature, face_quadrature, fe));
  }
  PetscCall(PetscFPTrapPop());
  PetscCall(PetscObjectSetName((PetscObject)*fe, name));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Give the DM its fields.
 *
 *   elements : num_shapes * num_fields                        [shape][field]
 *
 * The elements of one shape share the quadrature of its first. Their references
 * pass to the DM.
 */
PetscErrorCode ftcms_space_attach(DM dm, PetscInt num_shapes, const PetscInt shapes[], PetscInt num_fields, PetscFE elements[])
{
  MPI_Comm comm = PetscObjectComm((PetscObject)dm);
  PetscInt cdim, c_start, c_end, s, f, c;

  PetscFunctionBegin;
  PetscCall(DMGetCoordinateDim(dm, &cdim));
  PetscCall(DMPlexGetHeightStratum(dm, 0, &c_start, &c_end));
  for (s = 0; s < num_shapes; ++s)
    for (f = 1; f < num_fields; ++f) PetscCall(PetscFECopyQuadrature(elements[s * num_fields], elements[s * num_fields + f]));
  for (f = 0; f < num_fields; ++f) PetscCall(DMSetField(dm, f, NULL, (PetscObject)elements[f]));
  PetscCall(DMCreateDS(dm));
  for (s = 1; s < num_shapes; ++s) {
    PetscDS ds;
    DMLabel region;
    IS      fields;

    PetscCall(DMLabelCreate(PETSC_COMM_SELF, DMPolytopeTypes[shapes[s]], &region));
    for (c = c_start; c < c_end; ++c) {
      DMPolytopeType shape;

      PetscCall(DMPlexGetCellType(dm, c, &shape));
      if ((PetscInt)shape == shapes[s]) PetscCall(DMLabelSetValue(region, c, 1));
    }
    PetscCall(PetscDSCreate(comm, &ds));
    PetscCall(PetscDSSetCoordinateDimension(ds, cdim));
    for (f = 0; f < num_fields; ++f) PetscCall(PetscDSSetDiscretization(ds, f, (PetscObject)elements[s * num_fields + f]));
    PetscCall(PetscDSSetUp(ds));
    PetscCall(ISCreateStride(PETSC_COMM_SELF, num_fields, 0, 1, &fields));
    PetscCall(DMSetRegionDS(dm, region, fields, ds, NULL));
    PetscCall(ISDestroy(&fields));
    PetscCall(PetscDSDestroy(&ds));
    PetscCall(DMLabelDestroy(&region));
  }
  for (f = 0; f < num_shapes * num_fields; ++f) PetscCall(PetscFEDestroy(&elements[f]));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Constrain a field on the faces or the cells of one label value, as condition `number` >= 1.
 *
 * Every point of the faces' closures is marked, and of a cell the cell alone; a
 * point two conditions share belongs to the one with the larger number. Call it
 * before the section is built, on every rank, whether or not it holds such a point.
 */
PetscErrorCode ftcms_space_constrain(DM dm, PetscInt field, const char label_name[], PetscInt value, PetscInt number)
{
  DMLabel         label, marks;
  IS              points;
  const PetscInt *indices;
  PetscInt        c_start, c_end, f_start, f_end, n = 0, i, k;

  PetscFunctionBegin;
  PetscCall(get_constraint_label(dm, field, PETSC_TRUE, &marks));
  PetscCall(DMGetLabel(dm, label_name, &label));
  PetscCheck(label, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_WRONG, "The DM has no label %s", label_name);
  PetscCall(DMPlexGetHeightStratum(dm, 0, &c_start, &c_end));
  PetscCall(DMPlexGetHeightStratum(dm, 1, &f_start, &f_end));
  PetscCall(DMLabelGetStratumIS(label, value, &points));
  if (!points) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(ISGetLocalSize(points, &n));
  PetscCall(ISGetIndices(points, &indices));
  for (i = 0; i < n; ++i) {
    PetscInt *closure = NULL, size;

    const PetscBool is_cell = indices[i] >= c_start && indices[i] < c_end ? PETSC_TRUE : PETSC_FALSE;

    if (!is_cell && (indices[i] < f_start || indices[i] >= f_end)) continue;
    PetscCall(DMPlexGetTransitiveClosure(dm, indices[i], PETSC_TRUE, &size, &closure));
    /* The first point of a closure is the point itself. */
    for (k = 0; k < (is_cell ? 1 : size); ++k) {
      PetscInt held;

      PetscCall(DMLabelGetValue(marks, closure[2 * k], &held));
      if (held >= number) continue;
      if (held >= 0) PetscCall(DMLabelClearValue(marks, closure[2 * k], held));
      PetscCall(DMLabelSetValue(marks, closure[2 * k], number));
    }
    PetscCall(DMPlexRestoreTransitiveClosure(dm, indices[i], PETSC_TRUE, &size, &closure));
  }
  PetscCall(ISRestoreIndices(points, &indices));
  PetscCall(ISDestroy(&points));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The condition a point of a field is constrained by, zero where by none. */
static PetscErrorCode get_constraint(DMLabel label, PetscInt point, PetscInt *number)
{
  PetscInt value = -1;

  PetscFunctionBegin;
  if (label) PetscCall(DMLabelGetValue(label, point, &value));
  *number = PetscMax(value, 0);
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Make the marks of a label the same on every rank that holds a point. Collective.
 *
 * A vertex of a constrained face is shared with ranks that may hold no such face.
 */
static PetscErrorCode share_marks(DM dm, DMLabel label)
{
  PetscSF   sf;
  PetscInt *marks, p_start, p_end, p, num_roots;

  PetscFunctionBegin;
  PetscCall(DMGetPointSF(dm, &sf));
  PetscCall(PetscSFGetGraph(sf, &num_roots, NULL, NULL, NULL));
  if (num_roots < 0 || !label) PetscFunctionReturn(PETSC_SUCCESS); /* one rank, or no mark on any */
  PetscCall(DMPlexGetChart(dm, &p_start, &p_end));
  PetscCheck(p_start == 0, PETSC_COMM_SELF, PETSC_ERR_SUP, "The points of the mesh do not start at zero");
  PetscCall(PetscMalloc1(p_end, &marks));
  for (p = 0; p < p_end; ++p) PetscCall(get_constraint(label, p, &marks[p]));
  PetscCall(PetscSFReduceBegin(sf, MPIU_INT, marks, marks, MPI_MAX));
  PetscCall(PetscSFReduceEnd(sf, MPIU_INT, marks, marks, MPI_MAX));
  PetscCall(PetscSFBcastBegin(sf, MPIU_INT, marks, marks, MPI_REPLACE));
  PetscCall(PetscSFBcastEnd(sf, MPIU_INT, marks, marks, MPI_REPLACE));
  for (p = 0; p < p_end; ++p) {
    PetscInt held;

    PetscCall(get_constraint(label, p, &held));
    if (marks[p] == held) continue;
    if (held > 0) PetscCall(DMLabelClearValue(label, p, held));
    PetscCall(DMLabelSetValue(label, p, marks[p]));
  }
  PetscCall(PetscFree(marks));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Make the constraints of a field the same on every rank that holds a point. Collective. */
static PetscErrorCode share_constraints(DM dm, PetscInt field)
{
  DMLabel label;

  PetscFunctionBegin;
  PetscCall(get_constraint_label(dm, field, PETSC_FALSE, &label));
  PetscCall(share_marks(dm, label));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Let face field `index` carry unknowns on the faces of one label value.
 *
 * Call it before the section is built, on every rank, whether or not it holds such a face.
 */
PetscErrorCode ftcms_space_place(DM dm, PetscInt index, const char label_name[], PetscInt value)
{
  DMLabel         label, marks;
  IS              points;
  const PetscInt *indices;
  PetscInt        f_start, f_end, n = 0, i;

  PetscFunctionBegin;
  PetscCall(get_face_field_label(dm, index, PETSC_TRUE, &marks));
  PetscCall(DMGetLabel(dm, label_name, &label));
  PetscCheck(label, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_WRONG, "The DM has no label %s", label_name);
  PetscCall(DMPlexGetHeightStratum(dm, 1, &f_start, &f_end));
  PetscCall(DMLabelGetStratumIS(label, value, &points));
  if (!points) PetscFunctionReturn(PETSC_SUCCESS);
  PetscCall(ISGetLocalSize(points, &n));
  PetscCall(ISGetIndices(points, &indices));
  for (i = 0; i < n; ++i)
    if (indices[i] >= f_start && indices[i] < f_end) PetscCall(DMLabelSetValue(marks, indices[i], 1));
  PetscCall(ISRestoreIndices(points, &indices));
  PetscCall(ISDestroy(&points));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The unknowns an element has on a point of each dimension.
 *
 * They are those of its dual space, but for functionals given one by one: PETSc
 * keeps these inside the cell, and each is the value on a face.
 */
static PetscErrorCode element_dofs(PetscFE fe, PetscInt dofs[])
{
  PetscDualSpace  dual;
  const PetscInt *num_dof;
  PetscBool       on_faces;
  PetscInt        dim, d;

  PetscFunctionBegin;
  PetscCall(PetscFEGetSpatialDimension(fe, &dim));
  PetscCall(PetscFEGetNumDof(fe, &num_dof));
  for (d = 0; d <= dim; ++d) dofs[d] = num_dof[d];
  PetscCall(PetscFEGetDualSpace(fe, &dual));
  PetscCall(PetscObjectTypeCompare((PetscObject)dual, PETSCDUALSPACESIMPLE, &on_faces));
  if (on_faces) {
    dofs[dim - 1] = 1;
    dofs[dim]     = 0;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Give a field's section the symmetries its shared points have. */
static PetscErrorCode set_symmetries(DM dm, PetscFE fe, PetscInt field, PetscSection section)
{
  PetscDualSpace  dual;
  PetscSectionSym sym = NULL;
  DMLabel         depth_label;
  const PetscInt *num_dof;
  PetscInt        dim, h;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMPlexGetDepthLabel(dm, &depth_label));
  PetscCall(PetscFEGetDualSpace(fe, &dual));
  PetscCall(PetscDualSpaceGetNumDof(dual, &num_dof));
  for (h = 1; h < dim; ++h) {
    PetscDualSpace       shared;
    const PetscInt    ***perms;
    const PetscScalar ***flips;
    DM                   cell;
    DMPolytopeType       shape;
    PetscInt             arrangements;

    if (!num_dof[dim - h]) continue;
    PetscCall(PetscDualSpaceGetHeightSubspace(dual, h, &shared));
    if (!shared) continue;
    PetscCall(PetscDualSpaceGetSymmetries(shared, &perms, &flips));
    if (!(perms && perms[0]) && !(flips && flips[0])) continue;
    PetscCall(PetscDualSpaceGetDM(shared, &cell));
    PetscCall(DMPlexGetCellType(cell, 0, &shape));
    arrangements = DMPolytopeTypeGetNumArrangements(shape) / 2;
    if (!sym) PetscCall(PetscSectionSymCreateLabel(PetscObjectComm((PetscObject)section), depth_label, &sym));
    PetscCall(PetscSectionSymLabelSetStratum(sym, dim - h, num_dof[dim - h], -arrangements, arrangements, PETSC_USE_POINTER,
                                             perms && perms[0] ? perms[0] - arrangements : NULL, flips && flips[0] ? flips[0] - arrangements : NULL));
  }
  if (sym) {
    PetscCall(PetscSectionSetFieldSym(section, field, sym));
    PetscCall(PetscSectionSymDestroy(&sym));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Give face field `index`, field `field` of the section, the unknowns of degree `degree` on every face it was placed
 * on: one on the point a face of a segment is, degree + 1 on an edge, (degree + 1)(degree + 2) / 2 on a triangle and
 * (degree + 1)^2 on a quadrilateral. Collective.
 */
static PetscErrorCode add_face_field(DM dm, PetscSection section, PetscInt index, PetscInt field, PetscInt degree)
{
  DMLabel  marks;
  char     name[64];
  PetscInt f_start, f_end, p, count;

  PetscFunctionBegin;
  PetscCall(get_face_field_label(dm, index, PETSC_TRUE, &marks));
  PetscCall(share_marks(dm, marks));
  PetscCall(PetscSNPrintf(name, sizeof(name), "face_field_%" PetscInt_FMT, index));
  PetscCall(PetscSectionSetFieldName(section, field, name));
  PetscCall(PetscSectionSetFieldComponents(section, field, 1));
  PetscCall(DMPlexGetHeightStratum(dm, 1, &f_start, &f_end));
  for (p = f_start; p < f_end; ++p) {
    DMPolytopeType shape;
    PetscInt       mark;

    PetscCall(DMLabelGetValue(marks, p, &mark));
    if (mark < 1) continue;
    PetscCall(DMPlexGetCellType(dm, p, &shape));
    count = shape == DM_POLYTOPE_POINT ? 1 : shape == DM_POLYTOPE_SEGMENT ? degree + 1 : shape == DM_POLYTOPE_TRIANGLE ? (degree + 1) * (degree + 2) / 2 : (degree + 1) * (degree + 1);
    PetscCall(PetscSectionSetFieldDof(section, p, field, count));
    PetscCall(PetscSectionAddDof(section, p, count));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Give the DM a section with more fields than its elements, keeping its DSs.
 *
 * DMSetLocalSection gives the DM one field per field of the section, a container
 * for each it lacks, and adding a field clears the DSs; the elements' DSs, which
 * do not hold the face fields, are put back as they were.
 */
static PetscErrorCode set_section_keeping_ds(DM dm, PetscSection section)
{
  DMLabel  labels[FTCMS_MAX_DS];
  IS       fields[FTCMS_MAX_DS];
  PetscDS  ds[FTCMS_MAX_DS], ds_in[FTCMS_MAX_DS];
  PetscInt num_ds, s;

  PetscFunctionBegin;
  PetscCall(DMGetNumDS(dm, &num_ds));
  PetscCheck(num_ds <= FTCMS_MAX_DS, PetscObjectComm((PetscObject)dm), PETSC_ERR_SUP, "The DM has %" PetscInt_FMT " DSs, more than %d", num_ds, FTCMS_MAX_DS);
  for (s = 0; s < num_ds; ++s) {
    PetscCall(DMGetRegionNumDS(dm, s, &labels[s], &fields[s], &ds[s], &ds_in[s]));
    PetscCall(PetscObjectReference((PetscObject)labels[s]));
    PetscCall(PetscObjectReference((PetscObject)fields[s]));
    PetscCall(PetscObjectReference((PetscObject)ds[s]));
    PetscCall(PetscObjectReference((PetscObject)ds_in[s]));
  }
  PetscCall(DMSetLocalSection(dm, section));
  for (s = 0; s < num_ds; ++s) {
    PetscCall(DMSetRegionDS(dm, labels[s], fields[s], ds[s], ds_in[s]));
    PetscCall(DMLabelDestroy(&labels[s]));
    PetscCall(ISDestroy(&fields[s]));
    PetscCall(PetscDSDestroy(&ds[s]));
    PetscCall(PetscDSDestroy(&ds_in[s]));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Build the DM's local section from its elements, its constraints and its face fields.
 *
 * A point of the mesh carries the unknowns its dimension has in the elements, a
 * cell those of its own shape. Fails when two shapes do not agree on a shared
 * point, which the families of one kind and degree do.
 *
 * A face field has no element: its unknowns, those of its degree on every face it was placed on,
 * follow those of the elements, so a cell's closure starts with what the elements
 * hold. A DM with face fields cannot make its own matrix: see ftcms_space_give_matrix.
 *
 *   degrees : num_face_fields, the degree of each face field
 */
PetscErrorCode ftcms_space_build_section(DM dm, PetscInt num_face_fields, const PetscInt degrees[])
{
  MPI_Comm     comm = PetscObjectComm((PetscObject)dm);
  PetscSection section;
  PetscDS      first;
  PetscInt    *indices;
  PetscInt     dim, num_fields, num_ds, p_start, p_end, p, f, s, d, k;

  PetscFunctionBegin;
  PetscCall(DMGetDimension(dm, &dim));
  PetscCall(DMGetDS(dm, &first));
  PetscCall(DMGetNumDS(dm, &num_ds));
  PetscCall(PetscDSGetNumFields(first, &num_fields));
  PetscCall(DMPlexGetChart(dm, &p_start, &p_end));
  PetscCall(PetscSectionCreate(comm, &section));
  PetscCall(PetscSectionSetNumFields(section, num_fields + num_face_fields));
  PetscCall(PetscSectionSetChart(section, p_start, p_end));
  for (f = 0; f < num_fields; ++f) {
    PetscFE         fe;
    DMLabel         constraints;
    const char     *name;
    PetscInt        components, shared_dof[4];

    PetscCall(PetscDSGetDiscretization(first, f, (PetscObject *)&fe));
    PetscCall(PetscFEGetNumComponents(fe, &components));
    PetscCall(element_dofs(fe, shared_dof));
    PetscCall(PetscSectionSetFieldComponents(section, f, components));
    PetscCall(PetscObjectGetName((PetscObject)fe, &name));
    PetscCall(PetscSectionSetFieldName(section, f, name));
    for (s = 1; s < num_ds; ++s) {
      PetscDS         other;
      PetscFE         other_fe;
      PetscInt        other_dof[4];

      PetscCall(DMGetRegionNumDS(dm, s, NULL, NULL, &other, NULL));
      PetscCall(PetscDSGetDiscretization(other, f, (PetscObject *)&other_fe));
      PetscCall(element_dofs(other_fe, other_dof));
      for (d = 0; d < dim; ++d)
        PetscCheck(shared_dof[d] == other_dof[d], comm, PETSC_ERR_ARG_INCOMP, "Field %" PetscInt_FMT " has %" PetscInt_FMT " and %" PetscInt_FMT " unknowns on a shared point of dimension %" PetscInt_FMT, f,
                   shared_dof[d], other_dof[d], d);
    }
    PetscCall(set_symmetries(dm, fe, f, section));
    PetscCall(share_constraints(dm, f));
    PetscCall(get_constraint_label(dm, f, PETSC_FALSE, &constraints));
    for (p = p_start; p < p_end; ++p) {
      PetscInt depth, n, number;

      PetscCall(DMPlexGetPointDepth(dm, p, &depth));
      n = shared_dof[PetscMax(depth, 0)];
      if (depth == dim) {
        PetscDS  ds;
        PetscFE  own;
        PetscInt own_dof[4];

        PetscCall(ftcms_cell_ds(dm, p, &ds));
        PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&own));
        PetscCall(element_dofs(own, own_dof));
        n = own_dof[dim];
      }
      PetscCall(PetscSectionSetFieldDof(section, p, f, n));
      PetscCall(PetscSectionAddDof(section, p, n));
      PetscCall(get_constraint(constraints, p, &number));
      if (n > 0 && number > 0) {
        PetscCall(PetscSectionSetFieldConstraintDof(section, p, f, n));
        PetscCall(PetscSectionAddConstraintDof(section, p, n));
      }
    }
  }
  for (f = 0; f < num_face_fields; ++f) PetscCall(add_face_field(dm, section, f, num_fields + f, degrees[f]));
  PetscCall(PetscSectionSetUp(section));
  for (p = p_start; p < p_end; ++p) {
    PetscInt num_dof, num_constrained, position = 0, count = 0;

    PetscCall(PetscSectionGetConstraintDof(section, p, &num_constrained));
    if (!num_constrained) continue;
    PetscCall(PetscSectionGetDof(section, p, &num_dof));
    PetscCall(PetscMalloc1(num_dof, &indices));
    for (f = 0; f < num_fields; ++f) {
      PetscInt field_dof, field_constrained;

      PetscCall(PetscSectionGetFieldDof(section, p, f, &field_dof));
      PetscCall(PetscSectionGetFieldConstraintDof(section, p, f, &field_constrained));
      if (field_constrained > 0) {
        PetscInt *own;

        PetscCall(PetscMalloc1(field_dof, &own));
        for (k = 0; k < field_dof; ++k) {
          own[k]           = k;
          indices[count++] = position + k;
        }
        PetscCall(PetscSectionSetFieldConstraintIndices(section, p, f, own));
        PetscCall(PetscFree(own));
      }
      position += field_dof;
    }
    PetscCall(PetscSectionSetConstraintIndices(section, p, indices));
    PetscCall(PetscFree(indices));
  }
  if (num_face_fields > 0) PetscCall(set_section_keeping_ds(dm, section));
  else PetscCall(DMSetLocalSection(dm, section));
  PetscCall(PetscSectionDestroy(&section));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Give a solver the matrix of a DM with face fields. Collective.
 *
 * DMCreateMatrix reads data PETSc keeps per field for the fields its DSs were made
 * with, which are those of the elements alone, so it cannot serve a section with
 * more fields. This is the matrix DMPlex makes when it skips the preallocation:
 * its nonzeros come from the first assembly.
 */
PetscErrorCode ftcms_space_give_matrix(DM dm, SNES snes)
{
  PetscSection           global_section;
  ISLocalToGlobalMapping map;
  MatType                type;
  Mat                    matrix;
  PetscInt               size;

  PetscFunctionBegin;
  PetscCall(DMGetGlobalSection(dm, &global_section));
  PetscCall(PetscSectionGetConstrainedStorageSize(global_section, &size));
  PetscCall(MatCreate(PetscObjectComm((PetscObject)dm), &matrix));
  PetscCall(MatSetSizes(matrix, size, size, PETSC_DETERMINE, PETSC_DETERMINE));
  PetscCall(DMGetMatType(dm, &type));
  PetscCall(MatSetType(matrix, type));
  PetscCall(MatSetFromOptions(matrix));
  PetscCall(DMGetLocalToGlobalMapping(dm, &map));
  PetscCall(MatSetLocalToGlobalMapping(matrix, map, map));
  PetscCall(MatSetUp(matrix));
  PetscCall(MatSetDM(matrix, dm));
  /* No function: the DM's own assembly stays the solver's. */
  PetscCall(SNESSetJacobian(snes, matrix, matrix, NULL, NULL));
  PetscCall(MatDestroy(&matrix));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * What each unknown of one face of a vector element is for a unit outward normal component.
 *
 * The functional of the k-th unknown is a sum over points of a covector on the
 * pulled-back vector, so it is evaluated on the normal itself and holds for any
 * degree and shape. weights[i] belongs to the i-th unknown of the face in the
 * vector's own order.
 */
static PetscErrorCode normal_weights(DM dm, PetscInt field, PetscInt face, PetscInt num_dof, PetscReal weights[])
{
  PetscDS         ds;
  PetscFE         fe;
  PetscDualSpace  dual;
  PetscSection    section;
  DM              reference_cell;
  const PetscInt *support;
  PetscInt       *closure = NULL;
  PetscScalar    *values  = NULL;
  Vec             counter;
  PetscInt        cell, cdim, size, first = 0, offset, c, f, k, d, e, num_values, num_fields;
  PetscReal       origin[3], face_map[9], centroid[3];

  PetscFunctionBegin;
  PetscCall(DMGetCoordinateDim(dm, &cdim));
  PetscCall(DMPlexGetSupport(dm, face, &support));
  cell = support[0];
  PetscCall(ftcms_cell_ds(dm, cell, &ds));
  PetscCall(PetscDSGetNumFields(ds, &num_fields));
  PetscCall(PetscDSGetDiscretization(ds, field, (PetscObject *)&fe));
  PetscCall(PetscFEGetDualSpace(fe, &dual));
  PetscCall(PetscDualSpaceGetDM(dual, &reference_cell));
  PetscCall(ftcms_reference_face(dm, face, cell, reference_cell, origin, face_map, centroid));

  /* Which functionals of the element are the face's, and where the vector keeps them. */
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(PetscSectionGetFieldOffset(section, face, field, &offset));
  PetscCall(DMPlexGetTransitiveClosure(dm, cell, PETSC_TRUE, &size, &closure));
  for (c = 0; c < size && closure[2 * c] != face; ++c) {
    PetscInt n;

    PetscCall(PetscSectionGetFieldDof(section, closure[2 * c], field, &n));
    first += n;
  }
  PetscCheck(c < size, PETSC_COMM_SELF, PETSC_ERR_PLIB, "Face %" PetscInt_FMT " is not in the closure of its cell", face);
  PetscCall(DMPlexRestoreTransitiveClosure(dm, cell, PETSC_TRUE, &size, &closure));
  num_values = 0;
  for (f = 0; f < field; ++f) {
    PetscFE  previous;
    PetscInt n;

    PetscCall(PetscDSGetDiscretization(ds, f, (PetscObject *)&previous));
    PetscCall(PetscFEGetDimension(previous, &n));
    num_values += n;
  }
  PetscCall(DMGetLocalVector(dm, &counter));
  PetscCall(VecZeroEntries(counter));
  PetscCall(VecGetArray(counter, &values));
  for (k = 0; k < num_dof; ++k) values[offset + k] = k + 1;
  PetscCall(VecRestoreArray(counter, &values));
  values = NULL;
  PetscCall(DMPlexVecGetClosure(dm, section, counter, cell, &size, &values));
  for (k = 0; k < num_dof; ++k) {
    const PetscReal  mark = PetscRealPart(values[num_values + first + k]);
    const PetscInt   slot = (PetscInt)(PetscAbsReal(mark) + 0.5) - 1;
    PetscQuadrature  functional;
    const PetscReal *covectors, *points;
    PetscReal       *x, *J, *invJ, *detJ, total = 0.0;
    PetscInt         num_points, num_components, q;

    PetscCheck(slot >= 0 && slot < num_dof, PETSC_COMM_SELF, PETSC_ERR_PLIB, "The closure of cell %" PetscInt_FMT " misses an unknown of face %" PetscInt_FMT, cell, face);
    PetscCall(PetscDualSpaceGetFunctional(dual, first + k, &functional));
    PetscCall(PetscQuadratureGetData(functional, NULL, &num_components, &num_points, &points, &covectors));
    PetscCall(PetscMalloc4(num_points * cdim, &x, num_points * cdim * cdim, &J, num_points * cdim * cdim, &invJ, num_points, &detJ));
    PetscCall(DMPlexComputeCellGeometryFEM(dm, cell, functional, x, J, invJ, detJ));
    /* The unit outward normal where the functional looks, which turns along a curved face. */
    for (q = 0; q < num_points; ++q) {
      PetscReal length, normal[3];

      ftcms_outward_frame(cdim, &J[q * cdim * cdim], face_map, &points[q * cdim], centroid, &length, normal);
      for (d = 0; d < num_components; ++d)
        for (e = 0; e < cdim; ++e) total += covectors[q * num_components + d] * detJ[q] * invJ[(q * cdim + d) * cdim + e] * normal[e];
    }
    PetscCall(PetscFree4(x, J, invJ, detJ));
    weights[slot] = mark < 0.0 ? -total : total;
  }
  PetscCall(DMPlexVecRestoreClosure(dm, section, counter, cell, &size, &values));
  PetscCall(DMRestoreLocalVector(dm, &counter));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The constrained unknowns of a field on this rank.
 *
 *   dofs    : position in a local vector, from one
 *   numbers : the condition each belongs to
 *   weights : what the unknown is for a unit value of the condition: one for a
 *             point value, the face functional of the unit outward normal for a flux
 *
 * On entry count is the capacity of the arrays, zero to count only; on return it
 * is the number of constrained unknowns. Not collective: the section has shared the marks.
 */
PetscErrorCode ftcms_space_constrained(DM dm, PetscInt field, PetscInt *count, PetscInt dofs[], PetscInt numbers[], PetscReal weights[])
{
  PetscSection section;
  PetscDS      ds;
  PetscFE      fe;
  DMLabel      constraints;
  PetscInt     p_start, p_end, f_start, f_end, p, k, components, n = 0, capacity = *count;

  PetscFunctionBegin;
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(DMGetDS(dm, &ds));
  PetscCall(PetscDSGetDiscretization(ds, field, (PetscObject *)&fe));
  PetscCall(PetscFEGetNumComponents(fe, &components));
  PetscCall(DMPlexGetChart(dm, &p_start, &p_end));
  PetscCall(DMPlexGetHeightStratum(dm, 1, &f_start, &f_end));
  PetscCall(get_constraint_label(dm, field, PETSC_FALSE, &constraints));
  for (p = p_start; p < p_end; ++p) {
    PetscInt num_dof, offset, number;

    PetscCall(get_constraint(constraints, p, &number));
    if (number < 1) continue;
    PetscCall(PetscSectionGetFieldDof(section, p, field, &num_dof));
    if (!num_dof) continue;
    if (capacity > 0) {
      PetscCheck(n + num_dof <= capacity, PETSC_COMM_SELF, PETSC_ERR_ARG_SIZ, "More constrained unknowns than the caller's %" PetscInt_FMT, capacity);
      PetscCall(PetscSectionGetFieldOffset(section, p, field, &offset));
      for (k = 0; k < num_dof; ++k) {
        dofs[n + k]    = offset + k + 1;
        numbers[n + k] = number;
        weights[n + k] = 1.0;
      }
      if (components > 1) {
        PetscCheck(p >= f_start && p < f_end, PETSC_COMM_SELF, PETSC_ERR_SUP, "A vector element is constrained on faces only");
        PetscCall(normal_weights(dm, field, p, num_dof, &weights[n]));
      }
    }
    n += num_dof;
  }
  *count = n;
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * The weights of the quadrature at the nodes of a field on cells of one shape: the integral
 * of each basis function over the reference cell, in closure order. Nodes an orientation
 * swaps have equal weights, so the order of an oriented closure is the same.
 *
 *   count   : how many basis functions the caller expects
 *   weights : count
 */
PetscErrorCode ftcms_space_node_weights(DM dm, PetscInt shape, PetscInt field, PetscInt count, PetscReal weights[])
{
  PetscDS          ds;
  PetscFE          fe;
  PetscQuadrature  quadrature;
  PetscTabulation  table;
  const PetscReal *point_weights;
  PetscInt         num_basis, num_points, b, q;

  PetscFunctionBegin;
  PetscCall(ftcms_shape_ds(dm, (DMPolytopeType)shape, &ds));
  PetscCall(PetscDSGetDiscretization(ds, field, (PetscObject *)&fe));
  PetscCall(PetscFEGetDimension(fe, &num_basis));
  PetscCheck(num_basis == count, PetscObjectComm((PetscObject)dm), PETSC_ERR_ARG_SIZ,
             "Field %" PetscInt_FMT " has %" PetscInt_FMT " basis functions, not %" PetscInt_FMT, field, num_basis, count);
  PetscCall(PetscFEGetQuadrature(fe, &quadrature));
  PetscCall(PetscQuadratureGetData(quadrature, NULL, NULL, &num_points, NULL, &point_weights));
  PetscCall(PetscFEGetCellTabulation(fe, 0, &table));
  for (b = 0; b < num_basis; ++b) {
    weights[b] = 0.0;
    for (q = 0; q < num_points; ++q) weights[b] += point_weights[q] * PetscRealPart(table->T[0][q * num_basis + b]);
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}
