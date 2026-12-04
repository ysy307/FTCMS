/*
 * Static condensation: the linear systems of a DM whose cells meet only through
 * unknowns on faces, solved for those alone.
 *
 * With the unknowns of the cells K and the others F,
 *
 *   [A B] [x_K]   [b_K]
 *   [C D] [x_F] = [b_F],
 *
 * A couples the unknowns of each cell among themselves alone, so its inverse is
 * that of each cell's block. The faces solve S x_F = b_F - C A^-1 b_K with the
 * sparse S = D - C A^-1 B by a KSP of their own, prefixed "condensed_", and
 * x_K = A^-1 (b_K - B x_F).
 *
 * The matrix holds the zeros that the elements of interior faces carry between
 * the cells on their two sides, so the blocks are the cells of the DM, not what
 * the nonzeros of A connect; anything but zero between two cells is an error.
 */
#include "petscfe_space.h"
#include <petscksp.h>
#include <petscsnes.h>

typedef struct {
  IS               cells, faces; /* owned rows of the unknowns of cells, and of the others */
  PetscInt         num_blocks;   /* owned cells */
  PetscInt        *sizes;        /* the unknowns of each, in the order of their rows */
  PetscInt        *indices;      /* room for the rows of the largest */
  PetscScalar     *inverses;     /* the inverse of the block of each, by columns */
  Mat              A, B, C, D, A_inv, A_inv_B, product, schur;
  Vec              work_cells, work_faces;
  KSP              solver;       /* the solver of S */
  PetscObjectState pattern;      /* nonzero state of the operator the blocks were taken from */
} Condensation;

static PetscErrorCode destroy_blocks(Condensation *self)
{
  PetscFunctionBegin;
  PetscCall(MatDestroy(&self->A));
  PetscCall(MatDestroy(&self->B));
  PetscCall(MatDestroy(&self->C));
  PetscCall(MatDestroy(&self->D));
  PetscCall(MatDestroy(&self->A_inv));
  PetscCall(MatDestroy(&self->A_inv_B));
  PetscCall(MatDestroy(&self->product));
  PetscCall(MatDestroy(&self->schur));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Fail unless every row of A holds nothing but zeros outside the block of its cell. */
static PetscErrorCode check_apart(Condensation *self)
{
  const PetscInt    *columns;
  const PetscScalar *values;
  PetscInt           first, b, row, k, n;

  PetscFunctionBegin;
  PetscCall(MatGetOwnershipRange(self->A, &first, NULL));
  for (b = 0; b < self->num_blocks; first += self->sizes[b++]) {
    for (row = first; row < first + self->sizes[b]; ++row) {
      PetscCall(MatGetRow(self->A, row, &n, &columns, &values));
      for (k = 0; k < n; ++k)
        PetscCheck(values[k] == 0.0 || (columns[k] >= first && columns[k] < first + self->sizes[b]), PETSC_COMM_SELF, PETSC_ERR_SUP, "Row %" PetscInt_FMT " of the unknowns of one cell meets those of another: static condensation does not apply", row);
      PetscCall(MatRestoreRow(self->A, row, &n, &columns, &values));
    }
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Put the inverse of each block into A_inv, which has just those nonzeros. */
static PetscErrorCode fill_inverse(Condensation *self)
{
  PetscScalar *block = self->inverses;
  PetscInt    *nonzeros;
  PetscInt     rows, first, b, k, n = 0;

  PetscFunctionBegin;
  if (!self->A_inv) {
    PetscCall(MatGetLocalSize(self->A, &rows, NULL));
    PetscCall(PetscMalloc1(rows, &nonzeros));
    for (b = 0; b < self->num_blocks; ++b)
      for (k = 0; k < self->sizes[b]; ++k) nonzeros[n++] = self->sizes[b];
    PetscCall(MatCreateAIJ(PetscObjectComm((PetscObject)self->A), rows, rows, PETSC_DETERMINE, PETSC_DETERMINE, 0, nonzeros, 0, NULL, &self->A_inv));
    PetscCall(PetscFree(nonzeros));
    PetscCall(MatSetOption(self->A_inv, MAT_ROW_ORIENTED, PETSC_FALSE));
  }
  PetscCall(MatGetOwnershipRange(self->A_inv, &first, NULL));
  for (b = 0; b < self->num_blocks; first += self->sizes[b], block += self->sizes[b] * self->sizes[b], ++b) {
    for (k = 0; k < self->sizes[b]; ++k) self->indices[k] = first + k;
    PetscCall(MatSetValues(self->A_inv, self->sizes[b], self->indices, self->sizes[b], self->indices, block, INSERT_VALUES));
  }
  PetscCall(MatAssemblyBegin(self->A_inv, MAT_FINAL_ASSEMBLY));
  PetscCall(MatAssemblyEnd(self->A_inv, MAT_FINAL_ASSEMBLY));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* Take the blocks of the operator and form S; the same nonzeros keep the matrices, and the factorization's analysis. */
static PetscErrorCode set_up(PC pc)
{
  Condensation    *self;
  Mat              P, local;
  MatReuse         reuse;
  MatFactorError   error;
  PetscObjectState pattern;
  PetscInt         rows, num_cells, num_faces;

  PetscFunctionBegin;
  PetscCall(PCShellGetContext(pc, &self));
  PetscCall(PCGetOperators(pc, NULL, &P));
  PetscCall(MatGetLocalSize(P, &rows, NULL));
  PetscCall(ISGetLocalSize(self->cells, &num_cells));
  PetscCall(ISGetLocalSize(self->faces, &num_faces));
  PetscCheck(rows == num_cells + num_faces, PetscObjectComm((PetscObject)pc), PETSC_ERR_SUP, "Static condensation needs the operator of every unknown of the DM");
  PetscCall(MatGetNonzeroState(P, &pattern));
  reuse = self->A && pattern == self->pattern ? MAT_REUSE_MATRIX : MAT_INITIAL_MATRIX;
  if (reuse == MAT_INITIAL_MATRIX) PetscCall(destroy_blocks(self));
  self->pattern = pattern;
  PetscCall(MatCreateSubMatrix(P, self->cells, self->cells, reuse, &self->A));
  PetscCall(MatCreateSubMatrix(P, self->cells, self->faces, reuse, &self->B));
  PetscCall(MatCreateSubMatrix(P, self->faces, self->cells, reuse, &self->C));
  PetscCall(MatCreateSubMatrix(P, self->faces, self->faces, reuse, &self->D));
  PetscCall(check_apart(self));
  /* PETSc marks a singular block on the matrix of the rank's own rows and columns. */
  PetscCall(MatGetDiagonalBlock(self->A, &local));
  PetscCall(MatFactorClearError(local));
  PetscCall(MatInvertVariableBlockDiagonal(self->A, self->num_blocks, self->sizes, self->inverses));
  PetscCall(MatFactorGetError(local, &error));
  PetscCall(PCSetFailedReason(pc, error ? PC_FACTOR_NUMERIC_ZEROPIVOT : PC_NOERROR));
  PetscCall(fill_inverse(self));
  PetscCall(MatMatMult(self->A_inv, self->B, reuse, PETSC_DETERMINE, &self->A_inv_B));
  PetscCall(MatMatMult(self->C, self->A_inv_B, reuse, PETSC_DETERMINE, &self->product));
  if (reuse == MAT_INITIAL_MATRIX) {
    PetscCall(MatDuplicate(self->D, MAT_COPY_VALUES, &self->schur));
    PetscCall(MatAXPY(self->schur, -1.0, self->product, DIFFERENT_NONZERO_PATTERN));
    PetscCall(KSPSetOperators(self->solver, self->schur, self->schur));
  } else {
    PetscCall(MatCopy(self->D, self->schur, SUBSET_NONZERO_PATTERN));
    PetscCall(MatAXPY(self->schur, -1.0, self->product, SUBSET_NONZERO_PATTERN));
  }
  if (!self->work_cells) {
    PetscCall(MatCreateVecs(self->A, &self->work_cells, NULL));
    PetscCall(MatCreateVecs(self->D, &self->work_faces, NULL));
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode apply(PC pc, Vec b, Vec x)
{
  Condensation      *self;
  Vec                b_cells, b_faces, x_cells, x_faces;
  KSPConvergedReason reason;

  PetscFunctionBegin;
  PetscCall(PCShellGetContext(pc, &self));
  PetscCall(VecGetSubVector(b, self->cells, &b_cells));
  PetscCall(VecGetSubVector(b, self->faces, &b_faces));
  PetscCall(VecGetSubVector(x, self->cells, &x_cells));
  PetscCall(VecGetSubVector(x, self->faces, &x_faces));
  PetscCall(MatMult(self->A_inv, b_cells, self->work_cells));
  PetscCall(MatMult(self->C, self->work_cells, self->work_faces));
  PetscCall(VecAYPX(self->work_faces, -1.0, b_faces));
  PetscCall(KSPSolve(self->solver, self->work_faces, x_faces));
  PetscCall(KSPGetConvergedReason(self->solver, &reason));
  if (reason == KSP_DIVERGED_PC_FAILED) PetscCall(PCSetFailedReason(pc, PC_SUBPC_ERROR));
  PetscCall(MatMult(self->B, x_faces, self->work_cells));
  PetscCall(VecAYPX(self->work_cells, -1.0, b_cells));
  PetscCall(MatMult(self->A_inv, self->work_cells, x_cells));
  PetscCall(VecRestoreSubVector(x, self->faces, &x_faces));
  PetscCall(VecRestoreSubVector(x, self->cells, &x_cells));
  PetscCall(VecRestoreSubVector(b, self->faces, &b_faces));
  PetscCall(VecRestoreSubVector(b, self->cells, &b_cells));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode destroy(PC pc)
{
  Condensation *self;

  PetscFunctionBegin;
  PetscCall(PCShellGetContext(pc, &self));
  PetscCall(destroy_blocks(self));
  PetscCall(ISDestroy(&self->cells));
  PetscCall(ISDestroy(&self->faces));
  PetscCall(PetscFree(self->sizes));
  PetscCall(PetscFree2(self->indices, self->inverses));
  PetscCall(VecDestroy(&self->work_cells));
  PetscCall(VecDestroy(&self->work_faces));
  PetscCall(KSPDestroy(&self->solver));
  PetscCall(PetscFree(self));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Split the owned rows into those of the unknowns of cells and of the others, and
 * count the unknowns of each cell. PETSc numbers the rows point by point, in the
 * order of the points, so those of each cell follow one another.
 */
static PetscErrorCode split_rows(DM dm, Condensation *self)
{
  MPI_Comm     comm = PetscObjectComm((PetscObject)dm);
  PetscSection section;
  PetscInt    *rows[2], count[2] = {0, 0};
  PetscInt     size, p_start, p_end, c_start, c_end, p, k, largest = 0, room = 0;
  PetscBool    sorted;

  PetscFunctionBegin;
  PetscCall(DMGetGlobalSection(dm, &section));
  PetscCall(PetscSectionGetConstrainedStorageSize(section, &size));
  PetscCall(PetscSectionGetChart(section, &p_start, &p_end));
  PetscCall(DMPlexGetHeightStratum(dm, 0, &c_start, &c_end));
  PetscCall(PetscMalloc1(c_end - c_start, &self->sizes));
  PetscCall(PetscMalloc2(size, &rows[0], size, &rows[1]));
  for (p = p_start; p < p_end; ++p) {
    PetscInt dof, constrained, offset, cell = p >= c_start && p < c_end;

    PetscCall(PetscSectionGetDof(section, p, &dof));
    PetscCall(PetscSectionGetConstraintDof(section, p, &constrained));
    PetscCall(PetscSectionGetOffset(section, p, &offset));
    if (dof - constrained <= 0) continue; /* another rank owns the point, or it has no unknowns */
    for (k = 0; k < dof - constrained; ++k) rows[!cell][count[!cell]++] = offset + k;
    if (cell) self->sizes[self->num_blocks++] = dof - constrained;
  }
  for (k = 0; k < self->num_blocks; ++k) {
    largest = PetscMax(largest, self->sizes[k]);
    room += self->sizes[k] * self->sizes[k];
  }
  PetscCall(PetscMalloc2(largest, &self->indices, room, &self->inverses));
  PetscCall(ISCreateGeneral(comm, count[0], rows[0], PETSC_COPY_VALUES, &self->cells));
  PetscCall(ISCreateGeneral(comm, count[1], rows[1], PETSC_COPY_VALUES, &self->faces));
  PetscCall(PetscFree2(rows[0], rows[1]));
  PetscCall(ISSorted(self->cells, &sorted));
  PetscCheck(sorted, PETSC_COMM_SELF, PETSC_ERR_SUP, "The rows of the cells do not follow the order of the cells");
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Make the linear solver of the SNES condense the unknowns of the cells of its DM. Collective.
 *
 * Call after SNESSetFromOptions(): the solver of the faces takes the options of
 * the SNES's prefix followed by "condensed_".
 */
PetscErrorCode ftcms_space_condense(DM dm, SNES snes)
{
  Condensation *self;
  KSP           ksp;
  PC            pc;
  const char   *prefix;

  PetscFunctionBegin;
  PetscCall(PetscNew(&self));
  PetscCall(split_rows(dm, self));
  PetscCall(SNESGetKSP(snes, &ksp));
  PetscCall(KSPGetPC(ksp, &pc));
  PetscCall(KSPCreate(PetscObjectComm((PetscObject)dm), &self->solver));
  PetscCall(PCGetOptionsPrefix(pc, &prefix));
  PetscCall(KSPSetOptionsPrefix(self->solver, prefix));
  PetscCall(KSPAppendOptionsPrefix(self->solver, "condensed_"));
  PetscCall(KSPSetFromOptions(self->solver));
  PetscCall(PCSetType(pc, PCSHELL));
  PetscCall(PCShellSetName(pc, "static condensation"));
  PetscCall(PCShellSetContext(pc, self));
  PetscCall(PCShellSetSetUp(pc, set_up));
  PetscCall(PCShellSetApply(pc, apply));
  PetscCall(PCShellSetDestroy(pc, destroy));
  PetscFunctionReturn(PETSC_SUCCESS);
}
