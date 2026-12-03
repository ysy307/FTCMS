/* What the interop layer shares about the cell shapes of a DMPlex. */
#pragma once
#include <petscdmplex.h>
#include <petscds.h>
#include <petscfe.h>

/* The cell shapes the mesh holds on any rank; on entry count is the capacity of shapes. Collective. */
PETSC_INTERN PetscErrorCode ftcms_space_shapes(DM dm, PetscInt *count, PetscInt shapes[]);

/* The DS whose elements live on cells of one shape; an error when the DM has none. */
PETSC_INTERN PetscErrorCode ftcms_shape_ds(DM dm, DMPolytopeType shape, PetscDS *ds);

/* Whether another rank owns a point of the mesh. */
PETSC_INTERN PetscErrorCode ftcms_is_remote(DM dm, PetscInt point, PetscBool *remote);

/* The DS of one cell. */
PETSC_INTERN PetscErrorCode ftcms_cell_ds(DM dm, PetscInt cell, PetscDS *ds);

/* Whether one map with one Jacobian carries the reference cell to this cell. */
PETSC_INTERN PetscErrorCode ftcms_cell_is_affine(DM dm, PetscInt cell, PetscBool *affine);
