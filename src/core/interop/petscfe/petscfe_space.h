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

/* The polynomial degree of the coordinates: one for a mesh of straight cells, more for curved ones. */
PETSC_INTERN PetscErrorCode ftcms_coordinate_degree(DM dm, PetscInt *degree);

/* The measure, the centroid and, of a face, a unit normal of a point of the mesh, its cells curved or not. */
PETSC_EXTERN PetscErrorCode ftcms_point_geometry(DM dm, PetscInt point, PetscReal *measure, PetscReal centroid[], PetscReal normal[]);

/*
 * Where one face of a cell lies on the reference cell: the point face coordinates of -1 map to, the columns that carry
 * the face's reference coordinates plus one into the cell's, and the reference cell's centroid.
 */
PETSC_INTERN PetscErrorCode ftcms_reference_face(DM dm, PetscInt face, PetscInt cell, DM reference_cell, PetscReal origin[],
                                                 PetscReal face_map[], PetscReal centroid[]);

/*
 * The area element and the unit normal out of the cell at a point of one of its faces, where the cell's map has
 * Jacobian J: the tangent's length is the area element and its rotation the normal (a point and a normal along the line
 * for the face of a segment, the cross product of two tangents for the face of a solid), turned along J times the way
 * from the reference cell's centroid to the point, which is exact on a curved cell.
 */
PETSC_INTERN void ftcms_outward_frame(PetscInt dim, const PetscReal J[], const PetscReal face_map[], const PetscReal reference[],
                                      const PetscReal centroid[], PetscReal *length, PetscReal normal[]);
