/*
 * Writing a field vector of a DM to one file, reachable from Fortran.
 *
 * PETSc 3.25 builds the Fortran stub of PetscViewerHDF5Open but leaves its
 * interface out of its modules, so the calls on a viewer are made here.
 */
#include <petscdmplex.h>
#include <petscviewerhdf5.h>

/*
 * Write the fields of a global vector of a DM, under the names of its fields.
 *
 * The VTU writer prefixes every array with the vector's name: none, so the
 * arrays carry the field names alone. The HDF5 writer needs a name of its own;
 * in its visualisation layout it writes one dataset per field under
 * /vertex_fields or /cell_fields, which petsc_gen_xdmf.py describes.
 */
PetscErrorCode ftcms_viewer_write_fields(DM dm, Vec fields, const char path[], PetscInt hdf5)
{
  PetscViewer viewer;

  PetscFunctionBegin;
  PetscCall(PetscObjectSetName((PetscObject)fields, hdf5 ? "fields" : ""));
  if (hdf5) {
    PetscCall(PetscViewerHDF5Open(PetscObjectComm((PetscObject)dm), path, FILE_MODE_WRITE, &viewer));
    PetscCall(PetscViewerPushFormat(viewer, PETSC_VIEWER_HDF5_VIZ));
    PetscCall(DMView(dm, viewer));
    PetscCall(VecView(fields, viewer));
    PetscCall(PetscViewerPopFormat(viewer));
  } else {
    PetscCall(PetscViewerVTKOpen(PetscObjectComm((PetscObject)dm), path, FILE_MODE_WRITE, &viewer));
    PetscCall(VecView(fields, viewer));
  }
  PetscCall(PetscViewerDestroy(&viewer));
  PetscFunctionReturn(PETSC_SUCCESS);
}
