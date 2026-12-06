/*
 * Writing a field vector of a DM to a file, reachable from Fortran.
 *
 * Rank 0 gathers and writes HDF5 files, without a lock on them. MPI-IO locks
 * what it writes, and where a reader's lock is of the same kind (on 9p, for
 * one) a run would wait until whoever has the file open closes it.
 *
 * HDF5 files have a layout of their own. PETSc's visualisation layout puts the
 * cells of each shape in a dataset of its own and the values of all cells in
 * one, in an order only the ranks that wrote it know, so a mesh of triangles
 * and quadrilaterals cannot be put together again.
 */
#include <petscdmplex.h>
#include <hdf5.h>
#include <signal.h>

/* The numbers XDMF's mixed topology gives a line of points and the cells. */
enum {
  XDMF_POLYLINE      = 2,
  XDMF_TRIANGLE      = 4,
  XDMF_QUADRILATERAL = 5,
  XDMF_TETRAHEDRON   = 6,
  XDMF_HEXAHEDRON    = 9
};

/* A failed HDF5 call is a PETSc error naming the call. */
#define CallHDF5(result, call) \
  do { \
    (result) = (call); \
    PetscCheck((result) >= 0, PETSC_COMM_SELF, PETSC_ERR_LIB, "HDF5 failed in %s", #call); \
  } while (0)

/*
 * Write the fields of a global vector of a DM to a VTU file, under the names
 * of its fields. The writer prefixes every array with the vector's name: none,
 * so the arrays carry the field names alone.
 */
PetscErrorCode ftcms_viewer_write_vtu(DM dm, Vec fields, const char path[])
{
  PetscViewer viewer;

  PetscFunctionBegin;
  PetscCall(PetscObjectSetName((PetscObject)fields, ""));
  PetscCall(PetscViewerVTKOpen(PetscObjectComm((PetscObject)dm), path, FILE_MODE_WRITE, &viewer));
  PetscCall(VecView(fields, viewer));
  PetscCall(PetscViewerDestroy(&viewer));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* The points of a DM this rank owns and therefore writes, in order. */
typedef struct {
  PetscInt *vertices, *cells;
  PetscInt  num_vertices, num_cells;
} OwnedPoints;

/* Those of a stratum whose global number is not another rank's; a negative number is. */
static PetscErrorCode list_owned(IS numbering, PetscInt start, PetscInt end, PetscInt *num_owned, PetscInt **owned)
{
  const PetscInt *numbers;

  PetscFunctionBegin;
  PetscCall(PetscMalloc1(end - start, owned));
  PetscCall(ISGetIndices(numbering, &numbers));
  *num_owned = 0;
  for (PetscInt p = start; p < end; ++p) {
    if (numbers[p - start] >= 0) (*owned)[(*num_owned)++] = p;
  }
  PetscCall(ISRestoreIndices(numbering, &numbers));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/* A dataset of `width` columns, one-dimensional for one; its values are on rank 0. */
typedef struct {
  const char *name;
  hid_t       type;
  PetscInt    num_rows, width;
  PetscInt    on_points;
  void       *values;
} Dataset;

/*
 * Gather the rows of every rank on rank 0, rank after rank.
 *
 * shortcut: rank 0 holds every dataset of a step, parallel writing when a mesh is too large for that.
 */
static PetscErrorCode gather_rows(MPI_Comm comm, MPI_Datatype type, PetscInt num_rows, PetscInt width, const void *values, Dataset *dataset)
{
  PetscMPIInt rank, size, count, *counts, *starts;
  int         bytes;

  PetscFunctionBegin;
  dataset->type  = type == MPIU_INT ? H5T_NATIVE_INT : H5T_NATIVE_DOUBLE;
  dataset->width = width;
  PetscCallMPI(MPI_Comm_rank(comm, &rank));
  PetscCallMPI(MPI_Comm_size(comm, &size));
  PetscCallMPI(MPI_Type_size(type, &bytes));
  PetscCallMPI(MPIU_Allreduce(&num_rows, &dataset->num_rows, 1, MPIU_INT, MPI_SUM, comm));
  PetscCall(PetscMPIIntCast(num_rows * width, &count));
  PetscCall(PetscCalloc2(size, &counts, size + 1, &starts));
  PetscCallMPI(MPI_Gather(&count, 1, MPI_INT, counts, 1, MPI_INT, 0, comm));
  if (rank == 0) {
    for (PetscMPIInt r = 0; r < size; ++r) starts[r + 1] = starts[r] + counts[r];
  }
  PetscCall(PetscMalloc((size_t)starts[size] * bytes, &dataset->values));
  PetscCallMPI(MPI_Gatherv(values, count, type, dataset->values, counts, starts, type, 0, comm));
  PetscCall(PetscFree2(counts, starts));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Gather the points, in the order the values of the points are written in. XDMF
 * has no geometry of one coordinate: the points of a line get a zero second one.
 */
static PetscErrorCode gather_points(DM dm, const OwnedPoints *owned, Dataset *dataset)
{
  Vec                coordinates;
  PetscSection       section;
  const PetscScalar *values;
  PetscScalar       *points;
  PetscInt           dim, width, offset;

  PetscFunctionBegin;
  PetscCall(DMGetCoordinateDim(dm, &dim));
  width = PetscMax(dim, 2);
  PetscCall(DMGetCoordinatesLocal(dm, &coordinates));
  PetscCall(DMGetCoordinateSection(dm, &section));
  PetscCall(PetscCalloc1(owned->num_vertices * width, &points));
  PetscCall(VecGetArrayRead(coordinates, &values));
  for (PetscInt v = 0; v < owned->num_vertices; ++v) {
    PetscCall(PetscSectionGetOffset(section, owned->vertices[v], &offset));
    PetscCall(PetscArraycpy(&points[v * width], &values[offset], dim));
  }
  PetscCall(VecRestoreArrayRead(coordinates, &values));
  dataset->name = "points";
  PetscCall(gather_rows(PetscObjectComm((PetscObject)dm), MPIU_REAL, owned->num_vertices, width, points, dataset));
  PetscCall(PetscFree(points));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Gather the cells as XDMF's mixed topology, the number of the shape before the
 * corners of each cell, in the order the values of the cells are written in. A
 * line of points states its number of points after its shape. The corners of a
 * solid are put in VTK's order, which XDMF's is, as PETSc's VTU writer does.
 */
static PetscErrorCode gather_cells(DM dm, const OwnedPoints *owned, Dataset *dataset)
{
  DMPolytopeType  shape;
  IS              numbering;
  const PetscInt *numbers;
  PetscInt       *topology, *closure = NULL, start, end, size, n = 0;

  PetscFunctionBegin;
  PetscCall(DMPlexGetDepthStratum(dm, 0, &start, &end));
  PetscCall(DMPlexGetVertexNumbering(dm, &numbering));
  PetscCall(ISGetIndices(numbering, &numbers));
  PetscCall(PetscMalloc1(owned->num_cells * 9, &topology));
  for (PetscInt c = 0; c < owned->num_cells; ++c) {
    PetscInt corners = 0;

    PetscCall(DMPlexGetCellType(dm, owned->cells[c], &shape));
    switch (shape) {
    case DM_POLYTOPE_SEGMENT:
      topology[n++] = XDMF_POLYLINE;
      topology[n++] = 2;
      break;
    case DM_POLYTOPE_TRIANGLE:
      topology[n++] = XDMF_TRIANGLE;
      break;
    case DM_POLYTOPE_QUADRILATERAL:
      topology[n++] = XDMF_QUADRILATERAL;
      break;
    case DM_POLYTOPE_TETRAHEDRON:
      topology[n++] = XDMF_TETRAHEDRON;
      break;
    case DM_POLYTOPE_HEXAHEDRON:
      topology[n++] = XDMF_HEXAHEDRON;
      break;
    default:
      SETERRQ(PETSC_COMM_SELF, PETSC_ERR_SUP, "A field file holds no %s", DMPolytopeTypes[shape]);
    }
    PetscCall(DMPlexGetTransitiveClosure(dm, owned->cells[c], PETSC_TRUE, &size, &closure));
    for (PetscInt k = 0; k < 2 * size; k += 2) {
      if (closure[k] < start || closure[k] >= end) continue;
      const PetscInt number = numbers[closure[k] - start];

      topology[n + corners++] = number >= 0 ? number : -(number + 1);
    }
    PetscCall(DMPlexRestoreTransitiveClosure(dm, owned->cells[c], PETSC_TRUE, &size, &closure));
    PetscCall(DMPlexInvertCell(shape, &topology[n]));
    n += corners;
  }
  PetscCall(ISRestoreIndices(numbering, &numbers));
  dataset->name = "cells";
  PetscCall(gather_rows(PetscObjectComm((PetscObject)dm), MPIU_INT, n, 1, topology, dataset));
  PetscCall(PetscFree(topology));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Gather one field of a local vector from the vertices or the cells, whichever
 * it has unknowns on. A vector of the plane gets a zero third component.
 */
static PetscErrorCode gather_field(DM dm, const OwnedPoints *owned, const PetscScalar values[], PetscInt field, Dataset *dataset)
{
  const MPI_Comm  comm = PetscObjectComm((PetscObject)dm);
  PetscSection    section;
  const PetscInt *points;
  PetscScalar    *rows;
  PetscInt        components, width, num_rows, offset, num_dofs = 0;

  PetscFunctionBegin;
  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(PetscSectionGetFieldName(section, field, &dataset->name));
  PetscCall(PetscSectionGetFieldComponents(section, field, &components));
  if (owned->num_vertices > 0) PetscCall(PetscSectionGetFieldDof(section, owned->vertices[0], field, &num_dofs));
  PetscCallMPI(MPIU_Allreduce(&num_dofs, &dataset->on_points, 1, MPIU_INT, MPI_MAX, comm));
  points   = dataset->on_points ? owned->vertices : owned->cells;
  num_rows = dataset->on_points ? owned->num_vertices : owned->num_cells;
  width    = components > 1 ? 3 : 1;
  PetscCall(PetscCalloc1(num_rows * width, &rows));
  for (PetscInt r = 0; r < num_rows; ++r) {
    PetscCall(PetscSectionGetFieldOffset(section, points[r], field, &offset));
    PetscCall(PetscArraycpy(&rows[r * width], &values[offset], components));
  }
  PetscCall(gather_rows(comm, MPIU_REAL, num_rows, width, rows, dataset));
  PetscCall(PetscFree(rows));
  PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode write_dataset(hid_t group, const Dataset *dataset)
{
  const hsize_t dims[2] = {(hsize_t)dataset->num_rows, (hsize_t)dataset->width};
  hid_t         space, stored;
  herr_t        status;

  PetscFunctionBegin;
  CallHDF5(space, H5Screate_simple(dataset->width > 1 ? 2 : 1, dims, NULL));
  CallHDF5(stored, H5Dcreate2(group, dataset->name, dataset->type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
  CallHDF5(status, H5Dwrite(stored, dataset->type, H5S_ALL, H5S_ALL, H5P_DEFAULT, dataset->values));
  CallHDF5(status, H5Dclose(stored));
  CallHDF5(status, H5Sclose(space));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Write what was gathered: the mesh into a new file for step 0, and the step.
 *
 * The file is open for this call alone, so it can be read between two steps.
 * The step enters the list of steps after everything in it is on the disk: a
 * run that ends in between leaves the list as it was.
 */
static PetscErrorCode write_file(const char path[], PetscInt step, PetscReal time, const Dataset mesh[2], const Dataset fields[], PetscInt num_fields)
{
  char   name[32];
  hid_t  access, file, steps, group, points, cells, space, attribute;
  herr_t status;

  PetscFunctionBegin;
  CallHDF5(access, H5Pcreate(H5P_FILE_ACCESS));
  /* A reader that has the file open does not stop the run. */
  CallHDF5(status, H5Pset_file_locking(access, 0, 1));
  if (step > 0) {
    CallHDF5(file, H5Fopen(path, H5F_ACC_RDWR, access));
    CallHDF5(steps, H5Gopen2(file, "steps", H5P_DEFAULT));
  } else {
    CallHDF5(file, H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, access));
    CallHDF5(steps, H5Gcreate2(file, "steps", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
    CallHDF5(group, H5Gcreate2(file, "mesh", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
    for (PetscInt k = 0; k < 2; ++k) PetscCall(write_dataset(group, &mesh[k]));
    CallHDF5(status, H5Gclose(group));
  }

  CallHDF5(group, H5Gcreate_anon(file, H5P_DEFAULT, H5P_DEFAULT));
  CallHDF5(points, H5Gcreate2(group, "points", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
  CallHDF5(cells, H5Gcreate2(group, "cells", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT));
  CallHDF5(space, H5Screate(H5S_SCALAR));
  CallHDF5(attribute, H5Acreate2(group, "time", H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT));
  CallHDF5(status, H5Awrite(attribute, H5T_NATIVE_DOUBLE, &time));
  for (PetscInt f = 0; f < num_fields; ++f) PetscCall(write_dataset(fields[f].on_points ? points : cells, &fields[f]));
  CallHDF5(status, H5Fflush(file, H5F_SCOPE_GLOBAL));
  PetscCall(PetscSNPrintf(name, sizeof(name), "%06" PetscInt_FMT, step));
  CallHDF5(status, H5Olink(group, steps, name, H5P_DEFAULT, H5P_DEFAULT));

  CallHDF5(status, H5Aclose(attribute));
  CallHDF5(status, H5Sclose(space));
  CallHDF5(status, H5Gclose(points));
  CallHDF5(status, H5Gclose(cells));
  CallHDF5(status, H5Gclose(group));
  CallHDF5(status, H5Gclose(steps));
  CallHDF5(status, H5Pclose(access));
  CallHDF5(status, H5Fclose(file));
  PetscFunctionReturn(PETSC_SUCCESS);
}

/*
 * Write the fields of a global vector of a DM as /steps/<step> of an HDF5 file,
 * in its groups points and cells. Step 0 starts the file anew, with the mesh;
 * `length`, that of the dataset of its cells, is set then. `on_points` has an
 * entry per field, nonzero when it was written on the points.
 */
PetscErrorCode ftcms_viewer_write_step(DM dm, Vec fields, const char path[], PetscInt step, PetscReal time, PetscInt *num_points, PetscInt *num_cells, PetscInt *length, PetscInt on_points[])
{
  const MPI_Comm     comm = PetscObjectComm((PetscObject)dm);
  OwnedPoints        owned;
  Dataset            mesh[2], *gathered;
  IS                 numbering;
  PetscSection       section;
  Vec                local;
  const PetscScalar *values;
  PetscInt           start, end, num_fields;
  PetscMPIInt        rank;

  PetscFunctionBegin;
  PetscCall(DMPlexGetVertexNumbering(dm, &numbering));
  PetscCall(DMPlexGetDepthStratum(dm, 0, &start, &end));
  PetscCall(list_owned(numbering, start, end, &owned.num_vertices, &owned.vertices));
  PetscCall(DMPlexGetCellNumbering(dm, &numbering));
  PetscCall(DMPlexGetHeightStratum(dm, 0, &start, &end));
  PetscCall(list_owned(numbering, start, end, &owned.num_cells, &owned.cells));
  PetscCallMPI(MPIU_Allreduce(&owned.num_vertices, num_points, 1, MPIU_INT, MPI_SUM, comm));
  PetscCallMPI(MPIU_Allreduce(&owned.num_cells, num_cells, 1, MPIU_INT, MPI_SUM, comm));

  PetscCall(DMGetLocalSection(dm, &section));
  PetscCall(PetscSectionGetNumFields(section, &num_fields));
  PetscCall(PetscCalloc1(num_fields, &gathered));
  PetscCall(PetscMemzero(mesh, sizeof(mesh)));
  if (step == 0) {
    PetscCall(gather_points(dm, &owned, &mesh[0]));
    PetscCall(gather_cells(dm, &owned, &mesh[1]));
    *length = mesh[1].num_rows;
  }
  PetscCall(DMGetLocalVector(dm, &local));
  PetscCall(DMGlobalToLocal(dm, fields, INSERT_VALUES, local));
  PetscCall(VecGetArrayRead(local, &values));
  for (PetscInt f = 0; f < num_fields; ++f) {
    PetscCall(gather_field(dm, &owned, values, f, &gathered[f]));
    on_points[f] = gathered[f].on_points;
  }
  PetscCall(VecRestoreArrayRead(local, &values));
  PetscCall(DMRestoreLocalVector(dm, &local));

  PetscCallMPI(MPI_Comm_rank(comm, &rank));
  if (rank == 0) {
    PetscErrorCode ierr;
    sigset_t       stops, before;

    /* A run that is stopped stops after the file is closed. */
    PetscCheck(sigemptyset(&stops) == 0 && sigaddset(&stops, SIGINT) == 0 && sigaddset(&stops, SIGTERM) == 0 && sigaddset(&stops, SIGHUP) == 0, PETSC_COMM_SELF, PETSC_ERR_SYS, "The signals that stop a run could not be listed");
    PetscCheck(pthread_sigmask(SIG_BLOCK, &stops, &before) == 0, PETSC_COMM_SELF, PETSC_ERR_SYS, "The signals that stop a run could not be held");
    ierr = write_file(path, step, time, mesh, gathered, num_fields);
    PetscCheck(pthread_sigmask(SIG_SETMASK, &before, NULL) == 0, PETSC_COMM_SELF, PETSC_ERR_SYS, "The signals that stop a run could not be released");
    PetscCall(ierr);
  }

  for (PetscInt k = 0; k < 2; ++k) PetscCall(PetscFree(mesh[k].values));
  for (PetscInt f = 0; f < num_fields; ++f) PetscCall(PetscFree(gathered[f].values));
  PetscCall(PetscFree(gathered));
  PetscCall(PetscFree(owned.vertices));
  PetscCall(PetscFree(owned.cells));
  PetscFunctionReturn(PETSC_SUCCESS);
}
