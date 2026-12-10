# Contract: results as NumPy arrays (`results.npz` and probe files)

Owner: the results layer (`src/ctl/results_npz.c`, `src/ctl/npz.c`, `src/ctl/results_probe.c`). Written for GOALS.md G22
item 4 ([docs/platform/README.md](../platform/README.md#4-complete-results-that-last)); it changes only by addition or
dated amendment. It states what `results_export` with the format `npz` and `results_probe` with an output file write,
array by array, so that a script can read a job's results without this engine.

Related: [docs/analysis.md](../analysis.md#run-directory) (the run directory and its other files),
[src/ctl/README.md](../../src/ctl/README.md) (where the code lives).

## 1. Making and reading it

```json
{"job_id": "job-20261008-081731-ac88-1", "formats": ["npz"]}
```

`results_export` writes `results.npz` into the run directory (or into `directory`) and returns its path, size and
SHA-256. Any job whose results the result operations read can be exported: `static_structural` (`results.nvr`) and the
time-indexed analyses (`transient_thermal`, `thermomechanical`, `conjugate_heat_transfer`, `fff_print`, `lpbf_build`:
`results.nvt`), in the session that ran them or in any later one.

```python
import json, numpy as np
z = np.load("results.npz", allow_pickle=False)
meta = json.loads(z["metadata"].tobytes())       # every array with its dtype, shape, unit and meaning
xyz, u = z["nodes_xyz_m"], z["displacement_m"]   # (N, 3) and (N, 3) for a static job, (T, N, 3) for a transient one
```

## 2. The archive

- A zip archive (PKWARE APPNOTE 6.3) of **stored** (uncompressed) members, each with its CRC-32 in its local header and
  in the central directory; zip64 records are written when a member or an offset reaches 4 GiB. Python's
  `zipfile.ZipFile(path).testzip()` returns `None`.
- Every member is a `.npy` file of format version 1.0 (NumPy NEP 1): little-endian, C order, `fortran_order` False,
  data starting at a multiple of 64 bytes. Types: `<f8` (float64), `<i4` (int32), `|u1` (uint8). `numpy.load` with
  `allow_pickle=False` reads every member.
- Deterministic: every member carries the date 1980-01-01 00:00 and the archive holds only what the results file holds,
  so one job gives the same bytes, and the same SHA-256, in any session.
- Before writing, the size is computed and checked against the free space of the target disk (256 MB kept in reserve).

## 3. Members

Units are SI throughout; the unit of every array is also in the metadata.

### Every job

| Member | dtype | Shape | Unit | Meaning |
|---|---|---|---|---|
| `metadata` | uint8 | (bytes,) | | UTF-8 JSON, section 4 |
| `nodes_xyz_m` | float64 | (N, 3) | m | node coordinates, build frame, undeformed |
| `element_connectivity` | int32 | (E, npe) | index | nodes of each element, order in section 5 |
| `element_vtk_type` | int32 | (E,) | | VTK cell type: 12 hexahedron, 10 tetrahedron, 24 quadratic tetrahedron |
| `element_body` | int32 | (E,) | index | into `metadata.bodies`; -1 the build plate |
| `element_material` | int32 | (E,) | index | static: into `metadata.materials`; transient: into `materials_resolved` of the run's `spec.json` |
| `boundary_face_element` | int32 | (F,) | index | the element each boundary face belongs to |
| `boundary_face_local` | int32 | (F,) | index | the face of that element (section 5) |
| `boundary_face_stl_triangle` | int32 | (F,) | index | the triangle of the owning body's analysis surface (its STL after repair, the numbering selections use) the face maps to, -1 for none; absent in results written before 2026-10-08 and for meshes that are not the project mesh (prints, builds) |
| `selection_faces__NAME` | int32 | (F_s,) | index | rows of the `boundary_face_*` arrays that selection NAME maps to |
| `selection_nodes__NAME` | int32 | (N_s,) | index | the nodes of those faces, sorted |

The selections are those recorded with the run (every selection of the project that mapped onto the mesh when the
analysis started). A selection made after the run is queried with `results_query`; it is not added to the archive,
which keeps the archive the same in every session.

### `static_structural`

| Member | dtype | Shape | Unit | Meaning |
|---|---|---|---|---|
| `displacement_m` | float64 | (N, 3) | m | nodal displacement |
| `reaction_force_n` | float64 | (N, 3) | N | reaction at supported nodes, zero elsewhere |
| `prescribed_displacement` | uint8 | (N, 3) | 1 or 0 | which components are prescribed |
| `stress_nodal_average_pa` | float64 | (N, 6) | Pa | nodal-average stress tensor, Voigt order xx yy zz xy yz zx |
| `von_mises_nodal_average_pa` | float64 | (N,) | Pa | von Mises stress of that tensor |
| `stress_gauss_point_pa` | float64 | (E, G, 6) | Pa | stress at each Gauss point |
| `gauss_point_xyz_m` | float64 | (E, G, 3) | m | position of each Gauss point |
| `von_mises_gauss_point_max_pa` | float64 | (E,) | Pa | largest Gauss-point von Mises stress of each element |
| `failure_index_gauss_point`, `failure_index_nodal`, `failure_mode_gauss_point` | float64, float64, uint8 | (E, G), (N,), (E, G) | 1, 1, code | a printed part's strength criterion (G17), only when the run has one |

G is 8 for HEX8, 1 for TET4 and 4 for TET10. A static result has no time axis.

### Time-indexed analyses

| Member | dtype | Shape | Unit | Meaning |
|---|---|---|---|---|
| `times_s` | float64 | (T,) | s | the stored times |
| `temperature_k` | float64 | (T, N) | K | nodal temperature (absent for an LPBF build, which stores none) |
| `displacement_m` | float64 | (T, N, 3) | m | thermomechanical, conjugate with structural response, prints and builds |
| `von_mises_nodal_average_pa` | float64 | (T, N) | Pa | von Mises stress of the nodal-average tensor |
| `stress_nodal_average_pa` | float64 | (T, N, 6) | Pa | the nodal-average stress tensor, Voigt order xx yy zz xy yz zx: runs since 2026-10-08 that fit the memory guard (section 6) |
| `node_mesh_node` | int32 | (N,) | index | the mesh node of each node: a node split by a thermal interface appears once per side |
| `velocity_m_s` | float64 | (N, 3) | m/s | the steady flow of a conjugate heat transfer run |
| `element_birth_index`, `element_death_index`, `element_group` | int32 | (E,) | | element activation of a print or build |

A transient run stores nodal fields only: no Gauss-point stresses and no reactions (`metadata.not_stored` says so).

## 4. The metadata member

```json
{"format": "openphysicsai-results-npz", "format_version": 1, "job_id": "...", "kind": "static_structural",
 "element_type": "hex8", "nodes_per_element": 8, "gauss_points_per_element": 8, "mesh_hash": "...",
 "units": {"length": "m", "force": "N", "stress": "Pa"}, "conventions": {...}, "bodies": ["..."], "materials": [...],
 "arrays": [{"name": "displacement_m", "dtype": "float64", "shape": [N, 3], "unit": "m", "description": "..."}],
 "selections": [{"name": "right", "faces_array": "selection_faces__right", "nodes_array": "selection_nodes__right",
                 "faces": 16, "nodes": 25}]}
```

Transient archives add `times_s` and `not_stored`; `arrays` lists every member but `metadata` itself.

## 5. Conventions

- Frame: the build frame in metres, +z the build direction, z = 0 the top of the build plate; the undeformed geometry.
- Stress: tensor components in the Voigt order xx, yy, zz, xy, yz, zx; the shear entries are sigma_xy, sigma_yz,
  sigma_zx (no factor 2). Where the engine reports strains it uses engineering shear, gamma_ij = 2 epsilon_ij.
- Element node order: the VTK order of the element type, which is the solver's (src/fem/hex8.h, src/fem/tet.h):
  HEX8 corners at (xi, eta, zeta) = (-1,-1,-1), (1,-1,-1), (1,1,-1), (-1,1,-1), then the same at zeta = 1; TET10 corners
  0-3, then the mid-edge nodes of edges 0-1, 1-2, 2-0, 0-3, 1-3, 2-3.
- Local faces: a hexahedron's 0 zeta = -1, 1 zeta = +1, 2 eta = -1, 3 xi = +1, 4 eta = +1, 5 xi = -1; a tetrahedron's
  face k is the one opposite corner k.
- Gauss points: HEX8 2 x 2 x 2, point g at the natural coordinates of node g divided by sqrt(3); tetrahedra in the order
  of `tet_gauss_points` (src/fem/tet.c).

## 6. Probe output files

`results_probe` returns up to 2000 points (and 10 000 point-times with `history`) inline. With `output_file` (`.npy` or
`.csv`), or when the request is larger, it writes a file instead and returns its path, row count, columns with units,
size and SHA-256; without `output_file` the file goes to `probes/` in the run directory, named after a hash of the points.

- `.npy`: float64, shape (rows, columns), C order. `.csv`: a header row with the column names, then rows of numbers with
  17 significant digits (`nan` where a value does not exist).
- One row per point; with `history`, one row per point and stored time, a point's times consecutive.
- Columns, in this order where they apply: `point` (the row's index in the request), `x_mm`, `y_mm`, `z_mm`, `inside`
  (1 or 0), `element` (-1 outside), `body` (index into the reply's `bodies`, -1 outside), `time_index`, `time_s`
  (transient), `temperature_c`, `ux_mm`, `uy_mm`, `uz_mm`, `u_mm`, `sxx_mpa` ... `szx_mpa` (Voigt order),
  `s1_mpa` >= `s2_mpa` >= `s3_mpa`, the principal directions `d1_x` ... `d3_z` (unit vectors of s1, s2, s3; the first two
  with their largest component positive, the third completing a right-handed set), `directions_unique` (0 where principal
  stresses coincide within 1e-9 of the largest), `von_mises_mpa`, `tresca_mpa` (s1 - s3), for static results
  `element_gp_von_mises_min_mpa`, `element_gp_von_mises_max_mpa`, `element_touches_support`, and `nearest_node`,
  `distance_mm` (outside points only; -1 and 0 inside).
- The stress at a point is the nodal-average field interpolated with the element's shape functions; von Mises, Tresca
  and the principal values are of that interpolated tensor. A transient run without a stored tensor (prints, builds,
  results before 2026-10-08, or a run whose 6 extra values per node and stored time would pass the 0.512 GB memory guard,
  which warns STRESS_TENSOR_NOT_STORED) gives `von_mises_mpa` as interpolated nodal values instead.
- Inline values and file values come from the same computation: they are the same doubles. From 4096 points on, the
  points are located and evaluated on the performance cores, each point on its own, so the values do not depend on how
  many threads ran or how the points were shared out (the 10 000-point check compares a threaded call with 64-point
  calls, which run on one thread).

## 7. Verification

Criteria from docs/platform/README.md section 4, written before the first run; results of 2026-10-08.

| Check | Result | Where |
|---|---|---|
| `numpy.load(allow_pickle=False)` reads the archive, `zipfile.testzip()` is None | static and thermomechanical archives read | `tools/resultsflow.py` criterion 5 |
| peak von Mises (nodal and Gauss point), peak displacement and probe values at nodes from the arrays equal the job's own within 1e-12 relative | equal, at every stored time of the thermomechanical run | `tools/resultsflow.py` criterion 5 |
| the same job exported in two sessions | the same SHA-256 for npz, VTU, CSV and summary files | `tools/resultsflow.py` criterion 1 |
| the writer alone: CRC-32 check value, the NEP 1 header, archives with ordinary and with forced zip64 records read bitwise by zipfile and NumPy | pass | `tools/resultstest.c` R3 |
| 10 000 points in one call against 157 calls of 64 | inline values exactly equal; files bitwise identical but for the row index | `tools/resultsflow.py` criterion 4 |
| fields the elements reproduce exactly (linear on HEX8, quadratic on TET10) at random points | within 8e-16 of the largest value; every reported element contains its point; outside points get the nearest node of a scan of every node | `tools/resultstest.c` R4 |
| 100 000 points on 201 600 HEX8 elements (criterion: under 10 s); on 202 554 TET10 elements (reported) | one thread, laptop at load 9: 0.53 s with loading the result, 0.58 s loaded (TET10 0.64 s, 0.58 s); one thread at load 30 to 80: up to 6.5 s and 3.8 s (TET10 7.4 s loaded), so location and evaluation now share the points over the performance cores: at load 27, 1.35 s and 0.96 s (TET10 1.03 s, 0.78 s) | `tools/resultstest.c` R5 |

Not verified by a test: an archive that actually passes 4 GiB (the zip64 records are checked with the records forced on a
small archive).
