/* static_analysis.h - static structural analysis of a project
 *
 * static_model_build turns the persisted setup (meshed bodies, material assignments, boundary conditions on named
 * selections) into a self-contained model: owned copies of the mesh, materials evaluated at the reference temperature,
 * prescribed displacements and consistent nodal loads. It reports every problem it finds (stale references,
 * conflicts, rigid-body modes, unmapped selections) instead of repairing it. The model is solved on the job worker
 * without touching the project, and the results are persisted in the run directory. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "../core/paths.h"
#include "../fem/solid.h"
#include "jobs.h"
#include "project.h"

typedef struct StaticSettings {
    Hex8Formulation formulation;
    SolidSolver solver;
    double pcg_tol;
    double reference_temperature_k; /* temperature at which temperature-dependent properties are evaluated */
    /* one bit per mesh body without stiffness (a fluid domain of a conjugate study): its material is not read and the
     * caller leaves its elements out of the structural solve */
    unsigned exclude_bodies;
    /* a printed-material model supplies the stiffness (analysis_run material_model "orthotropic", GOALS.md G17): a
     * material without a Poisson's ratio is then accepted, with the printed model's own 0.35 and a warning */
    bool printed;
    /* the structure of a thermomechanical (or conjugate) analysis: the thermal conditions act through the temperature, so
     * they are not reported as ignored (NO_LOADS stays: its text already allows for a thermal or eigenstrain load) */
    bool thermal_load;
} StaticSettings;

enum { SA_MAX_BCS = 64, SA_MAX_MATERIALS = 16, SA_MAX_SETS = 64 };

typedef struct SaBcInfo {
    char name[64], selection[64];
    BcKind kind;
    int faces, nodes;
    double mesh_area, stl_area; /* m^2 */
    /* m^2: the area a surface load is spread over, so that a face carries requested * face_weight / load_area: on voxel
     * meshes the faces' areas each over their staircase factor (GOALS.md G22), on tetrahedral ones the faces' integrated
     * area for a force and mesh_area otherwise; 0 in results written before it existed, which then read mesh_area */
    double load_area;
    double requested[3];        /* resultant on the STL surface (N); gravity: weight of the meshed parts */
    double applied[3];          /* resultant of the nodal loads (N) */
    /* moments about the build-frame origin (N m): of the load as specified on the STL surface (a force or traction acts
     * uniformly over the selected STL area, so at its area centroid; a pressure triangle by triangle) and of the nodal
     * loads that represent it on the mesh. Their difference divided by the force is how far the staircase moved the
     * line of action. Gravity: both are the moment of the meshed weight. NAN in results written before they existed. */
    double requested_moment[3];
    double applied_moment[3];
    int constrained_nodes;      /* loaded nodes that also carry a prescribed displacement */
    /* sliding, coupled and cyclic conditions (cmap.h). node_list: the nodes the condition acts on (a sliding support's
     * nodes, a coupled face's nodes, the nodes of a cyclic condition's side A); node_list_b: the tied nodes of side B */
    int sliding;                /* frictionless: 1 when held in rotated frames (a surface not normal to x, y or z) */
    int nnode_list, nnode_list_b;
    int *node_list, *node_list_b;
    int couple;                 /* coupled: its index in StaticModel.cset.couple, else -1 */
    double direction[3];        /* coupled: d; cyclic: the axis direction */
    double origin[3];           /* cyclic: a point of the axis (m) */
    double angle;               /* cyclic: the sector angle (rad) */
    double gap_max, gap_mean;   /* cyclic: distance from a node of B turned back to the surface of A (m) */
    int on_axis;                /* cyclic: nodes on the axis, held to move along it only */
    int slide0, nslide;         /* sliding: its entries in StaticModel.cset.slide (each node with its own normal) */
    /* values tabulated along the part (bctable.h): bit 0 the value, bit 1 the ambient. The integrals the mesh faces
     * apply, beside the same over the selection's STL triangles in closed form: convection [0] int h dA (W/K) and [1]
     * int h Ta dA (W); heat flux [0] int q dA (W). A pressure's are requested (closed form) and applied above. */
    int tabulated;
    double table_applied[2], table_stl[2];
} SaBcInfo;

typedef struct SaSet { /* mesh nodes and boundary faces of a selection, for result queries */
    char name[64];
    int nnodes, nfaces;
    int *nodes; /* sorted */
    int *faces;
} SaSet;

typedef struct StaticModel {
    int nnodes, nelems, nfaces;
    double *xyz;           /* 3*nnodes (m) */
    int *conn;             /* 8*nelems */
    int *elem_mat;         /* nelems */
    signed char *elem_body;
    int *face_elem;
    unsigned char *face_local;
    /* voxel meshes: per boundary face, 1 over the staircase factor of the STL triangle it is mapped to (GOALS.md G22),
     * the share of its area a surface load acts on; face_weighted says it is present. Absent (NULL, every weight 1) on
     * tetrahedral meshes and in results written before it existed. */
    double *face_weight;
    bool face_weighted;
    int *face_tri;         /* nfaces: triangle of the owning body's analysis surface (the STL after repair) each boundary face
                            * maps to, -1 for none; NULL in results written before 2026-10-08 */
    double h[3];
    int nbodies;
    char body_name[MESH_MAX_BODIES][64];
    double body_volume_stl[MESH_MAX_BODIES], body_volume_mesh[MESH_MAX_BODIES]; /* m^3 (NAN when unknown) */
    char mesh_hash[65];
    int nmat;
    SolidMaterial mat[SA_MAX_MATERIALS];
    char mat_id[SA_MAX_MATERIALS][64], mat_status[SA_MAX_MATERIALS][24];
    unsigned char *fixed;  /* 3*nnodes */
    double *fixed_value;   /* 3*nnodes (m) */
    double *nodal_force;   /* 3*nnodes (N) */
    double gravity[3];
    int *node_bc;          /* nnodes: first constraint condition (index into bc) on the node, -1 */
    int nbc;
    SaBcInfo bc[SA_MAX_BCS];
    int nsets;
    SaSet set[SA_MAX_SETS];
    int nconcave;
    double *concave_seg;   /* 6*nconcave: sharp re-entrant STL edges (m), where linear elastic stresses are singular */
    StaticSettings settings;
    int elem_type;         /* SOLID_ELEM_HEX8 (0, voxel meshes; conn holds 8 per element), SOLID_ELEM_TET4 or SOLID_ELEM_TET10 */
    /* sliding, coupled and tied conditions handed to the solver with the prescribed components (cmap.h); the arrays
     * behind cset are owned by the model */
    CmapSet cset;
    CmapSlide *slides;
    CmapCouple *couples;
    CmapTie *ties;
} StaticModel;

/* element access that does not assume hexahedra (static_model.c) */
int sa_npe(const StaticModel *m);                                 /* nodes per element: 8, 4 or 10 */
int sa_ngp(const StaticModel *m);                                 /* stress points per element: 8, 1 or 4 */
int sa_face_nodes_of(const StaticModel *m, int face, int *nodes); /* every node of a boundary face: 4, 3 or 6 */
void sa_elem_coords(const StaticModel *m, int e, double (*X)[3]); /* sa_npe rows */
double sa_elem_volume(const StaticModel *m, int e);
void sa_elem_centroid(const StaticModel *m, int e, double c[3]);
/* consistent nodal forces (sa_npe x 3) of a uniform traction on a boundary face, its area and outward normal */
void sa_face_load(const StaticModel *m, int face, const double t[3], double *fe, double *area, double normal[3]);
const char *sa_element_name(const StaticModel *m);                /* "hex8", "tet4", "tet10" */

/* errors and warnings receive {code, message, hint?, details?} objects; returns true when the model can be solved */
bool static_model_build(Project *p, const StaticSettings *s, StaticModel *m, JsonValue *errors, JsonValue *warnings);
void static_model_free(StaticModel *m);
JsonValue *static_model_summary_json(const StaticModel *m);
const char *static_formulation_name(Hex8Formulation f);

/* The shape sensitivity of a run (analysis_run sensitivity; static_shape.c, src/fem/shapesens.h, docs/analysis.md "Shape
 * sensitivity"): the objective, the loads as the sensitivity defines them, and after the solve the nodal gradient and the
 * surface density. Persisted in results.nvr (header "shape_sensitivity", arrays shape_gradient, shape_density and
 * shape_surface). */
typedef struct StaticShapeLoad {
    char condition[64], selection[64];
    int kind;           /* ShapeLoadKind */
    double value[3];    /* traction (Pa), force (N), pressure in value[0] (Pa) */
    int nfaces;
    int *elem;
    unsigned char *local;
    /* a pressure: the offset in StaticShape.dir of its faces' applied directions (3 per face: the outward normal of the
     * STL triangle behind each face, along which the solve applied it), -1 for a pressure following the faces' own
     * normals or for any other load */
    int dir_at;
} StaticShapeLoad;

typedef struct StaticShape {
    int objective;          /* ShapeObjective: 0 compliance, 1 displacement */
    char selection[64];     /* displacement: the selection whose area-weighted mean is the objective */
    double direction[3];    /* displacement: unit direction */
    int nloads;
    StaticShapeLoad load[SA_MAX_BCS];
    double *grad;           /* 3 * nnodes: dJ/dX (J/m, or m/m for the displacement), NULL until computed */
    double *density;        /* nnodes: J (or m) per m of outward normal motion per m^2 at boundary nodes, NAN inside */
    unsigned char *kind;    /* nnodes: 0 inside, 1 smooth surface, 2 edge (faces at more than 30 degrees) */
    double value;           /* J: compliance (J) or the mean displacement (m); NAN until computed or when it failed */
    double *dir;            /* the pressures' applied directions (StaticShapeLoad.dir_at), results.nvr array shape_load_dir */
    int ndir;               /* its doubles */
    JsonValue *json;        /* the summary block, also the results header's */
} StaticShape;

typedef struct StaticResults {
    StaticModel model;
    SolidResult sol;         /* gp_strain is not kept (strain follows from the stress for linear elasticity) */
    double *node_vm;         /* nnodes: von Mises stress of the averaged nodal stress tensor (Pa) */
    double *elem_vm;         /* nelems: largest Gauss-point von Mises stress (Pa) */
    JsonValue *build_warnings;
    JsonValue *summary;
    char job_id[64];
    char run_dir[NV_PATH_MAX];
    /* printed-material strength (analysis_run material_model "orthotropic", G17): the part solved as a printed
     * orthotropic solid (src/mech/ortho.c) and its strength criterion evaluated at every Gauss point */
    bool has_strength;
    double *gp_index;        /* 8*nelems: failure index at each Gauss point (1 = on the strength envelope) */
    double *node_index;      /* nnodes: the largest failure index of the Gauss points of the elements around the node */
    unsigned char *gp_mode;  /* 8*nelems: governing term at each Gauss point (strength_mode_name), 255 where unloaded; 32 is
                              * added where a printed part's infill core governs rather than its walls */
    JsonValue *strength;     /* criterion, material and sources, largest index, smallest ratio, governing mode and point */
    void *printed;           /* the resolved material model while the job is queued or running (mech_struct.h) */
    void (*printed_free)(void *printed);
    bool (*printed_solve)(struct StaticResults *r, char *code, size_t codelen, char *err, size_t errlen);
    StaticShape *shape;      /* analysis_run sensitivity: NULL without it */
} StaticResults;

bool static_job_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen);
void static_results_free(void *data);
void static_results_derive(StaticResults *r); /* node_vm and elem_vm from the stresses */
JsonValue *static_summary_json(const StaticResults *r);

/* results.nvr: a JSON header followed by little-endian arrays */
bool static_results_save(const StaticResults *r, const char *path, char *err, size_t errlen);
StaticResults *static_results_load(const char *path, char *err, size_t errlen);
/* VTK XML unstructured grid (appended raw data, UInt64 headers), SI units in the array names */
bool static_export_vtu(const StaticResults *r, const char *path, char *err, size_t errlen);
/* one row per node in mm, MPa and N */
bool static_export_csv(const StaticResults *r, const char *path, char *err, size_t errlen);
/* a NumPy .npz archive of the mesh, its faces, every field and the recorded selections, SI units (results_npz.c,
 * docs/contracts/results-npz.md) */
bool static_export_npz(const StaticResults *r, const char *path, char *err, size_t errlen);

/* engineering quantities of a static result (static_quantities.c). Each has one stated definition:
 *   region displacement  area-weighted mean over the selection's boundary faces of u . d (d a unit direction); the
 *                        displacement is bilinear on each voxel face, so the mean over a face is the mean of its
 *                        four corner values, exactly
 *   load work            W = sum over the condition's nodes of f . u, with f the consistent nodal forces of that load
 *   conjugate displacement  W / |F|: for a uniform traction this equals the area-weighted mean displacement along F
 *   stiffness            k = |F|^2 / W = |F| / conjugate displacement: the load divided by the displacement that does
 *                        work with it, so it follows from an integral over the loaded region, not from one node
 *   mass                 density x volume per body, of the mesh (what the analysis used) and of the STL (the geometry)
 *   balance              applied loads, body forces and reactions: force and moment sums about a point */
typedef struct StaticRegionDisplacement {
    int faces;
    double area;                  /* m^2 of mesh faces */
    double mean[3];               /* m: area-weighted mean displacement vector */
    double along;                 /* m: area-weighted mean of u . d */
    double min_along, max_along;  /* m: extremes of u . d at the region's nodes */
    double centroid[3];           /* m: area centroid of the region's mesh faces */
} StaticRegionDisplacement;
bool static_region_displacement(const StaticResults *r, const char *selection, const double dir[3], StaticRegionDisplacement *out, char *err,
                                size_t errlen);
/* the same over a set of mesh faces and nodes (a selection recorded with the run or mapped onto its mesh later) */
bool static_region_displacement_set(const StaticResults *r, const SaSet *set, const double dir[3], StaticRegionDisplacement *out, char *err, size_t errlen);

typedef struct StaticLoadWork {
    double force[3];              /* N: resultant of the condition's nodal forces */
    double work;                  /* J */
    double conjugate_displacement;/* m */
    double stiffness;             /* N/m */
} StaticLoadWork;
/* force, traction and pressure conditions; bc indexes model.bc */
bool static_load_work(const StaticResults *r, int bc, StaticLoadWork *out, char *err, size_t errlen);
/* index of the condition in model.bc, -1 when absent */
int static_find_bc(const StaticModel *m, const char *name);
/* per body and in total: volume and mass of the mesh and of the STL geometry */
JsonValue *static_mass_json(const StaticModel *m);
/* force and moment balance about `about` (m; NULL: the model's bounding-box centre), reactions per support with their
 * moments, and for each load the line-of-action shift between the specified and the applied load */
JsonValue *static_balance_json(const StaticResults *r, const double *about);
/* small-deformation indicators against the stated criteria: largest displacement over the model size, largest
 * infinitesimal rotation, largest strain indicator (von Mises stress / E) */
JsonValue *static_deformation_json(const StaticResults *r);

/* the shape sensitivity (static_shape.c). prepare, at submission on the built model: parses analysis_run's sensitivity
 * ({objective: compliance | displacement, selection, direction}), refuses what the derivative does not cover, naming it
 * (code UNSUPPORTED, INVALID_PARAMS or NOT_FOUND), and records the loads as the sensitivity defines them. compute, after
 * the solve on the job's worker (the displacement objective solves its adjoint with opt): never fails the run; an error
 * is recorded in the block. from_json rebuilds the definitions from a results header (static_io.c). */
bool static_shape_prepare(const Project *p, const JsonValue *spec, StaticResults *r, char *code, size_t codelen, char *err, size_t errlen);
void static_shape_compute(StaticResults *r, const HexModel *hmod, const SolidLoads *L, const SolidOptions *opt);
bool static_shape_from_json(StaticResults *r, const JsonValue *block);
/* attaches the pressures' directions read with a results file (dir, ndir doubles; NULL, 0 when the file has none), owned
 * from then on; false when they do not match the pressures the block declares applied along them */
bool static_shape_attach_dirs(StaticShape *s, double *dir, int ndir);
void static_shape_free(StaticShape *s);
/* the block results_quantities reports: the objective, its value and checks when it was computed, else its error */
JsonValue *static_shape_quantities_json(const StaticResults *r);
/* the derivative of the objective for moving a set of boundary faces outward by 1 m (J/m or m/m): the stored gradient
 * along the set's own nodal normals, summed over its nodes */
double static_shape_set_derivative(const StaticResults *r, const SaSet *set);

/* strain at a Gauss point from its stress (isotropic linear elasticity, engineering shear) */
void static_strain_from_stress(const SolidMaterial *m, const double sig[6], double eps[6]);
/* distance (m) from a point to the nearest sharp re-entrant edge of the geometry, INFINITY when there is none */
double static_distance_to_reentrant_edge(const StaticModel *m, const double p[3]);
