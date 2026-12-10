/* lpbf_compensate.h - distortion compensation: from the print simulation back to the CAD (job kind "lpbf_compensate")
 *
 * The part is built with the same layer-by-layer inherent-strain model as lpbf_build_run, its final displacement (after
 * the cut and the support removal) is read at every vertex of the body's STL, and the geometry is pre-deformed against
 * it so that the build brings the surface back to the design. With X_nom the nominal positions, m_k the pre-deformation
 * of iteration k (m_0 = 0) and u_k the final displacement of a build of the pre-deformed part:
 *
 *   deviation  d_k = m_k + u_k            (the predicted as-built position minus the nominal one)
 *   update     m_{k+1} = m_k - alpha d_k  (for k = 0: minus alpha times the distortion of the nominal part)
 *
 * so a fixed point (d = 0) is a geometry whose build lands on the design. The pre-deformation is carried by the mesh
 * itself: the build of iteration k runs on the nominal voxel mesh with every node moved by m_k (an isoparametric hex
 * mesh of the pre-deformed part; every element keeps the simulation layer it has in the nominal part unless
 * compensation.layers is "moved"), and the STL is moved by the
 * same field interpolated in the nominal mesh (src/geom/stlmorph.h). Re-voxelising the moved STL instead would let the
 * staircase of the voxels change from one iteration to the next by a whole voxel where the surface crosses a cell
 * boundary, which is noise of the size of the distortion itself.
 *
 * By default (alignment "build_frame") the deviation is measured in the frame the build leaves the part in: the plate's,
 * or the 3-2-1 hold's when the part left the plate with its supports. With alignment "best_fit" the loop corrects, selects
 * and stops on the form deviation e_k instead, what remains of d_k after a least-squares rigid alignment of the counted
 * vertices (lpbf_best_fit, section 20), so it corrects the shape and not the placement; both report both. The supports,
 * the cut and the kerf stay those the nominal part was given; their nodes follow the part's pre-deformation, ramped to
 * zero at the plate.
 *
 * See docs/contracts/lpbf-build.md sections 17 and 20. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../core/json.h"
#include "../geom/stlmorph.h"
#include "jobs.h"
#include "lpbf_build.h"

enum { LPBF_COMP_MAX_LOCATIONS = 16, LPBF_COMP_MAX_ITERATIONS = 10 };

typedef struct LpbfCompensation {
    LpbfCase *c;                 /* built once on the nominal mesh; its node positions are moved per iteration */
    int iterations;              /* compensation updates at most; builds = iterations + 1 */
    double alpha;                /* relaxation of the update */
    double tol;                  /* m: stop when the largest deviation over the part's surface is at most this */
    int nloc;
    struct {
        char name[48];
        double p[3];             /* m, build frame, on or in the nominal part */
    } loc[LPBF_COMP_MAX_LOCATIONS];
    StlSoup surf;                /* the body's STL as stored, file frame and units */
    double R[9], t[3], scale;    /* the body's placement: build = scale R x + t */
    char body[64], file_units[8];
    bool renders;                /* write one PNG per build (default true) */
    double refine;               /* m: edges of the STL longer than this are split first (0: as imported) */
    size_t triangles_imported;
    bool moved_layers;           /* elements take the layer of their moved centroid (default false: the nominal part's) */
    bool best_fit;               /* alignment "best_fit": correct the form deviation after a best-fit (default false: build_frame) */
    /* filled by the run */
    JsonValue *history;
    int best, builds;            /* the build with the smallest largest deviation, and how many ran */
    bool converged;
    char stopped[512];           /* why the loop ended (the longest, an ill-conditioned best fit's, is about 300) */
    double seconds;
} LpbfCompensation;

bool lpbf_compensate_job_run(Job *job, void *data, char *code, size_t codelen, char *err, size_t errlen);
void lpbf_compensation_free(void *data);

/* What the loop does with a build's best fit (lpbf-build.md section 20, BF5): with alignment build_frame, or a conditioned
 * fit, it goes on; with best_fit an ill-conditioned fit refuses the job after the first build (build 0: code, of at least
 * 20 characters, gets "PRECONDITION_FAILED") and stops the loop at a later one. msg gets the refusal or the stop text
 * (1024 characters hold either), and is empty when the loop goes on. */
typedef enum { LPBF_FIT_GO, LPBF_FIT_REFUSE, LPBF_FIT_STOP } LpbfFitGate;
LpbfFitGate lpbf_compensate_fit_gate(bool best_fit, const LpbfBestFit *fit, int build, char *code, size_t codelen, char *msg,
                                     size_t msglen);
