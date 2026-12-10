/* kn_scenario.c - the lab's door to the physics kernel (kernel.cpp, G24): a scenario that composes its own physics from
 * the kernel's library (docs/lab/kernel.md). The kernel is built on MFEM: on macOS it links wherever MFEM is built, and
 * elsewhere since 2026-11-07 when `make PHYSICS_KERNEL=1` asks for it as well, until its Linux run has passed
 * (src/lab/lab.mk, 2026-11-08). Its symmetric systems go to Accelerate on macOS and to the engine's supernodal Cholesky
 * elsewhere (spdirect.h); in a build without it this says what to build. */
#include <stdio.h>

#include "../../core/json.h"
#include "../lab_domains.h"

#if OPENPHYSICS_HAS_MFEM
bool kn_run(const JsonValue *root, const char *out, bool quiet, LabRunInfo *info, char *err, size_t errlen);
#endif

bool lab_run_kernel(const JsonValue *root, const char *out, bool quiet, LabRunInfo *info, char *err, size_t errlen) {
#if OPENPHYSICS_HAS_MFEM
    return kn_run(root, out, quiet, info, err, errlen);
#else
    (void)root, (void)out, (void)quiet, (void)info;
#ifdef __APPLE__
    snprintf(err, errlen, "this build has no physics kernel: build MFEM first (make mfem), then rebuild");
#else
    snprintf(err, errlen, "this build has no physics kernel: build MFEM first (make mfem), then make PHYSICS_KERNEL=1, which "
                          "links it on this system until its run here has passed (docs/lab/kernel.md S7)");
#endif
    return false;
#endif
}
