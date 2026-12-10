/* Steady incompressible parallel round channels with ideal common headers.
 * Verification and limits: tools/channel_split_test.c and src/lab/propulsion/README.md. SI units. */
#pragma once
#include <stdbool.h>
#include <stddef.h>

typedef struct CsBranch {
    double diameter_m, length_m, roughness_m, minor_loss_k;
} CsBranch;
typedef struct CsFluid { double density_kg_m3, viscosity_pa_s; } CsFluid;
typedef struct CsFlow { double volume_m3_s, reynolds; } CsFlow;

bool cs_at_pressure(const CsBranch *branches, size_t count, CsFluid fluid,
                    double differential_pa, CsFlow *flows);
bool cs_at_total_flow(const CsBranch *branches, size_t count, CsFluid fluid,
                      double total_m3_s, double *differential_pa, CsFlow *flows);
