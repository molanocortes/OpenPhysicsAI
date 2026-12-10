/* printcheck.h - printability of an implicit solid for laser powder bed fusion (GOALS.md G19 step 7).
 *
 * Rules: the minimum wall by one LPBF print service's published size table for metal parts (1.0, 1.2, 1.5, 2.0,
 * 2.5 mm at 5, 10, 50, 100, 200 mm, the part's largest dimension; the study that chose that service is held back, so
 * give your own service's numbers in min_wall where they differ); down-skin surfaces flatter than 45 degrees from the
 * plate are overhangs needing support (NASA, Materialise), flatter than 30 degrees beyond what AlSi10Mg has shown;
 * ceilings over passages narrower than 6 mm need none (round AlSi10Mg channels of 6 mm built unsupported); passages
 * and powder escape openings at least 2 mm.
 *
 * Methods: overhangs from the solid's own normal at each triangle (the distance field's gradient, free of the mesh's
 * staircase normals along sharp edges) against the build direction, the triangle carrying its area (triangles resting
 * on the plate excepted); wall thickness by tracing the solid's distance field inward along each triangle's normal until it leaves
 * the solid, passage width outward until it meets the solid again; an overhang is internal (no support can be built
 * and removed) when its side of the void is not connected to the outside through clearance of 3 mm. Powder escape by
 * voxels: void voxels at least half the minimum passage from the solid that connect to the outside let powder out; any
 * other group of such voxels is a trapped cavity (closed, or opening only through passages narrower than the rule).
 * Not here: distortion (the lab's LPBF inherent-strain build does it on the finished design).
 * Units: metres. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "sdf.h"

typedef struct PcRules {
    double up[3];             /* build direction, unit (0, 0, 0: +z) */
    double overhang_deg;      /* 45 */
    double overhang_hard_deg; /* 30 */
    double min_wall;          /* 0: the size table above at the part's size */
    double min_passage;       /* 2 mm */
    double free_passage;      /* legacy 6 mm roof-exemption threshold; ignored when disable_passage_exemption */
    double access;            /* 3 mm: clearance through which a support can be built and removed */
    double voxel;             /* 0.5 mm */
    bool disable_passage_exemption; /* check every non-plate roof; default false preserves the gap exemption */
} PcRules;

typedef struct PcCavity {
    double volume;            /* m^3 (void voxels of the region) */
    double centroid[3];
    bool closed;              /* no opening at all (otherwise: openings narrower than the minimum passage) */
} PcCavity;

enum { PC_OVERHANG = 1, PC_HARD = 2, PC_INTERNAL = 4, PC_THIN = 8, PC_NARROW = 16, PC_PLATE = 32 };

typedef struct PcReport {
    double size, min_wall;               /* largest dimension, the wall rule applied */
    double overhang_area, hard_area, internal_area; /* m^2 of overhangs, of those flatter than the hard limit, internal */
    double worst_overhang_deg;           /* flattest overhang (90 when none) */
    double thin_area, min_thickness;     /* surface thinner than the rule; smallest thickness traced */
    double narrow_area, min_gap;         /* surface facing a passage narrower than the rule; narrowest gap traced */
    int ncav;
    PcCavity cav[64];                    /* trapped cavities */
    double trapped_volume;
    size_t nt;
    unsigned char *flags;                /* per triangle, PC_* bits (owned) */
    float *thickness, *gap;              /* per triangle, m (gap INFINITY when the ray leaves the part) */
} PcReport;

double pc_min_wall_rule(double size);    /* the size table, linear between its sizes, 2.5 mm beyond 200 mm */
bool pc_check(const SdfNode *solid, const SdfMesh *mesh, const PcRules *rules, PcReport *rep, char *err, size_t errlen);
void pc_report_free(PcReport *rep);
