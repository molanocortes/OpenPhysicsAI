/* gcodepath.h - the time at which a slicer's path lays down each element of a voxel print mesh, read from its G-code
 * (GOALS.md G26 step 1). The FFF print then lays each simulation layer in chunks in that order (fffprint.h,
 * FffMesh.path_time).
 *
 * Read: G0/G1 moves and G2/G3 arcs (I, J), feed rates, absolute or relative positioning and extrusion (G90/G91,
 * M82/M83, G92), and the feature of each move from the slicer's comments (PrusaSlicer's ";TYPE:", OrcaSlicer's and Bambu
 * Studio's "; FEATURE:"). A move's time is its length over its feed rate; when the slicer states its own estimate of
 * the printing time, every time is scaled so that the total is that estimate (acceleration is what the two differ by),
 * and the scale is reported. Placement: the G-code's frame is the printer's bed, the mesh's the build frame; the part's
 * extruded path (no skirt, brim, wipe or prime tower) is centred over the mesh's part elements in x and y, and its height
 * is measured from the mesh's lowest node plane, the bed. Each extruded segment is sampled at half an element's width;
 * an element's time is the earliest sample inside it, half a printed layer below the nozzle. */
#pragma once
#include <stdbool.h>
#include <stddef.h>

typedef struct GcodePathStats {
    long moves, extruding_moves, samples, samples_outside;
    int elements, elements_reached;  /* elements of the mesh (part and supports), and those the path reaches */
    double path_time;                /* s: the path's own total time, lengths over feed rates */
    double slicer_time;              /* s: the slicer's estimate, 0 when the file states none */
    double time_scale;               /* the factor applied to every time (1 without an estimate) */
    double shift[2];                 /* m: the G-code's frame moved by this onto the mesh's, x and y */
    double path_box[2][3], mesh_box[2][3]; /* m: the part's extruded path and the mesh's part elements, both in the mesh frame */
    double layer_height;             /* m: the printed layer the samples are taken below the nozzle by */
} GcodePathStats;

/* xyz (3 * nnodes, m) and conn (8 * nelems) are a voxel hex mesh with the bed at its lowest node plane; is_support
 * (nelems, may be NULL) marks elements left out of the placement. path_time receives one time per element (s from the
 * first extruded move), -1 where the path does not reach. layer_height (m) is the printed layer; 0 reads it from the
 * file's settings, else 0.2 mm. */
bool gcode_path_times(const char *gcode, int nnodes, const double *xyz, int nelems, const int *conn, const unsigned char *is_support,
                      double layer_height, double *path_time, GcodePathStats *st, char *err, size_t errlen);
