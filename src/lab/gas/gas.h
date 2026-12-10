/* gas.h - compressible flow on a block-structured adaptive mesh: supersonic and hypersonic flow, shocks, blast
 * waves, nozzles. Two dimensions, planar or axisymmetric (x along the axis, y the radius).
 *
 * Equations: the Euler equations of an ideal gas, with a second gas carried by the field G = 1 / (gamma - 1), which
 * is advected in the quasi-conservative form of Johnsen and Colonius (J. Comput. Phys. 219, 2006) so that a material
 * interface between gases of different gamma (helium in air) does not produce spurious pressure oscillations.
 *
 * Discretisation (docs/lab/gas.md):
 *   finite volume, primitive variables reconstructed piecewise linearly with the monotonised-central limiter,
 *   HLLC Riemann flux (Toro, Spruce and Speares 1994) with HLLE on faces that lie along a strong shock (the
 *   carbuncle cure of Quirk 1994), SSP Runge-Kutta 2 in time, one time step for all levels.
 *   Adaptive mesh: a quadtree of 16 x 16 cell blocks, refinement ratio 2, 2:1 balance including diagonal
 *   neighbours, refinement where the Loehner indicator (normalised second difference of density and pressure,
 *   as in FLASH) exceeds 0.8 and next to bodies, coarsening below 0.2; optionally only where the jumps between
 *   neighbours are large (refine_jump), which keeps smooth regions coarse. Fluxes on a coarse face next to finer cells
 *   are replaced by the sum of the fine fluxes, so mass, momentum and energy are conserved to round-off.
 *   Axisymmetric: cell volumes r dr dx and face areas per radian, and the pressure on the side faces as a source,
 *   so a uniform state is preserved exactly.
 *   Solid bodies: cut cells. A level set (circles, polygons) gives each cut cell its fluid polygon, hence its fluid
 *   volume, the open part of its faces and its wall; fluxes pass through the open faces, the wall carries the
 *   pressure of the exact reflecting Riemann problem, and cells under half a volume are merged with a large
 *   neighbour away from the wall (Quirk 1994), across block edges too, so small cells do not limit the time step.
 *   Mass, momentum and energy are conserved exactly; covered cells hold mirrored states for the reconstruction.
 *
 * Units: SI throughout. */
#pragma once

#include <stdbool.h>
#include <stddef.h>

#include "../labio.h"

#define GAS_NB 16 /* cells per block side */
#define GAS_MAX_BODIES 8
#define GAS_MAX_REGIONS 8
#define GAS_MAX_BLEEDS 4
#define GAS_MAX_RAMP 16  /* knots of the ambient's ramp (GasSpec.nramp) */

/* GAS_RESERVOIR: a plenum at rest behind the side (subsonic inflow): its total pressure and total density are held,
 * the flow enters normal to the side, and the characteristic leaving the domain keeps the Riemann invariant
 * u_n - 2 a / (gamma - 1) of the first interior cell (GOALS.md G19 step 3).
 * GAS_AMBIENT: a room at rest behind the side, at the static pressure, density and gamma of spec.ambient (an open side
 * for jets and the gas they entrain, GOALS.md G19 step 3, V2v). Gas leaving subsonically leaves at the ambient's static
 * pressure and keeps the interior's entropy, tangential velocity and outgoing invariant u_out + 2 a / (gamma - 1) (the
 * characteristic pressure outlet); gas leaving supersonically takes the interior's state; gas entering comes from the
 * room at its total pressure and total density, normal to the side, as from a reservoir (the subsonic inlet). Both are
 * the usual characteristic outlet and inlet of a finite-volume code (J. Blazek, Computational Fluid Dynamics: Principles
 * and Applications, 3rd ed., 2015, section 8.4). The outlet holds the pressure exactly, so it reflects sound (a wave
 * meeting it comes back with its pressure inverted); it is not the partially non-reflecting outlet of Rudy and
 * Strikwerda (J. Comput. Phys. 36, 1980) or Poinsot and Lele (J. Comput. Phys. 101, 1992). Checked by G10 and G11 of
 * tools/gastest.c. */
typedef enum { GAS_OUTFLOW = 0, GAS_INFLOW, GAS_WALL, GAS_AXIS, GAS_RESERVOIR, GAS_AMBIENT } GasBoundary;
/* where the HLLC flux gives way to HLLE, the carbuncle cure of Quirk (Int. J. Numer. Meth. Fluids 18, 1994) on faces that
 * lie across the direction of a strong pressure jump (more than 50 per cent between neighbouring cells):
 *   GAS_HLLE_JUMPS (the default, and every run before 2026-10-08): at every such jump, expansions included;
 *   GAS_HLLE_COMPRESSIONS: only where the gas is also compressed there (negative velocity divergence), the test that
 *     makes a jump detector a shock detector in hybrid schemes (Balsara and Spicer, J. Comput. Phys. 149, 1999; FLASH's
 *     hybrid Riemann solver), so that a centred expansion fan, such as the one at a nozzle's sharp lip, keeps HLLC
 *     (GOALS.md G19 step 3, V2v; checked by G1 to G8 and the Mach 6 cylinder G9 of tools/gastest.c);
 *   GAS_HLLE_NEVER: HLLC everywhere, no cure (the control of G9; not offered in scenarios). */
typedef enum { GAS_HLLE_JUMPS = 0, GAS_HLLE_COMPRESSIONS, GAS_HLLE_NEVER } GasHlleSwitch;
typedef enum { GAS_BODY_CIRCLE = 0, GAS_BODY_POLYGON } GasBodyKind;
typedef enum { GAS_REGION_BOX = 0, GAS_REGION_CIRCLE } GasRegionKind;

/* a primitive state: density kg/m^3, velocity m/s, pressure Pa, gamma */
typedef struct GasPrim {
    double rho, u, v, p, gamma;
} GasPrim;

typedef struct GasBody {
    int kind;
    double cx, cy, r;   /* circle */
    int npts;           /* polygon, counter-clockwise, m; an axisymmetric body is its half profile closed on the axis */
    double *pts;        /* 2 * npts, owned by the caller until gas_create copies it */
} GasBody;

/* an injection patch on a body's wall (base bleed, transpiration): every cut cell of `body` whose centre lies in the
 * box injects mass_flux kg/(s m^2) of wall area, a gas with its own gamma and gas constant at total temperature t0, at
 * the speed mass_flux / rho (rho from the cell's pressure and t0), along the wall's normal into the fluid or along
 * angle (rad from the x axis) when angle is finite */
typedef struct GasBleed {
    int body;
    double x0, y0, x1, y1;
    double mass_flux;    /* kg/(s m^2) */
    double t0;           /* K */
    double gamma, gas_constant;
    double angle;        /* NAN: the wall normal */
} GasBleed;

typedef struct GasRegion {
    int kind;
    double x0, y0, x1, y1; /* box */
    double cx, cy, r;      /* circle */
    GasPrim state;
} GasRegion;

typedef struct GasSpec {
    bool axisymmetric;
    double x0, y0;       /* lower-left corner, m */
    double length;       /* extent in x, m */
    int nbx, nby;        /* root blocks; the extent in y is length * nby / nbx */
    int max_level;       /* 0 = no refinement */
    int body_level;      /* level forced within a band around bodies (default max_level) */
    double cfl;          /* default 0.4 */
    int regrid_every;    /* steps between regrids, default 4 */
    double refine_above, coarsen_below; /* Loehner thresholds, default 0.8 and 0.2 */
    double refine_jump;  /* 0 (default): the Loehner indicator alone, as in FLASH. > 0: refine only where a neighbour
                          * also differs by more than this fraction, coarsen where no neighbour differs by half of it
                          * (the coarser grid would see the jumps doubled). It spares smooth regions (a hypersonic
                          * shock layer) and costs accuracy at weak features (the ends of a rarefaction: G2 of
                          * tools/gastest.c goes from 1.2 to 1.4 times the uniform error with 0.06) */
    int boundary[4];     /* x low, x high, y low, y high (GasBoundary) */
    GasPrim inflow;      /* the state of INFLOW sides */
    GasPrim initial;     /* everywhere, before regions */
    int nregions;
    GasRegion regions[GAS_MAX_REGIONS];
    int nbodies;
    GasBody bodies[GAS_MAX_BODIES];
    double gas_constant; /* J/(kg K), for the temperature field (287.05 air); 0 leaves temperature out */
    double res_p0, res_rho0, res_gamma; /* the reservoir's total pressure (Pa), total density and gamma */
    GasPrim ambient;     /* the room behind AMBIENT sides: pressure, density and gamma (its velocity is not read: at rest) */
    /* the room in time, optional (GOALS.md G19 step 11, the pressure-ratio sweep): nramp knots (2 to GAS_MAX_RAMP) at
     * times ramp_t (s, increasing) with pressures ramp_p (Pa) and densities ramp_rho (kg/m^3), the first knot the
     * ambient's own pressure and density. Up to ramp_t[0] the room is `ambient`; between two knots its pressure and its
     * density each go log-linearly in time (p = p_k (p_k+1 / p_k)^f, f the fraction of the interval), so a path made of
     * polytropic layers, density a power of pressure in each (the US Standard Atmosphere 1976's troposphere, and its
     * isothermal stratosphere), is followed exactly by knots at the layers' edges; after the last knot the room stays
     * there. Its gamma stays the ambient's. The boundary reads the room at each Runge-Kutta stage's time (gas_ambient_at).
     * nramp 0, the default: the room is `ambient` at every time, as before (bit for bit). */
    int nramp;
    double ramp_t[GAS_MAX_RAMP], ramp_p[GAS_MAX_RAMP], ramp_rho[GAS_MAX_RAMP];
    int hlle_switch;     /* GasHlleSwitch, default GAS_HLLE_JUMPS */
    /* an initial quasi-one-dimensional nozzle flow (needs the reservoir): cells with prof_x[0] <= x <= prof_x[n-1] and
     * y <= prof_y(x) start isentropic from the reservoir at Mach prof_M(x), axial; regions still override */
    int nprof;
    double prof_x[256], prof_y[256], prof_M[256];
    int nbleeds;
    GasBleed bleeds[GAS_MAX_BLEEDS];
    int threads;         /* 0: all performance cores */
    bool first_order;    /* no reconstruction (for tests) */
} GasSpec;

typedef struct Gas Gas;

void gas_spec_defaults(GasSpec *s);
Gas *gas_create(const GasSpec *s, char *err, size_t errlen);
void gas_free(Gas *g);

/* one time step (both Runge-Kutta stages), dt from the CFL condition, limited so that time does not pass t_stop
 * (t_stop <= 0: no limit); regrids every regrid_every steps. Returns the step taken, 0 when the state failed. */
double gas_step(Gas *g, double t_stop);
double gas_time(const Gas *g);
int gas_steps(const Gas *g);
void gas_regrid(Gas *g);

/* the room behind AMBIENT sides at time t (s): the ambient, or the point of its ramp (GasSpec.nramp); and the room now,
 * at the run's time, as the boundary reads it */
void gas_ambient_at(const GasSpec *s, double t, GasPrim *out);
void gas_ambient_now(const Gas *g, GasPrim *out);

typedef struct GasStats {
    int leaves, levels_used;
    long cells;
    double mass, xmom, energy; /* integrals over the fluid, per radian when axisymmetric */
    double min_rho, min_p;
} GasStats;
void gas_stats(const Gas *g, GasStats *st);

/* Measurements for nozzles (GOALS.md G19 step 3). Forces are the wall pressure (the exact reflecting Riemann problem
 * the scheme uses) times each cut cell's wall area vector, summed per body (a cut cell belongs to the nearest body);
 * axisymmetric runs return the full revolution. Fluxes through the plane x = const use the open face areas of the
 * leaves there and the mean of the two cells at the face. */
void gas_body_forces(const Gas *g, double pa, double *fx, double *fy);
/* the same, counting only the cut cells whose centre lies in box[4] = {x0, y0, x1, y1} (a body's wetted inside, for a
 * control volume that excludes its outer surface) */
void gas_body_forces_box(const Gas *g, double pa, const double *box, double *fx, double *fy);
/* through the plane x, up to the height y_max (y_max <= 0: the whole plane): the mass flow (kg/s) and the axial
 * momentum flux with the pressure excess over pa, integral of (rho u^2 + p - pa) dA (N); per unit width when planar.
 * The plane is the face of each leaf nearest x. A face that straddles y_max counts the part of its open interval (cut
 * by the bodies) below y_max; until 2026-11-04 it counted its open area times the fraction of the whole row below
 * y_max, which took part of a wall's row away (G14 of tools/gastest.c, docs/lab/nozzle-flow.md) */
void gas_plane_flux(const Gas *g, double x, double pa, double *mdot, double *momentum);
void gas_plane_flux_below(const Gas *g, double x, double y_max, double pa, double *mdot, double *momentum);
/* the mass flow bleed patch `which` (-1: all of them) injects now (kg/s, full revolution) and the wall area it covers
 * (m^2); and setting a patch's mass flux after creation (for a total mass flow given in a scenario) */
void gas_bleed_rates(const Gas *g, int which, double *mdot, double *area);
void gas_set_bleed_flux(Gas *g, int which, double mass_flux);

/* the state at a point, from the finest cell there (bilinear between cell centres); false inside a body or outside */
bool gas_sample(const Gas *g, double x, double y, GasPrim *out);
/* the finest cell size at a point */
double gas_cell_size(const Gas *g, double x, double y);

/* one frame: part "gas" (the leaf blocks) with the fields named in `fields` (comma separated from rho, p, u, v, mach,
 * T, gamma, vorticity, solid; NULL means "rho,p,mach,solid"), and part "body" (polygon outlines as lines) */
void gas_write_frame(Gas *g, LabWriter *w, const char *fields);

/* the header JSON of a run (domain, units of every field, the spec in words); caller frees */
char *gas_header_json(const GasSpec *s, const char *title);
