/* gas_measure.c - see gas_measure.h */
#include "gas_measure.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXP 16
#define MAXH 4096

typedef struct Probe {
    int body, n;
    double *x, *y, *s; /* probe positions (offset into the gas) and arc length along the body */
    double *psum;      /* time integral of pressure */
    double *tvalid;    /* time each probe was in the gas */
} Probe;

struct GasMeasure {
    const GasScenario *sc;
    double pa, t0, tsum;
    int nplanes;
    double planes[MAXP + 1];       /* the inlet plane first, then the scenario's */
    double ymax[MAXP + 1];
    double msum[MAXP + 1], mosum[MAXP + 1];
    double fxsum[GAS_MAX_BODIES], fysum[GAS_MAX_BODIES];
    double bleed_sum;
    int nprobes;
    Probe probes[GAS_MAX_BODIES];
    int nh;
    double hist[MAXH][5]; /* t, wall thrust, first-plane thrust, inlet mass flow, first-plane mass flow */
    double hpa[MAXH];     /* with an ambient ramp: the pressure subtracted on each history line (the room's then) */
};

/* the pressure subtracted in the thrusts: the scenario's ambient_pa, or with a ramp of the room (gas.h, GasSpec.nramp)
 * the room's pressure at the run's time, so that forces are referred to the ambient of that moment */
static double pa_now(const GasMeasure *m, const Gas *g)
{
    if (m->sc->spec.nramp < 2) return m->pa;
    GasPrim A;
    gas_ambient_now(g, &A);
    return A.p;
}

static double finest_dx(const GasSpec *s)
{
    double dx0 = s->length / (s->nbx * GAS_NB);
    int L = s->body_level >= 0 && s->body_level <= s->max_level ? s->body_level : s->max_level;
    return dx0 / (double)(1 << L);
}

GasMeasure *gas_measure_create(const GasScenario *sc, Gas *g, char *err, size_t errlen)
{
    GasMeasure *m = calloc(1, sizeof *m);
    if (!m) return NULL;
    const GasSpec *s = &sc->spec;
    m->sc = sc;
    m->pa = sc->ambient_pa;
    m->t0 = sc->average_from;
    m->planes[0] = s->x0;
    m->nplanes = 1;
    for (int k = 0; k < sc->nplanes && k < MAXP; k++) {
        m->ymax[m->nplanes] = sc->planes_ymax[k];
        m->planes[m->nplanes++] = sc->planes_x[k];
    }
    /* bleeds given as a total mass flow: the flux from the patch's wall area on this mesh */
    for (int q = 0; q < s->nbleeds; q++)
        if (sc->bleed_flow[q] > 0) {
            double md, area;
            gas_set_bleed_flux(g, q, 1.0);
            gas_bleed_rates(g, q, &md, &area);
            if (!(area > 0)) {
                snprintf(err, errlen, "bleeds[%d]: the box selects no wall of its body", q);
                free(m);
                return NULL;
            }
            gas_set_bleed_flux(g, q, sc->bleed_flow[q] / area);
        }
    /* wall probes: evenly in arc length along the polygon, offset into the gas along the outward normal */
    double off = sc->probe_offset_cells * finest_dx(s);
    for (int k = 0; k < sc->nprobes; k++) {
        const GasBody *bd = &s->bodies[sc->probe_body[k]];
        Probe *p = &m->probes[m->nprobes++];
        p->body = sc->probe_body[k];
        p->n = sc->probe_points[k] > 2 ? sc->probe_points[k] : 2;
        p->x = calloc((size_t)p->n, sizeof(double));
        p->y = calloc((size_t)p->n, sizeof(double));
        p->s = calloc((size_t)p->n, sizeof(double));
        p->psum = calloc((size_t)p->n, sizeof(double));
        p->tvalid = calloc((size_t)p->n, sizeof(double));
        double per = 0;
        for (int i = 0; i < bd->npts; i++) {
            int j = (i + 1) % bd->npts;
            per += hypot(bd->pts[2 * j] - bd->pts[2 * i], bd->pts[2 * j + 1] - bd->pts[2 * i + 1]);
        }
        for (int q = 0; q < p->n; q++) {
            double target = per * (q + 0.5) / p->n, acc = 0;
            for (int i = 0; i < bd->npts; i++) {
                int j = (i + 1) % bd->npts;
                double ex = bd->pts[2 * j] - bd->pts[2 * i], ey = bd->pts[2 * j + 1] - bd->pts[2 * i + 1], l = hypot(ex, ey);
                if (acc + l >= target && l > 0) {
                    double t = (target - acc) / l;
                    p->x[q] = bd->pts[2 * i] + t * ex + off * ey / l;
                    p->y[q] = bd->pts[2 * i + 1] + t * ey - off * ex / l;
                    p->s[q] = target;
                    break;
                }
                acc += l;
            }
        }
    }
    return m;
}

static double thrusts(const GasMeasure *m, const Gas *g, double *mdot, double *mom, double *fx, double *fy)
{
    double pa = pa_now(m, g);
    for (int k = 0; k < m->nplanes; k++) gas_plane_flux_below(g, m->planes[k], m->ymax[k], pa, &mdot[k], &mom[k]);
    gas_body_forces_box(g, pa, m->sc->thrust_box ? m->sc->thrust_box_m : NULL, fx, fy);
    return pa;
}

void gas_measure_step(GasMeasure *m, const Gas *g, double dt)
{
    if (gas_time(g) < m->t0 || !(dt > 0)) return;
    const GasSpec *s = &m->sc->spec;
    double mdot[MAXP + 1], mom[MAXP + 1], fx[GAS_MAX_BODIES], fy[GAS_MAX_BODIES];
    thrusts(m, g, mdot, mom, fx, fy);
    for (int k = 0; k < m->nplanes; k++) m->msum[k] += dt * mdot[k], m->mosum[k] += dt * mom[k];
    for (int b = 0; b < s->nbodies; b++) m->fxsum[b] += dt * fx[b], m->fysum[b] += dt * fy[b];
    double bm, ba;
    gas_bleed_rates(g, -1, &bm, &ba);
    m->bleed_sum += dt * bm;
    for (int k = 0; k < m->nprobes; k++) {
        Probe *p = &m->probes[k];
        for (int q = 0; q < p->n; q++) {
            GasPrim w;
            if (gas_sample(g, p->x[q], p->y[q], &w)) p->psum[q] += dt * w.p, p->tvalid[q] += dt;
        }
    }
    m->tsum += dt;
}

void gas_measure_frame(GasMeasure *m, const Gas *g)
{
    if (m->nh >= MAXH) return;
    const GasSpec *s = &m->sc->spec;
    double mdot[MAXP + 1], mom[MAXP + 1], fx[GAS_MAX_BODIES], fy[GAS_MAX_BODIES];
    m->hpa[m->nh] = thrusts(m, g, mdot, mom, fx, fy);
    double tw = mom[0];
    for (int b = 0; b < s->nbodies; b++) tw -= fx[b];
    double *h = m->hist[m->nh++];
    h[0] = gas_time(g), h[1] = tw, h[2] = m->nplanes > 1 ? mom[1] : NAN, h[3] = mdot[0], h[4] = m->nplanes > 1 ? mdot[1] : NAN;
}

static void num(FILE *f, double v)
{
    if (isfinite(v)) fprintf(f, "%.10g", v);
    else fprintf(f, "null");
}

bool gas_measure_write(const GasMeasure *m, const char *path, char *summary, size_t summary_len)
{
    const GasSpec *s = &m->sc->spec;
    double T = m->tsum > 0 ? m->tsum : NAN;
    double tw = m->mosum[0] / T;
    for (int b = 0; b < s->nbodies; b++) tw -= m->fxsum[b] / T;
    FILE *f = fopen(path, "w");
    if (!f) return false;
    fprintf(f, "{\"ambient_pressure_pa\":");
    num(f, m->pa);
    fprintf(f, ",\"average_from_s\":");
    num(f, m->t0);
    fprintf(f, ",\"averaged_over_s\":");
    num(f, m->tsum);
    fprintf(f, ",\"axisymmetric\":%s,\"planes\":[", s->axisymmetric ? "true" : "false");
    for (int k = 0; k < m->nplanes; k++) {
        fprintf(f, "%s{\"x_m\":", k ? "," : "");
        num(f, m->planes[k]);
        fprintf(f, ",\"mass_flow_kg_s\":");
        num(f, m->msum[k] / T);
        fprintf(f, ",\"momentum_excess_n\":");
        num(f, m->mosum[k] / T);
        fprintf(f, ",\"y_max_m\":");
        num(f, m->ymax[k] > 0 ? m->ymax[k] : NAN);
        fprintf(f, ",\"role\":\"%s\"}", k == 0 ? "inlet" : "plane");
    }
    fprintf(f, "],\"body_forces_n\":[");
    for (int b = 0; b < s->nbodies; b++) {
        fprintf(f, "%s[", b ? "," : "");
        num(f, m->fxsum[b] / T);
        fprintf(f, ",");
        num(f, m->fysum[b] / T);
        fprintf(f, "]");
    }
    fprintf(f, "],\"thrust_box_m\":");
    if (m->sc->thrust_box) fprintf(f, "[%.9g,%.9g,%.9g,%.9g]", m->sc->thrust_box_m[0], m->sc->thrust_box_m[1], m->sc->thrust_box_m[2], m->sc->thrust_box_m[3]);
    else fprintf(f, "null");
    fprintf(f, ",\"thrust_wall_n\":");
    num(f, tw);
    fprintf(f, ",\"thrust_planes_n\":[");
    for (int k = 1; k < m->nplanes; k++) {
        fprintf(f, "%s", k > 1 ? "," : "");
        num(f, m->mosum[k] / T);
    }
    fprintf(f, "],\"bleed_kg_s\":");
    num(f, m->bleed_sum / T);
    fprintf(f, ",\"probes\":[");
    for (int k = 0; k < m->nprobes; k++) {
        const Probe *p = &m->probes[k];
        fprintf(f, "%s{\"body\":%d,\"x_m\":[", k ? "," : "", p->body);
        for (int q = 0; q < p->n; q++) fprintf(f, "%s%.9g", q ? "," : "", p->x[q]);
        fprintf(f, "],\"y_m\":[");
        for (int q = 0; q < p->n; q++) fprintf(f, "%s%.9g", q ? "," : "", p->y[q]);
        fprintf(f, "],\"s_m\":[");
        for (int q = 0; q < p->n; q++) fprintf(f, "%s%.9g", q ? "," : "", p->s[q]);
        fprintf(f, "],\"p_pa\":[");
        for (int q = 0; q < p->n; q++) {
            fprintf(f, "%s", q ? "," : "");
            num(f, p->tvalid[q] > 0.5 * m->tsum ? p->psum[q] / p->tvalid[q] : NAN);
        }
        fprintf(f, "]}");
    }
    fprintf(f, "],\"history\":[");
    for (int k = 0; k < m->nh; k++) {
        fprintf(f, "%s[", k ? "," : "");
        for (int j = 0; j < 5; j++) {
            fprintf(f, "%s", j ? "," : "");
            num(f, m->hist[k][j]);
        }
        fprintf(f, "]");
    }
    fprintf(f, "]");
    if (s->nramp >= 2) { /* the room's ramp: the pressure each history line's thrusts subtract, to 17 digits (absent without one) */
        fprintf(f, ",\"ambient_follows_ramp\":true,\"history_ambient_pa\":[");
        for (int k = 0; k < m->nh; k++) fprintf(f, "%s%.17g", k ? "," : "", m->hpa[k]);
        fprintf(f, "]");
    }
    fprintf(f, "}\n");
    bool ok = fclose(f) == 0;
    if (summary && summary_len) {
        int w = snprintf(summary, summary_len, "\"thrust_wall_n\":%.8g,\"inlet_mass_flow_kg_s\":%.8g", tw, m->msum[0] / T);
        for (int k = 1; k < m->nplanes && w < (int)summary_len - 80; k++)
            w += snprintf(summary + w, summary_len - (size_t)w, ",\"plane%d\":{\"x_m\":%.6g,\"thrust_n\":%.8g,\"mass_flow_kg_s\":%.8g}", k,
                          m->planes[k], m->mosum[k] / T, m->msum[k] / T);
        if (s->nbleeds && w < (int)summary_len - 40) snprintf(summary + w, summary_len - (size_t)w, ",\"bleed_kg_s\":%.8g", m->bleed_sum / T);
    }
    return ok;
}

void gas_measure_free(GasMeasure *m)
{
    if (!m) return;
    for (int k = 0; k < m->nprobes; k++) {
        free(m->probes[k].x);
        free(m->probes[k].y);
        free(m->probes[k].s);
        free(m->probes[k].psum);
        free(m->probes[k].tvalid);
    }
    free(m);
}
