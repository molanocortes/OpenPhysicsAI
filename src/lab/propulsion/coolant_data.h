/* coolant_data.h - liquid water, methanol and n-dodecane from NIST (generated into coolant_data.c by
 * tools/propulsion/nist_coolant_table.py, which names the correlations behind each) */
#pragma once

typedef struct CoolantTable {
    const char *name;
    int np, maxrows;      /* isobars, rows per isobar at most */
    const double *p_pa;   /* np pressures */
    const int *nrows;     /* liquid rows on each isobar, from the lowest temperature in steps of 5 K,
                             the last one possibly the saturated liquid */
    const double *rows;   /* np x maxrows x 5: T K, rho kg/m3, cp J/(kg K), mu Pa s, k W/(m K) */
    int nsat;
    const double *sat;    /* nsat x 2: T K, p Pa along the saturation line, rising to the critical point */
    int nsatl;
    const double *satl;   /* nsatl x 6: T K, p Pa, rho, cp, mu, k of the saturated liquid (short of the critical point) */
} CoolantTable;

extern const CoolantTable coolant_water, coolant_methanol, coolant_dodecane;
