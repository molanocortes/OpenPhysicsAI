/* SPDX-License-Identifier: Apache-2.0 */
/* A reduced-order melt-pool depth for laser tracks in a metal plate. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static const double pi = 3.14159265358979323846;

static double scaled_depth(double power, double speed, double radius, double enthalpy) {
    /* beta * L_th / A in Ye et al. (2019): thermal diffusivity cancels.
       radius is 2 sigma, or half the D4sigma diameter for a Gaussian beam. */
    const double incident_energy = power / (pi * enthalpy * speed * radius * radius);
    const double absorptivity = -0.7 * expm1(-0.66 * incident_energy);
    return 0.6 * radius * absorptivity * incident_energy;
}

int main(int argc, char **argv) {
    if (argc != 5) {
        fprintf(stderr, "usage: keyhole_scale power_W speed_m_s radius_m enthalpy_J_m3\n");
        return 2;
    }
    double value[4];
    for (int i = 0; i < 4; i++) {
        char *end;
        value[i] = strtod(argv[i + 1], &end);
        if (end == argv[i + 1] || *end != '\0' || !isfinite(value[i]) || value[i] <= 0.0) {
            fprintf(stderr, "keyhole_scale: all four arguments must be finite and positive\n");
            return 2;
        }
    }
    double depth = scaled_depth(value[0], value[1], value[2], value[3]);
    if (!isfinite(depth)) {
        fprintf(stderr, "keyhole_scale: the computed depth was nonfinite\n");
        return 2;
    }
    printf("%.12g\n", depth);
    return 0;
}
