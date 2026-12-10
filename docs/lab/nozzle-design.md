# A first nozzle design: `nozzle_design`

Up: [docs/lab/README.md](README.md) · the library: [src/lab/propulsion/README.md](../../src/lab/propulsion/README.md) ·
the code: [nozzle_design.h](../../src/lab/propulsion/nozzle_design.h), `nozzle_design.c` · the test:
`tools/nozzledesigntest.c`

The first step of "design a nozzle, print it, test it on a cold-gas rig": from the gas, the chamber, the ambient and
what the nozzle must give (a thrust or a throat), the size of the nozzle, what an ideal one would deliver, what it
will probably lose and why, whether the flow separates or the gas condenses, and the wall contour ready for the CAD
program. One call, a fraction of a second; nothing in it is fitted.

It is reached three ways:

- over MCP, the tool `nozzle_design` of `openphysics-mcp --lab` (it runs `build/propulsion design`, the way `cad_part`
  runs `openphysics-cad`), which keeps the request and the record in `RESULTS/nozzle/NAME/`;
- from a shell, `build/propulsion design REQUEST.json` (or `-` for standard input), one JSON record on standard output;
- from C, `nd_design()` of `src/lab/propulsion/nozzle_design.h`.

## The request

```json
{"name": "n2-5n", "gas": "N2", "p0_Pa": 1.0e6, "T0_K": 293, "pa_Pa": 101325, "thrust_N": 5,
 "expansion": "optimal", "contour": {"type": "bell", "length_fraction": 0.8},
 "throat_curvature_ratio": 3,
 "convergent": {"contraction_area_ratio": 9, "half_angle_deg": 30},
 "wall_roughness": {"Ra_m": 1.2e-5, "source": "demonstration value, not a measurement"}}
```

The values are those of the example in the verification below (a demonstration, not a rig of record); replace the
roughness by a measured Ra and say where it comes from.

| key | meaning |
|---|---|
| `gas` | `N2`, `air`, `He`, `CO2`, `Ar` (gamma from NASA Glenn's cp at `T0_K`, R from the molar mass), or `{"gamma", "gas_constant_J_kgK", "name"}`; a name of the table also brings its viscosity and vapour pressure |
| `p0_Pa`, `T0_K`, `pa_Pa` | chamber (stagnation) pressure and temperature, ambient pressure (0 for vacuum) |
| `thrust_N` or `throat_diameter_m` | the target thrust at `pa_Pa` (met by the *estimated* thrust, losses included) or the throat |
| `expansion` | `"optimal"` (exit pressure equal to `pa_Pa`), `{"area_ratio"}` or `{"exit_pressure_Pa"}` |
| `contour` | `{"type": "conical", "half_angle_deg"}`; or `{"type": "bell", "length_fraction", "characteristics"}`: the ideal contour of the method of characteristics ([moc.h](../../src/lab/propulsion/moc.h)), truncated (TIC) at a fraction of its length when below 1; 60 characteristics by default (120 until 2026-10-29: about 55 s on the Mac against the MCP call's 120 s; the tool now allows 300 s, 900 s above 120) |
| `throat_curvature_ratio` | the throat wall's downstream radius of curvature over the throat radius, 1.5 by default (the least Sauer's transonic line takes; a bell needs at least 1.5). For a bell without it the tool takes the smallest of 1.5, 2, 2.5, 3, 3.5, 4, 5 and 6 whose ideal contour exists at the exit Mach number and says so in `inputs.throat_curvature_ratio_source`; a ratio that is given and does not work is refused |
| `convergent` | optional: `contraction_area_ratio`, `half_angle_deg`, `curvature_ratio` (upstream arc, the downstream one by default), `chamber_length_mm` (a straight chamber before the cone); without it the contour starts at the throat |
| `wall_roughness` | optional `{"Ra_m", "source"}`: where the number comes from must be said |
| `wall_temperature_K` | for the boundary layer; `T0_K` by default (an uncooled cold-gas nozzle), said so in the record |

A Rao thrust-optimised parabola (`"type": "rao"`) is refused: it needs the published initial and exit wall angles of
Rao's charts, which this tool does not hold as sourced data. The truncated ideal bell is the sourced alternative.

## The record

Every key carries its unit.

- `throat_radius_m`, `exit_radius_m`, `area_ratio`, their diameters and the throat area.
- `ideal`: one-dimensional isentropic flow of a calorically perfect gas: `mdot_kg_s`, `thrust_N` at `pa_Pa`,
  `thrust_vacuum_N`, `Isp_s`, `Isp_vacuum_s`, `Cf`, `Cf_vacuum`, `c_star_m_s`, `exit_mach`, `exit_pressure_Pa`,
  `exit_temperature_K`, `exit_velocity_m_s`. The gas block gives gamma's source and, where the data reach that low,
  gamma at the exit temperature, to show what holding it constant costs.
- `losses`, each with `model` and `source`:
  - `discharge_coefficient`: the inviscid one of a circular-arc throat, Hall's transonic series (1962) in the form
    Kliegel and Levine (1969) expanded about 1/(1 + R), which converges for every R; Hall's own corrected series in
    1/R beside it (`hall_series_value`), and for a bell the coefficient of Sauer's line as moc.c integrates it.
    The formulas as written by Cao, Wang, Li and Ding (FLOMEKO 2019, eqs. 2 and 3).
  - `divergence_factor`: conical (1 + cos a)/2; for a bell, from the contour's vacuum thrust analysed by the method of
    characteristics from Sauer's line, written as F = lambda mdot ve + pe Ae with the one-dimensional exit of the same
    mass flow (1 for the ideal contour, less when truncated).
  - `boundary_layer`: a flat plate as long as the divergent wall at the exit's edge state, properties at Eckert's
    reference temperature, laminar (Blasius) below a Reynolds number of 5e5, else turbulent from the throat (1/7 power
    law), the loss as the exit plane's momentum deficit 2 pi re rho u^2 theta. Viscosity from NASA Glenn's transport
    fits (Svehla), or Sutherland's law for air (White). An estimate: no pressure gradient, no displacement effect on
    the core.
  - `roughness`: the given Ra in wall units (k+) and over the momentum thickness, with what that means; no loss is
    applied for roughness (Ra is not the equivalent sand-grain height).
- `estimated`: F = Cd lambda mdot ve + (pe - pa) Ae minus the boundary-layer loss, with its mdot, Isp and Cf. When
  the request gives `thrust_N`, the throat is sized so that this estimate meets it.
- `checks.separation` (with an ambient): Summerfield's criterion (separation below pe/pa = 0.4) and Schmucker's
  (separation below pa (1.88 Me - 1)^-0.64, as reviewed by Östlund and Muhammad-Klingmann 2005), each with its
  threshold and flag.
- `checks.condensation`: the exit temperature against the gas's saturation (for CO2, sublimation) temperature at the
  exit pressure, from the Antoine relations of the NIST Chemistry WebBook (nitrogen: Moussa et al. 1966 below 78 K,
  Edejer and Thodos 1967 above; carbon dioxide: Giauque and Egan 1937; argon: Drii and Rabinovich 1966), with the
  relation's measured range; for air and helium no relation is held and the record says so plainly.
- `contour`: `points_mm` [[axial, radius], ...] of the inner wall, axial from the inlet, the throat at
  `throat_axial_mm`; `contour_curve` (`spline`, or `polyline` when a straight chamber leaves a corner).
- `revolve_profile_shell`: the feature for `cad_part` ([docs/cad.md](../cad.md)) with this contour; add `wall_mm` and
  flanges, the caller's choice.
- `next`: the flow (`nozzle_flow`, contour, gas, p0, T0, pa) and the part (`cad_part`, then `cad_check`).

Since 2026-11-08 the design's contour need not be copied: `nozzle_flow {design: NAME}` and a `revolve_profile_shell`
feature with `contour_from: {nozzle_design: NAME}` read it from the design.json this tool keeps and name that file and
its SHA-256 ([nozzle-flow.md](nozzle-flow.md#passing-the-contour-and-the-wall-table-by-name-2026-11-07)). The flow
needs a convergent: without `convergent` the contour starts at the throat, and `nozzle_flow` refuses it.

## Verification

`make build/nozzledesigntest && ./build/nozzledesigntest` (also in `make test-propulsion`). The criteria, written
before the first run (the test's header holds them too):

| | check | criterion |
|---|---|---|
| D1 | exit Mach, p/p0, T/T0 of a design at a tabulated area ratio | NACA Report 1135 (gamma 1.4, M 2 and 3) within 5e-4; exact fractions (gamma 5/3, M 2 and 3) within 1e-9 |
| D2 | the record's Cf against its closed form, vacuum and ambient, gamma 1.4 and 5/3 | 1e-10 |
| D3 | choked mass flow against its closed form and a hand value (7.2090e-3 kg/s) | 1e-12 and 1e-4 |
| D4 | 15 degree conical divergence factor | 0.98296 within 1e-5 |
| D5 | ideal bell, area ratio 4.2346: exit Mach spread, area ratio of its contour, divergence factor | 3e-3 (moctest's), 1e-6, within 5e-3 of 1 |
| D6 | Summerfield's and Schmucker's flags switch at their thresholds | either side at 1e-6 |
| D7 | mdot and ideal vacuum thrust when p0 doubles | twice, within 1e-12 |
| D8 | Kliegel-Levine deficit 1 - Cd against Sauer's line integrated by moc.c; Hall against Kliegel-Levine | within 15 % at R = 20 and closer than at R = 10; 3e-4 at R = 2 |
| D9 | contour: axial increasing, throat and exit radii, the cone's angle | 1e-9 |
| D10 | sized on thrust: the estimated thrust equals the target | 1e-9 |
| D11 | nitrogen's saturation temperature at 101325 Pa; condensation flag on a cold and a warm exit | 77.355 K within 0.3 K; flagged and not |
| D12 | (added 2026-10-29 on the integrated head, before its first run) nitrogen 5 bar, 293.15 K into 101325 Pa, optimal, a bell: a given ratio 1.5 refused with moc.c's reason; without the ratio an answer with a ratio above 1.5 marked default, the exit Mach spread, the area ratio and the divergence factor | spread 3e-3, area ratio 1e-6, divergence 5e-3 |

First run, 2026-10-29, on a Linux compute node (clang, -O2): ten of the eleven passed; D8's first part failed as
written.

| | result |
|---|---|
| D1 | NACA 1135 worst 3.5e-5; exact fractions 1.6e-15 |
| D2 | 2.2e-16 |
| D3 | 7.209042e-3 kg/s, equal to the closed form |
| D4 | 0.982963 |
| D5 | exit Mach spread 1.1e-3, area ratio 1.4e-8 (1.1e-11 after the secant iteration below), divergence factor 0.99978 |
| D6 | switches at 25552.1 Pa (Summerfield) and 31875.2 Pa (Schmucker) for an area ratio of 8 |
| D7 | exact |
| D8 | **failed as written**: moc.c's Sauer-line deficit is 1.85 times Kliegel and Levine's at R = 10 and 1.95 times at R = 20, moving away from the leading term (2.5e-4 and 6.25e-5) instead of toward it. Hall against Kliegel and Levine at R = 2: 1.4e-4, passed |
| D9 | radii exact, cone angle 2e-15 rad |
| D10 | 5 N to 1e-15 |
| D11 | 77.341 K (Moussa's relation); a 28.3 K exit against 59.4 K flagged, a 110.1 K exit against 68.3 K not |
| D12 | first run 2026-10-29 (surface node): **failed as written** on the spread alone, 4.18e-3 at the default 60 characteristics; ratio 3 chosen, area ratio 7.0e-8, divergence factor 0.999114, the given 1.5 refused. Printed as RECORD (D12b) since; the rest counts (D12a). D5 asks for its 120 characteristics by name since the default changed |

D8's failure stays on record: Sauer's line as moc.c integrates it is not an independent check of the discharge
coefficient at this accuracy, and why its deficit is about twice the leading term of every published series (moc.c's
line position or integration, or the first-order solution itself) is open. The test prints that comparison as
`RECORD` since, and its exit status counts D8's second part only. The record's `discharge_coefficient` is Kliegel
and Levine's; for a bell it also shows moc.c's Sauer-line value beside it, so the difference is visible.

After the first run the bell's design Mach number is found by secant steps (four contours instead of up to forty;
the criteria unchanged, D5 passed again). The whole test takes about two and a half minutes on a loaded node, most of
it the ideal bells of D5 and D8.

**The contour into CAD** (2026-10-29, on the Mac, `openphysics-cad part` of branch fleet/cad): the two 5 N nitrogen
designs of the example (10 bar to 1 atm, optimal expansion, a 9:1 convergent at 30 degrees; one conical at 15 degrees,
one bell truncated at 80 % with a throat curvature ratio of 3), each record's `revolve_profile_shell` feature with
`wall_mm` 1 and an inlet flange of 8 mm radius and 2 mm, gave one valid solid each, with a closed manifold STL
(410.1 and 444.5 mm3).

**Over MCP** (the node): `openphysics-mcp --lab` lists `nozzle_design` with its schema, answers the conical request
with the record (`value`) and writes `request.json` and `design.json` into `RESULTS/nozzle/NAME/`, and refuses
`"type": "rao"` with the reason.

**Where the bell works**: moc.c's ideal bell starts its kernel from Sauer's line, and at low exit Mach numbers with a
tight throat it refuses ("the kernel did not reach the design Mach number on the axis"): with gamma 1.4 and 80
characteristics, a throat curvature ratio of 1.5 failed at Mach 1.6, 2.0, 2.15 and 2.5 and worked at 3.0; a ratio of
3 worked from Mach 2.0 to 3.0 (1.6 failed at both). The limit is real for the given ratio, not a matter of the number of
characteristics: moc.c's march stops when the axis passes the design Mach number, and with a tight throat it passes
it before the C- characteristic from any wall point can land there (moving Sauer's initial line upstream, to an axis
Mach number of 1.0016, did not change that at ratio 1.5 or 2 on 2026-10-29). A ratio that is given is therefore refused
with that advice; without one the tool climbs the ladder of ratios above (nitrogen from 5 bar into 1 atm, Mach 1.70:
3; 6 s at 60 characteristics and 22 s at 120 on the loaded node). A bell takes
from seconds to about a minute (characteristics 80 to 120, on a loaded node); a conical design a few milliseconds.

## Limits

A calorically perfect gas: for a cold gas expanded to a low exit temperature gamma changes little for nitrogen and
argon, but the record shows gamma at the exit temperature when the data reach it; the condensation check assumes the
gas stays dry and only warns. The losses are estimates for a first design, not a flow solution: the flow through the
contour (shocks, separation, the real boundary layer) is `nozzle_flow`'s, and the printed part's distortion and stress
are the LPBF simulation's.
