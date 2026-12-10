# src/lab/gas: compressible flow on an adaptive mesh

Up: [docs/lab/gas.md](../../../docs/lab/gas.md) (the model, its verification table, the scenario keys) ·
[src/lab/README.md](../README.md) · the nozzle work these files serve: GOALS.md G19 step 3 (its diagnosis and records are held back
from the public tree with that study)

| File | What it is | Lines |
|---|---|---|
| [gas.h](gas.h) | 2D planar and axisymmetric Euler on a block quadtree with cut-cell bodies: the spec (sides, bodies, regions, reservoir, ambient and its ramp, bleeds, the HLLE switch), the step, the measurements for nozzles, the output | 196 |
| [gas.c](gas.c) | its implementation | 1690 |
| [gas_scenario.c](gas_scenario.c), [gas_scenario.h](gas_scenario.h) | the scenario JSON that `build/labrun` reads into a spec | 360 |
| [gas_measure.c](gas_measure.c), [gas_measure.h](gas_measure.h) | time-averaged planes, body forces, the thrust by two routes, wall probes | 290 |
| [euler3d.h](euler3d.h), euler3d.c, euler3d_scenario.c | Euler in 3D around bodies (`tools/euler3dtest.c`) | 690 |
| [gas3d.h](gas3d.h), gas3d.c, gas3d_scenario.c, nozzle3d_scenario.c | the periodic 3D foundation and the 3D nozzle scenario | 270 |

Read first: `gas.h`, then `tools/gastest.c` (G1 to G12), the shortest complete uses.

## Two remedies of 2026-10-08, both chosen by the scenario

The diagnosis of V2 in GOALS.md G19 step 3 (the recompression on Sieder-Katzmann's 64.5 % plug at pressure ratio
19.28) found two faults of the numerics: the switch from HLLC to HLLE was suspected of firing in the sharp lip's centred
expansion fan, where it smears the jet's edge, and the zero-gradient outflow sides let the jet drain the ambient. Both
remedies are opt-in: a scenario that does not ask for them runs exactly as before, and `gastest` reproduces the recorded
numbers of G1 to G8 to the last printed digit.

**The HLLE switch limited to compressions** (`"run": {"hlle_switch": "compressions"}`; the default is `"jumps"`). HLLE
replaces HLLC on the faces across a pressure jump of more than 50 % between neighbouring cells, Quirk's carbuncle cure
(J. J. Quirk, Int. J. Numer. Meth. Fluids 18, 1994). With `compressions` a cell counts for the switch only where its gas
is compressed, by the sign of the velocity divergence from central differences (with v / r in axisymmetric runs): the
test that makes a jump detector a shock detector in hybrid schemes (FLASH's hybrid Riemann solver; D. S. Balsara and
D. S. Spicer, J. Comput. Phys. 149, 1999). Shocks keep HLLE; expansion fans keep HLLC.

**The ambient side** (`"boundaries": {"y_high": "ambient", ...}` with `"ambient": {"pressure_pa": ..., "density_kg_m3"
or "temperature_k": ..., "gamma": ...}`, a room at rest). Gas leaving subsonically leaves at the ambient's static
pressure with the interior's entropy, tangential velocity and outgoing Riemann invariant (the characteristic pressure
outlet); gas leaving supersonically takes the interior's state; gas entering comes from the room at its total pressure
and total density, normal to the side, through the same plenum relation as the reservoir side (the subsonic inlet).
These are the usual characteristic outlet and inlet of a finite-volume code (J. Blazek, Computational Fluid Dynamics:
Principles and Applications, 3rd ed., 2015, section 8.4). The outlet holds the pressure exactly, so it reflects sound
with the pressure inverted; it is not the partially non-reflecting outlet of Rudy and Strikwerda (J. Comput. Phys. 36,
1980) or Poinsot and Lele (J. Comput. Phys. 101, 1992). In use: it holds the far pressure, but in a small box it can send a
jet's starting transient back (in V2v's box, 1.26 R_E above the lip and 2 R_E past the plug's base, the gas beside the
lip swung between 0.87 and 1.12 of the ambient's pressure over 1.25 ms); keep such sides far from the jet, or average
only after the transient has left.

## Their checks (`tools/gastest.c`, criteria written before the first run; run 2026-10-08 on the shared laptop)

| Check | Criterion | Result |
|---|---|---|
| G1 to G8, `gastest compressions` | pass as written with the switch limited to compressions | all pass; G1 to G6 print the default's numbers (G6's pressure -0.06 % against -0.07 %), G7 mass 1.27e-12 planar and 1.9e-14 axisymmetric (default 1.27e-12 and 2.5e-14), G8 entropy 1.0222 of the normal shock's (default 1.0206) and stagnation temperature 0.9979 of T0 (default 1.0007) |
| G9, Mach 6 past a cylinder (R / 64 at the finest level), switch limited to compressions | stand-off within 5 % of Billig's 0.4395 R; second difference of p in y below 1 % in the shock layer, 3 cells behind the shock | 0.4493 R (+2.24 %); 9.26e-3. The first run FAILED the second part as measured (1.19e-2): its window started 3 cells behind the shock on the stagnation line in every row, 2.5 cells behind the curved shock where it peaked; amended to each row's own shock and run again (the record in the test's header) |
| G9 controls (`gastest controls`), no verdict | | the switch at every jump: 0.4501 R, 1.80e-2; HLLC alone: 0.4502 R, 6.26e-2; the shock symmetric to 3e-5 m in all three. This case raises no carbuncle even with HLLC alone, so it cannot show the cure at work; its second criterion reads the captured shock's row-to-row noise, largest for HLLC alone |
| G10, a box at rest with ambient sides | at rest to 1e-12 after 200 steps | 2.2e-16 planar and axisymmetric (with a body inside, for information, 2.8e-15 and 2.5e-9: the cut-cell scheme's own drift, N1 of `tools/nozzletest.c`) |
| G11, a duct from a reservoir (p0 = 1.3 pa) to an ambient side, from rest | Mach number at ten points within 0.1 % of the one-dimensional 0.62387 | 7.2e-7 off, planar and axisymmetric; the outlet's static pressure 1.000000 of the ambient's |
| G12, Quirk's odd-even decoupling: a Mach 6 shock down a channel, 512 x 16 cells, a 1e-6 density perturbation in one row | with the switch limited to compressions the shock stays planar within half a cell and the transverse velocity behind it below 1 % of the post-shock speed | spread 0.000 cells, transverse velocity 1.4e-5 of the post-shock speed: pass. Controls: the switch at every jump the same; HLLC alone decouples (spread 0.495 cells, transverse velocity 2.8e-2, the shock 0.85 cells ahead) |

On Linux (the surface node, 2026-10-29, the code of the merge onto 0.4.0, whose solver and test sources are the
branch's byte for byte; built with and without -march=native, the same numbers): G1 to G8 and G10 to G12 pass, G10
2.2e-16 and G11 7.17e-7 as above, G12 spread 0.000 cells and 1.44e-5; **G9 fails its second part**: stand-off 0.4500 R
(+2.39 %), odd-even indicator 1.48e-2 (limit 1e-2) at x 0.3617 m, y +0.0242 m, the shock symmetric to the digits
printed. The pass of record above was measured on the Mac, whose libm gives other bits (E1's hash differs between the
two machines too): the criterion passes on one platform and fails on the other, and stays open.

What the remedies did on the case that motivated them (V2v, the record in GOALS.md G19 step 3, held
back with the study): at level 1 V2v FAILED on all counts (2026-10-08): the start
of the recompression at x/R_E 1.428 (exact 1.288, allowance 0.05; the record's level-2 V2 run, zero-gradient sides and the
old switch, 1.506), the wall pressure from 1.30 to 1.85 R_E up to 51 % above the exact simple wave (mean +22 %), and the
ambient beside the lip between 0.9995 and 1.117 of pa in the averaging window (0.87 to 1.12 over the run). The likely
reason, inferred and not yet isolated by a run: the ambient side holds the pressure on the boundary exactly, so it
reflects the jet's starting transient back into this small box, where the zero-gradient sides let it out and then
drained the ambient instead. The same run with the old switch gives the same start (1.428) and wall
deviations within a per cent of these, so at level 1 the switch is not what delays the recompression.

## The ambient's ramp, 2026-10-10 (the pressure-ratio sweep of GOALS.md G19 step 11)

**The room in time** (`"ambient_ramp": {"time_s": [...], "pressure_pa": [...], "density_kg_m3": [...]}`, 2 to 16
knots, times increasing from 0, the first knot the ambient's own pressure and density; `GasSpec.nramp`, `ramp_t`,
`ramp_p`, `ramp_rho`). Up to the first knot the room behind the ambient sides is the `ambient`; between two knots its
pressure and its density each go log-linearly in time (p = p_k (p_k+1 / p_k)^f, f the fraction of the interval); after
the last knot it stays there; its gamma stays the ambient's and it stays at rest. A path of polytropic layers (density a
power of pressure in each, as the US Standard Atmosphere 1976's troposphere and its isothermal stratosphere) is followed
exactly by knots at the layers' edges. The boundary takes the room at each Runge-Kutta stage's time (the first stage at
t, the second at t + dt), and `gas_ambient_at` / `gas_ambient_now` read it back. With a ramp the measurements refer the
forces to the room of the moment: the thrusts subtract its pressure at every step and frame instead of
`measure.ambient_pressure_pa`, and the measurement file adds `"ambient_follows_ramp": true` and `"history_ambient_pa"`
(the pressure of each history line, to 17 digits). Without the key nothing changes, bit for bit (below).

Its checks (criteria in GOALS.md G19 step 11, 2026-10-10, written before the first run; run on the shared laptop,
its record held back with the study):

| Check | Criterion | Result |
|---|---|---|
| E1, off by default and bit for bit when off | the study's `rampcheck fingerprint` (a hash of the whole state after 300 steps of a small nozzle case with a reservoir, ambient sides met by a stream, a body and one level) equal before and after the change; the study's steady sea-level plug-nozzle scenario at level 0 for 0.1 ms gives the same files from `build/labrun` before and after | the same hash, ed77c4aefc88992a, before and after, with one and three threads; the .lab and measurement files byte for byte the same |
| E2, R1 to R3 of `rampcheck ramp` | the room read back from the solver equals the ambient or the knot exactly where it must and the log-linear formula within 1e-14 elsewhere; a box with ambient sides follows a ramp to 50 kPa (sides within 0.5 %, centre within 2 %, mean density within 1 % of the isentrope); the parser reads a valid ramp, is off without one and refuses five faulty ones | 1.8e-15 and 6.7e-16; sides 2.0e-4, centre 5.6e-3, density 1.1e-3; all refused, gas_create too |
| E3, a ramp inside a short run | the same level-0 run with the sweep's ramp from 0.05 ms: its history to 0.05 ms the plain run's digit for digit, its listed ambient the formula within 1e-12 | equal; the listed ambient equals the formula exactly |
| E4 | `make build/nozzletest` and `./build/nozzletest` print what they printed before | the same lines |
