# Contract: the inherent-strain LPBF build (`lpbf_build_run`) and its results

Owner: the AM-process session (`src/mech/lpbf.[ch]`, `src/ctl/lpbf_build.[ch]`). Written before the implementation;
it changes only by addition or dated amendment. The **validation** criteria are not here: they were fixed in a
pre-registered protocol (A0-A4) that this session could not change. What follows are the solver's own acceptance
criteria (V1-V7), the mechanics, the refusals and the file layout.

**Amendment, 2026-09-27: the validation data removed.** The LPBF cantilever measurements this build was compared with,
the commercial simulator's calibrated strains, the protocol, the independent CalculiX model of the cantilever and every
result file computed on them were removed from the repository before publication, by the owner's decision. The named
strain sets (`strain_set`) were removed from the operation with them: the inherent strain is now always three typed
numbers with a provenance and a source, and a request that names a set is refused. Numbers below that came from the
removed data were taken out; our own results of that time stay as the record, and can no longer be rerun from here.

Related: [`validation/RESULT_FORMAT.md`](../../validation/RESULT_FORMAT.md) (the JSON every run writes),
[`Mech Sim/docs/lpbf_outlook.md`](../../Mech%20Sim/docs/lpbf_outlook.md) (why this method and not a melt pool),
[`print-results.md`](print-results.md) (the FFF print, which shares the result file).

## 1. The method, and the one point everything rests on

An LPBF part distorts because **every layer solidifies stress-free on an already deformed, already stressed body and
only then contracts**. A whole-part eigenstrain cannot produce that: a uniform eigenstrain in a homogeneous body
produces no bending, which is exactly what the CalculiX cross-check measured (-0.19 mm, a small deflection of the wrong sign).
So the build is stepped:

1. The part sits on the plate: every node at z = 0 is fixed in x, y and z.
2. Simulation layers of thickness `t_sim` are activated bottom to top by element centroid height. Powder carries
   overhangs, so a layer is activated whole; nothing waits for support (this is the difference from the FFF print).
3. **A layer is activated stress-free on the deformed part below it.** Its lower nodes are the nodes of the layer
   below and keep the displacement they already have; its new nodes are placed at their nominal position; it inherits
   no strain and no stress. In the incremental formulation used here this is exactly the statement that an element's
   stress integral starts at the increment in which it is activated: the element's reference configuration is the
   deformed configuration at its birth. `eps0` and `elem_scale` of the shared hex8 solver express it without any
   change to `src/fem/solid.c` — see §2, verified by V3.
4. The activated layer then receives the orthotropic inherent strain as an eigenstrain
   (`sigma = C : (eps - eps_inherent)`, the same statement CalculiX realises with `*EXPANSION, TYPE=ORTHO`), and the
   whole active part re-equilibrates in one linear solve.
5. After the last layer the **cut** removes the elements the wire crosses; the internal forces they carried are
   released onto the remaining structure, which re-equilibrates. The teeth stubs below the cut stay on the plate.
6. Reported: the tip deflection before the cut, after the cut, and the springback, as
   [`RESULT_FORMAT.md`](../../validation/RESULT_FORMAT.md) defines them (max `u_z` over the free-end face, +z up).

`mode: "whole_part"` activates and strains everything at once; it exists only as the cross-check against CalculiX
(V7) and is never mixed with a layer-by-layer number.

## 2. Why no change to the shared solver is needed

Each step solves for an **increment** `du`:

    K(active) du = f(eps_inherent of the elements strained in this step) + f(released internal forces)

with the accumulated displacement `u += du` and the accumulated stress `sigma_e += D (B du - eps0_e)`. An element
activated in step k contributes to `K` from step k on and accumulates stress from step k on; the displacement its
nodes already carry is in `u`, not in its stress. That is "born stress-free on a deformed base", and it needs only
what `SolidLoads.eps0` and `HexModel.elem_scale` already give. **No parameter was added to `src/fem/solid.h/.c`.**
V3 is the test that decides whether this is true: activating a layer must change nothing (V3a), and a stack whose
layers are each laid at their programmed height and then strained must end at one layer's contraction (V3b). An
implementation that inherits strain on activation fails both.

## 3. Inputs (all with units; provenance where a value is a choice)

| Input | Meaning |
|---|---|
| `body` | the meshed body that is built (one body, one material) |
| `build_orientation` | `X` or `Y`: the machine axis the part's long axis lay along. `Y` swaps `exx` and `eyy`, because the tensor is given in the machine frame and the mesh is always built with the part's long axis along model x |
| `layer_thickness_sim` | the simulation layer, which lumps many printed layers (30 um here) |
| `inherent_strain` | `{exx, eyy, ezz}` with `provenance` and `source`. Until 2026-09-27 a named `strain_set` was also accepted; it is now refused with `INVALID_PARAMS` |
| `cut` | `{height, kerf, provenance}`; every element whose z-extent intersects the kerf band, away from the solid block, is removed. Omit for no cut |
| `material` | `{youngs_modulus, poissons_ratio, provenance}`. For a body loaded only by an eigenstrain the displacement does not depend on the modulus at all; it is used for the stresses and reported |
| `mode` | `layer_by_layer` (default) or `whole_part` |
| `floating` | `with_layer` (default): every element is activated with its layer, as always. `defer` (2026-10-10, GOALS.md G19 step 9): an element is activated with its layer only if its piece, joined across faces through the active elements and its layer's own, reaches a node the plate holds; otherwise it waits and is activated, and given its inherent strain, with the first layer that joins it to the grounded part. A piece never joined is never activated: never born in `results.nvt` (`elem_birth` -1), counted with the islands the support removal takes away, absent from the cut, the tear-off, the 3-2-1 hold and the largest displacement. The summary's `results.floating` gives `elements_activated_late`, `most_layers_waited`, `elements_never_activated` and their indices (`never_activated_elements`, for probes that fall in them: `results_probe` reports the element, not whether it lives). Such pieces come from cells larger than half a thin wall; compare two element sizes |
| `numerics` | solver, tolerance, as in the FFF print |

## 4. Refusals (before any solve)

| Condition | Error |
|---|---|
| no inherent strain, or a strain without `provenance` | `PRECONDITION_FAILED` |
| the cut without `provenance` | `PRECONDITION_FAILED` |
| elastic constants without `provenance` | `PRECONDITION_FAILED` |
| the mesh is stale | `PRECONDITION_FAILED` |
| no element has a whole face on the build plate (z = 0) | `PRECONDITION_FAILED` |
| more than one body or material | `UNSUPPORTED` |
| the cut removes no element | `PRECONDITION_FAILED`, naming the kerf and the element size |

## 5. Results

`results.nvt` with one stored time per layer and one after the cut. **There is no temperature field**: the file is
written without `T`, loads without it, and the summary says `"temperature": "not modelled"`. Per stored time: `mech_u`
and `mech_vm`. Per element: `elem_birth` (as for the FFF print) and, new,

```c
int *elem_death;           /* nelems: first stored time at which the element no longer exists; -1 never */
unsigned char *elem_group; /* nelems: 0 part, 1 support, 2 plate; NULL = all part */
```

written behind their own header flags at format version 4, which still reads versions 1-3. A reader hides element `e`
at stored time `i` when `i < elem_birth[e]` or (`elem_death[e] >= 0` and `i >= elem_death[e]`).

## 6. Acceptance of the solver (V1-V7), fixed before the first run

| ID | Criterion | Tolerance |
|---|---|---|
| **V1** | one element, free, uniform eigenstrain: stress zero and displacement `eps . x` | stress <= 1e-9 of `E |eps|`; displacement exact to 1e-12 relative |
| **V2** | one element, every node fixed: `sigma = -C : eps` | 1e-12 relative |
| **V3a** | **strain-free activation**: activating a layer on the deformed part changes no displacement and no stress | exactly zero (the activated element enters the next solve with no load of its own) |
| **V3b** | a stack of N layers, each activated then strained by `eps`, ends with its top surface displaced by **one layer's contraction** `eps h`, whatever N, because every layer is laid at its programmed height | 1e-9 relative |
| **V4** | bilayer strip, eigenstrain in the top layer only: `kappa = 3 d_eps / (2 h)` (Timoshenko bimetal, the form the CalculiX reference re-derived) | <= 1 % |
| **V5** | layer-by-layer cantilever beam, N layers each strained in x on activation: `kappa = sum_{k=1}^{N-1} 6 eps k / ((k+1)^3 t)`, tip `kappa L^2 / 2`, taken as the largest `u_z` over the free-end face (the protocol's quantity). A contracting layer curls the free end **up**, the sign the measurements show | <= 3 % |
| **V6** | V5 with the element size halved **at the same simulation-layer thickness** (halving the layer thickness changes the physics, not the discretisation: the summed layer moments grow with the number of layers) | change <= 5 % (protocol A3) |
| **V7** | `whole_part` mode on the cantilever reproduces the CalculiX table (`ccx/README.md`) for the four strain sets at 1 mm | <= 5 % on `tip_uz_after_cut_mm` |

**Amendment, 2026-09-18, before the first cantilever run.** V3 was first written as "the stack ends at `N eps h` with
zero stress". Both halves were wrong, and the run that showed it is kept: (i) the top of the stack ends at `eps h`, not
`N eps h`, because a new layer's own nodes are placed at their programmed height - that is the recoater, and it is the
sharper test of the semantics; (ii) the stack is **not** stress-free: each layer is born on a base that has already
contracted laterally, so the lateral mismatch leaves stress (9.1e7 Pa in the first run). That stress is the mechanism
the method exists to capture, so the criterion now tests activation (V3a, exactly zero) and the programmed height (V3b)
separately. Measured: V3a 0.0 m and 0.0 Pa, V3b 7.0e-15 relative.

V7 is the cross-check that the geometry, the units, the cut and the element technology are the same as the independent
model's; it says nothing about whether the method is right, which is what the protocol's A0 tests.

**Amendment, 2026-09-18, after the first cantilever runs: where `cut.from_x` is measured from.** It was first
implemented as a coordinate in the build frame. The mesher centres a part in x and y, so for the 70 mm cantilever the
build frame runs from -35 mm to +35 mm and the documented value 10 mm (the solid block, measured along the part from
its fixed end, as the geometry file and the CalculiX model both use it) removed only the teeth beyond the middle of the
part. The part stayed attached to the plate over 35 mm of teeth and the springback came out two to four times too
small. `cut.from_x` is now measured **from the part's own minimum x**, which is frame independent and is the rule the
independent model used (`xc > block`). The numbers below, and every result file of that time, are from after this
correction; the ones quoted in the wave-2 interim notes are not.

| | before the correction | after |
|---|---|---|
| V7, `whole_part`, after the cut, against the CalculiX table | 15-18 % | 0.3-1.5 % |
| Calibrated-P17, orientation Y, layer by layer, after the cut | 1.062 mm | 3.600 mm |

## 7. Which frame the inherent strain is given in, and why (2026-09-18)

`build_orientation` swaps `exx` and `eyy` because the tensor is in the **machine frame** and the part is what rotates on
the plate. That is not an assumption; it is what the source of the calibrated strains stated (one orthotropic tensor
per strategy, fitted to both build orientations at once, in the machine's axes), and the alternative is ruled out:

- The controlled test: with the tensor kept in the scan frame instead, so that the axial strain stays `exx` whatever the
  orientation, the Y build comes out **bit identical to the X build** (Calibrated-P17 1.3326 mm, Calibrated-P05
  0.8993 mm, 1 mm elements). That convention predicts no orientation effect at all, while the measured deflections
  differed markedly between the orientations.

So the machine-frame convention is the one to keep, and the over-prediction in Y is not caused by the frame.

## 8. Fitting our own inherent strain (`lpbf_calibrate`, 2026-09-18)

A borrowed tensor belongs to the tool that produced it: to its element size, its layer thickness and its material law.
`lpbf_calibrate` fits ours, on the same layer-by-layer build every other run uses.

**What it fits.** `exx` and `eyy`, to the measured tip deflection after the cut in **both** build orientations at once,
at one fixed discretisation. `ezz` is held: two numbers cannot separate three components, and the calibration that
produced the reference tensors held it at the same value. The fit matches deflection only, so **it is not evidence
about stress**, and it absorbs every error of the model it was fitted with.

**How.** The model is linear in the inherent strain, so the residual is affine and a bounded secant (one
forward-difference Jacobian, then Broyden updates) reaches it in a single step. Each trial costs two builds, one per
orientation; the budget is an input and is reported with the whole iteration history.

**Criteria, fixed before the first fit:**

| ID | Criterion | Measured |
|---|---|---|
| **C1** | the fit reproduces what it was fitted to, within the requested tolerance | P17 and Rotation and Ot to 0.000 %, P05 to 0.227 % in Y (tolerance 1 %) |
| **C2** | rebuilding with the fitted tensor gives the fitted deflection again (the tensor, not the fitter, carries the answer) | flow test: 0.02000 mm against the 0.02 mm it was fitted to |
| **C3** | the fit converges inside its budget and reports the budget it used | 8 builds of 12 for every strategy |
| **C4** | a case the tensor was fitted on is never reported as a prediction of that case | the result file carries `fitted_on_this_case`, and the comparison script of the time printed such a row as a fit residual with no verdict |
| **C5** | the fitter is not the model: the operation refuses to fit with the whole-part model, refuses a measurement without a source and a provenance, and refuses a budget under four builds | all three refused, covered by `tools/lpbfflow.py` |

**What a fitted tensor may be used for.** Predicting a strategy it was not fitted on, at the discretisation it was
fitted at. The predictions of P14, P11 and P08 interpolate the tensors fitted on P17 and P05 linearly in hatch spacing;
that linearity is an assumption about the process, and it is written into every predicted result file.

## 9. Plasticity (J2 with isotropic linear hardening), criteria fixed before the code (2026-09-18)

**Why.** The borrowed strains are large in plane: held elastic in aluminium they give stresses more than twice the
yield of AlSi10Mg as built (near 230 MPa). An elastic solver carries that stress; the real part does not. The Y
over-prediction grows monotonically with `|eyy|` and grows again when the layers are refined, which is the signature of
a missing yield cap rather than of a discretisation error. Plasticity is therefore added, and the elastic result is
kept alongside it rather than replaced.

**Model.** Small-strain J2 (von Mises) with isotropic **linear** hardening: yield function `q - (sigma_y + H alpha)`,
associative flow, **radial return** at the eight Gauss points of the shared hex8, the equivalent plastic strain `alpha`
carried in the element state between layers and through the cut. The stress at the start of a step is the state; the
plastic strain itself is recoverable from it. Eigenstrain enters exactly as before, as a stress-free strain that the
trial stress subtracts.

**Solution of a step.** A **modified Newton** loop: the elastic stiffness is kept as the operator (it is the same
matrix the elastic build already assembles and factorises, so a plastic step costs one extra solve per iteration and
nothing extra to build), and the residual is `f_released - integral B^T (sigma - sigma_at_step_start)` with `sigma`
from the radial return of the eigenstrain-adjusted trial stress. The eigenstrain load is already in that stress
increment, not added a second time. **Convergence:** the residual norm over the free equations falls below `1e-8` of
the first residual of that step, or below `1e-9 N` absolute; the iteration count and the final residual are reported
per step, and a step that does not converge fails the job rather than returning a number.

**The elastic path stays bit-identical.** With no yield stress the step takes the same single linear solve it takes
today, on the same code path. The proof is that `mechtest` (247) and `tools/lpbfflow.py` (82) pass unchanged.

**Criteria, fixed before the first plastic run:**

| ID | Criterion | Tolerance |
|---|---|---|
| **P1** | uniaxial bar stretched past yield, elastic-perfectly-plastic (`H = 0`) and linear hardening (`H > 0`): the stress follows `sigma = E eps` then `sigma = sigma_y + H_eff (eps - eps_y)` with `H_eff = E H / (E + H)` | 1e-9 relative |
| **P2** | the same bar unloaded after yielding: the stress returns elastically and the residual strain is `eps_max - sigma_max / E` | 1e-9 relative |
| **P3** | rectangular beam in bending, elastic-perfectly-plastic: the fully plastic moment is `1.5` times the first-yield moment | <= 2 % on a fine mesh |
| **P4** | a bar held between fixed ends and given an eigenstrain past yield: the stress is capped at exactly `sigma_y` (and at `sigma_y + H alpha` with hardening) | 1e-9 relative |
| **P5** | the elastic verification set V1 to V8 is unchanged, number for number, with no yield stress given | exactly as recorded in section 6 |

**Scope.** Rate independent, isothermal, small strain, no kinematic hardening and therefore no Bauschinger effect, no
damage, no creep. A yield stress is a **material property with a provenance**, never a fitting parameter: the fit of
section 8 keeps fitting the inherent strain only.

**Amendment, 2026-09-18, on accelerating the Newton loop.** The modified Newton converges linearly here: on the
cantilever it halves the residual per iteration and needs about thirty iterations a layer, which is thirty-five times
the cost of the elastic build. Aitken relaxation was tried, since the rate is so clean that two successive corrections
predict the limit. It cut the iteration count, and it **converged to the wrong state**: the fully plastic moment of P3
came out at 1.5885 N m instead of 2.0673, a ratio of 1.15 instead of 1.50. The reason is in the criterion itself. P3
sits at the limit load of a perfectly plastic section, where the solution is not unique and the path the iteration
takes decides which state it lands in; an extrapolation that is valid for a contraction is not valid there. The
acceleration was removed and the plain modified Newton kept. This is why P3 is in the set: it is the one criterion
that could tell the difference.

**What plasticity costs, measured.** Calibrated-P17 in Y at 1 mm elements and 1 mm layers: elastic 2.9 s, plastic
102.5 s, 297 Newton iterations over ten steps, peak equivalent plastic strain 0.0254. The production sets with
plasticity are therefore run at 1 mm, against the elastic runs at the same discretisation, so that the only difference
between the two tables is the material law.

**Amendment, 2026-09-18, on the convergence criterion of a plastic step.** Section 9 fixed it at `1e-8` relative
before any plastic run existed. Measured on Calibrated-P17 in Y at 1 mm, that costs 297 Newton iterations and 99.6 s,
and the criterion is met only just: Calibrated-P05 in Y, which yields most, reaches 9.9e-8 after sixty iterations and
fails. What the tolerance is worth was then measured rather than argued:

| tolerance | tip after the cut | against 1e-8 | iterations | seconds |
|---|---|---|---|---|
| 1e-8 | 3.4818 mm | - | 297 | 99.6 |
| **1e-6** | 3.4815 mm | **-0.009 %** | 185 | 61.4 |
| 1e-5 | 3.4800 mm | -0.05 % | 135 | 44.5 |

The default is therefore **1e-6**, three orders of magnitude below the tightest tolerance in the protocol (A3, 5 %) and
below the difference between any two discretisations we can afford. 1e-8 remains available and is what the
verification cases P1 to P4 use, where the answer is a closed form and there is no reason to accept less.

## 10. Independent review by the architect (2026-09-19)

Read line by line: `src/mech/lpbf.c` (activation, the increment step, the plastic step, the release on removal) and
`src/ctl/lpbf_build.c` (layer assignment, the cut, support removal, the 3-2-1 hold). Findings, each checked against the
code rather than the tests:

1. **Strain-free activation is exact for the physics it claims.** An element is assembled on the nominal mesh, and its
   stress is accumulated only from increments after its birth. Its bottom nodes carry the displacement of the deformed
   layer below and its top nodes carry none, so the stress-free reference shape is "flat top at the programmed height
   on a deformed base", which is what a recoater produces. Small-strain, so the sub-millimetre change of node positions
   is neglected consistently.
2. **The release on removal has the right sign.** Removing an element whose internal force was f_e leaves the rest
   out of equilibrium by exactly +f_e; `lpbf_remove` adds f_e to the next step's load. V8 (a restrained bar with its
   middle element removed relaxes to zero stress) is the right test of this and it passes.
3. **The plastic step is a correct modified Newton on the elastic operator.** Iteration zero equals the elastic step
   (the eigenstrain enters through the trial stress, so the first residual is force + f(eps0)); the stress is returned
   radially from the converged state at the start of the step with the trial computed from the whole increment, which
   is the standard implicit integration of J2 with linear isotropic hardening; the equivalent plastic strain is carried
   at the Gauss points across layers and through the cut.
4. **Homogenised supports are scaled consistently:** stiffness, eigenstrain force, stress, yield stress and hardening
   all carry the same fraction, in both the elastic path (through `elem_scale` of the shared solver) and the plastic
   path (explicitly in `element_stress`).
5. **One assumption the contract did not state, now stated:** support elements receive the same inherent strain as
   the part in the layer they belong to. That is a modelling choice (a printed lattice does shrink), not a fact from
   any source, and its effect on the on-plate maximum has not been separated from the stiffness fraction's.
6. **Not reviewed:** `lpbf_calibrate.c` beyond its use of `lpbf_build_once`; the adaptive mesh and the support rule
   now being written on branch am-process.

Conclusion: the headline result of that time (the held-out predictions on the measurements removed since) rests on a
formulation that does what its contract says. The remaining uncertainty is in the inputs (cut height, kerf, the layer size the strains belong to),
not in the mechanics.

## 11. The support rule (wave 5, 2026-09-19)

**What is known of the parameters.** No published default was found for the critical surface angle, for a support
wall's thickness or for a homogenised support stiffness, so every one of them is an input here and is assumed when
absent. A support lattice's stiffness is its solid's scaled by its volume fraction.

**What is built.** A downward voxel face gets support only where a face of the STL flatter than the critical angle,
measured from the horizontal, lies over it (within one and a half voxels in height); and only when the voxel column
below it reaches the plate through empty space. A column that would stand on the part gets none: that is what the
inside of a closed channel is, a cavity whose floor is part, so the rule places no support in channels without a
separate cavity search. The critical angle is **45 degrees, assumed** (the common convention), and the lattice keeps its
**0.3 stiffness fraction, assumed** (no published value was found). Supports
are removed after the cut as element death, as before. The wave-4 rule stays available as `rule: every_column`, so its
results can be reproduced.

**Verified** (`tools/lpbfflow.py`): a box on the plate gets none; the bridge gets exactly the 96 cells under its span; a
block with a 4 x 4 mm channel through it gets none inside (the wave-4 rule put 256 there); a part leaning 60 degrees
from the vertical, whose overhanging face is 30 degrees from the horizontal, gets 800; one leaning 30 degrees, whose
face is 60 degrees from the horizontal, gets none.

**On the cylinder head**, uniform voxels: supports are 13.2 per cent of the elements at 2 mm (48 002 of 364 725) and 14.0
per cent at 4 mm (6 675 of 47 569), against 39.6 per cent with the wave-4 rule (26 834 of 67 728 at 4 mm).

**The sensitivity `rule: overhang_all`** keeps the angle filter but supports every such face down to the plate or to
the part below it, channels included. It exists only to separate the two halves of the rule; it is not the rule. On
the channel block it puts 256 elements, like the wave-4 rule. An angle that is not given is reported as assumed (the
request schema no longer fills in 45 degrees, which had made it read as given).

**What the rule does to the cylinder head** (4 mm, elastic, Rot as the report states it, supports at 0.3, measured on
2026-09-19; the run records were removed with the part on 2026-09-27, see the amendment at the end of this section):

| rule | support elements | on the plate, max | separated, max | valve seats, mean of 16 | wall | peak memory |
|---|---|---|---|---|---|---|
| every_column (wave 4) | 26 834 | 0.732 mm | 1.318 mm | 0.207 mm | 505 to 813 s | not recorded |
| overhang_all (sensitivity) | 19 863 | 0.743 mm | 1.161 mm | 0.190 mm | 356 s | 568 MB |
| **overhang (the rule)** | **6 675** | **1.757 mm** | 1.622 mm | 0.150 mm | 566 s | 544 MB |

The angle filter alone changes almost nothing (0.732 to 0.743 mm). Leaving channels unsupported is what moves the
maximum, and it moves it through one feature: a thin horizontal shelf on the outer wall (model y = 58 mm, z = 96 to
100 mm), over open air down to a flange 40 mm below. Its column lands on the part, so the rule, as the owner phrased it
("none inside closed internal channels, cavity not open to the plate"), treats it like a channel ceiling and leaves it
unsupported, and it curls up by 1.76 mm. Only 66 of 55 158 part nodes move more than 1 mm. The rest of the part moves
less than before: the valve seats drop to 0.150 mm. The new maximum is a different place on the part, reached by a
classification the rule cannot make. A 3-D
flood fill does not separate the cases either: at 4 mm, 3 299 of the downward faces standing on the part lie in
cavities open to the outside through the ports and only 12 in enclosed ones, so "closed" cannot be read off the
voxels. Telling a port ceiling from an external shelf needs either the support set-up of the build being modelled or
a rule the owner states (for example: part-to-part supports allowed outside the port volumes).

**Amendment, 2026-09-27: the cylinder head removed.** The part and its run records were removed from the repository
for copyright, by the owner's decision. The numbers on the head in this section stay as the record of the runs of
2026-09-19; they can no longer be rerun from this repository.

## 13. Numerical amendments, 2026-10-03

These criteria are fixed before the new checks run. They verify the inherent-strain mechanics; they do not add
a resolved laser, melt-pool flow or thermal cycle to this reduced-order process model.

- V8: for a fully restrained unit hex receiving the same eigenstrain in two increments, the final plate nodal reaction
  is twice the one-increment reaction to 1e-10 relative and equals the closed-form face traction. A following zero-strain
  equilibration preserves it to the same tolerance. Reactions must represent accumulated stress, rather than only the
  last elastic increment; plastic and elastic runs share that definition.
- V9: on a bent two-layer specimen the reported element von Mises equals the mean of the eight Gauss-point von Mises
  values within 1e-12 relative. Uniform stress is unchanged. This scalar is an element mean, not the maximum of the
  integration-point stress and not a guarantee of mesh convergence.
- V10: a freely contracting unit hex on 3-2-1 isostatic constraints, with isotropic eigenstrain -0.001, reports the
  last elastic solve's equilibrium error below 1e-9. That diagnostic retains the solid solver's eigenstrain-load
  normalisation; dividing by the nearly zero final stress would incorrectly amplify harmless roundoff.
- V11, fixed before its first run: the same freely contracting hex, with J2 enabled at E = 100 GPa, nu = 0.3 and
  yield stress = 250 MPa, has affine displacement `u = -0.001 (x - x_anchor)` within 1e-10 relative, stress magnitude
  below 1e-10 of `E * 0.001`, zero plastic strain and a last nonlinear equilibrium error below 1e-9. The existing
  P1/P2 perfect-plastic and hardening bar load/unload checks additionally require that error below 1e-6 after every
  accepted increment, without changing their stress, plastic-strain or Newton convergence criteria. A fresh unloaded
  J2 hex must report zero residual.

The elastic diagnostic is the shared solid solver's recovered free-equation residual norm divided by the sum of
the applied nodal load norm, individual prescribed-DOF reaction norm and assembled free RHS norm (which includes
eigenstrain). The J2 diagnostic uses the accepted nonlinear free residual of the last step, divided by the sum of
the reduced applied/release nodal load norm, individual prescribed-DOF **incremental** reaction norm and first
nonlinear free residual norm (the returned-stress predictor with the step's eigenstrain). Both loads and increment
internal forces transfer hanging-node shares to their active masters before the force scale is evaluated. It is
not the residual of the last inner linear correction, nor a ratio to the almost-zero final total stress. Both
diagnostics are dimensionless when their force scale is nonzero; with zero scale they retain the absolute residual
in N. Zero load and zero residual therefore report zero. This reporting amendment does not change any Newton
threshold, accepted stress, reaction or displacement.

Before the reporting fix, V11 failed at 0.854 nonlinear equilibrium error despite a 1.95e-15 affine displacement
error, 2.63e-15 stress/(E eps) and exactly zero plastic strain: 43 printing checks passed, one failed. The criterion
and Newton thresholds were retained. After the fix, 44 printing checks passed: the free J2 residual was 6.06e-16,
with those physical errors unchanged; the largest load/unload residuals were 4.49e-12 for perfect plasticity and
3.31e-12 with hardening. The printed P1/P2/P4, P3, cut and layer-built cantilever physical results were identical
before and after this diagnostic-only change. The full MCP LPBF workflow passed 239/239 checks, including export
of the different elastic and nonlinear diagnostic definitions and their zero-scale units.

## 12. A cut that frees a part standing on supports (wave 5, 2026-09-19)

When the cut runs through the whole section of a part that stands on supports, the part above it is free the moment
the kerf is gone. The kerf, the stub below it (an island once the kerf is removed) and the supports are then removed
in one step, and the part is held 3-2-1 on its lowest plane like a part whose supports were removed; cutting first
would leave it floating for one solve. The result says so (`cut.with_supports`). First used by a specimen study
(cut 4 mm above the plate, 1 mm into a part built 3 mm above it) that was removed on 2026-09-27.

## 13. The method's measured record in the scope (GOALS.md G20 step 6, 2026-10-08)

`scope.compared_with_measurement` stays false: it is a statement about the run. Beside it, `scope.measured_accuracy`
states how the method did against a published build, measured blind in GOALS.md G20 step 3: NIST AM-Bench's 2022
IN718 bridge, its six ridges' deflection after the cut, predicted with one isotropic inherent strain fitted on the 2018
IN625 bridge's free-end ridge; the shape along the part right (ridges 3 to 6 measured 1.20 to 1.43 times the
prediction), `median_absolute_error` 0.294, `criteria_met` false, with its two `datasets` and its `record`. `short` is
the clause the app's print inspector shows. `tools/lpbfflow.py` checks the object; the driver that produced the
record is `tools/g20_bridge.py`.

## 14. The release on an adaptive mesh (2026-10-09)

**The fault, as found.** A private design study (GOALS.md G19 step 9) built a nozzle's spike on block supports 3
mm tall, cut 1.5 mm above the plate (kerf 0.3 mm) and freed together with its supports (section 12), the part then
held 3-2-1. On a uniform 1.5 mm mesh the release is clean: the forces the removed elements exert on the part
(`supports.tear_off.resultant_n`) sum to (-4.1e-6, -1.1e-7, 2.3e-6) N, the hold points carry 1.1e-5 N
(`largest_plate_reaction_n`) and the peak stress after the cut is 629 MPa. On the adaptive mesh (1.5 mm at the surface,
up to 4 mm inside) the same build reports a resultant of (584, 951, 3436) N, 5 281 N at the holds and 4 966 MPa; at 1.0
mm (up to 4 mm) (1074, 1038, 3016) N, 3 385 N and 6 670 MPa; at 2.0 mm the holds read 1.8e-5 N but the resultant is
still (434, 415, 806) N. Records: the study's own distortion records (adaptive at 1.5 mm, uniform at 1.5 mm, adaptive at 2 mm and the first readings at 1 mm), kept private with the study. A freed part held statically determinately carries
nothing at its holds, so the release loses or misplaces forces where the adaptive mesh constrains a hanging node to its
masters.

**What the hanging-node constraints carry, and what that implies.** A hanging node carries no equation: in each step's
equilibrium the force its elements exert on it goes on, through the constraint, to its masters (the corners of the
coarse element that owns the constraint). A constraint is therefore a component of the structure like an element: it
carries a force T, which acts as -T on its node and +w T on each master (w its weights, summing to one). Removing
elements also ends every constraint whose coarse owner is removed or whose node no remaining element uses, and the load
the rest then receives is the internal forces of the removed elements **plus** the forces of the constraints that end
with them. The fix of 2026-09-19 ([adaptive-mesh.md](adaptive-mesh.md)) is the special case of a node no element uses
any more (its released force goes to its masters, which is exactly -T + w T for that constraint). It does not cover a
constraint owned by a removed coarse support whose node the part keeps using: a fine part element standing on a coarse
support element, which the adaptive mesh makes wherever the part is thin above wide supports. Those forces were never
released; where a master is used by supports only, they do not even balance, and the freed part pushes on its holds.
The interface tear-off (supports.md section 3) is affected the same way and more: it summed only at the nodes the
leaving elements share with the part, so it also missed the forces that reach the part through the constraints of its
own coarse elements standing on fine supports.

**V12, criteria fixed before the first run.** The case (`tools/mechtest.c`, run by `make test-fast` and `make
test-printing`): a stepped part on supports at 1 mm voxels and 1 mm layers, E = 70 GPa, nu = 0.33, the inherent strain
exx = eyy = -2.5e-3, ezz = 0 in every layer of part and supports, elastic, direct solver. The part: a base 12 x 12 x 4 mm
whose underside is 2 mm above the plate (x 0 to 12, z 2 to 6 mm), a wing 7 x 12 x 2 mm at its side (x 12 to 19, z 4 to
6 mm) and a raised wing 9 x 12 x 2 mm beyond it (x 19 to 28, z 5 to 7 mm), all 12 mm wide in y. Supports under every
column of the part down to the plate, homogeneous at 0.3 of the solid's stiffness; the cut through them at 1.5 mm with a
kerf of 0.3 mm crosses the layer from 1 to 2 mm, which is the cut band and never coarsens. The build layer by layer, then
the kerf, the stubs below it and the supports leave in one step and the part is held 3-2-1 at three corners of its
lowest plane, the same three nodes on both meshes: (0, 0, 2) mm in x, y and z, (12, 0, 2) mm in y and z, (0, 12, 2) mm in
z. Two meshes: the uniform voxels, and their adaptive coarsening (`hexmesh_coarsen_xy`) up to 2 mm with the default fine
band of two voxels. The force scale `F_rel` is the largest nodal force the removed elements exerted through their stress
just before removal (the norm at a node of their summed internal forces), computed by the test from the stresses.

| ID | Criterion | Tolerance |
|---|---|---|
| **V12a** | the case contains the configurations at issue, counted on the adaptive mesh among the constraints in force before removal: (i) owned by a part element, its node used by removed elements only (the fix of 2026-09-19); (ii) owned by a removed element, its node still used by the part and held by no remaining owner; (iii) of (ii), with a master that only removed elements use | at least one of each |
| **V12b** | equilibrium of what stays: after the release, the largest out-of-balance nodal force of the accumulated stress at the free nodes, hanging-node shares carried to their masters through the constraints in force, computed by the test from the stresses | <= 1e-9 of `F_rel`, both meshes |
| **V12c** | the holds carry nothing: the largest reaction at the three hold points after the release (`lpbf_plate_reaction`) | <= 1e-9 of `F_rel`, both meshes |
| **V12d** | the released forces balance (supports.md S9): the forces the leaving elements, and the constraints that end with them, exert on the part (`lpbf_element_forces`, summed over the part's nodes) | resultant <= 1e-9 of their largest nodal value, both meshes |
| **V12e** | the adaptive mesh agrees with the uniform one after the release: at every node of the part on the adaptive mesh, the displacement against the uniform mesh's at the same point; and the largest displacement of the part | <= 5 % of the uniform mesh's largest displacement after the release; the largest within 2 % |
| **V12f** | a conforming mesh is solved exactly as before: the uniform mesh's numbers of V12 identical, digit for digit as printed, before and after the change; V1 to V11, P1 to P5 and M1 to M5 in `mechtest`, and `tools/lpbfflow.py`, pass as before | identical |

Through the operation (`tools/lpbfflow.py`, run by `make test-printing` and `make test`), the same stepped part as an
STL, placed 2 mm above the plate, block supports by the overhang rule (removed), the cut at 1.5 mm with a kerf of 0.3 mm
removed with them, the direct solver, built on the uniform mesh and with `adaptive_mesh.max_element_size` 2 mm: the
adaptive mesh has hanging nodes; on both, `tear_off.resultant_n` and `largest_plate_reaction_n` are at most 1e-6 of
`tear_off.largest_nodal_force_n` (the tolerance S9 already states); and
`max_displacement_after_support_removal_mm` agrees with the uniform build's within 5 % (the operation chooses its own
three hold points on each mesh, so this one is looser than V12e). The wide slab of the existing flow check (adaptive up
to 8 mm, supports removed after the build) gets the same two balance checks.

**Amendment, 2026-10-09, after the first runs of V12 and before the next: which constraints leave, and which nodes are
the part's.** The first fix released every constraint in force that ended with the removal, including those owned by a
part element whose node only removed elements had used (a coarse part element over fine supports). It passed V12
(below), but it moved those forces from the hanging nodes on the part's face to the coarse element's corners, so the
tear-off's largest nodal force on the adaptive mesh came out 404.5 N against 149.8 N on the uniform mesh: a coarse corner
gathers the share of the nine nodes of its face. The rule is now the one the contract's activation rule implies: **a
constraint belongs to its coarse owner and leaves with it.** The rest receives the internal forces of the removed
elements and the forces their constraints carried (unless the node stays tied to the same masters by a remaining owner).
A constraint whose owner stays but whose node is no longer used stays with the part and carries what the removed
elements left on its node to its masters, which is the fix of 2026-09-19. For the solver the load is the same either
way; for the tear-off the forces now sit at the interface nodes, as on a uniform mesh. A hanging node on a coarse part
element's face moves with that element, so it is one of **the part's nodes** in V12d and in the tear-off of
`lpbf_build_run`: both now sum over the corners of the part's elements and the hanging nodes its coarse elements own (the
first run summed over the corners only). The criteria and tolerances are unchanged. The run of the code before the fix is
repeated with this node set and reported beside the first.
**What changed in the code.** `src/mech/lpbf.c`: one rule for the constraints in force (`hanging_pick`; `step()` builds
the same table from it, entry for entry); `constraint_release` reads, off the last equilibrium, the force each
constraint in force carried (the elements' forces pushed through the constraints, in passes, so that a master that hangs
passes on what reached it) and releases -T on the node and +w T on each master for every constraint whose coarse owner
is removed, unless a remaining owner ties the node to the same masters; `lpbf_remove` adds that to the removed elements'
internal forces, and `lpbf_element_forces` returns exactly what `lpbf_remove` releases, summed in the same order (it now
returns false when memory runs out). On a mesh without hanging nodes none of it runs. `src/ctl/lpbf_build.c`: the
tear-off sums over the part's nodes, the hanging nodes its coarse elements own included, wherever something leaving acts
(on a conforming mesh exactly the nodes it summed before), and the result's `tear_off.definition` says so.

**Results, 2026-10-09.** V12 ran first on the code as it was (commit 8d46f6f, the criteria's), then on the fixes; with
the amended node set it ran again on the code before the fix (built apart, from that commit's `src/mech/lpbf.c`) and on
the final fix.

| ID | Before the fix | After the fix | Verdict |
|---|---|---|---|
| V12a | in force before removal: 55 of the part's constraints on nodes only removed elements use, 78 of removed elements on nodes the part keeps, 9 of those with a master only removed elements use (1 812 adaptive elements against 2 124 uniform, 568 hanging-node entries) | the same mesh | pass |
| V12b | adaptive: 121.3 N out of balance after the release, 0.53 of `F_rel` (229.4 N); uniform: 2.4e-11 N | adaptive: 4.1e-11 N, 1.8e-13 of `F_rel`; uniform unchanged | fail, then pass |
| V12c | adaptive: 138.4 N at the holds, 0.60 of `F_rel`; uniform: 1.4e-10 N | adaptive: 8.4e-11 N, 3.7e-13 of `F_rel` | fail, then pass |
| V12d | adaptive: resultant (-1 268, 0, 3 657) N against a largest nodal force of 149.2 N over the corners only, (185, 0, 93) N over the amended node set (1.4 times the largest); uniform: 4.2e-11 N of 149.8 N | adaptive: 4.3e-11 N of 149.2 N (2.9e-13) | fail, then pass |
| V12e | the field 32.6 % of the uniform mesh's largest displacement apart, the largest +24.6 % (before the release the two meshes differ by 0.63 %) | 0.85 % and -0.01 % | fail, then pass |
| V12f | | the uniform mesh's line identical digit for digit in all four runs; every other line of `mechtest --printing` identical but one wall-clock time; `mechtest` 302 passed, 0 failed; `tools/lpbfflow.py` 267 passed, 0 failed | pass |

The first fix (every constraint that ended released, see the amendment above) gave the same V12b, V12c and V12e to
rounding (4.3e-11 N, 8.5e-11 N, 0.85 %), and the tear-off's largest nodal force 404.5 N; the final rule gives 149.2 N.

Through the operation (`tools/lpbfflow.py`), on the engine built from the code before the fix and on the fix: the
stepped part on the adaptive mesh (568 hanging nodes) released 3 680 N of tear-off resultant against a largest nodal
force of 156.2 N and left 103.1 N at its holds, its largest displacement after removal 0.2100 mm against 0.2338 mm
uniform (-10.2 %, the 5 % check failed); after the fix 3.6e-11 N and 4.0e-10 N, and 0.23375 mm against 0.23378 mm
(-0.01 %). Its uniform build is unchanged (resultant 1.7e-11 N, holds 5.2e-10 N). The wide slab on its adaptive mesh
(up to 8 mm, the iterative solver at 1e-10) released 5 200 N of tear-off resultant against a largest nodal force of
200.0 N before, 6.5e-6 N after; its holds read 3.4e-6 N both times, to every digit printed: none of its constraints leaves with
a support while the part keeps its node, and its release was already right. Its largest nodal force is the same before
and after (200.0 N against 114.2 N uniform): coarse supports under coarse part elements share their corners, and a
coarse corner carries more than a fine one.

Two further runs, outside the suites and not criteria: the V12 case with J2 plasticity (yield 150 MPa, no hardening,
Newton tolerance 1e-8; a copy of the case in a scratch program) leaves 6.0e-4 N at the holds on the adaptive mesh and
4.0e-4 N on the uniform one, of `F_rel` 133 N, the Newton tolerance's level on both; and V12 built on a merge of this
branch with `improve/platform`, whose solver eliminates the hanging nodes through its constraint map (G22 item 2, the
solver of the study's runs), passes with the same numbers to every digit printed. The fast tier (`make test-fast`'s
52 commands, run one by one from a script so that one failure would not hide the rest, detached with a log): all 52
passed, in 27 min 6 s on the shared laptop.

**What it means for results already made.** On `app/integrated` no record was made on an adaptive mesh. A build without
supports, or whose supports never coarsen under the part, has no constraint that leaves with a removed element and is
unchanged: the adaptive block of `tools/lpbfflow.py`, and the cut cantilever of M4 (whose runs went with the validation
data on 2026-09-27). The wide slab's release came out identical to every digit printed; only its tear-off changed. On
the study's branch every adaptive distortion record carries the fault in its separated state or in its tear-off:
the spike at 1.5 mm (Miki and Ma: 5 281 and 7 190 N at the holds) and at 1.0 mm (first readings, 3 385 N), whose
separated states are wrong; and the spike at 2.0 mm (Miki and Lee), whose holds read 1.8e-5 and 1.4e-5 N but whose
tear-off resultants are 1 005 and 804 N, and whose separated state may still hold a part of the fault that balances and
so shows at no hold (a coarse support under fine part elements whose masters the part keeps). Any adaptive build with
supports removed is to be run again after this change before it is read.

## 15. Any part, not only cantilevers: inputs it already has, honest outputs (2026-10-29)

Why. A dogfood run on a revolved nozzle (IN718, `in718_lpbf` assigned to the body) found that the build ignored the
assigned material and wanted the elastic constants typed again; that it wanted an inherent strain no library supplied;
that it reported a cantilever's `tip_uz` for a part that has no tip; that `results_query` said "no element activation"
and "conduction solution" about a build that activates elements and has no temperature; that nothing warned when the
peak von Mises before the cut (756 MPa) exceeded the yield strength (683.5 MPa); that only a nodal von Mises was
stored, with no tensor, no principal stresses and no plastic strain; and that the summary said `plasticity: false` and
`supports_modelled: false` whatever the run did. This section is the contract for the fix. Its criteria were written
before the first line of the change and are not amended silently.

### 15.1 What changes

1. **The assigned material.** The body's material (`material_assign`) gives E and nu at 20 degC when the request has
   no `material`; its id, status and source go into the result. An inline `material` is still allowed: when it agrees
   with the assigned one (E within 1e-6 relative, nu within 1e-6) it is used; when it disagrees the build is refused
   with both values named. `plasticity` without `yield_strength` takes the material's `yield_strength_pa` and
   `hardening_modulus_pa` with their own provenance and source, and is refused when the material states none.
2. **An inherent-strain library**, `src/ctl/lpbf_strains.json`, embedded in the binaries. Only values with a source:
   the repository's own fits against public measurements (NIST AM-Bench), each with its dataset, the quantity fitted,
   the model settings it was fitted with and its record, and published values with a full citation. Nothing derived
   from private data. `inherent_strain: {"library": "<id>"}` takes an entry; the result records the entry, its
   provenance and where it applies. With neither a library id nor three typed values the build is refused (rule 3).
   Using an entry outside what it was fitted on (another material, another simulation layer or element size) is
   allowed and warned, with the entry's own record of how far it transferred.
3. **Distortion of any part.** For every state the build passes through (after the build, after the cut, after the
   support removal), over the part's nodes: the largest |u| with its location and vector, the extremes of u_x, u_y and
   u_z with their locations, and the nominal bounding box against the deformed one. `tip_uz_*` and `springback_mm`
   are reported only for a cantilever-type cut (`cut.from_x > 0`, the part held at its low-x end).
4. **The stress tensor.** Every stored time carries, per element, the mean of its eight Gauss-point tensors
   (`mech_stress_element`, 6 components xx yy zz xy yz zx, Pa) and, with plasticity on, the element mean of the
   equivalent plastic strain (`mech_peeq`). Both are new arrays of format version 4 behind their own header flags
   (`has_mech_stress_element`, `has_mech_peeq`), so older files and older readers are unaffected. (Named
   `mech_stress` and `has_mech_stress` on the branch that wrote this section; renamed at the integration merge of
   2026-10-29, because the platform's nodal stress tensor of thermomechanical results, format version 5, already
   holds that name. The criterion T8 is unchanged: it checks the element array under its new name.) `results_query`,
   `results_render` and `results_probe` read `stress` (component xx..zx), `principal_stress` (max, mid, min, with the
   direction at the extreme) and `equivalent_plastic_strain`.
5. **Truthful notes and summary.** The summary lists what was modelled and what was not, from the run's own settings
   (inherent strain and its layer lumping, supports, plasticity on or off, a rigid plate, the cut). A
   `YIELD_EXCEEDED` warning is written when the peak von Mises at any stored time, taken at the Gauss points, exceeds
   the yield strength (the plasticity's, else the material's), with the stored time, the place and both values; when
   no yield strength is known the summary says the check could not be made.

### 15.2 Acceptance, fixed before the first run

| ID | Criterion | Tolerance |
|---|---|---|
| **T1** | principal stresses of known tensors: `R diag(s) R^T` for three rotations and value sets (distinct, two equal, three equal), and pure shear `xy = tau` (principal `tau, 0, -tau`, directions `(1,1,0)/sqrt 2`, `z`, `(1,-1,0)/sqrt 2`): values in descending order, `|T v - s v|` per direction, directions orthonormal and right-handed | 1e-12 of the largest |s| |
| **T2** | a uniaxially restrained bar in the LPBF model (both ends held in x, rigid-body motion removed without lateral restraint), isotropic eigenstrain `eps0 = -1e-3` in one step: every element's stored tensor is `(-E eps0, 0, 0, 0, 0, 0)`, the largest principal stress `-E eps0` along x, the other two zero, and the von Mises of the tensor `E |eps0|` | 1e-9 of `E |eps0|` |
| **T3** | the same bar driven past yield (elastic-perfectly-plastic, sigma_y 250 MPa): the stored element plastic strain is `|drive| - sigma_y / E` | 1e-9 relative |
| **T4** | metric extraction on a known field: a 3 x 2 x 2 box mesh with the affine displacement `u = a + B x` (B a full 3 x 3 matrix): max |u|, its location, the per-axis extremes and the deformed bounding box equal what the eight corners give | 1e-12 relative |
| **T5** | the same through the model: a freely contracting block (3-2-1 held at corner A, isotropic eigenstrain -1e-3) has max |u| = 1e-3 times the distance from A to the farthest corner, located there, and a deformed bounding box `(1 - 1e-3)` times the nominal extents | 1e-10 relative |
| **T6** | over MCP: a build with `inherent_strain: {"library": id}` applies the entry's three values and records id, provenance and source; no strain at all is refused `PRECONDITION_FAILED` naming the library; a library id together with typed values, and an unknown id, are refused `INVALID_PARAMS` | exact |
| **T7** | over MCP: without `material` the build uses the assigned material's E and nu (the result names the material id); an inline E that differs from the assigned one is refused naming both; an equal one is accepted; `plasticity` without a yield strength takes the material's, with its source, and is refused for a material without one | exact |
| **T8** | over MCP: the result file holds `mech_stress_element` (6 x elements x stored times) and, with plasticity, `mech_peeq`; `tools/render/nvt2ply` still reads it; at a probe point the principal stresses returned equal the eigenvalues of the tensor returned (the sum equals the trace) | 1e-9 relative |
| **T9** | over MCP: the notes of `results_query` on a build say neither "no element activation" nor "conduction solution"; the summary's `scope.plasticity` and `scope.supports_modelled` equal what the run did; a part without a cantilever cut reports the distortion states and no `tip_uz_*` | exact |
| **T10** | a build whose Gauss-point von Mises exceeds the yield strength carries `YIELD_EXCEEDED` naming the stored time and both values; the same part at a strain ten times smaller carries none | exact |
| **T11** | regression: V1 to V12, P1 to P5 and S1 to S9 (`mechtest`, `mechtest --printing`) and the checks of `tools/lpbfflow.py` that existed before pass as before; the cantilever's `tip_uz_*` numbers are unchanged | identical |

**Amendment to T11, 2026-10-29, before `tools/lpbfflow.py` was first run on the change.** One existing check asserted
that `plasticity` without a yield strength is refused by the schema. Section 15.1 item 1 replaces that behaviour on
purpose: the yield strength now comes from the assigned material. The check now asserts the new rule on its own
material, which states no yield strength (refused `PRECONDITION_FAILED`, saying so). A yield strength given without a
source or a provenance is still refused by the schema (`anyOf`: all three, or no yield strength at all). Every other
existing check is unchanged.

### 15.3 What was run (2026-10-29, the surface node, clang -O2, no fast-math)

| ID | Measured | Result |
|---|---|---|
| T1 | nine `R diag(s) R^T` tensors (distinct, two equal, three equal values; three rotations): worst 8.9e-16 of the largest; pure shear: 2.2e-16, directions to 1.1e-16 | pass |
| T2 | the restrained bar, sigma_xx 200 MPa: tensor 1.4e-15, principal 8.4e-16, direction exactly x, von Mises 6.0e-16 of `E |eps0|` | pass |
| T3 | plastic strain 0.01075 against `0.012 - 250 MPa / 200 GPa`: 1.9e-13 | pass |
| T4 | 36 nodes, affine field: metrics equal to the corners' to the last bit (0.0) | pass |
| T5 | free contraction: max |u| 3.4641016151e-06 m at the far corner, extents 1.998 mm: 0.0 | pass |
| L1 | the IN718 entry against `-3.790e-3 x 1.8088 / 1.287`: 0.007 % apart (the prediction recorded to 1 um); both entries name dataset, record, fit settings and where they apply | pass |
| T6 to T10 | `tools/lpbfflow.py`, 319 checks passed, 0 failed (269 before this change, 50 new) | pass |
| T11 | `mechtest` 302 passed (as recorded for V12f), `mechtest --printing` 58 passed; `tools/lpbfflow.py` on `1849425` and on this change: every printed number line identical; the cantilever block's summary (tip before and after the cut, springback, largest displacement, peak von Mises, plate reaction), elastic and with J2 plasticity, identical to every bit between the two builds | pass |

The nozzle of `tools/lpbfflow.py` (a voxel tube 3 to 5 mm in radius, flaring to 6 mm, 8 mm tall, 1 mm cells, IN718,
the library entry `in718_ammt_amb2022_bridge`, no cut): the largest |u| after the build is 0.0720 mm, and the
Gauss-point von Mises reaches 3263 MPa against the 683.5 MPa yield, so the result warns `YIELD_EXCEEDED`. That peak
sits where the staircase of the voxel wall meets the rigid plate. Gauss points at re-entrant voxel corners read high,
and the element means are lower: the largest principal stress averaged to the nodes is about 1.7 GPa. With
`plasticity {}` the same build takes in718_lpbf's 683.5 MPa and its 1011 MPa hardening (a lower bound, as the material
record says). Its peak equivalent plastic strain is 0.0129 at a Gauss point, and the element mean is 0.0062. The
example shows why the check exists: the elastic numbers of this part are not stresses the alloy can carry.

### 15.4 Amendment, 2026-10-29 (frictions of the cold-gas nozzle campaign, docs/agent-pipeline.md): the part's peak apart from the supports'

Why. In the nozzle campaign the build's peak von Mises, taken over every element, sat in a support element 0.25 mm
above the plate (2150 MPa before the cut, 2734 MPa at a Gauss point), far above anything in the part, and
`YIELD_EXCEEDED` fired on it. A support is a homogenised stand-in whose stress is not the part's.

What changes. (1) `results.peak_von_mises_gauss_point` keeps its meaning, the largest Gauss-point value over every
element, supports included, and its definition now says so. Beside it: `peak_von_mises_gauss_point_part` (the part's own
elements: every group except the supports, the supports in the kerf and the islands, the split `part_umax` already uses)
and `peak_von_mises_gauss_point_supports` (the support elements), each with the value, the stored time, the stage and
the element centre. Islands, part material tied to the rest only through supports, are in the all-element peak and in
neither of the two. (2) `peak_von_mises_before_cut_mpa` and `_after_cut_mpa` keep their meaning (the nodal-mean field's
peak over every element, supports included); `peak_von_mises_part_before_cut_mpa` and `_after_cut_mpa` are the same with
each node averaged over the part's own elements only. (3) The yield check (`checks.yield`, `YIELD_EXCEEDED`) is on the
part's peak by default and says `scope: "part"`; `yield_check: {"scope": "all_elements"}` restores the check on every
element. When the all-element peak exceeds the yield strength and the part's does not, `checks.yield.note` says so. The
scope is part of the model that is hashed (`yield_check_scope` appears only for `all_elements`).

Criteria, written in `tools/lpbfflow.py` before the first run: **P1** with no supports the part's Gauss-point peak and its
element centre equal the old key's, the supports' peak is 0 with a note, and the part's nodal peaks equal the old keys'
to the last bit. **P2** `checks.yield.scope` is `part`, and an unknown scope is refused `INVALID_PARAMS`. **P3** on the
supported bridge (96 support elements, removed) the all-element Gauss peak is the larger of the part's and the
supports' to 1e-12 (no island), the part's peak lies outside the supports' box and the supports' inside it, and after
the removal the part's nodal peak is the all-element one. **P4** with a yield strength between the two peaks the default
check is `below` with no warning and the note, `all_elements` is `exceeded` with one `YIELD_EXCEEDED`, and a yield
strength at half the part's peak warns in the default scope and names the part. T10 above is unchanged (that nozzle has
no supports, so the two scopes agree).

The same day, `lpbf_compensate` takes what `lpbf_build_run` takes: its schema no longer requires `material` and an
inline `inherent_strain` (the operation already read both through the build's own parser and case builder), and
accepts `inherent_strain {"library": id}`. Without `material` the body's assigned material gives E and nu; an inline
modulus that disagrees is refused; with no strain at all the call is refused `PRECONDITION_FAILED` naming the library
(it was `INVALID_PARAMS` from the schema). Criteria: **K1** without `material` the first build equals, to 1e-12 relative,
the one with the agreeing inline material, and the model names the assigned material; **K2** `{"library": id}` runs, the
model records the entry's values, provenance and record, and one update shrinks the deviation; **K3** no strain, an
unknown id, a library id with typed values and a conflicting modulus are refused as `lpbf_build_run` refuses them.

Results (node `surface`, 2026-10-29, clang -O2, no fast-math): `python3 tools/lpbfflow.py` 458 passed, 0 failed, with P1 to P4
and K1 to K3 among them; `python3 tools/lpbfflow.py --compensate` 60 passed, 0 failed (A1 to C at the numbers of section
17: A1 1.103e-3 mm to 1e-6 mm, B 7.975e-2 mm to 9.19e-4, 9e-6 and 0 mm, C 1.140e-2 mm to 1.74e-4, 2e-6 and 0 mm; K2's
library strain: 0.0398 mm to 0.00059 mm in one update); `mechtest --printing` 100 passed, `lpbfresultstest` 20, `opstest`
402. Two corrections to the criteria before the passing run, both of the test and not of the code: the bridge's build
frame is centred on the part (the supports' box is |x| < 3 mm, not 3 to 9), and the bridge's supports (stiffness fraction
0.3) carry less than its part (64.7 against 352.1 MPa), so P4 runs on a plate on a column with supports at full stiffness
(246.3 MPa in the part, 698.7 MPa in the supports). `make test-quick` passed 28 of 29 steps; the one failure, `campaigntest`
L3, is `build/labprobe` not being built in this lane. The size of the tool definitions grew by 1 727 characters (design
profile 232 363, default 408 363).

## 16. Process checks: per-layer report, recoater risk, overheating, stress relief (2026-10-29)

Four features that Ansys Additive, Simufact Additive and Netfabb ship and this build lacked. The logic lives in
`src/ctl/lpbf_layers.[ch]` (settings, the per-layer report, the recoater check, the output) and
`src/mech/lpbf_heat.[ch]` (the heat-conduction solve and the stress relief); `src/ctl/lpbf_build.c` calls them through
small hooks (before the first layer, after each layer's equilibrium, between the last layer and the cut, in the summary)
and `lpbf_build_run` takes their inputs. Without the new inputs a build solves exactly what it solved before; the summary
gains `results.layer_report` and `results.recoater` (`results.layers` stays the number of layers), the run directory `layers.csv` and `layers.json`, and the model
description (and so the spec hash) gains `process_checks`.

### 16.1 Inputs of `lpbf_build_run`

| Input | Meaning |
|---|---|
| `layer_report` | `true` (default) or `false`: the per-layer report and the recoater check |
| `recoater` | `{clearance, source}`. **Default clearance: the simulation layer thickness**, because the recoater spreads the next layer of powder at that depth over the nominal top, and a point that rose more than that stands proud of the powder it lays. With lumped simulation layers this is more lenient than the machine, so give the machine's powder layer (for example `"0.03 mm"`) to check against the real blade gap. The result states which was used and why |
| `overheating` | `true`, or `{flag_above}` (a hot-spot index of at least 1): one steady heat-conduction solve per layer. Off by default (one solve per layer). Refused (`UNSUPPORTED`) with `adaptive_mesh`: the heat solver has no hanging-node constraints |
| `heat_treatment` | stress relief between the build and the cut: `{temperature, yield_strength_at_temperature, youngs_modulus_at_temperature?, hold_time?, provenance, source, max_iterations?, tolerance?}`. The yield stress at the treatment temperature is a material property: **refused without a source and a provenance** (measured, published, user, assumed, inferred or calibrated), and none ships with the engine. Without `temperature` or `yield_strength_at_temperature` it is refused too |

### 16.2 What each check computes

**Per-layer report**, after each simulation layer's equilibrium: the z range of its elements; the part volume active
after it (supports separately); the cross-section, the layer's part volume over its height; the overhang, the downward
faces of the layer's part voxels that rest neither on the plate nor on the part (over powder, and separately those on
supports); the largest |u| over the active part's nodes; the largest u_z over the new top surface (the upward faces of
the layer's part and support voxels that nothing built yet covers), measured from the nominal height at which the
recoater lays the next layer, and where; the largest element-mean von Mises over the active part. Up to 60 layers the
summary carries every row; beyond, `layers.csv` and `layers.json` do and the summary the extremes.

**Recoater risk**: a layer is flagged when any node of its new top surface rose by more than the clearance. Listed: the
count of flagged layers, and for up to 64 of them the layer, its top z, its largest rise, the number of top nodes above
the clearance and the five highest with their nominal x y and whether they are part or support.

**Overheating indicator**: per layer, a steady heat-conduction solve (`src/fem/thermal.c`) on the active part and
supports: a uniform flux into the new layer's top faces, the build plate's nodes at a fixed temperature, every other face
adiabatic (powder, about a hundredth of the solid's conductivity, left out). Linear with a uniform conductivity, so the
temperature rise is proportional to q / k and its shape needs no material value: the result is the **conduction length**
k (T - T_plate) / q, the length of a straight bar with the same thermal resistance from that point of the new top to the
plate, and the **hot-spot index**, the largest conduction length over the new top faces divided by their area-weighted
mean. Supports conduct with their homogenised fractions per band (typed supports), or with their stiffness fraction
(homogeneous). It shows where heat accumulates (a thin overhang over powder, a tip far from the plate), not a
temperature: no laser path, no time, no heat capacity.

**Stress relief**: after the last layer and before the cut, on the plate and on the supports, every Gauss-point stress
is returned radially onto a von Mises cap (perfectly plastic: the hydrostatic part kept, the deviator scaled down), then
the part re-equilibrates with the build's own modified Newton loop (section 9), and the cut and the support removal
follow with the build's own plasticity (elastic when it had none). The cap is the yield stress at the treatment
temperature; when the modulus at that temperature is given too, the cap in room-temperature stress is
sigma_y(T) E / E(T): uniform heating keeps the elastic strain, so the stress at temperature is E(T) / E of the stress
at room temperature, and cooling scales it back (exact for a linear elastic body with constant Poisson's ratio).
Homogenised supports relax at their stiffness fraction of the cap, typed supports are elastic and keep their stress.
Not modelled: creep during the hold (the hold time is recorded), recovery of hardening, a plate of another material
expanding differently, distortion from the heating itself. The treatment has its own stored time in `results.nvt`
(after the last layer, before the cut), and `results.heat_treatment` reports the cap and its rule, the peak von Mises
before and after, the largest plastic strain the treatment added, the share of the part's volume that flowed, the
largest displacement change, the tip before and after, the Newton iterations and the accepted equilibrium.

### 16.3 Acceptance, fixed before the first run (`tools/mechtest.c`, `./build/mechtest --lpbf-process`)

E = 70 GPa, nu = 0.33, the direct solver; the cases drive the same hooks `lpbf_build_once` calls and read the JSON the
summary carries.

| ID | Case | Criterion |
|---|---|---|
| **V13** | the bridge of section 11 (legs x 0 to 3 and 9 to 12 mm, span x 0 to 12 mm at z 4 to 6 mm, 4 mm wide), 1 mm voxels and layers, strain (-1e-3, -2e-3, -1e-2), overheating on | (a) per layer the cross-section is 24 mm^2 in layers 1 to 4 and 48 mm^2 in 5 and 6, the active volume their running sum, the z range [k-1, k] mm, all within 1e-9 relative; (b) the overhang is 24 mm^2 in layer 5 and 0 elsewhere, none on supports, within 1e-9 mm^2; (c) in layers 1 to 4 the legs are straight prisms on the plate heated on top, so the conduction length is the height k mm everywhere on the top (mean and largest within 1e-8 relative, index 1 within 1e-8); (d) in layer 5 the index exceeds 1 and the hottest face lies midway between the legs, x = 6 mm within half a voxel |
| **V14** | the beam of V5 (40 x 2 mm, six 1 mm layers, clamped at x = 0, strain -1e-3 in x) | (a) the top uplift of layers 2 to 6 follows the closed form of the summed layer moments, -kappa(k) L^2 / 2, within 3 % (the tolerance of V5); (b) with the clearance halfway between the closed forms after 4 and 5 layers exactly layers 5 and 6 are flagged, the highest point at the free end x = 40 mm |
| **V15** | a 2 x 3 mm bar of 6 mm (then 12 mm) on the plate heated on its top, `lpbf_heat_solve` directly | conduction length k dT / q = L = 6 mm, and 12 mm for the bar twice as tall, within 1e-8 relative, uniform over the top within 1e-12 m |
| **V16** | stress relief on a uniform state, `lpbf_stress_relief` directly | (a) a bar held in x at both ends and strained -2e-3 (sigma_xx = 140 MPa, uniaxial), capped at 50 MPa: uniaxial at the cap within 1e-9 of it (other components below 1e-9 of it, the peak von Mises after equal to the cap), the width strained by -nu Y / E - (sigma0 - Y) / (2 E) and the plastic strain (sigma0 - Y) / E within 1e-8; (b) a cap of 200 MPa changes no stress component by more than 1e-12 of sigma0 and adds no plastic strain; (c) a cube held at every node, strained (-2e-3, 0, 0), capped at 0.4 of its von Mises: its hydrostatic stress kept and its deviator scaled by the cap over its von Mises, every component within 1e-12 of the von Mises; (d) E(T) = E / 2 with 50 MPa at temperature caps at 100 MPa and the bar ends at 100 MPa, its width by the same closed form |
| **V17** | a cantilever on the plate and cut: 30 x 2 mm, eight 1 mm layers; the lowest two a homogenised support (0.3 of the stiffness) beyond x = 5 mm and solid before it, the six above the part; strain -1e-3 in x layer by layer; the second layer removed beyond x = 5 mm. Beam theory: the cut releases the moment M(x) of sigma_xx about the centroid of the part's section, so with the root at x = 5 mm the springback is w = integral M(x) (L - x) dx / (E I), I = W H^3 / 12 of the part's 6 mm, M(x) from the Gauss points before the cut | (a) the part springs up after the cut and the beam estimate agrees within 30 % (it ignores the root's rotation and shear); (b) a cap of 1.01 times the largest stress over the model (supports at their fraction) changes the springback by less than 1e-9 of it; (c) a cap at half the part's peak Gauss-point von Mises keeps the sign and reduces it, and the ratio relieved over as built matches the ratio of the two beam estimates within 0.05; (d) a cap at 1e-3 of that peak leaves less than 2 % of the springback |

Through the operation (`tools/lpbfflow.py --process`, and inside the full `tools/lpbfflow.py`): the refusals (a heat
treatment without a source, without a yield stress at temperature, without a temperature; overheating with an adaptive
mesh; a clearance that is not a positive length); the bridge's report through `lpbf_build_run` gives the cross-sections
and the 24 mm^2 overhang of V13 exactly and writes `layers.csv` with one row per layer; the overheating hot spot of layer
5 lies midway between the legs; the default clearance is the simulation layer thickness and says so; a clearance of
1e-6 mm flags at least one layer and lists points with their x y; a build with a stress relief at a cap above every
stress gives the springback of the build without it within 1e-9 mm, and one at a low cap a smaller springback of the
same sign; the treatment adds one stored time.

### 16.4 First run, and the amendment of V14 and V17 before the next (2026-10-29)

The first run (`./build/mechtest --lpbf-process` on the node `surface`) failed in three ways.

1. **A fault in the code**: every heat solve was refused ("material 0 needs positive conductivity, specific heat and
   density tables with increasing temperatures"), because the constant tables of `lpbf_heat.c` carried no temperature
   point. V13 and V15 could not run. Fixed (each table is given at the plate temperature); then V13 (a) to (d) and V15
   passed on the second run, with the criteria above unchanged.
2. **V14 (a) and (b): the criterion's closed form was wrong.** The new layer is laid at its nominal height (its new
   nodes are born at zero displacement), so the rise of its top is what that layer adds to the beam's curvature, not the
   beam's total deflection. The measured rises of layers 2 to 6 were 6.0051e-4, 3.5583e-4, 2.2538e-4, 1.5414e-4 and
   1.1181e-4 m against the totals 6.0000e-4, 9.5556e-4, 1.1806e-3, 1.3342e-3 and 1.4453e-3 m of the criterion (92 % off);
   against the increments -(kappa(k) - kappa(k - 1)) L^2 / 2 (6.0000e-4, 3.5556e-4, 2.2500e-4, ...) they lie within
   0.2 %. The rise decreases with every layer, so the clearance halfway between the closed forms after 4 and 5 layers
   flagged nothing. **Amended criteria**, the tolerance unchanged: (a) the rise of the new top of layers 2 to 6 follows
   the increment -(kappa(k) - kappa(k - 1)) L^2 / 2 within 3 %; (b) a clearance halfway between the increments of
   layers 3 and 4 flags exactly layers 2 and 3, the highest point at the free end. This is the quantity the recoater
   meets: the powder is spread over the nominal top and only what rose after it was laid stands proud. Not checked by
   this definition: older top surfaces that stay uncovered and keep rising as later layers curl the part (their height
   against the blade is their nominal z plus their rise minus the current top).
3. **V17: the beam estimate did not describe the case, and the lowest cap did not converge.** On the cantilever of the
   table (homogenised support base, 30 mm long, 6 mm deep), the part sprang up by 9.507e-5 m as built, and the beam
   estimate from the released section moments gave 2.199e-5 m (-76.9 %): with a 5 mm block as the root and a depth
   one fifth of the length, the root's rotation and the shear transfer along the support carry most of the springback,
   which the moment-area estimate leaves out. A cap above every stress gave the springback to every digit (V17b's
   intent, 0.0e+00). A cap at half the part's peak (66.5 MPa) reduced the springback to 6.905e-5 m (ratio 0.726, same
   sign), while the beam estimates' ratio was 1.034, so (c) failed with the estimate, not with the direction. A cap at
   1e-3 of the peak did not converge: the residual fell from 330 N to 0.19 N in 2 000 modified Newton iterations; at a
   vanishing yield the perfectly plastic relaxation leaves the displacement undetermined, so the iteration stalls (the
   operation reports such a case as SOLVER_FAILED with the residual; practical treatments cap at a fair share of the
   stress). **Amended case and criteria, fixed before its first run**: a strip 60 x 2 mm on a 1 mm attachment layer
   bonded to the plate, its lower 2 mm strained +1e-3 and its upper 2 mm -1e-3 in x, so that away from its ends it
   carries sigma_xx = -70 MPa below and +70 MPa above, uniaxial and of one magnitude; the attachment layer is cut
   beyond x = 5 mm. Freed, the strip curls up by the bimetal curvature 3 (2 eps) / (2 H) (V4), H = 4 mm. A cap below
   70 MPa scales this stress by cap / 70 MPa wherever it is uniform, so the springback must scale by that ratio:
   (a) as built, the springback is kappa (L - 5 mm)^2 / 2 within 15 % (the root's rotation and the shear-lag zones of
   about one depth at each end are not in the closed form); (b) a cap of 1.01 times the largest Gauss-point stress
   changes the springback by less than 1e-9 of it; (c) a cap of 35 MPa gives the ratio 0.5 within 0.05; (d) a cap of
   7 MPa gives 0.1 within 0.05. The strip is a constructed residual-stress state with a closed-form answer, not a build:
   the relief works on whatever stress the build left.

**Through the operation, first run (`tools/lpbfflow.py --process`): 40 passed, 2 failed.** (i) The tight clearance
(1e-6 mm) flagged nothing on the bridge: with the main flow's tensor (ezz = -1e-2) every new top sank (the largest
"rise" was -0.0068 mm, in layer 5), so the check could not show a flag there. It now runs on a T (a column x 4 to 8 mm to
z = 4 mm under a cap x 0 to 12 mm at z 4 to 6 mm, 4 mm wide) with exx = eyy = -2e-3 and ezz = 0, whose wings curl up as
the cap's second layer contracts on its first. (ii) The relief at half the peak gave a springback of exactly 0 against
+0.00178 mm as built: the tip (the largest u_z over the free-end face, `tip_definition`) includes the stub's nodes held
by the plate, so a free end that goes down reads 0, and the main flow's tensor shrinks the block so much in z that it
did (its largest displacement after the cut changed, 0.01805 to 0.01708 mm). The check now uses the same tensor without
strain in z, and the cap is half the largest Gauss-point stress the treatment reports (it was half of the nodal-average
peak, 0.29 of the Gauss-point peak). The criteria (the cap above every stress gives the springback within 1e-9 mm; the
lower cap a smaller springback of the same sign; one more stored time) are unchanged. Second run: 47 passed, 0 failed;
the block sprang back +0.013908 mm as built, +0.013908 mm with the cap above every stress, +0.012339 mm relieved at
253.9 MPa (14 Newton iterations, a sixth of the volume flowed); the T's largest rise 0.0236 mm, in layer 6, at its wing
tip.

**The full flow, first run**: `./build/mechtest --printing` passed (74 passed, 0 failed, V1 to V12, P1 to P5 and the
new cases), and `tools/lpbfflow.py` stopped at its fourth check: the report had been put under `results.layers`, which
already holds the number of layers, and replaced it. The report is now `results.layer_report`; nothing else changed.

At the integration merge (2026-10-29), `layer_report.largest_von_mises_layer` became the lowest layer whose
`max_von_mises` is within 1e-9 relative of the largest. With plasticity several layers sit at the yield cap and are equal
up to round-off, and the faster solver of section 18 picked layer 2 where the first one picked layer 1 on the same
nozzle (both 683.5 MPa). No criterion of this section reads that index; the change makes it independent of the
solver's order of operations.

### 16.5 Results, 2026-10-29 (node `surface`, `./build/mechtest --lpbf-process`, second run with the amendments)

| ID | Result | Verdict |
|---|---|---|
| V13 | cross-sections, active volumes and z ranges within 2.7e-15 relative, overhang within 7.1e-15 mm^2; the legs' conduction length within 3.6e-13 of their height, index within 6.1e-14 of 1; the span's index 1.2954, hottest at x = 5.50 mm (the face centred half a voxel from the middle) | pass |
| V14 | the new tops' rise within 0.63 % of the increments (6.0051e-4 against 6.0000e-4 m for layer 2, 1.1181e-4 against 1.1111e-4 m for layer 6); the clearance 2.9028e-4 m flags exactly layers 2 and 3, the highest point at x = 40 mm | pass |
| V15 | 5.999999999999 mm for L = 6 mm, 11.999999999994 mm for 12 mm; spread over the top 5.7e-14 mm | pass |
| V16 | sigma_xx 5.000000000e7 Pa at the cap of 50 MPa (other components below 1.3e-4 Pa), width change -8.785714286e-7 m against the same closed form, plastic strain 1.285714286e-3 against 1.285714286e-3, 12 Newton iterations; the cap of 200 MPa changes nothing; E(T) = E / 2 caps at 100 MPa and the bar ends at 1.000000000e8 Pa; the held cube's components exact to the last bit | pass |
| V17 | springback 1.190315e-3 m against the bimetal closed form 1.134375e-3 m (+4.93 %); the cap above every stress (103 MPa) gives it to every digit; 35 MPa gives the ratio 0.5125 (179 iterations), 7 MPa gives 0.1005 (629 iterations) | pass |

16 passed, 0 failed.

The rest, after the rename (node `surface`, 2026-10-29): `./build/mechtest --printing` 74 passed, 0 failed (2 min 46 s),
the existing cases unchanged; `python3 tools/lpbfflow.py` 316 passed, 0 failed (3 min 48 s), of which the process
checks are 47. The per-row key `top_uplift_xyz_mm` (nominal x, y and the layer's top z) was named afterwards, and
`--lpbf-process` (16 passed) and `lpbfflow.py --process` (47 passed) were run again on that code.

## 17. Distortion compensation (`lpbf_compensate`, 2026-10-29)

The loop from the print simulation back to the CAD that every commercial tool ships: build the part, read where it ends
up, pre-deform the geometry against it, build again. Operation `lpbf_compensate` (job kind `lpbf_compensate`; the loop
in `src/ctl/lpbf_compensate.c`, the vertex morph in `src/geom/stlmorph.c`, the operation in `src/mech/mech_ops.c`).

**The iteration.** With `m_k` the pre-deformation of iteration k (`m_0 = 0`) and `u_k` the final displacement of a build
of the pre-deformed part (after the cut and the support removal), the predicted as-built deviation from the design is
`d_k = m_k + u_k` and the update is `m_{k+1} = m_k - alpha d_k`. The first update moves every point by `-alpha u_0`; a
fixed point (`d = 0`) is a geometry whose build lands on the design. To first order in the distortion's dependence on
the geometry, one update leaves `(1 - alpha) d_0`. The loop stops at `compensation.tolerance` (largest deviation over
the surface) or after `compensation.iterations` updates (1 to 10, default 3; `iterations + 1` builds), and writes the
geometry of the build with the smallest largest deviation.

**The geometry is carried by the mesh.** Each build runs on the nominal voxel mesh with every node moved by `m_k`: an
isoparametric hex mesh of the pre-deformed part. The STL is moved by the same field, interpolated trilinearly in the
nominal mesh (`stlmorph.h`: every corner located in its element, a corner outside every element clamped to the nearest
one). Re-voxelising the moved STL instead would change the staircase by whole voxels wherever the surface crosses a
cell boundary: noise as large as the distortion being corrected. The supports, the cut and the kerf stay those of the
nominal part. Nodes off the part take, in their voxel column, the linear interpolation between the part nodes below and
above them, or the part node above ramped to zero at the plate; a hanging node of an adaptive mesh stays on its masters'
face. Every element is built in the simulation layer it has in the nominal part (`compensation.layers: "nominal"`, an
optional field `LpbfCase.layer_xyz` that `lpbf_build_once` reads for the layer assignment); `"moved"` takes the layer
of the moved centroid instead, which the sensitivity runs below show stalls once the pre-deformation passes about half
an element.

**The surface.** A vertex morph moves vertices only, so a flat CAD face made of two long triangles could not bend. The
STL is first refined (`compensation.refine_to`, default the mesh's element size, 0 to keep it as imported): every edge
longer than that is split at its midpoint, in passes, a triangle with one, two or three long edges becoming two, three
or four. Whether an edge splits depends on its end points only, so neighbours split it alike and a closed surface stays
closed; the surface does not move. The statistics are over the distinct vertices that lie in (or nearest to) an element
of the part as it leaves the build; vertices in the cut, the supports or an island are moved, not counted.

**Frame.** No best-fit alignment: the deviation is in the frame the build leaves the part in, the plate's, or the
3-2-1 hold's when the part left the plate with its supports (section 12). Named `locations` (build frame, mm, the frame
of `results_probe`) report their deviation vector per iteration. **Amendment, 2026-11-04 (section 20):** this stays the
default (`compensation.alignment: "build_frame"`); `"best_fit"` corrects the form deviation after a least-squares rigid
alignment instead, and every iteration of either mode also reports the aligned numbers beside these.

**Output.** Per iteration: largest and RMS deviation (mm), the largest |d_z|, the largest pre-deformation, the largest
node move over the element size, the smallest corner Jacobian ratio of the moved mesh, the build time, the locations,
and a picture (`compensate_NN.png`: the predicted as-built surface coloured by its deviation, one colour scale for all
builds, the shape drawn exaggerated by a stated round factor). `compensated_stl`: path, sha256, triangles, in the
body's own file frame and units (ready for `geometry_import` with the same placement), and a picture of how far every
point was moved. Since 2026-11-08 `results_render {job_id, iteration?}` answers the picture of one build (default the
best) with that build's numbers, and through openphysics-mcp `job_status` and `results_query` carry the first two
pictures their answer names ([mcp-clients.md](../mcp-clients.md#pictures-a-result-names-by-path-2026-11-07)).

**Refusals and stops.** `mode: whole_part` (a cross-check, not a prediction), iterations outside 1 to 10, alpha outside
(0, 1.5], a negative tolerance or refinement, more than four million triangles after refinement, and everything
`lpbf_build_run` refuses. The loop stops before a build whose moved mesh would distort an element to less than 0.2 of its
volume at a corner, and says whether that element is in the part, the supports or the cut (a cut part pre-bent further
than its kerf would overlap the stub below it: the CAD of the plinth has to change too). With supports that are removed,
it also stops before any node moves by 0.45 of an element or more, because the support removal finds the part's pieces
on the voxel grid.

**Verification, criteria written in the tests before their first run** (commit 1e25dfe; the case C criterion in the next
commit, before its run). Run on the `surface` node, 2026-10-29.

| Case | Criterion | Result |
|---|---|---|
| M1 linear vector field, 400 points (`mechtest --compensate`) | error <= 1e-12 of the field | 3.0e-16 |
| M2 the trilinear field x y z | <= 1e-12 | 3.2e-16 |
| M3 the quadratic field x^2: error against its closed form (x - x0)(x1 - x); h^2/4 at the midpoints | <= 1e-12 h^2 | 1.2e-15 h^2 |
| M4 a point 0.3 mm outside: value at its projection, distance | 1e-12 | pass |
| M5 a point on a shared face goes to the preferred element, either way | exact | pass |
| M6 weld of a closed box | 8 vertices | 8 |
| M7 placement round trip; a morphed box written and read back | 1e-15 m; 1e-6 of the size, watertight | 1.2e-18 m; 7.6e-7 mm, watertight |
| M8 refinement to 1.5 mm edges | every edge <= 1.5 mm, area and volume to 1e-12, watertight | 1536 triangles, both exact, watertight |
| A1 block 12 x 4 x 4 mm, 0.5 mm voxels, strain (-1e-4, -2e-4, -1e-3), one update, alpha 1 (`lpbfflow --compensate`) | residual <= 1 % | 1.1029e-3 mm to 1.0e-6 mm (0.09 %) |
| A2 the same, alpha 0.5 | residual 0.5 within 0.01 | 0.5000 (5.5147e-4 of 1.1029e-3 mm) |
| A3 the first update moves the surface by alpha times the nominal distortion | 1e-9 relative | pass (alpha 1 and 0.5) |
| B cantilever 24 x 4 x 5 mm cut off its plinth beyond 4 mm (the test tensor of this file), <= 3 updates | best <= 10 % of nominal, also at the free end | largest 7.97e-2 mm to 9.2e-4, 9.0e-6, 1.5e-7 mm (1.2 %, 0.011 %, 2e-6 of nominal); free end 7.0e-2 mm to 3.5e-4, 2.4e-6, 1.1e-8 mm |
| C bridge on two legs on block supports that are removed, <= 3 updates | best <= 10 % | largest 1.14e-2 mm to 1.7e-4, 2.3e-6, 2.7e-8 mm |

The flow also checks the refusals, the files, that the STL was refined before the morph (448 to 3584 triangles on the block, 944 to 7552 on the cantilever), and that the compensated STL
imports as a body: 45 checks of the whole `--compensate` flow, all pass (this line said 55 until 2026-10-29, a miscount; the
flow counted 45 then, and 60 after the checks K1 to K3 of section 15.4 were added).

**Amendment, 2026-10-29 (the flagship pipeline, docs/agent-pipeline.md).** A nozzle standing 3 mm above the plate on
block supports, cut at 1.5 mm, built once by `lpbf_build_run`, failed in `lpbf_compensate`: "the part stood on its
supports only, and no three nodes of its lowest plane could hold it statically determinately once they were removed".
After the support removal the part is held 3-2-1 on its lowest plane, and that plane was looked for on the pre-deformed
mesh, where the flange's nodes are no longer level within 1e-3 of an element. The plane is now found on the nominal
positions the compensation keeps (`layer_xyz`, nominal layers); a build that is not a compensation has none and is
unchanged, and with `layers: "moved"` the old search stays. Criteria, written before the change was run: (1) the
flagship's `lpbf_compensate` runs every iteration it is given; (2) `python3 tools/lpbfflow.py --compensate` passes as
before, with A1 to A3, B and C at the numbers of the table above (their builds rest on the plate or are held as before).
Results (node `surface`, the same day): (1) met: the nozzle's compensation ran three builds and stopped at its
tolerance, the largest deviation over the surface from 0.195 mm to 0.00058 mm; (2) met: `lpbfflow --compensate` passed,
45 checks, 0 failed (the flow counts 45 checks, as corrected above), A1 1.103e-3 mm to 1e-6 mm, A2 0.551 of
1.103e-3 mm, B 7.975e-2 mm to 9.19e-4, 9e-6 and 0 mm, C 1.140e-2 mm to 1.74e-4, 2e-6 and 0 mm.

**Sensitivity, not criteria** (a script outside the suites, the cantilever of B at five and fifteen times its strain,
four updates). Five times (0.399 mm, 0.8 of an element): nominal layers 0.399 mm to 0.023, 0.0012, 0.0001, 0.00001
mm; moved layers 0.036, 0.038, 0.043, 0.044 mm, a stall at 9 to 11 % that comes from elements changing lumped layer. At
1 mm simulation layers, nominal: to 0.00000 mm in four updates. Fifteen times (1.2 mm, 2.4 elements): stopped before the
first update, which would fold a kerf element (corner Jacobian ratio -0.195): the pre-bent beam would overlap its stub.

**What it is not.** It makes the MODEL's part land on the design, so it is as good as the inherent strain, the supports
and the cut it ran with (section 13: the method's blind record is 29 % low on the AM-Bench bridge), and it was not
compared with a printed, compensated part. It does not regenerate supports for the pre-deformed shape and does not
align the result to datums (a least-squares best fit, without datums, is section 20).

## 18. Solve speed: the same build, faster (2026-10-29)

**Why.** An outside agent's nozzle (5 768 elements, 26 328 unknowns, 12 simulation layers and the cut) took 85 s on the
Mac at background priority, about 6.5 s a solve, and a build with J2 plasticity costs about 35 times the elastic one,
because every Newton iteration of every layer called `solid_solve`, which numbers, assembles, orders and factorises the
same matrix again. Profile on the node `surface` (perf, the elastic build of `tools/lpbfspeed.py`'s nozzle, 46.6 s):
the sparse Cholesky factorisation 84 %, element integration 7 %, its symbolic analysis 2 %, assembly 1.5 %, the
triangular solves 0.8 %.

**What changes.** (1) The direct solve of a build step goes through `src/mech/lpbf_solve.c`: the same assembled system
as `solid_solve` (the same equations, hanging nodes eliminated the same way, element scales, support matrices, the same
nested-dissection ordering), factorised by a supernodal multifrontal Cholesky (`src/fem/snchol.c`) with blocked dense
kernels and the elimination tree's independent fronts on the thread pool. (2) The factor is kept while the operator is
unchanged, so every Newton iteration of a plastic layer reuses it; the modified Newton iteration already used the
elastic operator, so no iterate changes. (3) The element loops of the plastic residual run on the thread pool. The
iterative solver (`"iterative"`, and `"auto"` on an adaptive mesh) is still `solid_solve`, unchanged, and
`src/fem/solid.h` and `solid.c` are not touched.

**Criteria, written before the first run of the new path.**

- **C1, the factorisation against an independent one.** On assembled stiffness matrices of voxel bodies, the supernodal
  factor's solution agrees with `chol_factor`'s (the up-looking factorisation of `sparse.c`, a separate
  implementation) within 1e-10 relative in the largest component, its residual `||b - A x|| / ||b||` is at most 1e-12,
  a matrix with an unheld rigid-body mode is refused and not solved, and the factor is the same bit for bit on one
  thread and on eight.
- **C2, the same numbers.** Every number `mechtest --printing` (V1 to V12, P1 to P4, the plate reactions) and
  `tools/lpbfflow.py` (the build, the cut, plasticity, the supports S7 to S9, the adaptive release, the calibration)
  print agrees with the run of the code before this change within 1e-6 relative, and every check passes. Wall-clock
  seconds are not compared; a number that is round-off by its definition (an equilibrium error, a residual, a change
  below 1e-12 of its own scale) is held to its own criterion instead of to 1e-6 of itself.
- **C3, the nozzle** (`tools/lpbfspeed.py`, the revolved nozzle on its flange, 0.8 mm voxels, 2.4 mm layers, the cut).
  Every number `lpbf_build_run` reports agrees with the code before this change within 1e-6 relative (the same
  exclusions), and the wall time on the node `surface` (8 threads) is at least 3 times lower for the elastic build and
  at least 2 times lower for the plastic one.

**Amendment, the same day, before the timings below.** Two things in "What changes" did not stay as written. The
ordering is not `solid.c`'s: with it the last layer's factor of the nozzle cost 4.8 Gflop. `snchol_nd_nodes` cuts every
part by the plane, among three axes and five positions about the median, with the smallest separator for its balance;
it is computed once for the whole mesh and restricted to each layer's nodes, and the same factor costs 1.98 Gflop. And
the elastic stress recovery and eigenstrain loads use per-shape element operators (unit displacements and unit
eigenstrains through `hex8_gauss_strain_stress` and `hex8_initial_strain_load`) instead of integrating every element.
Both change results by round-off only, which is what C1 to C3 measure; the criteria are unchanged.

**Results (2026-10-29, on the node `surface`: Intel i7-11370H, 4 cores and 8 logical processors, 24 GB, Ubuntu 24.04
in WSL; the build's thread pool has 8 threads; the node was shared with other sessions throughout, load average 17 to
27, so every timing below is a pair run one after the other on the same busy machine).**

C1 (`mechtest --printing`, the block "LPBF build speed"): passes.

| System | Equations | Nonzeros of L | Gflop | Up-looking | Supernodal, 1 thread | 8 threads | Difference | Residual | 1 = 8 threads |
|---|---|---|---|---|---|---|---|---|---|
| box 6 x 4 x 5 on its plate | 525 | 52 071 (same count) | 0.0069 | 0.004 s | 0.001 s | 0.015 s | 2.1e-15 | 9.3e-16 | identical |
| box 16 x 16 x 16 on its plate | 13 872 | 7 721 538 (same count) | 6.46 | 7.77 s | 0.97 s | 1.10 s | 4.6e-15 | 2.0e-15 | identical |
| the same, plane-cut order | 13 872 | 5 615 475 | 3.47 | | | 0.49 s | 5.5e-15 | | |
| box held nowhere | 525 | | | refused | refused (equation 513) | | | | |

C2: passes. `mechtest --printing` 67 passed, 0 failed (58 before; the nine new are C1). Of its 305 printed numbers 20
differ from the run before the change by more than 1e-6 relative, every one round-off by definition and inside its own
criterion: the V10 equilibrium error (1.3e-16 then 1.7e-16), V1's stress in a free element (3.4e-7 then 5.4e-7 Pa
against 7e10 Pa moduli) and its relative error (1.5e-14 then 2.0e-14), V3's top error (7e-15 then 1.7e-14), V8's
stress left after the cut (6.9e-7 then 7.3e-7 Pa), the V11 unloading residuals (4.85e-16 then 4.98e-16), V12's
out-of-balance, hold and tear-off forces (1e-11 to 8e-10 N against F_rel 229 N), and one wall-clock second of the FFF
wall. Every other number, V4, V5, V6, V8a, V9, P1 to P4 and V12's displacements included, agrees within 1e-6 as
printed. `tools/lpbfflow.py` passed all its checks (267 against 268: the count includes one check per `job_status`
poll, and faster jobs need fewer); of its 76 printed numbers the 16 that differ are the support generation's request
seconds (timing, under a load of 23 against about 7) and tear-off resultants and holds of 1e-11 to 8e-10 N (round-off).

C3: passes. The nozzle meshes to 5 140 elements, 8 260 nodes and 24 780 unknowns (the agent's had 5 768 and 26 328);
the last layer's system has 22 884 equations, its factor 1.98 Gflop, largest front 924 rows. Each pair below ran the old
server (`build/base`, the code before this change) and then the new one, in the same detached job, `tools/lpbfspeed.py
--mcp` (wall time of `lpbf_build_run` from the request to the finished job; processor time of the server process):

| Build | Before | After | Faster | Every reported number |
|---|---|---|---|---|
| elastic, pair 1 | 88.6 s (52.9 s processor) | 6.7 s (5.1 s) | 13.2 x | within 2.0e-11 |
| elastic, pair 2 | 72.1 s (50.1 s) | 9.0 s (5.4 s) | 8.0 x | within 2.0e-11 |
| elastic, pair 3 | 71.0 s (47.6 s) | 10.3 s (5.1 s) | 6.9 x | within 2.0e-11 |
| J2 plastic (683.5 MPa, 100 Newton iterations) | 351.5 s (272.8 s) | 8.3 s (15.1 s): 13 factorisations, 87 reuses | 42.3 x | within 1e-12 |
| fine nozzle, elastic (0.6 mm voxels, 1.2 mm layers, 24 layers, 47 583 equations at the end, 8.64 Gflop) | 479.6 s (360.8 s) | 22.8 s | 21.1 x | within 6.6e-11 |
| fine nozzle, J2 plastic (289 Newton iterations) | not run (the old code would take hours here) | 53.5 s | | |

Elastic: 8.0 times faster at the median (criterion 3), 6.9 times in the worst pair; plastic 42 times (criterion 2). The
old code's elastic build of the same nozzle took 30.8 s, 46.6 s and 55.7 s in single runs at lower loads earlier the
same night, which shows how much the shared node moves a single timing and why only pairs are compared. Where the new
build's time goes (the summary's `results.solver`, third pair): 13 factorisations 7.4 s, setup (numbering, assembly,
analysis) 1.8 s, triangular solves 0.4 s, stress recovery 0.4 s. Not measured: the same builds on the Mac (no build
there, its disk was nearly full); the agent's 85 s was on the Mac at background priority.

**New in the summary.** `results.solver` says how the solves went: `method`, `factorisations`, `reuses` (solves on a
kept factor), `solid_solve_calls` (solves the iterative path or a model the direct path does not take made),
`setup_seconds`, `factor_seconds`, `solve_seconds`, `recovery_seconds`, `seconds_per_layer`, and for the last factor
`equations_last`, `factor_nonzeros_last`, `factor_gflop_last` and `largest_front_last`. They are timing and size, not
results, and `tools/lpbfspeed.py` does not compare them.

**On the integrated head (2026-10-29).** Merged with sections 15 to 17 (the results of any part, the process checks and
compensation), the comparison was run again on the Surface node, the reference being the same head without this
section's solver: the first run found 46 of 47 numbers within 1e-6 and one apart, `layer_report.largest_von_mises_layer`
of the plastic build (layer 1 against 2, both layers at the 683.5 MPa yield cap, equal up to round-off). That index now
takes the lowest layer within 1e-9 relative of the largest (section 16), and the second run gave all 47 numbers within
1e-6, the largest difference 1.97e-11 (the elastic springback); elastic 33.17 s against 2.62 s (12.6 times faster),
plastic 178.88 s against 6.49 s (27.6 times), at a load of about 9 on 8 threads. `mechtest --printing` (100 passed)
and `tools/lpbfflow.py` (409 passed) print the same numbers as without this solver to the digits printed, apart from
round-off residuals (equilibrium errors near 1e-16, tear-off resultants near 1e-11 N) and one location chosen between
two points equal by symmetry; lpbfflow's count is lower only because faster jobs need fewer `job_status` polls, each
of which it counts.

## 19. The as-built part under its service loads (`service`, 2026-11-05)

**Why.** "Will this printed metal part work" is a question about the part as it was built: the residual stress the
print leaves, superposed on the load it carries in use. The certificate design asks for exactly that
([certificate.md section 4](../design/certificate.md#4-what-an-additive-manufacturing-aware-certificate-needs): the
as-printed residual stress field carried into the structural analysis as an initial stress state). Until this section
nothing joined the two: the static analysis has no initial stress (`src/ctl/ops_project.c` lists "residual stresses from
the build" among what it leaves out, and `src/ctl/static_run.c` says so in every summary), and `lpbf_case_build` maps
the project's own supports and loads into the case (`static_model_build`, `StaticModel.fixed`, `nodal_force` and
`gravity`) and no stage ever applied them: the build ends on the plate or on the 3-2-1 hold. An agent could answer the
print and the proof load only separately (the cold-gas nozzle, [agent-pipeline.md](../agent-pipeline.md)).

**What the stage does.** `lpbf_build_run` takes an optional `service` object (`{}`: every mechanical condition of the
project). After the last stage the build reaches (the layers, the stress relief, the cut, the support removal), on the
same `LpbfModel`, so that the stress and, with plasticity, the equivalent plastic strain the build left are the start:

1. **What does not belong to the part is removed.** The part's elements that are not joined across faces, through the
   part, to its largest piece (`mark_islands`, as at the support removal): the stubs a cantilever cut leaves on the
   plate. Islands and the kerf are gone already. They leave as the cut's elements leave (`lpbf_remove`), and die at the
   service stored time.
2. **The part is released from what holds it.** If the plate still holds nodes of the part (no support removal freed
   it), the part is taken off the plate: it is held 3-2-1 on its lowest plane, the hold of section 12, and the forces
   the plate exerted on it are released onto it, which re-equilibrates in one step (with plasticity, the modified Newton
   loop of section 9): `lpbf_release_hold(m, hold)`. The forces released are the internal force of the accumulated
   stress at every component the plate held, which is the plate's reaction with the opposite sign; at the six
   components the 3-2-1 hold keeps, the hold takes its share back. A part that already stood 3-2-1 after its support
   removal releases nothing: that hold carries round-off (V12c). The state after this step is the **residual state**.

   *Amendment, 2026-11-05, after the first run of V19e.* This item first said that the forces released are those at
   the components that are no longer held, and the code did that. Then the released forces leave out the reactions at
   the six components the 3-2-1 hold keeps, so their resultant is minus those six reactions (32 N against a largest
   released nodal force of 41.7 N on the strip of V19e), and V19e's balance check failed although the plate's reactions
   do balance. The displacements and the stresses are the same either way, because a force at a held component does not
   enter the solve; only the record of what was released changes. The definition above is the corrected one, and
   `lpbf_release_hold` now releases at every component the old hold held. V19e's criteria are unchanged.
3. **It is mounted stress-free in the project's own fixed selections.** The held components become `StaticModel.fixed`
   at the part's nodes, the mask `static_model_build` builds for `analysis_run` from the same conditions
   (`lpbf_set_fixed`): a held component constrains its increment from now on, so nothing moves and no stress changes at
   the mount.
4. **It is loaded.** The project's loads as `analysis_run` applies them: `StaticModel.nodal_force` (forces, tractions
   and pressures as consistent nodal forces) and gravity from `StaticModel.gravity` (the project's gravity condition;
   none when the project has none) times the material's density, integrated over the part's elements with
   `hex8_body_load`, the routine `solid_solve` uses. One step, `lpbf_load(m, f)`: an external nodal force and no new
   strain. With plasticity on, J2 continues from the residual state, at the build's own tolerance.
5. **One more stored time** in `results.nvt`, after the build's: stage 3, named `service`. The build's own peaks and
   checks (`peak_von_mises_gauss_point`, `_part`, `_supports`, `checks.yield`, `YIELD_EXCEEDED`,
   `peak_von_mises_after_cut_mpa`, `largest_plate_reaction_n`, `solves`, `seconds`, `solver`) keep their meaning over
   the build's stored times and solves; the service has its own record. *Added 2026-11-05, after the review:* the
   results operations that take a stored time (`results_query`, `results_probe`, `results_render`, `results_export`)
   default to the last one, which in a run with `service` is the loaded part, not the as-built distortion;
   `results.service.as_built_time_index` names the build's last stored time (after the cut or the support removal,
   before the release and the load), to pass as `time_index` for the as-built state.
6. **The nominal static solve**, for comparison: `solid_solve` on the same elements of the part, at the nominal
   geometry, without residual stress, under the same fixture and loads (the part as designed, linear elastic). In an
   elastic build the service-only field (total minus residual) is the same linear solve on the same operator, so the
   two agree to round-off, and the difference is reported in every run.

**Inputs.** `service`: an object; `{}` takes the project's conditions (supports, loads, gravity). The result states the
acceleration and weight, or that the project has no gravity condition. The model description, and so the spec hash,
gains `service` only when it is asked for.

**Refusals, before any job (nothing is written).**

| Condition | Error |
|---|---|
| `service` with `adaptive_mesh` | `UNSUPPORTED` |
| the project has no supports, or supports that leave a rigid-body motion (the static model's `INSUFFICIENT_CONSTRAINTS`, which the build alone ignores because the plate holds the part) | `INSUFFICIENT_CONSTRAINTS`, the static model's own message |
| no load: no force, traction, pressure or gravity | `PRECONDITION_FAILED` |
| a prescribed displacement that is not zero, a frictionless support not normal to an axis, coupled or cyclic conditions (the build's solver takes held components only) | `UNSUPPORTED`, naming the condition |
| supports that stay on (`supports.remove` false) | `PRECONDITION_FAILED` |
| a support or a load whose selection lies wholly or partly on faces of elements the part no longer has in service: the kerf, a support element (an explicit support region), an island or a stub the cut or the support removal leaves apart from the part | `PRECONDITION_FAILED`, naming the condition, its selection, how many of its faces and what took them |
| a held or loaded node (a point support included) on no element of the part as it is used | `PRECONDITION_FAILED` |
| `service` given to `lpbf_compensate` or `lpbf_calibrate` | `INVALID_PARAMS` |

Elements that `floating: "defer"` never activates are known only during the run; a condition on them fails the job
with `PRECONDITION_FAILED` before the load step, and no result is written.

**A service step that does not converge keeps the build** (added 2026-11-05, after the review, and written before its
implementation). With plasticity on, the release from the plate and the load are modified Newton steps under the
build's own `plasticity.max_iterations` and `tolerance`. Until this addition a step of the stage that did not converge
failed the whole job, so a build that had converged was lost with it, and a load that yields can need more than the
default 80 iterations (the 400 N load of V19f needs about 100). Now the job completes with the build's results as the
same request without `service` gives them and the build's stored times only (no stage 3); `results.service` carries
`converged` false, the step it stopped in (`stopped_in`: `release` or `load`), the Newton iterations of the stage, the
`max_iterations` and `tolerance` it ran with, the last residual and the solver's message, the fixture and the loads
by name, the release record when the release converged and the load did not, and nothing measured on the unconverged
state (no peaks, yield margin, plastic strain, displacements, reactions or nominal solve); a
`SERVICE_NOT_CONVERGED` warning names `plasticity.max_iterations` (up to 200) and `tolerance`. A stage that converged
reports `converged` true. Every other failure of the stage (a condition on no element of the part, no 3-2-1 hold, a
linear solve that fails, memory) still fails the job.

**Results**, `results.service`: `stage` ("service"), `stage_index` (3), `stored_time_index`; `label` "model_only" with
`label_reason` (the inherent strain was fitted on distortion only, so the residual stress and therefore the as-built
margin are a model statement until a stress measurement is met; `lpbf_calibrate`'s own scope says its fit "is not
evidence about stress"); `release` (from the plate or not, the largest released nodal force and their resultant, what
the 3-2-1 hold carries after the release, the elements left on the plate, the largest displacement change); `fixture`
and `loads` (the conditions by name, the nodal resultant, the gravity vector and weight); `applied_resultant_n`,
`reaction_resultant_n` and their balance; `peak_von_mises` (over the Gauss points of the part: the largest total von
Mises, with the service-only and the residual-only von Mises at that same Gauss point, the element, its centre and the
Gauss point's position); the service-only and the residual-only peaks on their own, with where; `yield` (the assigned
material's yield strength at 20 degC with its source, else the plasticity's with its source, else not checked; the
margin `yield - peak` in MPa and the reserve factor `yield / peak`; a `SERVICE_YIELD_EXCEEDED` warning when the total
peak is above it; *added 2026-11-05, after the review:* the material record's own note on the value, when it has one,
as `yield.note`, because the yield is one isotropic number: the library's `alsi10mg_lpbf` gives 273 MPa as the mean of
the data sheet's 283 MPa in XY and 263 MPa in Z, so for a load along the build direction the margin against the Z value
is 10 MPa smaller than the one reported); the plastic strain the load added (its largest, where, and the total), or that the build is
elastic; the largest displacement, total and service-only; `nominal_static` (its Gauss-point peak and where, its
largest displacement, its solver, and the largest difference between the service-only stresses and its own, relative
to its peak); the Newton iterations, solves and equilibrium error of the stage; *added 2026-11-05, after the review:*
`converged` (the paragraph before this one) and `as_built_time_index` (item 5).

**Do `lpbf_solve` and `solid_solve` use the same element?** Checked in the code before the criteria were written. Both
assemble with `hex8_stiffness(X, D, formulation, ...)` and recover the stress at the 2 x 2 x 2 Gauss points with
`hex8_gauss_strain_stress(X, D, formulation, ...)` (`src/fem/solid.c` lines 281 and 381; `src/mech/lpbf_solve.c`
lines 56 to 71, which apply the same routines to unit displacements to build its per-shape operators). The formulation
is the request's: `lpbf_build_run` defaults to incompatible modes (`lpbf_parse_settings`) as `analysis_run` does
(`parse_settings`, `src/ctl/ops_analysis.c` line 54), and the service stage and its nominal solve both use the build's.
What differs is the order of the sums and the factorisation (the supernodal Cholesky against `solid_solve`'s direct
solver), which section 18 measured at 2.1e-15 to 5.5e-15 on its boxes (C1) and within 2.0e-11 on the nozzle's reported
numbers (C3). Gravity: `lpbf_solve` takes none, so the stage turns gravity into nodal forces with `hex8_body_load`, the
routine `solid_solve`'s assembly calls; the static solve takes `SolidLoads.gravity`. So the tolerance of V19a stays at
1e-8, about three orders of magnitude above what was measured; it was not derived from a run of this stage.

**Acceptance, written before the first run.** `tools/mechtest.c --lpbf-process` (V19a, V19b, V19c, V19e; part of
`mechtest --printing`), `tools/lpbfflow.py --service` and the full `tools/lpbfflow.py` (V19a through the operation,
V19d, V19f, V19g). E = 70 GPa, nu = 0.33, the direct solver, incompatible modes, in `mechtest`.

- **V19a, against the static solver.** A block 10 x 3 x 4 mm of 1 mm voxels standing on the plate, built in four layers
  with zero inherent strain, then the service stage with the face x = 0 held in x, y and z: (i) a load of
  (0, 0, -100) N spread over the face x = 10 mm as the consistent nodal forces of a uniform traction, gravity off;
  (ii) gravity alone, 9.81 m/s^2 along -z with a density of 2680 kg/m^3; (iii) both. Against `solid_solve` (the
  function `analysis_run` calls) on the same elements, the same held components and the same nodal forces, with gravity
  as `SolidLoads.gravity`: the largest difference of the displacement at the part's nodes at most 1e-8 of the largest
  static displacement, and of every Gauss-point stress component at most 1e-8 of the largest static component, in all
  three runs. **Through the operation** (`lpbfflow.py --service`): a project with a fixed and a force condition, and
  again with a gravity condition added, analysed by `analysis_run` and built by `lpbf_build_run` with a zero inherent
  strain and `service {}`: `service.max_displacement_service_only_mm` against the static summary's
  `displacement.max_magnitude_mm`, and `service.peak_von_mises_service_only.value_mpa` against
  `von_mises.gauss_point_max_mpa`, each within 1e-8 relative.
- **V19b, elastic superposition.** The block of V19a built in four layers with the inherent strain (-1e-3, -1e-3,
  -2e-3), elastic, then the service stage with run (iii)'s fixture and loads: total minus residual (the state the stage
  starts the load from) equals `solid_solve`'s field for the same loads within 1e-8, with V19a's measures; and the
  stage's own `nominal_static` difference is at most 1e-8.
- **V19c, plasticity in closed form.** The bar of V16 (6 x 1 x 1 mm, six elements, held in x at both ends with V16's
  lateral restraints), strained by -d with E d = 40 MPa so that it carries a uniform sigma_r = 40 MPa, uniaxial and
  below its yield sigma_y = 100 MPa (H = 5 GPa, the Newton tolerance 1e-12). Then the hold at x = 6 mm is replaced by
  `lpbf_set_fixed` (x held at x = 0 only, the lateral restraints kept) and `lpbf_load` pulls the end x = 6 mm by F along
  x (F / 4 at each of its four nodes). `lpbf_set_fixed` constrains increments and releases nothing, so the reaction
  sigma_r A the end carried stays on it as a dead load, the anchor force of a pre-tensioned bar: this construction gives
  a uniform residual stress, which a free bar cannot hold, and is what the closed form needs; the service stage itself
  never replaces a hold this way (it releases first, item 2). Statically determinate, so sigma_xx = sigma_r + F / A
  everywhere, and yield starts at F_y = (sigma_y - sigma_r) A = 60 N. (i) At F = (1 - 1e-6) F_y no Gauss point has
  plastic strain (exactly 0) and sigma_xx = sigma_r + F / A within 1e-9 relative, the other components below 1e-9 of
  it; (ii) at F = (1 + 1e-6) F_y every Gauss point has yielded (alpha > 0): the onset is located within 1e-6 relative;
  (iii) at F = 1.5 F_y, sigma_xx = 130 MPa within 1e-9 relative and the plastic strain at every Gauss point is the
  linear-hardening closed form (sigma_r + F / A - sigma_y) / H = 6e-3 within 1e-8 relative, all of it added by the
  load (the build added none).
- **V19d, refusals through the operation** (`lpbfflow.py --service`), each with its code, its message naming the
  reason, and no new job or run directory: `service` on a project with no supports (`INSUFFICIENT_CONSTRAINTS`, the
  message naming the service stage); with `adaptive_mesh` (`UNSUPPORTED`); a load whose selection lies partly on the
  kerf of a cantilever cut (`PRECONDITION_FAILED`, naming the load and the cut); a fixed selection wholly on an explicit
  support region that the support removal takes away (`PRECONDITION_FAILED`, naming the support removal); a project
  with supports and no load (`PRECONDITION_FAILED`); `supports.remove` false (`PRECONDITION_FAILED`); `service` given to
  `lpbf_compensate` (`INVALID_PARAMS`).
- **V19e, the release from the plate in closed form.** A strip 60 x 2 x 4 mm of 1 mm voxels on the plate, every element
  activated at once, its lower 2 mm strained +1e-3 and its upper 2 mm -1e-3 in x (two steps), then released by the
  stage (no load is needed for this check: `lpbf_service_release`). Free, it curls with the bimetal curvature
  3 (2 eps) / (2 H) = 0.75 per m, H = 4 mm (V4, V17): the curvature of a least-squares parabola through u_z of the top
  surface's nodes over the middle third (x from 20 to 40 mm) within 1 % of it (V4's tolerance); after the release the
  3-2-1 hold carries at most 1e-9 of the largest released nodal force, and the released forces' resultant is at most
  1e-9 of it (the plate's reactions to an eigenstrain balance).
- **V19f, the record** (`lpbfflow.py --service`): `results.service` carries every field listed above, the yield's
  source and `label` "model_only" with its reason; `stored_times` is the build's plus one, `stored_time_index` is the
  last, named `service`, stage 3; every key of the results other than `service` and `stored_times` (and the wall-clock timings) equals,
  value for value, the same request without `service`; `reaction_resultant_n` balances `applied_resultant_n` within
  1e-9 of it. With plasticity, a load above the yield adds plastic strain (`plastic_strain.added_peak` > 0) and one below
  it adds none.
- **V19g, nothing else changes.** A request without `service` gives a summary identical, key for key and value for
  value, to the code before this section (the head of `improve/lpbf-best-fit-deviation`, 4363d89) for every
  `lpbf_build_run`, `lpbf_compensate` and `lpbf_calibrate` job of a full `tools/lpbfflow.py` run, except the wall-clock
  times (keys `seconds`, `*_seconds`, `seconds_per_layer`) and the run's own directory and job identifiers: the
  same script runs against both servers and records each job's request and summary (`LPBFFLOW_RECORD`), and
  `tools/lpbfflow.py --compare A B` compares the two records. Every V1 to V18 check (`mechtest --printing`),
  `lpbfresultstest` and `lpbfflow.py` pass, and `mechtest --printing` prints the same numbers as before for every case
  that existed, apart from the round-off quantities section 18 lists. `mechtest --lpbf-process` and `--printing` run
  under `taskpolicy -b nice -n 19`, and `make test-quick` passes.

*Amendment to V19f, 2026-11-05, after the review and before the rerun.* The balance within 1e-9 was checked on the
elastic block only, while the first results table claimed it for V19f as a whole; the two plastic runs that V19f also
covers were not checked, and the review read 5.8e-8 in the record of the one above the yield. The 1e-9 is what a direct
linear solve gives, and it stays the criterion for elastic builds. With plasticity the stage ends where the modified
Newton loop stops, and the residual of the free equations it accepts stays in the record: the reactions' resultant
plus the applied one is the sum of that residual over the part's nodes (the internal forces of an element sum to zero),
and a sum of a vector field over N nodes is at most sqrt(N) times its norm. So for a plastic build the criterion is
|applied + reaction| <= sqrt(N) r + 1e-9 |applied|, with N the model's nodes (`model.nodes`, at least the part's) and r
the stage's `last_newton_residual_n`, provided the build itself added no plastic strain (each earlier step's residual
is then round-off), which the check asserts (`results.plasticity.peak_equivalent_plastic_strain` 0). The 5.8e-8 was
known when this was written; the bound comes from the loop's stopping rule and is not fitted to it. V19f is also
extended: `results.service.converged` is true, `as_built_time_index` is `stored_time_index - 1`, and `yield.note`
carries the library record's note (for `alsi10mg_lpbf`, "Mean of XY and Z.").

- **V19h, a service step that does not converge keeps the build** (`lpbfflow.py --service`; added 2026-11-05 after
  the review, written before its implementation). The plastic block of V19f under its 400 N load, which needs about
  100 Newton iterations, with `plasticity.max_iterations` 20, and the same request without `service`: both jobs
  succeed; `results.service.converged` is false, `stopped_in` is `load`, `max_iterations` is 20, `newton_iterations`
  is at least 20, `last_newton_residual_n` is positive and `error` says the step did not converge; `results.service`
  has none of `peak_von_mises`, `yield`, `plastic_strain`, `max_displacement_mm`, `reaction_resultant_n` and
  `nominal_static`; the warnings hold `SERVICE_NOT_CONVERGED` naming `plasticity.max_iterations`; `stored_times` equals
  the build's without `service` and `results.nvt` holds that many; every key of the results other than `service`
  equals the build without `service`, value for value, apart from the wall-clock timings.

**What was run (2026-11-05, on the development Mac: Apple M2, 8 GB, clang -O2 without fast-math, every run through the
wave's limiter at background priority, `taskpolicy -b nice -n 19`, so on the efficiency cores; the Surface node was
offline, and nothing here waits for it).**

| ID | Measured | Result |
|---|---|---|
| V19a | `mechtest`: (i) the end load: displacement 1.93e-14 and Gauss-point stress 2.98e-14 of `solid_solve`'s largest; (ii) gravity alone (weight 3.155e-3 N): 2.01e-14 and 2.58e-14; (iii) both: 1.97e-14 and 3.20e-14. Peak von Mises 106.7768 MPa in (i); the fixture's reactions balance the load (100 N against 100 N, the other components below 1.1e-11 N). Through the operation (`lpbfflow.py --service`), `analysis_run` against the service stage with a zero inherent strain: largest displacement 0.03290051963131115 against 0.032900519631307544 mm (1.1e-13 relative), Gauss-point peak 106.77683717358777 against 106.77683717357334 MPa (1.4e-13); with the gravity condition added 1.1e-13 and 1.3e-13 | pass |
| V19b | the block built with (-1e-3, -1e-3, -2e-3) and taken off the plate (largest released nodal force 88.06 N, their resultant 3.6e-12 N, the 3-2-1 hold after it 7.4e-12 N): total minus residual against `solid_solve`, displacement 1.97e-14 and stress 3.20e-14 of its largest; the stage's own `nominal_static` difference 3.20e-14. At the peak Gauss point: 109.12 MPa total, 100.75 MPa from the load, 11.42 MPa residual | pass |
| V19c | (i) at (1 - 1e-6) F_y the plastic strain is exactly 0 and sigma_xx = sigma_r + F / A within 3.7e-15, the other components below 1.4e-15 of it (one Newton iteration); (ii) at (1 + 1e-6) F_y the smallest plastic strain is 1.200e-8, which is the 60 Pa above yield over H (182 iterations); (iii) at 1.5 F_y sigma_xx within 4.5e-12 and the plastic strain 6.000000000e-3 against the closed form 6e-3 within 2.9e-11 (395 iterations); the build added none | pass |
| V19d | refused by name, each with no new run directory: no supports (`INSUFFICIENT_CONSTRAINTS`, "the service stage needs the part held as it is used, and the project's supports do not hold it: the model has no supports, so it can move as a rigid body"), no load, `adaptive_mesh` (`UNSUPPORTED`), `service` given to `lpbf_compensate` (`INVALID_PARAMS`), a load on the free end of the cut cantilever ("8 of the 16 faces of its selection 'tip' belong to elements that the cut removes (the kerf)"), `supports.remove` false, and a fixed selection on an explicit support region ("all 30 of the 30 faces of its selection 'bottom' belong to elements that the support removal takes away") | pass |
| V19e | the strip taken off the plate curls with 0.750000000 per m against 3 (2 eps) / (2 H) = 0.75 per m (4.0e-11 relative) over the middle third; the largest released nodal force 41.70 N, their resultant 4.0e-12 N, the 3-2-1 hold after the release 1.45e-9 N (3.5e-11 of it). The first run failed the balance check (a resultant of 32 N) for the reason the amendment under item 2 gives; the curvature and every displacement were the same in both runs | pass, second run |
| V19f | `lpbfflow.py --service`: every field present; `label` model_only with its reason; the yield of the library's `alsi10mg_lpbf` (273 MPa) with its Renishaw source; one more stored time, the last, stage 3 named service, and `results.nvt` holds it; every other key of the results equal to the same build without `service`; reactions balance the applied load within 1e-9. The block with the flow's tensor (-1e-3, -2e-3, -1e-2) and 100 N: peak 135.59 MPa total at a Gauss point near the clamped root, 98.62 MPa of it residual and 68.94 MPa from the load (von Mises does not add), nominal static peak 106.78 MPa, margin 137.41 MPa, reserve factor 2.01. With `plasticity {}` and a milder tensor (-1e-4, -1e-4, -2e-4): 100 N adds no plastic strain, 400 N adds 5.853e-3 (peak 285.63 MPa against the 273 MPa yield, hardening 2.16 GPa). *Rerun after the review (2026-11-05), with the checks the amendment adds:* `converged` true, `as_built_time_index` the stored time before the service one, `yield.note` "Mean of XY and Z."; the balance of the elastic block within 1e-9 as before, and of the two plastic runs, which the first version of this row claimed without a check, against the amended bound sqrt(N) r (N = 220): 100 N, 2.893e-11 N against 1.001e-7 N (r 7.23e-12 N, 2 iterations); 400 N, 2.336e-5 N, 5.84e-8 of the load and so above the 1e-9 first written, against 1.370e-3 N (r 9.23e-5 N, 100 iterations); every other number as above | pass; the plastic balance under the amended criterion, and it fails the 1e-9 as first written |
| V19h | `lpbfflow.py --service`: the 400 N load with `plasticity.max_iterations` 20 and the same request without `service`: both jobs succeeded; `converged` false, `stopped_in` load, 21 Newton iterations in the stage (1 of the release, 20 of the load), last residual 3.588 N against 98.60 N at the start of the step, the solver's message; none of the peak, yield, plastic strain, displacement, reaction and nominal records; `SERVICE_NOT_CONVERGED` naming `plasticity.max_iterations`; 4 stored times with and without `service`, and `results.nvt` holds 4; `as_built_time_index` 3; every other key of the results equal to the build without `service` | pass |
| V19g | the full `tools/lpbfflow.py` run against the base server (built from 4363d89) and against this one, each recording its jobs (`LPBFFLOW_RECORD`): `--compare` found 43 of 43 jobs of the base run (34 `lpbf_build_run`, 8 `lpbf_compensate`, 1 `lpbf_calibrate`) identical in every key and value apart from wall-clock timings; the new run's one further request without `service` is V19f's own reference build. `--compare` reports a change of one unit in the last place of one number (checked once by hand on an altered copy of the record). The first version of this row said pass although its last clause, `make test-quick` passes, was not met (28 of 29 steps, see below). *Rerun after the review (2026-11-05), with the final binary:* the full `lpbfflow.py` again, recording its jobs: `--compare` against the same base record, 43 of 43 identical apart from wall-clock timings (the two further requests without `service` are the references of V19f and V19h); `mechtest --printing` 109 passed with every line the same as before apart from seconds; `lpbfresultstest` 41 passed, output identical; `make test-quick` all 29 steps passed (225 s) | first run: fail on the `make test-quick` clause, the rest met; rerun after the review: pass |

Counts: `mechtest --lpbf-process` 25 passed, 0 failed (16 before this section); `mechtest --printing` 109 passed, 0 failed
(100 before), and every line it prints for the cases that existed is the same as the run of the code before this
section (the base binary built from 4363d89 in the same worktree), apart from wall-clock seconds; `lpbfresultstest` 41
passed, its output identical to the base's; `lpbfflow.py --service` 94 passed, 0 failed; the full `lpbfflow.py` 594
passed, 0 failed (the base server 488 passed, 0 failed: the 94 service checks are the difference, together with the
`job_status` polls the flow counts, whose number follows how fast the jobs finish). The tool definitions grew by 1 993
characters (default profile 385 010 to 387 003, design profile 212 179 to 214 172, measured with `tools/list` on the two
servers). After the review: `lpbfflow.py --service` 108 passed, 0 failed (the 14 more are the amended V19f's and V19h's);
the full `lpbfflow.py` 605 passed, 0 failed; `mechtest --printing` 109 and `lpbfresultstest` 41 as before. The review's
changes add 205 characters to the schema's text (measured on `src/mech/mech_ops_schema.json`, not with `tools/list`).

`make test-quick` (the temporary folder given by its real path, as the integration lane asks until TASKS.md T26 is
fixed), twice. First run: 27 of 29 steps passed (233 s); `campaigntest` failed only L3, because the tier does not build
`build/labprobe` (built, `campaigntest` alone passed 318 of 318), and `ctltest` failed six control socket framing
checks (`tools/ctltest.c` lines 211 to 226: a request split over three writes, pipelined responses, notifications,
duplicate ids). Second run, with `build/labprobe` built: 28 of 29 passed (228 s), `ctltest` the one failure, with the
same six checks. They are not this section's: `src/net` and `tools/ctltest.c` are unchanged, and the `ctltest` of the
sibling worktree `improve/lpbf-best-fit-deviation`, built without this section, fails the same six on this Mac, with
the temporary folder as given, resolved, or `/tmp`. After the review (2026-11-05): `ctltest` alone through the limiter failed the same six again at 14:02, and so
did the main checkout's own `build/ctltest` of 2026-09-29 (41 passed, 6 failed, the same framing checks at its line
numbers); then `make test-quick`, the temporary folder resolved, passed all 29 steps in 225 s at about 14:17, `ctltest`
50 of 50 and `campaigntest` 318 of 318 among them, and `ctltest` alone passed 50 of 50 at 14:18 (load average 12.6).
The framing checks fail intermittently on this shared laptop, with binaries from before this section too; nothing of
this section touches them.

Found on the way, recorded and not changed: (1) a load that yields the part needs more modified Newton iterations than
the default 80 of `plasticity.max_iterations` (the 400 N load on the block needed 100 at the default tolerance 1e-6; the
loop contracts by about 0.87 per iteration there), so the flow gives `max_iterations` 200, the schema's maximum, and a
service load far into yielding may need a looser tolerance (since the review such a load no longer fails the job: the
build is kept and `results.service.converged` is false, V19h); (2) the residual state the load starts from is reported
(its peak, and its share at the peak point) but not stored as a field of its own in `results.nvt`: the stored times are
the build's and the service total; (3) on this Mac at background priority `lpbf_supports_generate` for tree supports
took 20.1 s against `mcptest`'s 20 s response limit, which the load average did not stretch, so the full flow was run
with `LPBFFLOW_SLOW=4` (a floor on that stretch, in `tools/lpbfflow.py`).

**What it is not.** No contact with the fixture (a held component is rigid and bonded), no preload or bolt, no load
history beyond one step (a load that yields is applied once, not cycled), no temperature in service, no fatigue, no
directional yield (one isotropic number, whose note `yield.note` repeats), and no validation: the margin is a model
statement about a model's residual stress.

**On the merged tree (2026-11-05, evening).** This section was merged into `improve/wave-int` (fcd2fd9) after the
wave's other packages, among them the supernodal Cholesky that `solid_solve` now factors with
(`improve/snchol-engine-direct`), and section 21 was merged on top (32a8e3f), both without a conflict. Rerun there on
this Mac through the limiter, no criterion amended: `mechtest --lpbf-process` 35 passed, V19a's three cases within
2.2e-14 to 2.8e-14 of `solid_solve` (2.6e-14 to 3.2e-14 on this section's branch) and V19b within 2.8e-14, every other
line identical; `lpbfflow.py --service` 108 passed, the peaks of `analysis_run` and the stage 7.4e-14 apart (1.4e-13
before); the full `lpbfflow.py` 730 passed (the count follows the `job_status` polls). Of its seven requests with
`service`, which V19g leaves out of `--compare`, every number of the stage itself is identical to the record of
section 21's review; only `results.service.nominal_static` moves: its values by at most 1.5e-12 relative (the cut
cantilever; 6e-14 on the block), and on the block the element its peak is named in, from (-4.5, -1.5, 3.5) to (-4.5,
0.5, 0.5) mm. The block is loaded across its axis, the two elements are each other's image under a half turn about it,
and their peaks are equal to round-off, so which one is named follows the factorisation's round-off. `make test-quick`
passed all 33 steps (docs/release/GATES.md).

## 20. The form deviation after a best-fit alignment (2026-11-04)

**Why.** Every distortion number of a build is a displacement in the plate's frame, or in the 3-2-1 hold's frame once
the part has left the plate on its supports (sections 12 and 15), and the compensation of section 17 measures and
corrects its deviation in the same frame. A part freed by the cut or by the support removal tilts as it springs back,
so part of its largest |u| is rigid motion, which says nothing about its tolerance. An inspection (a coordinate measuring
machine, or the deviation report of a commercial tool) compares the part with the design after a best-fit or a datum
alignment. The 3-2-1 hold removes rigid motion too, but in an arbitrary way, pinned to three nodes. And in the build
frame `lpbf_compensate` also pre-tilts the CAD to undo a rigid spring-back, which corrects the placement and not the
shape.

**The fit.** `lpbf_best_fit()` (`src/ctl/lpbf_results.c`) finds the rotation R and the translation that bring n nominal
points `x_i` closest, in the least-squares sense with equal weights, to their displaced positions `x_i + u_i`. It uses
the correspondences the displacement field gives (point i goes to `x_i + u_i`) and Horn's closed form (B. K. P. Horn,
"Closed-form solution of absolute orientation using unit quaternions", J. Opt. Soc. Am. A 4 (1987) 629-642): with `x̄`
and `ū` the means, `a_i = x_i - x̄` and `M = Σ a_i (a_i + u_i - ū)^T`, the rotation's unit quaternion `q = (w, v)` is
the eigenvector of the largest eigenvalue `λ1` of Horn's symmetric, traceless 4 x 4 matrix `N(M)`, found by cyclic
Jacobi rotations run to full precision (no new dependency). `R - I` is formed from the quaternion directly,
`2 ([v]x² + w [v]x)`, so the small rotations of a distortion lose no digits to a subtraction from 1. Reported:

- the form deviation of every point, the as-built point aligned back onto the design minus its nominal position, in the
  design frame: `e_i = R^T (u_i - ū - (R - I) a_i)`; its largest magnitude, where (the nominal position) and its vector,
  and the RMS of `|e|` over the points, beside the RMS of `|u|` before the alignment;
- the rotation, its angle in rad (0 to pi) and its unit axis, about the nominal centroid `x̄`, in the frame of the raw
  numbers; and the translation of the centroid, `ū`;
- the relative eigenvalue gap `g = (λ1 - λ2) / λ1` of N, and whether the fit is conditioned.

**Conditioning, and the threshold.** For a rigid motion of points whose second moments about their centroid are
`s1 >= s2 >= s3` (sums of squares along the principal axes), the eigenvalues of N are `s1 + s2 + s3`, `s1 - s2 - s3`,
`s2 - s1 - s3` and `s3 - s1 - s2`, whatever the rotation, so `g = 2 (s2 + s3) / (s1 + s2 + s3)`. It is 4/3, its
largest value, for a set without a preferred direction (the surface of a sphere, a cube), and 0 for points on a straight
line, about which the rotation is undetermined; a small deformation moves it by its own order. The round-off of the
computed quaternion is about the machine epsilon over g. **The fit is ill-conditioned when g < 1e-6**: then no rotation,
no translation and no aligned number is returned, only g and the threshold, so a rotation is never given silently, and
`lpbf_compensate` with `alignment: "best_fit"` is refused by name (code `PRECONDITION_FAILED`, the message beginning
"alignment best_fit is refused: the best-fit rotation is ill-conditioned"); with the default alignment the loop runs as
before and its records say that the fit is ill-conditioned. Below 1e-6 the points lie within about 5e-4 of their length
of a line (`g ≈ 4 w² / L²` for a bar of width w and length L) and the round-off of the rotation passes about 2e-10 rad.
A voxel part has a cross-section of at least one element, so it does not reach the threshold below a length of about
2000 elements: the threshold refuses near-lines only.

The proposal behind this section (the improvement survey of 2026-11-04) named a near-symmetric set, points on a sphere,
as the case that trips the threshold. That holds for a fit without correspondences (a measuring machine fitting a surface
to a surface, where a sphere turns freely about its centre). With the correspondences of a displacement field a sphere
is the best-conditioned set there is (g = 4/3), and the degenerate set is a line. BF3 below tests both, and the sphere
is expected not to trip.

**Where it is used.**

1. Every build summary (`results.distortion[]`, every state): each state's record gains `best_fit`, over the same nodes
   as the raw numbers (the nodes of the part's elements in that state; supports, islands and removed elements
   excluded): `conditioned`, `nodes`, `max_deviation_mm`, `max_at_mm`, `max_vector_mm`, `rms_deviation_mm`,
   `rms_before_alignment_mm`, `rotation_angle_rad`, `rotation_axis`, `about_mm` (the centroid), `centroid_translation_mm`,
   `eigenvalue_gap_relative`, `eigenvalue_gap_threshold` and `definition`. The raw numbers keep their keys and values.
   The fit is over nodes and not over the surface because the nodes are what the raw numbers count, and the surface of
   an adaptive mesh would need its hanging faces; on a uniform mesh every node weighs alike, so the interior counts as
   much as the skin, which an inspection does not do. The compensation's fit (below) is over the surface.
2. `lpbf_compensate`, `compensation.alignment`: `"build_frame"` (the default: the loop, its stop, its choice of the best
   build and every number of section 17 unchanged) or `"best_fit"`. In both modes each build's deviation `d_k` at the
   counted vertices of the STL (section 17) is fitted, with the vertices' nominal positions interpolated in the mesh as
   `d_k` is, and every iteration's record gains `aligned_max_deviation_mm`, `aligned_rms_deviation_mm`,
   `aligned_relative_to_nominal` and `best_fit` (the rotation, the translation, g), and every location gains
   `aligned_deviation_mm` and `aligned_magnitude_mm`; the raw `max_deviation_mm` and the rest keep their meaning. With
   `"best_fit"` the loop corrects the form deviation `e_k` and not the placement: `m_{k+1} = m_k - alpha e_k` on the
   part's nodes, where `e_k` at a node is the fit's form deviation there (an affine function of the node's nominal
   position plus `R^T d_k`, so it interpolates to every vertex exactly as that vertex's own); the best build is the one
   with the smallest largest form deviation, and `compensation.tolerance` stops the loop on it. The compensated STL is
   written as before, in the body's file frame and units. The pictures show the as-built surface aligned onto the
   design, coloured by its form deviation. The summary says `alignment` and `selected_by` and adds
   `aligned_max_deviation_nominal_mm`, `aligned_max_deviation_best_mm` and `aligned_residual_fraction`. With
   `"best_fit"`, an ill-conditioned fit fails the job after its first build (the counted vertices are known only once
   the build has found the part's elements), and stops the loop if it happens at a later build.

**What it is not.** No datum alignment (three named selections held 3-2-1, as a drawing's datums would be), no fit of a
surface to a surface without correspondences, no weighting. A best fit hides a real misplacement of a part that is
machined in the plate's frame, which is why the raw numbers stay beside the aligned ones in every record.

Every counted point weighs alike (added 2026-11-05, after a review, to say what that implies). In the compensation the
points are the STL's vertices, so its aligned numbers (the rotation, the form deviation, and with best_fit the stop and
the choice of the best build) depend on how the STL is tessellated: a finely faceted feature has many vertices and pulls
the fit towards itself, and `compensation.refine_to`, which splits the long edges, adds vertices where the triangles
were large and so changes the aligned numbers of the same part. Section 17's raw RMS deviation is a mean over the same
vertices and depends on them in the same way; its largest deviation does not. An inspection fits by surface area; a
fit weighted by each vertex's share of the surface is left open. In the build summary the points are the mesh's nodes
(item 1 above).

**Acceptance, written before the first run** (`tools/lpbfresultstest.c` BF1 to BF4, and BF5 added on 2026-11-05, part of `make test-quick`;
`tools/lpbfflow.py --compensate` F1 to F8).

- **BF1, a rigid motion recovered.** 400 points spread through a box 30 x 10 x 8 mm with its low corner at
  (50, -20, 3) mm by a fixed pseudo-random sequence, moved by a rotation of 0.01 rad about the axis (1, 2, 3)/sqrt 14
  through the origin and then the translation (0.1, -0.2, 0.05) mm. The fit is conditioned; the angle is within 1e-12 of
  0.01 rad (relative), the axis within 1e-12 (distance of the unit vectors), every entry of R within 1e-12 x 0.01 of
  the applied rotation's, the centroid's translation and the translation t of `y = R x + t` each within 1e-12 of its
  magnitude, and the largest form deviation is at most 1e-15 m.
- **BF2, a bent beam against an independent fit.** The nodes of a beam 24 x 4 x 5 mm (49 x 5 x 6 points: x from 0 to
  24 mm, y from -2 to 2 mm, z from 0 to 5 mm) bent by `u_z = kappa x^2 / 2` with kappa = 1/576 per mm (0.5 mm at the
  free end), then moved rigidly (0.004 rad about the axis (-0.3, 1, 0.2), then (0.02, 0.01, -0.03) mm). The
  independent solution: the points are symmetric in y and the bend does not depend on y, so the best rotation is about
  y and the fit is the plane least-squares problem of the bent points in x and z, whose closed form is
  `phi = atan2(Σ (b_x a_z - b_z a_x), Σ (a_x b_x + a_z b_z))` with a and b the centred nominal and bent coordinates.
  The test computes its residual `r_i = b_i - R_y(phi) a_i` directly, without Horn's matrix. Criterion: the form
  deviation `lpbf_best_fit` gives for every point equals `R_y(phi)^T r_i` within 1e-12 of the largest `|r_i|`, and so
  do the largest and RMS form deviation. The survey asked for agreement with the residual of the parabola about its
  best line; that is the linearised problem, which leaves out the finite rotation's motion along the beam and the
  beam's thickness. Both are part of the exact discrete fit and change it at the percent level here, so 1e-12 is
  possible only against the exact fit. Printed, without a criterion: the parabola's residual about its best line and
  its continuous limit `kappa L^2 / 12` at the ends.
- **BF2b, the linear limit.** The same 49 x 5 points at z = 0 only (a plate, so the thickness drops out) and
  kappa L = 1e-6: the largest form deviation equals the largest residual of the parabola about its best line (z alone,
  least squares over the same points) within 1e-5 relative (the neglected terms are of the order of kappa L).
- **BF3, conditioning.** (a) 300 points along a 20 mm segment in an oblique direction, each offset across it by at most
  1e-4 of the length (g about 4e-8), moved rigidly: the fit says not conditioned with g below 1e-6, returns no rotation
  (angle, axis, translation and aligned numbers are NaN; its JSON has none of their keys) and its refusal text names g
  and the threshold. (b) The same points exactly on the line, and sets of 0, 1 and 2 points: not conditioned. (c) A bar
  of points whose width is 2e-3 of its length (g about 1.6e-5): conditioned. (d) 400 points on a sphere of radius 5 mm
  (a Fibonacci lattice) moved as in BF1: g at least 1.3, conditioned, the motion recovered as in BF1 (1e-12, form
  deviation at most 1e-15 m).
- **BF4, the compensation's update on a pure tilt.** The nodes of a box mesh 24 x 4 x 5 mm of 1 mm elements, with
  "vertices" at points inside its boundary elements whose nominal positions and deviations are interpolated trilinearly
  as `src/geom/stlmorph.c` does; a nodal deviation that is a rigid motion (0.002 rad about y through the low corner,
  then (0.01, 0, -0.02) mm). Through the functions the loop calls (`lpbf_best_fit` over the vertices, then
  `lpbf_best_fit_form` at every node): the largest nodal form deviation, the update best_fit would make with alpha 1,
  is at most 1e-12 of the largest `|d|`. With a bend `kappa x^2 / 2` (0.05 mm at the end) added, the form deviation
  interpolated from the nodes to every vertex equals the fit's own form deviation at that vertex within 1e-12 of the
  largest. No build gives a pure rigid deviation, so this closed form is checked on the functions and not through the
  flow, as the survey had asked; the flow checks the loop (F4 to F7).
- **BF5, the loop's decision on an ill-conditioned fit** (added 2026-11-05, before its first run, after a review found
  that no run reached the refusal or the later stop, and that the stop text was written into a field of 256 characters
  and cut short). The decision moves into one function, `lpbf_compensate_fit_gate()`, which the loop calls with each
  build's fit, and BF5 calls it on fits made by `lpbf_best_fit`: BF1's box (conditioned), BF3 (a)'s near-line and a set
  of 2 points (not conditioned). (a) With alignment build_frame it goes on for all three, at the first build and at a
  later one. (b) With best_fit it goes on for the box at the first build and at a later one. (c) With best_fit at the
  first build the near-line and the 2 points are refused with the code `PRECONDITION_FAILED`; the message begins
  "alignment best_fit is refused: the best-fit rotation is ill-conditioned" for the near-line and names the threshold
  (1e-6), and begins "alignment best_fit is refused: the best-fit rotation is undetermined" and names "three or more"
  for the 2 points; both name the number of vertices and end with "(lpbf-build.md section 20)". (d) With best_fit at
  the second build the same two fits stop the loop, with a text beginning "the best-fit alignment became
  ill-conditioned at build 2" that names the threshold for the near-line and "three or more" for the 2 points.
  (e) The longest texts the gate can write (2147483647 points and a gap printed as 9.99e-07) come out whole: the stop
  text ends with the why-text's closing words and is shorter than the summary's `stopped_by` field
  (`LpbfCompensation.stopped`), and the refusal ends with "(lpbf-build.md section 20)" and is shorter than the job's
  error message (1024 characters). Not covered by BF5 or by any run: the loop's call of the gate during a job, and the
  job ending with the gate's code. No part a session can build reaches g < 1e-6 (a voxel part would need about 2000
  elements along it), so those few lines of the loop stay unexercised.
- **F1.** An `alignment` other than the two names is refused (`INVALID_PARAMS`) and the refusal names both.
- **F2, the default unchanged.** With the default alignment every number that `lpbfflow --compensate` prints for A1 to
  A3, K1, K2, B and C equals the run of the code before this section to the digits printed (build seconds excepted),
  and every check of section 17 passes.
- **F3.** At every build of every compensation in the flow, in both modes, the aligned RMS deviation is at most the raw
  RMS deviation times (1 + 1e-12): the least squares includes the identity.
- **F4, case B on the aligned metric, with best_fit.** Case B's cantilever with `alignment: "best_fit"`, alpha 1, at
  most 3 updates: the best build's largest form deviation is at most 10 % of the nominal build's largest form
  deviation; `best_iteration` is the build with the smallest largest form deviation; the summary says `best_fit`.
- **F5, case B on the raw metric.** With the default alignment, section 17's criterion for B stands as it is, on the
  raw metric (the best build at most 10 % of the nominal build's largest raw deviation, also at the free end). With
  best_fit the raw deviation is not a target, because what remains of it is the rigid placement: the best build's
  largest form deviation is at most 10 % of its own largest raw deviation.
- **F6, the tolerance stop.** Case B with best_fit, one update allowed and the tolerance halfway between the nominal
  build's largest form deviation and its largest raw deviation (both from F4's first build): the loop stops after one
  build with `converged: true`, best iteration 0, no compensated STL, and `stopped_by` naming the form deviation. The
  raw deviation does not meet that tolerance, so in the build frame the loop would have gone on.
- **F7, the file frame.** In both modes for case B, every vertex of the compensated STL lies inside the input STL's
  bounding box (in the file's own frame and units, mm) widened by 1.5 times the largest pre-deformation of the best
  build plus 1e-5 mm, and every face of its box lies within that distance of the input's. The build frame is shifted
  from the file frame by 12 mm in x and 2 mm in y here, so an STL written in the build frame, or in metres, fails.
- **F8, the build summary.** One `lpbf_build_run` of case B's cantilever: every state in `results.distortion` carries a
  conditioned `best_fit` beside its raw keys, with `rms_deviation_mm` at most `rms_before_alignment_mm`. Once, outside
  the flow, the raw records of that build are compared with the code before this section: every raw key and value
  equal.
- **Q.** `make test-quick` passes at background priority.

Case B's convergence is stated per metric, as the survey's review asked: on the raw metric in the build frame (F5,
section 17's criterion) and on the aligned metric with best_fit (F4). They are not compared with each other.

**Results (2026-11-04, this Mac, Apple M2, at background priority while other sessions built and tested; clang -O2,
no fast-math).** Every criterion above is met except Q in its first two runs; a third run on 2026-11-05 passed with
the temporary folder given by its real path, as the end of these results describes. (This sentence said "Every
criterion above is met" until 2026-11-05, while the paragraph on Q below already said that Q was not met; a review
pointed out the contradiction.)

`./build/lpbfresultstest`: 33 passed, 0 failed (the 20 of section 15 and 13 new). On 2026-11-05, with BF5: 41 passed,
0 failed, BF1 to BF4 printing the same numbers as below.

| Check | Criterion | Result |
|---|---|---|
| BF1 box of 400 points, 0.01 rad and a translation | 1e-12; form deviation <= 1e-15 m | g 0.306; angle 5.2e-16, axis 5.2e-16, R 5.2e-16 of the angle, centroid translation 7.6e-16, t 1.9e-15; form deviation 2.6e-19 m |
| BF2 bent beam 24 x 4 x 5 mm against the exact plane fit | 1e-12 of the largest residual | g 0.179, phi -1.968e-2 rad, largest form deviation 0.108872 mm; worst point 8.1e-15, largest 1.6e-15, RMS 0 |
| BF2b the plate at kappa L = 1e-6 against the parabola about its best line | 1e-5 | 2.96e-11 (1.958333e-6 mm both) |
| BF3 (a) near-line, width 1e-4 of the length | not conditioned, no rotation, says why | g 3.84e-8: not conditioned, NaN, no keys, the text names g and 1e-6 |
| BF3 (b) the line; 0, 1 and 2 points | not conditioned | g 1.7e-16; each refused, "three or more are needed" |
| BF3 (c) bar 2e-3 of its length wide | conditioned | g 1.59e-5, conditioned |
| BF3 (d) 400 points on a sphere | g >= 1.3, recovered as BF1 | g 1.3332; angle 3.5e-16, axis 1.0e-15, R 1.0e-15, translations 2.9e-16 and 2.3e-16; form deviation 2.0e-19 m |
| BF4 pure tilt, 696 vertices on a 24 x 4 x 5 mm box | update <= 1e-12 of the deviation | 9.6e-20 m, 1.4e-15 of 7.09e-5 m |
| BF4 with a bend, nodes interpolated to the vertices | 1e-12 | 1.2e-15 |
| BF5 (a), (b) build_frame on all three fits, best_fit on the box, builds 1 and 2 | goes on, no code, no text | goes on in all 8 calls (6 with build_frame, 2 with best_fit) |
| BF5 (c) best_fit, first build: the near-line (g 3.84e-8) and 2 points | refused, `PRECONDITION_FAILED`, the stated texts | both refused with the code; the near-line names 3.84e-08 and 1e-6, the 2 points "three or more", both "over the 300 (2) vertices" and "(lpbf-build.md section 20)" |
| BF5 (d) best_fit, second build: the same two fits | the loop stops, the stated texts, within `stopped` | both stop "at build 2"; the near-line's text is 301 characters, which the old field of 256 cut |
| BF5 (e) the longest texts (2147483647 points, g 9.99e-07, build 11) | whole, within their fields | stop text 308 characters of 511, refusal 386 of 1023, both ending with their closing words |

Not a criterion, printed by BF2: the parabola's residual about its best line (z alone, the linearised problem) leaves
0.081597 mm at the ends, 25 % below the exact fit's 0.108872 mm, and its continuous limit `kappa L^2 / 12` is 0.083333
mm. **Correction of the text above, 2026-11-04, after the run:** BF2's explanation said the two neglected effects change
the fit "at the percent level here"; they change it by 25 %. The field `u_z = kappa x^2 / 2` alone keeps every
cross-section upright, so the rotation that follows the beam's mean slope (0.0197 rad) moves its top and bottom fibres
along x by up to 0.0197 x 2.5 mm = 0.049 mm, which the field does not do, and that x residual is part of the exact fit.
The criterion, against the exact plane fit, is not affected.

`python3 tools/lpbfflow.py --compensate`: 95 passed, 0 failed (70 before this section, the same 70 among them); run
again after F3 was moved behind case C so that it covers every compensation, 89 passed, 0 failed (the count includes
one check per `job_status` poll, so it varies with how long the jobs take, as section 18 notes). F3's numbers below are from the
summaries the first run kept, which cover all 8 compensations; the second run's F3 check over the same 21 builds passed.

- F1: `alignment: "datum"` refused with `INVALID_PARAMS`, naming both alignments.
- F2: the 18 lines the run before this section printed for A1 to A3, K1, K2, B and C (81 numbers, build seconds
  excepted) appear unchanged and in order in the run after it (`build/base_compensate.log` against
  `build/new_compensate.log` of the worktree), and the 70 checks of section 17 pass.
- F3: over the 21 builds of the 8 compensations the aligned RMS is at most the raw RMS, the largest ratio 0.9983 (the
  nominal build of K2), the smallest 0 (best_fit's converged builds).
- F4: case B with best_fit, form deviation 0.043856 mm (nominal) to 6.12e-4, 6e-6 and 8.6e-8 mm (1.4 %, 0.014 % and
  2e-6 of nominal); best iteration 3, the smallest; the summary says best_fit.
- F5: with best_fit the best build keeps 0.037604 mm in the build frame, a rigid motion of 1.827e-3 rad about -y (the
  nominal build's fit turns by 1.821e-3 rad); its form deviation is 2.3e-6 of it. With the default, B is as recorded
  in section 17 (0.079747 mm to 9.19e-4, 9e-6 and 0 mm, free end 0.06999 mm to 3.5e-4 mm and below).
- F6: tolerance 0.061801 mm, between the form deviation 0.043856 mm and the raw 0.079747 mm: converged after one build,
  best iteration 0, no compensated STL, stopped by "the largest form deviation after the best-fit alignment reached the
  tolerance".
- F7: both compensated STLs of B lie in the input's box in mm within the stated margin. The best_fit geometry moves the
  surface by at most 0.044 mm, the build frame's by 0.080 mm: the build-frame compensation also pre-tilts the CAD.
- F8: the cantilever's build summary, after the build: raw largest 0.010640 mm, after the fit 0.012894 mm, RMS 0.004698
  against 0.006162 mm, rotation 3e-18 rad (the plate holds it); after the cut: raw 0.079747 mm, after the fit 0.044886
  mm, RMS 0.018172 against 0.026700 mm, rotation 1.8876e-3 rad about -y, g 0.158. The one comparison outside the flow
  (the same build through the binary before this section and the one after it, by a script run once): both states'
  raw records equal in every key and value; of the other result keys only `seconds` and `solver` (timings) differ.

The largest form deviation can exceed the largest raw one (0.012894 against 0.010640 mm after the build above, and
0.012416 against 0.011401 mm for the nominal bridge C): the least squares makes the RMS smallest, not the largest
value. Only the RMS is bounded by the raw one (F3).

Q, `make test-quick` at background priority: **not met as written**, because neither of two runs was clean, although no
failing check is in this package's code. Run 1: 28 of 29 steps passed, `lpbfresultstest` (33 passed) among them;
`campaigntest` failed L3, because a fresh worktree has no `build/labprobe` and the tier does not build it, and C9, the
campaign recorder writing a workspace file as an absolute path when the temporary folder is reached through the /var
symlink of macOS (the same C9 failure is in the logs of two other worktrees of this wave that do not touch this code);
with `build/labprobe` built and `TMPDIR` resolved to its real path, `campaigntest` passes 318 of 318. Run 2, with that
`TMPDIR`: 28 of 29 again, `campaigntest` passing, and `ctltest` failing 6 framing checks of the control socket. Those had
passed 50 of 50 in run 1 with the same binary; they then failed the same way when run alone with the usual `TMPDIR`, and
failed identically within the same hour in the test-gates worktree, which has none of this package's changes.

Not run: the whole of `tools/lpbfflow.py` (its build, cut, plasticity, supports and calibration sections take far longer
on this shared Mac). Its distortion checks read keys that are unchanged here, and F8 above compares the raw records of a
build before and after this section.

**After the review, 2026-11-05 (this Mac, at background priority).** The changes: BF5 and the gate it tests, the stop
text's field enlarged from 256 to 512 characters, the paragraph on vertex weighting above, and the schema's text (the
`best_fit` record named in `lpbf_build_run`'s description, the weighting in `compensation.alignment`'s). What was run:

- `./build/lpbfresultstest`: 41 passed, 0 failed (BF5's rows are in the table above).
- `python3 tools/lpbfflow.py --compensate`: 91 passed, 0 failed (`build/fix_compensate.log` of the worktree). The 18
  lines of the run before section 20 (81 numbers, build seconds excepted) appear unchanged and in order (F2), and every
  line printed, F4 to F8 and both modes of case B included, equals the run of 2026-11-04 (`build/new_compensate2.log`)
  apart from build seconds and the check count; this run also prints F3's line, the largest aligned RMS over raw RMS
  0.998285 over 21 builds of 8 compensations.
- Q, `make test-quick`, run a third time with `TMPDIR` set to the real path of the temporary folder (the /var symlink
  of macOS resolved, for campaigntest's C9) and `build/labprobe` already built in the worktree (for L3): all 29 steps
  passed in 209 s after the build (`build/fix_test_quick.log`), `lpbfresultstest` with 41, `ctltest` with 50 of 50 and
  `campaigntest` with 318 of 318 among them. With the usual `TMPDIR`, C9 is expected to fail as in run 1; that was not
  rerun.

Still not exercised by any run: the loop's call of the gate during a job and the job ending with its code (BF5 says
why), and the whole of `tools/lpbfflow.py` beyond `--compensate`.

## 21. A scan-strategy inherent strain: the hatch angle of every printed layer, shear, and any angle on the plate (2026-11-05)

**Why.** Until this section a build applied one constant tensor of three normal components to every layer, and knew
two part orientations: `build_orientation` `X` or `Y`, an exchange of `exx` and `eyy` (section 7). The shared solver's
eigenstrain has six components (`SolidLoads.eps0`), and `lpbf.c` filled only the first three. A strategy that turns
the hatch between printed layers (67 degrees, 90 degree alternation) had no representation, and a part turned to
another angle on the plate could not be simulated. Commercial part-scale simulators describe a scan pattern by a
strain coefficient along and one across the scan vectors, a starting angle and a rotation per layer (Ansys Additive
Print's scan-pattern mode, in its public documentation). This section adds that description, as part (1) of GOALS.md
G20 step 9 (the transfer law); the law's fit and the blind scoring wait for the compute node and the owner.

**Conventions.** Angles are in degrees, in the machine frame: X and Y the plate's axes, Z the build direction (up),
an angle measured from machine +X toward machine +Y (counterclockwise seen from above). `R(a)` is the rotation by `a`
about +z. Strain components are **tensor** components `[xx, yy, zz, xy, yz, zx]` (`eps_xy = gamma_xy / 2`) in every
input, every output and in `lpbf_strain6()`; the solver's eigenstrain (`src/fem/hex8.h`) takes engineering shear, and
`lpbf_strain6()` doubles the three shears when it fills `eps0`, in one place. Sines and cosines are taken after an
exact reduction of the angle in degrees, so that multiples of 90 degrees give exactly 0 and +-1.

**What changes.**

1. `build_orientation` also takes an angle `phi`, a number of degrees or a string such as `"45 deg"`: the machine angle
   of the part's model x axis. `X` is 0 and `Y` is 90, and both keep their code path. The angle **rotates the strain
   tensor relative to the mesh** (the machine-frame tensor reaches the model axes as `R(-phi) E R(-phi)^T`); it does not
   move the part. The mesh, the plate, the supports, the cut (`cut.from_x` along model x), the tip (the largest model
   x) and the recoater check stay as meshed, so this is not a change of part placement, recoater direction or plate
   shape: what an angle on a real plate changes beyond the strain's direction is not represented.
2. A machine-frame `inherent_strain` may carry the shears `exy`, `eyz` and `ezx` (tensor components, 0 when absent).
3. `inherent_strain.frame: "scan"` gives the tensor in the scan frame: `e_parallel` along the scan vectors,
   `e_perpendicular` across them in the plane, `e_zz` along the build direction, with `provenance` and `source`. It
   requires `scan_strategy`, the absolute machine angle `theta_j` of the scan vectors of every printed layer `j`:
   `start_angle_deg` and `rotation_per_layer_deg` (`theta_j = start + j rotation`), or `angles_deg`, a list of 1 to 64
   angles taken in turn (`theta_j = angles[j mod n]`); `printed_layer: {thickness, source}`, the machine's layer
   thickness, which is never guessed; and the schedule's `provenance` and `source`. Printed layer 0 is the first layer
   on the plate (with supports, the supports' first layer). Printed layer j carries, in model axes,
   `R(theta_j - phi) diag(e_parallel, e_perpendicular, e_zz) R(theta_j - phi)^T`. The angle is the absolute machine
   angle of the hatch minus the part's own angle on the plate. Section 7 records why: a tensor that turned with the part
   (the axial strain kept along the part) gave identical X and Y builds, while the measured ones differed. Here a
   schedule fixed in the machine gives the X and Y builds of the machine-frame tensor exactly (V18b), and only a
   schedule whose lumps are isotropic in the plane makes them equal.
4. **The lump.** A simulation layer spans, over its elements at their layer positions, the heights `z_lo` to `z_hi`. It
   lumps the printed layers whose mid-height `z_plate + (j + 1/2) t_p` lies in `[z_lo, z_hi)` (a mid-height within
   1e-9 printed layers of a boundary counts for the upper layer), and its tensor is the mean of theirs, summed with
   compensation. Every element receives its own simulation layer's tensor in the step it is activated; with `floating:
   "defer"` an element activated late receives its own layer's tensor, not the tensor of the layer that joins it to the
   plate. A printed layer thicker than the elements is refused, because a row of elements could then lump none. Parts
   and supports of a layer receive the same tensor (the assumption of section 10, item 5, unchanged). `mode:
   "whole_part"` lumps every printed layer of the part into its one layer.
5. **Closed forms.** With `psi = theta - phi`, `m = (e_parallel + e_perpendicular) / 2` and `d = (e_parallel -
   e_perpendicular) / 2`, one printed layer gives `exx = m + d cos 2 psi`, `eyy = m - d cos 2 psi`, `exy = d sin 2 psi`,
   `eyz = ezx = 0`, `ezz = e_zz`. A lump of N printed layers replaces `cos 2 psi` and `sin 2 psi` by their means `C` and
   `S`. A constant rotation `delta` from `theta_0` (delta not a multiple of 180 degrees) gives the geometric sum
   `C + i S = (1/N) (sin N delta / sin delta) exp(i (2 (theta_0 - phi) + (N - 1) delta))`; the 0/90 alternation with N
   even gives `C = S = 0`, the tensor `diag(m, m, e_zz)`, isotropic in the plane.
6. **Code.** `src/mech/lpbf.[ch]`: `lpbf_sincosd`, `lpbf_rotate_z`, `lpbf_scan_angle`, `lpbf_scan_mean` (the lump of
   item 5), `lpbf_strain6` (one tensor for the listed elements) and `lpbf_strain6_each` (a tensor per listed element).
   `lpbf_strain(m, elems, n, eps[3], ...)` stays, as `lpbf_strain6` with zero shear, so its 29 call sites are
   untouched. `src/ctl/lpbf_build.[ch]`: `lpbf_strain_layers` gives every simulation layer its tensor, the printed
   layers it lumps and their count; `lpbf_build_once` uses it whenever a request has a scan frame, an angle or a shear,
   and otherwise calls `lpbf_strain` with the three components exactly as before.
7. **Results.** Only for such requests, the model description (and so the summary and the spec hash) gains
   `plate_angle_deg`, the tensor applied in model axes (machine frame) or the schedule and `layer_strains` (its count,
   one row per layer up to 60 layers, with the printed layers each lumps and its six components, and the SHA-256 of
   every row); `layers.csv` gains the printed layers and the six components of each layer. A request without these
   keys gives the same model, summary, files and spec hash as before, byte for byte.
8. **The fit.** `lpbf_calibrate` given a scan-frame start and a `scan_strategy` fits `e_parallel` and `e_perpendicular`
   against the X and Y deflections, the two builds at plate angles 0 and 90 with the same schedule; `e_zz` is held at
   `fit.ezz`, as `ezz` is held in the machine frame. A schedule whose lumps are isotropic in the plane in both builds
   cannot separate the two components, and the fit stops on its singular Jacobian (`SOLVER_FAILED`, as before).

*Added at the implementation, 2026-11-05, before the first run; no criterion below changes.* (a) The mean of item 4 is
taken as the first printed layer's tensor plus the compensated mean of the differences from it, so that printed layers
that are all alike (a schedule that does not rotate) give that tensor bit for bit. (b) `fit.tolerance_pct` of
`lpbf_calibrate` now accepts values down to 1e-9 (its schema minimum was 0.01), so that V18e's fit can be driven to
round-off; its default, 1, is unchanged, and so is every request that was accepted before. (c) `lpbf_supports_generate`
does not take `scan_strategy`: it generates supports and builds nothing.

*Changed at the review, 2026-11-05, before the first run of the checks these changes add; no criterion is weakened.*
(d) `inherent_strain.frame` is read by its first word. A string whose first word is `machine` is the machine frame: this
covers `"machine frame, as given"`, which every build's `model.inherent_strain` carries, and the machine-frame fit's
`"machine frame: a Y build takes eyy along the part's axis"`. A string whose first word is `scan` is the scan frame, and
any other string is refused (`INVALID_PARAMS`, naming `inherent_strain.frame`). The reason: the base had no `frame` key
and accepted any string there without reading it, and the enum `machine` or `scan` first implemented in this section
refused the engine's own strings, so an `inherent_strain` object copied back from a summary or a fit was refused. A
request the base accepted with a `frame` whose first word is neither word is now refused. That is a change from the
base, stated here and in the table below. (e) `scan_strategy.printed_layer.thickness` below 1 um is refused
(`INVALID_PARAMS`, naming the key), as a probable slip of the unit far below any powder layer. A part more than 1 000 000
printed layers tall (counted as in item 4, over the height of its elements) is refused before any lump is formed
(`INVALID_PARAMS`, naming the key and the count), so that the memory and work of the lump stay bounded and every count
fits an `int`. `lpbf_strain_layers` applies the same count and fails with an error beyond it. (f) The reading of V18d's
reported number, corrected. A build with one printed layer per simulation layer lumps nothing: every simulation layer
receives its own printed layer's tensor, so the alternation is resolved. The isotropic build is what the lump of two
such printed layers gives. The difference V18d reports, which its criterion calls "the lumping error", is therefore the
cost of lumping, on toys whose printed layers are 1 mm thick (a sixth of the beam's height, a quarter of the block's).
It is not an error of the resolved build. It does not say that simulation layers must hold an even number of alternating
printed layers, and it does not measure what lumping costs with printed layers of tens of micrometres, which was not
run. The criterion is unchanged; only the sentences that read its number change (2026-11-05).

**Refusals, before any job (nothing is written).**

| Condition | Error |
|---|---|
| `scan_strategy` without `printed_layer`, or a `printed_layer` without `thickness` or `source` | `PRECONDITION_FAILED`, naming `scan_strategy.printed_layer` (and `.source`) |
| `scan_strategy` without `provenance` or `source` | `PRECONDITION_FAILED`, naming `scan_strategy.provenance` |
| `inherent_strain.frame` `scan` without `scan_strategy` | `PRECONDITION_FAILED`, naming `scan_strategy` |
| `scan_strategy` with a machine-frame strain or a library strain | `INVALID_PARAMS`, naming `inherent_strain.frame` |
| both or neither of `rotation_per_layer_deg` (with `start_angle_deg`) and `angles_deg`; a non-finite angle | `INVALID_PARAMS` |
| a scan-frame strain without all of `e_parallel`, `e_perpendicular`, `e_zz`, or with `exx`, `eyy`, `ezz` or a shear beside them | `INVALID_PARAMS` |
| a printed layer thicker than the elements | `PRECONDITION_FAILED`, naming both thicknesses |
| a `build_orientation` that is not `X`, `Y`, a finite number or `"<number> deg"` | `INVALID_PARAMS` |
| `lpbf_calibrate` with a machine-frame shear | `INVALID_PARAMS` |
| `inherent_strain.frame` whose first word is neither `machine` nor `scan` (item (d); a change from the base, which ignored any string there) | `INVALID_PARAMS`, naming `inherent_strain.frame` |
| `scan_strategy.printed_layer.thickness` below 1 um (item (e)) | `INVALID_PARAMS`, naming `scan_strategy.printed_layer.thickness` |
| a part more than 1 000 000 printed layers tall (item (e)) | `INVALID_PARAMS`, naming `scan_strategy.printed_layer.thickness` and the count |

**Acceptance, written before the first run.** `tools/mechtest.c --lpbf-process` (V18a to V18d; part of `mechtest
--printing`), `tools/lpbfflow.py --scan` (V18b, V18d through the operation, V18e, V18f) and the full
`tools/lpbfflow.py` (V18g). In `mechtest`: E = 70 GPa, nu = 0.33, incompatible modes, the direct solver, 1 mm voxels.
Two results "agree within r" when every numeric value of `results` (wall-clock timings left out) differs by at most r
of the larger of the two.

- **V18a, a free uniform strain with shear.** A block 3 x 2 x 2 mm, held 3-2-1 (the node at the origin in x, y and z,
  the node at (3, 0, 0) mm in y and z, the node at (0, 2, 0) mm in z), every element activated and strained in one
  step, with (i) the machine-frame tensor (exx, eyy, ezz, exy, eyz, ezx) = (-1e-3, -2e-3, -3e-3, 4e-4, -3e-4, 2e-4) at
  plate angle 30, rotated by `lpbf_rotate_z`, and (ii) one printed layer of the scan-frame tensor (e_parallel,
  e_perpendicular, e_zz) = (-1e-3, -3e-3, -2e-3) at hatch angle 30 at plate angle 0 (`lpbf_scan_mean`), each applied
  by `lpbf_strain6`. Every Gauss-point stress component is at most 1e-9 E |eps| (|eps| the largest absolute component
  of the applied tensor), and every nodal displacement equals the closed form of a free uniform strain under this hold
  within 1e-12 of the largest |u|: `u_x = exx x + 2 exy y + 2 ezx z`, `u_y = eyy y + 2 eyz z`, `u_z = ezz z` (from the
  held node; the infinitesimal rotation the hold fixes turns the symmetric strain into this triangular gradient). The
  same block with the shears halved before `lpbf_strain6` must miss that closed form by more than 1e-6 of the largest
  |u| (reported: it shows the check catches a halved shear). And `lpbf_rotate_z` by 30 degrees keeps the trace and the
  Frobenius norm within 1e-15 relative, and by -30 degrees returns the input within 1e-15 of its largest component.
- **V18b, nothing changes where nothing is asked.** (i) `lpbf_scan_mean` with the schedule 0 at plate angle 0 returns
  exactly (bit for bit) (e_parallel, e_perpendicular, e_zz, 0, 0, 0), and `lpbf_rotate_z` of diag(exx, eyy, ezz) by
  -90 degrees exactly diag(eyy, exx, ezz), for the tensors of V1 to V5 and of `tools/lpbfflow.py`; (ii) `lpbf_strain`
  is `lpbf_strain6` with zero shear: V1 to V12, and V13 to V19 after them, pass with every number `mechtest --printing`
  prints identical to the base's run (the binary of `improve/lpbf-service-load`, 3250074), apart from seconds; (iii)
  through the operation (`lpbfflow.py --scan`): the cut block of `tools/lpbfflow.py` (12 x 4 x 4 mm, 1 mm voxels, cut 2
  mm above the plate beyond x = 4 mm) built with the flow's tensor (-1e-3, -2e-3, -1e-2) in the machine frame at `X`,
  and in the scan frame with e_parallel -1e-3, e_perpendicular -2e-3, e_zz -1e-2 and the schedule start 0, rotation 0
  at plate angle 0, agree within 1e-12; so do `build_orientation` 90 and `Y`, `"0 deg"` and `X`, and the scan frame
  at plate angle 90 and the machine frame at `Y`.
- **V18c, the lump in closed form.** `lpbf_scan_mean` over N printed layers against item 5, each component within
  1e-15 of max(|e_parallel|, |e_perpendicular|): the 0/90 schedule with N = 2, 4 and 34 at plate angles 0, 30 and 90
  gives (m, m, e_zz, 0, 0, 0); the 67 degree rotation from 0 and from 15 degrees with N = 1, 3, 4, 33 and 34 at plate
  angles 0, 30 and 90 gives the geometric sum; the list (0, 45, 90, 135) with N = 4 gives (m, m, e_zz, 0, 0, 0). Then
  the build's own lump, `lpbf_strain_layers`, on a column of 1 mm voxels six layers tall with the 67 degree schedule:
  printed layers of 0.25 mm give every layer exactly the four printed layers 4k to 4k + 3 and their closed form;
  printed layers of 0.3 mm give layer k the printed layers whose mid-height lies in [k, k + 1) mm (3 or 4 of them) and
  their closed form; a simulation layer of 2 mm on the same voxels lumps eight printed layers of 0.25 mm. *Added at the
  review, 2026-11-05, before its first run (item (e)):* on the same column (6 mm), `lpbf_strain_layers` with printed
  layers of 6e-9 m (1 000 000 in all, the bound; the function does not apply the operation's floor of 1 um) succeeds,
  its six layers lumping contiguous printed layers from 0 that add up to 1 000 000. With 5e-9 m (1 200 000) it returns
  false with an error naming 1000000.
- **V18d, a cantilever in lumps.** The beam of V5 (40 x 2 x 6 mm, clamped at x = 0, six simulation layers of 1 mm), two
  elements across so that eyy acts, built through `lpbf_strain_layers` and `lpbf_strain6_each` in the scan frame
  (-1e-3, -3e-3, -2e-3) with the 0/90 schedule and printed layers of 0.5 mm (two per simulation layer): every nodal
  displacement equals the build of the isotropic mean (-2e-3, -2e-3, -2e-3) by `lpbf_strain` within 1e-12 of the
  largest |u|. With printed layers of 1 mm (one per simulation layer, alternating) the differences of the tip and of
  the largest |u| from the isotropic build are reported as the lumping error, not judged (read by item (f): the
  resolved alternation against its isotropic lump, so the cost of lumping, not an error of the resolved build;
  2026-11-05). Through the operation
  (`lpbfflow.py --scan`): the cut block of V18b in the scan frame (-1e-3, -2e-3, -1e-2) with the 0/90 schedule and
  printed layers of 0.5 mm agrees within 1e-12 with the machine-frame build of exx = eyy = -1.5e-3, ezz = -1e-2; with
  printed layers of 1 mm the difference of `tip_uz_after_cut_mm` is reported.
- **V18e, the fit in the scan frame** (`lpbfflow.py --scan`). The cut block built in the scan frame with (e_parallel,
  e_perpendicular, e_zz) = (-1.5e-3, -3.5e-3, -1e-2), the schedule start 30 and rotation 0, printed layers of 0.03 mm
  (the test's own value), at plate angles 0 and 90. Their `tip_uz_after_cut_mm` are given to `lpbf_calibrate` as the
  targets (provenance `inferred`, the source naming them synthetic), with the same schedule, the start (-1e-3, -2e-3),
  `fit.ezz` -1e-2, `tolerance_pct` 1e-7 and `max_builds` 20. The fit converges and returns `e_parallel` and
  `e_perpendicular` within 1e-6 relative of the values built, and its summary names the scan frame and the schedule.
- **V18f, the refusals and the record** (`lpbfflow.py --scan`). Every refusal of the table above that the schema lets
  through, with its code, its message naming the key, and no new run directory. A scan-frame build with the 67 degree
  schedule and printed layers of 0.03 mm records `model.scan_strategy` as given and `model.layer_strains` with one row
  per simulation layer whose printed layers are those of item 4 and whose tensor is the closed form of item 5,
  recomputed in the flow, within 1e-15 of max(|e_parallel|, |e_perpendicular|); `layers.csv` carries the six
  components of each layer; its spec hash differs from the machine-frame build's. A machine-frame build at plate angle
  45 reports a shear `exy` of (eyy - exx) / 2 in model axes. `src/ctl/lpbf_strains.json` is unchanged. *Added at the
  review, 2026-11-05, before its first run (items (d) and (e)):* the `model.inherent_strain` object of the machine-frame
  build at `X`, given back verbatim (its `frame` `"machine frame, as given"`, `applied_to_model_axes`, `source` and
  `provenance` included), gives a build whose `results` agree with the build at `X` in every number (difference 0) and
  whose spec hash is the same string. The flow's strain with the fit's frame string `"machine frame: a Y build takes eyy
  along the part's axis"` does the same. V18e's fitted `inherent_strain` object, given back with V18e's schedule,
  builds `results` identical in every number to the scan-frame build of its fitted e_parallel and e_perpendicular.
  *Changed 2026-11-05, before the first run:* the object goes back with its `source` cut to 159 characters, and the
  verbatim object is checked to be refused with `INVALID_PARAMS` naming `/inherent_strain/source`. The fit writes its
  source as "fitted by OpenPhysicsAI lpbf_calibrate on <strategy>, against <target source>", 193 characters for V18e,
  while the schema of `inherent_strain.source` bounds it at 159 characters, as in the base. That limit predates this
  section, and this review leaves it as it is; the refusal names the key. These are refused with no new run directory: a `frame` `"part"` and a `frame` `"machinery"`
  (`INVALID_PARAMS`, naming `inherent_strain.frame`); a printed layer of `"0.5 um"` (`INVALID_PARAMS`, naming
  `scan_strategy.printed_layer.thickness`); and a column 1 x 1 x 1001 mm of 1 mm voxels with printed layers of `"1 um"`,
  which is 1 001 000 printed layers (`INVALID_PARAMS`, naming `scan_strategy.printed_layer.thickness` and 1000000).
- **V18g, nothing else changes.** A request without the new keys gives a summary identical, key for key and value for
  value, to the base (the head of `improve/lpbf-service-load`, 3250074) for every `lpbf_build_run`, `lpbf_compensate`
  and `lpbf_calibrate` job of a full `tools/lpbfflow.py` run, apart from the wall-clock times: V19g's method, the run
  recorded with `LPBFFLOW_RECORD` and compared by `tools/lpbfflow.py --compare` against the base's record of 2026-11-05
  (`build/record_fix.jsonl` of the base worktree, written with the base's final binary). For one such request the spec
  hash the base server returns and the one this server returns are the same string. The full `tools/lpbfflow.py`,
  `mechtest --printing` (with V18b (ii)), `lpbfresultstest` (output identical to the base's) and `make test-quick`
  pass, run through the wave's limiter at background priority.

**A measured step, considered and not attempted.** A check against measured rotated builds of a private benchmark
would predict a rotated build's tensor from the unrotated strategies' law turned by its schedule. Its source documents
state the rotation between layers of its rotating strategies, but not the hatch angle of their first layer, nor the
machine angle of the hatch of its unrotated strategies, nor the hatch spacing of the rotated builds. The prediction
would rest on guessed schedules (rule 3), so it was not attempted, and no criterion was registered for it.

**What it is not.** The length of the scan vectors is not modelled, so stripes and islands predict like their
underlying rotation; the mean loses the order of the printed layers inside a simulation layer (V18d measures what that
costs on a cantilever); the plate angle rotates the tensor only (item 1); there is still no thermal history; and no
law here says how `e_parallel` and `e_perpendicular` follow from a material and a process: they are calibrated inputs,
like the machine-frame tensor.

**What was run (2026-11-05, on the development Mac: Apple M2, 8 GB, clang -O2 without fast-math, every run through the
wave's limiter at background priority, `taskpolicy -b nice -n 19`; the Surface node was offline, and nothing here
waits for it).** Every criterion passed on its first run; none was amended. At the review (2026-11-05) V18c and V18f
gained the checks of items (d) and (e), written before their first run. One of them, V18f's copy-back of the fit, was
changed before its first run, as stated in V18f. Every added check passed on its first run. The reading of V18d's
number was corrected by item (f), and its criterion is unchanged.

| ID | Measured | Result |
|---|---|---|
| V18a | `mechtest`: (i) the machine tensor at plate angle 30 in model axes (-9.035898e-4, -2.096410e-3, -3e-3, -2.330127e-4, -3.598076e-4, 2.320508e-5): largest Gauss-point stress 7.2e-7 Pa (3.4e-15 of E \|eps\|), nodal miss of the closed form 5.7e-15 of the largest \|u\|; (ii) one layer hatched at 30 degrees, (-1.5e-3, -2.5e-3, -2e-3, 8.660254e-4, 0, 0): 1.6e-6 Pa (8.9e-15) and 1.5e-14. With the shears halved the miss is 0.120 of the largest \|u\|, so a halved shear is caught. `lpbf_rotate_z` by 30 degrees: trace and Frobenius norm unchanged to the last digit, back by -30 within 2.7e-17 of the largest component | pass |
| V18b | (i) the schedule 0 at plate angle 0, with 1 and with 34 printed layers, gives the machine tensor bit for bit, and -90 degrees gives the swap of `Y` bit for bit, for the tensors of V1, V5 and the flow; (ii) `mechtest --printing` 118 passed, and every line it printed for the cases that existed equals the base's run of 2026-11-05 (`build/fix_mechtest_printing.log` of the base worktree) apart from five lines that differ only in seconds; (iii) through the operation the four pairs are identical in every number of `results`, not only within 1e-12: tip after the cut 0.0017752400439405463 mm at `X` and at the schedule 0, 0.01290586990279088 mm at `Y`, at 90 and in the scan frame at 90 | pass |
| V18c | `lpbf_scan_mean` against item 5: 0/90 with N 2, 4 and 34 exactly (m, m, e_zz, 0, 0, 0) (0.0); the 67 degree rotation from 0 and 15 degrees with N 1, 3, 4, 33 and 34 within 1.5e-16; the list (0, 45, 90, 135) exactly; at plate angles 0, 30 and 90. The build's lump: 0.25 mm printed layers give 4 to every 1 mm layer (printed layers 4k to 4k + 3), 0.3 mm at plate angle 30 give 3, 4, 3, 3, 4 and 3, 2 mm layers on 1 mm voxels give 8 each, all within 1.5e-16 of their closed form. Review (item (e)): on the 6 mm column, printed layers of 6e-9 m lump 1 000 000 printed layers in all, contiguous from 0. With 5e-9 m the function returns false with "the part is 1.2e+06 printed layers of 5e-06 mm tall, more than the 1000000 a build lumps" | pass |
| V18d | `mechtest`: the beam built in 0/90 lumps of two printed layers equals the isotropic mean in every nodal displacement (difference 0.0; largest \|u\| 2.943317e-3 m). With one printed layer per simulation layer (the alternation resolved, nothing lumped): tip 3.365935e-3 m against the isotropic lump's 2.943317e-3 m (+14.4 %), largest nodal difference 0.144 of the largest \|u\|. Through the operation: the cut block in 0/90 lumps of 0.5 mm equals the machine-frame mean in every number (tip after the cut 0.007340554973360847 mm); with 1 mm printed layers resolved the tip is 0.0136498503331732 mm (+86.0 %). Read by item (f): these differences are what lumping two 1 mm printed layers into the isotropic mean costs on these toys, not an error of the resolved builds | pass; the differences reported, not judged |
| V18e | targets 0.017294288037074237 mm (plate angle 0) and 0.02842491789585574 mm (90); the fit converged in 8 builds to e_parallel -1.5000000000160332e-3 and e_perpendicular -3.499999999995436e-3, 1.1e-11 and 1.3e-12 relative from the values built; the summary names the scan frame and carries the schedule | pass |
| V18f | twelve refusals, each with its code, the key named and no new run directory: no `printed_layer`, a printed layer without `source`, no `provenance` (`PRECONDITION_FAILED`); a scan frame without a schedule (`PRECONDITION_FAILED`); a schedule with a machine-frame strain and with a library strain, both and neither of the rotation and the list, `exx` beside a scan-frame strain, `build_orientation` `Z`, `lpbf_calibrate` with `exy` (`INVALID_PARAMS`); a printed layer of 2 mm on 1 mm elements (`PRECONDITION_FAILED`, naming both). The 67 degree build records the schedule as given and four layer rows lumping 33, 34, 33 and 33 printed layers (0 to 32, 33 to 66, 67 to 99, 100 to 132), each within 1.1e-16 of the closed form recomputed in the flow; `layers.csv` ends with the printed layers and the six components; its spec hash differs from the machine-frame build's. At plate angle 45 the model-axes tensor is (-1.5e-3, -1.5e-3, -1e-2, -5e-4, 0, 0), exy = (eyy - exx) / 2. `src/ctl/lpbf_strains.json` has no change against the base. Review (items (d) and (e)): the X build's `model.inherent_strain` given back verbatim (`frame` `"machine frame, as given"`, `applied_to_model_axes` included) and the flow's strain with the fit's frame text `"machine frame: a Y build takes eyy along the part's axis"` each give a build identical to the build at `X` in every number of `results` (tip after the cut 0.0017752400439405463 mm) with the same spec hash. The fit's source is 193 characters, so V18e's fitted object given back verbatim is refused, `INVALID_PARAMS` "/inherent_strain/source: must be at most 159 characters". With its source cut to 159 characters, it builds results identical in every number to the scan-frame build of its fitted pair (tip 0.017294288037162223 mm). These are refused with no new run directory: `frame` `"part"` and `"machinery"` (`INVALID_PARAMS`, "unknown inherent_strain.frame"), a printed layer of 0.5 um (`INVALID_PARAMS`, naming `scan_strategy.printed_layer.thickness` and 1 um), and the 1 x 1 x 1001 mm column in printed layers of 1 um (`INVALID_PARAMS`, "scan_strategy.printed_layer.thickness of 0.001 mm makes the part 1.001e+06 printed layers tall, more than the 1000000 a build lumps") | pass |
| V18g | the full `tools/lpbfflow.py` recorded with `LPBFFLOW_RECORD`, twice: 698 passed (with the binary before the schema's last sentence of description) and 688 passed (the final binary; the count follows the `job_status` polls); `--compare` against the base's record: 45 of 45 jobs identical in every key and value apart from wall-clock timings, both times, with 14 requests only in the new record (this section's). The spec hash of the flow's machine-frame block build at `X` and at `Y`, from the base server (built from 3250074 in this worktree) and from this one: the same strings (0fa6e6b4... and 13fcc192...). `lpbfresultstest` 41 passed, its output identical to the base binary's and to the base's log. `mechtest --lpbf-process` 34 passed (25 before). `make test-quick`, with `build/labprobe` built first and the temporary folder given by its real path (TASKS.md T26), passed all 29 steps in 181 s after the build, `ctltest` 50 of 50 and `campaigntest` 318 of 318 among them. Review, with the binaries of the review: the full `tools/lpbfflow.py` recorded again passed 724, and `--compare` against the base's record found 45 of 45 jobs identical apart from wall-clock timings, with 18 requests only in the new record. Against this section's first record (`build/record_final.jsonl`), 59 of 59 jobs are identical, with 4 new. `mechtest --printing` passed 119, every earlier number unchanged apart from seconds; `lpbfresultstest` passed 41, its output identical; `make test-quick` (the same way) passed all 29 steps in 167 s | pass |

Counts after the review: `mechtest --lpbf-process` 35 passed, 0 failed; `mechtest --printing` 119 passed, 0 failed;
`lpbfflow.py --scan` 132 passed, 0 failed; the full `lpbfflow.py` 724 passed, 0 failed. The review's schema change (the
frame's enum dropped and its description extended, three times) adds 156 characters to the schema's compact JSON.
Counts before the review: `mechtest --lpbf-process` 34 passed, 0 failed (25 before this section); `mechtest --printing` 118 passed, 0
failed (109 before); `lpbfflow.py --scan` 95 passed, 0 failed; the full `lpbfflow.py` 688 passed, 0 failed with the final
binary. The tool definitions grew by 4 820 characters (compact `tools/list`: default profile 368 147 to 372 967, design
profile 204 205 to 209 025).

A picture can be drawn from `LPBFFLOW_SCAN_OUT=DIR python3 tools/lpbfflow.py --scan`, which also writes the 67 degree
build's summary and `layers.csv` and a sweep of the cut block over plate angles 0 to 180 in steps of 15 for the machine
tensor, 0/90 in lumps of two printed layers and of one, and the 67 degree schedule (`plate_angle_sweep.json`, 52 builds;
not a check). On that sweep the machine tensor's tip after the cut runs from 1.78 um at 0 to 13.3 um at 75 and 105
(12.9 um at 90; between the axes the tensor has a shear, and the tip is the largest u_z over the free-end face, not explained further here); 0/90 in even lumps gives 7.3406 um at every
angle (within 9e-13 relative); 0/90 with one printed layer per simulation layer (resolved, nothing lumped) runs from 13.6 um at 0 to 1.03 um at 90;
its distance from the 7.34 um of the even lumps is what lumping costs on four printed layers of 1 mm (item (f)); the 67 degree schedule stays between 7.22 um (30) and 7.51 um (135).

**On the merged tree (2026-11-05, evening).** This section was merged into `improve/wave-int` at 32a8e3f, on top of
section 19 and the wave's other packages, without a conflict. Rerun there on this Mac through the limiter, no
criterion amended: `mechtest --lpbf-process` 35 passed, V18a to V18d line for line as in the review's log;
`lpbfflow.py --scan` 132 passed; the full `lpbfflow.py` 730 passed, and `--compare` of the review's record against the
merged tree's finds 63 of 63 jobs without `service` identical apart from wall-clock timings; `mechtest --printing` 136
passed, V18a to V18d unchanged (the 17 more than the review's 119 are the stored times of a print, the hanging-node
patch tests and the support cells, which the test-gates package added to `--printing`); `lpbfresultstest` 41 passed,
identical; `make test-quick` all 33 steps (docs/release/GATES.md).

## 22. Three follow-ups of sections 19 to 21: a fit that reads back, directional yield in service, a release that does not converge (2026-11-07)

Written before the code, as three open items of the packages of 2026-11-05 (the improvement wave's `lpbf-followups`
package). The support failure check of the same package is registered in
[supports.md section 6](supports.md#6-will-the-supports-fail-a-wall-stress-index-2026-11-07).

### 22.1 The fit's record reads back (item (a))

**Why.** `lpbf_calibrate` writes `inherent_strain.source` as "fitted by OpenPhysicsAI lpbf_calibrate on <strategy>,
against <target source>". The strategy may be 63 characters and the target source 191 (the schema of
`measured.source`), while every operation that takes an `inherent_strain` bounds its `source` at 159 characters. So the
fit's own object, given back to `lpbf_build_run`, is refused: V18f recorded a 193-character source and the refusal
"/inherent_strain/source: must be at most 159 characters". The schema's bound stays; the record changes.

**What changes.** The fit's `inherent_strain.source` becomes "fitted by OpenPhysicsAI lpbf_calibrate on <strategy>":
42 characters and the strategy, at most 105, under 159 by construction (the C code asserts it at compile time). Nothing
of the provenance is dropped: it moves into a structured object `inherent_strain.fitted` with `operation`
("lpbf_calibrate"), `strategy`, `target_source` (verbatim), `target_provenance` (the word as given),
`tip_uz_after_cut_x_mm` and `tip_uz_after_cut_y_mm` (the targets), `element_size_mm` and `layer_thickness_mm` (the
discretisation the fit belongs to) and `frame` ("machine" or "scan"). `lpbf_build_run`, `lpbf_compensate` and
`lpbf_calibrate` accept `fitted` (its keys and bounds in the schema; any other key is refused) and the build writes it
back verbatim in `model.inherent_strain.fitted`, so the fit's provenance travels with every build made from it and
enters that build's spec hash. A request without `fitted` gives the same model, summary and spec hash as before.

**Acceptance (`tools/lpbfflow.py --scan` and the full `tools/lpbfflow.py`).**

- **V22a (i)** V18e's scan-frame fit: `inherent_strain.source` has at most 159 characters and starts with "fitted by
  OpenPhysicsAI lpbf_calibrate on "; `fitted.strategy` equals the request's `strategy`, `fitted.target_source` equals
  `measured.source` character for character, `fitted.target_provenance` the request's provenance, `fitted.frame`
  "scan", and the two targets equal `target.tip_uz_after_cut_x_mm` and `_y_mm` of the same summary.
- **V22a (ii)** that fitted object given back verbatim, every key included (`frame`, `ezz_note`, `scan_strategy`,
  `fitted`), with V18e's schedule: accepted, and its `results` identical in every number to the scan-frame build of the
  fitted e_parallel and e_perpendicular typed; its `model.inherent_strain.fitted` equals the fit's `fitted`, key for key.
- **V22a (iii)** the machine-frame fit of the full flow: its object given back verbatim is accepted, and its `results`
  are identical in every number to the build of its exx, eyy and ezz typed with a provenance and a short source.
- **V22a (iv)** the longest texts the schemas allow: a fit with a strategy of 63 characters and a `measured.source` of
  191 characters writes a `source` of at most 159 characters, keeps both texts verbatim in `fitted`, and its object is
  accepted by `lpbf_build_run`.
- **V22a (v)** a `fitted` with an unknown key, and one whose `target_source` is longer than its bound, are refused with
  `INVALID_PARAMS` naming the path, with no new run directory.

V18f's check that the verbatim object is refused is withdrawn by this section (2026-11-07): it recorded the defect this
item removes. The rest of V18f is unchanged.

### 22.2 Directional yield in the service check (item (b))

**Why.** The service stage reports its margin against one isotropic yield strength. The library's AlSi10Mg gives
273 MPa, the mean of its source's 283 MPa (XY) and 263 MPa (Z), so for a part loaded along the build direction the
reported margin was 10 MPa larger than the source supports, and `yield.note` only said so in words (section 19).

**The library.** Two new properties, the pair of GOALS.md G17's printed parts in the same words:
`yield_strength_along_layers_pa` (the source's XY specimens, loaded in the plane of the layers) and
`yield_strength_across_layers_pa` (its Z specimens, loaded along the build direction). They are given only where the
record's own yield source states both values, as built, in one document; each carries `value`, `provenance` and
`source`, the source being the document the record already cites for `yield_strength_pa` (URL, access date, page and
the two values as it states them). The numbers are transcribed from the library's own source text, which was read from
the documents when the record was made (materials/batch1-sources.md has their checksums); the documents are not reread
in this package, and no value is derived. `tools/matcheck.py` checks: the two come as a pair from one document with a
URL and an access date; each value, in MPa, appears in its source text; and where `yield_strength_pa.note` begins
"Mean of", `yield_strength_pa` is the mean of the pair within 1e-9 relative. `tools/matcheck.py FILE` checks another
file, so that a broken copy can be shown to fail.

**The service check.** When the material assigned to the body states the pair, the yield check of `results.service`
takes the lower of the two. Von Mises is isotropic and does not say along which direction the stress acts, so every
direction the source states is relevant and the lowest governs. `yield.yield_strength_mpa`, `margin_mpa`,
`reserve_factor`, `result` and the `SERVICE_YIELD_EXCEEDED` warning refer to it; `yield.governing_direction` names it;
`yield.directional` gives both values with their source; `yield.isotropic` keeps the record's single value, its note
and the margin and reserve against it, as section 19 reported them. For a material without the pair nothing changes.
This changes what the service record reports for the eleven records that gain the pair (a stated change of default,
2026-11-07). The build's own yield check (`checks.yield`, `YIELD_EXCEEDED`) and the J2 plasticity keep the isotropic
value: they are not part of this item, and a build without `service` gives the same summary as before.

**Acceptance (`tools/lpbfflow.py --service`; `tools/matcheck.py`).**

- **V22b, a column loaded along the build direction, in closed form.** A column 2 x 2 x 10 mm of `alsi10mg_lpbf`, 1 mm
  voxels and layers, built with a zero inherent strain (no residual stress) and elastic, then `service {}` with
  frictionless supports on its faces x = 0, y = 0 and z = 0 (each face held in its normal only: the uniaxial state) and
  a force along +z on its top face. Closed form: sigma_zz = F / A uniform, every other component zero, A = 4 mm^2.
  (i) F = 1072 N (268 MPa): the peak von Mises equals 268 MPa within 1e-9 relative; `governing_direction` names the
  direction across the layers (Z); `yield_strength_mpa` 263; `margin_mpa` equals 263 - 268 = -5 within 1e-9 of 263;
  `reserve_factor` equals 263 / 268 within 1e-12 relative; `result` "exceeded" with one `SERVICE_YIELD_EXCEEDED` naming
  263 MPa and the Z direction; `isotropic` gives 273 MPa, margin 5 MPa and result "below" (what section 19 reported).
  (ii) F = 1000 N (250 MPa): `result` "below", margin 13 MPa within 1e-9 of 263, no warning. (iii) The same column in
  `ti_cp_lpbf`, whose source gives one value for both directions: no `directional`, the yield 560 MPa as before.
- **V22b (iv), the library check.** `tools/matcheck.py` passes on the library, and fails, naming the record and the
  rule, on three broken copies: one of the pair removed; a value that is not in its source text; a pair whose mean is
  not the record's `yield_strength_pa`.
- **V19f, amended 2026-11-07 by this item.** Its yield clause read `yield_strength_mpa` 273 and the margin against it;
  with this item `alsi10mg_lpbf`'s service check takes 263 MPa (Z): the check now reads `yield_strength_mpa` 263, the
  margin 263 minus the peak, `governing_direction` Z and `isotropic.yield_strength_mpa` 273 with `isotropic.note` "Mean
  of XY and Z." (the `yield.note` it read before). Every other clause of V19f is unchanged.

### 22.3 A release that does not converge keeps the build (item (c))

**Why.** Section 19 lets a service step that does not converge keep the build and record where it stopped
(`stopped_in` "release" or "load"). V19h checks the load. The release was never made to fail: taking a part off the
plate relaxes it. Measured before this section, with the server of af54646, on three blocks (10 x 3 x 4, 20 x 2 x 6
and 4 x 4 x 12 mm) and four tensors, elastic: the release lowered the largest Gauss-point von Mises of the part in
every case (for example 667.7 to 195.1 MPa); with plasticity from the material and the tensors that yield the build,
the stage took two Newton iterations, one for the release and one for a small load. So no request reaches that branch
today.

**What changes.** The stage as `lpbf_build_once` runs it (release, load and the record of a step that does not
converge) becomes one function, `lpbf_service_run`, which the build calls unchanged; `service_json` is exported as
`lpbf_service_json`. Neither changes a number.

- **V22c (`mechtest --lpbf-process`).** The bimetal strip of V19e is built elastic, then, as a stated test device, J2
  plasticity is switched on with a yield of 20 MPa (the built strip carries about 70 MPa) and `max_iterations` 3 before
  `lpbf_service_run`, so that the release's return mapping must bring every Gauss point above 20 MPa back to the yield
  surface, which three modified Newton iterations cannot do. `lpbf_service_run` returns true (the build is kept) with
  `failed` set, `stopped_in` "release", `newton_iterations` 3, a positive residual and an error saying the step did not
  converge; the displacements and stresses after it equal those before it bit for bit; `lpbf_service_json` writes
  `converged` false, `stopped_in` "release", `max_iterations` 3, no `release` record, no `fixture.held_components`, no
  `loads.nodal_resultant_n`, none of `peak_von_mises`, `yield`, `plastic_strain`, `max_displacement_mm`,
  `reaction_resultant_n` and `nominal_static`, and one `SERVICE_NOT_CONVERGED` warning naming the release step and
  `plasticity.max_iterations`. The device is not a request an agent can make: it is how the record of the release
  branch is reached at all.
- **V22d, nothing else changes.** Every `lpbf_build_run`, `lpbf_compensate` and `lpbf_calibrate` job of a full
  `tools/lpbfflow.py` run gives a summary identical, apart from wall-clock timings, to the server built from af54646,
  except: the keys this section and supports.md section 6 add (`results.supports.failure`, a band's
  `area_fraction_z`, `inherent_strain.fitted` of a fit and its new short `source`) and the service records V22b
  changes; `tools/lpbfflow.py --compare` checks it, the new keys named on its command line. `mechtest --printing`
  prints the same numbers for every case that existed, `lpbfresultstest` passes with its output unchanged, and
  `make test-quick` passes.

### 22.4 What was run (2026-11-07)

On the development Mac (Apple M2, 8 GB, clang -O2 without fast-math), every build and run through the improvement
wave's limiter at background priority (`taskpolicy -b nice -n 19`, `-j2`), with other sessions building and testing
beside it. The Surface node was offline; nothing here waits for it or for Linux. The base for every comparison is
af54646, the head this package started from: its `openphysics-mcp` and `mechtest` were built in this worktree before
the first change (`build/base/`), and its `lpbfresultstest` in a checkout of af54646 under `build/basesrc`. Every
criterion of 22.1 to 22.3 passed on its first run, and none was amended. One clause of V22c's text was a description,
not a criterion: "the built strip carries about 70 MPa" was an estimate written before the run, and the strip carries
106.06 MPa (its largest Gauss-point von Mises). No clause depends on that number.

| ID | Measured | Result |
|---|---|---|
| V22a (i) | the scan-frame fit of V18e writes `source` "fitted by OpenPhysicsAI lpbf_calibrate on synthetic, hatch at 30 degrees" (72 characters, 193 before); `fitted`: `operation` "lpbf_calibrate", `strategy` as given, `target_source` equal to `measured.source` character for character, `target_provenance` "inferred", `frame` "scan", `tip_uz_after_cut_x_mm` 0.017294288037074237 and `_y_mm` 0.02842491789585574 (the summary's targets), `element_size_mm` [1, 1, 1], `layer_thickness_mm` 1 | pass |
| V22a (ii) | that object given back verbatim (`frame`, `ezz_note`, `scan_strategy` and `fitted` included) is accepted; its `results` equal the scan-frame build of the fitted pair in every number (tip after the cut 0.017294288037162223 mm in both), and its `model.inherent_strain.fitted` equals the fit's `fitted`, key for key | pass |
| V22a (iii) | the full flow's machine-frame fit (strategy "smoke"): `source` "fitted by OpenPhysicsAI lpbf_calibrate on smoke", `fitted.target_source` the request's `measured.source`, `frame` "machine". Given back verbatim, it builds `results` identical in every number to the build of its exx, eyy and ezz typed with provenance "calibrated" and the short source: tip after the cut 0.02000000000133233 mm in both, 0 differences | pass |
| V22a (iv) | a strategy of 63 characters and a `measured.source` of 191 give a `source` of 105 characters; both texts are verbatim in `fitted`; the object is accepted by `lpbf_build_run` | pass |
| V22a (v) | `fitted` with an unknown key: `INVALID_PARAMS` "/inherent_strain/fitted/extra: unknown property"; a `target_source` of 192 characters: `INVALID_PARAMS` "/inherent_strain/fitted/target_source: must be at most 191 characters"; no new run directory either time | pass |
| V22b (i) | the 2 x 2 x 10 mm column of `alsi10mg_lpbf`, zero strain, frictionless on x = 0, y = 0 and z = 0, 1072 N along +z on its top: peak von Mises 268.0000000000031 MPa (1.2e-14 relative of F / A); `governing_direction` "across the layers (Z, the build direction)"; `yield_strength_mpa` 263; `margin_mpa` -5.000000000003129; `reserve_factor` 0.9813432835820781 (263 / 268 within 1.2e-14); `result` "exceeded" and one `SERVICE_YIELD_EXCEEDED` naming 263 MPa and Z; `directional` 283 and 263 MPa with their source; `isotropic` 273 MPa, margin 4.999999999996871 MPa, "below" | pass |
| V22b (ii) | 1000 N: peak 250.00000000000293 MPa, margin 12.99999999999708 MPa, reserve 1.0519999999999876, "below", no warning | pass |
| V22b (iii) | the same column in `ti_cp_lpbf`: peak 268.00000000000034 MPa, yield 560 MPa, margin 291.99999999999966 MPa; no `directional`, `governing_direction` or `isotropic` | pass |
| V22b (iv) | `tools/matcheck.py`: 38 materials, 34 with a source on every value, eleven LPBF records with the pair; `--selftest` catches 3 of 3 broken copies, each naming the record and the rule ("come as a pair"; "yield_strength_across_layers_pa 265000000.0 does not appear, in MPa, in its source text"; "in718_lpbf: yield_strength_pa 690000000.0 is noted as a mean, and the mean ... is 683500000.0") | pass |
| V19f, as amended | `tools/lpbfflow.py --service`: the record reads `yield_strength_mpa` 263, the margin 263 minus the peak, `governing_direction` Z, `isotropic.yield_strength_mpa` 273 and `isotropic.note` "Mean of XY and Z."; every other clause as before | pass |
| V22c | `mechtest --lpbf-process`: the strip built elastic (largest Gauss-point von Mises 106.06 MPa), then the device (yield 20 MPa, 3 iterations): `lpbf_service_run` keeps the build, `failed`, `stopped_in` "release", 3 Newton iterations, residual 74.52 N against 541.0 N at the start of the step, the error "the plastic step did not converge"; displacements and stresses after it equal those before it bit for bit; `lpbf_service_json` writes `converged` false, `stopped_in` "release", `max_iterations` 3, none of the measured keys (0 present), and one `SERVICE_NOT_CONVERGED` naming the release step and `plasticity.max_iterations` | pass |
| V22d | the full `tools/lpbfflow.py` recorded with `LPBFFLOW_RECORD`: 825 passed, 0 failed (726 for the base server's run of the same flow); `--compare` of the base's record with this one, with `--allow-new summary.results.supports.failure --allow-new 'summary.results.supports.homogenised.bands[*].area_fraction_z' --allow-new summary.inherent_strain.fitted --allow-changed summary.inherent_strain.source --allow-new-warning SUPPORT_MAY_FAIL --allow-gone 'lpbf_calibrate on smoke, against' --allow-gone 'lpbf_calibrate on synthetic, hatch at 30 degrees, against'`: 61 of 61 jobs without `service` identical apart from wall-clock timings and those keys; the two retired requests are the copies of the old long fit source (the rebuild at the fitted strain and V18f's source cut to 159 characters), which the new fit no longer writes; 11 requests are only in the new record (this section's and supports.md section 6's). Without the options the same compare lists exactly those differences (45 of 61 identical). `mechtest --printing` 149 passed (136 at the base), and every line it printed for the cases that existed equals the base binary's run of the same day apart from five lines that differ only in seconds; `lpbfresultstest` 41 passed, its output identical to the base binary's | pass |

Counts: `mechtest --lpbf-process` 38 passed, 0 failed (35 at the base); `mechtest --printing` 149 passed, 0 failed;
`lpbfflow.py --service` 145 passed, `--scan` 144 passed, `--supports` 47 passed, the full flow 825 passed, each 0
failed. `make test-quick` through the limiter (`QUICK_JOBS=2`, `-j2`) passed all 33 steps in 292 s after the build, at
a load average of 8 to 9 (docs/release/GATES.md). The schema's `fitted` object, in the four operations that take an `inherent_strain`, adds 3 120 characters to
the compact `tools/list` of `openphysics-mcp --lab REPO` (372 449 to 375 569) and of `--profile design` (218 141 to
221 261), measured against the base binary.

A picture can be drawn from the V22b column (its summaries are in the flow's record, `LPBFFLOW_RECORD`), and from the
record's `lpbf_calibrate` summaries, whose `inherent_strain.fitted` carries the targets.

### 22.5 After the review (2026-11-07), written before the code it changes

**The service warning says what J2 did.** Section 22.2 kept J2 at the record's isotropic yield while the service check
takes the lower directional value, so for `alsi10mg_lpbf` a peak von Mises between 263 and 273 MPa with plasticity on
exceeds the checked yield while J2 does not yield. `SERVICE_YIELD_EXCEEDED` chose its last clause only by whether
plasticity was on, and said "the part yielded under the load and J2 redistributed the stress" there, while the same
summary reported `results.plasticity.yielded` false and `service.plastic_strain.added_peak` 0 (the review ran the
V22b column at 1072 N with `plasticity {}`: peak 268 MPa, no plastic strain, that sentence). From this review the
clause is chosen from the plastic strain the load added: with `added_peak` above 0 it says the load yielded the part
and names J2's yield; with `added_peak` 0 it names J2's yield, says the load added no plastic strain and, when J2's
yield is above the checked one, that nothing capped the stress between the two. An elastic build keeps its clause.
Neither the check nor any number changes.

- **V22b (v)** the column of V22b (i) at 1072 N with `plasticity {}` (J2 at the record's 273 MPa): the peak von Mises
  268 MPa within 1e-9 relative; `results.plasticity.yielded` false; `service.plastic_strain.added_peak` 0 and
  `load_yielded_the_part` false; `yield.result` "exceeded" against 263 MPa; one `SERVICE_YIELD_EXCEEDED`, which names
  263 MPa, the Z direction and J2's 273 MPa, says that the load added no plastic strain, and contains neither "the part
  yielded" nor "the load yielded".
- **V22b (vi)** the same column at 1200 N with `plasticity {"max_iterations": 200}`: the column is statically
  determinate, so its peak von Mises is F / A = 300 MPa within 1e-4 relative (the Newton tolerance is 1e-6 of the
  step's first residual); `added_peak` above 0 and `load_yielded_the_part` true; one `SERVICE_YIELD_EXCEEDED`, which says
  that the load yielded the part and names J2's 273 MPa.
- **V22b (vi), amended 2026-11-07 after its first run.** As written it did not hold: the 1200 N column yields over its
  whole volume, where the stage's modified Newton iteration (on the elastic stiffness) contracts the residual by only
  about H / (E + H) = 3 % per iteration (H 2157.6 MPa, E 71 GPa), so the load step stopped after 201 iterations at
  0.27 N against a tolerance of 1e-6 of its first residual, with `SERVICE_NOT_CONVERGED`; the build was kept, as section
  19 rules, and no `SERVICE_YIELD_EXCEEDED` was written. That is the test's design, not the clause under test. (vi)
  now reads V19f's plastic service above yield instead (V19f's block under 400 N, `plasticity {"max_iterations": 200}`),
  which yields locally and converges: one `SERVICE_YIELD_EXCEEDED`, which says that the load yielded the part and names
  J2's 273 MPa, with `added_peak` above 0 and `load_yielded_the_part` true. The column at 1200 N and its 300 MPa peak
  are dropped.

**The library check ties each value to its direction.** V22b (iv)'s rule "each value, in MPa, appears in its source
text" passes a swapped pair, since both numbers stand in the same sentence, and the supports' index of supports.md
section 6 takes `yield_strength_across_layers_pa` alone. From this review `tools/matcheck.py` requires each value to
stand in its source text followed by its direction's tag (optionally a "+- N" spread, then "MPa (", then "XY" or
"horizontal" for along the layers, "Z" or "vertical" for across them), as all eleven records write it.

- **V22b (iv), extended 2026-11-07.** `tools/matcheck.py --selftest` catches four broken copies, each naming the record
  and the rule: the three of V22b (iv) and a fourth, `alsi10mg_lpbf` with its two values swapped. The library passes.

**What was run after the review (2026-11-07).** On the development Mac through the limiter, with the code committed
after the criteria above.

| ID | Measured | Result |
|---|---|---|
| V22b (v) | the V22b column at 1072 N with `plasticity {}`: peak von Mises 268.0000000000032 MPa (1.2e-14 relative of F / A); `results.plasticity` J2 at 273 MPa, `yielded` false; `plastic_strain.added_peak` 0, `load_yielded_the_part` false; `yield.result` "exceeded" against 263 MPa; one `SERVICE_YIELD_EXCEEDED`, ending "263 MPa: J2 runs at its yield of 273 MPa (results.plasticity) and the load added no plastic strain (results.service.plastic_strain.added_peak 0), so nothing capped the stress between the yield checked here and J2's" | pass |
| V22b (vi), as written | the column at 1200 N, `max_iterations` 200: the load step stopped after 201 iterations at 0.27 N (tolerance 1e-6 of its first residual), `SERVICE_NOT_CONVERGED`, the build kept and no `SERVICE_YIELD_EXCEEDED` | not met; amended as stated above |
| V22b (vi), as amended | V19f's block under 400 N, `max_iterations` 200 (100 iterations): `added_peak` 0.00585, `load_yielded_the_part` true; one `SERVICE_YIELD_EXCEEDED`, ending "263 MPa: the load yielded the part (results.service.plastic_strain.added_peak 0.00585) and J2, at its yield of 273 MPa, redistributed the stress" | pass |
| V22b (iv), extended | `tools/matcheck.py --selftest`: 4 of 4 broken copies caught, the fourth "alsi10mg_lpbf: yield_strength_along_layers_pa 263000000.0 is not tagged XY or horizontal in its source text (the pair swapped?)"; the library passes (38 materials) | pass |
| V22d, again | the full `tools/lpbfflow.py` with `LPBFFLOW_RECORD`: 836 passed, 0 failed, in 374 s (the count includes every `job_status` poll, so it moves with the machine's speed and is not compared between runs). `--compare` against af54646's record with the options of 22.4: 61 of 61 jobs identical, 2 requests retired, 12 only in the new record. Against the package's own record before the review (f3fcb313): 69 of 72 identical without options, the other three being F4's builds, which differ only in the keys of supports.md section 6's review (`band`, `band_depth`, `area_fraction_z`, `transverse_shear_mpa`, `label`, `label_reason`, `definition`, `not_covered`) and, in the 100 MPa build, the `SUPPORT_MAY_FAIL` message; with those keys and messages allowed, 72 of 72; F4g's build is the one request only in the new record | pass |

`tools/lpbfflow.py --service` 151 passed, `--scan` 144 passed and `--supports` 57 passed, each 0 failed;
`mechtest --lpbf-process` 38 passed, 0 failed.

**Rerun of 2026-11-08 on the committed code.** The run of the review above was cut off by a usage limit after the
code was committed (76862d7) and before `mechtest --printing` and `make test-quick` had run on it, so the resumed
fixer reran everything on that commit, on the development Mac through the limiter at load averages of 2 to 11. Make
found nothing to rebuild (no source newer than its binary) and no compiler warning. `mechtest --lpbf-process` 38
passed; `tools/matcheck.py --selftest` 4 of 4 broken copies caught and the library passes; `tools/lpbfflow.py
--service` 151, `--scan` 144 and `--supports` 57 passed, each 0 failed, with every number of the table above
reproduced; `lpbfresultstest` 41 passed. The full `tools/lpbfflow.py` with `LPBFFLOW_RECORD` passed 850, 0 failed, in
585 s. `--compare` against af54646's record with the options of 22.4: 61 of 61 jobs identical, 2 requests retired;
against the review's record of 2026-11-07 without options: 73 of 73 jobs identical apart from wall-clock timings, so
the results are reproducible run to run; against f3fcb313's record with the review's options: 72 of 72.
`mechtest --printing` passed 149, 0 failed, in 1397 s, every line equal to the package's run before the review apart
from seconds and F5's line (its index now printed as 11.1257355, and the label `elastic_sigma_zz_estimate`), and
every line of af54646's run (136) equal apart from seconds. `QUICK_JOBS=2 make -j2 test-quick` passed all 33 steps in
267 s after the build, 309 s with it (docs/release/GATES.md).

## 23. A layer-lumped thermal history of the build (`thermal_history`, 2026-11-08)

Written before the code, as the improvement wave's `lpbf-lumped-thermal` package (survey candidate
`metal-printing-lumped-thermal-history`; the fleet report of 2026-10-29, open item 3, the first half of it). The build has
had no temperature at all: the overheating check of section 16 is a steady conduction length, an indicator without time
or capacity. So an agent could not see what the interlayer time, the preheat or a thin overhang does to the temperature
the next layer meets. This section adds that temperature as a model quantity. It does not explain or correct the
bridges' transfer miss of GOALS.md G20 step 3: a law that scales the inherent strain with this history is step 9's, its
form and its fit are the owner's decision, and none is chosen here. The history is **not coupled** to the strain: every
mechanical number of a build is the same with it as without it.

### 23.1 The model

The thermal half of the FFF print engine (`src/mech/fffprint.c`, [print-results.md](print-results.md)) runs on the build's
own voxel mesh and supports with its mechanics switched off. What it does there, unchanged:

- **Layers.** The mesh is cut into simulation layers by element centroid height over the simulation layer thickness, the
  arithmetic `lpbf_build_once` uses, so layer k of the history is layer k of the build. An element is deposited in its
  layer when it has a whole face on the plate or shares a face with deposited material, directly or through elements of
  the same layer; one that does not yet (a piece over powder joined to nothing) waits for the layer that joins it, and
  one never joined is not deposited. Both are counted in the result (the strain build activates them with their layer
  unless `floating` is `defer`). Review, 2026-11-08: that agreement rested on the same arithmetic written twice and was
  not checked; every run now checks it before the engine starts (23.8, R2).
- **Deposition.** A simulation layer lumps the printed layers inside it: its material appears at once at the stated
  deposition temperature. Nodes it shares with material already there keep their temperature, and the enthalpy they miss
  is supplied as a nodal heat pulse in the first substep (into the plate's ledger on plate nodes), so the deposited
  energy is exact.
- **Time.** A simulation layer of thickness L_s lumps n = L_s / t_p printed layers (t_p the printed layer thickness) and
  lasts what the machine needs for them: n times a stated `layer_time` (recoat and exposure of one printed layer), or
  n times a stated `recoat_time` plus its scanned volume over `hatch_spacing` x `speed` x t_p (the part's volume and each
  support element's volume times its capacity fraction; contours, jumps and skywriting are not counted). It cools for
  that time and the next layer arrives.
- **Heat.** Conduction with the assigned material's k(T), rho(T) and cp(T) (a scalar value of the record is a constant,
  and a table is held at its end values beyond its range, both stated in the result); backward Euler with lumped
  capacity in `substeps` geometric substeps per layer (the engine's: a first step of the layer's time over 50, at most
  20 s, then a constant ratio; uniform steps when that fills the layer); the plate as a prescribed temperature at the
  build's plate nodes (the mesh's lowest node plane); supports as their homogenised bands (conductivity fractions along
  x, y and z, capacity fraction), as the overheating check and the FFF print use them; every other face adiabatic (the
  powder's conduction left out, as in section 16) unless a `film_coefficient` to a stated `gas_temperature` is given, which
  then acts on every exposed face of the deposited part and over the pattern surface of each support element. Not
  modelled: the laser path and the melt pool (the deposition temperature lumps them), latent heat, radiation (no LPBF
  record states an emissivity), the powder's conduction and capacity, the plate's own heat capacity, a cool-down after
  the last layer, and the cut, the stress relief and the service stage thermally.
- **Mechanics.** None. The engine's thermal-only mode (23.3) creates no stress history, needs no modulus or expansion,
  and neither releases a bed nor removes supports.

### 23.2 Inputs of `lpbf_build_run`: `thermal_history`

| Key | Meaning |
|---|---|
| `deposition_temperature` | the temperature a lumped layer is deposited at, for example `"1260 degC"`, or the word `"solidus"` or `"liquidus"`: the assigned material's value with its source. Required |
| `plate_temperature` | the build plate's temperature (the preheat). Required |
| `layer_time` | the time of one printed layer, recoat and exposure, for example `"20 s"`; or |
| `recoat_time` and `scan` `{speed, hatch_spacing}` | the recoat of one printed layer, and the exposure from the scanned volume. Exactly one of the two ways is required |
| `printed_layer_thickness` | t_p, for example `"0.04 mm"`. Required; when `scan_strategy` gives a printed layer too, they must agree within 1e-9 relative |
| `film_coefficient`, `gas_temperature` | optional, W/(m^2 K) on every exposed face; 0 or absent: adiabatic outside the plate. A film coefficient above 0 needs the gas temperature |
| `report_above` | optional temperature: the layers whose new top is hotter than it when the next layer arrives are listed |
| `substeps` | thermal substeps per simulation layer, 2 to 400, default 16 (23.6, V23c (ii), says what 16 costs in accuracy) |
| `provenance`, `source` | where the process values come from (a deposition temperature taken from the material carries the material's source instead). Required |

Refused (`INVALID_PARAMS` or `PRECONDITION_FAILED` naming the key, before any job): a missing deposition temperature,
plate temperature, layer time, printed layer thickness, provenance or source; both ways of giving the layer time; a
deposition temperature not above the plate temperature (and not above a given gas temperature); `"solidus"` or
`"liquidus"` with a material that states none; a material without conductivity, specific heat or density (each missing
one named); `adaptive_mesh` (the engine has no hanging-node constraints); `mode` `whole_part` (it has no build history);
a film coefficient above 0 without a gas temperature, or a negative one; substeps outside 2 to 400. `lpbf_calibrate`,
`lpbf_compensate` and `lpbf_supports_generate` refuse `thermal_history`: it belongs to a build. Without `thermal_history`
the operation, its model description, its spec hash and its summary are exactly what they were.

Review, 2026-11-08 (23.8): the four temperature keys (`deposition_temperature` unless it is a word, `plate_temperature`,
`gas_temperature`, `report_above`) need a unit, and a bare number is refused naming the key (R3); a mesh that is not of
voxels, and plate nodes that are not the mesh's lowest node plane, are refused here with the others instead of failing
in the job (R4).

### 23.3 What changes in the engine

`FffProcess` gains `thermal_only` (no `FffMech`: no stress increments, no release, no support removal; frames carry no
displacement or stress) and `layer_dwell` (seconds added to every simulation layer's time; 0 keeps the FFF timing
exactly), and its `deposition_rate` may be infinite (a layer takes no time for its volume). `FffFrame` gains a pointer to
the running ledger (`sum`: deposited, plate and gas heat so far). Every FFF caller initialises `FffProcess` by position
or by `memset`, so the new fields are zero and false there and every FFF result is unchanged (V23g).

`src/ctl/lpbf_thermal.[ch]` holds the input, the run on the case, the result and the files. `lpbf_job_run` runs it after
the strain build (a failure of the thermal solve keeps the build, as the service stage does: `results.thermal_history`
says where it stopped). The model description, and so the spec hash, gains `thermal_history` only when it is given.
Review, 2026-11-08 (23.8): a cancel requested during the history stops it at the engine's next frame and the job ends
cancelled (R1), and a failed history also puts `THERMAL_HISTORY_FAILED` into the summary's warnings (R4).

### 23.4 Results

`results.thermal_history`: `model_only: true`, `coupled_to_strain: false`, the label `indicator_lumped_layers` and its
reason; the inputs as used with their provenance and sources, n, and each simulation layer's time; the material's three
properties as used (constant or table, the table's range in degC); per layer: `time_s` (when the next layer arrives, from
the first deposition), `duration_s`, `top_mean_c` (the area-weighted mean over the layer's top faces still uncovered
then, each face its four nodes' mean), `top_max_c` and `top_max_xyz_mm` (the hottest node of those faces),
`part_max_c` and `part_max_xyz_mm` (the hottest node of the deposited material), `mean_c` (its volume mean),
`deposited_j`, `plate_j`, `gas_j` and `stored_j` (cumulative, relative to the reference temperature: the gas temperature
with a film, else the plate's); the hottest top on arrival over all layers and where; with `report_above`, the layers
above it; the ledger at the end (deposited, plate, gas, stored, `global_heat_balance`, `deposition_balance`); the elements
deposited late or never; thermal steps and seconds. Up to 60 layers the summary carries every row; beyond, the rows of
the first, the last and the hottest layers, and `thermal_history.csv` and `thermal_history.json` beside `results.nvt`
carry all of them. `results.nvt` is unchanged (it stores no temperature).

### 23.5 Acceptance, fixed before the first run

`./build/mechtest --lpbf-thermal` drives `fff_simulate` (V23a to V23d) and the LPBF adapter (V23e) directly; the material
values below are test values, not material data.

| ID | Case | Criterion |
|---|---|---|
| **V23a** | **lumped cooling**, closed form. A block 2 x 2 x 2 mm of 0.5 mm voxels on a support column of the same footprint 2 mm tall; simulation layer 2 mm (the support is layer 0, the block layer 1); k 400 W/(m K), rho 8000 kg/m^3, cp 500 J/(kg K); deposition 1500 K, plate and gas 300 K; 200 substeps. (i) A film of 100 W/(m^2 K) on the block's five exposed faces; the support conducts 1e-6 of the solid along x, y and z with a capacity fraction of 1e-6 and no pattern surface; each layer 48 s. (ii) No film; the support conducts 1e-3 along z (1e-6 along x and y), capacity 1e-6; each layer 120 s | the block's volume-mean temperature follows T_g + (T_0 - T_g) exp(-t / tau) within 0.5 % of T_0 - T_g at every substep from 0.05 tau to 3 tau after the block's deposition, with (i) tau = rho cp V / (h A) = 16 s (V 8 mm^3, A 20 mm^2) and (ii) tau = rho cp V H_s / (k f_z A_c) = 40 s (H_s 2 mm, A_c 4 mm^2, f_z 1e-3) |
| **V23b** | **1D transient conduction**, closed form. A column of one 0.25 mm voxel in section and 40 tall (10 mm), deposited as one simulation layer of 10 mm on the plate; k 20, rho 8000, cp 500 (alpha 5e-6 m^2/s, tau_1 = 4 L^2 / (pi^2 alpha) = 8.106 s); deposition 1500 K, plate 300 K, adiabatic elsewhere; the layer lasts 2 tau_1 | against the Fourier series of a slab at uniform T_0 with its base held at T_p and its top insulated (2000 terms): (i) with 400 substeps the top's temperature and the volume mean within 0.5 % of T_0 - T_p at every substep from 0.05 tau_1 on; (ii) with 200 substeps the worst error over the same substeps is at least 1.6 times that with 400 (first order in time) |
| **V23c** | **the growing column**, an independent solution. A column of one 0.25 mm voxel in section, ten 1 mm layers (four voxels each); k 10, rho 8000, cp 500; deposition 1500 K, plate 300 K, adiabatic elsewhere; each layer 0.5 s, 2 s and 8 s in turn. The reference is a 1D finite-difference solution written in the test: 40 cells per layer (ten times finer), backward Euler in 2000 uniform steps per layer, each new layer at the deposition temperature and the enthalpy of the node it shares mixed in | the top's temperature when each next layer arrives (and at the end of the tenth) against the reference, at every layer and for all three layer times: (i) with 64 substeps within 1 % of T_0 - T_p; (ii) with 16 substeps, the operation's default, within 3 %; (iii) with k(T) linear from 10 to 30 W/(m K) and cp(T) linear from 400 to 700 J/(kg K) over 300 to 1500 K (the reference solving the same tables in enthalpy form with Picard iterations), 64 substeps, within 1.5 % |
| **V23d** | **the layer-by-layer energy balance**. The column of V23c with layers of 2 s, constant properties and a film of 50 W/(m^2 K) to a gas at 300 K on every exposed face; 16 substeps | (i) after each layer the deposited heat equals k rho cp V_layer (T_0 - T_ref) within 1e-12 relative; (ii) at the end of each layer the stored heat, integrated by the test from the nodal temperatures (rho cp times each element's volume times the mean of its eight nodal T - T_ref, exact for a trilinear field on a box), plus the engine's plate and gas heat, equals the deposited heat within 1e-9 of it; (iii) the engine's `global_heat_balance` at most 1e-9 and `deposition_balance` at most 1e-12 |
| **V23e** | **where the heat stays**, the bridge of V13 through the LPBF adapter: 1 mm voxels and layers, legs x 0 to 3 and 9 to 12 mm to z = 4 mm, span x 0 to 12 mm from z = 4 to 6 mm, 4 mm wide; k 20, rho 8000, cp 500; deposition 1500 K, plate 300 K, adiabatic elsewhere; layer time 5 s; 16 substeps | (i) in layers 1 to 4 each leg's top is uniform and the two legs agree, every top node within 1e-6 of T_0 - T_p of the layer's top mean; (ii) when layer 6 arrives, the hottest node of layer 5's top lies at x = 6 mm (within 1e-9 mm), midway between the legs, and the top's largest temperature exceeds its area-weighted mean; (iii) the layer count, the per-layer rows and the ledger of the adapter's result equal those of `fff_simulate` driven directly on the same mesh, within 1e-12 relative |

Through the operation, `tools/lpbfflow.py --thermal` (and inside the full `tools/lpbfflow.py`):

- **V23f, the refusals**: each of the refusals of 23.2, and the three other operations refusing `thermal_history`, with
  its key named and no new run directory; among them `alsi10mg_lpbf` (no conductivity, no specific heat) naming both, and
  `"solidus"` with `maraging300_lpbf` (no solidus).
- **V23f, the outputs**, on the bridge of the main flow assigned `in718_lpbf` (cp and rho constants, k a table):
  (i) every number of `results` apart from `results.thermal_history`, and the warnings, identical to the same build without
  `thermal_history`, and its model description different only by the key `thermal_history`; (ii) `model_only` true,
  `coupled_to_strain` false, one row per layer; (iii) with `"solidus"`, the deposition temperature 1260 degC and the
  record's source text; (iv) the deposited heat rho cp V (T_0 - T_ref) for the part's volume within 1e-9 relative;
  (v) each layer's time equals n times the stated `layer_time`, and, with `recoat_time` and `scan`, n times the recoat plus
  the layer's volume over hatch x speed x t_p, within 1e-12 relative; (vi) `global_heat_balance` at most 1e-9;
  (vii) `thermal_history.csv` holds one row per layer and the same numbers as the summary's rows; (viii) the hottest node
  of layer 5's top when layer 6 arrives at x midway between the legs (as V23e (ii)); (ix) a build with supports
  (the T of section 16.4 with `supports`) runs, the deposited heat counts the supports at their capacity fraction and the
  ledger closes within 1e-9.
- **V23g, nothing else changes**: without `thermal_history`, the full `tools/lpbfflow.py` with `LPBFFLOW_RECORD` gives every
  job of the record of section 22 (af54646 and the package before this one) identical apart from wall-clock timings, the
  new requests of `--thermal` being only in the new record; `./build/mechtest --printing` gives every line of the same
  base's run equal apart from seconds (the FFF print's cases among them), plus the lines of this section.

The state after these checks, if they pass: implemented, verified (V23a to V23e against closed forms and an independent
solution), integrated in `lpbf_build_run`, reachable through MCP; not validated by a measured temperature.

### 23.6 What was run (2026-11-08)

On the development Mac, clang -O2 without fast-math, through the wave's limiter (background priority, load average 5 to
7 from the other agents), on the code of commit 547878d (the criteria above were committed first, in 9d2da92; the runs
of V23a to V23f were made on that code before it was committed, and the only change it then received is the type test
of one line of the operation's check, below). Every check of 23.5 passed on its first run but that line; no criterion
was changed.

| ID | Measured | Result |
|---|---|---|
| V23a (i) | the block under the film, tau 16 s: worst volume mean against T_g + (T_0 - T_g) exp(-t / tau) 2.63e-3 of T_0 - T_g over the 197 substeps from 0.05 to 3 tau; global heat balance 5.8e-12 | pass |
| V23a (ii) | the block on the support band conducting 1e-3 along z, tau 40 s: worst 2.86e-3 over 197 substeps; balance 9.1e-12 | pass |
| V23b | the 10 mm slab (tau_1 8.106 s), 400 substeps: worst top 1.90e-3 and mean 1.67e-3 of T_0 - T_p against the Fourier series from 0.05 tau_1 (391 substeps); 200 substeps: 3.53e-3 and 3.62e-3, so the worst error rises 1.91 times | pass |
| V23c (i) | 64 substeps, against the finite-difference reference: worst 5.76e-3 of T_0 - T_p with layers of 0.5 s, 3.25e-3 with 2 s, 1.86e-3 with 8 s (tops when the tenth layer is done 1452.1, 1061.3 and 570.6 K against 1452.0, 1059.8 and 569.0 K) | pass |
| V23c (ii) | 16 substeps, the default: worst 2.42e-2 (0.5 s), 1.63e-2 (2 s), 9.76e-3 (8 s) | pass |
| V23c (iii) | k(T) and cp(T) tables, 64 substeps: worst 3.73e-3 (0.5 s), 3.56e-3 (2 s), 2.12e-3 (8 s) | pass |
| V23d | the column under a film of 50 W/(m^2 K): deposited heat within 1.9e-16 of the closed form at every layer, stored (integrated in the test) + plate + gas within 7.6e-14 of the deposited at every layer; at the end 3 J deposited, 1.262 J into the plate, 1.294 J to the gas, 0.444 J stored; global balance 2.5e-14, deposition balance 3.7e-16 | pass |
| V23e | the bridge, six layers of 5 s: the legs' tops uniform to 2.4e-16 of T_0 - T_p; layer 5's top when layer 6 arrives, mean 483.94 K, hottest 538.00 K at x = 6.000000000 mm; the adapter's six rows and ledger equal the engine's driven directly to the last bit (largest difference 0); results.thermal_history model only, not coupled, six rows | pass |

`./build/mechtest --lpbf-thermal`: 14 passed, 0 failed, in 12 s (build/mt_thermal_run1.log of the worktree).

**V23f, `tools/lpbfflow.py --thermal`.** First run: 92 passed, 1 failed. The failing line was V23f (v) with the stated
layer time: the six durations were 4.999999999999999, 4.999999999999997, 5.0000000000000036, 5.0000000000000036, 5 and 5
s, every one within 1e-12 of 5 s, but the check also required each to be a Python float and the JSON writer gives 5 as
an integer. The type test was a defect of the check, not of the criterion: it now accepts any number (and the scan
variant's check the same). Second run: 93 passed, 0 failed, in 18 s. Measured there: every refusal of 23.2 with its key
named and no run directory (missing deposition or plate temperature, provenance, source or printed layer by the schema;
no layer time `PRECONDITION_FAILED`; both ways `INVALID_PARAMS`; a deposition at 1260 degC on a plate at 1300 degC;
a film without a gas temperature; a negative film; one substep; a printed layer of 2 mm on 1 mm layers; adaptive_mesh
`UNSUPPORTED`; whole_part; `lpbf_calibrate` and `lpbf_compensate` by their schemas, `lpbf_supports_generate` by the
engine; `alsi10mg_lpbf` named with conductivity and specific heat, `maraging300_lpbf` with its missing solidus). The
bridge in `in718_lpbf` with the solidus (1260 degC, the source text of SMC-045 Table 2), a plate at 80 degC, 0.04 mm
printed layers (n = 25) and 0.2 s per printed layer: every number of `results` and the warnings identical to the build
without the history, the model different only by `thermal_history`; six rows; deposited 807.4496448 J, rho cp V
(T_0 - T_ref) for 192 mm^3 within 1e-9; each layer 5 s within 3.6e-15; with a recoat of 0.1 s, 960 mm/s and 0.11 mm,
each layer's time n x recoat + V_k / (h v t_p) within 1e-12; global balance 2.1e-11; the csv's rows equal the
summary's; the tops on arrival 80.0, 80.4, 91.1, 122.9, 297.9 and 355.0 degC (mean), layer 5 hottest 349.0 degC at
x = 0, midway between the legs of the centred bridge; the conductivity table's end (1093.33 degC, below the solidus)
warned in `results.thermal_history.warnings` and not among the build's; the T on block supports: supports of
46.08 mm^3 of material, deposited heat rho cp (160 + 46.08) mm^3 (T_0 - T_ref) = 866.662618752 J within 1e-9, 288
elements deposited, none late or never, balance within 1e-9.

**V23g, nothing else changes.** The full `tools/lpbfflow.py` with `LPBFFLOW_RECORD` passed 942, 0 failed, in 646 s (its
count includes every `job_status` poll). `--compare` against the record of the package before this one (904a91d,
`build/record_fix.jsonl` of the lpbf-followups worktree): 73 of 73 jobs identical apart from wall-clock timings, the four
builds of `--thermal` only in the new record; against af54646's record with the options of 22.4: 61 of 61 identical,
the two requests section 22 retired. `./build/mechtest --printing` passed 163, 0 failed, in 1118 s: each of the 110
lines of 904a91d's run (149 checks; `build/fx_mt_printing.log` of that worktree) appears in the new run, in order and
equal apart from seconds, the FFF print's cases among them (the print, the path-ordered deposition, the stored times),
and the 16 lines V23a to V23e add are equal to those of `--lpbf-thermal`. So without `thermal_history` the LPBF build
and the FFF print solve what they solved before: V23g passes.

### 23.7 What is open

- **The coupling.** No law reads this history; the form of one that scales the inherent strain with the heat a layer
  meets and with the part's geometry, and its fit on the AM-Bench bridges, are GOALS.md G20 step 9 and the owner's
  decision. The history was built so that such a law has a verified input, nothing more.
- **Validation.** No temperature here has been compared with a measurement. A measured interlayer or thermocouple
  history of a published LPBF build (with its process values and source) would be the first; none is in the repository.
- **Accuracy at the default.** With 16 substeps the growing column of V23c is within 2.4 % of the reference, with 64
  within 0.58 %: backward Euler is first order in time, so a study of a temperature should check its answer at twice
  the substeps. One element per simulation layer (the usual LPBF mesh) adds the spatial error of a coarse layer; it was
  not measured here.
- **Not run.** Linux (the node is offline): every number above is from the Mac. The sanitizers of `make check` stage
  B were not run on this package.

### 23.8 The review of the package (2026-11-08): what changes, criteria before the code

A review of commits 9d2da92 to a0ac5e1 found five defects. None of them touches a number of 23.6. What changes, and
why:

- **R1, a cancel during the history.** The frame callback of `lpbf_thermal_run` never stopped the engine, so a cancel,
  or a server shutdown, requested during the history was ignored: the job ran to its end and finished `succeeded`, and
  the `CANCELLED` branch of `lpbf_job_run` could fire only when the solve had failed for another reason. Now
  `lpbf_thermal_run` takes the job (NULL outside one). At every frame of the engine (each layer's deposition and the end
  of its interval) it stops when a cancel is requested, its error says so and names the layer, and the job ends
  `cancelled` with "cancelled during the thermal history". At the end of each layer it reports the progress
  0.90 + 0.08 (k + 1) / n with the stage "the thermal history, layer k + 1 of n".
- **R2, the layers of the history and of the build.** 23.1 says that layer k of the history is layer k of the build.
  That held because `fff_plan` and `lpbf_layer_assign` repeat the same arithmetic. Nothing checked it, and
  `lpbf_layer_assign` reads the case's own layer positions (`layer_xyz`, set today only by `lpbf_compensate`, which
  refuses `thermal_history`) where `fff_plan` does not. Now every run compares the two before the engine starts: the
  plan's layer count must equal `lpbf_layer_assign`'s, no element may be deposited before its build layer, and the
  elements deposited after their build layer must be exactly the plan's late ones. On any difference the history does
  not run (`ran` false, the build kept, R4), and the error names the two counts or the first element that differs. The
  check catches every difference that moves elements one way. Two opposite differences that cancel in the count of late
  elements would pass it, because `fff_plan` does not return its geometric layers.
- **R3, temperatures without a unit.** A bare number for `deposition_temperature`, `plate_temperature`,
  `gas_temperature` or `report_above` was read in kelvin, with no bound but 0 K. The FFF print reads its own
  temperatures from bare numbers in degC, so `plate_temperature: 80` gave a plate at -193 degC and was accepted, against
  rule 3. These four keys now need a unit (`"80 degC"`, `"353.15 K"`). A bare number is refused naming the key: by the
  schema, which types them as strings, and by the engine when it is reached without the schema. A string without a unit
  was refused already.
- **R4, a failed history in the summary.** When the history fails, the build stands and `results.thermal_history` says
  `ran` false with the error (23.3). The summary's warnings said nothing, unlike the service stage's
  `SERVICE_NOT_CONVERGED`. Now they carry `THERMAL_HISTORY_FAILED` with the error. Two conditions on the mesh were found
  only in the job: a mesh that is not of voxels, and plate nodes that are not the mesh's lowest node plane. They are
  now refused at case build with the other refusals of 23.2 (`UNSUPPORTED` and `PRECONDITION_FAILED`, before any job),
  and stay in the run as guards.
- **R5.** docs/map/GEMS.md counted 30 suites in `make test-quick`; with this package's row there are 31. Not a criterion.

No criterion of 23.5 changes. Added before the code of the review, in `./build/mechtest --lpbf-thermal` on the bridge
of V23e with its values (1 mm voxels and layers, six layers):

| ID | Case | Criterion |
|---|---|---|
| **V23h** | (i) R1: a job of the operations' job manager (jobs.c) whose cancel is requested before its run calls `lpbf_thermal_run` with it, the run returning as `lpbf_job_run` does | `lpbf_thermal_run` returns false at the engine's first frame, with no layer done, `ran` false and an error naming the cancel; the job ends `cancelled` |
| | (ii) R2: the case given layer positions; (a) equal to its nodes; (b) every z doubled (twelve build layers against the plan's six); (c) the node at x 1, y 1, z 3 mm raised by 4.8 mm, so that its elements between z 2 and 4 mm are built a layer later than the plan deposits them; (d) the node at x 6, y 1, z 5 mm lowered by 4.8 mm, so that its elements between z 4 and 6 mm are built a layer earlier | (a) the history runs and its rows and ledger equal those of V23e exactly; (b) refused naming both layer counts; (c) refused naming an element deposited before its build layer; (d) refused naming the count of elements deposited after their build layer against the plan's late ones (0); every refusal leaves `ran` false and the rows empty |
| | (iii) R3: `lpbf_thermal_parse` on the request of V23f with, in turn, a bare number for `plate_temperature` (80), `deposition_temperature` (1533.15), `gas_temperature` (313.15, with a film of 20 W/(m^2 K)) and `report_above` (500) | each refused, the message naming the key and asking for a unit; the same request with every temperature given with a unit accepted |
| | (iv) R4: the bridge with one plate node released (its `fixed` cleared) | `lpbf_thermal_check` refuses before anything runs, its error naming the plate; `lpbf_thermal_run` fails with `ran` false; `lpbf_thermal_json` given a warnings array adds `THERMAL_HISTORY_FAILED` carrying the error and writes `ran` false with it; for the run of V23e it adds no warning |

Through the operation, `tools/lpbfflow.py --thermal` adds to V23f: (x) `plate_temperature` 80 and
`deposition_temperature` 1533.15 as bare numbers, each refused `INVALID_PARAMS` naming its key, with no new run
directory.

V23g again, on the code of the review: the full `tools/lpbfflow.py` with `LPBFFLOW_RECORD`, every job identical apart
from wall-clock timings to this package's first record (`build/record_thermal.jsonl`, the four builds of `--thermal`
among them); `./build/mechtest --printing` with every line of this package's first run (`build/mt_printing.log`) equal
apart from seconds, plus the lines V23h adds; `make test-quick` passing every step.

**What was run (2026-11-08).** On the development Mac, clang -O2 without fast-math, through the wave's limiter
(background priority, load average 3 to 7 from the other agents), on the code of commit 3a78781 (the criteria above
committed first, in 50a16f2). Every check passed on its first run; no criterion was changed.

| ID | Measured | Result |
|---|---|---|
| V23h (i) | a job of the job manager cancelled before its run called `lpbf_thermal_run`: the run returned false at the engine's first frame, 0 of 6 layers done, `ran` false, the error "cancelled during the thermal history, at layer 1 of 6"; the job ended `cancelled` | pass |
| V23h (ii) | (a) layer positions equal to the nodes: the six rows and the ledger equal to those of the same run without them, bit for bit; (b) every z doubled: refused, "the thermal history's plan has 6 simulation layers and the build 12"; (c) the node at (1, 1, 3) mm raised by 4.8 mm: refused, element 48 deposited in layer 3 before its build layer 4; (d) the node at (6, 1, 5) mm lowered by 4.8 mm: refused, 8 elements after their build layer against the plan's 0 late; each refusal with `ran` false and no row | pass |
| V23h (iii) | `plate_temperature` 80, `deposition_temperature` 1533.15, `gas_temperature` 313.15 and `report_above` 500 as bare numbers: each refused `INVALID_UNIT`, "thermal_history.KEY: the bare number ... has no unit"; the same request with every temperature with its unit accepted | pass |
| V23h (iv) | plate node 0 released: `lpbf_thermal_check` refused `PRECONDITION_FAILED`, "node 0 at z = 0 mm lies on the lowest plane and is not held by the plate"; the run failed with `ran` false; `lpbf_thermal_json` pushed one warning, `THERMAL_HISTORY_FAILED`, carrying that error, and wrote `ran` false with it; for the run of V23e it pushed none | pass |
| V23f (x) | through MCP, `plate_temperature` 80 and `deposition_temperature` 1533.15: `INVALID_PARAMS` by the schema ("/thermal_history/plate_temperature: must be string - got number 80"), no run directory | pass |
| V23g | the full `tools/lpbfflow.py` with `LPBFFLOW_RECORD`; `--compare` against this package's first record and against 904a91d's; `./build/mechtest --printing` against this package's first run; `make test-quick` | pass |

`./build/mechtest --lpbf-thermal`: 23 passed, 0 failed (the 14 of 23.6 and the 9 of V23h), 11.2 s; again after the last
change of the review's code (the row count reset at the start of a run), 23 of 23 in 11.0 s alone; the lines of V23a
to V23e equal to those of 23.6 apart from seconds. `tools/lpbfflow.py --thermal`: 99 passed, 0 failed (the 93 of 23.6
and the 6 of V23f (x)) in 17 s, every other line equal to that of 23.6. The full `tools/lpbfflow.py`: 936 passed,
0 failed, in 424 s (its count includes every `job_status` poll, so it is not the 942 of 23.6 plus six). `--compare`
against this package's first record (`build/record_thermal.jsonl`): 77 of 77 jobs identical apart from wall-clock
timings, the four thermal builds among them; against 904a91d's: 73 of 73, the four thermal builds only in the new
record. `./build/mechtest --printing`: 172 passed, 0 failed, in 932 s; each line of this package's first run
(`build/mt_printing.log`) appears in the new run in order and equal apart from seconds, but the section's header and
the total (163 then), and the 9 lines of V23h are new. `QUICK_JOBS=2 make -j2 test-quick`: all 34 steps passed in 231 s
after the build (load average 4 to 7; `build/fix_testquick2.log`). A first attempt at it stopped with a syntax error of
`tools/quick.sh`: a comment of that script was edited while the run's build was going on, and bash resumed reading the
changed file at its old offset; the file itself parses (`bash -n`), and the run was repeated after the other runs with
nothing edited. Every number is from the Mac; Linux waits for the node.

On the merged tree of the third wave (improve/wave3-int, 2026-11-08, sections 22 and 23 beside seven other packages;
docs/release/GATES.md): `./build/mechtest --lpbf-process` 38 of 38 and `--lpbf-thermal` 23 of 23 in `make test-quick`,
the full `tools/lpbfflow.py` 942 passed, 0 failed, its `--compare` against this package's last record
(`build/fix_record.jsonl`) 77 of 77 jobs identical apart from wall-clock timings and against 904a91d's 73 of 73, and
`./build/mechtest --printing` 172 passed, every line equal to this package's run apart from seconds. No criterion
changed.
