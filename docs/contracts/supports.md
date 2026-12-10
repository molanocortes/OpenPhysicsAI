# Contract: support structures as typed physics (T16)

Up: [lpbf-build.md](lpbf-build.md) (section 11 is the overhang rule this builds on). Written 2026-09-19 **before the
code**, on the owner's direction (VISION.md, 2026-09-19): supports are physics, not a stiffness fudge; they change the
heat path and the mechanics; an agent must be able to choose and control every parameter.

## 1. What an agent controls

One operation, `lpbf_supports_generate`, takes a support **type** and its geometric parameters, each a quantity with a
unit and a provenance (`user`, `published`, `assumed`; a value without a source is refused, as every other input of the
build). It returns the support volume, the contact area on the part, the overhang faces it served, the ones it left
(steep, or standing on the part) and the homogenised properties it derived. `lpbf_build_run` then builds with that
support set; the FFF print (`print_run`) accepts the same set for its heat model and its stress history.

| type | geometry of the unit cell | parameters (besides the common ones) |
|---|---|---|
| `block` | a square grid of thin vertical walls | `wall_thickness`, `spacing` |
| `thin_wall` | parallel thin vertical walls | `wall_thickness`, `spacing`, `direction` (x or y) |
| `cone` | a cone per grid point, wide at the plate, narrow at the part | `base_radius`, `top_radius`, `spacing` |
| `tree` | a trunk per coarse grid point, branching to tips at the part | `trunk_radius`, `branch_radius`, `spacing` (tips), `trunk_spacing`, `branch_height` |
| `lattice` | a body-centred cubic strut lattice | `cell_size`, `strut_diameter` |

Common: `critical_angle` (the overhang threshold, section 11 of lpbf-build.md), `offset_from_part` (no support within
this horizontal distance of a part wall that is not an overhang), `height_above_plate` (places the part), `interface`
(`tooth_height`, `tooth_pitch`, `contact_fraction`: the top band of the support touches the part only on teeth),
`relative_density` (of the printed support material against the part), and `channels` (`excluded`, the rule; or
`supported`, the sensitivity). The scalar `stiffness_fraction` of wave 4 stays accepted as type `homogeneous`, so every
earlier result can be reproduced.

**Defaults and their sources.** No published numeric default was found for any of these parameters: the critical
surface angle, a shell support's thickness, the supports' relative density (supports printed like the part are 100 %)
and a support lattice's homogenised stiffness (its solid's scaled by its volume fraction) are all inputs. Every default
below is therefore **assumed** and says so in the result.

## 2. Homogenisation: properties from the geometry

For a support type and its parameters the unit cell (one pitch in x and y) is voxelised finely enough that the thinnest
feature spans at least two voxels, and solved explicitly:

- **stiffness**: the cell is compressed vertically with its side faces held in their normal direction (the periodic
  condition of a cell in an array under uniaxial strain), hex8 elements of `src/fem/solid.c`. The fraction is the
  vertical stiffness of the cell over that of solid, `C33_cell / C33_solid`, and the lateral one `C11_cell / C11_solid`
  is reported with it. The build applies the vertical fraction as an isotropic scale (the support elements' modulus and,
  with plasticity, their yield stress); the anisotropy it ignores is stated in the result.
- **conduction**: a temperature difference across the cell, side faces insulated, finite volumes on the same voxels;
  vertical and lateral conductivity fractions. The heat model takes them as an orthotropic conductivity (the thermal
  material's principal values).
- **capacity**: the solid fraction of the cell times `relative_density`.

Types whose section changes with height (cone, tree, the tooth band) are solved slab by slab at the build's layer
height, and every support element takes the fractions of its own height. `relative_density` multiplies all three
(a voxel's stiffness scales with its volume fraction).

## 3. Removal

Supports are removed as element death, after the cut and in one step with it when the cut frees the part (lpbf-build
section 12). The **interface tear-off** is stated: the force the supports carried into the part just before removal,
over the interface nodes, is written to the result: the largest nodal force and the sum of their magnitudes. It is the
load the part releases when they go. Its resultant is zero whenever the part stands on its supports only (the
eigenstrain loads the part by itself), which is the check, not the quantity.

**Amendment, 2026-10-09: the tear-off on an adaptive mesh.** There the supports also act on the part through the
hanging-node constraints: those of the part's coarse elements standing on fine supports, and those of coarse supports
under fine part elements, which leave with the supports. The tear-off now includes the forces of the constraints that
leave with them, and the part's nodes include the hanging nodes on its coarse elements' faces; before, its resultant on
an adaptive mesh was not zero even when the part stood on its supports alone (804 to 5 120 N on a private design study's nozzle spike).
S9 now holds on an adaptive mesh too ([lpbf-build.md section 14](lpbf-build.md#14-the-release-on-an-adaptive-mesh-2026-10-09),
V12d). The largest nodal force and the sum of magnitudes are nodal quantities: they depend on the mesh, as on any mesh.

## 4. Verification cases and criteria (registered before the code)

| id | case | criterion |
|---|---|---|
| S1 | a unit cell that is all solid | stiffness and conduction fractions 1 to 1e-9 |
| S2 | parallel walls, thickness t on pitch s | conduction fraction across the walls' plane (vertical) equals t / s to 1e-9; stiffness fraction equals (t / s) E / (1 - nu^2) / C33_solid within 1 % (a wall free on its faces, confined along its length) |
| S3 | every type, voxel size halved | fractions change by less than 5 % |
| S4 | the tooth band with contact fraction c | its conduction fraction is c times that of the band below it, to 1e-9 on voxels that resolve the teeth |
| S5 | the bridge of lpbf-build section 11 at 0.25 mm voxels, block supports (0.5 mm walls, 2 mm pitch), eigenstrain build: the supports meshed explicitly as walls against the homogenised support at the same voxels | largest displacement of the deck on the plate within **10 %**; largest displacement after removal within 10 % |
| S6 | the same bridge in the FFF heat model, explicit walls against homogenised | temperature rise above the bed at the deck's mid-span top at the end of printing within **5 %**; heat into the bed over the print within 5 % |
| S7 | the generator | a box on the plate gets none; the bridge's span only; a closed channel none (`channels: excluded`); `offset_from_part` keeps supports that distance from a vertical wall; volume and contact area equal the counted voxels times their fractions |
| S8 | the operation | a parameter without a unit or a provenance is refused; an unknown type is refused; every default used is listed as assumed in the result |
| S9 | removal | after removal no support element is active; for a part standing on its supports only, the resultant of the interface forces is zero to 1e-6 of their largest nodal value |

Criteria S5 and S6 decide whether the homogenised support may be used for a part: if either fails, the result says
so and the tolerance is not widened after the fact.

## 5. Results

To be filled in by the runs, with dates. Nothing above changes except by dated amendment.

### Amendment 2026-09-19 (before the run it adds): S5b

S5 as registered cannot discriminate: on the bridge the legs carry the part, and filling the gap solid instead of
with the block support moves the largest displacement by 0.9 % on the plate and 4.2 % after removal, inside the 10 %
that the correct homogenisation also meets. Added, with the same tolerance and before it was run: **S5b**, a slab
12 x 4 x 2 mm standing 4 mm above the plate on block supports alone (0.5 mm walls, 2 mm pitch, 0.25 mm voxels and
layers), explicit walls against the homogenised block: largest displacement on the plate and after removal (held
3-2-1) within 10 %. The solid fill is run beside it to show the criterion can fail.

### Results, 2026-09-19

**S1 to S4, the unit cells** (`build/mechtest`): an all-solid cell has every fraction 1 to 1e-9; parallel walls
conduct their area fraction exactly and are as stiff as `(t/s) E/(1-nu^2)` to 0.00 % (0.18935 of C33); halving the
voxels moves every type by less than 5 % at the default resolution (block 0.1 %, thin wall 0.0 %, cone 2.0 %, tree
1.3 % and 2.2 %, lattice 4.2 % and 2.2 %); the tooth band conducts 0.500000000 of the wall below it. Two things were
needed and are part of the method: voxels carry their solid volume fraction (4 x 4 x 4 samples) instead of a
staircase, which the inclined struts of tree and lattice need to converge; and the default resolution is four voxels
across a wall or cone, eight across a strut. The stiffness is the full orthotropic matrix by periodic homogenisation
(six macro strains, periodic fluctuation through the solver's constraint table), not one fraction.

**S5, the bridge** (explicit walls against the homogenised block, same 0.25 mm voxels, same 42.0 mm^3 of support):
largest displacement on the plate +0.31 %, after removal -0.40 %: **passes**. But it does not discriminate: the
solid fill passes too (-0.9 %, -4.2 %), because the legs carry the bridge.

**S5b, the slab on supports alone** (amendment above): the homogenised block misses the largest displacement on the
plate by **-23.5 % (fails)** and after removal by **+11.6 % (fails)**; with the earlier isotropic scaling it was
-20.8 % and +7.3 %; the solid fill -45.6 % and -15.7 %. The top surface agrees within 2 % everywhere on the plate
(-0.00309 mm at mid-span in both); the difference is local. The slab's underside dips at every wall line and rises
between them (-0.0067 against -0.0044 mm), and its edges, which overhang the outermost wall by 0.75 mm, curl up by
0.0072 mm against 0.0030 mm homogenised: the largest displacement sits at the corners, on that overhang. A
homogenised support has no pitch, so it cannot represent a part overhanging its last support or bending between
walls, and here the pitch (2 mm) equals the slab's thickness. After removal the freed slab's mid-span differs by 18 %
(-0.0173 against -0.0205 mm), which is the locked-in stress the continuous support leaves. What this means for use:
the homogenised support reproduces the part's field away from the supported face when the pitch is small against
the part, and not the extreme values at a supported face or an overhanging edge. The tolerance is not widened.

**S6, the bridge in the FFF heat model** (generic PLA, 0.25 mm voxels and layers, 210 degC nozzle, 60 degC bed,
explicit walls against the homogenised block of the same walls, same 42.0 mm^3 of support). First run, the support
exchanging heat with the air only through the outer faces of its voxels: the deck's top at mid-span ends the print
44.8 K above the bed against 35.3 K explicit (**+27 %, fails**), and 6.96 J flow into the bed during the print
against 2.04 J (**+241 %, fails**). The walls lose most of their heat through their own large surface to the air; a
continuum support has none, so its heat goes down into the bed and up into the deck.

Model change made because of that failure (the criterion unchanged): the unit cell also yields the pattern's surface
per volume (faces between voxels at least half full and the rest, periodic, the slab's cut faces excluded: 1.5 per mm
for 0.5 mm walls on a 2 mm pitch), and each support element exchanges heat over that area, convection with the film
coefficient and grey radiation with the material's emissivity, spread evenly over its six faces in place of its voxel
skin. Nothing is fitted: the area comes from the geometry, the coefficients are the process's.

After that change: the deck's rise **38.5 K against 35.3 K (+9.0 %, fails)** and the heat into the bed during the
print **4.24 J against 2.04 J (+108 %, fails)**. The change closes two thirds of the temperature gap and more than
half of the heat gap, and S6 stays failed at its registered 5 %. What is left is not explained yet: candidate causes,
not verified, are the contact between the support region and the legs (the homogenised block fills up to them, the
explicit walls along x stop 0.75 mm short, those along y touch them), the conduction into the deck through a
continuous face instead of wall lines, and the pitch again (2 mm walls under a 2 mm deck). The homogenised thermal
support is therefore not yet a verified model; its results are reported with this row next to them.

**The cylinder head, two support types** (4 mm, elastic, Rot as the report states it, overhang rule, each type on its
assumed defaults, 2026-09-19; the part and its run records were removed from the repository on 2026-09-27 for
copyright, by the owner's decision, and the numbers stay as the record):

| support | support volume | on the plate, max | separated, max | valve seats on the plate, mean | separated, mean | largest tear-off force | wall | peak memory |
|---|---|---|---|---|---|---|---|---|
| homogeneous 0.3 (wave 4 input) | not derived | 1.757 mm | 1.622 mm | 0.150 mm | 0.367 mm | not recorded | 566 s | 544 MB |
| block (0.2 mm walls, 1 mm pitch) | 153 792 mm^3 | 1.756 mm | 1.622 mm | 0.152 mm | 0.375 mm | 7 961 N | 371 s | 628 MB |
| tree (1 mm trunks on 6 mm, 0.45 mm branches to 2 mm tips) | 40 826 mm^3 | 1.756 mm | 1.573 mm | 0.156 mm | 0.409 mm | 3 963 N | 534 s | 651 MB |

The largest displacement on the plate does not depend on the support type, because it sits on the external shelf
that the overhang rule leaves unsupported (lpbf-build section 11). The support type shows where the part stands on
its supports: the tree, a quarter of the block's volume and half its tear-off force, lets the separated part spring
back 3 per cent less at its maximum and 9 per cent more on the valve seats. Both are elastic supports on assumed
defaults, not a statement about any commercial tool's supports.

### S10, the cantilever's own comb as supports (run 2026-09-19, at the architect's request)

The calibration cantilever carries itself on its comb: 1 mm teeth on a 2 mm pitch, ribs across the full width. Every
result of this project meshes those teeth explicitly. S10 replaces them with this contract's supports, generated under
the beam by the overhang rule and homogenised from their unit cell, keeps this project's fitted strains (fitted on the
explicit-teeth model) and asks the pre-registered question of the validation protocol: do P14, P11 and P08 stay inside
**15 per cent** of the measurement? Run with a script of 40 s per model; the script, its records and the measurements
were removed from the repository on 2026-09-27, so the table below is the record of that run.

| model of the comb | P14 X | P14 Y | P11 X | P11 Y | P08 X | P08 Y |
|---|---|---|---|---|---|---|
| explicit teeth (the entry on the board) | +2.55 % | -3.18 % | +2.33 % | -1.16 % | +2.07 % | +0.10 % |
| **thin_wall supports, the comb's own pattern** | +82.6 % | +99.1 % | +78.6 % | +104.1 % | +74.0 % | +107.6 % |
| **block supports** | -80.8 % | -79.4 % | -81.2 % | -78.9 % | -81.7 % | -78.6 % |

**S10 fails, in both directions, and the unit cell says why.** For walls whose normal is x (the comb's ribs), the cell
gives C22 = C33 = 0.5611 E and G_yz = 0.188 E, all as expected for half-dense walls, and **G_zx = G_xy = 0**: an
infinite array of parallel plates, separated by gaps, has no shear stiffness across them, because each plate tilts
freely. A real tooth cannot: it is welded to the plate below and to the beam above, and it is 6 mm tall, three pitches.
The comb's stiffness is an end effect, which homogenisation removes by construction, so the beam curls about twice as
far. Block supports, whose walls run both ways, carry that shear and overshoot the other way by a factor of five.
**Conclusion, and the rule this contract now carries: a homogenised support may not replace a support structure whose
height is a few pitches or whose stiffness comes from its ends.** Where the support structure is part of the
calibration geometry, as the comb is, it stays meshed. This is the same limit S5b found (the largest displacement at a
supported face), measured here against a real measurement instead of another model.

**One change the run forced** (in the code, not in the criteria): a support's homogenised matrix now carries a
millionth of the solid's isotropic matrix beside it. Parallel walls carry nothing across their gaps and nothing in two
of the three shear modes, and an element whose matrix is singular has no stiffness to condense; the build refused to
assemble before it.

## 6. Will the supports fail: a wall-stress index (2026-11-07)

Written before the code (the improvement wave's `lpbf-followups` package, survey candidate
`metal-printing-support-failure-check`, with the skeptic's corrections).

**Why.** A support that cracks during the build, or tears off the part at removal, is a common reason an LPBF build
fails, and commercial tools warn about it. The supports here are homogenised: their stress is a macroscopic stress,
reported only as a peak (`peak_von_mises_gauss_point_supports`), and the yield check was moved to the part when a
2150 MPa support peak made it meaningless (fleet report). The macroscopic stress is not the stress in the walls, and
nothing told an agent whether the walls hold.

**Which supports, and which mode.** Typed supports (`block`, `thin_wall`, `cone`, `tree`, `lattice`) and `explicit`
ones: every one of them is built with its own orthotropic matrix and is elastic (section 2: no yield, the stiffness
scale ignored), so its stress is not capped and an index can be read from it. The `homogeneous` type has no geometry,
so no load-bearing area: the index is not computed and the result says why (with plasticity its yield is already scaled
by the fraction, section 2, and an index on top would count the same thing twice). A `relative_density` below 1 is not
computed either: no source gives the strength of a porous support material.

**The index.** For a support band, `a_z` is its unit cell's load-bearing horizontal area fraction: over the cell's
voxel layers, the smallest sum of the solid fractions of the voxels that carry load (the pieces the stiffness solve
keeps), over the cell's area. For block walls of thickness t on pitch s it is 1 - (1 - t/s)^2; for an explicit support
it is 1. The wall stress estimate of a support element is sigma_zz / a_z, sigma_zz the mean of its eight Gauss-point
values, tension and compression apart. The index is |sigma_zz| / a_z over the strength S. S is the yield strength of the
material assigned to the body across the layers (Z, `yield_strength_across_layers_pa`, lpbf-build.md section 22) when
the material states it, because a support wall carries its load along the build direction; else the material's
`yield_strength_pa`; else the plasticity's yield strength given with its source; else the index is not computed and
the result says so. Yield, not tensile strength: the index says where the support stops being elastic, and an elastic
support stress above it is not a number to trust beyond that point.

**When.** After every layer, the stress relief and the cut while the supports stand (during the build), and at removal:
over the interface elements (support elements directly below a part element) just before the support removal, the
tear-off index (the forces the supports exert on the part there are the interface elements' internal forces).

**The result**, `supports.failure`: `computed` (or `why` not); the strength with its source and what it is; the
largest index, its tension and compression parts with their wall stresses, the element, its centre, its band and when
(layer, stage); the first state at which the index passed 1, or that it never did; the tear-off index at removal and its
element; per listed band its `a_z` (also as `area_fraction_z` in the band listing) and its largest index; a label from
F3 and F5 below; what is not covered (stress concentrations below the voxel size, at tooth tips and wall crossings;
thermal cracking; fatigue under the recoater; buckling of thin walls in compression; a homogenised support's pitch,
S5b and S10). A `SUPPORT_MAY_FAIL` warning when the largest index is above 1.

**Verification, criteria fixed before the first run** (`mechtest --support-failure`, also part of
`mechtest --printing`; F4 over MCP in `tools/lpbfflow.py --supports`):

| id | case | criterion |
|---|---|---|
| F1 | the unit cells, voxels that resolve the walls | `a_z` of block walls 0.5 mm on a 2 mm pitch at 8 and 16 voxels per pitch equals 1 - (1 - t/s)^2 = 0.4375 to 1e-9; thin walls t / s = 0.25 to 1e-9; the tooth band of those thin walls with contact fraction 0.5 (teeth resolved), 0.5 t / s to 1e-9; an all-solid cell 1 to 1e-12; the homogeneous type 0 (not computed) |
| F2 | each type's cell solved explicitly under a macroscopic uniaxial sigma_zz (the macroscopic strain C^-1 sigma, applied as the homogenisation applies it) | the mean sigma_zz over the load-bearing voxels of the narrowest horizontal section equals sigma_zz / a_z within 2 %, for block, thin_wall, cone (a slab), tree (a slab), lattice and the block's tooth band |
| F3 | independent solution: the slab of S5b (12 x 4 x 2 mm, 4 mm above the plate, 0.25 mm voxels and layers, block walls 0.5 mm on 2 mm), the walls meshed explicitly against the homogenised block, built with the eigenstrain (-1e-3, -2e-3, -1e-2), E 70 GPa, nu 0.33 | at the end of the build, over the unit-cell columns of the support and its voxel layers, the largest tensile and the largest compressive section-mean wall stress: the homogenised (the section's mean sigma_zz over a_z) within 15 % of the explicit (the walls' force over their area). If either fails, the label says that the homogenised index is not a usable number at this pitch, as S5 and S6 rule, and the tolerance is not widened |
| F4 | through the operation: a slab on block supports, 1 mm voxels, two user materials alike except their yield (200 and 400 MPa) | every index of the 400 MPa build is half the 200 MPa build's within 1e-12 relative and every other number of `results` is identical; the largest index equals its recomputation from the element stresses of `results.nvt` at the stored times before the removal, the listed band's `a_z` and the strength, within 1e-12 relative; `SUPPORT_MAY_FAIL` present exactly when the largest index is above 1; not computed, with the reason named, for the homogeneous type, for `relative_density` 0.8 and for a material with no yield and no plasticity |
| F5 | plausibility (the skeptic's correction 3): the slab of F3 homogenised, in the library's IN718 (`in718_lpbf`, its elastic constants at 20 degC and its yield across the layers) with the library's calibrated tensor `in718_ammt_amb2022_bridge` | the largest index during the build is below 1. If it is not, the index is labelled an elastic upper bound in every result and this section says so |

### Results, 2026-11-07

Run on the development Mac (Apple M2, 8 GB, clang -O2 without fast-math, through the improvement wave's limiter at
background priority; the Surface node was offline and nothing here waits for it). The first run of
`./build/mechtest --support-failure` passed 9 and failed 1: F5's check, as first written, tested only its first clause
(the index below 1). It was then made to test the criterion as registered, below 1 or else the label, and the label
was set from the outcome; in `./build/mechtest --printing`, which runs the same ten checks, all 149 pass.
`python3 tools/lpbfflow.py --supports` passed 47, 0 failed.

| ID | Measured | Result |
|---|---|---|
| F1 | block walls 0.5 mm on 2 mm: `a_z` 0.437500000000 at 8 and at 16 voxels per pitch, against 1 - (1 - t/s)^2 = 0.4375; thin walls 0.250000000000; their tooth band (contact 0.5) 0.125000000000; an all-solid cell 1.000000000000; the homogeneous type 0 | pass |
| F2 | the narrowest section's mean wall stress against sigma_zz / a_z: block -9.4e-13, thin wall +2.4e-14, cone slab (a_z 0.205) +6.6e-13, tree slab (0.0989) +2.7e-12, lattice (0.1332) +4.5e-12, the block's tooth band (0.2344) -1.3e-12. These agree to rounding because a periodic cell's force through any horizontal section is its macroscopic sigma_zz times the cell's area: F2 checks the cell's equilibrium and the definition of a_z against the stresses the cell's own solve finds, not how the stress spreads over a wall (F3 does) | pass |
| F3 | the slab of S5b at the end of the build, the largest section-mean wall stress over the unit-cell columns and voxel layers of the support: tension 77.38 MPa homogenised against 74.28 MPa in the explicit walls (+4.2 %), compression 41.86 against 40.53 MPa (+3.3 %). Not a criterion: at the element level the largest \|sigma_zz\| / a_z during the build is 675.09 MPa homogenised and 500.24 MPa in the explicit walls, at the corners where the walls meet the plate. 70 s homogenised, 219 s explicit | pass |
| F4 | `lpbf_build_run` on a 12 x 4 x 2 mm slab 4 mm above the plate on block supports (0.5 mm walls, 2 mm pitch), 1 mm voxels: at 200 MPa the largest index 0.83970044 (167.94 MPa in tension, 90.56 MPa in compression), at 400 MPa 0.41985022, every index (largest, tension, compression, tear-off, the band's) half within 1e-12; every other number of `results` identical apart from `results.checks`, the build's own yield check, which reports each material's yield; the largest index recomputed from `mech_stress_element` of `results.nvt` over the 6 stored times before the removal, `a_z` 0.4375 and the strength: 0.8397004438733385 against 0.8397004438733385; no `SUPPORT_MAY_FAIL` in either build, both indices being below 1; tear-off index 0.3686 over the 48 interface elements. Not computed, with the reason named: the homogeneous type ("has no geometry"), `relative_density` 0.8 ("no source gives the strength of a porous support material"), a material with no yield and no plasticity ("no strength is known"). Every build labels the index `elastic_upper_bound` (F5) | pass |
| F5 | the slab of F3 homogenised in `in718_lpbf` (E 185.5 GPa, nu 0.294, yield across the layers 632 MPa) with `in718_ammt_amb2022_bridge` (-0.005327 in each direction): the largest wall stress during the build 7031.5 MPa, index 11.13; 262 s | **first clause not met**: the index is above 1 on a plausible case, so by F5's own clause every result labels it an elastic upper bound |

**Added after F4's first run (2026-11-07), not a criterion changed.** Both F4 builds came out below 1, so the first run
never raised `SUPPORT_MAY_FAIL`. A third build of the same slab at 100 MPa was added to `tools/lpbfflow.py --supports`:
its largest index 1.6794008877 is twice the 200 MPa build's within 1e-12, it raises `SUPPORT_MAY_FAIL` once ("reaches
167.9 MPa in tension ... 1.68 times the strength 100 MPa"), and `first_exceeded` names layer 4 of 6 at an index of
1.153. It passed on its first run.

**What the label means.** F3 was met: on the S5b slab, the homogenised section-mean wall stress agrees with explicit
walls within 4.2 %, so at this pitch the index is a usable estimate of the mean stress in a wall section. F5 was not:
with a calibrated IN718 strain the elastic supports carry 7 GPa, eleven times the Z yield, because nothing caps their
stress. `results.supports.failure.label` is therefore `elastic_upper_bound`, with the reason in `label_reason`, and
`SUPPORT_MAY_FAIL` says so too. Below 1 the supports stay elastic by this estimate. Above 1 they would yield or crack
there, and the number does not say by how much: a real support yields and sheds load, which this model does not do.
Stress concentrations below the voxel size, thermal cracking, fatigue under the recoater and buckling of thin walls
are not covered (`not_covered`).

A picture can be drawn from `MECHTEST_SUPPORT_FAILURE_OUT=FILE ./build/mechtest --support-failure` (or
`--printing`), which appends every section-mean wall stress of F3 and F5 as CSV (case, unit-cell column, voxel layer,
height, MPa); it is not a check.

### After the review (2026-11-07), written before the code it changes

A review of this section found that the index was not what its label said, and five smaller gaps. What changes and
the checks it adds are fixed here before any of it is built or run. Nothing above is rewritten; each change says why.

**1. The label, amended.** F5's else-branch labelled the index an elastic upper bound. It is not a bound on the wall
stress: the index takes sigma_zz alone, and a support wall also carries the transverse shear (tau_yz, tau_zx) that the
part's in-plane shrinkage puts into the supports. The review rebuilt F4's 200 MPa slab and read `mech_stress_element`
of its `results.nvt`: in the element of the largest index (macroscopic sigma_zz 73.47 MPa, 167.94 MPa over a_z),
tau_yz is 15.2 MPa and tau_zx -16.3 MPa. Carried by the walls parallel to each shear (t / s = 0.25 of the cell, the
reviewer's estimate), that is about 65 MPa of wall shear, and a wall von Mises near sqrt(167.9^2 + 3 x 65^2) = 202 MPa
against the 200 MPa strength, where the index says 0.84. Leaving out a stress component can only lower the estimate,
so an index below 1 does not show that the walls stay elastic. Amended 2026-11-07: the label is
`elastic_sigma_zz_estimate` (it was `elastic_upper_bound`). `label_reason` says that the supports are elastic (no
yield caps their stress), that the index takes sigma_zz alone and leaves out the transverse shear and the multiaxial
state of a wall, so it is not a bound and below 1 does not show the walls stay elastic, and that above 1 the normal
stress alone exceeds the strength there. `not_covered` lists the transverse shear and the multiaxial state, and
`SUPPORT_MAY_FAIL` no longer calls the index an upper bound. F5's first clause and its outcome (11.13, not met) are
unchanged; only the name its else-branch gives the index changes. A wall estimate that includes the shears (von Mises
of sigma_zz / a_z and of each shear over the area of the walls that carry it, from the unit cell) would need its own
verification against the explicit walls of F3, and is open work.

**2. An element maximum, not a section mean.** The reported index (largest, tension, compression, the first state past
1, tear-off, per band) is a maximum over single support elements. F3's criterion compares section means over unit-cell
columns (+4.2 %); at the element level the same run found 675.09 MPa homogenised against 500.24 MPa in the explicit
walls (+35 %), at the corners where the walls meet the plate. `label_reason` and `definition` say so, and no longer
cite the 4.2 % for the reported number. Those corners are a stress singularity, so the element maximum may grow as the
voxels shrink: `tools/lpbfflow.py --supports-voxels` builds F4's 200 MPa slab at 1, 0.5 and 0.25 mm voxels and
layers and prints the largest index, the tension part and the tear-off index of each. It is an observation, with no
criterion, and is not part of `--supports` or of the full flow.

**3. Each element's band, and the shear left out.** The result description above registered, for the tension and
compression parts, "the element, its centre, its band and when"; the band was not written. From this review the
tension and compression parts, `first_exceeded` and `at_removal` carry their element's band: `band` (its place in
`bands`, or a text saying it is not among the listed bands), its depth below the part (`band_depth_below_part_mm`, or
`band_depth` for the bulk column) and `area_fraction_z` (the a_z its wall stress was divided by). The tension and
compression parts also carry `transverse_shear_mpa`: sqrt(tau_yz^2 + tau_zx^2) of the element's macroscopic stress
(the mean of its eight Gauss points) at the same state, the part the index leaves out (item 1). It is a readout of the
macroscopic stress, not a wall stress.

**4. Checks added or tightened** (`tools/lpbfflow.py --supports`, except F5):

| id | case | criterion |
|---|---|---|
| F4, tightened | as F4 | "every other number of `results` identical" is compared with only `results.checks.yield.yield_strength_mpa` (each material's own yield, an input) left out, and in `results.supports.failure` only the indices (compared as halves) and `strength.value_mpa`: every other number of `results.checks` and of `results.supports.failure` (wall stresses, elements, centres, bands, a_z, transverse shears, interface elements, states) is identical. The first run left out the whole of `results.checks` and every key of `failure` beyond the indices; the result row says so, and this is its dated amendment (2026-11-07) |
| F4, the label as amended | every computed build of F4 | `label` is `elastic_sigma_zz_estimate`; `label_reason` names F5 and the transverse shear and says the index is not a bound; `not_covered` names the transverse shear |
| F4f | the 200 MPa build of F4 | for the side (tension or compression) with the larger index: at its `element`, the stored time of `results.nvt` before the removal at which \|sigma_zz\| / a_z over the strength, from `mech_stress_element`, equals its index within 1e-12 relative exists, and there sqrt(tau_yz^2 + tau_zx^2) equals its `transverse_shear_mpa` within 1e-12 relative (plus 1e-9 MPa); its `area_fraction_z` equals `bands[0].area_fraction_z` (0.4375), its `band` is 0 and its `band_depth` names the bulk column; the other side and `at_removal` carry `band` and `area_fraction_z` too |
| F4g | explicit supports through the operation: the slab of F4 on three posts 1 mm wide across its 4 mm depth (x 0 to 1, 5 to 6 and 11 to 12 mm, z 0 to 4 mm), one body standing on the plate, the posts an `explicit` support region (centroids below z 4 mm), the 200 MPa material, removed | `failure.computed` true; every listed band's `area_fraction_z` exactly 1; the largest index equals its recomputation from `mech_stress_element` of `results.nvt` at the stored times before the removal, a_z 1 and 200 MPa, within 1e-12 relative; `at_removal` over 12 interface elements (the posts' top elements) |
| F5, a guard | `mechtest --support-failure` | F5's line checked "below 1, or else the label", and the label is a constant, so it passed whatever the index was, NaN included. From this review it reports F5's first clause as an observation and checks a regression guard, not a criterion: the index finite and within 1e-3 relative of the recorded 11.126 (7031.5 MPa over 632 MPa). The label in every result is checked through the operation (F4). F5's criterion and its outcome are unchanged |

**5. Where it runs.** `mechtest` without a flag runs `--support-failure` too, so `make test-fast`, and the nightly
Linux run of it, carry F1 to F3 and F5 (about nine minutes on this Mac); docs/release/GATES.md records it.

### Results of the review, 2026-11-07

Run on the development Mac through the improvement wave's limiter at background priority, with the code of the commit
that follows the criteria above (the criteria were committed first). `python3 tools/lpbfflow.py --supports` passed
57, 0 failed; `./build/mechtest --support-failure` passed 10, 0 failed (331 s).

| ID | Measured | Result |
|---|---|---|
| F4, tightened | the 200 and 400 MPa builds: every number of `results`, `results.checks` and `results.supports.failure` included, identical but `checks.yield.yield_strength_mpa` and the indices, which are half within 1e-12 as before (largest 0.8397004438733385 and 0.41985022193666927) | pass |
| F4, the label as amended | the 100, 200 and 400 MPa builds label the index `elastic_sigma_zz_estimate`; `label_reason` names F5 and the transverse shear and says the index is not a bound; `not_covered` names the transverse shear | pass |
| F4f | the 200 MPa build: the tension part (index 0.8397, above compression's 0.4528) names element 107; at stored time 5 of `results.nvt` its \|sigma_zz\| / a_z over 200 MPa equals the index, and there sqrt(tau_yz^2 + tau_zx^2) is 22.23414876896145 MPa, equal to `transverse_shear_mpa`; its `band` 0, `band_depth` "the whole column below the tooth band", `area_fraction_z` 0.4375 equal to the band's; the compression part and `at_removal` carry `band` and `area_fraction_z`. The 100 MPa build's `first_exceeded` names them too | pass |
| F4g | the slab of F4 on three explicit posts: computed, one listed band with `area_fraction_z` 1, the largest index 0.4317813709192011 against 0.4317813709192011 recomputed from `results.nvt` over its 6 stored times before the removal, a tear-off index 0.3003 over 12 interface elements, strength 200 MPa | pass |
| F5, a guard | the index 11.1257355 (7031.5 MPa over 632 MPa), within 2.4e-5 of the recorded 11.126; F5's first clause, reported as an observation, not met, as before | pass |

**The voxel size (an observation, no criterion).** `python3 tools/lpbfflow.py --supports-voxels`, F4's 200 MPa slab:

| voxels and layers | largest index | tension wall stress, element centre | transverse shear there | compression | tear-off index, interface elements | time |
|---|---|---|---|---|---|---|
| 1 mm | 0.8397 | 167.94 MPa at (5.5, -1.5, 0.5) mm | 22.23 MPa | 90.56 MPa | 0.3686, 48 | 8 s |
| 0.5 mm | 1.8936 | 378.72 MPa at (-5.75, 1.75, 0.25) mm | 37.37 MPa | 123.54 MPa | 1.1027, 192 | 9 s |
| 0.25 mm | 3.3755 | 675.09 MPa at (-5.875, -1.875, 0.125) mm | 59.39 MPa | 144.63 MPa | 2.2742, 768 | 152 s |

The element maximum sits in the lowest voxel layer at the slab's outer edge, where the walls meet the plate, and grows
about as 1 / h (2.3 and 1.8 times per halving); the tear-off index grows likewise at the part's edge. At 0.25 mm it is
675.09 MPa, the element-level number F3 printed for the same slab. So the reported index is not a converged number:
it says where the normal wall stress concentrates and how it compares with the strength at that voxel size, not a
value a finer mesh would keep. `label_reason`, `definition`, `not_covered` and `SUPPORT_MAY_FAIL` say so since this
review. An index from section means over unit-cell columns, the quantity F3 verified, is open work, as is a wall
estimate with the shears (item 1).

**Rerun of 2026-11-08 on the committed code** (the run above was cut off before its record was committed; the
lpbf-build.md section 22.5 record lists every command). `python3 tools/lpbfflow.py --supports` passed 57, 0 failed,
every number of the table above reproduced, F4g's included. `./build/mechtest --printing`, which runs the ten checks of
`--support-failure`, passed 149, 0 failed: F1 and F2 as recorded, F3 77.38 against 74.28 MPa in tension (+4.2 %) and
41.86 against 40.53 MPa in compression (+3.3 %) with the element maxima 675.09 and 500.24 MPa, F5's index 11.1257355
(the guard, within 2.4e-5 of 11.126) with its first clause not met as before. F3's explicit walls took 212 s and F5
177 s. The full flow's F4 builds are identical to the review's run of 2026-11-07 apart from timings.
