# Films page: the candidates

Up: [site/README.md](../README.md#the-films-page-films). Not published: this file is not copied into the site.

Every film here is real: a frame sequence a solver of the lab computed, rendered by the lab's own tools, nothing
generated or retouched. A film may go on the public site only when its claim already stands on public `main` (the
README, [docs/LAB.md](../../docs/LAB.md) or [docs/map/PHYSICS.md](../../docs/map/PHYSICS.md)), so the captions below are
taken from those pages. The page publishes exactly the entries of [films.json](films.json) with `"show": true`; the owner
chooses, item by item, what goes live. Inventory of 2026-10-09.

## On the page now (37 shown, 1 held back), and the reel

The reel at the top is 23.2 s at 1280x720, 4.26 MB with its poster: a glass bottle shatters, a hypersonic capsule, a
wave breaks, a heart valve, a fire in a room, a flag in the wind, radar on an aircraft, a black hole. Each card film is
the public GIF re-encoded whole (never cropped) on a 4:3 canvas whose margins continue the film's own background.

| Film | Domain | Source on public main | Solver | Checked, as the repository states it | Web film and poster | Show? |
|---|---|---|---|---|---|---|
| A cylinder standing in a stream | Flows around bodies | `docs/media/lab/cylinder-mounted-3d-view.gif` (5.1 MB) | Lattice Boltzmann, 3D | tools/lbm3dtest.c | 0.41 MB, 902x676, 4.9 s | yes |
| A flag in the wind | Flows around bodies | `docs/media/lab/flag-3d.gif` (6.1 MB) | Immersed boundary with the sheet solver | tools/fsitest.c | 0.47 MB, 934x700, 4.9 s | yes |
| A heart valve | Flows around bodies | `docs/media/lab/heart-valve.gif` (1.0 MB) | Immersed boundary with the sheet solver | tools/fsitest.c | 0.33 MB, 800x600, 6.0 s | yes |
| A cylinder sheds a Karman street | Flows around bodies | `docs/media/lab/cylinder-re105.gif` (0.6 MB) | Lattice Boltzmann, a section | tools/flowtest.c (Schaefer-Turek) | 0.35 MB, 800x600, 6.1 s | yes |
| A wing stalls | Flows around bodies | `docs/media/lab/wing-20.gif` (1.3 MB) | Lattice Boltzmann, a section | tools/flowtest.c (Schaefer-Turek) | 0.30 MB, 640x480, 6.1 s | yes |
| The wake of a sailplane | Flows around bodies | `docs/media/showcase-flow.gif` (2.3 MB) | Lattice Boltzmann, the tunnel | tools/flowtest.c (Schaefer-Turek) | 0.38 MB, 960x720, 3.5 s | yes |
| A capsule at hypersonic speed | Shocks and speed | `docs/media/lab/capsule-3d-view.gif` (4.5 MB) | Finite-volume Euler, 3D | tools/euler3dtest.c, tools/gas3dtest.c | 0.37 MB, 902x676, 5.4 s | yes |
| A capsule at Mach 6 | Shocks and speed | `docs/media/lab/capsule-mach6.gif` (0.4 MB) | Adaptive-mesh Euler with cut cells | tools/gastest.c | 0.33 MB, 960x720, 5.2 s | yes |
| Double Mach reflection | Shocks and speed | `docs/media/lab/double-mach.gif` (0.3 MB) | Adaptive-mesh Euler with cut cells | tools/gastest.c | 0.21 MB, 960x720, 3.8 s | yes |
| A shock through helium | Shocks and speed | `docs/media/lab/helium-bubble.gif` (0.3 MB) | Adaptive-mesh Euler, two gases | tools/gastest.c | 0.17 MB, 720x540, 3.7 s | yes |
| The bow shock ahead of a sphere | Shocks and speed | `docs/media/lab/sphere-bowshock.gif` (0.6 MB) | Adaptive-mesh Euler with cut cells | tools/gastest.c | 0.15 MB, 902x676, 4.9 s | yes |
| A nozzle at 10 bar | Shocks and speed | `docs/media/lab/thruster-nozzle.gif` (0.6 MB) | Adaptive-mesh Euler with cut cells | tools/gastest.c | 0.28 MB, 960x720, 4.9 s | yes |
| A fire in a room | Fire and air | `docs/media/lab/room-fire.gif` (4.4 MB) | Low-Mach LES after NIST's FDS | tools/roomtest.c, tools/firetest.c (one plume check open) | 0.45 MB, 746x560, 9.7 s | yes |
| A methane fire and its plume | Fire and air | `docs/media/lab/fire.gif` (3.7 MB) | Low-Mach LES after NIST's FDS | tools/roomtest.c, tools/firetest.c (one plume check open) | 0.46 MB, 934x700, 7.7 s | yes |
| A data hall | Fire and air | `docs/media/lab/data-centre.gif` (9.2 MB) | Low-Mach LES after NIST's FDS | tools/roomtest.c, tools/firetest.c (one plume check open) (demonstration loads) | 0.51 MB, 746x560, 9.7 s | yes |
| An office cooled from the ceiling | Fire and air | `docs/media/lab/office-hvac.gif` (8.9 MB) | Low-Mach LES after NIST's FDS | tools/roomtest.c, tools/firetest.c (one plume check open) (demonstration loads) | 0.45 MB, 746x560, 9.7 s | yes |
| A wave breaks around a pier | Water | `docs/media/lab/breaking-wave.gif` (9.5 MB) | Weakly compressible SPH | tools/wtest.c (GPU stillness case W1 a recorded failure) | 0.58 MB, 934x700, 5.6 s | yes |
| A dam breaks | Water | `docs/media/lab/dam-break.gif` (1.9 MB) | Weakly compressible SPH | tools/wtest.c (GPU stillness case W1 a recorded failure) (demonstration geometry) | 0.23 MB, 640x480, 4.1 s | yes |
| A glass bottle shatters | Solids that stretch and shatter | `docs/media/lab/glass-bottle-view.gif` (7.0 MB) | Peridynamics | tools/peritest.c | 0.49 MB, 902x676, 5.0 s | yes |
| Rubber drapes over a ball | Solids that stretch and shatter | `docs/media/lab/rubber-sheet.gif` (5.6 MB) | Neo-Hookean membranes with bending and contact | tools/sheettest.c | 0.50 MB, 934x700, 5.9 s | yes |
| The Taylor anvil test | Solids that stretch and shatter | `docs/media/lab/taylor-copper.gif` (2.8 MB) | Explicit hexahedra, Johnson-Cook plasticity | tools/imptest.c | 0.23 MB, 800x600, 3.3 s | yes |
| A spacecraft shield | Solids that stretch and shatter | `docs/media/lab/whipple-shield.gif` (2.1 MB) | SPH for solids | tools/sphtest.c (demonstration geometry) | 0.22 MB, 720x540, 3.7 s | yes |
| A laboratory crater | Solids that stretch and shatter | `docs/media/lab/crater.gif` (3.1 MB) | SPH for solids | tools/sphtest.c (demonstration geometry) | 0.23 MB, 640x480, 3.7 s | yes |
| A sphere through a plate | Solids that stretch and shatter | `docs/media/lab/sphere-plate.gif` (0.2 MB) | Explicit hexahedra, Johnson-Cook plasticity | tools/imptest.c (the erosion limit is assumed) | 0.08 MB, 800x600, 3.3 s | no: weak at card size: a small dot seen from below |
| A battery module under load | Heat and energy | `docs/media/lab/battery-module.gif` (4.3 MB) | Doyle-Fuller-Newman cells, 3D conduction | tools/battest.c | 0.37 MB, 746x560, 6.4 s | yes |
| Induction hardening | Heat and energy | `docs/media/lab/induction-gear-view.gif` (7.2 MB) | Edge finite elements on MFEM | tools/mag3dtest.cpp, tools/eddy3dtest.cpp, tools/motor3dtest.c | 0.44 MB, 902x676, 4.9 s | yes |
| A heat sink warms up | Heat and energy | `docs/media/showcase-heat.gif` (0.4 MB) | Thermal finite elements | tools/thermtest.c and three more | 0.15 MB, 960x720, 7.6 s | yes |
| A motor spins up and heats | Heat and energy | `docs/media/lab/motor-heats.gif` (2.3 MB) | Magnetostatics with the rotor's motion, a section | tools/mgtest.c | 0.49 MB, 640x480, 10.0 s | yes |
| A drone frame, 3D printed | Printing | `docs/media/showcase-polymer-print.gif` (0.3 MB) | The FFF print process | tools/mechtest.c | 0.26 MB, 960x720, 6.2 s | yes |
| Three laser tracks | Printing | `docs/media/lab/laser-tracks.gif` (4.2 MB) | Enthalpy method with melt-pool flow | tools/melttest.c | 0.40 MB, 934x700, 5.6 s | yes |
| Marangoni flow in a melt pool | Printing | `docs/media/lab/melt-pool-flow.gif` (2.1 MB) | Enthalpy method with melt-pool flow | tools/melttest.c | 0.16 MB, 746x560, 4.6 s | yes |
| Sound in a concert hall | Sound, radar and fields | `docs/media/lab/shoebox-hall.gif` (1.6 MB) | Wave equation, finite differences in time | tools/actest.c | 0.31 MB, 800x600, 3.7 s | yes |
| Radar meets an aircraft | Sound, radar and fields | `docs/media/lab/radar-aircraft-view.gif` (5.0 MB) | Maxwell's equations on Yee's grid | tools/emtest.c | 0.42 MB, 902x676, 5.4 s | yes |
| A radar pulse, a sphere and a lens | Sound, radar and fields | `docs/media/lab/radar-pulse.gif` (0.9 MB) | Maxwell's equations on Yee's grid | tools/emtest.c | 0.31 MB, 800x600, 5.3 s | yes |
| An electric motor in 3D | Sound, radar and fields | `docs/media/lab/motor-3d-view.gif` (5.3 MB) | Edge finite elements on MFEM | tools/mag3dtest.cpp, tools/eddy3dtest.cpp, tools/motor3dtest.c | 0.41 MB, 902x676, 4.9 s | yes |
| Light near a black hole | Space and spacetime | `docs/media/lab/black-hole.gif` (2.4 MB) | Null geodesics of the Schwarzschild metric | tools/rttest.c | 0.25 MB, 720x540, 4.8 s | yes |
| Apophis passes the Earth | Space and spacetime | `docs/media/lab/apophis-flyby.gif` (0.1 MB) | N-body, implicit Runge-Kutta | tools/orbtest.c (Apophis: a comparison with JPL, not a measurement) (a comparison with another model, not a measurement) | 0.14 MB, 960x720, 6.4 s | yes |
| Where the planets will be | Space and spacetime | `docs/media/lab/planets.gif` (0.5 MB) | N-body, implicit Runge-Kutta | tools/orbtest.c (Apophis: a comparison with JPL, not a measurement) | 0.32 MB, 902x676, 4.9 s | yes |

Every row passes the exclusions: public on `main`, no private measurement data, no sealed answer, no unpublished
work. The nozzle is the lab's public cold-gas thruster (`examples/lab/thruster_nozzle.json`), as LAB.md shows it.

## Real, but not on the page

| Film | What it is | Why not now |
|---|---|---|
| `docs/media/lab/gear-*.gif`, `helical-gearbox-three-shaft.gif`, `planet*.gif`, `robot-*.gif` (10 films, 0.7 to 2.0 MB) | gears in mesh, gear trains and planetary stages, in the light studio look | not on public `main` yet: they can be shown once the mechanism work is published there |
| `docs/media/art-gallery/thermal.mp4`, `fdm.mp4` | computed sculptures: twelve curved fins heated and cooled; a printed helical shell | not on public `main`; demonstration inputs, and the films carry a presentation bloom |
| `docs/media/art-gallery/lpbf.mp4` | stress in a metal column from an assumed inherent-strain build | not on public `main`; metal-printing distortion is a topic the site keeps to public claims, so it waits for the owner |
| `docs/media/research/*/busbar-heating.gif`, `fuel-rod-heating.gif` | the physics kernel's first films | not on public `main`; small research figures |
| `docs/media/lab/loudspeaker.gif` (4.3 MB) | a loudspeaker driving a room | public, but described only in `docs/lab/acoustic.md`; can be added with a line from there |
| `docs/media/lab/sloshing-tank.gif`, `wing-10.gif`, `cylinder-re26.png` | water sloshing; the wing before it stalls; two standing eddies | small (560x315), the same wing as the stall film, or a still |
| `docs/media/lab/*-3d.gif`, `glass-bottle.gif`, `induction-gear.gif`, `motor-3d.gif`, `radar-aircraft.gif`, `radar-volume.gif`, `water-surface.gif`, `retained-3d.gif` | the same simulations as app screenshots, with the app's side panel | the page uses the clean `-view` films; the others have no clean version |
| `docs/media/tile-*.gif`, `lab-hero.webp`, `lab-all.webp`, `hero.png` | the front page's small tiles and mosaics | lower-resolution copies or mosaics of films listed above |
| `docs/media/foundation/*` | process and interface captures of the printing work | metal-printing cuts and interface screenshots, not films of a simulation for this page |
| the showcase gallery (G25) | large runs on the compute nodes | none finished yet at 00:48 on 2026-10-09 (its manifest lists no film); add each with `python3 tools/site_films.py add RUN_ID --domain D` |

## Length

The public films are 3 to 10 s loops, as the solvers stored them (10 to 12 frames a second); no frame is invented to
stretch them. The reel is 23.2 s. Films of 10 to 30 s need longer runs, which belong to the showcase queue:

| Proposal for the G25 queue | Scenario | Why |
|---|---|---|
| a heart valve through three beats, 1280x720 | `examples/lab/heart_valve.json` | the strongest film for a general audience; only one beat now, 6 s |
| a flag in the wind, 20 s | `examples/lab/flag_3d.json` | 4.9 s now; a long flutter loops without a jump |
| a capsule at hypersonic speed, the camera turning round it | `examples/lab/capsule_3d.json` | the 3D shock layer reads best in motion |
| a fire in a room from ignition to a steady layer | `examples/lab/room_fire_3d.json` | 9.7 s now; the smoke layer is the story |
| three laser tracks and the melt pool, closer | `examples/lab/laser_tracks.json`, `melt_pool_flow.json` | the printing domain has only short films |
| an induction-hardened gear and the 3D motor, 15 s each | `examples/lab/induction_gear.json`, `pm_motor_3d_drive.json` | 4.9 s now |

Already in the queue (`showcase/queue.json` on `goal/showcase`): double Mach reflection, the helium shock, the capsule at
Mach 6, the breaking wave, the dam break, the Whipple shield, the crater, the Taylor test, the sphere through a plate,
the glass bottle, the rubber sheet, both radar films, the concert hall, the black hole, Apophis, the 2D motor, the
Karman street, the wing, and more; when they finish they replace the short films above, entry by entry.
