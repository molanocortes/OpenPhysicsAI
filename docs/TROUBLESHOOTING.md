# Troubleshooting

Up: [README.md](../README.md) · install: [docs/release/INSTALL.md](release/INSTALL.md) · MCP clients:
[mcp-clients.md](mcp-clients.md)

Start with `make smoke` and `./openphysics-ctl doctor`: between them they say which part is wrong. Each entry below
gives the message you see, why, and what to do.

## `make` fails on Linux at `OpenGL/gl3.h`

You are on a version from before 2026-10-22, when `make` still meant the macOS app everywhere. Pull, or run
`make headless`, which builds everything that does not need the app.

## "the GPU engine needs Metal, which only macOS has"

The scenario chooses the GPU flow engine, which is written in Metal. Five examples do so by default. For
`cylinder_mounted_3d`, `sphere_wake_3d` and `wing_3d_10`, copy the scenario and add one line at its top level:

```json
"engine": "cpu",
```

The CPU engine is the one the GPU engine was verified against (`tools/lbm3dtest.c`, cases L1 and L4); it is slower,
so a 3D case can take many minutes on a laptop. `flag_3d` and `heart_valve` cannot: a sheet in the flow (the flag, the
valve's leaflets) is an immersed boundary that only the GPU engine has, and `labrun` says so. The water scenarios need nothing: without Metal they run on the CPU by
themselves. In the test suites the GPU cases are reported as not run on such a machine, not as failures.

## "3D magnetics needs macOS for now", or a kernel field "is not symmetric ... needs macOS for now"

3D magnetics and the kernel's fields that convect (or carry a full diffusion tensor) need the pivoted sparse solvers of
Apple's Accelerate framework: a nearly semidefinite or indefinite system (3D magnetics) and a non-symmetric one (the
LU). On Linux `pm_motor_3d`, `pm_motor_3d_drive` and `induction_gear` stop with the first message, and a kernel scenario
whose field convects with the second, before its mesh is built (none of the nine `kernel_*` examples does: the heated
ring's convection is a boundary's heat transfer coefficient). The rest of the kernel is set up to build on Linux since 2026-11-07: its symmetric
systems go to the engine's own supernodal Cholesky
([kernel.md](lab/kernel.md#without-accelerate-the-built-in-sparse-solver-2026-11-07)), verified on macOS against
Accelerate. It has not yet been built or run on Linux, so there it links only when asked: `make mfem`, then `make
PHYSICS_KERNEL=1` (since 2026-11-08; plain `make` on a clone with MFEM builds as before, without the kernel). A build
without the kernel says "this build has no physics kernel: build MFEM first (make mfem), then rebuild" on macOS, and on
Linux "... then make PHYSICS_KERNEL=1, which links it on this system until its run here has passed". Builds before
2026-11-07 said "the physics kernel needs macOS for now" on Linux. On macOS, `OPENPHYSICS_SPARSE=builtin` sends every sparse solve to the built-in solver, as on Linux: `labrun` then
refuses a convecting kernel field and 3D magnetics before their mesh, with the reasons Linux gives. It is meant for the
kernel and `labrun`: `mag3dtest` and `eddy3dtest`, macOS programs that call 3D magnetics directly, are not run with it
(`eddy3dtest` stops at I1 on the refused indefinite factorisation).

## "the fluid's viscosity, diffusivity and heat capacity, and largest_speed_m_s, must be positive"

`examples/lab/crossflow_fan.json` and `examples/lab/seat_climate.json` stopped with this on every system from
2026-09-27 to 2026-10-29: their fluid had no `thermal_diffusivity_m2_s` and no `volumetric_heat_capacity_j_m3k`, which
the heat solver asks for (the generator `tools/lab_scenarios.py` had a second table of air, for the 3D flow examples,
that replaced the first). Both are fixed, with the air's values from the same table A.4 as its viscosity and density,
and `make test-examples` now starts every example so that this cannot go unseen again. If you meet the message with
another heat scenario, add the two properties of your fluid, each with its source.

## `labfilm` shows only the outside of a 3D result

`labfilm` draws what a result holds as surfaces: 2D fields, slices, the surfaces of bodies, and of a 3D block of cells
its six outer faces, lit, each corner the mean of the cells around it. What happens inside a 3D block (the `*_volume`
examples, `shoebox_hall`) is therefore not in the picture. Open such a result in the app on macOS (`lab open FILE.lab`),
which draws volumes and cuts, or read numbers from it with `./build/labprobe` (for example `--line`, see
[docs/lab/README.md](lab/README.md)). `labfilm FILE.lab --info` lists what a result holds.

## The disk fills up

- A clone takes about 310 MB on disk and its build about 200 MB more. The CAD libraries, built only on request
  (`make cad`), take about 1.7 GB in `~/.openphysicsai/third_party`, once per machine.
- A lab result (`.lab`) holds every frame of every field: a few MB for a small 2D case, gigabytes for a large 3D one
  (`shoebox_hall` writes 2.2 GB); a film of it writes one PNG per frame. Check the size of a scenario's grid
  (`dx_m`, `cells`) and its number of frames before you run it on a small disk. Write results where you have room, and delete the ones you no longer need.
- Projects and lab results that the app or an agent runs go to `~/OpenPhysicsAI-Projects`. Delete old ones there.
- The test suites write into `$TMPDIR` and remove what they wrote when they pass; a suite that fails leaves its folder
  for inspection (`/tmp/navier-*` or `/tmp/openphysics-*`). Delete those when you are done.
- On Linux in WSL2, Linux's `df` reports the free space of its virtual disk, not of the Windows drive that holds it.
  When that drive fills, Linux turns its disk read-only. Check the Windows drive itself before long runs.

## An MCP client does not see the server, or sees no tools

- The command must be the absolute path of `openphysics-mcp` in your clone (or `navier-mcp`, its old name). Relative
  paths and `~` are not expanded by every client.
- Run `./openphysics-ctl doctor`: its `mcp_stdio_transport` line says whether the server answers `initialize` and how
  many tools it lists (79 by default; 100 with `--lab`; counted 2026-10-29).
- Nothing may be written to the server's standard output except protocol messages. Wrappers that print a banner break
  the connection; the server's own log goes to standard error.
- If the client's context is small, the 79 tool definitions are large (about 380 KB). `--lab REPO --lean` serves 27
  tools instead and reaches the engine's operations through three of them. Since 2026-11-07 the 79 take about 300 KB:
  a key an operation shares with a sibling is served as "as in SIBLING" (`setup_validate` as `analysis_run`, the LPBF
  operations as `lpbf_build_run`). If a client needs every detail inside each tool, `--full-schemas` serves them in
  full ([compact schemas](mcp-clients.md#compact-schemas-2026-11-07)); calls are validated against the full schema
  either way.
- Since 2026-11-08 an answer that names a PNG by path (`cad_part`'s preview, a compensation job's builds) carries up to
  two of them as pictures, 1 to 2 thousand tokens each. If a client's context fills too fast, or a client cannot show
  images, `--no-inline-pictures` leaves them out; the paths stay in the answer
  ([mcp-clients.md](mcp-clients.md#pictures-a-result-names-by-path-2026-11-07)).
- The server reads files only below its read roots (`$HOME`, `/tmp`, `/Volumes`, the working directory). For STL files
  elsewhere add `--allow-read DIR`.
- Without `--embedded`, the server connects to a running `openphysics-server` (or one from before the rename) if one
  answers, and otherwise runs its engine in-process. Pass `--embedded` to be sure it does not.

[mcp-clients.md](mcp-clients.md) has the configuration for each client.

## The doctor's warnings

| Line | Meaning | What to do |
|---|---|---|
| `warn projects_folder ... ~/NAVIER-Projects is the projects folder from before the rename` | the project was called NAVIER until 2026-10-21; while only the old folder exists, it is used | rename `~/NAVIER-Projects` to `~/OpenPhysicsAI-Projects` when no older program needs it |
| `warn executables cannot determine the location of this executable` | the doctor could not find its own folder, so it could not look for `openphysics-mcp` beside it | run it by its path in the clone: `./openphysics-ctl doctor` |
| `info control_socket a server started before the rename answers at ...` | an old `navier-server` still runs; `openphysics-mcp` would connect to it | stop it and start `openphysics-server`, or pass `--embedded` |
| `fail executables ... MISSING` | the programs were not all built | `make am` (or `make`) |
| `fail workspace_writable` or `temp_writable` | the projects folder or `$TMPDIR` cannot be written | free space, fix the permissions, or `--workspace DIR` |

## The CAD tool: "CMake 3.18 or newer is needed"

`build/openphysics-cad` builds Open CASCADE and Manifold once per machine. On Linux it uses the distribution's CMake:
`sudo apt install cmake curl`, then `make cad`. Nothing was downloaded before the refusal. On macOS the build fetches
its own pinned CMake and needs nothing more. Everything else in the repository builds and runs without the CAD tool.

## Still stuck

Open an issue with the output of `make smoke` and `./openphysics-ctl doctor --json`, your system (`uname -a`, `clang
--version`) and the command that failed. [docs/release/REPORTING_FAILURES.md](release/REPORTING_FAILURES.md) says what
else helps.
