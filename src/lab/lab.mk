# src/lab/lab.mk - build fragment of the physics lab (src/lab/*), included by the top-level Makefile after mech.mk.
# The lab solvers join the headless core, so the servers, the tests and the app all link them; each domain adds its
# verification binary to LAB_TESTS. Numerical code: IEEE, no fast-math (CORE_CFLAGS).
# MFEM (BSD-3-Clause, docs/THIRD_PARTY.md): fetched, checked and built by tools/build_mfem.py on first use (make mfem),
# serial, double precision, no fast-math. With it built, every lab binary and the app carry the 3D finite-element
# backends on macOS (the physics kernel and 3D magnetics); without it the lab builds and runs as before and a kernel or
# 3D magnetic scenario says what to build. The kernel's symmetric systems go through spdirect.c, part of the core on
# every system: Accelerate on macOS, the engine's supernodal Cholesky elsewhere (docs/lab/kernel.md, "Without
# Accelerate"); 3D magnetics needs Accelerate's pivoted LDL^T and stays macOS only. Off macOS the kernel links only when
# asked, `make PHYSICS_KERNEL=1` after `make mfem`, until its Linux run (kernel.md S7) has passed: its compile and link
# there are untested, and a clone that has MFEM keeps building its headless programs as before if they fail (2026-11-08).
MFEM_DIR := build/third_party/mfem-4.8
MFEM_LIB := $(MFEM_DIR)/libmfem.a
SDK_CXX := $(shell d=$$(xcrun --show-sdk-path 2>/dev/null)/usr/include/c++/v1; [ -d $$d ] && echo -isystem $$d)
MFEM_CXXFLAGS := -std=c++17 -O2 -ffp-contract=off -Wall -Wno-unused-parameter $(SDK_CXX) -I$(MFEM_DIR)
MFEM_ONLY_C := src/lab/magnet/motor3d.c src/lab/magnet/induct3d.c src/lab/kernel/kn_lu.c
MAG3D_OBJ := build/obj/lab/magnet/mag3d.o build/obj/lab/magnet/eddy3d.o
# what the C++ magnetics tests link besides MFEM: the sparse solve and the core objects it calls
SPD_OBJ := build/obj/lab/magnet/spdirect.o build/obj/fem/snchol.o build/obj/threads.o build/obj/common.o
# the physics kernel (G24, src/lab/kernel): a scenario composes its physics on MFEM's finite elements
KERNEL_OBJ := build/obj/lab/kernel/kernel.o build/obj/lab/kernel/kexpr.o build/obj/lab/kernel/kn_lu.o
LAB3D_OBJ := $(MAG3D_OBJ) build/obj/lab/magnet/motor3d.o build/obj/lab/magnet/induct3d.o $(KERNEL_OBJ)
# 1 where this build links the kernel: on macOS wherever MFEM is built, elsewhere only with PHYSICS_KERNEL=1 as well
ifeq ($(UNAME),Darwin)
KERNEL_LINKED := $(if $(wildcard $(MFEM_LIB)),1)
else
KERNEL_LINKED := $(if $(wildcard $(MFEM_LIB)),$(filter 1,$(PHYSICS_KERNEL)))
endif
# the GPU flow engine (Metal, a system framework of macOS): Objective-C around Metal Shading Language kernels
ifeq ($(UNAME),Darwin)
CORE_OBJ += build/obj/lab/flow/lbm3d_metal.o build/obj/lab/water/water_metal.o
CORE_LDLIBS += -framework Metal -framework Foundation
LDFLAGS += -framework Metal
# the mechanism domain's sparse Cholesky (src/lab/mechanism/mfactor.c): Accelerate, a system framework of macOS
CORE_LDLIBS += -framework Accelerate
LDFLAGS += -framework Accelerate
endif
ifneq ($(wildcard $(MFEM_LIB)),)
ifeq ($(UNAME),Darwin)
CORE_OBJ += $(LAB3D_OBJ)
CORE_LDLIBS += $(MFEM_LIB) -lc++ -framework Accelerate
LDFLAGS += $(MFEM_LIB) -lc++ -framework Accelerate
else
ifeq ($(KERNEL_LINKED),1)
# elsewhere the kernel alone, on the built-in sparse solver (2026-11-07), with clang++'s default C++ library there,
# when PHYSICS_KERNEL=1 asks for it (above)
CORE_OBJ += $(KERNEL_OBJ)
CORE_LDLIBS += $(MFEM_LIB) -lstdc++ -lm
endif
endif
endif
LAB_SRC := $(filter-out $(MFEM_ONLY_C),$(wildcard src/lab/*.c) $(wildcard src/lab/*/*.c))
CORE_SRC += $(LAB_SRC)
CORE_OBJ += $(patsubst src/%.c,build/obj/%.o,$(LAB_SRC))
# the meshed 3D nozzle (src/lab/gas/nozzle3d_scenario.c, tested by tools/nozzle3dtest.c) is held back from the public
# tree (.release-exclude): a tree without it builds without the nozzle3d model (src/lab/lab_domains.c) and its test
NOZZLE3D_TEST := $(if $(wildcard tools/nozzle3dtest.c),build/nozzle3dtest)
# the propulsion library's tests (GOALS.md G19; make test-propulsion)
PROPULSION_TESTS := build/thermotest build/moctest build/nozzletest build/regentest build/sdftest build/basetest build/printtest build/channel_split_test build/print_policy_test build/nozzledesigntest
LAB_TESTS := $(PROPULSION_TESTS) $(NOZZLE3D_TEST) build/poissontest build/firetest build/roomtest build/battest build/fsitest build/melttest build/sheettest build/peritest build/euler3dtest build/lbm3dtest build/gas3dtest build/flow3dtest build/heat3dtest build/labwatertest build/labvoltest build/labscenetest build/labxrtest build/labtest build/gastest build/actest build/imptest build/orbtest build/emtest build/flowtest build/sphtest build/hftest build/mgtest build/rttest build/wtest build/geartest
LAB_TOOLS := build/labfilm build/labprobe build/labrun build/labxr build/propulsion build/g20melt
ifeq ($(UNAME),Darwin)
LAB3D_ALL := build/magnet3dtest build/eddy3dtest build/kerneltest build/mag3dtest build/motor3dtest
else
LAB3D_ALL := build/magnet3dtest $(if $(KERNEL_LINKED),build/kerneltest)
endif
ifneq ($(wildcard $(MFEM_LIB)),)
LAB3D_TESTS := $(LAB3D_ALL)
endif

build/labtest: tools/labtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# the propulsion thermochemistry against NASA CEA (GOALS.md G19 step 1)
build/thermotest: tools/thermotest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# the propulsion library from the command line (GOALS.md G19)
build/propulsion: tools/propulsion.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/sdftest: tools/sdftest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
# the base pressure of truncated plug nozzles against Sieder-Katzmann et al. 2024 (GOALS.md G19 step 4)
build/basetest: tools/basetest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
# printability for powder bed fusion on a part with known defects (GOALS.md G19 step 7)
build/printtest: tools/printtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/regentest: tools/regentest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/nozzletest: tools/nozzletest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/moctest: tools/moctest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# the first design of a nozzle, the nozzle_design tool of openphysics-mcp (docs/lab/nozzle-design.md)
build/nozzledesigntest: tools/nozzledesigntest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/gastest: tools/gastest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/actest: tools/actest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/imptest: tools/imptest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/orbtest: tools/orbtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/emtest: tools/emtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/flowtest: tools/flowtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/sphtest: tools/sphtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/hftest: tools/hftest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/mgtest: tools/mgtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/rttest: tools/rttest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/wtest: tools/wtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
# the mechanism domain: gears, their meshes, elastic parts in contact (src/lab/mechanism)
build/geartest: tools/geartest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/labfilm: tools/labfilm.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# a lab frame as the headset's scene (src/lab/labxr.h, docs/xr.md)
build/labxr: tools/labxr.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/labprobe: tools/labprobe.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/labrun: tools/labrun.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/g20melt: tools/g20melt.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

.PHONY: test-lab lab test-propulsion
lab: $(LAB_TESTS) $(LAB3D_TESTS) $(LAB_TOOLS)
# the propulsion library of GOALS.md G19 (thermochemistry against CEA, characteristics, the gas solver's nozzle
# extensions, cooling, implicit geometry, channel split, print policy); the steady nozzle flows are run detached
test-propulsion: $(PROPULSION_TESTS)
	./build/thermotest
	./build/moctest
	./build/nozzletest
	./build/regentest
	./build/sdftest
	./build/basetest
	./build/printtest
	./build/channel_split_test
	./build/print_policy_test
	./build/nozzledesigntest
# the nozzle flow bridge's full checks (tools/nozzleflowtest.py: M1, F1 to F5 at level 0, S1 to S3; about five minutes on
# a loaded node): a detached run only, which no session tier calls (nohup make test-nozzle-flow > nozzleflow.log 2>&1 &).
# Its proof-scale checks W1 to W4 (`python3 tools/nozzleflowtest.py quick`, seconds) are a row of test-quick.
.PHONY: test-nozzle-flow
test-nozzle-flow: build/labrun openphysics-mcp
	python3 tools/nozzleflowtest.py
test-lab: $(LAB_TESTS) $(LAB3D_TESTS)
	$(if $(LAB3D_TESTS),$(MAKE) test-lab3d)
	./build/lbm3dtest
	./build/euler3dtest
	$(if $(NOZZLE3D_TEST),./build/nozzle3dtest)
	./build/peritest
	./build/sheettest
	./build/melttest
	./build/fsitest
	./build/poissontest
	./build/firetest
	./build/roomtest
	./build/battest
	./build/gas3dtest
	./build/flow3dtest
	./build/heat3dtest
	./build/labwatertest
	./build/labvoltest
	./build/labscenetest
	./build/labxrtest
	./build/labtest
	./build/gastest
	./build/actest
	./build/imptest
	./build/orbtest
	./build/emtest
	./build/flowtest
	./build/sphtest
	./build/hftest
	./build/mgtest
	./build/rttest
	./build/wtest
headless: $(LAB_TESTS) $(LAB_TOOLS)

build/labxrtest: tools/labxrtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/labscenetest: tools/labscenetest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/labvoltest: tools/labvoltest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/labwatertest: tools/labwatertest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/heat3dtest: tools/heat3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/flow3dtest: tools/flow3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

build/gas3dtest: tools/gas3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

$(MFEM_LIB): tools/build_mfem.py
	python3 tools/build_mfem.py
.PHONY: mfem
mfem: $(MFEM_LIB)
build/obj/lab/magnet/magnet3d.o: src/lab/magnet/magnet3d.cpp src/lab/magnet/magnet3d.h $(MFEM_LIB)
	@mkdir -p $(dir $@)
	clang++ $(MFEM_CXXFLAGS) -c $< -o $@
build/magnet3dtest: tools/magnet3dtest.cpp build/obj/lab/magnet/magnet3d.o $(MFEM_LIB)
	clang++ $(MFEM_CXXFLAGS) $< build/obj/lab/magnet/magnet3d.o $(MFEM_LIB) -o $@
build/obj/lab/magnet/mag3d.o: src/lab/magnet/mag3d.cpp src/lab/magnet/mag3d.h src/lab/magnet/spdirect.h $(MFEM_LIB)
	@mkdir -p $(dir $@)
	clang++ $(MFEM_CXXFLAGS) -c $< -o $@
build/obj/lab/magnet/eddy3d.o: src/lab/magnet/eddy3d.cpp src/lab/magnet/eddy3d.h src/lab/magnet/mag3d.h src/lab/magnet/mag3d_mesh.hpp src/lab/magnet/spdirect.h $(MFEM_LIB)
	@mkdir -p $(dir $@)
	clang++ $(MFEM_CXXFLAGS) -c $< -o $@
build/eddy3dtest: tools/eddy3dtest.cpp $(MAG3D_OBJ) $(SPD_OBJ) $(MFEM_LIB)
	clang++ $(MFEM_CXXFLAGS) $< $(MAG3D_OBJ) $(SPD_OBJ) $(MFEM_LIB) -framework Accelerate -o $@
build/obj/lab/magnet/motor3d.o: src/lab/magnet/motor3d.c src/lab/magnet/mag3d.h src/lab/magnet/drive.h
	@mkdir -p $(dir $@)
	$(CC) $(filter-out -MMD -MP,$(CORE_CFLAGS)) -c $< -o $@
build/mag3dtest: tools/mag3dtest.cpp $(MAG3D_OBJ) $(SPD_OBJ) $(MFEM_LIB)
	clang++ $(MFEM_CXXFLAGS) $< $(MAG3D_OBJ) $(SPD_OBJ) $(MFEM_LIB) -framework Accelerate -o $@
build/motor3dtest: tools/motor3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
# the 3D finite-element checks, run by test-lab when MFEM is built (off macOS magnet3dtest, which needs no sparse
# solver, and the kernel's when PHYSICS_KERNEL=1 links it)
.PHONY: test-lab3d
test-lab3d: $(LAB3D_ALL)
	./build/magnet3dtest
	$(if $(filter Darwin,$(UNAME)),./build/eddy3dtest)
	$(if $(filter build/kerneltest,$(LAB3D_ALL)),./build/kerneltest)
	$(if $(filter Darwin,$(UNAME)),./build/mag3dtest)
	$(if $(filter Darwin,$(UNAME)),./build/motor3dtest)
build/lbm3dtest: tools/lbm3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/obj/lab/flow/lbm3d_metal.o: src/lab/flow/lbm3d_metal.m src/lab/flow/lbm3d_metal.h src/lab/flow/lbm3d.h
	@mkdir -p $(dir $@)
	$(CC) -O2 -fobjc-arc -ffp-contract=off -Wall -Wextra -Wno-unused-parameter -c $< -o $@
build/obj/lab/water/water_metal.o: src/lab/water/water_metal.m src/lab/water/water_metal.h src/lab/water/water.h
	@mkdir -p $(dir $@)
	$(CC) -O2 -fobjc-arc -ffp-contract=off -Wall -Wextra -Wno-unused-parameter -c $< -o $@
build/euler3dtest: tools/euler3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/peritest: tools/peritest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/obj/lab/magnet/induct3d.o: src/lab/magnet/induct3d.c src/lab/magnet/eddy3d.h src/lab/magnet/mag3d.h
	@mkdir -p $(dir $@)
	$(CC) $(filter-out -MMD -MP,$(CORE_CFLAGS)) -c $< -o $@
build/sheettest: tools/sheettest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/melttest: tools/melttest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/fsitest: tools/fsitest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/poissontest: tools/poissontest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/firetest: tools/firetest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/roomtest: tools/roomtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/battest: tools/battest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# Recompile the dispatcher when an optional backend is added or removed.
# An explicit numerical-core recipe avoids the later target-specific CFLAGS assignment.
build/gen/lab_backends.h: FORCE
	@mkdir -p $(dir $@); echo '#define OPENPHYSICS_HAS_MFEM $(if $(KERNEL_LINKED),1,0)' > $@.tmp; \
	cmp -s $@.tmp $@ && rm -f $@.tmp || mv $@.tmp $@
build/obj/lab/kernel/kernel.o: src/lab/kernel/kernel.cpp src/lab/kernel/kexpr.hpp src/lab/kernel/kn_lu.h src/lab/kernel/kn_stl.h src/lab/magnet/spdirect.h $(MFEM_LIB)
	@mkdir -p $(dir $@)
	clang++ $(MFEM_CXXFLAGS) -c $< -o $@
build/obj/lab/kernel/kn_lu.o: src/lab/kernel/kn_lu.c src/lab/kernel/kn_lu.h src/lab/magnet/spdirect.h
	@mkdir -p $(dir $@)
	$(CC) -std=c11 -O2 -ffp-contract=off -Wall -Wextra -c $< -o $@
build/obj/lab/kernel/kexpr.o: src/lab/kernel/kexpr.cpp src/lab/kernel/kexpr.hpp
	@mkdir -p $(dir $@)
	clang++ $(MFEM_CXXFLAGS) -c $< -o $@
build/obj/lab/kernel/kn_scenario.o: src/lab/kernel/kn_scenario.c build/gen/lab_backends.h
	@mkdir -p $(dir $@)
	$(CC) $(CORE_CFLAGS) -include build/gen/lab_backends.h -c $< -o $@
build/kerneltest: tools/kerneltest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
build/obj/lab/magnet/mg_scenario.o: src/lab/magnet/mg_scenario.c build/gen/lab_backends.h
	@mkdir -p $(dir $@)
	$(CC) $(CORE_CFLAGS) -include build/gen/lab_backends.h -c $< -o $@
build/nozzle3dtest: tools/nozzle3dtest.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# Independent constant-property parallel channel checks.
build/channel_split_test: tools/channel_split_test.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)

# Explicit narrow-roof policy, analytic rectangular-tunnel check.
build/print_policy_test: tools/print_policy_test.c $(CORE_OBJ)
	$(CC) $(LINK_CFLAGS) $^ -o $@ $(CORE_LDLIBS)
