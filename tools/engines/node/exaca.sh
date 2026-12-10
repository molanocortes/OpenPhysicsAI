#!/bin/bash
# exaca.sh - ExaCA 2.1.0 with Kokkos (OpenMP, no GPU) from conda-forge, then its small directional-solidification example
# The kokkos build is pinned to a CPU one: the newest conda-forge builds are CUDA ones, whose KokkosConfig.cmake needs a CUDA toolkit
# that the WSL nodes do not have (FindCUDAToolkit fails). 4.6.00 build hbbfbac7_3 depends only on the OpenMP runtime; ExaCA 2.1.0 asks for Kokkos 4.0 or later.
source "$(dirname "$0")/common.sh"
mm_bootstrap
if [ -d "$MAMBA_ROOT_PREFIX/envs/exaca" ] && "$MM" list -n exaca kokkos 2>/dev/null | grep -q -i cuda; then "$MM" env remove -y -n exaca; rm -rf "$ENG/ExaCA/build"; fi  # an env made before the pin holds a CUDA kokkos
mm_env exaca -c conda-forge gcc=13 gxx=13 cmake make "openmpi=5" "kokkos=4.6.00=hbbfbac7_3" nlohmann_json
fetch "$(pin "['engines']['exaca']['source']['url']")" "$ENG/src/ExaCA-2.1.0.tar.gz" "$(pin "['engines']['exaca']['source']['sha256']")"
cd "$ENG" && { [ -d ExaCA ] || { tar xzf src/ExaCA-2.1.0.tar.gz; mv ExaCA-2.1.0 ExaCA; }; }
cd ExaCA
cmake -B build -D CMAKE_BUILD_TYPE=Release -D CMAKE_PREFIX_PATH="$CONDA_PREFIX" -D CMAKE_INSTALL_PREFIX="$ENG/ExaCA/install" > cmake.log 2>&1 || { tail -30 cmake.log; exit 4; }
nice -n 15 cmake --build build -j "$JOBS" > build.log 2>&1 && cmake --install build >> build.log 2>&1 || { tail -30 build.log; exit 4; }
rm -rf "$ENG/smoke/exaca" && mkdir -p "$ENG/smoke/exaca" && cd examples
OMP_NUM_THREADS=4 mpirun -np 1 "$ENG/ExaCA/install/bin/ExaCA" Inp_SmallDirSolidification.json > "$ENG/smoke/exaca/run.log" 2>&1 || { tail -30 "$ENG/smoke/exaca/run.log"; exit 5; }
tail -8 "$ENG/smoke/exaca/run.log"; NEW=$(find . "$ENG/ExaCA" -newer "$ENG/smoke/exaca" -name "*.vtk" | head -3)
if [ -n "$NEW" ]; then echo "PASS exaca: Inp_SmallDirSolidification wrote its grain field ($(basename $(echo $NEW | cut -d" " -f1)))" | tee "$ENG/smoke/exaca.result"; else echo "FAIL exaca: no grain field" | tee "$ENG/smoke/exaca.result"; exit 5; fi
