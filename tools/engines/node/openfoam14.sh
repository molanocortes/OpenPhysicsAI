#!/bin/bash
# openfoam14.sh - OpenFOAM-14 (Foundation) built from its pinned source with a conda toolchain, then the smoke case:
# the lid-driven cavity runs to its end time (GOALS.md G26 step 0)
source "$(dirname "$0")/common.sh"
mm_bootstrap
mm_env of14 -c conda-forge gcc=13 gxx=13 make flex bison zlib "openmpi=5"
export CPATH="$CONDA_PREFIX/include" LIBRARY_PATH="$CONDA_PREFIX/lib" LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
mkdir -p "$ENG/OpenFOAM" && cd "$ENG/OpenFOAM"
fetch "$(pin "['engines']['openfoam']['source']['url']")" "$ENG/src/OpenFOAM-14.tar.gz" "$(pin "['engines']['openfoam']['source']['sha256']")"
[ -d OpenFOAM-14 ] || { tar xzf "$ENG/src/OpenFOAM-14.tar.gz"; mv OpenFOAM-14-* OpenFOAM-14; }
cd OpenFOAM-14
set +eu
# no external decomposition libraries: conda's Scotch counts in 64-bit integers where OpenFOAM's 32-bit labels expect
# 32, and Zoltan's headers are not there; runs here are serial or decomposed by OpenFOAM's own simple and hierarchical
source etc/bashrc WM_MPLIB=SYSTEMOPENMPI WM_COMPILER=Gcc SCOTCH_TYPE=none ZOLTAN_TYPE=none METIS_TYPE=none PARMETIS_TYPE=none
set -eu
if [ ! -x "$FOAM_APPBIN/foamRun" ]; then
  nice -n 15 ./Allwmake -j "$JOBS" -q > "$ENG/OpenFOAM/build.log" 2>&1 || { tail -40 "$ENG/OpenFOAM/build.log"; exit 4; }
fi
tail -5 "$ENG/OpenFOAM/build.log"
# the smoke case
# OpenFOAM-14 keeps icoFoam's lid-driven cavity under tutorials/legacy, a folder of several cases: take the case itself
CAV="$(dirname "$(dirname "$(find "$FOAM_TUTORIALS" -path '*icoFoam/cavity/cavity/system/controlDict' | head -1)")")"
rm -rf "$ENG/smoke/cavity" && cp -r "$CAV" "$ENG/smoke/cavity"
cd "$ENG/smoke/cavity" && { blockMesh > log.blockMesh 2>&1; icoFoam > log.icoFoam 2>&1; }; ls; tail -3 log.icoFoam
END=$(foamDictionary -entry endTime -value system/controlDict)
if [ -d "$END" ]; then echo "PASS openfoam: the lid-driven cavity reached its endTime $END" | tee "$ENG/smoke/openfoam.result"; else echo "FAIL openfoam: no time directory $END" | tee "$ENG/smoke/openfoam.result"; exit 5; fi
