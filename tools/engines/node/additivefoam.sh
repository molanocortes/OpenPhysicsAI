#!/bin/bash
# additivefoam.sh - AdditiveFOAM 2.0.0 on OpenFOAM-14, then its own tutorial as the smoke case (GOALS.md G26 step 0)
source "$(dirname "$0")/common.sh"
mm_bootstrap; micromamba activate of14
export CPATH="$CONDA_PREFIX/include" LIBRARY_PATH="$CONDA_PREFIX/lib" LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
set +eu; source "$ENG/OpenFOAM/OpenFOAM-14/etc/bashrc" WM_MPLIB=SYSTEMOPENMPI WM_COMPILER=Gcc SCOTCH_TYPE=none ZOLTAN_TYPE=none METIS_TYPE=none PARMETIS_TYPE=none; set -eu
fetch "$(pin "['engines']['additivefoam']['source']['url']")" "$ENG/src/AdditiveFOAM-2.0.0.tar.gz" "$(pin "['engines']['additivefoam']['source']['sha256']")"
cd "$ENG" && { [ -d AdditiveFOAM ] || { tar xzf src/AdditiveFOAM-2.0.0.tar.gz; mv AdditiveFOAM-2.0.0 AdditiveFOAM; }; }
cd AdditiveFOAM
set +eu; source etc/bashrc; set -eu
nice -n 15 ./Allwmake -j "$JOBS" > build.log 2>&1 || { tail -40 build.log; exit 4; }
tail -3 build.log; which additiveFoam
CASE="${1:-AMB2018-02-B}"  # the tutorial the first install ran (G26 step 0)
[ -z "$CASE" ] && { ls tutorials; for t in tutorials/*; do echo "== $t"; ls "$t"; done; exit 0; }
rm -rf "$ENG/smoke/additivefoam" && cp -r "tutorials/$CASE" "$ENG/smoke/additivefoam" && cd "$ENG/smoke/additivefoam"
# OpenFOAM is built without Scotch here (openfoam14.sh): the tutorial is decomposed by OpenFOAM's own hierarchical method
[ -f system/decomposeParDict ] && sed -i -e "s/^method .*scotch;/decomposer hierarchical;\ndistributor hierarchical;\nhierarchicalCoeffs { n ($JOBS 1 1); order xyz; }/" system/decomposeParDict
[ -f system/decomposeParDict ] && sed -i -e "s/^numberOfSubdomains .*/numberOfSubdomains $JOBS;/" system/decomposeParDict
timeout 7000 ./Allrun > allrun.log 2>&1 || true; tail -5 allrun.log; ls
END=$(foamDictionary -entry endTime -value system/controlDict)
LAST=$(foamListTimes -latestTime 2>/dev/null | tail -1); [ -z "$LAST" ] && LAST=$(foamListTimes -processor -latestTime 2>/dev/null | tail -1)
echo "endTime $END latest $LAST"
if python3 -c "import sys; sys.exit(0 if abs(float('$LAST')-float('$END'))<=1e-9*max(1,abs(float('$END'))) else 1)"; then echo "PASS additivefoam: its tutorial $CASE reached endTime $END" | tee "$ENG/smoke/additivefoam.result"; else echo "FAIL additivefoam: $CASE stopped at $LAST of $END" | tee "$ENG/smoke/additivefoam.result"; exit 5; fi
