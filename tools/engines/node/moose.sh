#!/bin/bash
# moose.sh - MOOSE 2026.09.25 from INL's conda channel, then the framework's example 1 (diffusion) (GOALS.md G26 step 0)
source "$(dirname "$0")/common.sh"
mm_bootstrap
mm_env moose -c https://conda.software.inl.gov/public -c conda-forge "moose=2026.09.25"
ls "$CONDA_PREFIX/bin" | grep -i moose | head
APP=$(ls "$CONDA_PREFIX"/bin/moose*-opt "$CONDA_PREFIX"/bin/moose 2>/dev/null | head -1); echo "app $APP"
rm -rf "$ENG/smoke/moose" && mkdir -p "$ENG/smoke/moose" && cd "$ENG/smoke/moose"
curl -fsSL -o ex01.i https://raw.githubusercontent.com/idaholab/moose/master/examples/ex01_inputfile/ex01.i
sed -i 's/file = .*mug.e.*/file = mug.e/' ex01.i
curl -fsSL -o mug.e https://raw.githubusercontent.com/idaholab/moose/master/examples/ex01_inputfile/mug.e || true
"$APP" -i ex01.i > run.log 2>&1 || true; tail -15 run.log
if grep -q "Solve Converged" run.log; then echo "PASS moose: the framework example ex01 (diffusion) converged" | tee "$ENG/smoke/moose.result"; else echo "FAIL moose: ex01 did not converge" | tee "$ENG/smoke/moose.result"; exit 5; fi
