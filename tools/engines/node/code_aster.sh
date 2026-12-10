#!/bin/bash
# code_aster.sh - Code_Aster 18.1.8 from conda-forge, then its own verification test sslv101a (GOALS.md G26 step 0)
source "$(dirname "$0")/common.sh"
mm_bootstrap
mm_env aster -c conda-forge "code-aster=18.1.8"
ls "$CONDA_PREFIX/bin" | grep -i -E "aster|ctest" | head; find "$CONDA_PREFIX" -name "sslv101a*" | head
rm -rf "$ENG/smoke/aster" && mkdir -p "$ENG/smoke/aster" && cd "$ENG/smoke/aster"
# the conda build carries no test files: Code_Aster's own verification test, from its source at the same tag
for f in sslv101a.export sslv101a.comm sslv101a.mmed sslv101a.21 sslv101a.22; do
  for try in 1 2 3 4 5; do
    curl -fsS -o "$f" "https://gitlab.com/api/v4/projects/codeaster%2Fsrc/repository/files/astest%2F$f/raw?ref=18.1.8" && break
    sleep 30
  done
  echo "SHA256 $f $(sha256sum "$f" | cut -d' ' -f1)"
done
run_aster sslv101a.export > run.log 2>&1 || true
grep -E "^ *(OK|NOOK) " run.log | head -20
OK=$(grep -c -E "^ *OK " run.log || true); NOOK=$(grep -c -E "^ *NOOK " run.log || true)
echo "TEST_RESU OK lines $OK, NOOK $NOOK"
mkdir -p "$ENG/smoke"
if [ "$OK" -gt 0 ] && [ "$NOOK" -eq 0 ]; then echo "PASS code_aster: sslv101a, a thick cylinder under pressure, $OK of its TEST_RESU checks OK, none NOOK" | tee "$ENG/smoke/code_aster.result"
else echo "FAIL code_aster: sslv101a OK $OK NOOK $NOOK" | tee "$ENG/smoke/code_aster.result"; tail -30 run.log; exit 5; fi
