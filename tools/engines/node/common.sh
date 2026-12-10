# common.sh - sourced by every node install script (GOALS.md G26): the engine root and a pinned micromamba
set -euo pipefail
ENG="$HOME/.openphysicsai/engines"
# Open MPI 5 counts cores by default; the nodes run one process per hardware thread
export PRTE_MCA_hwloc_default_use_hwthread_cpus=1 PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe OMPI_MCA_rmaps_base_oversubscribe=1
# JOBS caps build and run parallelism (the nodes are shared by several sessions); the chain runs at nice 15
JOBS="${JOBS:-3}"
MM="$ENG/bin/micromamba"
export MAMBA_ROOT_PREFIX="$ENG/mamba"
mkdir -p "$ENG/bin" "$ENG/src" "$ENG/locks" "$ENG/smoke"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
pin() { python3 -c "import json,sys; d=json.load(open('$REPO/tools/engines/engines.json')); print(eval('d'+sys.argv[1]) or '')" "$1"; }
fetch() { # fetch URL FILE EXPECTED_SHA (empty: pin at first download, print it)
  local url="$1" out="$2" want="$3"
  [ -f "$out" ] || curl -fsSL --retry 3 -o "$out.part" "$url" && { [ -f "$out" ] || mv "$out.part" "$out"; }
  local got; got=$(sha256sum "$out" | cut -d' ' -f1)
  if [ -n "$want" ] && [ "$got" != "$want" ]; then echo "CHECKSUM MISMATCH $out: $got against $want"; exit 3; fi
  echo "SHA256 $(basename "$out") $got"
}
mm_bootstrap() {
  exec 9>"$ENG/.bootstrap.lock"; flock 9  # two installs on one node must not download it at once
  if [ ! -x "$MM" ]; then
    fetch "$(pin "['micromamba']['linux-64']['url']")" "$MM" "$(pin "['micromamba']['linux-64']['sha256']")"
    chmod +x "$MM"
  fi
  flock -u 9
  eval "$("$MM" shell hook -s bash)"
}
mm_env() { # mm_env NAME CHANNEL... -- SPECS...
  local name="$1"; shift
  if [ ! -d "$MAMBA_ROOT_PREFIX/envs/$name" ]; then "$MM" create -y -n "$name" "$@"; fi
  "$MM" env export -n "$name" --explicit > "$ENG/locks/$name.txt"
  micromamba activate "$name"
}
