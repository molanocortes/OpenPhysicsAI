#!/usr/bin/env python3
"""engines.py - the outside engines of OpenPhysicsAI (GOALS.md G26, docs/engines.md): where each runs, whether it is
installed there, and its smoke case. Each engine is a separate program, never linked into the lab.

    python3 tools/engines/engines.py status [--json]      every engine: version, machine, installed, smoke result
    python3 tools/engines/engines.py install ENGINE       an engine of this Mac (freecad, prusaslicer, orcaslicer)
    python3 tools/engines/engines.py smoke ENGINE         the engine's smoke case on this Mac
    python3 tools/engines/engines.py where ENGINE         the engine's program on this Mac (for the adapters)

Engines of a compute node are installed by tools/engines/node/<engine>.sh, run there as a detached job
(docs/engines.md says how); status reads the node over tools/remote.py. Every install lives under
~/.openphysicsai/engines/ of its machine, the engine's smoke result in smoke/<engine>.result there.
"""
import hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
PINS = json.loads((HERE / "engines.json").read_text())
ENG = Path.home() / ".openphysicsai" / "engines"
MM = ENG / "bin" / "micromamba"
MAMBA_ROOT = ENG / "mamba"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fetch(url, out, want):
    """download once; a pinned checksum is checked, an unpinned one is printed so it can be pinned"""
    out = Path(out)
    if not out.exists():
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix(out.suffix + ".part")
        print("fetching %s" % url, flush=True)
        subprocess.run(["curl", "-fsSL", "--retry", "3", "-o", str(tmp), url], check=True)  # curl: Python's SSL lacks certificates here
        tmp.rename(out)
    got = sha256(out)
    if want and got != want:
        sys.exit("checksum mismatch for %s: %s against the pinned %s" % (out, got, want))
    if not want:
        print("pin this in tools/engines/engines.json: sha256 of %s = %s" % (out.name, got))
    return got


def micromamba():
    if not MM.exists():
        p = PINS["micromamba"]["osx-arm64"]
        fetch(p["url"], MM, p["sha256"])
        MM.chmod(0o755)
    return MM


def mm_env(name, channels, specs):
    prefix = MAMBA_ROOT / "envs" / name
    if not prefix.exists():
        cmd = [str(micromamba()), "create", "-y", "-n", name] + sum((["-c", c] for c in channels), []) + specs
        subprocess.run(cmd, check=True, env=dict(os.environ, MAMBA_ROOT_PREFIX=str(MAMBA_ROOT)))
    lock = subprocess.run([str(micromamba()), "env", "export", "-n", name, "--explicit"], capture_output=True, text=True,
                          env=dict(os.environ, MAMBA_ROOT_PREFIX=str(MAMBA_ROOT)))
    (ENG / "locks").mkdir(parents=True, exist_ok=True)
    (ENG / "locks" / (name + ".txt")).write_text(lock.stdout)
    return prefix


def app_from_dmg(engine, appname):
    p = PINS["engines"][engine]
    dmg = ENG / "src" / Path(p["source"]["url"]).name
    fetch(p["source"]["url"], dmg, p["source"]["sha256"])
    dest = ENG / appname
    if not dest.exists():
        mnt = tempfile.mkdtemp(prefix="g26dmg")
        subprocess.run(["hdiutil", "attach", "-nobrowse", "-readonly", "-mountpoint", mnt, str(dmg)], check=True, capture_output=True)
        try:
            # by its own name, never through a link: the image holds a link to /Applications, and Prusa puts its app one
            # folder down
            want = appname
            src = next((q for q in Path(mnt).rglob(want) if not any(x.is_symlink() for x in [q] + list(q.parents)[:3])), None)
            if src is None:
                sys.exit("%s is not in %s" % (want, dmg.name))
            subprocess.run(["ditto", str(src), str(dest)], check=True)
        finally:
            subprocess.run(["hdiutil", "detach", mnt], capture_output=True)
    return dest


def where(engine):
    """the engine's command-line program on this Mac, or None"""
    if engine == "freecad":
        c = MAMBA_ROOT / "envs" / "freecad" / "bin" / "freecadcmd"
        return c if c.exists() else None
    if engine == "prusaslicer":
        c = ENG / "PrusaSlicer.app" / "Contents" / "MacOS" / "PrusaSlicer"
        return c if c.exists() else None
    if engine == "orcaslicer":
        c = ENG / "OrcaSlicer.app" / "Contents" / "MacOS" / "OrcaSlicer"
        return c if c.exists() else None
    return None


def install(engine):
    if engine == "freecad":
        mm_env("freecad", ["conda-forge"], PINS["engines"]["freecad"]["conda"])
    elif engine == "prusaslicer":
        app_from_dmg("prusaslicer", "PrusaSlicer.app")
    elif engine == "orcaslicer":
        app_from_dmg("orcaslicer", "OrcaSlicer.app")
    else:
        sys.exit("%s is installed on its node by tools/engines/node/%s.sh (docs/engines.md)" % (engine, engine))
    print("%s: %s" % (engine, where(engine)))


def record(engine, ok, text):
    (ENG / "smoke").mkdir(parents=True, exist_ok=True)
    line = "%s %s: %s" % ("PASS" if ok else "FAIL", engine, text)
    (ENG / "smoke" / (engine + ".result")).write_text(line + "\n")
    print("SMOKE " + line)
    return ok


def smoke(engine):
    exe = where(engine)
    if not exe:
        sys.exit("%s is not installed on this Mac: python3 tools/engines/engines.py install %s" % (engine, engine))
    work = Path(tempfile.mkdtemp(prefix="g26smoke-"))
    try:
        if engine == "freecad":
            script = work / "cube.py"
            script.write_text("import Part\nb = Part.makeBox(10, 10, 10)\nprint('VOLUME %.15g' % b.Volume)\n")
            r = subprocess.run([str(exe), str(script)], capture_output=True, text=True, timeout=300)
            vol = [float(l.split()[1]) for l in (r.stdout + r.stderr).splitlines() if l.startswith("VOLUME")]
            ok = bool(vol) and abs(vol[0] - 1000.0) <= 1e-9 * 1000.0
            return record(engine, ok, "a 10 mm cube made by FreeCAD's console has %s mm^3 (1000 to 1e-9)" % (vol[0] if vol else "no volume"))
        if engine in ("prusaslicer", "orcaslicer"):
            sys.path.insert(0, str(ROOT / "tools"))
            from gcode_read import read as gcode_read
            sys.path.insert(0, str(HERE))
            import slicing
            stl = work / "cube.stl"
            slicing.box_stl(stl, 20.0)
            g = slicing.slice_stl(engine, stl, work / "cube.gcode", {"fill_density_percent": 100})
            s = gcode_read(str(g))
            vol = 1000.0 * s["volume_cm3"]["part"]
            ok = vol is not None and abs(vol / 8000.0 - 1) <= 0.05
            return record(engine, ok, "a 20 mm cube at 100 %% infill deposits %.1f mm^3 read back from its G-code (8000 within 5 %%)" % (vol or -1))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    sys.exit("no smoke case for %s on this Mac" % engine)


def node_status(nodename, names):
    sys.path.insert(0, str(ROOT / "tools"))
    import remote
    try:
        nodes = remote.load_nodes()
    except SystemExit:  # no ~/.openphysicsai/nodes.json on this machine (a node itself, or a fresh clone)
        nodes = {}
    if nodename not in nodes:
        return {e: {"installed": None, "smoke": "node %s is not configured here" % nodename} for e in names}
    n = nodes[nodename]
    if not remote.reachable(n):
        return {e: {"installed": None, "smoke": "node %s not reachable" % nodename} for e in names}
    probe = {"openfoam": "ls $E/OpenFOAM/OpenFOAM-14/platforms/*/bin/foamRun",
             "additivefoam": "ls $E/AdditiveFOAM/platforms/*/bin/additiveFoam $HOME/OpenFOAM/*/platforms/*/bin/additiveFoam",
             "exaca": "ls $E/ExaCA/install/bin/ExaCA",
             "code_aster": "ls $E/mamba/envs/aster/bin/run_aster",
             "moose": "ls $E/mamba/envs/moose/bin/moose*"}
    script = "E=$HOME/.openphysicsai/engines\n" + "".join(
        'echo "%s|$( (%s) 2>/dev/null | head -1)|$(cat $E/smoke/%s.result 2>/dev/null)"\n' % (e, probe[e], e) for e in names)
    out = remote.linux(n, script, check=False)
    res = {}
    for line in out.splitlines():
        parts = line.split("|")
        if len(parts) == 3 and parts[0] in names:
            res[parts[0]] = {"installed": bool(parts[1].strip()), "program": parts[1].strip(), "smoke": parts[2].strip() or "not run"}
    return res


def install_hint(engine):
    """how to install an engine where engines.json means it to run"""
    p = PINS["engines"][engine]
    if p["machine"] == "mac":
        return "python3 tools/engines/engines.py install %s" % engine
    node = p["machine"] if p["machine"] != "none" else p.get("install_on", "surface")
    return ("python3 tools/remote.py sync %s && python3 tools/remote.py run %s --name install-%s -- bash tools/engines/%s"
            " (detached, long: docs/engines.md)" % (node, node, engine, p["install"]))


def status(as_json=False):
    rows = {}
    bynode = {}
    for e, p in PINS["engines"].items():
        rows[e] = {"name": p["name"], "version": p["version"], "licence": p["licence"], "machine": p["machine"]}
        if p["machine"] == "mac":
            exe = where(e)
            res = ENG / "smoke" / (e + ".result")
            rows[e].update(installed=bool(exe), program=str(exe or ""), smoke=res.read_text().strip() if res.exists() else "not run")
        elif p["machine"] == "none":
            # installed nowhere (engines.json says so, with the machine it was on before); its intended node is asked
            # all the same, so an install made since is seen, never assumed
            rows[e].update(installed=False, program="", smoke="not installed", was_on=p.get("was_on", ""))
            bynode.setdefault(p.get("install_on", "surface"), []).append(e)
        else:
            bynode.setdefault(p["machine"], []).append(e)
    for node, names in bynode.items():
        for e, r in node_status(node, names).items():
            if PINS["engines"][e]["machine"] == "none":
                if r.get("installed"):  # found on its intended node although engines.json says none: report where
                    rows[e].update(r, machine=node, note="installed on %s; set machine to %s in tools/engines/engines.json" % (node, node))
                continue
            rows[e].update(r)
    for e, r in rows.items():
        if not r.get("installed"):
            r["install"] = install_hint(e)
    if as_json:
        print(json.dumps(rows, indent=1))
        return rows
    for e, r in rows.items():
        print("%-13s %-28s %-9s %-15s %-9s %s" % (e, r["version"][:28], r["machine"], r["licence"],
                                                {True: "installed", False: "missing", None: "?"}[r.get("installed")], r.get("smoke", "")))
        if r.get("install"):
            print("%-13s install: %s" % ("", r["install"]))
    return rows


def main():
    a = sys.argv[1:]
    if not a or a[0] in ("-h", "--help"):
        print(__doc__)
        return
    if a[0] == "status":
        status("--json" in a)
    elif a[0] == "install" and len(a) > 1:
        install(a[1])
    elif a[0] == "smoke" and len(a) > 1:
        sys.exit(0 if smoke(a[1]) else 1)
    elif a[0] == "where" and len(a) > 1:
        w = where(a[1])
        print(w or "")
        sys.exit(0 if w else 1)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
