#!/usr/bin/env python3
"""site_films.py - the films of the website's films page (/films/): encode them, add new ones, list them.

    python3 tools/site_films.py list                      # every entry of site/films/films.json, shown or not
    python3 tools/site_films.py encode [ID ...] [--force]  # films and posters into site/films/media/, from each source
    python3 tools/site_films.py reel [--force]             # the reel at the top of the page, from its clips
    python3 tools/site_films.py add RUN_ID --domain D [--id ID] [--gallery DIR]   # a showcase film (G25), not shown

The manifest, site/films/films.json, holds one entry per film: what it shows, the solver, how that solver was checked
(a link into docs/map/PHYSICS.md), the public film it is made from and how it is encoded. tools/site_build.py renders
the page from it and publishes only the entries with "show": true; nothing goes live until the owner has chosen it.

encode and reel run tools/site_film.swift (compiled once into build/site_film) and write each entry's "made" block:
the canvas, the length, the size in bytes and the time of the poster's frame, where the page starts the film. An entry
is encoded again only when its source, its settings or the encoder change, unless --force is given.

add takes a film of the showcase gallery (GOALS.md G25), which tools/showcase/collect.py fetches from the compute nodes
to ~/Downloads/navier-work/showcase-gallery and lists in its manifest.json: the run's latest rung and first film unless
--rung or --film says otherwise. It writes a new entry with the title, caption, solver, scenario and verification the
gallery gives, with "show": false, and encodes it from the full-quality film. Read its line (one sentence) and choose
its place in the reel before showing it. macOS only (the encoder).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import struct
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "site" / "films" / "films.json"
MEDIA = ROOT / "site" / "films" / "media"
ENCODER_SRC = ROOT / "tools" / "site_film.swift"
ENCODER = ROOT / "build" / "site_film"
PHYSICS = "docs/map/PHYSICS.md"
GALLERY = Path.home() / "Downloads" / "navier-work" / "showcase-gallery"

# the physics map's section for each solver directory, and the name the page gives the solver
SECTIONS = [
    ("src/lab/gas", "#shocks-and-high-speed-gas", "Adaptive-mesh Euler with cut cells"),
    ("src/lab/water", "#fluids", "Weakly compressible SPH"),
    ("src/lab/fire", "#fluids", "Low-Mach LES after NIST's FDS"),
    ("src/lab/fsi", "#fluids", "Immersed boundary with the sheet solver"),
    ("src/lab/flow", "#fluids", "Lattice Boltzmann, 3D"),
    ("src/lbm.c", "#fluids", "Lattice Boltzmann, a section"),
    ("src/lab/heat", "#fluids", "Lattice Boltzmann with heat, a section"),
    ("src/lab/battery", "#heat-melting-and-energy", "Doyle-Fuller-Newman cells, 3D conduction"),
    ("src/lab/melt", "#heat-melting-and-energy", "Enthalpy method with melt-pool flow"),
    ("src/lab/impact/sph", "#solids", "SPH for solids"),
    ("src/lab/impact", "#solids", "Explicit hexahedra, Johnson-Cook plasticity"),
    ("src/lab/fracture", "#solids", "Peridynamics"),
    ("src/lab/sheet", "#solids", "Neo-Hookean membranes with bending and contact"),
    ("src/lab/mechanism", "#solids", "Gears in mesh"),
    ("src/lab/acoustic", "#waves-and-fields", "Wave equation, finite differences in time"),
    ("src/lab/em", "#waves-and-fields", "Maxwell's equations on Yee's grid"),
    ("src/lab/magnet", "#waves-and-fields", "Magnetic finite elements"),
    ("src/lab/orbit", "#gravity-and-spacetime", "N-body, implicit Runge-Kutta"),
    ("src/lab/relativity", "#gravity-and-spacetime", "Null geodesics of the Schwarzschild metric"),
]


def load() -> dict:
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def save(doc: dict) -> None:
    MANIFEST.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    if path.is_dir():
        for f in sorted(path.iterdir()):
            if f.suffix.lower() in (".png", ".jpg", ".jpeg"):
                h.update(f.name.encode())
                h.update(f.read_bytes())
        return h.hexdigest()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def encoder() -> Path:
    """The encoder, compiled once into build/ and again whenever its source changes."""
    if not ENCODER.exists() or ENCODER.stat().st_mtime < ENCODER_SRC.stat().st_mtime:
        ENCODER.parent.mkdir(parents=True, exist_ok=True)
        r = subprocess.run(["swiftc", "-O", str(ENCODER_SRC), "-o", str(ENCODER)], capture_output=True, text=True)
        if r.returncode:
            sys.exit("site_films: cannot compile tools/site_film.swift:\n" + r.stderr[-2000:])
    return ENCODER


def tilde(path: Path) -> str:
    """A path under the home folder written from ~, so no tracked file carries the absolute home path."""
    try:
        return "~/" + str(path.resolve().relative_to(Path.home().resolve()))
    except ValueError:
        return str(path)


def source_path(src: str) -> Path:
    p = Path(src).expanduser()
    return p if p.is_absolute() else ROOT / p


def source_size(path: Path) -> tuple[int, int] | None:
    """Width and height of a GIF, a PNG or a folder of PNG frames, from their headers; None for anything else."""
    if path.is_dir():
        frames = sorted(f for f in path.iterdir() if f.suffix.lower() == ".png")
        return source_size(frames[0]) if frames else None
    head = path.read_bytes()[:32]
    if head[:3] == b"GIF":
        return struct.unpack("<HH", head[6:10])
    if head[:8] == b"\x89PNG\r\n\x1a\n":
        return struct.unpack(">II", head[16:24])
    return None


def canvas(size: tuple[int, int] | None, enc: dict) -> tuple[int, int] | None:
    """The canvas tools/site_film.swift will make for --aspect and --max-width (the same arithmetic)."""
    if size is None:
        return None
    w0, h0 = size
    aw, ah = (float(x) for x in enc.get("aspect", "4:3").split(":"))
    if w0 / h0 < aw / ah:
        w, h = -(-h0 * aw // ah), h0
    else:
        w, h = w0, -(-w0 * ah // aw)
    w, h = int(w), int(h)
    mw = int(enc.get("max_width", 960))
    if w > mw:
        h, w = round(h * mw / w), mw
    return w - w % 2, h - h % 2


def run_encoder(args: list[str]) -> dict:
    report = MEDIA / ".report.json"
    r = subprocess.run([str(encoder())] + args + ["--report", str(report)], capture_output=True, text=True)
    if r.returncode:
        sys.exit("site_films: the encoder failed: " + (r.stderr or r.stdout).strip()[-1500:])
    made = json.loads(report.read_text())
    report.unlink()
    print(r.stdout.strip())
    return made


def encode_one(entry: dict, force: bool) -> bool:
    src = source_path(entry["source"])
    if not src.exists():
        print(f"  {entry['id']}: its source {entry['source']} is missing; skipped")
        return False
    enc = entry.get("encode", {})
    size = source_size(src)
    box = canvas(size, enc)
    kbps = int(enc["kbps"]) if "kbps" in enc else (max(350, min(700, round(box[0] * box[1] / 1100))) if box else 600)
    aw, ah = (float(x) for x in enc.get("aspect", "4:3").split(":"))
    align_top = enc.get("align_top", bool(size) and size[0] / size[1] > aw / ah)  # a letterboxed film keeps its title bar on top
    window = f"@{enc['from']}-{enc['to']}" if "from" in enc else ""
    film, poster = MEDIA / f"{entry['id']}.mp4", MEDIA / f"{entry['id']}.jpg"
    args = [str(film), "--aspect", enc.get("aspect", "4:3"), "--max-width", str(enc.get("max_width", 960)),
            "--kbps", str(kbps), "--poster", str(poster), "--poster-at", str(enc.get("poster_at", 0.6))]
    if align_top:
        args.append("--align-top")
    if "fps" in enc:
        args += ["--fps", str(enc["fps"])]
    recipe = hashlib.sha256(json.dumps([sha_file(src), args[1:], window, sha_file(ENCODER_SRC)]).encode()).hexdigest()
    old = entry.get("made", {})
    if not force and old.get("recipe_sha256") == recipe and film.exists() and poster.exists():
        return False
    MEDIA.mkdir(parents=True, exist_ok=True)
    made = run_encoder(args + [str(src) + window])
    entry["made"] = {"film": str(film.relative_to(ROOT)), "poster": str(poster.relative_to(ROOT)), "bytes": made["bytes"],
                     "poster_bytes": poster.stat().st_size, "width": made["width"], "height": made["height"],
                     "seconds": made["seconds"], "start_s": made["poster_s"], "kbps": kbps,
                     "source_sha256": sha_file(src), "recipe_sha256": recipe}
    return True


def cmd_list(doc: dict, _args) -> None:
    total = 0
    print(f"{'id':22s} {'domain':9s} show  {'MB':>5s}  {'size':9s} {'s':>5s}  title")
    for e in doc["films"]:
        m = e.get("made", {})
        mb = (m.get("bytes", 0) + m.get("poster_bytes", 0)) / 1e6
        if e.get("show"):
            total += mb
        print(f"{e['id']:22s} {e['domain']:9s} {'yes ' if e.get('show') else 'no  '} {mb:5.2f}  "
              f"{str(m.get('width', '?')) + 'x' + str(m.get('height', '?')):9s} {m.get('seconds', 0):5.1f}  {e['title']}")
    reel = doc.get("reel", {}).get("made", {})
    total += (reel.get("bytes", 0) + reel.get("poster_bytes", 0)) / 1e6
    print(f"shown: {sum(1 for e in doc['films'] if e.get('show'))} films and the reel, {total:.1f} MB of films and posters")


def cmd_encode(doc: dict, args) -> None:
    ids = set(args.ids)
    unknown = ids - {e["id"] for e in doc["films"]}
    if unknown:
        sys.exit(f"site_films: no entry {', '.join(sorted(unknown))}")
    changed = 0
    for e in doc["films"]:
        if (not ids or e["id"] in ids) and encode_one(e, args.force):
            changed += 1
            save(doc)  # after every film, so an interrupted run keeps what it made
    print(f"site_films: {changed} film(s) encoded")


def cmd_reel(doc: dict, args) -> None:
    reel = doc["reel"]
    films = {e["id"]: e for e in doc["films"]}
    enc = reel["encode"]
    sources = []
    for clip in reel["clips"]:
        src = source_path(films[clip["film"]]["source"])
        sources.append(f"{src}@{clip['from']}-{clip['to']}")
    film, poster = MEDIA / "reel.mp4", MEDIA / "reel.jpg"
    args_ = [str(film), "--size", enc["size"], "--kbps", str(enc["kbps"]), "--fps", str(enc["fps"]), "--fade",
             str(enc["fade"]), "--poster", str(poster), "--poster-at", str(enc.get("poster_at", 0))]
    windows = [s.rsplit("@", 1) for s in sources]
    recipe = hashlib.sha256(json.dumps([[sha_file(Path(src)) for src, _ in windows], [w for _, w in windows], args_[1:],
                                        sha_file(ENCODER_SRC)]).encode()).hexdigest()
    if not args.force and reel.get("made", {}).get("recipe_sha256") == recipe and film.exists() and poster.exists():
        print("site_films: the reel is up to date")
        return
    MEDIA.mkdir(parents=True, exist_ok=True)
    made = run_encoder(args_ + sources)
    for clip, c in zip(reel["clips"], made["clips"]):
        clip["start_s"] = c["start_s"]
    reel["made"] = {"film": str(film.relative_to(ROOT)), "poster": str(poster.relative_to(ROOT)), "bytes": made["bytes"],
                    "poster_bytes": poster.stat().st_size, "width": made["width"], "height": made["height"],
                    "seconds": made["seconds"], "start_s": made["poster_s"], "kbps": enc["kbps"], "recipe_sha256": recipe}
    save(doc)


def cmd_add(doc: dict, args) -> None:
    gallery = Path(args.gallery).expanduser().resolve()
    try:
        listed = json.loads((gallery / "manifest.json").read_text())["films"]
    except (OSError, ValueError, KeyError) as e:
        sys.exit(f"site_films: cannot read {gallery / 'manifest.json'} ({e})")
    mine = [f for f in listed if f.get("run_id") == args.run_id and (args.rung is None or f.get("rung") == args.rung)]
    if not mine:
        have = sorted({f.get("run_id") for f in listed})
        sys.exit(f"site_films: the gallery has no film of run '{args.run_id}'; it has: {', '.join(have) or 'none yet'}")
    rung = args.rung or sorted({f.get("rung") for f in mine})[-1]
    mine = [f for f in mine if f.get("rung") == rung]
    if args.film >= len(mine):
        sys.exit(f"site_films: run '{args.run_id}' rung {rung} has {len(mine)} film(s); --film counts from 0")
    g = mine[args.film]
    ident = args.id or args.run_id
    if any(e["id"] == ident for e in doc["films"]):
        sys.exit(f"site_films: an entry {ident} exists; choose another --id")
    if args.domain not in {d["id"] for d in doc["domains"]}:
        sys.exit(f"site_films: no domain {args.domain}; the domains are {', '.join(d['id'] for d in doc['domains'])}")
    solver = g.get("solver") or ""
    name = next((n for prefix, _, n in SECTIONS if solver.startswith(prefix)), solver)
    link = g.get("verification_link") or ""
    if not link.startswith((PHYSICS, "docs/LAB.md")):
        link = PHYSICS + next((sec for prefix, sec, _ in SECTIONS if solver.startswith(prefix)), "")
    source = gallery / (g.get("full_quality") or g.get("file") or "")
    if not source.is_file():
        sys.exit(f"site_films: {source} is missing")
    entry = {"id": ident, "show": False, "domain": args.domain, "title": g.get("title") or ident,
             "line": g.get("caption") or "", "alt": g.get("caption_full") or g.get("caption") or "", "solver": name,
             "checked": {"href": link, "says": g.get("verification") or ""}, "run": g.get("scenario") or "",
             "source": tilde(source), "encode": {"aspect": "4:3", "max_width": 960, "poster_at": 0.6},
             "showcase": {"gallery": tilde(gallery), "run_id": args.run_id, "rung": rung, "node": g.get("node"),
                          "sha256": g.get("sha256"), "record": g.get("record")}}
    doc["films"].append(entry)
    encode_one(entry, True)
    save(doc)
    print(f"site_films: {ident} added to {MANIFEST.relative_to(ROOT)}, not shown; read its line, then set \"show\": true "
          f"once the owner has chosen it, and run python3 tools/site_build.py")
    if len(entry["line"]) > 140:
        print(f"  its line is {len(entry['line'])} characters: the build accepts 140 at most")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list")
    e = sub.add_parser("encode")
    e.add_argument("ids", nargs="*")
    e.add_argument("--force", action="store_true")
    r = sub.add_parser("reel")
    r.add_argument("--force", action="store_true")
    a = sub.add_parser("add")
    a.add_argument("run_id")
    a.add_argument("--domain", required=True)
    a.add_argument("--id")
    a.add_argument("--rung")
    a.add_argument("--film", type=int, default=0)
    a.add_argument("--gallery", default=str(GALLERY))
    args = ap.parse_args()
    doc = load()
    {"list": cmd_list, "encode": cmd_encode, "reel": cmd_reel, "add": cmd_add}[args.cmd](doc, args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
