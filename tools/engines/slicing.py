#!/usr/bin/env python3
"""slicing.py - a slicer as an engine of OpenPhysicsAI (GOALS.md G26 step 1): an STL and a typed print profile in,
G-code out, read back by tools/gcode_read.py, one JSON record on stdout.

    python3 tools/engines/slicing.py slice PART.stl OUT_DIR [--profile '{"layer_height_mm": 0.2, ...}'] [--engine prusaslicer]

The slicer runs as a separate program, unmodified (AGPL-3.0; never linked into the lab). Every profile key carries its
unit; a key the adapter does not know is refused rather than ignored, and every value the slicer chose itself is listed
as assumed (its own default), with the value it used, read back from the G-code's embedded settings.
"""
import json, struct, subprocess, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import engines  # noqa: E402
from gcode_read import read as gcode_read  # noqa: E402

# typed profile key -> (PrusaSlicer option, its name in the G-code's embedded settings, unit converter)
KEYS = {
    "layer_height_mm": ("--layer-height", "layer_height", str),
    "first_layer_height_mm": ("--first-layer-height", "first_layer_height", str),
    "nozzle_diameter_mm": ("--nozzle-diameter", "nozzle_diameter", str),
    "filament_diameter_mm": ("--filament-diameter", "filament_diameter", str),
    "nozzle_temperature_c": ("--temperature", "temperature", lambda v: str(int(round(v)))),
    "first_layer_nozzle_temperature_c": ("--first-layer-temperature", "first_layer_temperature", lambda v: str(int(round(v)))),
    "bed_temperature_c": ("--bed-temperature", "bed_temperature", lambda v: str(int(round(v)))),
    "first_layer_bed_temperature_c": ("--first-layer-bed-temperature", "first_layer_bed_temperature", lambda v: str(int(round(v)))),
    "fill_density_percent": ("--fill-density", "fill_density", lambda v: "%g%%" % v),
    "fill_pattern": ("--fill-pattern", "fill_pattern", str),
    "perimeters": ("--perimeters", "perimeters", lambda v: str(int(v))),
    "top_solid_layers": ("--top-solid-layers", "top_solid_layers", lambda v: str(int(v))),
    "bottom_solid_layers": ("--bottom-solid-layers", "bottom_solid_layers", lambda v: str(int(v))),
    "supports": ("--support-material", "support_material", None),
    "support_threshold_angle_deg": ("--support-material-threshold", "support_material_threshold", lambda v: str(int(round(v)))),
    "brim_width_mm": ("--brim-width", "brim_width", str),
    "extrusion_multiplier": ("--extrusion-multiplier", "extrusion_multiplier", str),
    "center_mm": ("--center", None, lambda v: "%g,%g" % (v[0], v[1])),
}
# a value read back from the G-code for each key, so that what was assumed is stated with what it was
READBACK = ["layer_height", "first_layer_height", "nozzle_diameter", "filament_diameter", "temperature", "first_layer_temperature",
            "bed_temperature", "first_layer_bed_temperature", "fill_density", "fill_pattern", "perimeters", "top_solid_layers",
            "bottom_solid_layers", "support_material", "support_material_threshold", "brim_width", "extrusion_multiplier",
            "filament_type", "infill_overlap"]


def box_stl(path, a, origin=(0.0, 0.0, 0.0)):
    """a closed cube of side a (mm) as a binary STL"""
    o = origin
    v = [(o[0] + x * a, o[1] + y * a, o[2] + z * a) for z in (0, 1) for y in (0, 1) for x in (0, 1)]
    F = [(0, 2, 3), (0, 3, 1), (4, 5, 7), (4, 7, 6), (0, 1, 5), (0, 5, 4), (2, 6, 7), (2, 7, 3), (0, 4, 6), (0, 6, 2), (1, 3, 7), (1, 7, 5)]
    with open(path, "wb") as f:
        f.write(b"OpenPhysicsAI cube".ljust(80, b" ") + struct.pack("<I", len(F)))
        for t in F:
            f.write(struct.pack("<3f", 0, 0, 0))
            for i in t:
                f.write(struct.pack("<3f", *v[i]))
            f.write(b"\0\0")


def embedded_settings(gcode):
    """PrusaSlicer writes its whole configuration as '; key = value' lines at the end of the file"""
    out = {}
    with open(gcode, errors="replace") as f:
        f.seek(0, 2)
        f.seek(max(0, f.tell() - 400000))
        for ln in f:
            if ln.startswith("; ") and " = " in ln:
                k, v = ln[2:].rstrip("\n").split(" = ", 1)
                out[k.strip()] = v.strip()
    return out


def slice_stl(engine, stl, out_gcode, profile=None):
    """slice; returns the G-code's path (raises with the slicer's own message on failure)"""
    rec = slice_record(engine, stl, out_gcode, profile or {})
    if not rec["ok"]:
        raise RuntimeError(rec["error"]["message"])
    return Path(rec["gcode"])


def slice_record(engine, stl, out_gcode, profile):
    unknown = sorted(set(profile) - set(KEYS))
    if unknown:
        return {"ok": False, "error": {"code": "INVALID_PARAMS", "message": "unknown profile keys %s; known: %s" % (unknown, sorted(KEYS))}}
    if engine != "prusaslicer":
        return {"ok": False, "error": {"code": "UNSUPPORTED", "message": "only prusaslicer drives slicing so far (G26 step 1)"}}
    exe = engines.where(engine)
    if not exe:
        return {"ok": False, "error": {"code": "UNAVAILABLE", "message": "PrusaSlicer is not installed on this Mac",
                                       "hint": "python3 tools/engines/engines.py install prusaslicer"}}
    args = [str(exe), "--export-gcode", "--output", str(out_gcode)]
    for k, v in profile.items():
        opt, _, conv = KEYS[k]
        if conv is None:
            if v:
                args.append(opt)
        else:
            args += [opt, conv(v)]
    # a dense fill needs a pattern made for it: the slicer refuses its default (gyroid) at 100 %; say so, do not hide it
    notes = []
    # a temperature given once holds for the first layer too: the slicer would otherwise keep its own first-layer value
    for k, first in (("nozzle_temperature_c", "first_layer_nozzle_temperature_c"), ("bed_temperature_c", "first_layer_bed_temperature_c")):
        if k in profile and first not in profile:
            args += [KEYS[first][0], KEYS[first][2](profile[k])]
            notes.append("%s set to %s, the given %s" % (first, profile[k], k))
    if profile.get("fill_density_percent", 0) >= 100 and "fill_pattern" not in profile:
        args += ["--fill-pattern", "rectilinear"]
        notes.append("fill_pattern set to rectilinear: the slicer refuses its default pattern at 100 % density")
    args.append(str(stl))
    t0 = time.time()
    r = subprocess.run(args, capture_output=True, text=True, timeout=1800)
    secs = time.time() - t0
    if r.returncode or not Path(out_gcode).exists():
        msg = "\n".join(l for l in (r.stdout + r.stderr).splitlines() if "rror" in l) or (r.stdout + r.stderr)[-600:]
        return {"ok": False, "error": {"code": "ENGINE_FAILED", "message": "PrusaSlicer: " + msg.strip()}}
    emb = embedded_settings(out_gcode)
    given = {k: v for k, v in profile.items()}
    assumed = {}
    for key in READBACK:
        typed = next((t for t, (_, name, _) in KEYS.items() if name == key), key)
        if typed not in given and key in emb and not any(n.startswith(typed + " set to") for n in notes):
            assumed[typed] = emb[key]
    summary = gcode_read(str(out_gcode))
    return {"ok": True, "engine": "prusaslicer", "version": engines.PINS["engines"]["prusaslicer"]["version"],
            "licence": "AGPL-3.0, run unmodified as a separate program", "gcode": str(out_gcode), "seconds": round(secs, 2),
            "profile_given": given, "profile_assumed_slicer_defaults": assumed, "notes": notes, "gcode_summary": summary}


def main():
    a = sys.argv[1:]
    if len(a) < 3 or a[0] != "slice":
        sys.exit(__doc__)
    stl, out = Path(a[1]), Path(a[2])
    out.mkdir(parents=True, exist_ok=True)
    prof = json.loads(a[a.index("--profile") + 1]) if "--profile" in a else {}
    eng = a[a.index("--engine") + 1] if "--engine" in a else "prusaslicer"
    rec = slice_record(eng, stl, out / (stl.stem + ".gcode"), prof)
    print(json.dumps(rec, indent=1))
    sys.exit(0 if rec["ok"] else 1)


if __name__ == "__main__":
    main()
