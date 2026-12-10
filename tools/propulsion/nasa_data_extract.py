#!/usr/bin/env python3
"""Write src/lab/propulsion/thermo_data.c from NASA Glenn's thermodynamic and transport data files.

Sources (public domain data of the US government, distributed with NASA CEA under Apache-2.0):
  thermo.inp  https://raw.githubusercontent.com/nasa/cea/main/data/thermo.inp
              McBride, Zehe and Gordon, NASA/TP-2002-211556 (the 9-coefficient form)
  trans.inp   https://raw.githubusercontent.com/nasa/cea/main/data/trans.inp
              Svehla 1995, NASA TM-4647, and the references printed on each record

Usage: python3 tools/propulsion/nasa_data_extract.py THERMO.INP TRANS.INP > src/lab/propulsion/thermo_data.c

Kept: every gas species made only of the elements C, H, O, N, Ar and He (the products a C-H-O-N propellant or air can
form), plus the reactants the propulsion scenarios name (liquids at their boiling points, RP-1, liquid ethanol, water).
The two input files' SHA-256 are written into the output so that a regenerated table can be traced to its inputs.
"""
import hashlib
import re
import sys

ELEMENTS = ("C", "H", "O", "N", "AR", "HE")
REACTANTS = ("O2(L)", "H2(L)", "CH4(L)", "C2H5OH(L)", "RP-1", "H2O(L)", "N2O", "C2H5OH", "CH4", "H2", "O2", "N2",
             "Air", "CH3OH(L)", "C3H8(L)", "Jet-A(L)", "H2O2(L)", "N2H4(L)", "NH3(L)")


def fnum(s):
    s = s.strip().replace("D", "E").replace("d", "e")
    return float(s) if s else 0.0


def parse_thermo(text):
    lines = text.splitlines()
    i = 0
    # skip the header up to the "thermo" keyword and its temperature line
    while i < len(lines) and not lines[i].lower().startswith("thermo"):
        i += 1
    i += 2
    species = []
    section = "products"
    while i < len(lines):
        line = lines[i]
        if line.startswith("END PRODUCTS"):
            section = "reactants"
            i += 1
            continue
        if line.startswith("END REACTANTS"):
            break
        if not line.strip() or line.startswith("!"):
            i += 1
            continue
        name = line[:24].split()[0]
        l2 = lines[i + 1]
        nint = int(l2[0:2])
        formula = []
        for k in range(5):
            sym = l2[10 + 8 * k:12 + 8 * k].strip()
            cnt = fnum(l2[12 + 8 * k:18 + 8 * k])
            if sym and cnt != 0.0:
                formula.append((sym.upper(), cnt))
        phase = int(l2[51]) if l2[51].strip() else 0
        mw = fnum(l2[52:65])
        hf = fnum(l2[65:80])
        rec = {"name": name, "phase": phase, "mw": mw, "hf": hf, "formula": formula, "section": section,
               "intervals": [], "tfixed": 0.0}
        i += 2
        if nint == 0:
            l3 = lines[i]
            rec["tfixed"] = fnum(l3[1:11])
            i += 1
        else:
            for _ in range(nint):
                l3, l4, l5 = lines[i], lines[i + 1], lines[i + 2]
                tlo, thi = fnum(l3[1:11]), fnum(l3[11:21])
                ncoef = int(l3[22])
                exps = [fnum(l3[23 + 5 * k:28 + 5 * k]) for k in range(8)]
                if ncoef != 7 or exps[:7] != [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]:
                    raise ValueError(f"{name}: unexpected exponent set {exps}")
                a = [fnum(l4[16 * k:16 * k + 16]) for k in range(5)]
                a += [fnum(l5[0:16]), fnum(l5[16:32])]
                b1, b2 = fnum(l5[48:64]), fnum(l5[64:80])
                rec["intervals"].append((tlo, thi, a, (b1, b2)))
                i += 3
        species.append(rec)
    return species


FLOAT = re.compile(r"[-+]?\d*\.\d+[EeDd][-+ ]?\d+")


def parse_trans(text):
    lines = text.splitlines()[1:]
    pure, binary = {}, {}
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip() or line.startswith("end") or line.startswith("END"):
            i += 1
            continue
        n1, n2 = line[0:16].strip(), line[16:32].strip()
        m = re.search(r"V(\d)C(\d)", line[32:40])
        if not m:
            i += 1
            continue
        nv, nc = int(m.group(1)), int(m.group(2))
        recs = {"V": [], "C": []}
        for k in range(nv + nc):
            l = lines[i + 1 + k]
            kind = l[1]
            nums = [float(x.replace(" ", "+").replace("D", "E")) for x in FLOAT.findall(l.replace("E ", "E+"))]
            t = l[2:].split()
            tlo, thi = float(t[0]), float(t[1])
            recs[kind].append((tlo, thi, nums[-4:]))
        if n2:
            binary[(n1, n2)] = recs["V"]
        else:
            pure[n1] = recs
        i += 1 + nv + nc
    return pure, binary


def cname(s):
    return '"' + s.replace('"', '') + '"'


def main():
    thermo_path, trans_path = sys.argv[1], sys.argv[2]
    traw, rraw = open(thermo_path, "rb").read(), open(trans_path, "rb").read()
    species = parse_thermo(traw.decode("latin-1"))
    pure, binary = parse_trans(rraw.decode("latin-1"))
    keep = []
    for s in species:
        els = [e for e, _ in s["formula"]]
        if s["section"] == "products" and s["phase"] == 0 and els and all(e in ELEMENTS for e in els):
            keep.append(s)
        elif s["name"] in REACTANTS and s not in keep:
            keep.append(s)
    names = {s["name"] for s in keep}
    out = sys.stdout
    out.write("/* thermo_data.c - generated by tools/propulsion/nasa_data_extract.py; do not edit by hand.\n")
    out.write(" * NASA Glenn thermodynamic coefficients (9-coefficient form, McBride, Zehe and Gordon, NASA/TP-2002-211556)\n")
    out.write(" * and transport fits (Svehla, NASA TM-4647, and the references of each record), as distributed with NASA CEA\n")
    out.write(" * 3.3.4 (https://github.com/nasa/cea, Apache-2.0; the data are works of the US government).\n")
    out.write(f" * thermo.inp sha256 {hashlib.sha256(traw).hexdigest()}\n")
    out.write(f" * trans.inp  sha256 {hashlib.sha256(rraw).hexdigest()} */\n")
    out.write('#include "thermo_data.h"\n\n')
    out.write("const ThSpeciesData th_species_data[] = {\n")
    for s in keep:
        f = s["formula"] + [("", 0.0)] * (5 - len(s["formula"]))
        els = ", ".join(cname(e) for e, _ in f)
        cnts = ", ".join(repr(c) for _, c in f)
        out.write(f"  {{{cname(s['name'])}, {1 if s['section'] == 'reactants' else 0}, {s['phase']}, {s['mw']!r}, {s['hf']!r}, "
                  f"{s['tfixed']!r}, {{{els}}}, {{{cnts}}}, {len(s['intervals'])}, {{")
        ivs = []
        for tlo, thi, a, b in s["intervals"]:
            ivs.append("{" + f"{tlo!r}, {thi!r}, {{" + ", ".join(repr(x) for x in a) + "}, {" + f"{b[0]!r}, {b[1]!r}" + "}}")
        out.write(", ".join(ivs) if ivs else "{0}")
        out.write("}},\n")
    out.write("};\n")
    out.write(f"const int th_species_data_count = {len(keep)};\n\n")
    out.write("const ThTransportData th_transport_data[] = {\n")
    ntr = 0
    for n, recs in pure.items():
        if n not in names:
            continue
        def fits(lst):
            items = ["{" + f"{lo!r}, {hi!r}, {{" + ", ".join(repr(x) for x in c) + "}}" for lo, hi, c in lst[:3]]
            return "{" + (", ".join(items) if items else "{0}") + "}"
        out.write(f"  {{{cname(n)}, \"\", {len(recs['V'][:3])}, {fits(recs['V'])}, {len(recs['C'][:3])}, {fits(recs['C'])}}},\n")
        ntr += 1
    for (n1, n2), lst in binary.items():
        if n1 not in names or n2 not in names:
            continue
        items = ["{" + f"{lo!r}, {hi!r}, {{" + ", ".join(repr(x) for x in c) + "}}" for lo, hi, c in lst[:3]]
        out.write(f"  {{{cname(n1)}, {cname(n2)}, {len(lst[:3])}, {{{', '.join(items)}}}, 0, {{{{0}}}}}},\n")
        ntr += 1
    out.write("};\n")
    out.write(f"const int th_transport_data_count = {ntr};\n")
    print(f"species {len(keep)}, transport records {ntr}", file=sys.stderr)


if __name__ == "__main__":
    main()
