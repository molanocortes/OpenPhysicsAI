#!/usr/bin/env python3
"""Reference rocket-problem results from NASA CEA 3.3.4 for tools/thermotest.c (G19 step 1).

The file in the repository was then compacted (product lists once per propellant in "product_sets", mole fractions
below 1e-7 dropped, 12 significant digits); see the "note" field. Run with a Python that has NASA's `cea` package (Apache-2.0, https://github.com/nasa/cea), for example
    uv venv --python 3.12 .venv-cea && uv pip install --python .venv-cea/bin/python cea==3.3.4 numpy
    .venv-cea/bin/python tools/propulsion/cea_reference.py THERMO.INP > validation/propulsion/cea_reference.json
CEA is only the independent check; the lab's solver is src/lab/propulsion/thermo.c.

The product list given to CEA is the one the lab's solver uses: every gas species of thermo.inp's product section made
of the propellants' elements (parsed here by the same rule as tools/propulsion/nasa_data_extract.py). Each case is also
run with CEA's default products (condensed species included) and the difference in c* is recorded, so that a case in
which CEA forms soot or liquid water would show.
"""
import json
import sys

import numpy as np
import cea

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from nasa_data_extract import parse_thermo  # noqa: E402

PROPELLANTS = [
    # (label, fuel components [(name, mass fraction, T)], oxidiser, T_ox, O/F ratios)
    ("lox_ethanol", [("C2H5OH(L)", 1.0, 298.15)], "O2(L)", 90.17, [1.0, 1.3, 1.6, 1.9, 2.2]),
    ("lox_ethanol75", [("C2H5OH(L)", 0.75, 298.15), ("H2O(L)", 0.25, 298.15)], "O2(L)", 90.17, [0.9, 1.1, 1.3, 1.5, 1.7]),
    ("lox_methane", [("CH4(L)", 1.0, 111.643)], "O2(L)", 90.17, [2.6, 3.0, 3.4, 3.8, 4.2]),
    ("lox_rp1", [("RP-1", 1.0, 298.15)], "O2(L)", 90.17, [2.0, 2.3, 2.6, 2.9, 3.2]),
    ("lox_hydrogen", [("H2(L)", 1.0, 20.27)], "O2(L)", 90.17, [4.0, 5.0, 6.0, 7.0, 8.0]),
]
PRESSURES_BAR = [5.0, 20.0, 50.0]
AREA_RATIOS = [4.0, 10.0, 40.0]


def gas_products(species, elements):
    out = []
    for s in species:
        els = [e for e, _ in s["formula"]]
        if s["section"] == "products" and s["phase"] == 0 and s["intervals"] and els and all(e in elements for e in els):
            out.append(s["name"])
    return out


def run(names, temps, weights, pc_bar, products, frozen):
    reac = cea.Mixture(names)
    prod = cea.Mixture(products) if products else cea.Mixture(names, products_from_reactants=True)
    # CEA 3.3.4 does not converge frozen expansions with transport switched on, so transport comes from the
    # shifting-equilibrium runs only
    solver = cea.RocketSolver(prod, reactants=reac, transport=not frozen)
    sol = cea.RocketSolution(solver)
    hc = reac.calc_property(cea.ENTHALPY, weights, np.array(temps)) / cea.R
    kw = dict(supar=AREA_RATIOS, iac=True, hc=hc)
    if frozen:
        kw["n_frz"] = 1  # composition frozen at the chamber
    solver.solve(sol, weights, pc_bar, **kw)
    return sol


def pts(sol):
    keys = ["T", "P", "density", "enthalpy", "entropy", "M", "MW", "cp_eq", "cp_fr", "gamma_s", "sonic_velocity",
            "Mach", "ae_at", "c_star", "coefficient_of_thrust", "Isp", "Isp_vacuum", "viscosity", "conductivity_fr",
            "Pr_fr"]
    out = {}
    for k in keys:
        try:
            out[k] = [float(v) for v in getattr(sol, k)]
        except Exception as exc:  # a property this CEA build does not expose
            out[k] = str(exc)
    out["mole_fractions"] = {sp: [float(v) for v in x] for sp, x in sol.mole_fractions.items()}
    out["num_pts"] = int(sol.num_pts)
    return out


def main():
    species = parse_thermo(open(sys.argv[1], "rb").read().decode("latin-1"))
    by_name = {s["name"]: s for s in species}
    cases = []
    for label, fuels, ox, tox, ofs in PROPELLANTS:
        names = [f[0] for f in fuels] + [ox]
        temps = [f[2] for f in fuels] + [tox]
        elements = set()
        for n in names:
            elements |= {e for e, _ in by_name[n]["formula"]}
        products = gas_products(species, elements)
        for of in ofs:
            wf = 1.0 / (1.0 + of)
            weights = np.array([f[1] * wf for f in fuels] + [of * wf])
            for pc in PRESSURES_BAR:
                for frozen in (False, True):
                    sol = run(names, temps, weights, pc, products, frozen)
                    entry = {"label": label, "of": of, "pc_bar": pc, "frozen": frozen,
                             "reactants": [{"name": n, "mass_fraction": float(w), "T": t}
                                           for n, w, t in zip(names, weights, temps)],
                             "products": products, "converged": bool(sol.converged), "points": pts(sol)}
                    if not frozen:
                        full = run(names, temps, weights, pc, None, False)
                        entry["cstar_default_products"] = float(full.c_star[1])
                    cases.append(entry)
                    print(f"{label} of={of} pc={pc} frozen={frozen}", file=sys.stderr)
    json.dump({"generator": "tools/propulsion/cea_reference.py", "cea_version": cea.__version__,
               "points_note": "chamber, throat, then the supersonic area ratios", "area_ratios": AREA_RATIOS, "cases": cases},
              sys.stdout, indent=1)


if __name__ == "__main__":
    main()
