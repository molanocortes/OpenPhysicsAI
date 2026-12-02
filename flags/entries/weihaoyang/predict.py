#!/usr/bin/env python3
"""Keep G20's conduction width and extend its depth with laser energy coupling."""

import json
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[3]
ENTRY = Path(__file__).resolve().parent
WORK = ROOT / 'build' / 'flags' / 'weihaoyang'
REFERENCE = ROOT / 'flags' / 'metal-printing' / 'reference_materials.json'
BASE_ABSORPTIVITY = 0.3085
CELL_METRES = 5e-6

sys.path.insert(0, str(ROOT / 'tools'))
import g20_melt as melt  # noqa: E402


def compile_solvers():
    WORK.mkdir(parents=True, exist_ok=True)
    subprocess.run(['make', '-s', 'build/g20melt'], cwd=ROOT, check=True)
    executable = WORK / 'keyhole_scale'
    subprocess.run([os.environ.get('CC', 'cc'), '-std=c17', '-O2', '-Wall', '-Wextra',
                    '-Werror', str(ENTRY / 'keyhole_scale.c'), '-lm', '-o', str(executable)], check=True)
    return executable


def predict_case(case, metal, executable):
    data = case['inputs']
    case_id = case['case']
    temperature = round(data['plate_temperature_c'] + 273.15, 2)
    power = data['laser_power_w']
    speed_mm_s = data['scan_speed_mm_per_s']
    diameter_um = data['spot_d4sigma_diameter_um']
    track = {'id': case_id, 'dataset': case_id, 'laser_power_W': power,
             'scan_speed_mm_per_s': speed_mm_s, 'spot': {'D4sigma_diameter_um': diameter_um}}
    melt.T0[case_id] = temperature
    surface = melt.solve(track, metal, BASE_ABSORPTIVITY, CELL_METRES)

    hot_specific_heat = metal['specific_heat_solid_j_kgk']
    sensible_enthalpy = metal['density_kg_m3'] * hot_specific_heat * (metal['liquidus_k'] - temperature)
    physical_inputs = [str(x) for x in (power, speed_mm_s * 1e-3, diameter_um * 0.5e-6, sensible_enthalpy)]
    depth_text = subprocess.check_output([str(executable), *physical_inputs], text=True)
    keyhole_depth = float(depth_text)
    return {'width': surface['width_m'] * 1e6,
            'depth': max(surface['depth_m'], keyhole_depth) * 1e6}


def main():
    executable = compile_solvers()
    melt.RUNS = WORK / 'runs'
    materials = json.loads(REFERENCE.read_text(encoding='utf-8'))['materials']
    cases = json.loads(os.environ['FLAG_CASES'])
    predictions = {}
    for case in cases:
        metal = materials[case['inputs']['alloy']]
        predictions[case['case']] = predict_case(case, metal, executable)
    print(json.dumps(predictions, allow_nan=False))


if __name__ == '__main__':
    main()
