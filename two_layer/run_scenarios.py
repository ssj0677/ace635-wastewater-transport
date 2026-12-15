"""Recalculate only the seven discharge scenarios used in report Figures 5 and 6.

python -m two_layer.run_scenarios --case Q_10000
python -m two_layer.run_scenarios --all
Outputs go to a new directory; archived reference arrays are never overwritten.
"""
import argparse
from dataclasses import replace
from datetime import datetime
import json
from pathlib import Path
import numpy as np
from .model import Config, run, save_result

ROOT = Path(__file__).resolve().parents[1]
NAMES = ['Q_5000', 'Q_10000', 'Q_20000', 'K_0.1', 'K_1',
         'continuous_equal_load', 'pulse_equal_load']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--case', choices=NAMES)
    choice.add_argument('--all', action='store_true')
    args = parser.parse_args()
    output = ROOT / 'outputs' / ('two_layer_' + datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    for name in NAMES if args.all else [args.case]:
        source = ROOT / 'reference_data/two_layer' / name
        config = Config(**json.loads((source / 'config.json').read_text(encoding='utf-8')))
        result = run(config)
        save_result(result, output / name)
        with np.load(source / 'fields.npz') as reference:
            differences = {key: float(np.max(np.abs(result[key] - reference[key])))
                           for key in ['times', 'h', 'u', 'C', 'x_m', 'x_face_m']}
        comparison = {'case': name, 'maximum_absolute_differences': differences,
                      'matches_reference': all(value < 1e-10 for value in differences.values())}
        (output / name / 'reference_comparison.json').write_text(json.dumps(comparison, indent=2))
        print(json.dumps(comparison), flush=True)
        if not comparison['matches_reference']:
            raise RuntimeError('New calculation differs from archived arrays; inspect comparison.')
    print(output)


if __name__ == '__main__':
    main()
