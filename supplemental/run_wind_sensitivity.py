"""Generate/run the one-factor-at-a-time wind checks used in report Table 5.

--prepare-only writes fresh inputs without running OpenFOAM. The space test
changes both horizontal and vertical resolution; dt and iterations stay fixed.
These are sensitivity checks, not a formal 2-D convergence-order estimate.
"""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from openfoam.build_case import WindProblem, prepare_case, fingerprint_inputs
from openfoam.runtime import default_case_parent, run_case
from openfoam.analyze import audit_case


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-only',action='store_true')
    args=parser.parse_args()
    # Every comparison uses the same +6 m/s wind and 600 s end time.
    cases=[('baseline',4,.25,12),('coarse_grid',2,.25,12),
           ('larger_dt_limit',4,.5,12),('fewer_iterations',4,.25,2)]
    for label,refinement,max_dt,iterations in cases:
        problem=replace(WindProblem(),refinement=refinement,maximum_time_step_s=max_dt)
        case=prepare_case(default_case_parent(),wind_speed=6,problem=problem)
        path=case/'system/fvSolution'
        text,count=re.subn(r'nOuterCorrectors\s+12\s*;',f'nOuterCorrectors {iterations};',path.read_text(),count=1)
        if count!=1:raise ValueError('Expected the reference PIMPLE setting.')
        path.write_text(text,encoding='utf-8')
        meta=json.loads((case/'metadata.json').read_text())
        meta['sensitivity_case']=label
        meta['numerics']=f'PIMPLE outer iterations {iterations}; otherwise reference settings'
        meta['input_sha256']=fingerprint_inputs(case)
        (case/'metadata.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
        print(label,case,flush=True)
        if not args.prepare_only:
            run_case(case);audit_case(case)


if __name__=='__main__':main()
