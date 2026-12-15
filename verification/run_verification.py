"""격자 간격과 시간 간격을 각각 줄여 오차 계산."""

import json
from pathlib import Path
import time

import numpy as np

from .transport_1d import TransportProblem, solve_transport


def run_all(output_directory, demo=False):
    """공간·시간 검증 실행. demo는 축약 조건."""
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=False)
    rows = []
    profiles = {}
    started = time.perf_counter()

    def calculate(cell_count, time_step, method, time_method, study):
        metrics, positions, calculated, analytical = solve_transport(
            cell_count, time_step, method, time_method
        )
        metrics["study"] = study
        rows.append(metrics)
        error_key = "temporal_L2_percent" if study == "temporal" else "L2_percent"
        error_label = "시간 오차" if study == "temporal" else "전체 L2 오차"
        print(
            f"{study}: {method} / {time_method}, h={metrics['spacing_m']:g}, dt={time_step:g}, "
            f"{error_label}={metrics[error_key]:.8f}%",
            flush=True,
        )
        return metrics, positions, calculated, analytical

    if demo:
        for method in ["FVM upwind", "FVM centered", "FEM P1"]:
            record, x, c, exact = calculate(100, 1.0, method, "BE", "learning_demo")
            profiles[method] = c
            profiles["x"] = x
            profiles["exact"] = exact
        adequacy = None
    else:
        # 공간만 변경: h=4,2,1,0.5 m이고 dt=0.001 s는 모두 같습니다.
        for cell_count in [100, 200, 400, 800]:
            for method in ["FVM upwind", "FVM centered", "FEM P1"]:
                record, x, c, exact = calculate(
                    cell_count, 0.001, method, "BE", "spatial"
                )
                if cell_count == 100:
                    profiles[method] = c
                    profiles["x"] = x
                    profiles["exact"] = exact

        # 시간만 변경: h=1 m인 400셀과 중앙 FVM은 모두 같습니다.
        for time_step in [10, 5, 2, 1, 0.5, 0.25]:
            for time_method in ["BE", "CN"]:
                calculate(400, time_step, "FVM centered", time_method, "temporal")

        # 공간 시험의 dt가 충분히 작은지, 최미세 격자에서 별도 확인합니다.
        fine, _, _, _ = calculate(
            800, 0.0005, "FVM centered", "BE", "time_step_adequacy"
        )
        original = next(
            r
            for r in rows
            if r["study"] == "spatial"
            and r["method"] == "FVM centered"
            and r["cell_count"] == 800
        )
        adequacy = {
            "L2_percent_dt001": original["L2_percent"],
            "L2_percent_dt0005": fine["L2_percent"],
            "relative_change_percent": 100
            * abs(fine["L2_percent"] - original["L2_percent"])
            / original["L2_percent"],
        }

    result = {
        "scope": (
            "learning demo; not slide conditions"
            if demo
            else "periodic transport verification"
        ),
        "conditions": vars(TransportProblem()),
        "rows": rows,
        "adequacy": adequacy,
        "elapsed_seconds": time.perf_counter() - started,
    }
    (output_directory / "transport_results.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8"
    )
    np.savez_compressed(output_directory / "transport_profiles.npz", **profiles)
    return result
