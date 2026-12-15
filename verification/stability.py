"""같은 Co에서 FTCS·FTBS·BE·CN의 안정성과 오차 비교."""

import json
from pathlib import Path

import numpy as np
from scipy.special import erf

from .transport_1d import build_fvm_matrices, make_implicit_stepper, relative_l2_percent


def gaussian_cell_averages(
    positions, spacing, time, velocity=1.0, center=100.0, sigma=6.0
):
    """처음의 매끄러운 봉우리를 velocity*time만큼 옮긴 정확한 셀 평균."""
    moved_center = center + velocity * time
    right = (positions + spacing / 2 - moved_center) / (np.sqrt(2) * sigma)
    left = (positions - spacing / 2 - moved_center) / (np.sqrt(2) * sigma)
    return sigma * np.sqrt(np.pi / 2) / spacing * (erf(right) - erf(left))


def calculate_stability():
    cell_count = 400
    domain_length = 400.0
    velocity = 1.0
    spacing = domain_length / cell_count
    time_step = 0.8
    end_time = 60.0
    step_count = round(end_time / time_step)
    positions = (np.arange(cell_count) + 0.5) * spacing
    courant = velocity * time_step / spacing

    initial = gaussian_cell_averages(positions, spacing, 0)
    reference = gaussian_cell_averages(positions, spacing, end_time)
    # 모든 방법에 똑같이 주는 10^-8 크기 오차. 불안정한 방법의 증폭을 관찰합니다.
    perturbation = 1e-8 * np.sin(2 * np.pi * np.arange(cell_count) / 4)
    curves = {"x": positions, "initial": initial, "exact": reference}
    results = []

    for method in ["FTCS", "FTBS", "BE-upwind", "CN-centered"]:
        concentration = initial + perturbation
        if method in ["BE-upwind", "CN-centered"]:
            spatial_scheme = "upwind" if method == "BE-upwind" else "centered"
            time_method = "BE" if method == "BE-upwind" else "CN"
            mass, transport = build_fvm_matrices(
                cell_count, spacing, velocity, 0.0, spatial_scheme
            )
            solver, current_matrix = make_implicit_stepper(
                mass, transport, time_step, time_method
            )

        for step in range(step_count):
            if method == "FTCS":
                # 왼쪽·오른쪽의 현재 값으로 모든 셀의 다음 값을 계산합니다.
                left = np.roll(concentration, 1)
                right = np.roll(concentration, -1)
                next_concentration = concentration - courant / 2 * (right - left)
            elif method == "FTBS":
                left = np.roll(concentration, 1)
                next_concentration = concentration - courant * (concentration - left)
            else:
                next_concentration = solver.solve(current_matrix @ concentration)
            concentration = next_concentration

        curves[method] = concentration
        results.append(
            {
                "method": method,
                "Courant": courant,
                "spacing_m": spacing,
                "time_step_s": time_step,
                "L2_percent": relative_l2_percent(concentration, reference),
                "minimum": float(concentration.min()),
                "peak": float(concentration.max()),
                "relative_mass_change": float(
                    (concentration.sum() - initial.sum()) / initial.sum()
                ),
            }
        )
    return results, curves


def run(output_directory):
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=False)
    results, curves = calculate_stability()
    (output_directory / "stability_results.json").write_text(
        json.dumps(results, indent=2), encoding="utf-8"
    )
    np.savez_compressed(output_directory / "stability_curves.npz", **curves)
    return results
