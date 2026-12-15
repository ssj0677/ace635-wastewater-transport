"""추적자 저장량, 평균 위치, 바닥 부근 비율과 보존 오차 계산."""

import json
from pathlib import Path
import re

import numpy as np

from .build_case import fingerprint_inputs
from .read_fields import (
    read_geometry,
    read_history,
    read_scalar,
    read_vector,
    saved_times,
)


def calculate_metrics(x, z, cell_volume, concentration, velocity):
    """셀 부피로 가중한 추적자 지표 계산."""
    tracer_amount_in_cell = concentration * cell_volume
    total_tracer = sum(tracer_amount_in_cell)
    if total_tracer == 0:
        mean_x = mean_z = near_bed = 0.0
    else:
        mean_x = np.dot(x, tracer_amount_in_cell) / total_tracer
        mean_z = np.dot(z, tracer_amount_in_cell) / total_tracer
        near_bed = sum(tracer_amount_in_cell[z < 0.5]) / total_tracer
    return {
        "inventory": float(total_tracer),
        "xcentroid": float(mean_x),
        "zcentroid": float(mean_z),
        # 분율을 저장합니다. 슬라이드의 %는 여기에 100을 곱한 값입니다.
        "nearbed_fraction": float(near_bed),
        "peak": float(concentration.max()),
        "umin": float(velocity[:, 0].min()),
        "umax": float(velocity[:, 0].max()),
        "speedmax": float(np.linalg.norm(velocity, axis=1).max()),
        "x10plus_fraction": (
            float(sum(tracer_amount_in_cell[x >= 10]) / total_tracer)
            if total_tracer
            else 0.0
        ),
    }


def metrics_from_saved_arrays(fields_path):
    """저장된 계산장의 최종 지표 계산."""
    with np.load(fields_path) as fields:
        return calculate_metrics(
            fields["x"], fields["z"], fields["vol"], fields["C"][-1], fields["U"][-1]
        )


def audit_case(case_directory, output_directory=None):
    """유입·유출과 저장량 변화 대조."""
    case_directory = Path(case_directory)
    output_directory = (
        Path(output_directory) if output_directory else case_directory / "analysis"
    )
    output_directory.mkdir(parents=True, exist_ok=True)
    metadata = json.loads(
        (case_directory / "metadata.json").read_text(encoding="utf-8")
    )
    x, z, volume = read_geometry(case_directory)
    cell_count = len(x)
    diffusion = metadata["wind_study"]["tracer_diffusivity_m2_s"]

    stored = read_history(case_directory, "budgetInventory", "volFieldValue.dat")
    time = stored[:, 0]
    time_steps = np.diff(np.r_[0.0, time])
    boundary_fluxes = {}

    for patch in ["inlet", "outlet", "port", "bottom", "top"]:
        advection = read_history(
            case_directory, "budgetAdv_" + patch, "surfaceFieldValue.dat"
        )
        gradient = read_history(
            case_directory, "budgetMol_" + patch, "surfaceFieldValue.dat"
        )
        water = read_history(
            case_directory, "budgetFlow_" + patch, "surfaceFieldValue.dat"
        )
        if not all(
            np.array_equal(table[:, 0], time) for table in [advection, gradient, water]
        ):
            raise ValueError("경계 기록들의 시각이 서로 다릅니다.")
        # 경계 바깥쪽이 양수입니다. 확산 유출량은 -D grad(C)라서 음수를 곱합니다.
        boundary_fluxes[patch] = np.c_[
            advection[:, 1], -diffusion * gradient[:, 1], water[:, 1]
        ]

    total_outward_tracer = sum(
        table[:, 0] + table[:, 1] for table in boundary_fluxes.values()
    )
    total_outward_water = sum(table[:, 2] for table in boundary_fluxes.values())
    cumulative_tracer_input = np.cumsum(
        time_steps
        * sum(
            np.maximum(-table[:, 0] - table[:, 1], 0)
            for table in boundary_fluxes.values()
        )
    )
    cumulative_water_input = np.cumsum(
        time_steps
        * sum(np.maximum(-table[:, 2], 0) for table in boundary_fluxes.values())
    )

    # 초기 추적자는 0이고, 물의 초기 저장량은 계산 영역의 부피입니다.
    tracer_residual = stored[:, 1] + np.cumsum(time_steps * total_outward_tracer)
    water_residual = (
        stored[:, 2] - sum(volume) + np.cumsum(time_steps * total_outward_water)
    )
    tracer_relative = abs(tracer_residual) / np.maximum(cumulative_tracer_input, 1e-30)
    water_relative = abs(water_residual) / np.maximum(cumulative_water_input, 1e-30)
    expected_source = metadata["boundary"]["discharge_m2_s"]
    source_flux = boundary_fluxes["port"][:, 0] + boundary_fluxes["port"][:, 1]
    source_error = float(np.max(abs(source_flux + expected_source)) / expected_source)

    times = saved_times(case_directory)
    concentration = np.asarray(
        [read_scalar(case_directory, t, "C", cell_count) for t in times]
    )
    velocity = np.asarray(
        [read_vector(case_directory, t, "U", cell_count) for t in times]
    )
    if float(np.dot(volume, concentration[0])) != 0:
        raise ValueError("이 보존 검사는 초기 추적자 0인 발표 모델에 맞춰져 있습니다.")
    metric_history = []
    for t, c, u in zip(times, concentration, velocity):
        metric_history.append({"t": float(t), **calculate_metrics(x, z, volume, c, u)})

    log = (case_directory / "log.solver").read_text(encoding="utf-8", errors="replace")
    logged_time = np.asarray(
        [float(v) for v in re.findall(r"^Time = (\S+)", log, re.MULTILINE)]
    )
    complete_records = len(logged_time) == len(time) and np.allclose(
        logged_time, time, rtol=1e-10, atol=1e-10
    )
    end_reached = abs(time[-1] - metadata["end_run"]) < 1e-7 and bool(
        re.search(r"^End\s*$", log, re.MULTILINE)
    )
    inputs_unchanged = fingerprint_inputs(case_directory) == metadata["input_sha256"]
    courant_numbers = [
        float(v) for v in re.findall(r"Courant Number mean: \S+ max: (\S+)", log)
    ]

    audit = {
        "name": case_directory.name,
        "wind": metadata["wind_study"]["wind_m_s"],
        "cells": cell_count,
        "end_s": float(time[-1]),
        "steps": len(time),
        "all_solver_steps_logged": bool(complete_records),
        "end_reached": bool(end_reached),
        "inputs_unchanged": bool(inputs_unchanged),
        "max_tracer_relative_residual": float(tracer_relative.max()),
        "max_fluid_relative_residual": float(water_relative.max()),
        "source_flux_relative_error": source_error,
        "Cmin": float(concentration.min()),
        "Cmax": float(concentration.max()),
        "max_Courant": max(courant_numbers),
        "history": metric_history,
        "final": metric_history[-1],
        "actual_boundary_cumulative_input": float(cumulative_tracer_input[-1]),
    }
    audit["budget_passed"] = bool(
        complete_records
        and end_reached
        and inputs_unchanged
        and tracer_relative.max() < 1e-3
        and water_relative.max() < 1e-3
        and source_error < 1e-8
    )
    (output_directory / (case_directory.name + "_audit.json")).write_text(
        json.dumps(audit, indent=2), encoding="utf-8"
    )
    np.savez_compressed(
        output_directory / (case_directory.name + "_fields.npz"),
        x=x,
        z=z,
        vol=volume,
        t=np.asarray([float(t) for t in times]),
        C=concentration,
        U=velocity,
    )
    return audit
