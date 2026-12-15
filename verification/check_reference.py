"""재계산 결과·OpenFOAM 입력을 기준 데이터와 대조."""

from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re

import numpy as np

from verification.run_verification import run_all
from verification.stability import calculate_stability
from openfoam.analyze import metrics_from_saved_arrays
from openfoam.build_case import prepare_case

ROOT = Path(__file__).resolve().parents[1]


def normalized_input(text):
    """주석·공백·600/600.0 같은 표기 차이를 제외하고 입력 내용을 비교."""
    text = re.sub(r"/\*.*?\*/|//[^\n]*", "", text, flags=re.DOTALL)
    pattern = r"(?<![\w.])[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?(?![\w.])"
    text = re.sub(
        pattern, lambda match: format(Decimal(match[0]).normalize(), "f"), text
    )
    return re.sub(r"\s+", "", text)


def check(output_directory, full=False):
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=False)
    report = {"full_transport_recalculated": full}

    # 1. 안정성 시험의 네 배열과 오차를 원본 결과에 대조합니다.
    results, curves = calculate_stability()
    expected_rows = json.loads(
        (ROOT / "reference_data/stability/expected_results.json").read_text()
    )
    with np.load(ROOT / "reference_data/stability/curves.npz") as expected_curves:
        max_difference = 0.0
        for result in results:
            method = result["method"]
            difference = float(np.max(abs(curves[method] - expected_curves[method])))
            max_difference = max(max_difference, difference)
            if not np.allclose(
                curves[method], expected_curves[method], rtol=1e-9, atol=1e-9
            ):
                raise AssertionError(f"안정성 농도 배열이 달라졌습니다: {method}")
            expected = next(row for row in expected_rows if row["method"] == method)
            if not np.isclose(
                result["L2_percent"],
                expected["relative_L2_percent"],
                rtol=1e-9,
                atol=1e-9,
            ):
                raise AssertionError(f"안정성 오차가 달라졌습니다: {method}")
    report["stability_methods_checked"] = 4
    report["stability_max_array_difference"] = max_difference

    # 2. 실제 방류 결과 NPZ에서 지표를 다시 계산하고 기존 감사 JSON과 비교합니다.
    wind_rows = []
    for name in ["wind0_r4_dt025", "windp6_r4_dt025", "windm6_r4_dt025"]:
        saved = ROOT / "reference_data/wind" / (name + "_fields.npz")
        expected = json.loads((saved.parent / (name + "_audit.json")).read_text())
        calculated = metrics_from_saved_arrays(saved)
        differences = {
            key: abs(calculated[key] - expected["final"][key]) for key in calculated
        }
        if max(differences.values()) > 1e-10:
            raise AssertionError(f"바람 후처리 지표가 달라졌습니다: {name}")
        wind_rows.append(
            {"name": name, "max_metric_difference": max(differences.values())}
        )
    report["wind_metrics"] = wind_rows

    # 3. 새 입력 생성기가 발표 당시 설정을 동일하게 만드는지 확인합니다.
    # 이 검사는 솔버를 실행하지 않으며, 저장된 과거 케이스도 수정하지 않습니다.
    input_rows = []
    for wind, reference_name in [
        (0, "wind0_r4_dt025"),
        (6, "windp6_r4_dt025"),
        (-6, "windm6_r4_dt025"),
    ]:
        case = prepare_case(
            output_directory / "generated_input_checks", wind_speed=wind
        )
        expected = json.loads(
            (
                ROOT / "reference_data/expected_inputs" / (reference_name + ".json")
            ).read_text()
        )
        for relative_path, digest in expected.items():
            text = (case / relative_path).read_text(encoding="utf-8")
            actual = hashlib.sha256(normalized_input(text).encode()).hexdigest()
            if actual != digest:
                raise AssertionError(
                    f"OpenFOAM 입력이 달라졌습니다: wind={wind}, {relative_path}"
                )
        input_rows.append({"wind": wind, "files_checked": len(expected)})
    report["OpenFOAM_input_checks"] = input_rows

    # 4. --full: 본문의 25개 실제 Python 계산을 모두 다시 수행합니다.
    if full:
        new = run_all(output_directory / "transport_recalculation")
        expected = json.loads(
            (ROOT / "reference_data/transport/expected_results.json").read_text()
        )
        largest_difference = 0.0
        for row in new["rows"]:
            original = next(
                old
                for old in expected["rows"]
                if old["method"] == row["method"]
                and old["N"] == row["cell_count"]
                and old["dt"] == row["time_step_s"]
                and old["time"] == row["time_method"]
            )
            for new_key, original_key in [
                ("L2_percent", "L2_pct"),
                ("temporal_L2_percent", "temporal_L2_pct"),
                ("spatial_reference_L2_percent", "semi_L2_pct"),
            ]:
                difference = abs(row[new_key] - original[original_key])
                largest_difference = max(largest_difference, difference)
                if difference > 1e-8 * max(1.0, abs(original[original_key])):
                    raise AssertionError(f"수송 결과가 달라졌습니다: {row}, {new_key}")
        with np.load(ROOT / "reference_data/transport/profiles.npz") as old_profiles:
            with np.load(
                output_directory / "transport_recalculation/transport_profiles.npz"
            ) as new_profiles:
                for key in ["x", "exact", "FVM upwind", "FVM centered", "FEM P1"]:
                    if not np.allclose(
                        new_profiles[key], old_profiles[key], rtol=1e-9, atol=1e-10
                    ):
                        raise AssertionError(f"농도 곡선이 달라졌습니다: {key}")
        report["transport_solver_calls_checked"] = len(new["rows"])
        report["transport_max_metric_difference_percentage_points"] = largest_difference

    report["passed"] = True
    (output_directory / "validation_report.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    print(json.dumps(report, indent=2), flush=True)
    return report
