"""수치 검증 그래프와 바람 계산장 GIF 작성."""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent
METHODS = ["FVM upwind", "FVM centered", "FEM P1"]
COLORS = {"FVM upwind": "#B5662B", "FVM centered": "#265B94", "FEM P1": "#397E83"}


def configure_fonts():
    """설치된 Pretendard 또는 기본 글꼴 설정."""
    available = {font.name for font in font_manager.fontManager.ttflist}
    family = "Pretendard" if "Pretendard" in available else "DejaVu Sans"
    plt.rcParams.update(
        {
            "font.family": family,
            "font.size": 13,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "axes.labelsize": 13,
        }
    )


def save_figure(figure, directory, name):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    figure.savefig(directory / (name + ".png"), dpi=160, bbox_inches="tight")
    figure.savefig(directory / (name + ".pdf"), bbox_inches="tight")
    plt.close(figure)


def write_table(path, rows):
    headers = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=headers)
        writer.writeheader()
        writer.writerows(rows)


def plot_transport(data_directory, output_directory):
    configure_fonts()
    data_directory, output_directory = Path(data_directory), Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)
    new_file = data_directory / "transport_results.json"
    if new_file.is_file():
        result = json.loads(new_file.read_text())
        rows = result["rows"]
        profile_file = data_directory / "transport_profiles.npz"
    else:
        result = json.loads((data_directory / "expected_results.json").read_text())
        rows = []
        for original in result["rows"]:
            rows.append(
                {
                    "study": original["study"],
                    "method": original["method"],
                    "spacing_m": original["dx"],
                    "time_step_s": original["dt"],
                    "time_method": original["time"],
                    "L2_percent": original["L2_pct"],
                    "temporal_L2_percent": original["temporal_L2_pct"],
                }
            )
        profile_file = data_directory / "profiles.npz"

    with np.load(profile_file) as data:
        figure, axis = plt.subplots(figsize=(10, 5))
        axis.plot(data["x"], data["exact"], "k--", label="Exact cell average")
        for method in METHODS:
            axis.plot(data["x"], data[method], color=COLORS[method], label=method)
        axis.set(
            xlim=(0, 100),
            xlabel="Distance x [m]",
            ylabel="Concentration fluctuation c",
            title="Same initial profile and physical inputs",
        )
        axis.legend(loc="lower center", bbox_to_anchor=(0.5, -0.36), ncol=2)
        axis.grid(alpha=0.2)
        save_figure(figure, output_directory, "slide21_exact_and_numerical_profiles")

    spatial = [row for row in rows if row["study"] == "spatial"]
    if spatial:
        figure, axis = plt.subplots(figsize=(10, 5))
        for method in METHODS:
            selected = sorted(
                (r for r in spatial if r["method"] == method),
                key=lambda r: r["spacing_m"],
            )
            axis.plot(
                [r["spacing_m"] for r in selected],
                [r["L2_percent"] for r in selected],
                "o-",
                color=COLORS[method],
                label=method,
            )
        axis.set(
            xlabel="Grid spacing h [m]",
            ylabel="Relative L2 error [%]",
            title="Spatial refinement only: fixed dt = 0.001 s",
        )
        axis.legend()
        axis.grid(alpha=0.2)
        save_figure(figure, output_directory, "slide22_spatial_error")
        write_table(output_directory / "slide22_spatial_error.csv", spatial)

    temporal = [row for row in rows if row["study"] == "temporal"]
    if temporal:
        figure, axes = plt.subplots(1, 2, figsize=(13, 4.5))
        for method, color in [("BE", "#B5662B"), ("CN", "#265B94")]:
            selected = sorted(
                (r for r in temporal if r["time_method"] == method),
                key=lambda r: r["time_step_s"],
            )
            x = [r["time_step_s"] for r in selected]
            y = [r["temporal_L2_percent"] for r in selected]
            axes[0].plot(x, y, "o-", color=color, label=method)
            axes[1].loglog(x, y, "o-", color=color, label=method)
        for axis in axes:
            axis.set(xlabel="Time step [s]", ylabel="Temporal L2 error [%]")
            axis.grid(alpha=0.2)
            axis.legend()
        axes[0].set_title("Same linear scale as the main comparison")
        axes[1].set_title("Log scale reveals the small CN errors")
        figure.tight_layout()
        save_figure(figure, output_directory, "slide23_temporal_error")
        write_table(output_directory / "slide23_temporal_error.csv", temporal)


def plot_stability(data_directory, output_directory):
    configure_fonts()
    data_directory = Path(data_directory)
    curve_file = data_directory / "stability_curves.npz"
    if not curve_file.is_file():
        curve_file = data_directory / "curves.npz"
    with np.load(curve_file) as data:
        figure, axes = plt.subplots(1, 2, figsize=(13, 4.5))
        for axis in axes:
            axis.plot(data["x"], data["exact"], "k--", label="Exact")
            axis.set(xlim=(110, 230), xlabel="Distance x [m]", ylabel="Concentration c")
            axis.grid(alpha=0.2)
        for method in ["FTBS", "BE-upwind", "CN-centered"]:
            axes[0].plot(data["x"], data[method], label=method)
        axes[1].plot(data["x"], data["FTCS"], label="FTCS", color="#1A9C9C")
        axes[0].set_title("Stable curves still have different errors")
        axes[1].set_title("FTCS oscillations on a separate vertical scale")
        for axis in axes:
            axis.legend(loc="upper right", fontsize=10)
        figure.tight_layout()
        save_figure(figure, output_directory, "slide24_stability_accuracy")


def load_wind_cases(data_directory):
    """감사 JSON과 같은 이름의 NPZ를 연결해 세 바람 조건을 읽습니다."""
    data_directory = Path(data_directory)
    cases = {}
    for audit_file in data_directory.glob("*_audit.json"):
        audit = json.loads(audit_file.read_text())
        name = audit_file.name.removesuffix("_audit.json")
        fields_file = data_directory / (name + "_fields.npz")
        if not fields_file.is_file():
            continue
        with np.load(fields_file) as source:
            data = {key: source[key].copy() for key in source.files}
        # 소수점 표기 차이만 반올림해 같은 높이와 같은 수평 열을 찾습니다.
        x = np.round(data["x"], 7)
        z = np.round(data["z"], 7)
        order = np.lexsort((x, z))
        nx, nz = len(np.unique(x)), len(np.unique(z))
        if nx * nz != len(x):
            raise ValueError("이 그리기 함수는 발표의 직교 구조 격자를 사용합니다.")
        dz = 2 / nz
        widths = data["vol"][order].reshape(nz, nx)[0] / dz
        data.update(
            order=order,
            nx=nx,
            nz=nz,
            xe=np.r_[0, np.cumsum(widths)],
            ze=np.linspace(0, 2, nz + 1),
            xx=np.unique(x),
            zz=np.unique(z),
            audit=audit,
        )
        cases[audit["wind"]] = data
    if set(cases) != {0, 6, -6}:
        raise ValueError(
            "동기화 비교에는 무풍·오른쪽·왼쪽 세 case의 감사 JSON과 NPZ가 필요합니다."
        )
    return cases


def as_grid(data, field, time_index):
    values = data[field][time_index][data["order"]]
    shape = (data["nz"], data["nx"])
    return values.reshape(shape if field == "C" else shape + (3,))


def format_wind_axis(axis):
    axis.set(xlim=(6, 20), ylim=(0, 2), yticks=[0, 1, 2], ylabel="z [m]")
    axis.plot([9.6, 10], [0, 0], color="#B5662B", lw=5)


def plot_wind(data_directory, output_directory, make_gif=True):
    configure_fonts()
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)
    cases = load_wind_cases(data_directory)
    labels = {0: "No wind", 6: "Wind +6 m/s (right)", -6: "Wind -6 m/s (left)"}

    # 세 조건의 최종 농도와 수평 유속을 동일한 색 범위로 그립니다.
    for field in ["C", "U"]:
        figure, axes = plt.subplots(
            3, 1, figsize=(14, 7), sharex=True, layout="constrained"
        )
        for axis, wind in zip(axes, [0, 6, -6]):
            data = cases[wind]
            values = as_grid(data, field, -1)
            if field == "C":
                image = axis.pcolormesh(
                    data["xe"], data["ze"], values, cmap="viridis", vmin=0, vmax=1
                )
            else:
                image = axis.pcolormesh(
                    data["xe"],
                    data["ze"],
                    values[:, :, 0],
                    cmap="RdBu_r",
                    norm=colors.TwoSlopeNorm(vcenter=0, vmin=-0.02, vmax=0.02),
                )
                ix = np.array(
                    [np.argmin(abs(data["xx"] - x)) for x in np.linspace(6.5, 19.5, 13)]
                )
                iz = np.arange(2, data["nz"], 8)
                axis.quiver(
                    data["xx"][ix],
                    data["zz"][iz],
                    values[np.ix_(iz, ix, [0])][:, :, 0],
                    values[np.ix_(iz, ix, [2])][:, :, 0],
                    angles="xy",
                    scale_units="xy",
                    scale=0.025,
                    width=0.0025,
                    color="black",
                )
            format_wind_axis(axis)
            axis.text(
                0.01,
                0.75,
                labels[wind],
                transform=axis.transAxes,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9},
            )
        axes[-1].set_xlabel("x [m]")
        figure.colorbar(
            image, ax=axes, label="C*" if field == "C" else "Horizontal velocity [m/s]"
        )
        save_figure(
            figure,
            output_directory,
            "slide27_wind_" + ("concentration" if field == "C" else "velocity"),
        )

    # 바람별 지표를 CSV로 저장.
    metric_rows = []
    from openfoam.analyze import calculate_metrics

    for wind in [0, 6, -6]:
        data = cases[wind]
        metrics = calculate_metrics(
            data["x"], data["z"], data["vol"], data["C"][-1], data["U"][-1]
        )
        metric_rows.append(
            {
                "wind_m_s": wind,
                "mean_x_m": metrics["xcentroid"],
                "mean_z_m": metrics["zcentroid"],
                "below_05m_percent": 100 * metrics["nearbed_fraction"],
                "stored_tracer": metrics["inventory"],
            }
        )
    write_table(output_directory / "slide27_wind_metrics.csv", metric_rows)

    # 농도 위에 순간 유속 표시.
    figure, axes = plt.subplots(1, 2, figsize=(14, 4.5), layout="constrained")
    for axis, wind in zip(axes, [6, -6]):
        data = cases[wind]
        c = as_grid(data, "C", -1)
        u = as_grid(data, "U", -1)
        image = axis.pcolormesh(
            data["xe"], data["ze"], c, cmap="viridis", vmin=0, vmax=1
        )
        ix = np.array([np.argmin(abs(data["xx"] - x)) for x in np.linspace(7, 19, 13)])
        iz = np.arange(1, data["nz"], 3)
        axis.quiver(
            data["xx"][ix],
            data["zz"][iz],
            u[np.ix_(iz, ix, [0])][:, :, 0],
            u[np.ix_(iz, ix, [2])][:, :, 0],
            angles="xy",
            scale_units="xy",
            scale=0.018,
            width=0.004,
            color="white",
        )
        metrics = calculate_metrics(
            data["x"], data["z"], data["vol"], data["C"][-1], data["U"][-1]
        )
        axis.plot(
            metrics["xcentroid"],
            metrics["zcentroid"],
            "o",
            mfc="none",
            mec="#F3C44B",
            mew=2,
        )
        format_wind_axis(axis)
        axis.set(xlabel="x [m]", title=labels[wind])
    figure.colorbar(image, ax=axes, label="C*")
    save_figure(figure, output_directory, "slide27_concentration_and_velocity")

    # 처음과 마지막 저장 시각을 그립니다. 사용자의 ParaView 화면은 별도 수동 캡처입니다.
    data = cases[6]
    figure, axes = plt.subplots(
        2, 1, figsize=(14, 5), sharex=True, layout="constrained"
    )
    for axis, index in zip(axes, [1, -1]):
        image = axis.pcolormesh(
            data["xe"],
            data["ze"],
            as_grid(data, "C", index),
            cmap="viridis",
            vmin=0,
            vmax=1,
        )
        format_wind_axis(axis)
        axis.set_title(f"Computed +6 m/s case: t = {data['t'][index]:g} s", loc="left")
    axes[-1].set_xlabel("x [m]")
    figure.colorbar(image, ax=axes, label="C*")
    save_figure(figure, output_directory, "computed_early_and_late_fields")

    if make_gif:
        # 실제로 저장된 계산 배열만 순서대로 그립니다. 움직임을 임의로 추가하지 않습니다.
        reference_times = cases[0]["t"]
        for data in cases.values():
            if not np.array_equal(data["t"], reference_times):
                raise ValueError("세 바람 조건의 저장 시각이 서로 다릅니다.")
        figure, axes = plt.subplots(
            3, 1, figsize=(14, 7), sharex=True, layout="constrained"
        )
        images = []
        for axis, wind in zip(axes, [0, 6, -6]):
            data = cases[wind]
            images.append(
                axis.pcolormesh(
                    data["xe"],
                    data["ze"],
                    as_grid(data, "C", 1),
                    cmap="viridis",
                    vmin=0,
                    vmax=1,
                )
            )
            format_wind_axis(axis)
            axis.text(
                0.01,
                0.75,
                labels[wind],
                transform=axis.transAxes,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9},
            )
        axes[-1].set_xlabel("x [m]")
        figure.colorbar(images[0], ax=axes, label="C*")
        title = figure.suptitle("OpenFOAM saved fields")
        frames = []
        for index, time_value in enumerate(reference_times):
            if index == 0:
                continue
            for image, wind in zip(images, [0, 6, -6]):
                image.set_array(as_grid(cases[wind], "C", index))
            title.set_text(f"OpenFOAM saved fields: t = {time_value:g} s")
            figure.canvas.draw()
            rgb = np.asarray(figure.canvas.buffer_rgba())[:, :, :3].copy()
            frames.append(Image.fromarray(rgb))
        frames[0].save(
            output_directory / "slide26_wind_evolution.gif",
            save_all=True,
            append_images=frames[1:],
            duration=280,
            loop=0,
            optimize=False,
        )
        frames[-1].save(output_directory / "slide26_wind_evolution_last_frame.png")
        plt.close(figure)
