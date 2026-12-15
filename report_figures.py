"""저장된 계산값으로 최종 보고서 그림 2–11 작성."""

from datetime import datetime
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from plots import configure_fonts, load_wind_cases, as_grid, save_figure, write_table

ROOT = Path(__file__).resolve().parent
LABELS = {0: "No wind", 6: "Rightward wind (+6 m/s)", -6: "Leftward wind (-6 m/s)"}
COLORS = ["#B5662B", "#265B94", "#397E83"]


def save(fig, out, number, label):
    save_figure(fig, out, f"fig{number:02d}_{label}")


def draw_field(ax, data, time, arrows=False, limits=(6, 20)):
    index = int(np.argmin(np.abs(data["t"] - time)))
    if abs(data["t"][index] - time) > 1e-8:
        raise ValueError(f"Time {time} was not saved.")
    image = ax.pcolormesh(
        data["xe"],
        data["ze"],
        as_grid(data, "C", index),
        cmap="viridis",
        vmin=0,
        vmax=1,
        rasterized=True,
    )
    ax.plot([9.6, 10], [0, 0], color="#ec8b23", lw=5)
    ax.set(xlim=limits, ylim=(0, 2), ylabel="Height z [m]")
    if arrows:
        velocity = as_grid(data, "U", index)
        ix = np.unique(
            [np.argmin(abs(data["xx"] - x)) for x in np.linspace(6.5, 19.5, 18)]
        )
        iz = np.arange(2, data["nz"], 5)
        ax.quiver(
            data["xx"][ix],
            data["zz"][iz],
            velocity[np.ix_(iz, ix, [0])][:, :, 0],
            velocity[np.ix_(iz, ix, [2])][:, :, 0],
            color="white",
            angles="xy",
            scale_units="xy",
            scale=0.025,
            width=0.003,
        )
    return image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    out = args.output or ROOT / "outputs" / (
        "report_figures_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    )
    out.mkdir(parents=True, exist_ok=True)
    configure_fonts()
    wind = load_wind_cases(ROOT / "reference_data/wind")
    data = wind[6]

    # 그림 2: actual nonuniform horizontal and uniform vertical mesh coordinates.
    fig, axes = plt.subplots(2, 1, figsize=(12, 6), layout="constrained")
    for ax, xlim, title in zip(
        axes, [(0, 40), (8.5, 11.5)], ["Whole section", "Outfall detail"]
    ):
        ax.vlines(data["xe"], 0, 2, color="#62727d", lw=0.35)
        ax.hlines(data["ze"], 0, 40, color="#62727d", lw=0.35)
        ax.plot([9.6, 10], [0, 0], color="#ec8b23", lw=5, label="Discharge slot")
        ax.set(
            xlim=xlim, ylim=(-0.03, 2.03), xlabel="x [m]", ylabel="z [m]", title=title
        )
        ax.legend(loc="upper right")
    save(fig, out, 2, "domain_and_grid")

    # 그림 3: exact cell average and the three numerical methods on h = 4 m.
    with np.load(ROOT / "reference_data/transport/profiles.npz") as profiles:
        fig, ax = plt.subplots(figsize=(10, 4.5), layout="constrained")
        ax.plot(
            profiles["x"], profiles["exact"], "k--", label="Analytical cell average"
        )
        for name, color in zip(["FVM upwind", "FVM centered", "FEM P1"], COLORS):
            ax.plot(profiles["x"], profiles[name], color=color, label=name)
        ax.set(
            xlim=(0, 100),
            xlabel="x [m]",
            ylabel="Concentration fluctuation",
            title="t = 600 s, h = 4 m",
        )
        ax.legend()
        ax.grid(alpha=0.2)
        save(fig, out, 3, "exact_and_numerical")

    # 그림 4: vary h and dt separately. Temporal error excludes spatial error.
    rows = json.loads(
        (ROOT / "reference_data/transport/expected_results.json").read_text()
    )["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for name, color in zip(["FVM upwind", "FVM centered", "FEM P1"], COLORS):
        selected = sorted(
            [r for r in rows if r["study"] == "spatial" and r["method"] == name],
            key=lambda r: r["dx"],
        )
        axes[0].loglog(
            [r["dx"] for r in selected],
            [r["L2_pct"] for r in selected],
            "o-",
            color=color,
            label=name,
        )
    for name, color in zip(["BE", "CN"], COLORS):
        selected = sorted(
            [r for r in rows if r["study"] == "temporal" and r["time"] == name],
            key=lambda r: r["dt"],
        )
        axes[1].loglog(
            [r["dt"] for r in selected],
            [r["temporal_L2_pct"] for r in selected],
            "o-",
            color=color,
            label=name,
        )
    axes[0].set(
        xlabel="h [m]", ylabel="Relative L2 error [%]", title="(a) dt = 0.001 s fixed"
    )
    axes[1].set(
        xlabel="dt [s]", ylabel="Temporal L2 error [%]", title="(b) h = 1 m fixed"
    )
    for ax in axes:
        ax.legend()
        ax.grid(alpha=0.2)
    save(fig, out, 4, "separate_convergence")
    write_table(out / "table1_and_2_transport.csv", rows)

    # 그림 5: retain FTCS on a separate scale rather than clipping its error.
    with np.load(ROOT / "reference_data/stability/curves.npz") as curves:
        fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
        for ax in axes:
            ax.plot(curves["x"], curves["exact"], "k--", label="Analytical")
        for name, color in zip(["FTBS", "BE-upwind", "CN-centered"], COLORS):
            axes[0].plot(curves["x"], curves[name], color=color, label=name)
        axes[1].plot(curves["x"], curves["FTCS"], color="#B64646", label="FTCS")
        for ax in axes:
            ax.set(xlim=(100, 230), xlabel="x [m]", ylabel="Concentration")
            ax.legend()
            ax.grid(alpha=0.2)
        axes[0].set_title("(a) Stable schemes")
        axes[1].set_title("(b) Unstable scheme")
        save(fig, out, 5, "stability_and_accuracy")

    # 그림 6·7: 2층 모델의 저장된 농도.
    layers = {}
    for name in [
        "Q_5000",
        "Q_10000",
        "Q_20000",
        "K_0.1",
        "K_1",
        "continuous_equal_load",
        "pulse_equal_load",
    ]:
        with np.load(
            ROOT / "reference_data/two_layer" / name / "fields.npz"
        ) as archive:
            layers[name] = {key: archive[key] for key in archive.files}
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for name, label, color in zip(
        ["Q_5000", "Q_10000", "Q_20000"], ["5,000", "10,000", "20,000"], COLORS
    ):
        a = layers[name]
        axes[0].plot(a["x_m"], a["C"][-1, 1], label=label + " m3/day", color=color)
    for name, label, color in zip(
        ["K_0.1", "Q_10000", "K_1"], ["0.1", "0.5", "1.0"], COLORS
    ):
        a = layers[name]
        axes[1].plot(
            a["x_m"], a["C"][-1, 1], label="D = " + label + " m2/s", color=color
        )
    for ax in axes:
        ax.set(xlim=(0, 250), xlabel="x [m]", ylabel="Lower-layer C*")
        ax.legend()
        ax.grid(alpha=0.2)
    axes[0].set_title("(a) Discharge rate")
    axes[1].set_title("(b) Diffusivity")
    save(fig, out, 6, "discharge_and_diffusivity")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    for name, label, color in zip(
        ["continuous_equal_load", "pulse_equal_load"],
        ["5,000 m3/day for 2 h", "20,000 m3/day for 0.5 h"],
        COLORS,
    ):
        a = layers[name]
        axes[0].plot(
            a["times"] / 3600, a["C"].max(axis=(1, 2)), label=label, color=color
        )
        axes[1].plot(a["x_m"], a["C"][-1, 1], label=label, color=color)
    axes[0].set(xlabel="Time [h]", ylabel="Maximum C*", title="(a) Peak history")
    axes[1].set(
        xlabel="x [m]",
        ylabel="Lower-layer C*",
        title="(b) Profiles after 2 h",
        xlim=(0, 350),
    )
    for ax in axes:
        ax.legend(fontsize=10)
        ax.grid(alpha=0.2)
    save(fig, out, 7, "equal_volume_release")

    # 그림 8: computational-field recreation of the manual ParaView comparison.
    fig, axes = plt.subplots(2, 1, figsize=(12, 4.8), layout="constrained")
    for ax, time in zip(axes, [20, 600]):
        image = draw_field(ax, wind[6], time, limits=(0, 40))
        ax.set_title(f"+6 m/s: t = {time} s", loc="left")
    axes[-1].set_xlabel("x [m]")
    fig.colorbar(image, ax=axes, label="C*")
    save(fig, out, 8, "early_and_late_fields")

    fig, axes = plt.subplots(6, 1, figsize=(12, 10), sharex=True, layout="constrained")
    for ax, (time, w) in zip(axes, [(t, w) for t in [100, 300] for w in [0, 6, -6]]):
        image = draw_field(ax, wind[w], time)
        ax.set_title(f"t = {time} s, {LABELS[w]}", loc="left", fontsize=11)
    axes[-1].set_xlabel("x [m]")
    fig.colorbar(image, ax=axes, label="C*")
    save(fig, out, 9, "wind_at_100_and_300s")
    fig, axes = plt.subplots(3, 1, figsize=(12, 6), sharex=True, layout="constrained")
    for ax, w in zip(axes, [0, 6, -6]):
        image = draw_field(ax, wind[w], 600)
        ax.set_title(LABELS[w], loc="left", fontsize=12)
    axes[-1].set_xlabel("x [m]")
    fig.colorbar(image, ax=axes, label="C*")
    save(fig, out, 10, "wind_at_600s")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    for ax, w in zip(axes, [6, -6]):
        image = draw_field(ax, wind[w], 600, arrows=True)
        ax.set(xlabel="x [m]", title=LABELS[w])
    fig.colorbar(image, ax=axes, label="C*")
    save(fig, out, 11, "concentration_and_velocity")

    from openfoam.analyze import calculate_metrics

    metrics = []
    for w in [0, 6, -6]:
        a = wind[w]
        m = calculate_metrics(a["x"], a["z"], a["vol"], a["C"][-1], a["U"][-1])
        metrics.append(
            dict(
                wind_m_s=w,
                mean_x_m=m["xcentroid"],
                mean_z_m=m["zcentroid"],
                near_bed_percent=100 * m["nearbed_fraction"],
                inventory=m["inventory"],
            )
        )
    write_table(out / "table4_wind_metrics.csv", metrics)
    (out / "reproduction_note.json").write_text(
        json.dumps(
            {
                "source": "Archived numerical arrays included in reference_data",
                "new_CFD_run": False,
                "figures": list(range(2, 12)),
                "layout": "Reconstructed portable plots, not byte-identical original images",
                "fig8": "Computational field recreation; original report uses manual ParaView screenshots",
            },
            indent=2,
        )
    )
    print(out)


if __name__ == "__main__":
    main()
