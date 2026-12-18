"""같은 셀·시각에서 기존 OpenFOAM 계산장과 체적 가중 오차 비교."""

from pathlib import Path
import argparse
import json
import csv
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from plots import load_wind_cases, as_grid, configure_fonts, save_figure

ROOT = Path(__file__).resolve().parents[1]
LABEL = {0: "No wind", 6: "Rightward +6 m/s", -6: "Leftward -6 m/s"}
FOLDER = {0: "python_wind0_600s", 6: "python_windp6_600s", -6: "python_windm6_600s"}
# 이번 코드 간 비교용 기준. 현장 측정 검증 기준은 아님.
CRITERIA = dict(
    C_L2_percent=3.0,
    U_L2_percent=3.0,
    p_L2_percent=5.0,
    centroid_absolute_m=0.05,
    nearbed_difference_percentage_points=0.5,
    inventory_relative=1e-6,
)


def weighted_l2(a, b, volume):
    v = volume if a.ndim == 2 else volume[:, :, None]
    return float(100 * np.sqrt(np.sum(v * (a - b) ** 2) / np.sum(v * b * b)))


def metrics(c, volume, x, z):
    amount = c * volume
    inventory = amount.sum()
    return dict(
        inventory=float(inventory),
        xcentroid=float(np.sum(amount * x) / inventory),
        nearbed_percent=float(100 * amount[z < 0.5].sum() / inventory),
    )


def run(data_parent, output):
    configure_fonts()
    data_parent = Path(data_parent)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    reference = load_wind_cases(ROOT / "reference_data/wind")
    pressures = np.load(ROOT / "reference_data/wind/pressure_reference.npz")
    rows = []
    final = []
    fields = {}
    for wind in [0, 6, -6]:
        ref = reference[wind]
        py = np.load(data_parent / FOLDER[wind] / "fields.npz")
        assert np.allclose(py["xe"], ref["xe"], atol=1e-8)
        assert np.allclose(py["ze"], ref["ze"], atol=1e-8)
        volume = ref["vol"][ref["order"]].reshape(ref["nz"], ref["nx"])
        label = "0" if wind == 0 else "p6" if wind > 0 else "m6"
        for i, t in enumerate(py["t"]):
            if t == 0:
                continue
            j = int(np.argmin(abs(ref["t"] - t)))
            assert abs(ref["t"][j] - t) < 1e-8
            rc = as_grid(ref, "C", j)
            ru = as_grid(ref, "U", j)[:, :, [0, 2]]
            rp = pressures["p_" + label][j]
            pc = py["C"][i]
            pu = np.stack([py["u"][i], py["w"][i]], axis=-1)
            pp = py["p"][i]
            m = metrics(pc, volume, ref["xx"], ref["zz"])
            rm = metrics(rc, volume, ref["xx"], ref["zz"])
            row = dict(
                wind=wind,
                t=float(t),
                C_L2_percent=weighted_l2(pc, rc, volume),
                U_L2_percent=weighted_l2(pu, ru, volume),
                p_L2_percent=weighted_l2(pp, rp, volume),
                centroid_absolute_m=abs(m["xcentroid"] - rm["xcentroid"]),
                nearbed_difference_percentage_points=abs(
                    m["nearbed_percent"] - rm["nearbed_percent"]
                ),
                inventory_relative=abs(m["inventory"] - rm["inventory"])
                / rm["inventory"],
                Python_mean_x=m["xcentroid"],
                OpenFOAM_mean_x=rm["xcentroid"],
                Python_nearbed_percent=m["nearbed_percent"],
                OpenFOAM_nearbed_percent=rm["nearbed_percent"],
            )
            row["within_comparison_criteria"] = all(
                row[k] <= v for k, v in CRITERIA.items()
            )
            rows.append(row)
            if t == 600:
                final.append(row)
                fields[wind] = (ref, rc, ru, rp, pc, pu, pp)
    with (output / "comparison.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    result = dict(
        criteria=CRITERIA,
        final=final,
        all_times=rows,
        all_final_cases_within_criteria=all(
            r["within_comparison_criteria"] for r in final
        ),
        scope="Independent staggered FVM vs collocated OpenFOAM. Identical physical inputs and cell centers; not a bitwise reimplementation or field validation.",
    )
    (output / "comparison.json").write_text(
        json.dumps(result, indent=2), encoding="utf8"
    )

    difference_limit = (
        max(float(np.max(abs(v[4] - v[1]))) for v in fields.values()) * 1.05
    )
    fig, axes = plt.subplots(
        3, 3, figsize=(14, 8), sharex=True, sharey=True, layout="constrained"
    )
    for k, wind in enumerate([0, 6, -6]):
        ref, rc, ru, rp, pc, pu, pp = fields[wind]
        for j, (a, title) in enumerate(
            [(rc, "OpenFOAM"), (pc, "Python FVM"), (pc - rc, "Python - OpenFOAM")]
        ):
            im = axes[k, j].pcolormesh(
                ref["xe"],
                ref["ze"],
                a,
                cmap="viridis" if j < 2 else "RdBu_r",
                vmin=0 if j < 2 else -difference_limit,
                vmax=1 if j < 2 else difference_limit,
                rasterized=True,
            )
            axes[k, j].set(xlim=(6, 20), ylim=(0, 2), title=f"{LABEL[wind]}: {title}")
            axes[k, j].plot([9.6, 10], [0, 0], color="orange", lw=3)
            fig.colorbar(im, ax=axes[k, j], shrink=0.8, label="C*" if j < 2 else "ΔC*")
        axes[k, 0].set_ylabel("Height z [m]")
    for ax in axes[-1]:
        ax.set_xlabel("x [m]")
    save_figure(fig, output, "concentration_comparison_600s")

    fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
    for k, wind in enumerate([0, 6, -6]):
        ref, rc, ru, rp, pc, pu, pp = fields[wind]
        for ax, xloc in zip(axes[:, k], [10.5, 15.0]):
            ix = np.argmin(abs(ref["xx"] - xloc))
            ax.plot(ru[:, ix, 0], ref["zz"], "k--", label="OpenFOAM u")
            ax.plot(pu[:, ix, 0], ref["zz"], label="Python u")
            ax.set(
                xlabel="Horizontal velocity [m/s]",
                ylabel="z [m]",
                title=f'{LABEL[wind]}, x≈{ref["xx"][ix]:.2f} m',
            )
            ax.grid(alpha=0.2)
            ax.legend(fontsize=9)
    save_figure(fig, output, "velocity_profiles_600s")

    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8), layout="constrained")
    for k, wind in enumerate([0, 6, -6]):
        ref, rc, ru, rp, pc, pu, pp = fields[wind]
        ix = np.argmin(abs(ref["xx"] - 10.5))
        axes[k].plot(rp[:, ix], ref["zz"], "k--", label="OpenFOAM")
        axes[k].plot(pp[:, ix], ref["zz"], label="Python")
        axes[k].set(
            xlabel="Kinematic pressure [m²/s²]", ylabel="z [m]", title=LABEL[wind]
        )
        axes[k].legend()
        axes[k].grid(alpha=0.2)
    save_figure(fig, output, "pressure_profiles_600s")
    print(json.dumps(result["final"], indent=2), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-parent", type=Path, default=ROOT / "outputs")
    parser.add_argument("--output", type=Path, required=True)
    a = parser.parse_args()
    run(a.data_parent, a.output)
