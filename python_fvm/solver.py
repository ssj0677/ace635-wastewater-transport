"""같은 방류 조건의 2D FVM. Python에서 유속·압력·농도 직접 계산."""

from dataclasses import asdict
from pathlib import Path
import json
import time
import numpy as np
from openfoam.build_case import WindProblem, calculate_boundary_values
from .grid import Grid, net_outflow
from .momentum import Momentum
from .transport import Transport


def run(
    output,
    wind=6.0,
    problem=None,
    save_times=(0, 20, 100, 300, 600),
    max_iterations=12,
    velocity_tolerance=1e-9,
):
    problem = problem or WindProblem()
    if (
        problem.end_time_s <= 0
        or problem.maximum_time_step_s <= 0
        or max_iterations < 1
    ):
        raise ValueError("종료 시각·최대 시간 간격·반복 횟수는 양수여야 합니다.")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    grid = Grid.from_problem(problem)
    boundary = calculate_boundary_values(problem, wind, grid.nz)
    bottom_w = np.where(grid.port_mask(problem), boundary["source_velocity_m_s"], 0.0)
    momentum = Momentum(
        grid, problem.viscosity_m2_s, boundary["surface_gradient_s_1"], bottom_w
    )
    transport = Transport(
        grid,
        problem.tracer_diffusivity_m2_s,
        boundary["source_mixed_fraction"],
        grid.port_mask(problem),
    )
    u = np.zeros((grid.nz, grid.nx + 1))
    w = np.zeros((grid.nz + 1, grid.nx))
    w[0] = bottom_w
    p = np.zeros((grid.nz, grid.nx))
    c = np.zeros_like(p)
    snapshots = []
    history = []
    t = 0.0
    step = 0
    dt = 0.01
    elapsed = time.perf_counter()
    tracer_out = 0.0
    max_divergence = 0.0
    max_budget_error = 0.0
    targets = sorted(
        set(float(t) for t in save_times if t <= problem.end_time_s)
        | {float(problem.end_time_s)}
    )

    def save():
        snapshots.append(
            (
                t,
                c.copy(),
                p.copy(),
                0.5 * (u[:, :-1] + u[:, 1:]),
                0.5 * (w[:-1] + w[1:]),
            )
        )

    if 0 in targets:
        save()
    next_target = next((v for v in targets if v > 0), problem.end_time_s)
    while t < problem.end_time_s - 1e-9:
        # 최대 시간 간격과 Courant 상한을 유지. 0.01초에서 점차 증가.
        qx, qz = grid.fluxes(u, w)
        co_rate = np.max(
            (abs(qx[:, :-1]) + abs(qx[:, 1:]) + abs(qz[:-1]) + abs(qz[1:]))
            / (2 * grid.volume)
        )
        dt = min(
            dt * 1.2,
            problem.maximum_time_step_s,
            0.5 / max(co_rate, 1e-30),
            next_target - t,
            problem.end_time_s - t,
        )
        u, w, p, mi, mchange = momentum.advance(
            u, w, p, dt, max_iterations, velocity_tolerance
        )
        c, outflow, ci, cchange = transport.advance(c, u, w, dt)
        next_time = t + dt
        tracer_out += dt * outflow
        qx, qz = grid.fluxes(u, w)
        divergence = float(np.max(abs(net_outflow(qx, qz) / grid.volume)))
        inventory = float(np.sum(c * grid.volume))
        source_rate = float(np.dot(bottom_w, grid.dx))
        residual = inventory + tracer_out - source_rate * next_time
        max_divergence = max(max_divergence, divergence)
        max_budget_error = max(
            max_budget_error, abs(residual) / max(source_rate * next_time, 1e-30)
        )
        if not np.isfinite(c).all() or not np.isfinite(u).all():
            raise RuntimeError("Nonfinite field")
        record = dict(
            t=next_time,
            inventory=inventory,
            source_rate=source_rate,
            outflow=outflow,
            budget_relative=abs(residual) / max(source_rate * next_time, 1e-30),
            max_divergence=divergence,
            Cmin=float(c.min()),
            Cmax=float(c.max()),
            momentum_iterations=mi,
            momentum_change=mchange,
            tracer_iterations=ci,
            tracer_change=cchange,
        )
        history.append(record)
        t = next_time
        step += 1
        if step % 100 == 0 or abs(t - next_target) < 1e-8:
            print(
                f"wind={wind:+g}, t={t:.2f}, C=[{c.min():.3g},{c.max():.3g}], "
                f'budget={record["budget_relative"]:.2e}, it={mi}, change={mchange:.2e}',
                flush=True,
            )
        if abs(t - next_target) < 1e-8:
            save()
            next_target = next((v for v in targets if v > t + 1e-8), problem.end_time_s)
    np.savez_compressed(
        output / "fields.npz",
        xe=grid.xe,
        ze=grid.ze,
        t=np.array([s[0] for s in snapshots]),
        C=np.array([s[1] for s in snapshots]),
        p=np.array([s[2] for s in snapshots]),
        u=np.array([s[3] for s in snapshots]),
        w=np.array([s[4] for s in snapshots]),
        u_faces=u,
        w_faces=w,
    )
    amount = c * grid.volume
    result = dict(
        wind=wind,
        problem=asdict(problem),
        cells=grid.nx * grid.nz,
        steps=step,
        wall_seconds=time.perf_counter() - elapsed,
        inventory=inventory,
        xcentroid=float(np.sum(amount * grid.x) / inventory),
        zcentroid=float(np.sum(amount * grid.z[:, None]) / inventory),
        nearbed_fraction=float(amount[grid.z < 0.5].sum() / inventory),
        Cmin=float(c.min()),
        Cmax=float(c.max()),
        max_divergence=max_divergence,
        max_budget_relative=max_budget_error,
    )
    (output / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf8")
    (output / "history.json").write_text(json.dumps(history, indent=2), encoding="utf8")
    print(json.dumps(result), flush=True)
    return result


if __name__ == "__main__":
    import argparse
    from dataclasses import replace
    from datetime import datetime

    parser = argparse.ArgumentParser(
        description="2D Python FVM: 유속·압력·농도 직접 계산"
    )
    parser.add_argument("--wind", type=float, choices=[-6, 0, 6], default=6)
    parser.add_argument("--all", action="store_true", help="무풍·+6·−6 조건 모두 계산")
    parser.add_argument("--end", type=float, default=600)
    parser.add_argument("--refine", type=int, choices=[2, 4], default=4)
    parser.add_argument("--max-dt", type=float, default=0.25)
    parser.add_argument("--iterations", type=int, default=12)
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    dest = a.output or Path(__file__).resolve().parents[1] / "outputs" / (
        "python_fvm_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    )
    problem = replace(
        WindProblem(),
        end_time_s=a.end,
        refinement=a.refine,
        maximum_time_step_s=a.max_dt,
    )
    if a.all:
        dest.mkdir(parents=True, exist_ok=False)
        for wind in [0, 6, -6]:
            label = "0" if wind == 0 else "p6" if wind > 0 else "m6"
            run(
                dest / f"python_wind{label}_{a.end:g}s",
                wind,
                problem,
                max_iterations=a.iterations,
            )
    else:
        run(dest, a.wind, problem, max_iterations=a.iterations)
