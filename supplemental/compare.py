from pathlib import Path
import sys
import json
import re
import hashlib
import csv
import numpy as np
from scipy.linalg import solve_banded

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from supplemental.foam_io import geometry, field, history, times
from two_layer.model import scalar_flux
from supplemental.matched_case import CASES, ROOT, gaussian_average, fingerprint

OUT = ROOT / "analysis"


def flux(c, m):
    # The existing1D implementation has a two-row API. Identical rows are used
    # solely to reuse its internal face flux; one frozen-height row is extracted.
    H = m["H"]
    u = m["u"]
    n = m["nx"]
    dx = m["dx"]
    D = m["D"]
    q = np.full((2, n + 1), H * u)
    hf = np.full_like(q, H)
    F = scalar_flux(q, hf, np.vstack((c, c)), D, dx, 0)[0] / H
    F[0] = u if m["kind"] == "source" else -2 * D * c[0] / dx
    F[-1] = u * c[-1]
    return F


def one_d(m, saved):
    n = m["nx"]
    dx = m["dx"]
    dt = m["dt"]
    u = m["u"]
    D = m["D"]
    x = (np.arange(n) + 0.5) * dx
    c = gaussian_average(x, dx, 0, u) if m["kind"] == "pulse" else np.zeros(n)
    ce = c.copy()
    initial = c.copy()
    a = u / dx
    d = D / dx**2
    main = np.full(n, 1 + dt * (a + 2 * d))
    upper = np.full(n - 1, -dt * d)
    lower = np.full(n - 1, -dt * (a + d))
    main[0] = 1 + dt * (a + (d if m["kind"] == "source" else 3 * d))
    main[-1] = 1 + dt * (a + d)
    ab = np.zeros((3, n))
    ab[0, 1:] = upper
    ab[1] = main
    ab[2, :-1] = lower
    curves = {0.0: c.copy()}
    explicit = {0.0: ce.copy()}
    area = m["B"] * m["H"]
    mass0 = float(c.sum() * dx * area)
    ledger = []
    cum = 0
    cumE = 0
    maxE = 0
    requested = {round(float(t), 10) for t in saved}
    assert dt * (a + 2 * d) < 1, "Explicit positivity/stability requirement"
    for step in range(1, round(m["end"] / dt) + 1):
        rhs = c.copy()
        if m["kind"] == "source":
            rhs[0] += dt * a
        c = solve_banded((1, 1), ab, rhs, check_finite=False)
        fe = flux(ce, m)
        ce = ce - dt * np.diff(fe) / dx
        f = flux(c, m)
        cum += dt * area * (f[-1] - f[0])
        cumE += dt * area * (fe[-1] - fe[0])
        t = step * dt
        residual = float(c.sum() * dx * area - mass0 + cum)
        residualE = float(ce.sum() * dx * area - mass0 + cumE)
        maxE = max(maxE, abs(residualE))
        ledger.append(
            [t, c.sum() * dx * area, residual, ce.sum() * dx * area, residualE]
        )
        if round(t, 10) in requested:
            curves[float(t)] = c.copy()
            explicit[float(t)] = ce.copy()
    return (
        x,
        np.stack([curves[float(t)] for t in saved]),
        np.stack([explicit[float(t)] for t in saved]),
        np.asarray(ledger),
        mass0,
        maxE,
    )


def evaluate(case):
    OUT.mkdir(parents=True, exist_ok=True)
    case = Path(case)
    m = json.loads((case / "metadata.json").read_text())
    x, z, vol = geometry(case)
    n = len(x)
    xr = np.round(x, 7)
    xs = np.unique(xr)
    assert len(xs) == m["nx"]
    ts = np.array([float(t) for t in times(case)])
    allc = [
        field(
            case,
            (
                str(t)
                if (case / str(t)).exists()
                else next(s for s in times(case) if float(s) == t)
            ),
            "T",
            n,
        )
        for t in ts
    ]
    mean = []
    zvariation = 0
    for c in allc:
        v = []
        for xx in xs:
            sel = xr == xx
            v.append(float(np.dot(c[sel], vol[sel]) / sum(vol[sel])))
            zvariation = max(zvariation, float(np.ptp(c[sel])))
        mean.append(v)
    mean = np.asarray(mean)
    xc, reference, explicit, refledger, mass0, maxE = one_d(m, ts)
    assert max(abs(xc - xs)) < 1e-6
    inv = history(case, "inventory", "volFieldValue.dat")
    t = inv[:, 0]
    dt = np.diff(np.r_[0, t])
    ps = {}
    for patch in ["inlet", "outlet", "bottom", "top"]:
        a = history(case, "adv_" + patch, "surfaceFieldValue.dat")
        df = history(case, "diff_" + patch, "surfaceFieldValue.dat")
        q = history(case, "flow_" + patch, "surfaceFieldValue.dat")
        assert all(np.array_equal(v[:, 0], t) for v in [a, df, q])
        ps[patch] = np.c_[a[:, 1] - m["D"] * df[:, 1], q[:, 1]]
    total = sum(v[:, 0] for v in ps.values())
    injected = np.cumsum(dt * sum(np.maximum(-v[:, 0], 0) for v in ps.values()))
    residual = inv[:, 1] - mass0 + np.cumsum(dt * total)
    denom = np.maximum(max(mass0, 1e-30), injected)
    relative = abs(residual) / denom
    log = (case / "log.solver").read_text()
    logtimes = np.array([float(v) for v in re.findall(r"^Time = (\S+)", log, re.M)])
    assert len(t) == len(logtimes) and np.array_equal(t, logtimes)
    end = bool(re.search(r"^End\s*$", log, re.M)) and abs(t[-1] - m["end"]) < 1e-8
    error = mean - reference
    peakref = float(reference[-1].max())
    rms = float(np.sqrt(np.mean(error[-1] ** 2)))
    l2 = float(np.linalg.norm(error[-1]) / max(np.linalg.norm(reference[-1]), 1e-30))
    maxabs = float(abs(error).max())
    analytic = (
        gaussian_average(xc, m["dx"], m["end"], m["u"])
        if m["kind"] == "pulse"
        else None
    )
    sourceerr = (
        float(
            np.max(abs(ps["inlet"][:, 0] + m["u"] * m["B"] * m["H"]))
            / (m["u"] * m["B"] * m["H"])
        )
        if m["kind"] == "source"
        else None
    )
    result = dict(
        name=case.name,
        kind=m["kind"],
        nx=m["nx"],
        nz=m["nz"],
        dx=m["dx"],
        dt=m["dt"],
        end=m["end"],
        L=m["L"],
        H=m["H"],
        B=m["B"],
        D=m["D"],
        u=m["u"],
        steps=len(t),
        all_steps_logged=True,
        end_reached=bool(end),
        inputs_unchanged=fingerprint(case) == m["input_sha256"],
        same_grid_same_scheme=dict(
            final_RMSE=rms,
            final_relative_L2=l2,
            max_absolute_all_saved_times=maxabs,
            peak_1D=peakref,
            peak_OpenFOAM=float(mean[-1].max()),
            peak_relative_difference=float(abs(mean[-1].max() - peakref) / peakref),
        ),
        legacy_explicit_comparator=dict(
            final_relative_L2=float(
                np.linalg.norm(mean[-1] - explicit[-1])
                / max(np.linalg.norm(explicit[-1]), 1e-30)
            ),
            peak=float(explicit[-1].max()),
            note="Same PDE/space/BC, forward Euler via existing scalar_flux; main matched1D reference uses backward Euler like OpenFOAM.",
        ),
        analytic_pulse=(
            None
            if analytic is None
            else dict(
                OF_relative_L2=float(
                    np.linalg.norm(mean[-1] - analytic) / np.linalg.norm(analytic)
                ),
                oneD_relative_L2=float(
                    np.linalg.norm(reference[-1] - analytic) / np.linalg.norm(analytic)
                ),
                reference="Infinite-line Gaussian cell-average; boundaries >6 standard deviations from centre at600s, finite-boundary mismatch negligible compared with discretization error.",
            )
        ),
        maximum_relative_budget_residual=float(relative.max()),
        final_inventory=float(inv[-1, 1]),
        initial_inventory=mass0,
        max_vertical_concentration_range=zvariation,
        source_total_flux_relative_error=sourceerr,
        Cmin=float(min(c.min() for c in allc)),
        Cmax=float(max(c.max() for c in allc)),
        oneD_max_absolute_budget_residual=float(abs(refledger[:, 2]).max()),
        legacy_explicit_max_absolute_budget_residual=maxE,
    )
    result["passed"] = bool(
        end
        and result["inputs_unchanged"]
        and relative.max() < 1e-6
        and l2 < 1e-6
        and zvariation < 1e-7
        and (sourceerr is None or sourceerr < 1e-9)
    )
    np.savez_compressed(
        OUT / (case.name + ".npz"),
        x=xs,
        t=ts,
        OF=mean,
        oneD=reference,
        legacy_explicit=explicit,
        analytic=np.array([]) if analytic is None else analytic,
        OF_budget=np.c_[t, inv[:, 1], residual, relative],
        oneD_budget=refledger,
    )
    (OUT / (case.name + ".json")).write_text(
        json.dumps(result, indent=2), encoding="utf8"
    )
    with (OUT / (case.name + "_final.csv")).open(
        "w", encoding="utf-8-sig", newline=""
    ) as f:
        w = csv.writer(f)
        w.writerow(
            ["x_m", "OpenFOAM_Cstar", "Python1D_BE_Cstar", "legacy_FE_Cstar"]
            + (["analytic_Cstar"] if analytic is not None else [])
        )
        w.writerows(
            np.c_[xs, mean[-1], reference[-1], explicit[-1]]
            if analytic is None
            else np.c_[xs, mean[-1], reference[-1], explicit[-1], analytic]
        )
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="동일 조건의 1D·OpenFOAM 수송 결과 비교")
    parser.add_argument("names", nargs="+", help="계산 폴더 이름")
    args = parser.parse_args()
    for name in args.names:
        r = evaluate(CASES / name)
        print(json.dumps(r, ensure_ascii=False), flush=True)
        if not r["passed"]:
            raise RuntimeError(f"기준 비교 실패: {name}")
