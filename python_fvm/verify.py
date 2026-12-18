"""압력 보정·점성·이류확산 연산자를 해석해와 별도로 확인."""

from pathlib import Path
import json
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.linalg import expm
from scipy.special import erf
from .grid import Grid, diffusion_matrix, net_outflow
from .momentum import Momentum
from .transport import Transport


def relative_l2(a, b, volume):
    return float(100 * np.sqrt(np.sum(volume * (a - b) ** 2) / np.sum(volume * b * b)))


def poisson_test(n):
    g = Grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
    m = Momentum(g, 0.005, 0.0, np.zeros(n))
    kx, kz = np.pi / 2, np.pi
    exact = (
        np.cos(kz * g.z[:, None])
        * np.sinc(kz * g.dz[:, None] / (2 * np.pi))
        * np.cos(kx * g.x)
        * np.sinc(kx * g.dx / (2 * np.pi))
    )
    rhs = (kx * kx + kz * kz) * exact * g.volume
    computed = m.pressure_solver.solve(rhs.ravel()).reshape(n, n)
    return dict(n=n, L2_percent=relative_l2(computed, exact, g.volume))


def projection_test():
    g = Grid(np.linspace(0, 4, 41), np.linspace(0, 2, 21))
    bottom = np.zeros(g.nx)
    bottom[10:14] = 0.03
    m = Momentum(g, 0.005, 0.0216, bottom)
    rng = np.random.default_rng(2026)
    u = rng.normal(0, 0.01, (g.nz, g.nx + 1))
    w = rng.normal(0, 0.01, (g.nz + 1, g.nx))
    u[:, 0] = 0.0
    w[0] = bottom
    w[-1] = 0.0
    u, w, p = m.project(u, w, 0.25)
    qx, qz = g.fluxes(u, w)
    divergence = float(np.max(abs(net_outflow(qx, qz) / g.volume)))
    flow_error = float(abs(qx[:, -1].sum() - qz[0].sum()))
    assert divergence < 1e-10 and flow_error < 1e-12
    return dict(max_divergence=divergence, outlet_minus_source=flow_error)


def shear_test(nz, dt):
    H, nu, gamma, T = 2.0, 0.005, 0.0216, 600.0
    dz = H / nz
    z = (np.arange(nz) + 0.5) * dz
    K = diffusion_matrix(np.array([0.5]), z, np.ones(1), np.full(nz, dz), nu)
    boundary = np.zeros(nz)
    boundary[0] = nu / (dz / 2)
    K = K + diags(boundary)
    source = np.zeros(nz)
    source[-1] = nu * gamma
    solver = splu(K + diags(np.full(nz, dz / dt)))
    velocity = np.zeros(nz)
    for step in range(round(T / dt)):
        velocity = solver.solve(dz / dt * velocity + source)
    k = (np.arange(200) + 0.5) * np.pi / H
    sin_average = np.sin(z[:, None] * k) * np.sinc(k * dz / (2 * np.pi))
    exact = gamma * z - 2 * gamma / H * np.sum(
        (-1.0) ** np.arange(200) / k**2 * sin_average * np.exp(-nu * k * k * T), axis=1
    )
    steady = splu(K).solve(source)
    same_grid = steady - expm(-K.toarray() / dz * T) @ steady
    return dict(
        nz=nz,
        dt=dt,
        L2_percent=relative_l2(velocity, exact, dz),
        temporal_L2_percent=relative_l2(velocity, same_grid, dz),
    )


def transport_test(nx, dt=0.005):
    g = Grid(np.linspace(0, 40, nx + 1), np.linspace(0, 2, 5))
    U, D, T, sigma, center = 1.0, 0.05, 10.0, 1.0, 10.0
    transport = Transport(g, D, 0.0, np.zeros(nx, dtype=bool))
    u = np.ones((g.nz, nx + 1)) * U
    w = np.zeros((g.nz + 1, nx))

    def gaussian(t):
        spread = np.sqrt(sigma * sigma + 2 * D * t)
        mid = center + U * t
        values = (
            sigma
            * np.sqrt(np.pi / 2)
            / g.dx
            * (
                erf((g.xe[1:] - mid) / (np.sqrt(2) * spread))
                - erf((g.xe[:-1] - mid) / (np.sqrt(2) * spread))
            )
        )
        return np.broadcast_to(values, (g.nz, nx)).copy()

    c = gaussian(0)
    initial = float(np.sum(c * g.volume))
    out = 0.0
    for step in range(round(T / dt)):
        c, flux, _, _ = transport.advance(c, u, w, dt)
        out += dt * flux
    residual = abs(np.sum(c * g.volume) + out - initial) / initial
    assert residual < 1e-10
    return dict(
        nx=nx,
        dt=dt,
        L2_percent=relative_l2(c, gaussian(T), g.volume),
        budget_relative=float(residual),
    )


def run(output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    pressure = [poisson_test(n) for n in [12, 24, 48]]
    projection = projection_test()
    shear = [shear_test(64, dt) for dt in [1.0, 0.5, 0.25, 0.125]]
    transport = [transport_test(n) for n in [80, 160, 320]]
    transport_time = [transport_test(320, dt) for dt in [0.05, 0.025, 0.0125, 0.00625]]
    assert all(
        a["L2_percent"] > b["L2_percent"] for a, b in zip(pressure, pressure[1:])
    )
    assert all(
        a["temporal_L2_percent"] > b["temporal_L2_percent"]
        for a, b in zip(shear, shear[1:])
    )
    assert all(
        a["L2_percent"] > b["L2_percent"] for a, b in zip(transport, transport[1:])
    )
    assert transport[-1]["L2_percent"] < 3.0
    assert all(
        a["L2_percent"] > b["L2_percent"]
        for a, b in zip(transport_time, transport_time[1:])
    )
    result = dict(
        pressure_poisson=pressure,
        projection=projection,
        shear_diffusion=shear,
        advection_diffusion=transport,
        advection_diffusion_time=transport_time,
        passed=True,
        scope="Component verification; shear test uses the shared viscous operator, not the complete 2D wind boundary geometry.",
    )
    (output / "verification.json").write_text(
        json.dumps(result, indent=2), encoding="utf8"
    )
    print(json.dumps(result, indent=2), flush=True)
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args().output)
