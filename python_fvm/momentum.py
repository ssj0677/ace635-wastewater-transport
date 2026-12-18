"""BE 점성 풀이, 운동량 이류, 압력 보정. 배열 u[z,x면], w[z면,x]."""

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from .grid import diffusion_matrix, net_outflow


def pressure_gradient(grid, p):
    return (
        np.diff(p, axis=1) / np.diff(grid.x)[None, :],
        np.diff(p, axis=0) / np.diff(grid.z)[:, None],
    )


def between_nodes(values, gradient, positions, faces, flux, axis):
    """상류 절점의 값에 그 절점에서 면까지의 선형 변화를 더함."""
    if axis == 1:
        left = values[:, :-1] + gradient[:, :-1] * (faces - positions[:-1])
        right = values[:, 1:] + gradient[:, 1:] * (faces - positions[1:])
    else:
        left = values[:-1] + gradient[:-1] * (faces - positions[:-1])[:, None]
        right = values[1:] + gradient[1:] * (faces - positions[1:])[:, None]
    return np.where(flux >= 0, left, right)


def momentum_advection(grid, u, w):
    """두 유속 검사체적의 보존형 운동량 플럭스 차이."""
    dx, dz = grid.dx, grid.dz[0]
    # 수평 유속 검사체적: 경계가 원래 셀 중심을 통과.
    fx_u = 0.5 * (u[:, :-1] + u[:, 1:]) * dz
    fz_u = 0.5 * (w[:, :-1] * dx[:-1] + w[:, 1:] * dx[1:])
    ux = np.gradient(u, grid.xe, axis=1, edge_order=2)
    face_u_x = between_nodes(u, ux, grid.xe, grid.x, fx_u, 1)
    interior_u = u[:, 1:-1]
    uz = np.gradient(interior_u, grid.z, axis=0, edge_order=2)
    face_u_z = np.zeros_like(fz_u)
    face_u_z[1:-1] = between_nodes(interior_u, uz, grid.z, grid.ze[1:-1], fz_u[1:-1], 0)
    adv_u = net_outflow(fx_u * face_u_x, fz_u * face_u_z)

    # 수직 유속 검사체적: 경계가 원래 셀 중심을 통과.
    fx_w = 0.5 * (u[:-1] + u[1:]) * dz
    fz_w = 0.5 * (w[:-1] + w[1:]) * dx
    wz = np.gradient(w, grid.ze, axis=0, edge_order=2)
    face_w_z = between_nodes(w, wz, grid.ze, grid.z, fz_w, 0)
    interior_w = w[1:-1]
    wx = np.gradient(interior_w, grid.x, axis=1, edge_order=2)
    face_w_x = np.zeros_like(fx_w)
    face_w_x[:, 1:-1] = between_nodes(
        interior_w, wx, grid.x, grid.xe[1:-1], fx_w[:, 1:-1], 1
    )
    face_w_x[:, -1] = np.where(fx_w[:, -1] >= 0, interior_w[:, -1], 0.0)
    adv_w = net_outflow(fx_w * face_w_x, fz_w * face_w_z)
    return adv_u, adv_w


class Momentum:
    def __init__(self, grid, viscosity, surface_gradient, bottom_velocity):
        self.grid = grid
        dz = grid.dz[0]
        u_width = np.diff(grid.x)
        self.volume_u = dz * np.broadcast_to(u_width, (grid.nz, grid.nx - 1))
        self.volume_w = dz * np.broadcast_to(grid.dx, (grid.nz - 1, grid.nx))
        ku = diffusion_matrix(grid.xe[1:-1], grid.z, u_width, grid.dz, viscosity)
        kw = diffusion_matrix(
            grid.x, grid.ze[1:-1], grid.dx, np.full(grid.nz - 1, dz), viscosity
        )
        du = np.zeros_like(self.volume_u)
        dw = np.zeros_like(self.volume_w)
        # u=0: 왼쪽·바닥. 수면은 du/dz=gamma. 출구는 영 기울기.
        du[:, 0] += viscosity * dz / grid.dx[0]
        du[0] += viscosity * u_width / (dz / 2)
        # w: 왼쪽 0, 바닥의 방류 유속, 수면 0.
        dw[:, 0] += viscosity * dz / (grid.dx[0] / 2)
        dw[0] += viscosity * grid.dx / dz
        dw[-1] += viscosity * grid.dx / dz
        self.ku = ku + diags(du.ravel())
        self.kw = kw + diags(dw.ravel())
        self.boundary_u = np.zeros_like(du)
        self.boundary_u[-1] = viscosity * surface_gradient * u_width
        self.boundary_w = np.zeros_like(dw)
        self.boundary_w[0] = viscosity * grid.dx / dz * bottom_velocity
        self.bottom_velocity = bottom_velocity
        self.cached_dt = None
        self.cached_w_dt = None
        self.cached_outlet_inflow = None
        self.outlet_w_conductance = viscosity * dz / (grid.dx[-1] / 2)
        # -laplacian(p): 오른쪽 p=0, 다른 면의 압력 보정 기울기는 0.
        kp = diffusion_matrix(grid.x, grid.z, grid.dx, grid.dz, 1.0)
        dp = np.zeros((grid.nz, grid.nx))
        dp[:, -1] = grid.dz / (grid.dx[-1] / 2)
        self.pressure_solver = splu(kp + diags(dp.ravel()))

    def prepare_time_matrices(self, dt, outlet_inflow):
        if self.cached_dt != dt:
            self.solve_u = splu(self.ku + diags(self.volume_u.ravel() / dt))
            self.cached_dt = dt
        if (
            self.cached_w_dt != dt
            or self.cached_outlet_inflow is None
            or not np.array_equal(outlet_inflow, self.cached_outlet_inflow)
        ):
            # 압력 출구로 역류할 때 접선 유속 w=0, 유출할 때는 0 기울기.
            boundary_diagonal = np.zeros_like(self.volume_w)
            boundary_diagonal[:, -1] = self.outlet_w_conductance * outlet_inflow
            matrix_w = self.kw + diags((self.volume_w / dt + boundary_diagonal).ravel())
            self.solve_w = splu(matrix_w)
            self.cached_w_dt = dt
            self.cached_outlet_inflow = outlet_inflow.copy()

    def project(self, u, w, dt):
        grid = self.grid
        qx, qz = grid.fluxes(u, w)
        rhs = -net_outflow(qx, qz).ravel() / dt
        correction = self.pressure_solver.solve(rhs).reshape(grid.nz, grid.nx)
        gx, gz = pressure_gradient(grid, correction)
        u[:, 1:-1] -= dt * gx
        u[:, -1] -= dt * (0.0 - correction[:, -1]) / (grid.dx[-1] / 2)
        w[1:-1] -= dt * gz
        return u, w, correction

    def advance(self, old_u, old_w, old_p, dt, max_iterations=12, tolerance=1e-9):
        """이전 시각 값은 고정하고, 같은 시각의 유속·압력을 반복해서 맞춤."""
        grid = self.grid
        u, w, p = old_u.copy(), old_w.copy(), old_p.copy()
        for iteration in range(max_iterations):
            outlet_inflow = 0.5 * (u[:-1, -1] + u[1:, -1]) < 0
            self.prepare_time_matrices(dt, outlet_inflow)
            adv_u, adv_w = momentum_advection(grid, u, w)
            gx, gz = pressure_gradient(grid, p)
            rhs_u = (
                self.volume_u / dt * old_u[:, 1:-1]
                - adv_u
                - self.volume_u * gx
                + self.boundary_u
            )
            rhs_w = (
                self.volume_w / dt * old_w[1:-1]
                - adv_w
                - self.volume_w * gz
                + self.boundary_w
            )
            predicted_u, predicted_w = np.zeros_like(u), np.zeros_like(w)
            predicted_u[:, 1:-1] = self.solve_u.solve(rhs_u.ravel()).reshape(
                self.volume_u.shape
            )
            predicted_u[:, -1] = predicted_u[:, -2]
            predicted_w[1:-1] = self.solve_w.solve(rhs_w.ravel()).reshape(
                self.volume_w.shape
            )
            predicted_w[0] = self.bottom_velocity
            new_u, new_w, dp = self.project(predicted_u, predicted_w, dt)
            change = max(np.max(abs(new_u - u)), np.max(abs(new_w - w)))
            u, w, p = new_u, new_w, p + dp
            if iteration >= 1 and change < tolerance:
                break
        return u, w, p, iteration + 1, float(change)
