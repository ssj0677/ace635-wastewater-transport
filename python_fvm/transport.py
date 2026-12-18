"""농도 방정식: BE + 상류 행렬 + van Leer 제한 플럭스 보정."""

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu
from .grid import diffusion_matrix, net_outflow


def advection_matrix(grid, qx, qz):
    ids = np.arange(grid.nx * grid.nz).reshape(grid.nz, grid.nx)
    owner = np.r_[ids[:, :-1].ravel(), ids[:-1].ravel()]
    neighbor = np.r_[ids[:, 1:].ravel(), ids[1:].ravel()]
    flux = np.r_[qx[:, 1:-1].ravel(), qz[1:-1].ravel()]
    positive, negative = np.maximum(flux, 0), np.maximum(-flux, 0)
    rows = np.r_[owner, owner, neighbor, neighbor]
    cols = np.r_[owner, neighbor, owner, neighbor]
    values = np.r_[positive, -negative, -positive, negative]
    return coo_matrix((values, (rows, cols)), shape=(grid.nx * grid.nz,) * 2).tocsc()


def van_leer_ratio(projected_gradient, difference):
    """OpenFOAM NVDTVD의 기울기비와 vanLeer 제한식."""
    large = abs(projected_gradient) >= 1000 * abs(difference)
    r = np.empty_like(difference)
    r[large] = (
        2000 * np.sign(projected_gradient[large]) * np.sign(difference[large]) - 1
    )
    r[~large] = 2 * projected_gradient[~large] / difference[~large] - 1
    return (r + abs(r)) / (1 + abs(r))


class Transport:
    def __init__(self, grid, diffusivity, source_fraction, port_mask):
        self.grid = grid
        self.diffusivity = diffusivity
        self.source_fraction = source_fraction
        self.port_mask = port_mask
        self.diffusion = diffusion_matrix(grid.x, grid.z, grid.dx, grid.dz, diffusivity)

    def correction_fluxes(self, c, qx, qz):
        g = self.grid
        # 선형 면 보간에서 Gauss 셀 기울기 계산.
        central_x = (g.dx[1:] * c[:, :-1] + g.dx[:-1] * c[:, 1:]) / (
            g.dx[1:] + g.dx[:-1]
        )
        central_z = 0.5 * (c[:-1] + c[1:])
        faces_x = np.c_[c[:, 0], central_x, np.where(qx[:, -1] >= 0, c[:, -1], 0.0)]
        bottom = c[0].copy()
        bottom[self.port_mask] = (
            self.source_fraction + (1 - self.source_fraction) * c[0, self.port_mask]
        )
        faces_z = np.vstack([bottom, central_z, c[-1]])
        grad_x = np.diff(faces_x, axis=1) / g.dx
        grad_z = np.diff(faces_z, axis=0) / g.dz[:, None]

        fx, fz = qx[:, 1:-1], qz[1:-1]
        upwind_x = np.where(fx >= 0, c[:, :-1], c[:, 1:])
        upwind_z = np.where(fz >= 0, c[:-1], c[1:])
        projected_x = np.diff(g.x) * np.where(fx >= 0, grad_x[:, :-1], grad_x[:, 1:])
        projected_z = np.diff(g.z)[:, None] * np.where(fz >= 0, grad_z[:-1], grad_z[1:])
        limiter_x = van_leer_ratio(projected_x, np.diff(c, axis=1))
        limiter_z = van_leer_ratio(projected_z, np.diff(c, axis=0))
        correction_x, correction_z = np.zeros_like(qx), np.zeros_like(qz)
        correction_x[:, 1:-1] = fx * limiter_x * (central_x - upwind_x)
        correction_z[1:-1] = fz * limiter_z * (central_z - upwind_z)
        return correction_x, correction_z

    def advance(self, old_c, u, w, dt, max_iterations=12, tolerance=1e-10):
        g = self.grid
        qx, qz = g.fluxes(u, w)
        boundary_diagonal = np.zeros_like(old_c)
        boundary_diagonal[:, -1] = np.maximum(qx[:, -1], 0.0)
        # 출구로 역류할 때 C=0: 확산 경계 기여도 포함.
        boundary_diagonal[:, -1] += (
            (qx[:, -1] < 0) * self.diffusivity * g.dz / (g.dx[-1] / 2)
        )
        matrix = (
            self.diffusion
            + advection_matrix(g, qx, qz)
            + diags((g.volume / dt + boundary_diagonal).ravel())
        )
        solver = splu(matrix)
        source = np.zeros_like(old_c)
        source[0] = qz[0]  # 이류+확산을 합친 총 방류 공급량, Ceff*=1.
        fixed_rhs = g.volume / dt * old_c + source
        c = old_c.copy()
        for iteration in range(max_iterations):
            correction_x, correction_z = self.correction_fluxes(c, qx, qz)
            rhs = fixed_rhs - net_outflow(correction_x, correction_z)
            new_c = solver.solve(rhs.ravel()).reshape(c.shape)
            change = np.max(abs(new_c - c))
            c = new_c
            if change < tolerance:
                break
        outward = np.maximum(qx[:, -1], 0.0) * c[:, -1]
        outward += (qx[:, -1] < 0) * self.diffusivity * g.dz / (g.dx[-1] / 2) * c[:, -1]
        return c, float(outward.sum()), iteration + 1, float(change)
