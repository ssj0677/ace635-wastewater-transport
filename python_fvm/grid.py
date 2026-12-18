"""셀 중심에는 압력·농도, 셀 면에는 수평·수직 유속을 저장."""

from dataclasses import dataclass
import numpy as np
from scipy.sparse import coo_matrix
from openfoam.build_case import WindProblem
from openfoam.mesh import design_mesh


@dataclass
class Grid:
    xe: np.ndarray
    ze: np.ndarray

    def __post_init__(self):
        if len(self.xe) < 4 or len(self.ze) < 4:
            raise ValueError("각 방향에 최소 3개 셀이 필요합니다.")
        if np.any(np.diff(self.xe) <= 0) or np.any(np.diff(self.ze) <= 0):
            raise ValueError("셀 경계 좌표는 증가해야 합니다.")
        if not np.allclose(
            np.diff(self.ze), np.diff(self.ze)[0], rtol=1e-12, atol=1e-12
        ):
            raise ValueError("현재 솔버는 비균일 x·균일 z 격자를 사용합니다.")

    @classmethod
    def from_problem(cls, problem):
        mesh = design_mesh(
            problem.length_m,
            problem.height_m,
            problem.source_end_m,
            problem.source_width_m,
            refinement=problem.refinement,
        )
        return cls(
            np.r_[0.0, np.cumsum(mesh["x_widths_m"])],
            np.linspace(0.0, problem.height_m, mesh["nz_eff"] + 1),
        )

    @property
    def dx(self):
        return np.diff(self.xe)

    @property
    def dz(self):
        return np.diff(self.ze)

    @property
    def x(self):
        return (self.xe[1:] + self.xe[:-1]) / 2

    @property
    def z(self):
        return (self.ze[1:] + self.ze[:-1]) / 2

    @property
    def nx(self):
        return len(self.x)

    @property
    def nz(self):
        return len(self.z)

    @property
    def volume(self):
        return self.dz[:, None] * self.dx[None, :]

    def port_mask(self, problem):
        return (self.x > problem.source_end_m - problem.source_width_m) & (
            self.x < problem.source_end_m
        )

    def fluxes(self, u, w):
        return u * self.dz[:, None], w * self.dx[None, :]


def net_outflow(qx, qz):
    """각 셀의 동−서 유량과 위−아래 유량의 합."""
    return np.diff(qx, axis=1) + np.diff(qz, axis=0)


def diffusion_matrix(x, z, widths, heights, coefficient):
    """공유 면의 두 셀에 같은 G=D×면적/거리 계수를 반대 방향으로 조립."""
    nz, nx = len(z), len(x)
    ids = np.arange(nz * nx).reshape(nz, nx)
    owner = np.r_[ids[:, :-1].ravel(), ids[:-1].ravel()]
    neighbor = np.r_[ids[:, 1:].ravel(), ids[1:].ravel()]
    conductance = np.r_[
        (coefficient * heights[:, None] / np.diff(x)[None, :]).ravel(),
        (coefficient * widths[None, :] / np.diff(z)[:, None]).ravel(),
    ]
    rows = np.r_[owner, owner, neighbor, neighbor]
    cols = np.r_[owner, neighbor, owner, neighbor]
    data = np.r_[conductance, -conductance, -conductance, conductance]
    return coo_matrix((data, (rows, cols)), shape=(nz * nx, nz * nx)).tocsc()
