"""주기 경계의 1D 이류·확산: FVM·P1 FEM과 BE·CN 비교."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import diags, lil_matrix
from scipy.sparse.linalg import splu


@dataclass(frozen=True)
class TransportProblem:
    """1D 검증 조건."""

    domain_length: float = 400.0  # L: 계산 영역 길이 [m]
    velocity: float = 0.02  # U: 오른쪽으로 흐르는 일정 유속 [m/s]
    diffusivity: float = 0.5  # D: 농도 확산계수 [m²/s]
    end_time: float = 600.0  # 결과를 비교할 시각 [s]
    wave_mode: int = 4  # 영역에 사인파 네 주기 배치

    @property
    def wave_number(self):
        """k = 2πm/L."""
        return 2 * np.pi * self.wave_mode / self.domain_length


def relative_l2_percent(calculated, reference):
    """배열 전체의 상대 오차 [%]. 균일 셀에서는 같은 셀 부피가 약분됩니다."""
    denominator = np.linalg.norm(reference)
    if denominator == 0:
        raise ValueError("기준값 전체가 0이면 상대 L2 오차를 정의할 수 없습니다.")
    return float(100 * np.linalg.norm(calculated - reference) / denominator)


def cell_centers(problem, cell_count):
    """[0,h], [h,2h], ... 셀의 중심: h/2, 3h/2, ."""
    spacing = problem.domain_length / cell_count
    positions = (np.arange(cell_count) + 0.5) * spacing
    return spacing, positions


def exact_cell_averages(problem, positions, spacing, time):
    """이류·확산 해석해의 셀 평균. 검증값은 배경 대비 변동량."""
    k = problem.wave_number
    average_factor = np.sinc(k * spacing / (2 * np.pi))
    amplitude = np.exp(-problem.diffusivity * k * k * time)
    shifted_wave = np.sin(k * (positions - problem.velocity * time))
    return amplitude * shifted_wave * average_factor


def fvm_neighbor_coefficients(spacing, velocity, diffusivity, scheme):
    """왼쪽·현재·오른쪽 셀의 계수. dc/dt + Kc = 0 기준."""
    if scheme == "upwind":
        if velocity < 0:
            raise ValueError("이 1D 상류 계수는 양의 유속 기준입니다.")
        left = -velocity / spacing - diffusivity / spacing**2
        center = velocity / spacing + 2 * diffusivity / spacing**2
        right = -diffusivity / spacing**2
    elif scheme == "centered":
        left = -velocity / (2 * spacing) - diffusivity / spacing**2
        center = 2 * diffusivity / spacing**2
        right = velocity / (2 * spacing) - diffusivity / spacing**2
    else:
        raise ValueError("scheme은 upwind 또는 centered를 사용하세요.")
    return left, center, right


def build_fvm_matrices(cell_count, spacing, velocity, diffusivity, scheme):
    """셀별 이웃 관계를 M dc/dt + Kc = 0으로 조립. 체적으로 나눠 M = I."""
    mass_matrix = diags(np.ones(cell_count), format="csc")
    transport_matrix = lil_matrix((cell_count, cell_count))
    left, center, right = fvm_neighbor_coefficients(
        spacing, velocity, diffusivity, scheme
    )
    for cell in range(cell_count):
        # 첫 셀과 마지막 셀을 연결하는 주기 경계.
        left_cell = (cell - 1) % cell_count
        right_cell = (cell + 1) % cell_count
        transport_matrix[cell, left_cell] = left
        transport_matrix[cell, cell] = center
        transport_matrix[cell, right_cell] = right
    return mass_matrix, transport_matrix.tocsc()


def build_fem_matrices(cell_count, spacing, velocity, diffusivity):
    """선형 요소의 질량·이류·확산 행렬 조립."""
    mass_matrix = lil_matrix((cell_count, cell_count))
    transport_matrix = lil_matrix((cell_count, cell_count))

    for element in range(cell_count):
        # 한 요소의 왼쪽 절점과 오른쪽 절점. 마지막도 첫 절점과 연결합니다.
        node_ids = [element, (element + 1) % cell_count]

        local_mass = spacing / 6 * np.array([[2.0, 1.0], [1.0, 2.0]])
        local_diffusion = diffusivity / spacing * np.array([[1.0, -1.0], [-1.0, 1.0]])
        local_advection = velocity / 2 * np.array([[-1.0, 1.0], [-1.0, 1.0]])
        local_transport = local_diffusion + local_advection

        # 작은 2×2 행렬을 해당 절점 위치의 전체 행렬에 더합니다.
        for local_row in range(2):
            for local_column in range(2):
                global_row = node_ids[local_row]
                global_column = node_ids[local_column]
                mass_matrix[global_row, global_column] += local_mass[
                    local_row, local_column
                ]
                transport_matrix[global_row, global_column] += local_transport[
                    local_row, local_column
                ]

    return mass_matrix.tocsc(), transport_matrix.tocsc()


def make_implicit_stepper(mass_matrix, transport_matrix, time_step, time_method):
    """A c_new = B c_old의 A를 LU 분해하여 재사용."""
    if time_method == "BE":
        theta = 1.0
    elif time_method == "CN":
        theta = 0.5
    else:
        raise ValueError("시간 방법은 BE 또는 CN을 사용하세요.")

    next_time_matrix = mass_matrix + theta * time_step * transport_matrix
    current_time_matrix = mass_matrix - (1 - theta) * time_step * transport_matrix
    linear_solver = splu(next_time_matrix)
    return linear_solver, current_time_matrix


def exact_discrete_time_reference(problem, cell_count, spacing, method):
    """동일 공간 격자에서 exp(-λt)로 구한 시간 오차 기준."""
    k = problem.wave_number
    speed = problem.velocity
    diffusion = problem.diffusivity

    if method == "FEM P1":
        nodes = np.arange(cell_count) * spacing
        numerator = 4 * diffusion * np.sin(k * spacing / 2) ** 2 / spacing
        numerator += 1j * speed * np.sin(k * spacing)
        denominator = spacing * (2 + np.cos(k * spacing)) / 3
        decay_rate = numerator / denominator
        nodal_values = np.imag(np.exp(1j * k * nodes - decay_rate * problem.end_time))
        return (nodal_values + np.roll(nodal_values, -1)) / 2

    _, positions = cell_centers(problem, cell_count)
    diffusion_rate = 4 * diffusion * np.sin(k * spacing / 2) ** 2 / spacing**2
    if method == "FVM upwind":
        advection_rate = speed / spacing * (1 - np.exp(-1j * k * spacing))
    else:
        advection_rate = 1j * speed * np.sin(k * spacing) / spacing
    decay_rate = diffusion_rate + advection_rate
    values = np.imag(np.exp(1j * k * positions - decay_rate * problem.end_time))
    return values * np.sinc(k * spacing / (2 * np.pi))


def solve_transport(
    cell_count, time_step, method="FVM centered", time_method="BE", problem=None
):
    """행렬 조립, 시간 적분, 해석해 오차 계산."""
    if problem is None:
        problem = TransportProblem()
    if cell_count < 3 or time_step <= 0 or problem.end_time <= 0:
        raise ValueError("셀 수는 3 이상, 시간 간격과 종료 시각은 양수로 지정하세요.")
    step_count = round(problem.end_time / time_step)
    if not np.isclose(step_count * time_step, problem.end_time, rtol=1e-12, atol=1e-10):
        raise ValueError("종료 시각이 시간 간격으로 나누어떨어지도록 설정하세요.")

    spacing, positions = cell_centers(problem, cell_count)

    if method == "FEM P1":
        mass_matrix, transport_matrix = build_fem_matrices(
            cell_count, spacing, problem.velocity, problem.diffusivity
        )
        node_positions = np.arange(cell_count) * spacing
        concentration = np.sin(problem.wave_number * node_positions)
    else:
        schemes = {"FVM upwind": "upwind", "FVM centered": "centered"}
        if method not in schemes:
            raise ValueError(f"지원하지 않는 방법: {method}")
        mass_matrix, transport_matrix = build_fvm_matrices(
            cell_count, spacing, problem.velocity, problem.diffusivity, schemes[method]
        )
        concentration = exact_cell_averages(problem, positions, spacing, time=0)

    linear_solver, current_time_matrix = make_implicit_stepper(
        mass_matrix, transport_matrix, time_step, time_method
    )

    for step in range(step_count):
        right_hand_side = current_time_matrix @ concentration
        next_concentration = linear_solver.solve(right_hand_side)
        concentration = next_concentration

    if method == "FEM P1":
        # P1 직선의 셀 평균 = 양 끝 절점 값의 평균.
        concentration = (concentration + np.roll(concentration, -1)) / 2

    analytical = exact_cell_averages(problem, positions, spacing, problem.end_time)
    same_grid_reference = exact_discrete_time_reference(
        problem, cell_count, spacing, method
    )
    metrics = {
        "method": method,
        "cell_count": cell_count,
        "spacing_m": spacing,
        "time_step_s": time_step,
        "time_method": time_method,
        "L2_percent": relative_l2_percent(concentration, analytical),
        "temporal_L2_percent": relative_l2_percent(concentration, same_grid_reference),
        "spatial_reference_L2_percent": relative_l2_percent(
            same_grid_reference, analytical
        ),
        "Courant": problem.velocity * time_step / spacing,
        "Fourier": problem.diffusivity * time_step / spacing**2,
        "cell_Peclet": problem.velocity * spacing / problem.diffusivity,
    }
    return metrics, positions, concentration, analytical
