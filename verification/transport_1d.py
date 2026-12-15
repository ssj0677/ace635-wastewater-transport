"""학생용 1D 이류·확산 계산: 공간을 행렬로, 시간을 연립방정식으로.

읽는 순서
1. TransportProblem: 문제의 조건.
2. build_fvm_matrices: 이웃 셀의 계수를 한 줄씩 넣는 곳.
3. build_fem_matrices: 작은 요소 행렬을 전체 행렬에 더하는 곳.
4. make_implicit_stepper: BE 또는 CN의 A, B 행렬을 만드는 곳.
5. solve_transport: A @ 다음농도 = B @ 현재농도를 반복해서 푸는 곳.

본문 15–17쪽의 Methods, 21–23쪽의 Results와 연결됩니다.
이 파일은 유속 U를 미리 정합니다. 실제 방류의 유속·압력 계산은
openfoam 폴더의 입력을 받은 OpenFOAM 솔버가 별도로 수행합니다.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import diags, lil_matrix
from scipy.sparse.linalg import splu


@dataclass(frozen=True)
class TransportProblem:
    """발표에 사용한 물리 조건. 공간·시간 시험에서 이 값은 고정합니다."""

    domain_length: float = 400.0       # L: 계산 영역 길이 [m]
    velocity: float = 0.02             # U: 오른쪽으로 흐르는 일정 유속 [m/s]
    diffusivity: float = 0.5           # D: 농도 확산계수 [m²/s]
    end_time: float = 600.0            # 결과를 비교할 시각 [s]
    wave_mode: int = 4                 # 영역에 사인파 네 주기 배치

    @property
    def wave_number(self):
        """k=2π×모드/L. 격자 크기가 아니라, 처음 정한 파형의 간격입니다."""
        return 2 * np.pi * self.wave_mode / self.domain_length


def relative_l2_percent(calculated, reference):
    """배열 전체의 상대 오차 [%]. 균일 셀에서는 같은 셀 부피가 약분됩니다."""
    denominator = np.linalg.norm(reference)
    if denominator == 0:
        raise ValueError("기준값 전체가 0이면 상대 L2 오차를 정의할 수 없습니다.")
    return float(100 * np.linalg.norm(calculated - reference) / denominator)


def cell_centers(problem, cell_count):
    """[0,h], [h,2h], ... 셀의 중심: h/2, 3h/2, ..."""
    spacing = problem.domain_length / cell_count
    positions = (np.arange(cell_count) + 0.5) * spacing
    return spacing, positions


def exact_cell_averages(problem, positions, spacing, time):
    """해석해 exp(-D k² t) sin[k(x-Ut)]의 정확한 셀 평균.

    FVM 값은 셀 평균이므로, 정답도 한 점의 값이 아닌 셀 평균으로 비교합니다.
    np.sinc(a)는 sin(πa)/(πa)입니다. 아래 인수는 sin(kh/2)/(kh/2)를 만듭니다.
    농도 c는 배경에서의 변동량이므로 이 검증에서는 음수가 허용됩니다.
    """
    k = problem.wave_number
    average_factor = np.sinc(k * spacing / (2 * np.pi))
    amplitude = np.exp(-problem.diffusivity * k * k * time)
    shifted_wave = np.sin(k * (positions - problem.velocity * time))
    return amplitude * shifted_wave * average_factor


def build_fvm_matrices(cell_count, spacing, velocity, diffusivity, scheme):
    """셀별 관계식을 M dc/dt + Kc = 0으로 모읍니다.

    K의 행 i: i번 셀의 식.
    K의 열 i-1, i, i+1: 왼쪽, 현재, 오른쪽 셀의 농도에 곱하는 계수.
    % cell_count: 마지막 셀과 첫 셀을 연결하는 주기 경계조건.

    셀 부피로 나누어 식을 정리했으므로 FVM의 M은 단위행렬입니다.
    이것은 확산항을 없앤다는 뜻이 아닙니다. 확산은 K 안에 들어 있습니다.
    """
    mass_matrix = diags(np.ones(cell_count), format="csc")
    transport_matrix = lil_matrix((cell_count, cell_count))

    if scheme == "upwind":
        if velocity < 0:
            raise ValueError("이 1D 학습 예제의 풍상 계수는 양의 유속 기준입니다.")
        neighbor_coefficients = [
            (-1, -velocity / spacing - diffusivity / spacing**2),
            (0, velocity / spacing + 2 * diffusivity / spacing**2),
            (1, -diffusivity / spacing**2),
        ]
    elif scheme == "centered":
        neighbor_coefficients = [
            (-1, -velocity / (2 * spacing) - diffusivity / spacing**2),
            (0, 2 * diffusivity / spacing**2),
            (1, velocity / (2 * spacing) - diffusivity / spacing**2),
        ]
    else:
        raise ValueError("scheme은 upwind 또는 centered를 사용하세요.")

    for cell in range(cell_count):
        for offset, coefficient in neighbor_coefficients:
            neighbor_cell = (cell + offset) % cell_count
            transport_matrix[cell, neighbor_cell] = coefficient

    return mass_matrix, transport_matrix.tocsc()


def build_fem_matrices(cell_count, spacing, velocity, diffusivity):
    """FEM P1: 두 절점 사이의 농도를 직선으로 나타냅니다.

    P1은 요소 안에서 사용하는 다항식이 1차라는 뜻입니다.
    전체 오차가 반드시 1차로 줄어든다는 뜻은 아닙니다.
    원본과 같은 consistent mass matrix를 사용합니다.
    """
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
                mass_matrix[global_row, global_column] += local_mass[local_row, local_column]
                transport_matrix[global_row, global_column] += local_transport[local_row, local_column]

    return mass_matrix.tocsc(), transport_matrix.tocsc()


def make_implicit_stepper(mass_matrix, transport_matrix, time_step, time_method):
    """A c_new = B c_old를 만듭니다. A의 c_new가 아직 모르는 다음 값입니다.

    BE: theta=1,   A=M+dt*K,     B=M
    CN: theta=0.5, A=M+dt*K/2,   B=M-dt*K/2

    splu는 A를 LU 분해합니다. 역행렬을 직접 만드는 연산이 아닙니다.
    이 1D 문제는 계수가 일정해서 분해한 A를 모든 시간 단계에서 재사용합니다.
    """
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
    """고급 부분: 같은 공간 격자의 정확한 시간 진화만 구하는 함수.

    시간 오차를 볼 때 공간 오차까지 섞이면 원인 구분이 어렵습니다.
    사인파 한 모드에서는 공간 행렬의 고유값 λ를 식으로 구할 수 있고,
    exp(-λt)로 시간만 정확하게 진행시킬 수 있습니다.
    이 기준과 비교한 temporal_L2_percent가 본문 23쪽의 시간 오차입니다.
    아래 λ 식은 원본 코드와 동일합니다. 실제 방류 전체의 해석해가 아닙니다.
    """
    k = problem.wave_number
    speed = problem.velocity
    diffusion = problem.diffusivity

    if method == "FEM P1":
        nodes = np.arange(cell_count) * spacing
        numerator = 4 * diffusion * np.sin(k * spacing / 2)**2 / spacing
        numerator += 1j * speed * np.sin(k * spacing)
        denominator = spacing * (2 + np.cos(k * spacing)) / 3
        decay_rate = numerator / denominator
        nodal_values = np.imag(np.exp(1j * k * nodes - decay_rate * problem.end_time))
        return (nodal_values + np.roll(nodal_values, -1)) / 2

    _, positions = cell_centers(problem, cell_count)
    diffusion_rate = 4 * diffusion * np.sin(k * spacing / 2)**2 / spacing**2
    if method == "FVM upwind":
        advection_rate = speed / spacing * (1 - np.exp(-1j * k * spacing))
    else:
        advection_rate = 1j * speed * np.sin(k * spacing) / spacing
    decay_rate = diffusion_rate + advection_rate
    values = np.imag(np.exp(1j * k * positions - decay_rate * problem.end_time))
    return values * np.sinc(k * spacing / (2 * np.pi))


def solve_transport(cell_count, time_step, method="FVM centered", time_method="BE", problem=None):
    """초기값 설정, 행렬 조립, 시간 반복, 정답 비교를 연결하는 함수입니다."""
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

    # 여기서 물리 시간이 한 단계씩 진행됩니다.
    # 오른쪽 concentration은 현재 값, 대입 후 왼쪽은 다음 값입니다.
    for step in range(step_count):
        right_hand_side = current_time_matrix @ concentration
        next_concentration = linear_solver.solve(right_hand_side)
        concentration = next_concentration

    if method == "FEM P1":
        # P1 직선의 셀 평균 = 양 끝 절점 값의 평균.
        concentration = (concentration + np.roll(concentration, -1)) / 2

    analytical = exact_cell_averages(problem, positions, spacing, problem.end_time)
    same_grid_reference = exact_discrete_time_reference(problem, cell_count, spacing, method)
    metrics = {
        "method": method,
        "cell_count": cell_count,
        "spacing_m": spacing,
        "time_step_s": time_step,
        "time_method": time_method,
        "L2_percent": relative_l2_percent(concentration, analytical),
        "temporal_L2_percent": relative_l2_percent(concentration, same_grid_reference),
        "spatial_reference_L2_percent": relative_l2_percent(same_grid_reference, analytical),
        "Courant": problem.velocity * time_step / spacing,
        "Fourier": problem.diffusivity * time_step / spacing**2,
        "cell_Peclet": problem.velocity * spacing / problem.diffusivity,
    }
    return metrics, positions, concentration, analytical
