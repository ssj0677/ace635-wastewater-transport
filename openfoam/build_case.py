"""방류·바람 조건을 OpenFOAM 입력 파일로 변환."""

from dataclasses import asdict, dataclass
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import shutil

from .mesh import design_mesh, blockmesh_dictionary

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = PACKAGE_ROOT / "templates" / "wind_reference"


@dataclass(frozen=True)
class WindProblem:
    length_m: float = 40.0
    height_m: float = 2.0
    source_end_m: float = 10.0
    source_width_m: float = 0.4
    daily_discharge_m3: float = 10000.0
    effective_outlet_length_m: float = 10.0
    viscosity_m2_s: float = 0.005
    tracer_diffusivity_m2_s: float = 0.0005
    wind_coefficient: float = 3e-6
    water_density_kg_m3: float = 1000.0
    end_time_s: float = 600.0
    maximum_time_step_s: float = 0.25
    refinement: int = 4


def calculate_boundary_values(problem, wind_speed, vertical_cell_count):
    """방류 유속, 수면 전단응력, 유입 농도 경계값 계산."""
    discharge_per_second = problem.daily_discharge_m3 / 86400
    discharge_per_length = discharge_per_second / problem.effective_outlet_length_m
    source_velocity = discharge_per_length / problem.source_width_m

    # W|W|는 바람 방향의 부호를 유지합니다. 물의 유속을 W로 고정하지 않습니다.
    kinematic_wind_stress = problem.wind_coefficient * wind_speed * abs(wind_speed)
    wind_stress_pa = problem.water_density_kg_m3 * kinematic_wind_stress
    surface_velocity_gradient = kinematic_wind_stress / problem.viscosity_m2_s

    # 방류구 경계면과 첫 셀 중심의 거리 d = Δz/2.
    # mixed 경계조건의 비율은 Uin/(Uin + D/d)입니다.
    # 유입 경계값을 무조건 1로 고정하는 대신 이류+확산 총 공급량을 맞춥니다.
    vertical_spacing = problem.height_m / vertical_cell_count
    inverse_boundary_distance = 2 / vertical_spacing
    source_fraction = source_velocity / (
        source_velocity + problem.tracer_diffusivity_m2_s * inverse_boundary_distance
    )
    return {
        "Q_m3_s": discharge_per_second,
        "q_m2_s": discharge_per_length,
        "source_velocity_m_s": source_velocity,
        "surface_stress_pa": wind_stress_pa,
        "surface_gradient_s_1": surface_velocity_gradient,
        "source_mixed_fraction": source_fraction,
    }


def replace_patch(text, patch_name, contents):
    """지정 경계의 설정 교체."""
    pattern = r"(\b" + re.escape(patch_name) + r"\s*\{)[^}]*}"
    changed, count = re.subn(
        pattern,
        lambda match: match[1] + "\n        " + contents + "\n    }",
        text,
        count=1,
    )
    if count != 1:
        raise ValueError(f"경계 이름을 찾지 못했습니다: {patch_name}")
    return changed


def replace_control(text, key, value):
    pattern = r"(?m)^" + re.escape(key) + r"\s+[^;]+;"
    changed, count = re.subn(pattern, f"{key} {value};", text, count=1)
    if count != 1:
        raise ValueError(f"설정 항목을 찾지 못했습니다: {key}")
    return changed


def fingerprint_inputs(case_directory):
    """입력 파일의 SHA256 기록."""
    case_directory = Path(case_directory)
    hashes = {}
    for folder_name in ["0.orig", "constant", "system"]:
        for path in sorted((case_directory / folder_name).rglob("*")):
            # blockMesh가 만드는 polyMesh는 결과이므로 입력 해시에서 제외합니다.
            if path.is_file() and "polyMesh" not in path.parts:
                relative_name = path.relative_to(case_directory).as_posix()
                hashes[relative_name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return hashes


def write_boundary_fields(case_directory, values):
    """방류구 유속·농도와 수면 전단 조건 작성."""
    # 초기 유속은 템플릿의 internalField uniform (0 0 0)을 유지합니다.
    velocity_file = case_directory / "0.orig/U"
    velocity_text = velocity_file.read_text(encoding="utf-8")
    gradient = values["surface_gradient_s_1"]
    velocity_text = replace_patch(
        velocity_text,
        "top",
        (
            "type directionMixed; refValue uniform (0 0 0); "
            f"refGradient uniform ({gradient:.17g} 0 0); "
            "valueFraction uniform (0 0 0 0 0 1); value uniform (0 0 0);"
        ),
    )
    velocity_text = replace_patch(
        velocity_text,
        "port",
        (f"type fixedValue; value uniform (0 0 {values['source_velocity_m_s']:.17g});"),
    )
    velocity_file.write_text(velocity_text, encoding="utf-8")

    # 초기 농도는 0입니다. port에는 총 유입량을 맞추는 mixed 조건을 씁니다.
    concentration_file = case_directory / "0.orig/C"
    concentration_text = concentration_file.read_text(encoding="utf-8")
    fraction = values["source_mixed_fraction"]
    concentration_text = replace_patch(
        concentration_text,
        "port",
        (
            "type mixed; refValue uniform 1; refGradient uniform 0; "
            f"valueFraction uniform {fraction:.17g}; value uniform {fraction:.17g};"
        ),
    )
    concentration_file.write_text(concentration_text, encoding="utf-8")


def write_time_controls(case_directory, problem):
    """종료 시각, Courant 제한, 최대 시간 간격 작성."""
    control_file = case_directory / "system/controlDict"
    controls = control_file.read_text(encoding="utf-8")
    settings = {
        "endTime": problem.end_time_s,
        "maxDeltaT": problem.maximum_time_step_s,
        "deltaT": 0.01,
        "maxCo": 0.5,
        "writeInterval": 20 if problem.end_time_s >= 100 else 10,
    }
    for key, value in settings.items():
        controls = replace_control(controls, key, value)
    control_file.write_text(controls, encoding="utf-8")


def check_pimple_settings(case_directory):
    """유속 예측과 12회 바깥 반복 설정 확인."""
    # 기준 PIMPLE 설정 확인.
    solution = (case_directory / "system/fvSolution").read_text(encoding="utf-8")
    if not re.search(r"momentumPredictor\s+yes\s*;", solution):
        raise ValueError("momentumPredictor yes 설정이 필요합니다.")
    if not re.search(r"nOuterCorrectors\s+12\s*;", solution):
        raise ValueError("PIMPLE의 바깥 반복 12회 설정을 확인하세요.")


def prepare_case(case_parent, wind_speed=6.0, problem=None, name=None):
    """새 계산 폴더에 입력 파일 생성."""
    if problem is None:
        problem = WindProblem()
    if wind_speed not in [-6, 0, 6]:
        raise ValueError("바람은 -6, 0, +6 m/s입니다.")
    if problem.refinement not in [2, 4]:
        raise ValueError("주요 격자는 4, 간단 실행 격자는 2입니다.")
    if problem.end_time_s <= 0 or problem.maximum_time_step_s <= 0:
        raise ValueError("종료 시각과 최대 시간 간격은 양수여야 합니다.")
    label = "p6" if wind_speed > 0 else "m6" if wind_speed < 0 else "0"
    if name is None:
        name = f"wind{label}_{datetime.now():%Y%m%d_%H%M%S_%f}"
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name):
        raise ValueError("케이스 이름은 영문자로 시작하고 영문·숫자·밑줄만 사용하세요.")
    case_directory = Path(case_parent).resolve() / name
    if case_directory.exists():
        raise FileExistsError(f"기존 계산 보호: {case_directory}")

    for folder_name in ["0.orig", "constant", "system"]:
        shutil.copytree(TEMPLATE / folder_name, case_directory / folder_name)

    mesh = design_mesh(
        problem.length_m,
        problem.height_m,
        problem.source_end_m,
        problem.source_width_m,
        refinement=problem.refinement,
    )
    values = calculate_boundary_values(problem, wind_speed, mesh["nz_eff"])
    mesh_text = blockmesh_dictionary(
        problem.length_m,
        problem.height_m,
        problem.source_end_m,
        problem.source_width_m,
        mesh,
    )
    (case_directory / "system/blockMeshDict").write_text(mesh_text, encoding="utf-8")

    write_boundary_fields(case_directory, values)
    write_time_controls(case_directory, problem)
    check_pimple_settings(case_directory)

    shutil.copy2(PACKAGE_ROOT / "openfoam/Allrun", case_directory / "Allrun")
    (case_directory / "case.foam").touch()
    metadata = {
        "schema_version": "ace635-1",
        "name": name,
        "problem": asdict(problem),
        "mesh": mesh,
        "nx": mesh["nx"],
        "nz_eff": mesh["nz_eff"],
        "end_run": problem.end_time_s,
        "boundary": {"discharge_m2_s": values["q_m2_s"]},
        "boundary_values": values,
        "wind_study": {
            "wind_m_s": wind_speed,
            "nu_effective_m2_s": problem.viscosity_m2_s,
            "tracer_diffusivity_m2_s": problem.tracer_diffusivity_m2_s,
            "surface_stress_Pa": values["surface_stress_pa"],
        },
        "scope": "Idealized uniform-density passive tracer; no field calibration or buoyancy contrast",
        "numerics": " Gauss linear gradients, uncorrected orthogonal diffusion, vanLeer C, implicit Euler, PCG/DIC pressure, 12 PIMPLE outer corrections",
        "input_sha256": fingerprint_inputs(case_directory),
    }
    (case_directory / "metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return case_directory
