"""OpenFOAM ASCII 필드·시간 기록 읽기."""

import json
from pathlib import Path
import re

import numpy as np


def clean_text(path):
    text = Path(path).read_text(encoding="utf-8-sig")
    if re.search(r"format\s+binary", text):
        raise ValueError("이 학습용 읽기 함수는 ASCII 저장 파일만 지원합니다.")
    return re.sub(r"/\*.*?\*/|//[^\n]*", "", text, flags=re.DOTALL)


def read_scalar(case_directory, time_name, field_name, cell_count):
    text = clean_text(Path(case_directory) / str(time_name) / field_name)
    uniform = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if uniform:
        if "(" in uniform[1]:
            raise ValueError(f"스칼라가 아닌 벡터 필드입니다: {field_name}")
        values = np.full(cell_count, float(uniform[1]))
    else:
        nonuniform = re.search(
            r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;",
            text,
            re.DOTALL,
        )
        if nonuniform is None:
            raise ValueError(f"스칼라 내부장을 읽을 수 없습니다: {field_name}")
        values = np.fromstring(nonuniform[2], sep=" ")
        if len(values) != int(nonuniform[1]):
            raise ValueError("선언된 셀 수와 실제 값 개수가 다릅니다.")
    if len(values) != cell_count or not np.isfinite(values).all():
        raise ValueError("셀 수가 다르거나 NaN/Inf 값이 있습니다.")
    return values


def read_vector(case_directory, time_name, field_name, cell_count):
    text = clean_text(Path(case_directory) / str(time_name) / field_name)
    uniform = re.search(r"internalField\s+uniform\s*\(([^)]+)\)", text)
    if uniform:
        values = np.tile(np.fromstring(uniform[1], sep=" "), (cell_count, 1))
    else:
        nonuniform = re.search(
            r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;",
            text,
            re.DOTALL,
        )
        if nonuniform is None:
            raise ValueError(f"벡터 내부장을 읽을 수 없습니다: {field_name}")
        numbers = nonuniform[2].replace("(", " ").replace(")", " ")
        values = np.fromstring(numbers, sep=" ").reshape(-1, 3)
        if len(values) != int(nonuniform[1]):
            raise ValueError("선언된 셀 수와 벡터 개수가 다릅니다.")
    if values.shape != (cell_count, 3) or not np.isfinite(values).all():
        raise ValueError("벡터 모양이 다르거나 NaN/Inf 값이 있습니다.")
    return values


def saved_times(case_directory):
    """0, 20, 40, ...처럼 실제 저장된 시각의 폴더 이름을 순서대로 반환."""
    times = []
    for path in Path(case_directory).iterdir():
        if not path.is_dir():
            continue
        try:
            time_value = float(path.name)
        except ValueError:
            continue
        if np.isfinite(time_value) and time_value >= 0:
            times.append((time_value, path.name))
    return [name for _, name in sorted(times)]


def read_geometry(case_directory):
    metadata = json.loads(
        (Path(case_directory) / "metadata.json").read_text(encoding="utf-8-sig")
    )
    cell_count = sum(metadata["nx"]) * metadata["nz_eff"]
    x = read_scalar(case_directory, "0", "Cx", cell_count)
    z = read_scalar(case_directory, "0", "Cz", cell_count)
    volume = read_scalar(case_directory, "0", "V", cell_count)
    return x, z, volume


def read_history(case_directory, object_name, file_name):
    """매 시간 기록한 적분·유량 표를 읽습니다. 재시작 기록의 중복 시각은 병합."""
    paths = list(
        (Path(case_directory) / "postProcessing" / object_name).glob("*/" + file_name)
    )
    if not paths:
        raise FileNotFoundError(f"기록을 찾지 못했습니다: {object_name}/{file_name}")
    records = {}
    for path in sorted(paths, key=lambda p: float(p.parent.name)):
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            numbers = line.replace("(", " ").replace(")", " ").split()
            row = [float(value) for value in numbers]
            records[row[0]] = row
    if not records:
        raise ValueError("기록 표가 비어 있습니다.")
    return np.asarray([records[time] for time in sorted(records)])
