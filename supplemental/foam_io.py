"""OpenFOAM ASCII 필드와 진단 자료를 읽는 공통 함수."""

from pathlib import Path
import json
import re
import numpy as np


def read_text(path):
    return Path(path).read_text(encoding="utf-8-sig")


def metadata(case):
    path = Path(case) / "metadata.json"
    if not path.exists():
        raise ValueError(
            f"metadata.json 없음: 새 생성기로 별도 케이스를 만드세요: {case}"
        )
    return json.loads(read_text(path))


def times(case):
    found = []
    for path in Path(case).iterdir():
        if not path.is_dir():
            continue
        try:
            value = float(path.name)
        except ValueError:
            continue
        if np.isfinite(value) and value >= 0:
            found.append((value, path.name))
    return [name for _, name in sorted(found)]


def field(case, time, name, count=None):
    text = read_text(Path(case) / str(time) / name)
    if "format      binary" in text or re.search(r"format\s+binary", text):
        raise ValueError("ASCII 출력만 지원합니다.")
    text = re.sub(r"/\*.*?\*/|//[^\n]*", "", text, flags=re.S)
    match = re.search(r"internalField\s+uniform\s+([^;]+);", text)
    if match:
        if "(" in match[1]:
            raise ValueError(f"스칼라 필드가 아닙니다: {name}")
        if count is None:
            raise ValueError(f"uniform 필드에는 셀 수가 필요합니다: {name}")
        values = np.full(count, float(match[1]))
    else:
        match = re.search(
            r"internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)\s*;",
            text,
            re.S,
        )
        if not match:
            raise ValueError(f"스칼라 내부장 해석 실패: {name}")
        values = np.fromstring(match[2], sep=" ")
        if len(values) != int(match[1]):
            raise ValueError(f"선언된 셀 수 불일치: {name}")
    if count is not None and len(values) != count:
        raise ValueError(f"격자/필드 셀 수 불일치: {name}")
    if not np.isfinite(values).all():
        raise ValueError(f"NaN 또는 Inf: {name}")
    return values


def vector_field(case, time, name="U", count=None):
    text = re.sub(
        r"/\*.*?\*/|//[^\n]*", "", read_text(Path(case) / str(time) / name), flags=re.S
    )
    match = re.search(r"internalField\s+uniform\s*\(([^)]+)\)", text)
    if match:
        if count is None:
            raise ValueError("Uniform vector field needs cell count.")
        values = np.tile(np.fromstring(match[1], sep=" "), (count, 1))
    else:
        match = re.search(
            r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;",
            text,
            re.S,
        )
        if not match:
            raise ValueError(f"Cannot parse vector field: {name}")
        values = np.fromstring(
            match[2].replace("(", " ").replace(")", " "), sep=" "
        ).reshape(-1, 3)
        if len(values) != int(match[1]):
            raise ValueError("Declared vector count mismatch.")
    if (count is not None and len(values) != count) or not np.isfinite(values).all():
        raise ValueError("Invalid vector field/count.")
    return values


def geometry(case):
    text = read_text(Path(case) / "0/Cx")
    match = re.search(r"List<scalar>\s+(\d+)", text)
    if not match:
        m = metadata(case)
        count = sum(m["nx"]) * m["nz_eff"]
    else:
        count = int(match[1])
    return tuple(field(case, "0", name, count) for name in ("Cx", "Cz", "V"))


def table(path):
    rows = []
    for line in read_text(path).splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            rows.append(
                [float(v) for v in line.replace("(", " ").replace(")", " ").split()]
            )
    if not rows:
        raise ValueError(f"자료 없음: {path}")
    return np.asarray(rows)


def history(case, object_name, filename):
    paths = list((Path(case) / "postProcessing" / object_name).glob(f"*/{filename}"))
    if not paths:
        raise ValueError(f"기록 없음: {object_name}/{filename}")
    data = {}
    for path in sorted(paths, key=lambda p: float(p.parent.name)):
        for row in table(path):
            data[row[0]] = row
    return np.asarray([data[t] for t in sorted(data)])
