"""본문 14쪽의 격자: 방류구 양쪽은 점차 넓어지는 세 블록.

Python은 격자 설계 파일을 작성합니다. 실제 셀 생성은 blockMesh가 합니다.
아래 이분법 90회와 셀 개수 선택은 기존 코드와 같아 격자도 동일합니다.
"""
import math

import numpy as np


def graded_cell_widths(length, source_cell_width, requested_count, maximum_ratio):
    """방류구에서 시작해 멀어지는 방향의 셀 폭 목록을 구합니다.

    셀 폭은 a, a*r, a*r², ...로 놓고, 합이 구간 길이가 되도록 r을 찾습니다.
    첫 셀 폭 a는 방류구 셀 폭과 같게 맞춰 갑작스러운 크기 차이를 줄입니다.
    r의 로그를 이분법으로 찾는 부분은 기하학적 크기를 결정하는 보조 계산입니다.
    지배방정식의 유속이나 농도를 푸는 반복이 아닙니다.
    """
    count = requested_count

    def total_width(log_ratio):
        return source_cell_width * np.exp(np.arange(count) * log_ratio).sum()

    while total_width(math.log(maximum_ratio)) < length:
        count += 1

    lower = -math.log(maximum_ratio)
    upper = math.log(maximum_ratio)
    if total_width(lower) > length:
        raise ValueError("해당 셀 폭과 구간 길이에 비해 요청한 셀 수가 너무 많습니다.")

    for iteration in range(90):
        middle = (lower + upper) / 2
        if total_width(middle) < length:
            lower = middle
        else:
            upper = middle

    log_ratio = (lower + upper) / 2
    return source_cell_width * np.exp(np.arange(count) * log_ratio)


def design_mesh(length=40.0, height=2.0, source_end=10.0, source_width=0.4,
                base_vertical_cells=12, refinement=4, maximum_ratio=1.2,
                base_horizontal_cells=(20, 4, 30)):
    """주요 설정 refinement=4: (80+16+120)×48 = 10,368셀.

    사각형 단면을 y 방향 한 층으로 늘린 육면체 격자입니다.
    앞뒤 empty 경계조건으로 실제 계산은 x–z의 2D가 됩니다.
    """
    if not 1 < maximum_ratio <= 1.2:
        raise ValueError("maximum_ratio는 1보다 크고 1.2 이하여야 합니다.")
    counts = [max(1, round(n * refinement)) for n in base_horizontal_cells]
    width_at_source = source_width / counts[1]

    # 왼쪽 블록은 x가 증가할수록 방류구에 가까워져야 하므로 순서를 뒤집습니다.
    left = graded_cell_widths(source_end - source_width, width_at_source, counts[0], maximum_ratio)[::-1]
    source = np.full(counts[1], width_at_source)
    right = graded_cell_widths(length - source_end, width_at_source, counts[2], maximum_ratio)
    widths = np.concatenate((left, source, right))
    adjacent_ratios = np.maximum(widths[1:] / widths[:-1], widths[:-1] / widths[1:])
    if adjacent_ratios.max() > maximum_ratio * (1 + 1e-12):
        raise ValueError("서로 이웃한 셀의 크기 비율이 지정값을 넘었습니다.")

    return {
        "nx": [len(left), len(source), len(right)],
        "nz_eff": max(2, round(base_vertical_cells * refinement)),
        # simpleGrading의 값: 블록 마지막 셀 폭 / 첫 셀 폭.
        "gradings": [float(left[-1] / left[0]), 1.0, float(right[-1] / right[0])],
        "max_adjacent_width_ratio": float(adjacent_ratios.max()),
        "slot_cell_width_m": width_at_source,
        "x_widths_m": widths.tolist(),
    }


def blockmesh_dictionary(length, height, source_end, source_width, mesh):
    """OpenFOAM의 system/blockMeshDict 내용을 문자열로 만듭니다.

    vertices: 블록 꼭짓점, blocks: 셀 수와 크기 변화,
    boundary: 왼쪽·오른쪽·바닥·방류구·수면·앞뒤 면 이름을 정합니다.
    면의 숫자는 꼭짓점 번호입니다. 유속·농도 경계값 자체는 0.orig에 둡니다.
    """
    x_locations = [0.0, source_end - source_width, source_end, length]
    vertices = [(x, y, z) for y in (0.0, 1.0) for x in x_locations for z in (0.0, height)]

    def boundary_patch(name, patch_type, faces):
        face_lines = "\n".join("            (" + " ".join(map(str, face)) + ")" for face in faces)
        return f"    {name}\n    {{\n        type {patch_type};\n        faces\n        (\n{face_lines}\n        );\n    }}\n"

    blocks = []
    for block_number, (count, grading) in enumerate(zip(mesh["nx"], mesh["gradings"])):
        i = block_number
        ids = [2*i, 2*i+2, 8+2*i+2, 8+2*i, 2*i+1, 2*i+3, 8+2*i+3, 8+2*i+1]
        blocks.append("    hex (" + " ".join(map(str, ids))
                      + f") ({count} 1 {mesh['nz_eff']}) simpleGrading ({grading:.17g} 1 1)")

    front_back = [(2*i, 2*i+2, 2*i+3, 2*i+1) for i in range(3)]
    front_back += [(8+2*i, 8+2*i+1, 8+2*i+3, 8+2*i+2) for i in range(3)]

    text = "FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\nscale 1;\nvertices\n(\n"
    text += "\n".join("    (%.17g %.17g %.17g)" % value for value in vertices)
    text += "\n);\nblocks\n(\n" + "\n".join(blocks) + "\n);\nedges ();\nboundary\n(\n"
    text += boundary_patch("inlet", "patch", [(0,1,9,8)])
    text += boundary_patch("outlet", "patch", [(6,14,15,7)])
    text += boundary_patch("bottom", "wall", [(2*i,8+2*i,8+2*i+2,2*i+2) for i in (0,2)])
    text += boundary_patch("port", "patch", [(2,10,12,4)])
    text += boundary_patch("top", "wall", [(2*i+1,2*i+3,8+2*i+3,8+2*i+1) for i in range(3)])
    text += boundary_patch("frontAndBack", "empty", front_back)
    return text + ");\nmergePatchPairs ();\n"
