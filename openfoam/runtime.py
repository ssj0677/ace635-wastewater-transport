"""OpenFOAM 환경에서 Allrun 실행."""

import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import time

from .build_case import fingerprint_inputs


def default_case_parent():
    """Windows OpenFOAM의 파일명 문제를 피하도록 ASCII 경로를 기본으로 사용."""
    if os.name == "nt":
        return Path("C:/ACE635_runs")
    return Path.home() / "ACE635_runs"


def msys_path(path):
    """Windows 경로를 MSYS 경로로 변환."""
    path = Path(path).resolve().as_posix()
    if len(path) > 1 and path[1] == ":":
        return "/" + path[0].lower() + path[2:]
    return path


def command_for_case(case_directory):
    case_directory = Path(case_directory).resolve()
    if os.name == "nt":
        if not str(case_directory).isascii():
            raise ValueError(
                "OpenFOAM 계산 폴더는 영문 경로로 지정하세요. 기본값은 C:/ACE635_runs입니다."
            )
        # 이 PC에서 확인한 설치 경로. 다른 설치는 환경변수로 지정할 수 있습니다.
        default_bash = (
            "C:/Program Files/Keysight/OpenFOAM/v2606/msys64/usr/bin/bash.exe"
        )
        bash = Path(os.environ.get("ACE635_OPENFOAM_BASH", default_bash))
        bashrc = os.environ.get(
            "ACE635_OPENFOAM_BASHRC", "/home/ofuser/OpenFOAM/OpenFOAM-v2606/etc/bashrc"
        )
        if not bash.is_file():
            raise FileNotFoundError(
                "OpenFOAM을 설치하고 ACE635_OPENFOAM_BASH 및 ACE635_OPENFOAM_BASHRC를 설정하세요."
            )
        shell_code = f"source {shlex.quote(bashrc)} >/dev/null 2>&1; sh {shlex.quote(msys_path(case_directory / 'Allrun'))}"
        return [str(bash), "-lc", shell_code]

    bash = shutil.which("bash")
    if bash is None:
        raise FileNotFoundError("bash가 필요합니다.")
    bashrc = os.environ.get("ACE635_OPENFOAM_BASHRC")
    prefix = f"source {shlex.quote(bashrc)} >/dev/null 2>&1; " if bashrc else ""
    shell_code = prefix + f"sh {shlex.quote(str(case_directory / 'Allrun'))}"
    return [bash, "-lc", shell_code]


def run_case(case_directory, timeout_seconds=7200):
    """솔버 종료 상태와 입력 파일 변경 여부 확인."""
    case_directory = Path(case_directory).resolve()
    if (case_directory / "0").exists() or (case_directory / "log.solver").exists():
        raise FileExistsError(
            "새 케이스에서만 실행합니다. 기존 결과를 지우지 않습니다."
        )
    command = command_for_case(case_directory)
    before = fingerprint_inputs(case_directory)
    started = time.perf_counter()
    with (case_directory / "bootstrap.log").open("w", encoding="utf-8") as logfile:
        process = subprocess.run(
            command,
            stdout=logfile,
            stderr=subprocess.STDOUT,
            timeout=timeout_seconds,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    record = {
        "exit_code": process.returncode,
        "wall_seconds": time.perf_counter() - started,
        "inputs_unchanged": before == fingerprint_inputs(case_directory),
    }
    (case_directory / "execution.json").write_text(
        json.dumps(record, indent=2), encoding="utf-8"
    )
    if process.returncode != 0:
        raise RuntimeError(
            f"실행 실패. bootstrap.log와 log.solver를 확인하세요: {case_directory}"
        )
    solver_log = (case_directory / "log.solver").read_text(
        encoding="utf-8", errors="replace"
    )
    if not re.search(r"^End\s*$", solver_log, re.MULTILINE):
        raise RuntimeError("솔버가 정상 종료하지 않았습니다.")
    if not record["inputs_unchanged"]:
        raise RuntimeError("실행 중 입력 파일이 바뀌었습니다.")
    return record
