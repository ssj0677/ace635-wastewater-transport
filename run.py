"""명령 하나로 검증·그림·OpenFOAM 입력 생성을 실행하는 시작 파일.

처음에는 python run.py figures 또는 python run.py verify --demo를 사용하세요.
import만 할 때에는 계산이나 폴더 생성을 실행하지 않습니다.
"""
import argparse
from dataclasses import replace
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def new_output(label):
    return ROOT / "outputs" / f"{label}_{datetime.now():%Y%m%d_%H%M%S_%f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command")
    verify = commands.add_parser("verify", help="본문 21–23쪽의 1D 계산")
    verify.add_argument("--demo", action="store_true", help="빠른 학습용. 발표 조건의 재현은 아님")
    commands.add_parser("stability", help="본문 24쪽의 네 방법 비교")
    figures = commands.add_parser("figures", help="저장된 발표 데이터로 그래프·GIF 재생성")
    figures.add_argument("--no-gif", action="store_true")
    figures.add_argument("--wind-data", type=Path, default=ROOT / "reference_data/wind")
    check = commands.add_parser("check", help="설명판과 원본 결과 대조")
    check.add_argument("--full", action="store_true", help="1D 계산 25개도 모두 다시 실행")
    for name, help_text in [("prepare", "OpenFOAM 입력만 생성"),
                            ("foam", "한 바람 조건을 실제로 계산"),
                            ("foam-all", "세 바람 조건을 순서대로 실제 계산")]:
        command = commands.add_parser(name, help=help_text)
        command.add_argument("--wind", type=float, choices=[-6, 0, 6], default=6)
        command.add_argument("--end", type=float, default=600)
        command.add_argument("--refine", type=int, choices=[2, 4], default=4)
        command.add_argument("--max-dt", type=float, default=.25)
        command.add_argument("--case-parent", type=Path)
    analyze = commands.add_parser("analyze", help="실행한 케이스에서 보존·평균 위치 분석")
    analyze.add_argument("case_directory", type=Path)
    arguments = parser.parse_args()
    if arguments.command is None:
        parser.print_help()
        return
    if arguments.command == "verify":
        from verification.run_verification import run_all
        from plots import plot_transport
        output = new_output("transport_demo" if arguments.demo else "transport_full")
        run_all(output, demo=arguments.demo)
        plot_transport(output, output / "figures")
    elif arguments.command == "stability":
        from verification.stability import run
        from plots import plot_stability, write_table
        output = new_output("stability")
        rows = run(output)
        plot_stability(output, output / "figures")
        write_table(output / "stability_results.csv", rows)
    elif arguments.command == "figures":
        from plots import plot_transport, plot_stability, plot_wind
        output = new_output("saved_data_figures")
        plot_transport(ROOT / "reference_data/transport", output)
        plot_stability(ROOT / "reference_data/stability", output)
        plot_wind(arguments.wind_data, output, make_gif=not arguments.no_gif)
    elif arguments.command == "check":
        from validation.check_reference import check
        output = new_output("validation")
        check(output, full=arguments.full)
    elif arguments.command == "analyze":
        from openfoam.analyze import audit_case
        result = audit_case(arguments.case_directory)
        output = arguments.case_directory / "analysis"
        print(result["final"], flush=True)
    else:
        from openfoam.build_case import WindProblem, prepare_case
        from openfoam.runtime import default_case_parent, run_case
        from openfoam.analyze import audit_case
        output = new_output("openfoam_analysis")
        problem = replace(WindProblem(), refinement=arguments.refine,
                          end_time_s=arguments.end, maximum_time_step_s=arguments.max_dt)
        case_parent = arguments.case_parent or default_case_parent()
        winds = [0, 6, -6] if arguments.command == "foam-all" else [arguments.wind]
        for wind in winds:
            case = prepare_case(case_parent, wind_speed=wind, problem=problem)
            print(f"CASE: {case}", flush=True)
            if arguments.command != "prepare":
                run_case(case)
                result = audit_case(case, output_directory=output)
                print(f"보존 점검: {result['budget_passed']}, 최종 지표: {result['final']}", flush=True)
            print(f"ParaView 파일: {case / 'case.foam'}", flush=True)
        if arguments.command == "prepare":
            output = case_parent
        elif arguments.command == "foam-all":
            from plots import plot_wind
            plot_wind(output, output / "figures")
    print(f"결과 위치: {output}", flush=True)


if __name__ == "__main__":
    main()
