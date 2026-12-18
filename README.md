# ACE635 방류수 이동·바람 영향 분석

최종 보고서의 수치 계산과 그림 2–11을 재현하는 코드입니다.
그림 1은 개념도이므로 계산 대상에서 제외했습니다.

실제 유속·압력·농도 방정식과 이웃 셀 행렬 조립은
[OpenFOAM 풀이 소스 안내](openfoam/source_reference/README.md)에서 확인할 수 있습니다.

**Python만으로 2D 유속·압력·농도를 직접 계산하는 코드는 [python_fvm/](python_fvm/README_KO.md)에 있습니다.**
OpenFOAM 실행 파일 없이 계산할 수 있으며, 원래 방류 조건의 600초 결과와 비교했습니다.

## 실행

Python 3.10 이상이 필요합니다. `run.py`가 있는 폴더에서 실행하세요.

```powershell
py -m pip install -r requirements.txt
py -X utf8 report_figures.py                  # 저장된 값으로 그림 2–11 작성
py -X utf8 run.py verify                      # 공간·시간 오차 계산
py -X utf8 run.py stability                   # FTCS·FTBS·BE·CN 비교
py -X utf8 -m two_layer.run_scenarios --all    # 2층 모델 7개 조건
py -X utf8 run.py check --full                # 재계산·기준값 대조
```

결과는 `outputs/`에 저장됩니다. `report_figures.py`는 OpenFOAM을 실행하지 않습니다.
그림 배치는 원문과 다를 수 있으며, 그림 8은 ParaView 화면 대신 같은 계산장을 그립니다.

## 코드 구성

| 최종 보고서 | 코드 |
|---|---|
| 그림 2: 격자 | `openfoam/mesh.py` |
| 그림 3–4: 공간·시간 오차 | `verification/transport_1d.py`, `run_verification.py` |
| 그림 5: 안정성과 정확도 | `verification/stability.py` |
| 그림 6–7: 유량·확산·방류 시간 | `two_layer/model.py`, `run_scenarios.py` |
| 그림 8–11: 바람 실험 | `openfoam/build_case.py`, `Allrun`, `analyze.py` |
| 그림 작성 | `report_figures.py`, `plots.py` |
| 전단류·동일 조건 비교·표 5 민감도 | `supplemental/` |
| 실제 C++ 방정식·행렬·선형 솔버 원문 | `openfoam/source_reference/` |

`build_case.py`는 경계조건 작성과 시간 설정을 함수로 나눴습니다.
Python FVM의 `fvm_neighbor_coefficients()`에는 왼쪽·현재·오른쪽 계수가,
`two_layer/model.py`의 `update_tracer()`·`update_velocity()`에는 농도·유속 갱신식이 있습니다.

`reference_data/`에는 기준 계산값과 입력 검사용 해시가 있습니다.
바람 계산장은 0·20·100·300·600초만 보관했고, 추가 검증 결과는 `verification_summary.json`에 모았습니다.
`check`는 저장값과의 일치 여부를 확인하는 검사이며, 현장 실측 검증은 아닙니다.
전단류의 초기→수정 조건은 predictor off·1회→on·2회이며, 최종 조건은 on·12회입니다.

## OpenFOAM

OpenCFD OpenFOAM v2606이 필요합니다. Windows 기본 경로는 Keysight 배포판 기준입니다.
설치 위치가 다르면 `ACE635_OPENFOAM_BASH`, `ACE635_OPENFOAM_BASHRC`를 지정하세요.

```powershell
py -X utf8 run.py foam --wind 6 --refine 2 --end 10  # 연결 확인
py -X utf8 run.py foam-all                          # 무풍·+6·−6 m/s, 600초
py -X utf8 -m supplemental.verify_shear --all        # 유속 검증: 1·2·12회 반복
py -X utf8 -m supplemental.run_wind_sensitivity      # 표 5 조건 비교
```

추가 검증 명령에 `--prepare-only`를 붙이면 입력만 생성합니다.
계산 폴더는 `C:/ACE635_runs`이며, ParaView에서 그 안의 `case.foam`을 여세요.
`C`는 정규화 농도, `U`는 유속입니다. Linux에서는 `py -X utf8` 대신 `python3`을 사용하세요.

## 해석 범위

- 2D 바람 모델: 40 × 2 m, 216 × 48셀, 600초, 균일 밀도·고정 수면.
- 방류량 10,000 m³/day, 유효 방류 길이 10 m, 슬롯 폭 0.4 m는 가정값입니다.
- 유효 점성계수 0.005 m²/s, 추적자 확산계수 0.0005 m²/s를 사용했습니다.
- 2층 모델은 별도 계산이며, 층별 밀도 1,000·1,025 kg/m³를 사용합니다.
- 바닥 0.5 m 이내 비율은 침전량이 아닌 물속 추적자 비율입니다.

AI 활용 내역은 별도 제출한 AI-Collaboration Log에 정리했습니다.
OpenFOAM 실행 파일·강의자료·글꼴·보고서 원본은 포함하지 않았습니다.
`source_reference/`의 OpenFOAM 원문은 동봉한 GPL v3 이상을 따르며, 자체 코드의 배포 라이선스는 미지정입니다.
