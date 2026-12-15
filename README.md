# ACE635 방류수 이동·바람 영향 분석

최종 보고서 그림 1–10을 재현하는 코드와 계산 데이터입니다.
FVM·FEM 정확도, BE·CN 시간 적분, 안정성, 2층 모델과 OpenFOAM 방류 계산을 포함합니다.

![600초 후 바람 방향별 농도 분포](figures/fig09_wind_at_600s.png)

## 그림 다시 그리기

**압축을 풀고 `run.py`가 있는 폴더에서** 터미널을 여세요.
Python 3.10 이상이 필요하며, 그림만 그릴 때는 OpenFOAM이 없어도 됩니다.

```powershell
py -m pip install -r requirements.txt
py -X utf8 report_figures.py
```

결과는 `outputs/report_figures_*`에 PNG·PDF·CSV로 저장됩니다.
저장된 계산값을 다시 그리는 명령이며, 보고서와 그림 배치는 일부 다를 수 있습니다.
그림 7은 ParaView 화면 대신 같은 농도 계산장을 직접 그립니다.

## 필요한 코드 찾기

| 보고서 내용 | 파일 |
|---|---|
| 그림 1: 격자 구성 | `openfoam/mesh.py` |
| 그림 2–3: FVM·FEM, 공간·시간 오차 | `verification/transport_1d.py`, `verification/run_verification.py` |
| 그림 4: 안정성과 정확도 | `verification/stability.py` |
| 그림 5–6: 유량·확산·방류 시간 | `two_layer/model.py`, `two_layer/run_scenarios.py` |
| 그림 7–10: 바람에 따른 방류수 이동 | `openfoam/build_case.py`, `openfoam/Allrun`, `openfoam/analyze.py` |
| 그림 작성 | `report_figures.py`, `plots.py` |
| 보고서의 추가 검증 | `supplemental/`의 전단류·동일 조건 비교·민감도 코드 |

`reference_data/`에는 재현에 필요한 기준 계산값과 입력 조건이 있습니다.
바람 계산장은 보고서에 필요한 **0·20·100·300·600초**만 보관했습니다.

## 계산 직접 실행하기

```powershell
py -X utf8 run.py verify                       # 1D 공간·시간 검증
py -X utf8 run.py stability                    # 안정성 비교
py -X utf8 -m two_layer.run_scenarios --all     # 2층 모델 7개 사례
py -X utf8 run.py check                       # 기준 결과·입력 대조
```

`check --full`은 1D 계산 25개도 다시 수행합니다. 정리 전 재계산에서
1D 25개와 2층 모델 7개 모두 기존 결과와 일치했습니다.

## OpenFOAM 실행하기

OpenCFD OpenFOAM v2606을 별도로 설치한 뒤 실행하세요.
Windows 기본 설치 경로는 Keysight 배포판 기준입니다. 설치 위치가 다르면
`ACE635_OPENFOAM_BASH`와 `ACE635_OPENFOAM_BASHRC` 환경변수를 지정하세요.

```powershell
py -X utf8 run.py foam --wind 6 --refine 2 --end 10  # 짧은 실행 확인
py -X utf8 run.py foam-all                         # 무풍·+6·−6 m/s, 600초
```

계산 폴더는 Windows 기준 `C:/ACE635_runs`에 생성됩니다.
그 안의 **`case.foam`**을 ParaView에서 열고 `C`는 농도, `U`는 유속으로 보세요.

## 해석 시 참고

- `C`는 정규화 농도 C*이며, 실제 mg/L 값이 아닙니다.
- 2D 바람 모델은 균일 밀도·고정 수면을 가정한 비교 실험입니다.
- 바닥 0.5 m 아래 비율은 침전량이 아니라 물속 추적자의 비율입니다.
- 해석해 비교는 수치 검증이며, 현장 실측 검증은 수행하지 않았습니다.
- OpenFOAM·강의자료·글꼴·보고서 원본은 포함하지 않았으며, 자체 코드의 배포 라이선스는 미지정입니다.

Linux에서는 `py -X utf8` 대신 `python3`을 사용하세요. Linux의 OpenFOAM 실행은 별도 확인이 필요합니다.
