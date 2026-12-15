# 한국어 시작 안내

이 저장소에는 최종 보고서 그림 1–10의 수치 계산 코드, 기준 계산 배열,
그림 재작성 코드가 있습니다. 보고서 파일과 강의자료 캡처는 포함하지 않았습니다.

**먼저 `run.py`가 있는 폴더에서 터미널을 여세요.**
`C:\Windows\System32`에서 실행하면 파일을 찾지 못합니다.

```powershell
py -m pip install -r requirements.txt
py -X utf8 report_figures.py
```

위 명령은 저장된 계산 결과로 그림 10개를 PNG·PDF로 다시 그립니다.
새로운 CFD 계산을 수행하는 명령은 아닙니다. 결과는 `outputs`에 생성됩니다.
원본 보고서와 선·패널 배치가 완전히 같지는 않습니다. 특히 그림 7은
ParaView 수동 화면을 똑같이 캡처하는 대신 같은 계산장의 농도를 그립니다.

코드를 공부할 때는 다음 순서로 보세요.

1. `verification/transport_1d.py`: FVM·FEM 행렬, 이웃 셀 계수, BE·CN 연립방정식.
2. `two_layer/model.py`: 유량·확산·방류 지속시간을 바꾼 2층 모델.
3. `openfoam/mesh.py`: 실제 격자 생성 도구 `blockMesh`에 전달할 설정.
4. `openfoam/build_case.py`: 초기·경계조건과 바람·방류량의 단위 변환.
5. `openfoam/Allrun`: OpenFOAM 명령을 실행하는 순서.
6. `openfoam/analyze.py`: 총량, 평균 위치, 바닥 0.5 m 아래 비율.
7. `report_figures.py`: 계산 배열을 그래프로 표현하는 후처리.

```powershell
# 1D 공간·시간 오차를 직접 다시 계산
py -X utf8 run.py verify

# 안정성 비교를 직접 다시 계산
py -X utf8 run.py stability

# 유량·확산계수·동일 총량 방류 비교 7개를 직접 다시 계산
py -X utf8 -m two_layer.run_scenarios --all

# 계산 결과와 원본을 비교
py -X utf8 run.py check --full
```

OpenFOAM을 별도로 설치한 뒤에는 다음처럼 실행합니다.

```powershell
py -X utf8 run.py foam --wind 6 --refine 2 --end 10
py -X utf8 run.py foam-all
```

계산 폴더는 Windows 기준 `C:/ACE635_runs`에 생성됩니다. 그 안의
`case.foam`을 ParaView에서 여세요. `C`는 정규화 농도이고, `U`는 유속입니다.

그림별 코드 대응과 실험 조건은 [README.md](README.md)에,
보조 검증과 재현 범위는 [재현 안내](docs/REPORT_REPRODUCTION.md)에 있습니다.
