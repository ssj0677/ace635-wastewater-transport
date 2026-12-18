# 2D Python FVM: 방류 유속·압력·농도 직접 계산

OpenFOAM 프로그램을 실행하지 않고 Python이 행렬을 조립하고 SciPy 선형 솔버로 풉니다.
기존 `openfoam/` 폴더에서 공유하는 것은 Python으로 작성된 조건·격자 설계 함수뿐입니다.
`solver.py`는 초기 정지 상태에서 독립적으로 계산하고, 기존 OpenFOAM 계산장은 `compare.py`의 비교 단계에서 읽습니다.

## 실행

저장소의 `run.py`와 `requirements.txt`가 있는 폴더에서 실행합니다.

```powershell
py -m pip install -r requirements.txt
py -X utf8 -m python_fvm.solver --wind 6 --end 10 --refine 2
py -X utf8 -m python_fvm.solver --all --output outputs/python_all
py -X utf8 -m python_fvm.compare --data-parent outputs/python_all --output outputs/python_comparison
py -X utf8 -m python_fvm.verify --output outputs/python_verification
```

이미 계산한 600초 자료로 비교 그림만 다시 그리려면 다음 명령을 사용합니다.

```powershell
py -X utf8 -m python_fvm.compare --data-parent reference_data/python_fvm --output outputs/python_saved_comparison
```

각 출력 경로는 새 폴더여야 합니다. 다시 실행할 때는 다른 이름을 지정합니다.
`--all`은 무풍·+6·−6 m/s를 각각 600초까지 계산합니다.
`fields.npz`에는 시각별 C·p·수평 유속 u·수직 유속 w가 저장됩니다.
`p`는 정수압을 분리한 동적 운동학적 압력(m²/s²)이며, OpenFOAM의 `p_rgh`와 비교합니다.

## 순서도와 코드

| 순서 | 코드 | 계산 내용 |
|---|---|---|
| 1. 격자 | `grid.py: Grid.from_problem()` | 원래의 비균일 x·균일 z 격자, 216×48셀 |
| 2. 초기·경계조건 | `solver.py: run()` | 정지 유속·농도 0, 방류·수면 전단·열린 출구 |
| 3. 유속 예측 | `momentum.py: Momentum.advance()` | 운동량 행렬의 오른쪽을 만들고 예측 u·w 풀이 |
| 4. 압력 보정 | `momentum.py: Momentum.project()` | 셀별 순유출을 0으로 만드는 압력 보정량 풀이 |
| 5. 유속 수정·반복 | `momentum.py: Momentum.advance()` | 압력 기울기로 면 유속 수정, 같은 시각에서 반복 |
| 6. 농도 | `transport.py: Transport.advance()` | 새 면 유량으로 BE 이류·확산 행렬 풀이 |
| 7. 보존 점검 | `solver.py: run()` | 저장량+누적 유출−누적 공급량 확인 |
| 8. 다음 시각 | `solver.py: run()` | u·w·p·C가 같은 다음 시각이 된 후 시간 갱신 |

자세한 코드 해설은 `연구흐름_코드해설.html`을 브라우저에서 열면 볼 수 있습니다.

## 이웃 셀과 implicit 풀이

`grid.py: diffusion_matrix()`는 공유 면마다 G=νA/d 또는 DA/d를 계산합니다.
현재 셀 대각에 +G, 이웃 셀 열에 −G를 넣고 반대쪽 셀에도 같은 관계를 조립합니다.
시간항 V/Δt를 대각에 더하고 이전 값×V/Δt를 우변에 넣습니다.

`splu(A)`가 연립방정식을 분해하고, `solve(rhs)`가 모든 셀의 새 값을 함께 구합니다.
운동량에서는 점성·시간항 행렬을 풀고 이류·압력을 같은 시각의 반복으로 맞춥니다.
농도에서는 상류 행렬에 van Leer 제한 플럭스 보정을 반복 적용합니다.
농도를 강제로 0–1로 잘라 맞추는 처리는 하지 않습니다.

## 기존 OpenFOAM과 같은 점과 다른 점

- 같은 점: 영역·셀 경계·방류량·슬롯·바람·점성·확산·최대 시간 간격·Courant 상한·초기 조건.
- Python은 유속을 셀 면에 저장하는 엇갈림 격자와 압력 투영 반복을 사용합니다.
- OpenFOAM은 셀 중심 유속과 PIMPLE을 사용합니다. 두 알고리즘의 반복 횟수는 일대일 대응하지 않습니다.
- 운동량의 선형 상류 재구성과 농도의 van Leer 제한식을 독립적으로 구현했습니다.
- 비교할 때 면 유속을 셀 중심으로 평균해 같은 위치·시각의 체적 가중 상대 L2 오차를 계산합니다.
- 현장 관측 검증이 아닌 수치 구현 간 비교입니다. 밀도 변화·조석·파랑·침전은 모델에 포함되지 않습니다.

## 확인 범위

`verify.py`는 압력 Poisson 해석해, 압력 보정의 연속 방정식, 점성 전단류 해석해,
이류·확산 Gaussian 해석해를 확인합니다. 점성 시험은 공유 확산 연산자 검증이며
방류구와 벽을 모두 포함한 2D 유동의 해석해 검증을 뜻하지 않습니다.
전단류의 시간 오차는 같은 공간 행렬의 정확한 시간 진화와 비교해 공간 오차를 분리했습니다.
Gaussian 시험은 공간 간격과 시간 간격을 따로 줄입니다. BE는 안정적이어도 시간 간격이 크면 수치적 퍼짐이 커집니다.

OpenFOAM의 비교용 농도·유속은 기존 `reference_data/wind/`의 저장 배열입니다.
압력은 같은 원래 케이스의 `p_rgh`를 읽어 `pressure_reference.npz`에 저장했고,
그 케이스의 U·C가 기존 기준 배열과 일치함을 확인했습니다.

## 600초 비교 결과

오차는 같은 셀 중심에서 셀 부피로 가중한 상대 L2 차이입니다.

| 바람 | C 차이 | 유속 벡터 차이 | 압력 차이 |
|---|---:|---:|---:|
| 무풍 | 0.084% | 0.423% | 0.711% |
| +6 m/s | 0.100% | 0.398% | 0.266% |
| −6 m/s | 0.057% | 0.498% | 0.157% |

평균 x 차이는 최대 0.00209 m, 바닥 부근 비율 차이는 최대 0.0202%p였습니다.
Python 계산의 최대 상대 물질 보존 잔차는 약 2.7×10⁻¹⁴였습니다.
기준 계산장·비교 CSV·검증 JSON·계산법과 코드 해시는 `reference_data/python_fvm/`에 있습니다.
