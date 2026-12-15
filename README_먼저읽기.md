> 이 문서는 이전 발표자료용 학습 안내입니다. 최종 보고서의 코드 범위와 그림 번호는 README.md 및 README_KO.md를 먼저 보세요.

# ACE635 본문 코드: 학생 설명판

대상은 사용자가 2026-12-14에 저장한 `ACE_수정중5.pptx`의 **Methods와 본문 21–27페이지 직접 결과**입니다. 현재 파일은 본문 30페이지, 전체 67페이지입니다. 부록의 삼각형·사각형 확산, 전단류, top-hat, 유량·확산계수 민감도 및 중단한 추가 실험 코드는 포함하지 않았습니다. PPT 파일 자체는 변경하지 않았습니다.

## 처음에는 이 세 파일만 읽으세요

1. **`verification/transport_1d.py`**: 셀을 나누고, 이웃 셀 계수를 행렬에 넣고, implicit으로 다음 농도를 구하는 핵심 계산입니다.
2. **`openfoam/build_case.py`**: 방류량·바람을 경계조건으로 바꾸고 OpenFOAM 입력 파일을 만듭니다.
3. **`openfoam/analyze.py`**: 계산된 농도에서 평균 위치와 바닥 비율을 구합니다.

함수 읽는 순서는 [코드 학습 가이드](docs/01_코드_학습가이드.md), 슬라이드와 파일의 관계는 [대응표](docs/02_슬라이드_코드_대응표.md)에 있습니다.

## 무엇이 바뀌었나요?

- `solve()` 안에 섞여 있던 FVM·FEM·시간 계산을 각각의 함수로 분리했습니다.
- `N, h, M, K, c, lu` 같은 짧은 이름을 `cell_count, spacing, mass_matrix, transport_matrix, concentration, linear_solver`처럼 풀어 썼습니다.
- 한국어 주석과 각 함수의 역할을 추가했습니다.
- 원본의 AST 추출, 실행 중 소스 복사, 개인 작업 폴더 경로 의존성을 없앴습니다.
- 안정성 비교의 implicit 풀이를 FFT 대신 동일한 방정식의 희소행렬 LU 풀이로 표현했습니다. 원본 농도 배열과의 일치를 확인했습니다.
- 별도 실행 명령을 넣었습니다. 파일을 import하는 것만으로 계산이 시작되지 않습니다.

**계산 조건·공간 계수·BE/CN 식·실제 방류의 수치 설정은 유지했습니다.** 숫자를 보기 좋게 맞추거나 농도 진동·음수를 잘라내지 않았습니다.

## 실행 준비

ZIP을 풀고, `run.py`가 있는 폴더에서 PowerShell 또는 터미널을 여세요.

```powershell
py -m pip install -r requirements.txt
```

Windows에서는 아래처럼 `py -X utf8`을 사용하면 한국어 출력이 잘 보입니다. 다른 환경에서 `py`가 없으면 `python`으로 바꾸세요. 실제 검사 환경의 버전은 `tested_environment.json`에 기록했습니다.

## 추천 실행 순서

### 1. 계산 없이 저장된 발표 데이터로 그림부터 확인

```powershell
py -X utf8 run.py figures
```

OpenFOAM을 설치하지 않아도 됩니다. 본문 21–24쪽 그래프, 26쪽 바람 GIF, 27쪽 농도·유속 그림과 표가 새 `outputs` 폴더에 만들어집니다. GIF가 필요 없으면 `--no-gif`를 붙이세요.

이 명령은 **기존 계산 배열을 다시 그리는 것**입니다. 새로운 CFD 계산을 수행한 것은 아닙니다.

### 2. 빠르게 1D 계산을 경험

```powershell
py -X utf8 run.py verify --demo
```

격자 100개, 시간 간격 1초로 세 방법을 계산합니다. 시간 간격이 발표와 다르므로 학습용입니다. 출력 폴더와 JSON에도 demo라고 표시됩니다.

### 3. 본문 21–23쪽을 같은 조건으로 재계산

```powershell
py -X utf8 run.py verify
```

- 공간: h = 4 / 2 / 1 / 0.5 m, Δt = 0.001초 고정.
- 시간: h = 1 m 고정, Δt = 10 / 5 / 2 / 1 / 0.5 / 0.25초.
- 최미세 격자에서 Δt를 0.0005초로 줄이는 보조 검사 1개.
- 실제 선형계 계산은 총 25개입니다. 작은 Δt 때문에 컴퓨터에 따라 시간이 걸립니다.

### 4. 본문 24쪽 안정성 비교

```powershell
py -X utf8 run.py stability
```

FTCS·FTBS·BE 풍상·CN 중앙을 **같은 h=1 m, Δt=0.8초, Co=0.8**에서 계산합니다. 물리 확산은 0입니다.

### 5. OpenFOAM 입력 파일만 만들기

```powershell
py -X utf8 run.py prepare --wind 6
```

솔버는 실행하지 않습니다. 생성한 `system/blockMeshDict`, `0.orig/U`, `0.orig/C`를 열어보세요. 기본 생성 위치는 `C:/ACE635_runs`입니다. 시간·격자·방류 경계값을 코드와 연결해 읽을 수 있습니다.

### 6. 실제 OpenFOAM 계산

먼저 OpenFOAM이 별도로 설치되어 있어야 합니다. Python 패키지 설치만으로 OpenFOAM 본체가 설치되지는 않습니다.

```powershell
# 짧은 연결 확인: 발표 결과의 600초 계산은 아닙니다.
py -X utf8 run.py foam --wind 6 --refine 2 --end 10

# 발표와 같은 주요 조건: 한 바람 조건
py -X utf8 run.py foam --wind 6

# 세 조건을 순서대로 계산하고 GIF·표까지 만들기
py -X utf8 run.py foam-all
```

기본 조건은 10,368셀, 종료 600초, 최대 Δt=0.25초, 적응 시간 간격, vanLeer 농도 이류, implicit Euler, PIMPLE 바깥 반복 12회입니다. 새 케이스 이름을 자동으로 만들므로 과거 결과를 덮어쓰지 않습니다.

ParaView에서는 계산 폴더의 `case.foam`을 열고 **`C`**를 선택하세요. `T`는 현재 모델에서 일정하게 둔 밀도 대리 변수이고, 표시할 추적자 농도가 아닙니다.

설치 위치가 다를 때의 설정은 [OpenFOAM 안내](docs/03_OpenFOAM_파일과_실행.md)를 보세요.

## 검증 명령과 완료한 검사

```powershell
# 네 안정성 배열, 세 바람 지표, 세 조건의 입력 파일 확인
py -X utf8 run.py check

# 위 검사 + 본문의 1D 계산 25개 재실행
py -X utf8 run.py check --full
```

패키징 과정에서 `--full`에 해당하는 검사를 완료했습니다.

- 1D 계산 25개: 원본과 비교한 보고 오차값 차이 0.
- 안정성 최종 농도 배열: 최대 차이 약 3.9×10⁻¹⁵.
- 저장된 세 바람 결과에서 재계산한 지표: 원본 감사값과 차이 0.
- OpenFOAM 입력: 세 바람 조건의 각 17개 파일, 총 51개에서 주석·공백·동일 숫자의 표기를 제외한 내용 일치.
- 실제 OpenFOAM 연결: 거친 격자의 10초 실행과 물·추적자 보존 검사를 완료.

이번 코드 정리에서 세 바람의 600초 CFD를 모두 새로 돌렸다는 뜻은 아닙니다. 그 원래 계산 배열은 `reference_data/wind`에 넣었고, 새 입력 생성기와 실행 경로를 위 방식으로 확인했습니다. 자세한 기록은 `validation_results`에 있습니다.

## 자료를 해석할 때

- 1D 검증은 일정한 유속을 지정합니다. 유속·압력을 직접 구하는 2D 방류와 역할이 다릅니다.
- 시간 오차 그래프는 `temporal_L2_percent`를 사용합니다. 전체 해석해 오차 `L2_percent`와 다릅니다.
- 1D 사인파 c는 배경에서의 변동량이므로 음수가 가능합니다.
- 안정하다는 것은 정확하다거나 모든 농도가 양수라는 뜻이 아닙니다.
- 방류 모델은 균일 밀도, 고정 수면, 상수 유효 점성·확산계수의 이상화 모델입니다.
- 본문 25쪽의 사용자 ParaView 화면은 수동 캡처입니다. 창 배치·카메라와 어느 바람 조건인지는 코드로 확정할 수 없습니다. 패키지의 `computed_early_and_late_fields`는 +6 m/s라고 명시한 별도 계산장 그림입니다.
- 본문 29쪽 결론에서 요약한 부록 전용 추가 계산은 사용자의 범위 선택에 따라 제외했습니다.

## 파일 구성

```text
run.py                         실행 시작점
verification/transport_1d.py    FVM·FEM 행렬과 BE·CN 풀이
verification/run_verification.py  공간·시간 시험 조건
verification/stability.py      네 방법의 안정성 비교
openfoam/mesh.py               방류 격자 설계
openfoam/build_case.py         초기·경계조건과 입력 파일 생성
openfoam/Allrun                실제 blockMesh·checkMesh·솔버 실행
openfoam/runtime.py            설치 환경 연결
openfoam/read_fields.py        저장된 OpenFOAM 파일 읽기
openfoam/analyze.py            보존·평균 위치·바닥 비율
plots.py                       그래프·CSV·GIF 작성
templates/                     발표 당시 주요 OpenFOAM 설정
reference_data/                비교 기준과 저장된 주요 계산 배열
validation/                    원본 대조 검사 코드
validation_results/            패키지 작성 중 완료한 검사 기록
docs/                          한국어 학습 안내와 대응표
preview/                       바로 볼 수 있는 그림·GIF
provenance.json                원본 출처와 SHA256
```
