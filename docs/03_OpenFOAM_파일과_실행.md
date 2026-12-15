# OpenFOAM 입력 파일을 읽는 순서

## 먼저 이 세 가지를 구분하세요

- **Python**: 방류량과 바람으로 입력값을 구하고 파일을 씁니다.
- **OpenFOAM 도구와 솔버**: 격자를 만들고, 유속·압력·농도 방정식을 풉니다.
- **후처리 Python**: 저장된 결과를 읽어 표와 그림을 만듭니다.

OpenFOAM 본체의 C++ 소스·실행 파일 전체는 ZIP에 넣지 않았습니다. 별도 설치하는 외부 프로그램입니다. ZIP에는 이번 본문에 사용한 입력 파일, 생성 코드, 실행 스크립트, 후처리와 기준 데이터가 있습니다. API 문서는 <https://api.openfoam.com/2606/>에서 볼 수 있습니다.

## 1. system/blockMeshDict

`vertices`는 꼭짓점, `blocks`는 나누는 셀 수, `simpleGrading`은 셀 크기의 변화 비율입니다.

```text
hex (...) (80 1 48) simpleGrading (... 1 1)
```

x방향 80개, y방향 한 층, z방향 48개라는 뜻입니다. 전체는 왼쪽·방류구 위·오른쪽 세 블록이고 x방향 개수는 80+16+120입니다. 앞뒤 면의 `empty` 조건으로 2D 계산을 구성합니다.

## 2. 0.orig/U와 0.orig/C

`internalField`는 초기 내부 값입니다. U와 C 모두 처음에 0입니다. `boundaryField`에는 경계별 규칙을 넣습니다.

| 경계 이름 | 의미 |
|---|---|
| inlet | 이름과 달리 현재 모델에서는 왼쪽의 정지 벽. 하천 유입을 지정하지 않음 |
| outlet | 오른쪽 열린 경계 |
| bottom | 방류구를 제외한 바닥 |
| port | 위쪽으로 물과 추적자가 들어오는 바닥 방류구 |
| top | 수직 통과는 막고 바람 전단응력을 가하는 수면 |
| frontAndBack | 2D를 위한 empty 면 |

C의 `mixed` 조건은 이류와 확산을 합친 총 공급량을 맞춥니다. `valueFraction`이 1보다 작다고 공급수 자체의 기준 농도가 줄었다는 뜻은 아닙니다.

## 3. system/fvSchemes

```text
ddtSchemes { default Euler; }
div(phi,U) Gauss linearUpwind grad(U);
div(phi,C) Gauss vanLeer;
```

여기서 Euler는 OpenFOAM의 **implicit Euler**입니다. 안정성 시험의 explicit Forward Euler와 혼동하지 마세요. `phi`는 셀 경계면의 체적유량입니다.

현재 본문 계산은 원래의 직교 사각 단면 격자를 사용합니다. 이전 대화에서 중단한 새 삼각형 격자용 설정을 이 ZIP에 섞지 않았습니다.

## 4. system/fvSolution

```text
momentumPredictor yes;
nOuterCorrectors 12;
nCorrectors 2;
```

한 물리 시간 단계 안에서 유속과 압력을 반복해서 맞춥니다. 12번 반복한다고 물리 시간이 12번 앞으로 진행하는 것은 아닙니다. 선형계 풀이 방법과 허용 잔차도 이 파일에 있습니다.

압력은 PCG/DIC, 유속·농도 등은 PBiCGStab/DILU를 사용합니다. 1D Python 검증의 `splu`와는 선형계를 푸는 구체적인 알고리즘이 다릅니다.

## 5. system/controlDict

```text
endTime 600;
deltaT 0.01;
adjustTimeStep yes;
maxCo 0.5;
maxDeltaT 0.25;
```

실제 방류는 적응 시간 간격입니다. 1D 공간 검증에서 고정한 Δt=0.001초와 다릅니다. `functions/tracer`의 `scalarTransport`가 흐름을 이용해 C를 계산합니다. `alphaD=0.1`, `nu=0.005`, `nut=0`이므로 농도 확산계수는 0.0005 m²/s입니다.

`budgetInventory`, `budgetAdv_*`, `budgetMol_*`, `budgetFlow_*`는 저장량과 경계 유출입을 기록합니다. 이후 `audit_case()`가 시간별 기록을 합산해 보존을 검사합니다.

## 6. 현재 사용하지 않는 파일도 있나요?

솔버와 호환되는 원래 입력 세트를 유지하기 위해 k, epsilon, nut, alphat 파일과 관련 설정이 남아 있습니다. 현재 `turbulenceProperties`는 laminar이고 k–epsilon 난류 방정식을 푸는 모델이 아닙니다. 상수 유효 점성계수를 지정해 사용합니다. T는 0으로 고정해 농도 차이에 의한 밀도·부력 효과를 끈 상태입니다.

## 설치 위치가 다를 때

현재 PC에서는 다음 조합으로 실행 연결을 검사했습니다.

```text
OpenFOAM v2606
C:/Program Files/Keysight/OpenFOAM/v2606/msys64/usr/bin/bash.exe
/home/ofuser/OpenFOAM/OpenFOAM-v2606/etc/bashrc
```

다른 위치에 설치했다면 PowerShell에서 실제 설치 경로를 지정하세요.

```powershell
$env:ACE635_OPENFOAM_BASH = '실제 bash.exe의 전체 경로'
$env:ACE635_OPENFOAM_BASHRC = 'MSYS 안의 실제 OpenFOAM bashrc 경로'
py -X utf8 run.py foam --wind 6 --refine 2 --end 10
```

계산 폴더는 영문 경로를 사용하세요. Python 코드 폴더는 다른 위치에 있어도 기본 CFD 계산 폴더는 `C:/ACE635_runs`입니다. `--case-parent C:/다른영문폴더`로 바꿀 수 있습니다.

Linux에서는 OpenFOAM 환경을 불러온 터미널에서 실행하거나 `ACE635_OPENFOAM_BASHRC`를 지정할 수 있습니다. 이번 연결 실행 검사는 Windows v2606에서 수행했으며 Linux에서 새 실행을 검사했다고 주장하지 않습니다.

## ParaView

실제 계산이 끝난 케이스의 `case.foam`을 엽니다. C가 정규화 농도, U가 유속입니다. `reference_data`의 NPZ는 Python 그림용 배열이고 ParaView가 바로 읽는 OpenFOAM 케이스는 아닙니다. ParaView로 보려면 실제 케이스를 생성하고 계산해야 합니다.
