# OpenFOAM v2606 풀이 소스

이 폴더는 OpenCFD의 [v2606 공식 소스](https://dl.openfoam.com/source/v2606/OpenFOAM-v2606.tgz)에서 복사한 원문입니다. 계산식·저작권 표시를 수정하지 않았습니다. 라이선스는 이 폴더의 `LICENSE.md`를 따릅니다.

프로젝트의 `Allrun`은 설치된 OpenFOAM 실행 파일을 호출합니다. 이 폴더의 파일을 직접 컴파일하거나 실행하지 않습니다. Windows 설치본에는 C++ 풀이 소스가 없어, 같은 릴리스의 공개 원문을 함께 제공합니다. Windows 실행 파일과 이 원문의 바이너리 일치 여부를 확인한 것은 아닙니다.

| 파일 | 찾아볼 내용 |
|---|---|
| `buoyantBoussinesqPimpleFoam.C` | 시간 전진, PIMPLE 반복, UEqn·pEqn 호출 |
| `UEqn.H` | 유속 방정식 조립과 예측 유속 풀이 |
| `pEqn.H` | 압력 방정식 풀이, 면 유량·유속 보정 |
| `scalarTransport.C` | 농도 방정식 조립·풀이. 체적 유량 분기에서 `s`가 C에 해당 |
| `EulerDdtScheme.C` | 현재 셀의 대각계수와 이전 시각 값의 우변 조립 |
| `gaussConvectionScheme.C` | 면 유량·보간 가중치로 이웃 셀 계수 조립 |
| `gaussLaplacianScheme.C` | 확산계수·면적·셀 간 거리로 확산 계수 조립 |
| `fvScalarMatrix.C` | 경계 기여를 포함한 스칼라 연립방정식 풀이 연결 |
| `fvMatrixSolve.C` | 벡터 성분별 풀이와 선형 솔버 연결 |
| `lduMatrixATmul.C` | 셀 연결 주소를 이용한 실제 행렬×벡터 계산 |
| `PBiCGStab.C` | U·C 연립방정식의 반복 풀이 |
| `PCG.C` | 압력 연립방정식의 반복 풀이 |

## 1. 농도 방정식 조립

`scalarTransport.C`의 `phi.dimensions() == dimVolume/dimTime` 분기가 현재 모델에 해당합니다.

```cpp
fvScalarMatrix sEqn
(
    fvm::ddt(s)
  + fvm::div(phi, s, divScheme)
  - fvm::laplacian(D, s, laplacianScheme)
 ==
    fvOptions_(s)
);
```

`s`는 설정한 농도장 C, `phi`는 셀 경계면을 통과하는 체적 유량입니다. `fvm::` 연산자는 해당 항을 행렬에 더합니다. `fvOptions_(s)`는 추가 체적 소스 설정이며, 현재 방류는 별도의 경계조건으로 들어옵니다.

## 2. 이전 값과 다음 값의 구분

`EulerDdtScheme.C`의 정지 격자 분기입니다.

```cpp
fvm.diag() = rDeltaT*mesh().Vsc();
fvm.source() = rDeltaT*vf.oldTime().primitiveField()*mesh().Vsc();
```

`rDeltaT`는 1/Δt, `Vsc()`는 정지 격자의 셀 부피입니다. 다음 농도에 곱할 V/Δt를 대각계수에 넣고, 이미 알고 있는 이전 농도×V/Δt를 우변에 넣습니다. 여기서 `source()`는 행렬의 우변 전체를 뜻하며 방류량만을 뜻하지 않습니다.

## 3. 이웃 셀 계수

`gaussConvectionScheme.C`의 실제 조립 부분입니다.

```cpp
fvm.lower() = -weights.primitiveField()*faceFlux.primitiveField();
fvm.upper() = fvm.lower() + faceFlux.primitiveField();
fvm.negSumDiag();
```

하나의 내부 면은 owner 셀과 neighbour 셀을 연결합니다. `lower()`와 `upper()`는 연결된 두 셀의 비대각계수이며, 위·아래 방향의 유속을 뜻하지 않습니다. `weights`는 설정한 보간법에서 얻습니다. 현재 C에는 vanLeer를 사용합니다. 이 가중치는 농도 분포에 따라 정해지므로, 계수까지 미래 값으로 완전히 알려져 있다는 뜻은 아닙니다.

확산항은 `gaussLaplacianScheme.C`에서 조립합니다.

```cpp
fvm.upper() = deltaCoeffs.primitiveField()*gammaMagSf.primitiveField();
fvm.negSumDiag();
```

직교 격자에서는 `deltaCoeffs`가 셀 중심 간 거리의 역수, 스칼라 확산의 `gammaMagSf`가 확산계수×면적에 대응합니다. 농도 방정식에는 **마이너스** `fvm::laplacian`으로 들어가므로 최종 확산 계수의 부호가 바뀝니다.

## 4. 연립방정식 풀이

조립된 식은 `A c_new = b`입니다. 각 행에는 현재 셀과 이웃 셀의 미지 농도가 함께 들어갑니다. `sEqn.solve(schemesField_)`에서 `fvSolution`의 선형 솔버 설정을 읽어 풉니다.

현재 설정은 U·C에 PBiCGStab/DILU, 압력에 PCG/DIC입니다. Python 검증의 `splu`처럼 전체 행렬을 직접 LU 분해하는 방식과 구분해야 합니다. DILU는 반복 풀이를 돕는 불완전 LU 전처리입니다.

`lduMatrixATmul.C`는 `upperAddr()`·`lowerAddr()`의 셀 번호를 사용해 이웃 셀 값에 계수를 곱합니다. `PBiCGStab.C`는 이 계산을 반복하며 잔차를 줄입니다. 같은 시간 단계 안의 선형 반복, PIMPLE 압력–유속 반복, 물리 시간 전진은 서로 다른 반복입니다.

## 5. 왜 Python과 OpenFOAM을 함께 쓰는가

- **Python 1D 검증:** FVM·P1 FEM의 행렬을 직접 조립하고 같은 BE·CN 시간 적분으로 비교합니다.
- **OpenFOAM 2D 방류:** 유속·압력·농도를 FVM으로 계산합니다.
- **동일 조건 비교:** `supplemental/matched_case.py`와 `compare.py`에서 Python 1D와 OpenFOAM의 같은 수송 조건을 비교합니다.

FVM 수송 시험은 OpenFOAM으로도 실행할 수 있습니다. OpenFOAM의 표준 유체 풀이를 설정만 바꿔 P1 FEM으로 전환할 수는 없으므로, FEM 비교에는 별도 구현이나 FEM 프로그램이 필요합니다. 프로그램을 옮길 때는 방정식뿐 아니라 격자·초기조건·경계조건·시간 적분·비교 기준도 맞춰야 합니다.
