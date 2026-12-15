from pathlib import Path
import sys
import json
import hashlib
import re
import subprocess
import shlex
import time
import numpy as np
from scipy.special import erf

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from openfoam.runtime import default_case_parent, command_for_case
from supplemental.foam_io import geometry, field

ROOT = Path(__file__).resolve().parents[1] / "outputs/matched"
CASES = default_case_parent() / "matched_transport"

L = 400.0
H = 5.0
B = 100.0
D = 0.5
RHO = 1000.0
NZ = 4


def header(cls, obj):
    return f"FoamFile {{ version 2.0; format ascii; class {cls}; object {obj}; }}\n"


def fingerprint(root):
    return {
        p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for sub in ["0.orig", "constant", "system"]
        for p in sorted((root / sub).rglob("*"))
        if p.is_file() and "polyMesh" not in p.parts
    }


def command(root, cmd, log):
    root = Path(root)
    runner = root / "Allrun"
    runner.write_text(
        '#!/bin/sh\nset -eu\ncd "$(dirname "$0")"\n' + cmd + "\n", encoding="utf-8"
    )
    with (root / log).open("w", encoding="utf-8") as output:
        result = subprocess.run(
            command_for_case(root),
            stdout=output,
            stderr=subprocess.STDOUT,
            timeout=7200,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    if result.returncode:
        raise RuntimeError(str(root / log))


def gaussian_average(x, dx, t, u):
    sigma0 = 10.0
    sigma = np.sqrt(sigma0**2 + 2 * D * t)
    centre = 150 + u * t
    return (
        sigma0
        * np.sqrt(np.pi / 2)
        / dx
        * (
            erf((x + dx / 2 - centre) / (np.sqrt(2) * sigma))
            - erf((x - dx / 2 - centre) / (np.sqrt(2) * sigma))
        )
    )


def make(name, kind, nx, dt, end=None):
    root = CASES / name
    if root.exists():
        raise FileExistsError(root)
    for sub in ["0.orig", "constant", "system"]:
        (root / sub).mkdir(parents=True)
    end = float(end if end is not None else (600 if kind == "pulse" else 3600))
    dx = L / nx
    u = 0.02 if kind == "pulse" else 10000 / 86400 / (B * H)
    vertices = [
        (0, 0, 0),
        (L, 0, 0),
        (L, B, 0),
        (0, B, 0),
        (0, 0, H),
        (L, 0, H),
        (L, B, H),
        (0, B, H),
    ]
    mesh = (
        header("dictionary", "blockMeshDict")
        + "scale 1;\nvertices (\n"
        + "\n".join("(%g %g %g)" % v for v in vertices)
        + f"\n);\nblocks (hex (0 1 2 3 4 5 6 7) ({nx} 1 {NZ}) simpleGrading (1 1 1));\nedges ();\nboundary\n(\n"
    )
    for p, typ, faces in [
        ("inlet", "patch", "(0 4 7 3)"),
        ("outlet", "patch", "(1 2 6 5)"),
        ("bottom", "wall", "(0 3 2 1)"),
        ("top", "wall", "(4 5 6 7)"),
        ("frontAndBack", "empty", "(0 1 5 4) (3 7 6 2)"),
    ]:
        mesh += f"{p} {{ type {typ}; faces ({faces}); }}\n"
    (root / "system/blockMeshDict").write_text(
        mesh + ");\nmergePatchPairs ();\n", encoding="utf8"
    )
    inlet = (
        "type fixedValue; value uniform 0;"
        if kind == "pulse"
        else f"type mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform {u/(u+2*D/dx):.17g}; value uniform 0;"
    )
    T = (
        header("volScalarField", "T")
        + "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField {\n"
        + f"inlet {{ {inlet} }}\noutlet {{ type zeroGradient; }}\nbottom {{ type zeroGradient; }}\ntop {{ type zeroGradient; }}\nfrontAndBack {{ type empty; }}\n}}\n"
    )
    (root / "0.orig/T").write_text(T, encoding="utf8")
    U = (
        header("volVectorField", "U")
        + f"dimensions [0 1 -1 0 0 0 0];\ninternalField uniform ({u:.17g} 0 0);\nboundaryField {{\n"
    )
    for p in ["inlet", "outlet", "bottom", "top"]:
        U += f"{p} {{ type fixedValue; value uniform ({u:.17g} 0 0); }}\n"
    (root / "0.orig/U").write_text(
        U + "frontAndBack { type empty; }\n}\n", encoding="utf8"
    )
    (root / "constant/transportProperties").write_text(
        header("dictionary", "transportProperties") + f"DT {D};\n", encoding="utf8"
    )
    funcs = """gradient { type grad; libs (fieldFunctionObjects); field T; result gradT; executeControl timeStep; executeInterval 1; writeControl none; }
inventory { type volFieldValue; libs (fieldFunctionObjects); regionType all; operation volIntegrate; fields (T); log false; writeFields no; writePrecision 16; writeControl timeStep; writeInterval 1; }
"""
    for p in ["inlet", "outlet", "bottom", "top"]:
        for namef, op, ff, weight in [
            ("adv", "weightedSum", "T", "weightField phi;"),
            ("diff", "areaNormalIntegrate", "gradT", ""),
            ("flow", "sum", "phi", ""),
        ]:
            funcs += f"{namef}_{p} {{ type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name {p}; operation {op}; fields ({ff}); {weight} log false; writeFields no; writePrecision 16; writeControl timeStep; writeInterval 1; }}\n"
    control = header("dictionary", "controlDict") + f"""application scalarTransportFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT {dt}; adjustTimeStep no;
writeControl runTime; writeInterval {min(end,100 if kind=='pulse' else 600)}; purgeWrite 0; writeFormat ascii; writePrecision 16; writeCompression off;
timeFormat general; timePrecision 14; runTimeModifiable false;
functions {{ {funcs} }}
"""
    (root / "system/controlDict").write_text(control, encoding="utf8")
    (root / "system/fvSchemes").write_text(
        header("dictionary", "fvSchemes") + """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,T) Gauss upwind; }
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
fluxRequired { default no; T; }
""",
        encoding="utf8",
    )
    (root / "system/fvSolution").write_text(
        header("dictionary", "fvSolution")
        + """solvers { T { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 2000; } }
SIMPLE { nNonOrthogonalCorrectors 0; }
""",
        encoding="utf8",
    )
    meta = dict(
        name=name,
        kind=kind,
        L=L,
        H=H,
        B=B,
        D=D,
        rho=RHO,
        nx=nx,
        nz=NZ,
        dx=dx,
        dt=dt,
        end=end,
        u=u,
        Q_m3_s=u * B * H,
        Q_day=10000 if kind == "source" else None,
        solver="scalarTransportFoam v2606; prescribed U, no momentum solve",
        scalar="T is dimensionless passive C*, not temperature",
        source=(
            "mixed total inward flux Q*Ceff, Ceff1"
            if kind == "source"
            else "no continuing source; initial Gaussian cell averages"
        ),
        matched=[
            "geometry and cross-section",
            "constant velocity",
            "diffusivity",
            "initial cell averages",
            "inlet/outlet and zero transverse flux",
            "time grid",
            "first-order upwind and centered diffusion",
            "backward Euler time integration (main comparison)",
        ],
        scope="New frozen-flow single-density transport benchmark, not the previous variable-depth two-layer hydrodynamic case or wind case.",
        boundaries=dict(
            inlet="T0 Dirichlet" if kind == "pulse" else "Robin total scalar flux",
            outlet="zero normal concentration gradient",
            top_bottom="zero scalar flux, prescribed tangential U",
            front_back="empty",
        ),
        reference="Independent Python1D backward Euler and legacy explicit flux comparator",
    )
    meta["input_sha256"] = fingerprint(root)
    (root / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf8")
    (root / "case.foam").touch()
    return root


def run(root):
    start = time.perf_counter()
    root = Path(root)
    m = json.loads((root / "metadata.json").read_text())
    initialhash = fingerprint(root)
    command(
        root,
        'cp -r 0.orig 0 && blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1 && grep -q "Mesh OK" log.checkMesh && postProcess -func writeCellCentres -time 0 > log.centres 2>&1 && postProcess -func writeCellVolumes -time 0 > log.volumes 2>&1',
        "bootstrap_prepare.log",
    )
    x, z, vol = geometry(root)
    if m["kind"] == "pulse":
        c = gaussian_average(x, m["dx"], 0, m["u"])
        p = root / "0/T"
        s = p.read_text()
        s = s.replace(
            "internalField uniform 0;",
            f"internalField nonuniform List<scalar>\n{len(c)}\n(\n"
            + "\n".join(f"{v:.17g}" for v in c)
            + "\n);",
        )
        p.write_text(s, encoding="utf8")
    (root / "initial_state_sha256.json").write_text(
        json.dumps(
            {
                p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in (root / "0").iterdir()
                if p.is_file()
            },
            indent=2,
        ),
        encoding="utf8",
    )
    command(root, "scalarTransportFoam > log.solver 2>&1", "bootstrap_solver.log")
    log = (root / "log.solver").read_text()
    assert re.search(r"^End\s*$", log, re.M)
    rec = dict(
        exit_code=0,
        wall_s=time.perf_counter() - start,
        inputs_unchanged=fingerprint(root) == initialhash,
        case=str(root),
    )
    (root / "execution.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("--kind", choices=["pulse", "source"], default="source")
    p.add_argument("--nx", type=int, default=100)
    p.add_argument("--dt", type=float, default=0.5)
    p.add_argument("--end", type=float)
    a = p.parse_args()
    run(make(a.name, a.kind, a.nx, a.dt, a.end))
