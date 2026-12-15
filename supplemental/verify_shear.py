"""Verification of the actual wind solver and shear BC against transient Couette flow."""
from pathlib import Path
import json,sys,re,shutil,time
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import matched_case as g
from foam_io import geometry,vector_field
from openfoam.runtime import default_case_parent
from datetime import datetime
R=Path(__file__).resolve().parents[1]
O=R/'outputs'/('shear_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'));O.mkdir(parents=True)
BASE=R/'templates/wind_reference'
CASES=default_case_parent()/('shear_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
H=2.;NU=.005;GAMMA=.0216;END=600.

def exact(z,dz):
 k=(np.arange(200)+.5)*np.pi/H
 av=(np.cos((z[:,None]-dz/2)*k)-np.cos((z[:,None]+dz/2)*k))/(dz*k)
 return GAMMA*z-2*GAMMA/H*np.sum((-1.)**np.arange(200)/k**2*av*np.exp(-NU*k*k*END),axis=1)
rows=[]
for nz,dt in [(16,.25),(32,.25),(64,.25),(64,.125)]:
 root=CASES/f'shear_iterated_nz{nz}_dt{str(dt).replace(".","p")}'
 if not root.exists():
  for sub in ['0','constant','system']:(root/sub).mkdir(parents=True)
  for f in ['g','transportProperties','turbulenceProperties']:shutil.copy2(BASE/'constant'/f,root/'constant'/f)
  for f in ['fvSchemes','fvSolution']:shutil.copy2(BASE/'system'/f,root/'system'/f)
  p=root/'system/fvSolution';p.write_text(p.read_text().replace('momentumPredictor no','momentumPredictor yes').replace('nOuterCorrectors 1;','nOuterCorrectors 12;'),encoding='utf8')
  vertices='(0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 2) (4 0 2) (4 1 2) (0 1 2)'
  mesh=g.header('dictionary','blockMeshDict')+f'scale 1; vertices ({vertices}); blocks (hex (0 1 2 3 4 5 6 7) (4 1 {nz}) simpleGrading (1 1 1)); edges (); boundary (\n'
  for name,typ,faces,extra in [('inlet','cyclic','(0 4 7 3)','neighbourPatch outlet;'),('outlet','cyclic','(1 2 6 5)','neighbourPatch inlet;'),('bottom','wall','(0 3 2 1)',''),('top','wall','(4 5 6 7)',''),('frontAndBack','empty','(0 1 5 4) (3 7 6 2)','')]:mesh+=f'{name} {{ type {typ}; {extra} faces ({faces}); }}\n'
  (root/'system/blockMeshDict').write_text(mesh+'); mergePatchPairs ();',encoding='utf8')
  U=g.header('volVectorField','U')+f'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField {{ inlet {{ type cyclic; }} outlet {{ type cyclic; }} bottom {{ type noSlip; }} top {{ type directionMixed; refValue uniform (0 0 0); refGradient uniform ({GAMMA} 0 0); valueFraction uniform (0 0 0 0 0 1); value uniform (0 0 0); }} frontAndBack {{ type empty; }} }}'
  (root/'0/U').write_text(U,encoding='utf8')
  for name,dims,wall in [('T','[0 0 0 1 0 0 0]','type zeroGradient;'),('p_rgh','[0 2 -2 0 0 0 0]','type fixedFluxPressure; value uniform 0;')]:
   a=g.header('volScalarField',name)+f'dimensions {dims}; internalField uniform 0; boundaryField {{ inlet {{ type cyclic; }} outlet {{ type cyclic; }} bottom {{ {wall} }} top {{ {wall} }} frontAndBack {{ type empty; }} }}'
   (root/'0'/name).write_text(a,encoding='utf8')
  (root/'system/controlDict').write_text(g.header('dictionary','controlDict')+f'application buoyantBoussinesqPimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {END}; deltaT {dt}; adjustTimeStep no; writeControl runTime; writeInterval 600; purgeWrite 0; writeFormat ascii; writePrecision 16; writeCompression off; timeFormat general; timePrecision 12; runTimeModifiable false;',encoding='utf8')
  (root/'metadata.json').write_text(json.dumps(dict(nz=nz,dt=dt,H=H,nu=NU,gradient=GAMMA,end=END,solver='buoyantBoussinesqPimpleFoam v2606',source='none',density='T=TRef=0, uniform',boundaries='periodic x, no slip bed, impermeable directional mixed shear top, empty y',reference='Transient shear diffusion eigenfunction series, exact cell averages; 200 modes'),indent=2),encoding='utf8')
 if not (root/'0/alphat').exists():
  (root/'0/alphat').write_text(g.header('volScalarField','alphat')+'dimensions [0 2 -1 0 0 0 0]; internalField uniform 0; boundaryField { inlet { type cyclic; } outlet { type cyclic; } bottom { type fixedValue; value uniform 0; } top { type fixedValue; value uniform 0; } frontAndBack { type empty; } }',encoding='utf8')
 if not (root/'600/U').exists():g.command(root,'blockMesh > log.blockMesh 2>&1 && checkMesh > log.checkMesh 2>&1 && grep -q "Mesh OK" log.checkMesh && postProcess -func writeCellCentres -time 0 > log.centres 2>&1 && postProcess -func writeCellVolumes -time 0 > log.volumes 2>&1 && buoyantBoussinesqPimpleFoam > log.solver 2>&1','bootstrap.log')
 (root/'case.foam').touch()
 x,z,v=geometry(root);u=vector_field(root,'600','U',len(x))[:,0];ref=exact(z,H/nz);err=float(100*np.sqrt(np.sum(v*(u-ref)**2)/np.sum(v*ref**2)))
 assert 'End' in (root/'log.solver').read_text();r=dict(nz=nz,cells=len(x),dz=H/nz,dt=dt,L2_pct=err,max_u=float(u.max()),case=str(root));rows.append(r);np.savez_compressed(O/f'shear_{nz}_{dt}.npz',x=x,z=z,v=v,u=u,exact=ref);print(json.dumps(r),flush=True)
(O/'shear_iterated_summary.json').write_text(json.dumps(dict(problem='Transient shear driven flow from rest, H2m, nu.005m2/s, top du/dz=.0216/s, bottom no slip, periodic x, t600s',reference='Analytical mixed-boundary eigenfunction series integrated over each cell',correction='momentumPredictor yes and 12 outer correctors',scope='Tests actual velocity solver plus wind shear boundary and viscous transient. Does not verify arbitrary 2D pressure-advection coupling or field physics.',rows=rows),indent=2),encoding='utf8')
