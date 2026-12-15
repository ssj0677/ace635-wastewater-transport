"""Ch5 pp56,59: layer continuity and explicit staggered momentum equations.

h[layer,cell] and u[layer,face] are staggered. Continuity is advanced first;
pressure gradients use the new depths, as in Ch5 p21's successive explicit
update. Nonlinear advection and viscosity use centered spatial differences.
Tracer uses Ch3 p36 donor-cell fluxes and Ch2 p22 source/decay bookkeeping.

No temperature surrogate, large Cp, k-epsilon, wetting/drying or vertical jet.
"""
from dataclasses import dataclass, asdict
from pathlib import Path
import json
import math
import time
import numpy as np

G=9.81


@dataclass
class Config:
    name: str = 'illustrative_wastewater'
    length_m: float = 400.
    width_m: float = 100.
    dx_m: float = 4.
    dt_s: float = .25
    duration_s: float = 3600.
    upper_depth_m: float = 3.
    lower_depth_m: float = 2.
    rho_upper_kg_m3: float = 1000.
    rho_lower_kg_m3: float = 1025.
    wind_m_s: float = 0.
    surface_friction: float = 3e-6
    interface_friction: float = .001
    bed_friction: float = .01
    eddy_viscosity_m2_s: float = .5
    eddy_model: str = 'constant'
    smagorinsky_C: float = .3
    eddy_floor_m2_s: float = .05
    tracer_diffusivity_m2_s: float = .5
    interface_convention: str = 'momentum_conserving'
    left_boundary: str = 'wall'
    right_boundary: str = 'radiation'
    river_Q_m3_s: float = 0.
    sea_elevation_amplitude_m: float = 0.
    sea_period_s: float = 43200.
    source_Q_m3_day: float = 10000.
    source_x_m: float = 100.
    source_width_m: float = 8.
    source_layer: int = 1
    source_start_s: float = 0.
    source_stop_s: float = 3600.
    source_horizontal_velocity_m_s: float = 0.
    species: str = 'normalized_wastewater'
    concentration_unit: str = 'normalized'
    source_concentration: float = 1.
    background_concentration: float = 0.
    decay_s_1: float = 0.
    save_interval_s: float = 60.
    fixed_dt: bool = False
    max_wave_cfl: float = .9
    minimum_layer_m: float = .02
    provenance: str = 'Illustrative parameters, NOT a measured Gunsan outfall.'

    def validate(self):
        for key,v in asdict(self).items():
            if isinstance(v,(int,float)) and not math.isfinite(v): raise ValueError(f'Nonfinite {key}')
        for k in ['length_m','width_m','dx_m','dt_s','duration_s','upper_depth_m','lower_depth_m','save_interval_s','sea_period_s','minimum_layer_m']:
            if getattr(self,k)<=0: raise ValueError(f'{k} must be positive')
        for k in ['eddy_viscosity_m2_s','tracer_diffusivity_m2_s','surface_friction','interface_friction','bed_friction','source_Q_m3_day','decay_s_1','river_Q_m3_s']:
            if getattr(self,k)<0: raise ValueError(f'{k} must be nonnegative')
        if not self.rho_lower_kg_m3>self.rho_upper_kg_m3>0: raise ValueError('Stable layers require rho_lower > rho_upper > 0')
        if not 0<self.max_wave_cfl<=1: raise ValueError('Wave CFL must be in (0,1]')
        if self.eddy_model not in ('constant','smagorinsky'): raise ValueError('Unknown eddy model')
        if self.eddy_model=='smagorinsky' and not .1<=self.smagorinsky_C<=1: raise ValueError('Ch5 p36: 0.1 <= C <= 1.0')
        if self.interface_convention not in ('slide_literal','momentum_conserving'): raise ValueError('Unknown stress convention')
        if self.left_boundary not in ('wall','river','radiation') or self.right_boundary not in ('wall','radiation'):
            raise ValueError('Unsupported boundary')
        if self.source_layer not in (0,1): raise ValueError('source_layer is 0 upper or 1 lower')
        if self.source_Q_m3_day and not 0<=self.source_x_m<=self.length_m: raise ValueError('Source outside domain')
        if self.source_width_m<=0 or self.source_stop_s<self.source_start_s: raise ValueError('Invalid source footprint/time')
        if min(self.source_concentration,self.background_concentration)<0: raise ValueError('Negative concentration')
        if self.concentration_unit not in ('normalized','mg/L'): raise ValueError('Use normalized or mg/L')
        n=round(self.length_m/self.dx_m)
        if n<4 or abs(n*self.dx_m-self.length_m)>1e-8: raise ValueError('L/dx must be an integer >=4')
        if min(self.upper_depth_m,self.lower_depth_m)<=self.minimum_layer_m: raise ValueError('Initial layer too thin')


def example_5_6(convention='slide_literal'):
    """All published numerical inputs on Ch5 p60, including dt=10s, 12 days."""
    return Config(name='example_5_6_'+convention,length_m=10000.,width_m=1.,dx_m=200.,dt_s=10.,
      duration_s=1036800.,upper_depth_m=10.,lower_depth_m=10.,rho_lower_kg_m3=1000./.995,
      wind_m_s=10.,surface_friction=3e-6,interface_friction=.001,bed_friction=.05,
      eddy_viscosity_m2_s=20.,tracer_diffusivity_m2_s=0.,interface_convention=convention,
      left_boundary='wall',right_boundary='wall',source_Q_m3_day=0.,source_stop_s=0.,
      save_interval_s=600.,fixed_dt=True,
      provenance='Ch5 p60: L=10000m, h_o=h_u=10m, relative density difference 0.005, dt=10s, dx=200m, 103680 steps. Boundary details inferred as impermeable end walls; MATLAB source pending.')


def center_to_face(values):
    return np.concatenate((values[...,:1],.5*(values[...,:-1]+values[...,1:]),values[...,-1:]),axis=-1)


def source_profile(cfg,n):
    edges=np.arange(n+1)*cfg.dx_m
    a=max(0.,cfg.source_x_m-cfg.source_width_m/2)
    b=min(cfg.length_m,cfg.source_x_m+cfg.source_width_m/2)
    weights=np.maximum(0,np.minimum(edges[1:],b)-np.maximum(edges[:-1],a))
    if weights.sum()==0: raise ValueError('Empty source footprint')
    return weights/weights.sum()/cfg.dx_m # integral(profile dx)=1


def stresses(cfg,u):
    """Ch5 p56: stresses in Pa; interface stress is signed upper-to-lower."""
    delta=u[0]-u[1]
    tau_s=cfg.rho_upper_kg_m3*cfg.surface_friction*cfg.wind_m_s*abs(cfg.wind_m_s)
    tau_i=cfg.rho_upper_kg_m3*cfg.interface_friction*delta*np.abs(delta)
    tau_b=cfg.rho_lower_kg_m3*cfg.bed_friction*u[1]*np.abs(u[1])
    return tau_s,tau_i,tau_b


def friction_acceleration(cfg,hf,u):
    ts,ti,tb=stresses(cfg,u)
    upper=(ts-ti)/(cfg.rho_upper_kg_m3*hf[0])
    denom=cfg.rho_upper_kg_m3*hf[0] if cfg.interface_convention=='slide_literal' else cfg.rho_lower_kg_m3*hf[1]
    lower=ti/denom-tb/(cfg.rho_lower_kg_m3*hf[1])
    return np.vstack((upper,lower))


def eddy_viscosity(cfg,u):
    if cfg.eddy_model=='constant': return np.full_like(u,cfg.eddy_viscosity_m2_s)
    # Ch5 p36 with v=0 and d/dy=0: epsilon_h=C*dx^2*|du/dx|.
    return np.maximum(cfg.eddy_floor_m2_s,cfg.smagorinsky_C*cfg.dx_m**2*np.abs(np.gradient(u,cfg.dx_m,axis=1)))


def external_modes(cfg):
    H=np.diag([cfg.upper_depth_m,cfg.lower_depth_m])
    relative=(cfg.rho_lower_kg_m3-cfg.rho_upper_kg_m3)/cfg.rho_lower_kg_m3
    P=G*np.array([[1.,1.],[1.-relative,1.]])
    A=np.block([[np.zeros((2,2)),H],[P,np.zeros((2,2))]])
    speed,R=np.linalg.eig(A);order=np.argsort(speed.real)
    speed=speed[order].real;R=R[:,order].real
    return speed,R,np.linalg.inv(R)


def radiation_state(cfg,side,h,u,time_s,modes):
    """Ch5 p39 characteristic form: incident external wave + outgoing modes.

Each outgoing linear characteristic satisfies Sommerfeld with its own speed.
The 2-layer extension includes both barotropic and baroclinic modes. Incoming
internal wave is zero; specified incident elevation excites the external mode.
"""
    speed,R,Ri=modes
    state=np.r_[h-np.array([cfg.upper_depth_m,cfg.lower_depth_m]),u]
    amplitude=Ri@state
    incoming=speed>0 if side=='left' else speed<0
    amplitude[incoming]=0.
    incident=cfg.sea_elevation_amplitude_m*np.sin(2*np.pi*time_s/cfg.sea_period_s) if side=='right' else 0.
    index=np.argmax(speed) if side=='left' else np.argmin(speed)
    amplitude[index]=incident/np.sum(R[:2,index])
    result=R@amplitude
    return result[:2]+[cfg.upper_depth_m,cfg.lower_depth_m],result[2:]


def boundary_faces(cfg,h,u,t,modes):
    hf=center_to_face(h);uf=u.copy()
    for side,j,i,kind in [('left',0,0,cfg.left_boundary),('right',-1,-1,cfg.right_boundary)]:
        if kind=='wall': uf[:,j]=0.
        elif kind=='river':
            uf[:,j]=0.;uf[0,j]=cfg.river_Q_m3_s/(cfg.width_m*hf[0,j])
        else:
            uc=.5*(u[:,0]+u[:,1]) if side=='left' else .5*(u[:,-2]+u[:,-1])
            hf[:,j],uf[:,j]=radiation_state(cfg,side,h[:,i],uc,t,modes)
            if np.any(hf[:,j]<=cfg.minimum_layer_m): raise RuntimeError('Radiation boundary produces a vanishing layer; outside model scope')
    return hf,uf,hf*uf


def scalar_flux(q,hf,C,diffusivity,dx,background):
    """Ch3 p36 upwind/Godunov advection; centered explicit physical diffusion."""
    left=np.concatenate((np.full((2,1),background),C),axis=1)
    right=np.concatenate((C,np.full((2,1),background)),axis=1)
    adv=q*np.where(q>=0,left,right)
    diff=np.zeros_like(q)
    diff[:,1:-1]=-diffusivity*hf[:,1:-1]*np.diff(C,axis=1)/dx
    return adv+diff


def run(cfg:Config,initial_h=None,initial_u=None,initial_C=None):
    cfg.validate();n=round(cfg.length_m/cfg.dx_m);dx=cfg.dx_m
    h=np.tile([[cfg.upper_depth_m],[cfg.lower_depth_m]],(1,n)) if initial_h is None else np.array(initial_h,dtype=float,copy=True)
    u=np.zeros((2,n+1)) if initial_u is None else np.array(initial_u,dtype=float,copy=True)
    C=np.full((2,n),cfg.background_concentration) if initial_C is None else np.array(initial_C,dtype=float,copy=True)
    if h.shape!=(2,n) or C.shape!=(2,n) or u.shape!=(2,n+1): raise ValueError('Initial field shape mismatch')
    if not all(np.isfinite(v).all() for v in [h,u,C]) or np.any(h<=cfg.minimum_layer_m) or np.any(C<0): raise ValueError('Invalid initial state')
    profile=source_profile(cfg,n) if cfg.source_Q_m3_day else np.zeros(n);modes=external_modes(cfg)
    density_ratio=(cfg.rho_lower_kg_m3-cfg.rho_upper_kg_m3)/cfg.rho_lower_kg_m3
    initial_volume=float(h.sum()*cfg.width_m*dx);initial_amount=float((h*C).sum()*cfg.width_m*dx)
    volume_in=volume_out=amount_in=amount_out=amount_decay=0.
    # Snapshots are few; per-step residual extrema are tracked independently.
    records=[];snapshots=[];save_times=[];step=0;t=0.;next_save=0.
    max_volume_residual=max_amount_residual=0.;max_cfl=0.;minimum_dt=cfg.dt_s
    wallclock=time.perf_counter()
    def record():
        volume=float(h.sum()*cfg.width_m*dx);amount=float((h*C).sum()*cfg.width_m*dx)
        total=h.sum(axis=0);interface=h[1]
        records.append([t,volume,volume_in,volume_out,volume-initial_volume-volume_in+volume_out,
          amount,amount_in,amount_out,amount_decay,amount-initial_amount-amount_in+amount_out+amount_decay,
          C.min(),C.max(),total[0],total[-1],interface[0],interface[-1],h.min(),np.max(np.abs(u))])
        if len(snapshots)<2000: snapshots.append((h.copy(),u.copy(),C.copy()));save_times.append(t)
    record();next_save=cfg.save_interval_s
    while t<cfg.duration_s-1e-10:
        hf,uf,q=boundary_faces(cfg,h,u,t,modes)
        nu=eddy_viscosity(cfg,uf)
        wave_speed=np.sqrt(G*np.max(h.sum(axis=0)))+np.max(np.abs(uf))
        dt_wave=cfg.max_wave_cfl*dx/wave_speed
        dt_diff=.45*dx*dx/max(float(nu.max()),cfg.tracer_diffusivity_m2_s,1e-30)
        # Explicit centered advection-diffusion also needs dt <=2 nu/U^2.
        adv_bound=np.divide(1.8*nu,uf*uf,out=np.full_like(uf,np.inf),where=np.abs(uf)>1e-10)
        dt_adv=float(np.min(adv_bound))
        outgoing=np.maximum(q[:,1:],0)+np.maximum(-q[:,:-1],0)
        scalar_rate=outgoing/(h*dx)+2*cfg.tracer_diffusivity_m2_s*np.max(hf)/(h*dx*dx)+cfg.decay_s_1
        dt_scalar=.9/max(float(scalar_rate.max()),1e-30)
        # Explicit quadratic friction can become stiff in thin layers.
        du=np.abs(uf[0]-uf[1])
        drag_rate=cfg.interface_friction*du*(1/hf[0]+1/hf[1])+2*cfg.bed_friction*np.abs(uf[1])/hf[1]
        dt_drag=.5/max(float(drag_rate.max()),1e-30)
        bound=min(dt_wave,dt_diff,dt_adv,dt_scalar,dt_drag)
        if cfg.fixed_dt and cfg.dt_s>bound*(1+1e-10):
            raise RuntimeError(f'Published fixed dt violates stability bound at t={t}: requested {cfg.dt_s}, bound {bound}')
        dt=min(cfg.dt_s,bound,cfg.duration_s-t)
        for event in [cfg.source_start_s,cfg.source_stop_s,next_save]:
            if t+1e-9<event<t+dt-1e-9:dt=event-t
        if dt<1e-8: raise RuntimeError('Timestep collapsed; outside the stable regime of this slide-based model')
        source=np.zeros_like(h)
        if cfg.source_start_s<=t<cfg.source_stop_s and cfg.source_Q_m3_day:
            source[cfg.source_layer]=cfg.source_Q_m3_day/86400/cfg.width_m*profile
        # Ch5 p59 continuity, Ch2 p22 source. Same q is used by the tracer.
        hnew=h-dt*np.diff(q,axis=1)/dx+dt*source
        if np.min(hnew)<=cfg.minimum_layer_m: raise RuntimeError(f'Layer vanishes at t={t+dt}; no clipping/wetting-drying was added')
        flux=scalar_flux(q,hf,C,cfg.tracer_diffusivity_m2_s,dx,cfg.background_concentration)
        hc=h*C;decay=cfg.decay_s_1*hc
        hcnew=hc-dt*np.diff(flux,axis=1)/dx+dt*source*cfg.source_concentration-dt*decay
        Cnew=hcnew/hnew
        if np.min(Cnew)<-1e-10 or not np.isfinite(Cnew).all(): raise RuntimeError('Unphysical tracer state; values are not clipped')
        # Ch5 p21,p59: new depth first, then new velocity, all explicitly.
        hnf=center_to_face(hnew);surface=hnew.sum(axis=0)
        pressure=np.vstack((-G*np.diff(surface)/dx,-G*np.diff(surface-density_ratio*hnew[0])/dx))
        advection=-uf[:,1:-1]*(uf[:,2:]-uf[:,:-2])/(2*dx)
        viscosity=nu[:,1:-1]*(uf[:,2:]-2*uf[:,1:-1]+uf[:,:-2])/(dx*dx)
        friction=friction_acceleration(cfg,hnf,uf)[:,1:-1]
        momentum_source=center_to_face(source)[:,1:-1]/hnf[:,1:-1]*(cfg.source_horizontal_velocity_m_s-uf[:,1:-1])
        unew=uf.copy();unew[:,1:-1]+=dt*(pressure+advection+viscosity+friction+momentum_source)
        if not np.isfinite(unew).all():raise RuntimeError('Nonfinite velocity')
        vol_source=float(source.sum()*cfg.width_m*dx)
        # Signed outward transport at each end, including flow reversal.
        vout=np.r_[-q[:,0],q[:,-1]]*cfg.width_m
        cout=np.r_[-flux[:,0],flux[:,-1]]*cfg.width_m
        volume_in+=dt*(vol_source+float(np.maximum(-vout,0).sum()))
        volume_out+=dt*float(np.maximum(vout,0).sum())
        amount_in+=dt*(vol_source*cfg.source_concentration+float(np.maximum(-cout,0).sum()))
        amount_out+=dt*float(np.maximum(cout,0).sum())
        amount_decay+=dt*float(decay.sum()*cfg.width_m*dx)
        h,u,C=hnew,unew,Cnew;t+=dt;step+=1
        max_cfl=max(max_cfl,float(dt*wave_speed/dx));minimum_dt=min(minimum_dt,dt)
        vres=float(h.sum()*cfg.width_m*dx)-initial_volume-volume_in+volume_out
        cres=float((h*C).sum()*cfg.width_m*dx)-initial_amount-amount_in+amount_out+amount_decay
        max_volume_residual=max(max_volume_residual,abs(vres));max_amount_residual=max(max_amount_residual,abs(cres))
        if t>=next_save-1e-8 or t>=cfg.duration_s-1e-8:
            record();next_save+=cfg.save_interval_s
    normalized_volume_error=max_volume_residual/max(initial_volume,volume_in,1.)
    normalized_amount_error=max_amount_residual/max(initial_amount,amount_in,1.)
    summary=dict(steps=step,final_time_s=t,wall_seconds=time.perf_counter()-wallclock,min_dt_s=minimum_dt,
       max_wave_cfl=max_cfl,volume_relative_residual=normalized_volume_error,tracer_relative_residual=normalized_amount_error,
       volume_absolute_residual_m3=max_volume_residual,tracer_absolute_residual=max_amount_residual,
       amount_unit='kg after multiplying by 0.001' if cfg.concentration_unit=='mg/L' else 'm3 of normalized effluent equivalent',
       conservation_passed=normalized_volume_error<1e-8 and normalized_amount_error<1e-8,
       final_upper_depth_left_m=float(h[0,0]),final_upper_depth_right_m=float(h[0,-1]),
       final_interface_left_m=float(h[1,0]),final_interface_right_m=float(h[1,-1]),
       final_max_concentration=float(C.max()),min_layer_m=float(h.min()),
       slide_sources=['Ch5 p56: stresses','Ch5 p59: layer equations','Ch5 p21: successive explicit staggered update','Ch3 p36: scalar upwind','Ch2 p22: source and decay'],
       assumptions=['Two layers each have uniform fixed density; pollutant is passive after layer mixing.',
         'Source adds water and scalar mass, not a resolved vertical discharge jet.',
         'No vertical tracer exchange, layer drying, wedge toe, 2D planform bathymetry or ecological damage prediction.',
         'Radiation boundary is a linear two-mode extension of Ch5 p39; not an exact nonlinear stratified boundary.',
         'Ch5 p59 prints lower-layer interface acceleration with the upper-layer denominator; convention is explicit in config.'])
    return dict(config=asdict(cfg),summary=summary,records=np.asarray(records),times=np.asarray(save_times),
        h=np.stack([v[0] for v in snapshots]),u=np.stack([v[1] for v in snapshots]),C=np.stack([v[2] for v in snapshots]),
        x_m=(np.arange(n)+.5)*dx,x_face_m=np.arange(n+1)*dx)


def save_result(result,out):
    import csv
    import hashlib
    from datetime import datetime,timezone
    from scipy.io import savemat
    out=Path(out)
    if out.exists():raise FileExistsError(f'Existing output protected: {out}')
    out.mkdir(parents=True)
    (out/'config.json').write_text(json.dumps(result['config'],ensure_ascii=False,indent=2),encoding='utf-8')
    (out/'summary.json').write_text(json.dumps(result['summary'],ensure_ascii=False,indent=2),encoding='utf-8')
    np.savez_compressed(out/'fields.npz',**{k:result[k] for k in ['times','h','u','C','x_m','x_face_m']})
    savemat(out/'fields.mat',{k:result[k] for k in ['times','h','u','C','x_m','x_face_m']})
    (out/'implementation.json').write_text(json.dumps(dict(created_utc=datetime.now(timezone.utc).isoformat(),
       solver_file=str(Path(__file__).resolve()),solver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2),encoding='utf-8')
    with (out/'history.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['time_s','volume_m3','volume_in_m3','volume_out_m3','volume_residual_m3','tracer_amount','tracer_in','tracer_out','tracer_decay','tracer_residual','Cmin','Cmax','surface_left_m','surface_right_m','interface_left_m','interface_right_m','min_layer_m','Umax_m_s']);w.writerows(result['records'])


def lagoon_euler(V,c_source,q,Q,decay,C0,dt,steps,include_source_in_outflow=True):
    """Direct Ch2 p22 forward Euler; Q is background renewal flow."""
    if min(V,dt)<=0 or min(q,Q,decay,C0,c_source)<0:raise ValueError('Invalid lagoon parameters')
    total_out=Q+q if include_source_in_outflow else Q
    if dt*(total_out/V+decay)>1:raise ValueError('Forward Euler positivity condition fails')
    C=np.empty(steps+1);C[0]=C0
    for k in range(steps):C[k+1]=C[k]+dt*(q*c_source/V-total_out*C[k]/V-decay*C[k])
    return C
