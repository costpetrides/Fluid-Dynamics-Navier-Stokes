"""Configurable axisymmetric hydrostatic cyclone boundary-layer model.
SI units internally. Run with --help or --self-test. Requires numpy, scipy, matplotlib.
"""
from dataclasses import dataclass, asdict, replace
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import cumulative_trapezoid


@dataclass
class Config:
    radius: float = 600e3
    height: float = 10e3
    core: float = 100e3
    rho: float = 1.2
    f: float = 1e-4
    Ah: float = 1e4
    Av: float = 18.
    pc: float = 1002e2
    pr: float = 1012e2
    nr: int = 120
    nz: int = 160
    dt: float = 60.
    hours: float = 48.
    initial: str = "balanced"
    ground: str = "no-slip"
    nonlinear: bool = True

    def validate(self):
        numeric = [self.radius,self.height,self.core,self.rho,self.f,self.Ah,
                   self.Av,self.pc,self.pr,self.dt,self.hours]
        if not np.all(np.isfinite(numeric)):
            raise ValueError("Nonfinite configuration")
        if not (0 < self.core <= self.radius and self.height > 0 and
                self.rho > 0 and self.f > 0 and self.Av > 0 and self.Ah >= 0
                and self.pr >= self.pc and self.pc > 0 and self.dt > 0
                and self.hours > 0 and self.nr >= 8 and self.nz >= 8):
            raise ValueError("Use positive f, Av, density, domain and time; pr >= pc.")
        if self.initial not in ("rest","balanced") or self.ground not in ("no-slip","free-slip"):
            raise ValueError("Invalid initial or ground condition")


def simulate(c, progress=False):
    c.validate()
    dr = c.radius / c.nr
    dz = c.height / c.nz
    rf = np.arange(c.nr+1)*dr
    r = (rf[:-1]+rf[1:])/2
    z = np.arange(c.nz+1)*dz
    area = np.diff(rf**2)/2
    # Smooth the pressure cusp with a linear gradient inside the core;
    # normalise so the prescribed centre-to-edge pressure difference is exact.
    G = (c.pr-c.pc)/(c.radius-c.core/2)
    a = G*np.minimum(r/c.core,1)/c.rho
    ug = a/c.f
    # Gradient wind: v^2/r + f*v = a (stable quadratic root).
    ve = 2*a/(c.f+np.sqrt(c.f**2+4*a/r)) if c.nonlinear else ug
    # Independent far-field column supplies inflow at the open radial boundary.
    ae = G/c.rho
    ue = ae/c.f
    v_edge = 2*ae/(c.f+np.sqrt(c.f**2+4*ae/c.radius)) if c.nonlinear else ue
    delta = np.sqrt(2*c.Av/c.f)
    # Radial velocities are odd at the axis. Vertical velocity is even.
    u = np.zeros((c.nr,c.nz+1))
    v = np.broadcast_to(ve[:,None],u.shape).copy() if c.initial=="balanced" else u.copy()
    # Analytic Ekman outer reservoir, local linearisation about gradient wind.
    # This is an imposed boundary, not a prediction in that exterior region.
    ue_z = -v_edge*np.exp(-z/delta)*np.sin(z/delta)
    ve_z = v_edge*(1-np.exp(-z/delta)*np.cos(z/delta))
    if c.ground=="free-slip":
        ue_z[:] = 0
        ve_z[:] = v_edge
    ue_z[-1]=0
    ve_z[-1]=v_edge

    def boundaries(u,v):
        if c.ground=="no-slip":
            u[:,0]=0
            v[:,0]=0
        else:
            u[:,0]=u[:,1]
            v[:,0]=v[:,1]
        u[:,-1]=0
        v[:,-1]=ve

    def faces(q, edge):
        return np.vstack((np.zeros((1,q.shape[1])),(q[1:]+q[:-1])/2,edge[None,:]))

    def continuity(u):
        uf=faces(u,ue_z)
        div=np.diff(rf[:,None]*uf,axis=0)/area[:,None]
        w=-cumulative_trapezoid(div,z,axis=1,initial=0)
        return w,uf

    def lap_r(q,edge):
        # Cylindrical vector Laplacian: (r q_r)_r/r - q/r^2.
        dq=np.vstack((2*q[:1]/dr,np.diff(q,axis=0)/dr,
                      2*(edge[None,:]-q[-1:])/dr))
        return np.diff(rf[:,None]*dq,axis=0)/area[:,None]-q/r[:,None]**2

    def adv(q,edge,u,w):
        left=np.vstack((-q[:1],q[:-1]))
        right=np.vstack((q[1:],2*edge[None,:]-q[-1:]))
        rad=np.where(u>=0,(q-left)/dr,(right-q)/dr)
        vert=np.zeros_like(q)
        vert[:,1:-1]=np.where(w[:,1:-1]>=0,np.diff(q,axis=1)[:,:-1]/dz,
                             np.diff(q,axis=1)[:,1:]/dz)
        return u*rad+w*vert

    def vertical_step(rhs,top,dt):
        # Backward Euler vertical diffusion; implicit Coriolis separately below.
        n=c.nz-1
        lam=c.Av*dt/dz**2
        ab=np.zeros((3,n))
        ab[0,1:]=-lam
        ab[1]=1+2*lam
        ab[2,:-1]=-lam
        if c.ground=="free-slip":
            ab[1,0]-=lam
        b=rhs[:,1:-1].T.copy()
        b[-1]+=lam*top
        return solve_banded((1,1),ab,b).T

    boundaries(u,v)
    t=0.
    end=c.hours*3600
    times=[0.]
    means=[]
    residual=[]
    snapshots=[]
    next_save=end/100
    def record():
        w,uf=continuity(u)
        qin=-2*np.pi*c.radius*np.trapz(uf[-1],z)
        qout=2*np.pi*np.sum(area*w[:,-1])
        means.append(np.sum(area*w[:,-1])/area.sum())
        residual.append(abs(qout-qin)/max(1.,abs(qin),abs(qout)))
        snapshots.append((u.copy(),v.copy(),w.copy()))
    record()
    while t < end:
        w,_=continuity(u)
        # Limit explicit advection, radial viscosity and curvature.
        rate=(np.max(abs(u))/dr+np.max(abs(w))/dz+
              4*c.Ah/dr**2+c.Ah/r[0]**2)
        if c.nonlinear:
            rate+=2*np.max((abs(u)+abs(v))/r[:,None])
        dt=min(c.dt,end-t,0.35/max(rate,1e-15))
        if dt < 1e-5:
            raise RuntimeError("Time step collapsed; reduce forcing or refine configuration.")
        ru=-a[:,None]+c.Ah*lap_r(u,ue_z)
        rv=c.Ah*lap_r(v,ve_z)
        if c.nonlinear:
            ru=ru-adv(u,ue_z,u,w)+v*v/r[:,None]
            rv=rv-adv(v,ve_z,u,w)-u*v/r[:,None]
        # Backward Euler Coriolis solve after explicit transport and diffusion.
        U=vertical_step(u+dt*ru,np.zeros(c.nr),dt)
        V=vertical_step(v+dt*rv,ve,dt)
        s=c.f*dt
        u[:,1:-1]=(U+s*V)/(1+s*s)
        v[:,1:-1]=(V-s*U)/(1+s*s)
        boundaries(u,v)
        t+=dt
        if not np.all(np.isfinite(u)) or not np.all(np.isfinite(v)):
            raise RuntimeError("Nonfinite velocity")
        if t>=next_save or t>=end:
            times.append(t)
            record()
            next_save+=end/100
            if progress and len(times)%20==0:
                print(f"{t/3600:.2f} h / {c.hours:g} h",flush=True)
    return dict(r=r,z=z,t=np.array(times),mean_w=np.array(means),
                mass_residual=np.array(residual),snapshots=np.array(snapshots),
                ug=ug,ve=ve,delta=delta,config=asdict(c))


def plot(result, output):
    import matplotlib.pyplot as plt
    r,z=result["r"]/1000,result["z"]/1000
    u,v,w=result["snapshots"][-1]
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout="constrained")
    for a,q,title,unit in zip(ax.flat[:3],[u,v,100*w],
                             ["Radial velocity","Tangential velocity","Vertical velocity"],
                             ["m/s","m/s","cm/s"]):
        im=a.pcolormesh(r,z,q.T,shading="auto",cmap="RdBu_r")
        fig.colorbar(im,ax=a,label=unit)
        a.set(xlabel="Radius (km)",ylabel="Height (km)",title=title)
    ax[1,1].plot(result["t"]/3600,100*result["mean_w"])
    ax[1,1].set(xlabel="Time (h)",ylabel="Area-mean w (cm/s)",title="Ekman pumping")
    ax[1,1].grid(alpha=.3)
    fig.savefig(output,dpi=160)
    plt.close(fig)


def self_test():
    c=Config(nr=32,nz=80,height=3600,hours=36,dt=60,Ah=0,
             core=100e3,nonlinear=False)
    res=simulate(c)
    # The radial boundary is an imposed analytical Ekman reservoir;
    # global pumping tests continuity, not independent momentum verification.
    expected=(c.pr-c.pc)/(c.radius-c.core/2)/c.rho/c.f*res["delta"]/c.radius
    assert np.max(res["mass_residual"]) < 1e-10
    assert abs(res["mean_w"][-1]-expected)/expected < .02
    # Independent interior column check against linear analytic Ekman profile.
    j=c.nr//2
    z=res["z"]
    q=res["snapshots"][-1]
    ug=res["ug"][j]
    target=-ug*np.exp(-z/res["delta"])*np.sin(z/res["delta"])
    assert np.max(abs(q[0,j]-target))/ug < .035
    zero=simulate(replace(c,pr=c.pc,hours=.1))
    assert np.max(abs(zero["snapshots"])) < 1e-12
    free=simulate(replace(c,ground="free-slip",hours=.1))
    assert np.max(abs(free["mean_w"])) < 1e-12
    print("Linear profile, flux conservation, zero forcing and free-slip tests passed.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",type=Path,help="JSON overrides of Config fields")
    p.add_argument("--output",type=Path,default=Path("cyclone_results"))
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--write-config",type=Path)
    args=p.parse_args()
    if args.self_test:
        self_test()
        return
    if args.write_config:
        args.write_config.write_text(json.dumps(asdict(Config()),indent=2)+"\n")
        return
    c=Config(**json.loads(args.config.read_text())) if args.config else Config()
    res=simulate(c,progress=True)
    args.output.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(args.output/"fields.npz",**{k:v for k,v in res.items() if k!="config"})
    (args.output/"config.json").write_text(json.dumps(res["config"],indent=2)+"\n")
    plot(res,args.output/"diagnostics.png")
    print(f"Mean upper w: {100*res['mean_w'][-1]:.5f} cm/s")
    print(f"Maximum relative flux imbalance: {res['mass_residual'].max():.3e}")


if __name__=="__main__":
    main()
