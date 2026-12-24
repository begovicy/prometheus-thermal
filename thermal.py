"""Conservative one-dimensional heat conduction for research experiments."""
from dataclasses import dataclass
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

VERSION = "0.1.0"

def number(value, low, high, name):
    if type(value) not in (float, int) or not math.isfinite(value) or not low <= value <= high:
        raise ValueError(f"invalid {name}")
    return float(value)

@dataclass(frozen=True)
class Layer:
    thickness: float   # m
    conductivity: float   # W/(m K)
    capacity: float   # J/(m^3 K)
    cells: int
    initial: float   # K
    source: float = 0.0   # W/m^3

@dataclass(frozen=True)
class Boundary:
    kind: str
    value: float  # K for temperature, W/m^2 inward for flux

class ThermalModel:
    """Cell-centered finite volumes, unit cross-sectional area."""
    def __init__(self, layers, left, right):
        self.left, self.right = left, right
        for b in (left,right):
            if b.kind=="temperature": number(b.value,0,1e6,"boundary temperature")
            elif b.kind=="flux": number(b.value,-1e9,1e9,"boundary flux")
            else: raise ValueError("boundary must be temperature or flux")
        self.width=[]; self.k=[]; self.c=[]; self.initial=[]; self.q=[]; self.x=[]
        x=0.0
        for layer in layers:
            width=number(layer.thickness,1e-6,1e4,"thickness")
            k=number(layer.conductivity,1e-6,1e6,"conductivity")
            c=number(layer.capacity,1e-3,1e9,"capacity")
            t=number(layer.initial,0,1e6,"initial temperature")
            q=number(layer.source,-1e9,1e9,"source")
            if type(layer.cells) is not int or not 1<=layer.cells<=20000 or len(self.x)+layer.cells>20000:
                raise ValueError("cell limit exceeded")
            dx=width/layer.cells
            for _ in range(layer.cells):
                self.x.append(x+dx/2); x+=dx
                self.width.append(dx); self.k.append(k); self.c.append(c*dx)
                self.initial.append(t); self.q.append(q*dx)
        if not self.x: raise ValueError("empty mesh")
        self.n=len(self.x)
        self.g=[1/(self.width[i]/(2*self.k[i])+self.width[i+1]/(2*self.k[i+1])) for i in range(self.n-1)]
        self.gl=2*self.k[0]/self.width[0] if left.kind=="temperature" else 0.0
        self.gr=2*self.k[-1]/self.width[-1] if right.kind=="temperature" else 0.0
        self.forcing=self.q.copy()
        self.forcing[0]+=self.gl*left.value if self.gl else left.value
        self.forcing[-1]+=self.gr*right.value if self.gr else right.value
        self.diag=[(self.g[i-1] if i else self.gl)+(self.g[i] if i<self.n-1 else self.gr) for i in range(self.n)]

    def flux_profile(self,t):
        """Positive face flux points right; cell power includes volumetric heating."""
        t=list(t)
        if len(t)!=self.n:raise ValueError("temperature vector length mismatch")
        t=[number(v,0,1e6,"temperature") for v in t]
        left=self.gl*(self.left.value-t[0]) if self.gl else self.left.value
        right=self.gr*(t[-1]-self.right.value) if self.gr else -self.right.value
        faces=[left]+[g*(a-b) for g,a,b in zip(self.g,t,t[1:])]+[right]
        positions=[0.0]
        for dx in self.width:positions.append(positions[-1]+dx)
        return {"face_positions_m":positions,"face_flux_W_m2":faces,
                "net_boundary_inward_W_m2":left-right,
                "cell_net_power_W_m2":[a-b+q for a,b,q in zip(faces,faces[1:],self.q)]}

    def power(self,t):
        left=self.gl*(self.left.value-t[0]) if self.gl else self.left.value
        right=self.gr*(self.right.value-t[-1]) if self.gr else self.right.value
        return math.fsum((left,right,*self.q))

    def energy(self,t):
        return math.fsum(c*v for c,v in zip(self.c,t))

    def prepare(self,dt,theta):
        return Tridiagonal([-theta*g for g in self.g],
            [c/dt+theta*d for c,d in zip(self.c,self.diag)])

    def step(self,t,dt,theta,solver):
        rhs=[]
        for i,v in enumerate(t):
            conduction=-self.diag[i]*v
            if i: conduction+=self.g[i-1]*t[i-1]
            if i<self.n-1: conduction+=self.g[i]*t[i+1]
            rhs.append(self.c[i]/dt*v+(1-theta)*conduction+self.forcing[i])
        new=solver.solve(rhs)
        if any(not math.isfinite(v) or v<0 for v in new):
            raise ValueError("nonphysical temperature; reduce timestep or review conditions")
        return new

    def simulate(self,duration,steps,method="backward-euler",initial=None):
        duration=number(duration,1e-9,1e12,"duration")
        if type(steps) is not int or not 1<=steps<=100000 or steps*self.n>20_000_000:
            raise ValueError("invalid step count or computational budget")
        if method not in ("backward-euler","crank-nicolson"):raise ValueError("unknown method")
        theta=1.0 if method=="backward-euler" else .5
        dt=duration/steps
        old=list(self.initial if initial is None else initial)
        if len(old)!=self.n:raise ValueError("initial vector length mismatch")
        old=[number(v,0,1e6,"initial temperature") for v in old]
        solver=self.prepare(dt,theta)
        accumulated=0.0
        max_residual=0.0
        initial_energy=self.energy(old)
        for _ in range(steps):
            new=self.step(old,dt,theta,solver)
            added=dt*((1-theta)*self.power(old)+theta*self.power(new))
            delta=math.fsum(c*(b-a) for c,a,b in zip(self.c,old,new))
            max_residual=max(max_residual,abs(delta-added))
            accumulated+=added
            old=new
        final_energy=self.energy(old)
        return {"version":VERSION,"method":method,"duration_s":duration,"steps":steps,
                "positions_m":self.x,"temperature_K":old,"flux_profile":self.flux_profile(old),
                "initial_energy_J_m2":initial_energy,"final_energy_J_m2":final_energy,
                "net_heat_J_m2":accumulated,
                "energy_balance_residual_J_m2":final_energy-initial_energy-accumulated,
                "max_step_balance_residual_J_m2":max_residual}

    def refine_time(self,duration,steps,method="backward-euler"):
        """Compare three time resolutions on the same mesh; not an error bound."""
        if type(steps) is not int or not 1<=steps<=25000 or 7*steps*self.n>20_000_000:
            raise ValueError("invalid refinement steps or total computational budget")
        runs=[self.simulate(duration,steps*factor,method) for factor in (1,2,4)]
        a,b,c=[r["temperature_K"] for r in runs]
        d1=max(abs(x-y) for x,y in zip(a,b))
        d2=max(abs(x-y) for x,y in zip(b,c))
        floor=64*math.ulp(max(1.0,*map(abs,a),*map(abs,b),*map(abs,c)))
        order=math.log2(d1)-math.log2(d2) if min(d1,d2)>floor else None
        return {"method":method,"duration_s":runs[0]["duration_s"],"cells":self.n,
                "positions_m":self.x,"runs":runs,
                "coarse_to_medium_max_K":d1,"medium_to_fine_max_K":d2,
                "observed_order":order,
                "interpretation":"temporal self-convergence on fixed mesh, not an absolute error bound"}

class Tridiagonal:
    """Factor symmetric strictly diagonally dominant tridiagonal matrix once."""
    def __init__(self,off,diag):
        self.off=list(off)
        self.pivots=list(diag)
        self.mult=[]
        for i,g in enumerate(off):
            pivot=self.pivots[i]
            if not math.isfinite(pivot) or pivot<=0:raise ValueError("invalid matrix pivot")
            factor=g/pivot
            self.mult.append(factor)
            self.pivots[i+1]-=factor*g
        if not math.isfinite(self.pivots[-1]) or self.pivots[-1]<=0:raise ValueError("invalid matrix pivot")
    def solve(self,rhs):
        x=list(rhs)
        for i,m in enumerate(self.mult):x[i+1]-=m*x[i]
        x[-1]/=self.pivots[-1]
        for i in range(len(x)-2,-1,-1):x[i]=(x[i]-self.off[i]*x[i+1])/self.pivots[i]
        return x

def benchmark():
    rows=[]
    for n in (16,32,64,128):
        model=ThermalModel([Layer(1,1,1,n,300)],Boundary("flux",0),Boundary("flux",0))
        initial=[300+10*math.cos(math.pi*x) for x in model.x]
        duration=.1
        result=model.simulate(duration,n*n//4,"crank-nicolson",initial)
        exact=[300+10*math.exp(-math.pi**2*duration)*math.cos(math.pi*x) for x in model.x]
        err=max(abs(a-b) for a,b in zip(exact,result["temperature_K"]))
        order=math.log2(rows[-1]["max_error_K"]/err) if rows and err>0 else None
        rows.append({"cells":n,"steps":result["steps"],"max_error_K":err,"observed_order":order,
                     "energy_balance_residual_J_m2":result["energy_balance_residual_J_m2"]})
    return {"case":"insulated homogeneous slab cosine mode","results":rows}

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version",action="version",version=VERSION)
    sub=parser.add_subparsers(dest="command",required=True)
    run=sub.add_parser("simulate")
    run.add_argument("config",type=Path)
    run.add_argument("--output",type=Path)
    run.add_argument("--refine-time",action="store_true",help="compare n, 2n, and 4n time steps on the same mesh")
    sub.add_parser("benchmark")
    args=parser.parse_args(argv)
    try:
        if args.command=="benchmark":
            result=benchmark()
        else:
            if args.config.stat().st_size>1_000_000:raise ValueError("configuration too large")
            raw=args.config.read_bytes()
            cfg=json.loads(raw)
            if cfg.get("schema")!=1:raise ValueError("unsupported schema")
            model=ThermalModel([Layer(**x) for x in cfg["layers"]],Boundary(**cfg["left"]),Boundary(**cfg["right"]))
            method=model.refine_time if args.refine_time else model.simulate
            result=method(cfg["duration"],cfg["steps"],cfg.get("method","backward-euler"))
            result["config_sha256"]=hashlib.sha256(raw).hexdigest()
        report=json.dumps(result,indent=2,allow_nan=False)+"\n"
        if args.command=="simulate" and args.output:
            with args.output.open("x",encoding="utf-8",newline="\n") as out:out.write(report)
        else:print(report,end="")
        return 0
    except (ValueError,TypeError,KeyError,OSError,OverflowError,AttributeError) as exc:
        print(f"thermal: {exc}",file=sys.stderr)
        return 2

if __name__=="__main__":
    sys.exit(main())
