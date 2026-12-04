"""Bounded class-semantic experiment, not a general attribution tool.

Rigid attachment ownership is computed from the native connection graph.
The world-to-local orientation, local cuts and attachment positions come
from the native result. Free couples are not counted as lever-arm forces.
The EMF and gear are two-domain power interfaces, not physical bodies.
"""
import csv, json, re, shutil
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
out=Path("results")
TOL=2e-7
MB="Modelica.Mechanics.MultiBody."
def maxabs(x):
    return float(np.max(np.abs(x)))
def assertclose(x,y,label,tol=TOL):
    err=maxabs(np.asarray(x)-np.asarray(y))
    assert err<tol,(label,err)
    return err
def elements(node):
    for e in node.get("elements",[]):
        if e.get("$kind")=="extends":
            yield from elements(e["baseClass"])
        elif e.get("$kind")=="component":
            yield e
def merge(groups,g):
    g=set(g)
    for s in list(groups):
        if s & g:
            g |= s
            groups.remove(s)
    groups.append(g)
class Case:
    def __init__(self,name):
        self.name=name
        self.flat=(out/(name+".flat.mo")).read_text()
        self.inst=json.loads((out/(name+".instance.json")).read_text())
        self.types={}
        for e in elements(self.inst):
            t=e.get("type",{})
            if isinstance(t,dict):
                self.types[e["name"]]=t.get("name","")
        self.edges=[tuple(l.split("\t")) for l in (out/(name+".connections.tsv")).read_text().splitlines() if l]
        self.groups=[]
        for a,b in self.edges:
            assert a.split(".")[0] in self.types and b.split(".")[0] in self.types
            merge(self.groups,[a,b])
        je=[tuple(".".join(p["name"] for p in c[k]["parts"]) for k in ("lhs","rhs"))
            for c in self.inst.get("connections",[])]
        assert {frozenset(e) for e in je}=={frozenset(e) for e in self.edges}
        p=Path(name+"_res.csv")
        with p.open(newline="") as f:
            self.rows=list(csv.DictReader(f))
        self.time=self.v("time")
        assert len(self.time)>=201 and abs(self.time[0])<1e-12 and abs(self.time[-1]-1)<1e-10
        self.idx=int(np.argmin(abs(self.time-0.5)))
        shutil.copyfile(p,out/p.name)
        for suffix in ("_info.json","_init.xml"):
            f=Path(name+suffix)
            if f.is_file(): shutil.copyfile(f,out/f.name)
    def v(self,k):
        assert k in self.rows[0],(self.name,"missing native result",k)
        v=np.array([float(r[k]) for r in self.rows])
        assert np.isfinite(v).all(),k
        return v
    def vec(self,k):
        return np.column_stack([self.v(f"{k}[{i}]") for i in range(1,4)])
    def scalar(self,k):
        if k in self.rows[0]:
            vals=self.v(k)
            assert maxabs(vals-vals[0])<1e-12,k
            return float(vals[0])
        m=re.search(r"(?m)^\s*parameter [^;\n]*?\b"+re.escape(k)+r"\s*(?:\([^;\n]*?\))?\s*=\s*([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)\b",self.flat)
        assert m,(self.name,"missing parameter",k)
        return float(m.group(1))
    def role(self,suffix):
        a=[n for n,t in self.types.items() if t.endswith(suffix)]
        assert len(a)==1,(suffix,a)
        return a[0]
    def group(self,p):
        g=[x for x in self.groups if p in x]
        assert len(g)==1,p
        return g[0]
    def sample(self,x):
        a=np.asarray(x)[self.idx]
        return float(a) if a.ndim==0 else a.tolist()

def wrench(name):
    c=Case(name)
    permitted={MB+"Parts.Body",MB+"Parts.FixedTranslation",MB+"Forces.WorldForce",MB+"Forces.WorldTorque"}
    ports=set().union(*c.groups)
    assert all(c.types[p.split(".")[0]] in permitted for p in ports)
    # Rigid clusters are connection sets plus certified massless rigid translations.
    rigid=[set(g) for g in c.groups]
    arms=[n for n,t in c.types.items() if t==MB+"Parts.FixedTranslation"]
    for a in arms:
        merge(rigid,[a+".frame_a",a+".frame_b"])
    body=c.role("MultiBody.Parts.Body")
    bp=body+".frame_a"
    cluster=next(g for g in rigid if bp in g)
    assert len(rigid)==1
    assert sum(c.types[p.split(".")[0]]==MB+"Parts.Body" for p in cluster)==1
    R=np.stack([np.column_stack([c.v(f"{bp}.R.T[{i},{j}]") for j in range(1,4)]) for i in range(1,4)],axis=1)
    # MSL T maps world vectors to local frame; FixedTranslation preserves orientation.
    eye=np.broadcast_to(np.eye(3),R.shape)
    assertclose(R@R.transpose(0,2,1),eye,"rotation orthogonality")
    def world(local):
        return np.einsum("nji,nj->ni",R,local)
    def local(w):
        return np.einsum("nij,nj->ni",R,w)
    origin=c.vec(bp+".r_0")
    force_sum=np.zeros_like(origin)
    moment_sum=np.zeros_like(origin)
    records=[]
    err_node=0.
    for g in c.groups:
        # All connected frames have the same orientation (only FixedTranslation).
        err_node=max(err_node,assertclose(sum(c.vec(p+".f") for p in g),0,"node force"))
        err_node=max(err_node,assertclose(sum(c.vec(p+".t") for p in g),0,"node moment"))
    for p in sorted(cluster):
        owner=p.split(".")[0]
        typ=c.types[owner]
        if typ not in (MB+"Forces.WorldForce",MB+"Forces.WorldTorque"):
            continue
        point=c.vec(p+".r_0")
        F=-world(c.vec(p+".f"))
        C=-world(c.vec(p+".t"))
        if typ.endswith("WorldForce"):
            assertclose(F,c.vec(owner+".force"),"world-resolved input force")
            assertclose(C,0,"WorldForce has no free couple")
        else:
            assertclose(F,0,"WorldTorque has no force")
            assertclose(C,c.vec(owner+".torque"),"world-resolved input couple")
        moment=np.cross(point-origin,F)
        force_sum+=F
        moment_sum+=moment+C
        records.append({"source":owner,"class":typ,"receiver":body,
            "source_port":p,"application_world_m":c.sample(point),
            "reference_world_m":c.sample(origin),"world_force_N":c.sample(F),
            "lever_arm_moment_Nm":c.sample(moment),"free_couple_Nm":c.sample(C)})
    assert len(records)==2
    err_transfer=0.
    for a in arms:
        pa,pb=a+".frame_a",a+".frame_b"
        fa,fb=c.vec(pa+".f"),c.vec(pb+".f")
        ta,tb=c.vec(pa+".t"),c.vec(pb+".t")
        dr=local(c.vec(pb+".r_0")-c.vec(pa+".r_0"))
        err_transfer=max(err_transfer,assertclose(fa+fb,0,"rigid force"),
                         assertclose(ta+tb+np.cross(dr,fb),0,"rigid moment"))
    # Model construction fixes r_CM=0 and world.NoGravity; verify actual
    # gravity channel when available. Diagonal inertia and zero products.
    if all(body+f".g_0[{i}]" in c.rows[0] for i in range(1,4)):
        assertclose(c.vec(body+".g_0"),0,"no gravity")
    m=c.scalar(body+".m")
    diag=np.array([c.scalar(body+f".I_{i}{i}") for i in range(1,4)])
    for i,j in [(2,1),(3,1),(3,2)]:
        assert abs(c.scalar(body+f".I_{i}{j}"))<1e-12
    omega=c.vec(body+".w_a")
    alpha=c.vec(body+".z_a")
    inertial_moment=world(alpha*diag+np.cross(omega,omega*diag))
    err_F=assertclose(force_sum,m*c.vec(body+".a_0"),"Newton")
    err_M=assertclose(moment_sum,inertial_moment,"Euler")
    err_cut=max(assertclose(force_sum,world(c.vec(bp+".f")),"body force cut"),
                assertclose(moment_sum,world(c.vec(bp+".t")),"body moment cut"))
    return {"case":name,"samples":len(c.time),"sample_time_s":float(c.time[c.idx]),
            "receiver":body,"rigid_attachment_count":len(arms),"sources":records,
            "net_force_N":c.sample(force_sum),"net_moment_Nm":c.sample(moment_sum),
            "max_errors":{"node":err_node,"rigid_transfer":err_transfer,"force_N":err_F,"moment_Nm":err_M,"body_cut":err_cut}}

def drive():
    c=Case("Drive")
    src=c.role("Analog.Sources.ConstantVoltage")
    resistor=c.role("Analog.Basic.Resistor")
    ind=c.role("Analog.Basic.Inductor")
    emf=c.role("Analog.Basic.RotationalEMF")
    inertia=c.role("Rotational.Components.Inertia")
    gear=c.role("Rotational.Components.IdealGearR2T")
    mass=c.role("Translational.Components.Mass")
    spring=c.role("Translational.Components.Spring")
    damper=c.role("Translational.Components.Damper")
    # Flow semantics are determined by the native connector domain of these known classes.
    err_nodes=0.
    groups=[]
    for g in c.groups:
        roles=[]
        flows=[]
        for p in sorted(g):
            n,port=p.split(".")
            typ=c.types[n]
            if typ.startswith("Modelica.Electrical.") and port in ("p","n"):
                domain="electrical"; flow="i"
            elif typ.startswith("Modelica.Mechanics.Rotational.") and port in ("flange","flange_a","flange_b","flangeR"):
                domain="rotational"; flow="tau"
            elif n==emf and port=="flange":
                domain="rotational"; flow="tau"
            elif typ.startswith("Modelica.Mechanics.Translational.") or (n==gear and port=="flangeT"):
                domain="translational"; flow="f"
            else:
                raise AssertionError(("unsupported port",p,typ))
            roles.append(domain)
            flows.append(c.v(p+"."+flow))
        assert len(set(roles))==1,(g,roles)
        err_nodes=max(err_nodes,assertclose(sum(flows),0,"connection "+str(g)))
        groups.append({"domain":roles[0],"ports":sorted(g)})
    assert c.group(emf+".flange")=={emf+".flange",inertia+".flange_a"}
    assert c.group(gear+".flangeR")=={gear+".flangeR",inertia+".flange_b"}
    assert c.group(gear+".flangeT")=={gear+".flangeT",mass+".flange_a"}
    m,J=c.scalar(mass+".m"),c.scalar(inertia+".J")
    ratio,k=c.scalar(gear+".ratio"),c.scalar(emf+".k")
    V,R,L=c.scalar(src+".V"),c.scalar(resistor+".R"),c.scalar(ind+".L")
    ks,d=c.scalar(spring+".c"),c.scalar(damper+".d")
    i=c.v(emf+".i")
    w=c.v(emf+".w")
    v=c.v(mass+".v")
    x=c.v(mass+".s")
    tau=c.v(emf+".flange.tau")
    gear_tau=c.v(gear+".flangeR.tau")
    gear_f=c.v(gear+".flangeT.f")
    pel=c.v(emf+".v")*i
    pmech=-tau*w
    pgear_in=gear_tau*w
    pgear_out=-gear_f*v
    err_emf=max(assertclose(tau,-k*i,"motor torque"),
                assertclose(c.v(emf+".v"),k*w,"motor back emf"),
                assertclose(pel,pmech,"motor power"))
    err_gear=max(assertclose(w,ratio*v,"gear speed"),
                 assertclose(gear_f,-ratio*gear_tau,"gear effort"),
                 assertclose(pgear_in,pgear_out,"gear power"))
    err_mech=max(assertclose(c.v(inertia+".flange_a.tau")+c.v(inertia+".flange_b.tau"),J*c.v(inertia+".a"),"rotor balance"),
                assertclose(c.v(mass+".flange_a.f")+c.v(mass+".flange_b.f"),m*c.v(mass+".a"),"mass balance"))
    # Independent physical reference: constant source, linear electromagnetic
    # coupling, ideal gear, fixed linear spring and damper, zero initial state.
    # The spring's flange_a is the carriage, so its force on it is -ks*x.
    def rhs(t,y):
        x,v,i=y
        return [v,(ratio*k*i-ks*x-d*v)/(m+J*ratio**2),(V-R*i-k*ratio*v)/L]
    sol=solve_ivp(rhs,(0,1),[0,0,0],dense_output=True,rtol=1e-11,atol=1e-13)
    assert sol.success
    err_ref=assertclose(np.array([x,v,i]),sol.sol(c.time),"independent trajectory",tol=2e-6)
    return {"case":"Drive","samples":len(c.time),"sample_time_s":float(c.time[c.idx]),
        "native_connection_groups":groups,
        "roles":{"electrical_source":src,"electromechanical_converter":emf,"shaft_storage":inertia,"transmission":gear,"load":mass},
        "sample":{"current_A":c.sample(i),"back_emf_V":c.sample(c.v(emf+".v")),
          "motor_delivered_torque_Nm":c.sample(-tau),"motor_electrical_input_W":c.sample(pel),
          "motor_mechanical_output_W":c.sample(pmech),"gear_input_W":c.sample(pgear_in),
          "gear_output_W":c.sample(pgear_out),"gear_delivered_force_N":c.sample(-gear_f),
          "load_velocity_m_s":c.sample(v)},
        "max_errors":{"connection_balance":err_nodes,"emf_law_and_power":err_emf,"gear_law_and_power":err_gear,
          "body_balances":err_mech,"independent_trajectory":err_ref}}

report={"experiment":"Rigid wrench attribution and electromechanical power trace",
        "status":"PASS","scope":"Known MSL classes; single-body rigid FixedTranslation cluster, COM at body origin, no gravity; one standard DC drive",
        "cases":[wrench("Wrench"),wrench("ChangedWrench"),drive()]}
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
