"""Small evidence-driven probe: native class equations, not a general parser.

Deliberately select known scalar local equations. Reuse those equations,
not hand-written force expressions, with graph-derived substitutions.
Refuse unfamiliar connector/ownership shapes. Modelica source is trusted MSL.
"""
from pathlib import Path
import ast,csv,json,re,shutil
import sympy as S
import numpy as np
from scipy.integrate import solve_ivp
out=Path("results")
T="Modelica.Mechanics.Translational.Components."
tol=2e-7

def maxabs(a): return float(np.max(np.abs(a)))
def chk(a,b,where,t=tol):
    e=maxabs(np.asarray(a)-np.asarray(b))
    assert e<t,(where,e)
    return e
def sym(x): return S.Symbol(x,real=True)
def parse(text,prefix=""):
    """Restricted scalar expressions only; derivatives kept as named channels."""
    text=text.strip().rstrip("; \t\r\n")
    # Derivatives of a single reference, no general function/DAE parsing.
    text=re.sub(r"\bder\(\s*([\w.]+)\s*\)",lambda m:"D_"+m[1].replace(".","__"),text)
    tree=ast.parse(text.replace("^","**"),mode="eval")
    def walk(n):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):
            return S.Rational(str(n.value))
        if isinstance(n,ast.Name):
            if n.id.startswith("D_"):
                return sym("der("+prefix+n.id[2:].replace("__",".")+")")
            return sym(prefix+n.id)
        if isinstance(n,ast.Attribute):
            return sym(prefix+ast.unparse(n))
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
            return walk(n.operand)*(1 if isinstance(n.op,ast.UAdd) else -1)
        if isinstance(n,ast.BinOp):
            l,r=walk(n.left),walk(n.right)
            if isinstance(n.op,ast.Add): return l+r
            if isinstance(n.op,ast.Sub): return l-r
            if isinstance(n.op,ast.Mult): return l*r
            if isinstance(n.op,ast.Div): return l/r
            if isinstance(n.op,ast.Pow): return l**r
        raise ValueError(("unsupported native expression",text,ast.dump(n)))
    return walk(tree.body)
def inventory(cls):
    return [q.strip().rstrip(";").strip() for q in (out/(cls+".equations.txt")).read_text().split("\n---\n") if q.strip()]
def select(cls,lhs):
    wanted=re.sub(r"\s+","",lhs)
    choices=[]
    for q in inventory(cls):
        if "=" not in q: continue
        a,b=q.split("=",1)
        if re.sub(r"\s+","",a)==wanted:
            choices.append((q,a,b))
    if cls=="RotationalEMF" and wanted=="tau":
        choices=[q for q in choices if re.sub(r"\s+","",q[2]).rstrip(";")=="-k*i"]
    assert len(choices)==1,(cls,lhs,inventory(cls))
    return choices[0]
def law(cls,lhs,instance):
    raw,a,b=select(cls,lhs)
    p=instance+"."
    return {"class":cls,"source":raw,"instance":instance},parse(a,p),parse(b,p)
def assignment(cls,lhs,instance):
    rec,a,b=law(cls,lhs,instance)
    assert isinstance(a,S.Symbol)
    return a,b,rec
def descendants(node):
    for e in node.get("elements",[]):
        if e.get("$kind")=="extends": yield from descendants(e["baseClass"])
        elif e.get("$kind")=="component": yield e

class Case:
    def __init__(self,name):
        self.name=name
        self.flat=(out/(name+".flat.mo")).read_text()
        self.inst=json.loads((out/(name+".instance.json")).read_text())
        self.types={e["name"]:e["type"].get("name","") for e in descendants(self.inst)
                    if isinstance(e.get("type"),dict)}
        self.edges=[tuple(l.split("\t")) for l in (out/(name+".connections.tsv")).read_text().splitlines() if l]
        je=[tuple(".".join(p["name"] for p in c[k]["parts"]) for k in ("lhs","rhs"))
            for c in self.inst.get("connections",[])]
        assert {frozenset(e) for e in je}=={frozenset(e) for e in self.edges}
        self.groups=[]
        for e in self.edges:
            g=set(e)
            for s in list(self.groups):
                if s & g: g|=s;self.groups.remove(s)
            self.groups.append(g)
        p=Path(name+"_res.csv")
        with p.open(newline="") as f: self.rows=list(csv.DictReader(f))
        self.t=self.val("time")
        assert len(self.t)>=201 and abs(self.t[0])<1e-12 and abs(self.t[-1]-1)<1e-10
        shutil.copyfile(p,out/p.name)
    def val(self,k):
        if k in self.rows[0]:
            a=np.array([float(r[k]) for r in self.rows])
            assert np.isfinite(a).all(),k
            return a
        # Missing constant parameters may be present as literal flattened bindings.
        m=re.search(r"(?m)^\s*parameter [^;\n]*?\b"+re.escape(k)+r"\s*(?:\([^;\n]*?\))?\s*=\s*([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)\b",self.flat)
        assert m,(self.name,"missing native channel or literal binding",k)
        return np.full(len(self.rows),float(m[1]))
    def eval(self,expr,extra=None):
        args=sorted(expr.free_symbols,key=str)
        extra=extra or {}
        vals=[extra[str(a)] if str(a) in extra else self.val(str(a)) for a in args]
        return np.broadcast_to(np.asarray(S.lambdify(args,expr,"numpy")(*vals),float),self.t.shape)
    def group(self,p):
        g=[g for g in self.groups if p in g]
        assert len(g)==1,p
        return g[0]
    def role(self,suffix):
        a=[n for n,t in self.types.items() if t.endswith(suffix)]
        assert len(a)==1,(suffix,a)
        return a[0]
    def witness(self,a,b):
        # Exact symbolic witness in a scalar flattened equation, where retained.
        # Report absence, never claim flat retention merely from the class source.
        target=a-b
        for line in self.flat.splitlines():
            line=line.strip()
            if not line.endswith(";") or "=" not in line: continue
            l,r=line[:-1].split("=",1)
            try:
                d=parse(l)-parse(r)
            except (SyntaxError,ValueError): continue
            if d.free_symbols!=target.free_symbols: continue
            if S.expand(d-target)==0 or S.expand(d+target)==0:
                return line
        return None

def mechanical(name):
    c=Case(name)
    types={n:t[len(T):] for n,t in c.types.items() if t.startswith(T)}
    assert len(types)==len(c.types) and set(types.values())<={"Mass","Spring","Damper","Fixed"}
    positions={}
    velocity={}
    sources={}
    for n,cls in types.items():
        if cls=="Mass":
            velocity[sym(n+".s")]=sym(n+".v")
            for port in ("flange_a","flange_b"):
                a,b,rec=assignment("PartialRigid",port+".s",n)
                positions[n+"."+port]=b
                sources[str(a)]=rec
        elif cls=="Fixed":
            a,b,rec=assignment("Fixed","flange.s",n)
            positions[n+".flange"]=b
            sources[str(a)]=rec
    # One inertial/support position owner per node. Native position equality.
    known=set(positions)
    pos={}
    for g in c.groups:
        anchors=sorted(g&known)
        assert len(anchors)==1,("ambiguous or unsupported node",g)
        for p in g: pos[sym(p+".s")]=positions[anchors[0]]
    def dt(e):
        return S.expand(sum(S.diff(e,s)*v for s,v in velocity.items()))
    records=[]
    body_forces={n:[] for n,t in types.items() if t=="Mass"}
    for n,cls in types.items():
        if cls not in ("Spring","Damper"): continue
        parent="PartialCompliant" if cls=="Spring" else "PartialCompliantWithRelativeStates"
        srel,rel,rr=assignment(parent,"s_rel",n)
        rel=S.expand(rel.subs(pos,simultaneous=True))
        force,rhs,fr=assignment(cls,"f",n)
        relmap={srel:rel}
        if cls=="Damper":
            vrel,veq,vr=assignment(parent,"v_rel",n)
            assert veq==sym("der("+n+".s_rel)")
            relmap[vrel]=dt(rel)
        fexpr=S.expand(rhs.subs(relmap,simultaneous=True))
        err=chk(c.eval(fexpr),c.val(n+".f"),"local law "+n)
        for port in ("flange_a","flange_b"):
            pa,pb,pr=assignment(parent,port+".f",n)
            # Port flow positive into element, receiving force is minus this.
            delivered=S.expand(-pb.subs({force:fexpr},simultaneous=True))
            g=c.group(n+"."+port)
            receivers=[p for p in g if types[p.split(".")[0]]=="Mass"]
            if not receivers: continue
            assert len(receivers)==1
            receiver=receivers[0]
            err=max(err,chk(c.eval(delivered),-c.val(str(pa)),"signed force "+n))
            body_forces[receiver.split(".")[0]].append(delivered)
            records.append({"component":n,"receiver":receiver,"native_constitutive":fr,
                "native_relative_coordinate":rr,"native_port_sign":pr,
                "native_flat_witness":c.witness(force,rhs),
                "relative_coordinate":str(rel),"symbolic_delivered_force_N":str(delivered),
                "at_0_5_s":float(c.eval(delivered)[np.argmin(abs(c.t-.5))]),
                "max_force_error_N":err})
    balances=[]
    for n,parts in body_forces.items():
        m,a=sym(n+".m"),sym(n+".a")
        # Read body balance from native class inventory, then substitute
        # connection-derived loads. The selected class law is not a new EOM.
        rec,l,r=law("Mass","m*a",n)
        assert l==m*a and S.expand(r-(sym(n+".flange_a.f")+sym(n+".flange_b.f")))==0
        total=S.expand(sum(parts))
        err=chk(c.eval(total),c.eval(l),"Newton "+n)
        balances.append({"body":n,"native_balance":rec,
            "native_flat_witness":c.witness(l,r),"symbolic_net_force":str(total),
            "max_error_N":err})
    # Separate analytic numerical reference for this limited fixture:
    # actual source-derived relations are checked above; this hand-written
    # independent oracle is only for the two intentional test arrangements.
    if name=="Original":
        def rhs(t,y):
            x,v=y
            return [v,(-12*(x-.1-.1)-1.7*v)/2]
        init=[.4,0]; channels=["body.s","body.v"]
    else:
        def rhs(t,y):
            x,v,z,w=y
            # offset geometry: anchor length x-.1-(-.2), reversed link
            # relative position (x+.1)-(z-.2), rest=-.3.
            fc=7*(x-z+.6)
            return [v,(-12*x-1.7*v-fc)/2,w,fc/3]
        init=[.4,0,1.1,0];channels=["first.s","first.v","second.s","second.v"]
    ref=solve_ivp(rhs,(0,1),init,rtol=1e-11,atol=1e-13,dense_output=True)
    assert ref.success
    e=chk(np.array([c.val(k) for k in channels]),ref.sol(c.t),"independent trajectory",2e-6)
    return {"case":name,"source_force_records":records,"body_balances":balances,
            "max_independent_trajectory_deviation_in_channel_units":e}

def drive():
    c=Case("Drive")
    motor=c.role("Analog.Basic.RotationalEMF")
    gear=c.role("Rotational.Components.IdealGearR2T")
    resistor=c.role("Analog.Basic.Resistor")
    records=[]
    for n,cls,lhs in [(motor,"RotationalEMF","k*w"),(motor,"RotationalEMF","tau"),
                       (motor,"RotationalEMF","tauElectrical"),(gear,"IdealGearR2T","0"),
                       (resistor,"Resistor","v"),(resistor,"Resistor","LossPower")]:
        rec,a,b=law(cls,lhs,n)
        rec.update({"instance_law":str(a)+" = "+str(b),"flat_witness":c.witness(a,b),
                    "max_native_residual_in_equation_units":chk(c.eval(a),c.eval(b),rec["source"])})
        records.append(rec)
    # Preserve actual constraint and validity expression; do not invent
    # a general physical validity contract from arbitrary assertions.
    guards=[q for q in inventory("Resistor") if q.startswith("assert")]
    assert guards,inventory("Resistor")
    constraints=[q for q in inventory("IdealGearR2T") if "internalSupportR.phi" in q]
    assert len(constraints)==1,inventory("IdealGearR2T")
    return {"case":"Drive","native_local_laws":records,"native_gear_constraint":constraints,
            "native_resistor_assertions":guards,
            "limit":"Gear constraint retained verbatim, not automatically differentiated. Resistor guard retained verbatim, not a general domain analysis."}

report={"status":"PASS","scope":"selected scalar MSL local laws, known 1-D classes and single-receiver nodes; no general symbolic compiler",
        "cases":[mechanical("Original"),mechanical("Modified"),drive()],
        "limitations":["Class-specific law selectors and sign/ownership semantics are required.",
        "No general parser, no automatic mode or domain proof. Derivative rule restricted to affine positions with constant parameters.",
        "A native flat witness may be absent due to rewriting; source provenance is not a claim of exact flat retention."]}
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
