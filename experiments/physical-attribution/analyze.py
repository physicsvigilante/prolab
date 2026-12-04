"""Small independent experiment, not a general attribution library.

All top-level physical objects are known MSL 1-D classes. A connection
set is a hyperedge, not a collection of pairwise force assignments.
No model-specific names or force balance equations are used to infer
attribution. Multi-receiver sets are deliberately refused.
"""
import csv
import json
import re
import shutil
from pathlib import Path
import numpy as np
import sympy as sp

out = Path("results")
prefix = "Modelica.Mechanics.Translational.Components."
allowed = {"Mass", "Spring", "Damper", "Fixed"}
cases = ("OneReceiver", "SeparateReceivers", "SharedReceivers")
tol = 1e-8

def members(node):
    for e in node.get("elements", []):
        if e.get("$kind") == "extends":
            yield from members(e["baseClass"])
        elif e.get("$kind") == "component":
            yield e

def native_graph(case, inst):
    types = {}
    for e in members(inst):
        typ = e.get("type", {})
        name = typ.get("name", "") if isinstance(typ, dict) else typ
        if isinstance(name, str) and name.startswith(prefix):
            short = name[len(prefix):]
            assert short in allowed, ("unsupported physical class", name)
            types[e["name"]] = short
    assert types, "no native component metadata"
    text = (out / (case + ".connections.tsv")).read_text()
    edges = [tuple(l.split("\t")) for l in text.splitlines() if l]
    assert edges and all(len(e)==2 for e in edges)
    # Compare native JSON connection records when present. Never silently
    # reconstruct missing edges from a model-specific equation.
    def cref(ref):
        return ".".join(p["name"] for p in ref["parts"])
    je = [(cref(c["lhs"]),cref(c["rhs"])) for c in inst.get("connections", [])]
    if je:
        assert {frozenset(e) for e in je} == {frozenset(e) for e in edges}
    groups = []
    for edge in edges:
        g = set(edge)
        for p in g:
            assert p.split(".")[0] in types, ("unknown port owner", p)
        touching = [s for s in groups if g & s]
        for s in touching:
            g |= s
            groups.remove(s)
        groups.append(g)
    return types, groups, len(je), edges

def parameter(name, flat, row):
    if name in row:
        return float(row[name])
    # Literal parameter bindings in these particular native flat exports.
    p = re.search(r"(?m)^\s*parameter [^;\n]*?\b" + re.escape(name)
                  + r"\s*(?:\([^;\n]*?\))?\s*=\s*([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)\b", flat)
    assert p, ("missing parameter binding", name)
    return float(p.group(1))

def inspect(case):
    flat = (out/(case+".flat.mo")).read_text()
    inst = json.loads((out/(case+".instance.json")).read_text())
    types, groups, n_json, edges = native_graph(case, inst)
    path = Path(case+"_res.csv")
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    t = np.array([float(r["time"]) for r in rows])
    assert len(t) >= 201 and abs(t[-1]-2)<1e-10 and np.isfinite(t).all()
    def val(key):
        assert key in rows[0], ("missing native channel",case,key)
        a = np.array([float(r[key]) for r in rows])
        assert np.isfinite(a).all(), key
        return a
    def maxabs(x):
        return float(np.max(np.abs(x)))
    def flow(port):
        return val(port+".f")
    ports = set().union(*groups)
    owner = lambda p: p.split(".")[0]
    attributed = {}
    ambiguous = []
    max_node_error = 0.
    for g in groups:
        max_node_error = max(max_node_error,maxabs(sum(flow(p) for p in g)))
        bodies = sorted(p for p in g if types[owner(p)]=="Mass")
        loads = sorted(p for p in g if types[owner(p)] in ("Spring","Damper"))
        if not bodies:
            continue
        if len(bodies)==1 and len(bodies)+len(loads)==len(g):
            attributed[bodies[0]] = loads
            assert maxabs(flow(bodies[0])+sum(flow(p) for p in loads)) < tol
        else:
            ambiguous.append({"receivers":bodies,"sources":loads,"all_ports":sorted(g)})
    assert max_node_error < tol, (case,max_node_error)
    idx = int(np.argmin(abs(t-.5)))
    body_records = []
    for name, typ in types.items():
        if typ!="Mass":
            continue
        m = parameter(name+".m",flat,rows[0])
        a = val(name+".a")
        bp = sorted(p for p in ports if owner(p)==name)
        net = sum(flow(p) for p in bp)
        err = maxabs(net-m*a)
        assert err < tol,(case,name,err)
        # Also verify unconnected flange flows if retained by native CSV.
        for p in (name+".flange_a",name+".flange_b"):
            if p not in ports and p+".f" in rows[0]:
                assert maxabs(flow(p)) < tol
        rec = {"body":name,"mass_kg":m,"ma_N":float((m*a)[idx]),
               "net_port_force_N":float(net[idx]),"max_balance_error_N":err,
               "source_forces_N":[],"attribution_complete":all(p in attributed for p in bp)}
        for p in bp:
            for src in attributed.get(p,[]):
                rec["source_forces_N"].append({"source":owner(src),"source_type":types[owner(src)],
                    "source_port":src,"receiver_port":p,"force_N":float(-flow(src)[idx]),
                    "application_coordinate_m":float(val(p+".s")[idx])})
        body_records.append(rec)
    result = {"case":case,"sample_time_s":float(t[idx]),"samples":len(t),
              "native_component_types":types,"native_connection_count":len(edges),
              "native_JSON_connection_count":n_json,
              "max_connection_balance_error_N":max_node_error,
              "body_records":body_records,"ambiguous_nodes":ambiguous}
    if case=="SharedReceivers":
        assert len(ambiguous)==1
        g=ambiguous[0]
        assert len(g["receivers"])==len(g["sources"])==2
        s=np.array([-flow(p)[idx] for p in g["sources"]])
        r=np.array([flow(p)[idx] for p in g["receivers"]])
        # Rows = source contributions, columns = receivers. Row and
        # column sums are native values; all pairwise allocations remain free.
        A=sp.Matrix([[1,1,0,0],[0,0,1,1],[1,0,1,0],[0,1,0,1]])
        assert A.rank()==3 and len(A.nullspace())==1
        a1=np.array([[s[0],0],[r[0]-s[0],r[1]]])
        a2=a1+np.array([[.1,-.1],[-.1,.1]])
        for a in (a1,a2):
            assert maxabs(a.sum(axis=1)-s)<tol
            assert maxabs(a.sum(axis=0)-r)<tol
        assert maxabs(a1-a2)>.09
        result["nonidentifiability"]={"source_totals_N":s.tolist(),
            "receiver_totals_N":r.tolist(),"rank":int(A.rank()),
            "nullity":len(A.nullspace()),"null_vector":list(map(int,A.nullspace()[0])),
            "two_equally_compatible_pairwise_allocations_N":[a1.tolist(),a2.tolist()],
            "meaning":"Algebraically compatible allocations, not asserted physical pairwise force measurements"}
        assert not any(r["attribution_complete"] for r in body_records)
    else:
        assert not ambiguous and all(r["attribution_complete"] for r in body_records)
    # Preserve raw results and compiler evidence, not compiled binaries.
    shutil.copyfile(path,out/path.name)
    for suffix in ("_info.json","_init.xml"):
        p=Path(case+suffix)
        if p.is_file():
            shutil.copyfile(p,out/p.name)
    result["flat_force_balance_examples"] = [line.strip() for line in flat.splitlines()
         if ("flange_" in line and ".f" in line and "=" in line and
             (" + " in line or "der(" in line) and not line.strip().startswith(("Real","parameter","constant")))]
    return result

results = [inspect(c) for c in cases]
report={"experiment":"Physical attribution and connection-set ambiguity",
        "status":"PASS","scope":"known MSL 1-D translational components only",
        "method":"native getModelInstance + getNthConnection + flattened equations + native CSV; deterministic hyperedge analysis",
        "cases":results,
        "conclusion":"Single receiving port admits source attribution; multiple receivers on one ideal node retain net port flows but pairwise force allocation is underdetermined."}
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
