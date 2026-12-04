"""Independent Linux 1.27.1 transfer test of unchanged Sollab overlay writers."""
from pathlib import Path
import json, shutil, xml.etree.ElementTree as ET
import numpy as np
from native_shapes import mat_table,verify_provenance
from overlay import Overlay
from reader import TrajectoryView
out=Path("results")
template=Path("Template_visual.xml")
if not template.is_file():
    template=Path("OverlayProbe.TemplateScene_visual.xml")
assert template.is_file(),list(Path(".").glob("*visual.xml"))
code=[Path(x) for x in ("native_shapes.py","overlay.py","reader.py","analyze.py","OverlayProbe.mo","run.mos")]
def refuse(fn,label):
    try: fn()
    except (ValueError,KeyError,AssertionError,FileExistsError): return label
    raise AssertionError("Expected refusal: "+label)
def study(name,k):
    source=Path(name+"_res.mat");scene=Path(name+"_visual.xml")
    v=TrajectoryView(source);t=v.time
    assert abs(t[0])<1e-12 and abs(t[-1]-4)<1e-10 and np.all(np.diff(t)>=0)
    z=np.zeros(v.n); x=v.read("body.s"); speed=v.read("body.v")
    f=-v.read("spring.flange_b.f")
    w=np.sqrt(k/2); xref=.4+.2*np.cos(w*t); vref=-.2*w*np.sin(w*t)
    errors={"position_m":float(np.max(abs(x-xref))),"velocity_m_s":float(np.max(abs(speed-vref))),"force_N":float(np.max(abs(f+k*(xref-.4))))}
    assert max(errors.values())<2e-6,errors
    energy=speed**2+.5*k*(x-.4)**2
    np.testing.assert_allclose(energy,.5*k*.2**2,atol=2e-7,rtol=0)
    p=np.vstack((x,z));F=np.vstack((f,z))
    view=Overlay(source,scene,template,v)
    view.arrow("springForce",p,F,.075,(40,145,75))
    view.arrow("velocity",p,np.vstack((speed,z)),.2,(30,105,225),z=.16)
    view.dot("massCOM",p,.055,(145,40,170))
    view.plot("derived.energy",energy,"Mass kinetic plus spring elastic energy","J")
    view.plot("derived.springPower",f*speed,"Spring force on body times its velocity","W")
    controls=[refuse(lambda:view.arrow("badScale",p,F,-1,(0,0,0)),"negative scale"),
              refuse(lambda:v.read("missing.channel"),"missing channel"),
              refuse(lambda:view.plot("badUnits",energy,"",""),"missing metadata")]
    duplicate=int(np.count_nonzero(np.diff(t)==0))
    if duplicate:
        controls.append(refuse(lambda:view.trail("trail",p,(.1,.2),.03,(0,0,0)),"ambiguous duplicate-time trail"))
    else: view.trail("trail",p,(.1,.2),.03,(145,40,170))
    prefix=out/(name+"Overlay")
    view.write(prefix,TrajectoryView,code=code)
    result=out/(name+"Overlay_res.mat"); sceneout=out/(name+"Overlay_visual.xml")
    original,names,desc=mat_table(source); final,names2,desc2=mat_table(result)
    assert names2[:len(names)]==names and desc2[:len(names)]==desc
    np.testing.assert_array_equal(original["data_2"],final["data_2"][:len(original["data_2"])])
    np.testing.assert_array_equal(original["dataInfo"],final["dataInfo"][:,:len(names)])
    np.testing.assert_array_equal(original["data_1"],final["data_1"])
    for ref in ET.parse(sceneout).iter("cref"): TrajectoryView(result).read(ref.text)
    verify_provenance(out/(name+"Overlay_provenance.json"),[source,scene,template,result,sceneout,*code])
    controls.append(refuse(lambda:view.write(prefix,TrajectoryView,code=code),"existing output"))
    for path in (source,scene):shutil.copyfile(path,out/path.name)
    return {"native_channels":len(names),"unit_descriptions":sum("[" in d and "]" in d for d in desc),
            "new_channels":len(names2)-len(names),"all_metadata_and_native_values_exact":True,
            "duplicate_time_rows":duplicate,"independent_analytic_errors":errors,
            "energy_drift_J":float(np.ptp(energy)),"controls":controls,"release_force_N":float(f[0])}
report={"runtime_scope":"Headless OMC 1.27.1 Linux; native scene/MAT structural verification only, no OMEdit GUI.",
        "reuse":"Unmodified native_shapes.py and overlay.py from Sollab b0731bb; read-only reader functions extracted from pinned sources. MSL 1-D fixture, not general planar query-core qualification.",
        "cases":{name:study(name,k) for name,k in (("Base",8),("Changed",18))}}
shutil.copyfile(template,out/template.name)
for path in code:shutil.copyfile(path,out/path.name)
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
