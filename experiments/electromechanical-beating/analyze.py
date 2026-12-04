"""Post-simulation visual investigation of the native Sollab electromechanical resonator.

No numerical solver other than OMC drives the animation. SciPy is an independent
reference for the ideal four-state mechanical/electrical balance and Joule heat.
"""
from pathlib import Path
import json, shutil, xml.etree.ElementTree as ET
import numpy as np
from scipy.integrate import solve_ivp
from native_shapes import mat_table,verify_provenance
from overlay import Overlay
from reader import TrajectoryView

out=Path("results")
template=Path("Template_visual.xml")
if not template.is_file():
    template=Path("OverlayProbe.TemplateScene_visual.xml")
assert template.is_file(),list(Path(".").glob("*visual.xml"))
code=[Path(x) for x in ("native_shapes.py","overlay.py","reader.py","analyze.py","CoupledEMOscillator.mo","ResonatorView.mo","OverlayProbe.mo","run.mos")]

def study(name,R):
    source=Path(name+"_res.mat")
    scene=Path(name+"_visual.xml")
    v=TrajectoryView(source)
    t=v.time
    assert t.size>=1601 and abs(t[0])<1e-12 and abs(t[-1]-16)<1e-9 and np.all(np.diff(t)>=0)
    read=v.read
    m,k,b,L,C=1.,16.,.25,.25,.25
    x,u,i,vc,T=(read(s) for s in ("rod.s","rod.v","ind.i","cap.v","cal.T"))
    Fspring=-read("spring.flange_b.f")
    Fem=-read("emf.flange.f")
    emf=read("emf.v")
    # Positive i flows from emf.p through the RLC load. The transducer
    # voltage is b*u, the opposing rod force is -b*i. No fitted constants.
    np.testing.assert_allclose(Fspring,-k*x,atol=1e-9,rtol=0)
    np.testing.assert_allclose(Fem,-b*i,atol=1e-9,rtol=0)
    np.testing.assert_allclose(emf,b*u,atol=1e-9,rtol=0)
    np.testing.assert_allclose(Fem*u+emf*i,0,atol=1e-9,rtol=0)
    def rhs(t,y):
        x,u,i,vc,Q=y
        return [u,(-k*x-b*i)/m,(b*u-R*i-vc)/L,i/C,R*i*i]
    grid,inv=np.unique(t,return_inverse=True)
    ref=solve_ivp(rhs,(0.,16.),[1.,0.,0.,0.,0.],t_eval=grid,
                  rtol=2e-12,atol=2e-13,method="DOP853")
    assert ref.success
    actual=np.vstack((x,u,i,vc,T-300))
    errors=np.max(np.abs(actual-ref.y[:,inv]),axis=1)
    assert np.max(errors)<2e-5,errors
    kinetic=.5*m*u*u; elastic=.5*k*x*x
    magnetic=.5*L*i*i; electric=.5*C*vc*vc; heat=T-300
    mechanical=kinetic+elastic; electrical=magnetic+electric
    total=mechanical+electrical+heat
    np.testing.assert_allclose(total,8.,atol=3e-6,rtol=0)
    assert np.max(abs(x))<=1.000001 and np.min(heat)>=-1e-8
    assert np.all(np.diff(heat)>=-1e-8)
    j=int(np.argmax(electrical))
    if R==0:
        assert electrical[j]>7.84 and np.max(abs(heat))<1e-8
    else:
        assert heat[-1]>0.1
    # Display-only force arrows are displaced along the schematic rod so
    # they remain legible. Their x components act on the one translational
    # DOF; these offsets are NOT lever arms or a torque model.
    z=np.zeros(v.n)
    point=lambda y:np.vstack((x,z+y))
    vector=lambda x:np.vstack((x,z))
    view=Overlay(source,scene,template,v)
    view.arrow("springForce",point(.20),vector(Fspring),.035,(35,150,70),z=.12)
    view.arrow("magneticForce",point(-.20),vector(Fem),.035,(205,65,50),z=.12)
    view.arrow("rodVelocity",point(0.),vector(u),.075,(30,105,225),z=.16)
    view.dot("rodCOM",point(0.),.055,(145,40,170),z=.13)
    # Same force scale for both forces; velocity uses a separate scale.
    for key,values,desc,unit in [
        ("kinetic",kinetic,"Rod kinetic energy","J"),
        ("elastic",elastic,"Wall spring elastic energy","J"),
        ("magnetic",magnetic,"Inductor magnetic energy","J"),
        ("electric",electric,"Capacitor electric energy","J"),
        ("mechanical",mechanical,"Combined mechanical energy","J"),
        ("electrical",electrical,"Combined electrical stored energy","J"),
        ("heat",heat,"Calorimeter internal energy increase","J"),
        ("total",total,"Mechanical + electrical + thermal energy","J"),
        ("current",i,"Series current, positive from emf.p toward load","A"),
        ("emf",emf,"Transducer voltage, positive p to n","V"),
        ("magneticPowerOnRod",Fem*u,"Signed electromagnetic force power on rod","W"),
        ("joulePower",R*i*i,"Nonnegative resistor heating power","W"),
        ("springForce",Fspring,"Signed spring force on rod","N"),
        ("magneticForce",Fem,"Signed electromagnetic force on rod","N")]:
        view.plot("study."+key,values,desc,unit)
    prefix=out/(name+"Overlay")
    view.write(prefix,TrajectoryView,code=code)
    target=out/(name+"Overlay_res.mat"); xml=out/(name+"Overlay_visual.xml")
    a,n,d=mat_table(source); bmat,n2,d2=mat_table(target)
    assert n2[:len(n)]==n and d2[:len(n)]==d
    np.testing.assert_array_equal(a["data_2"],bmat["data_2"][:len(a["data_2"])])
    np.testing.assert_array_equal(a["data_1"],bmat["data_1"])
    np.testing.assert_array_equal(a["dataInfo"],bmat["dataInfo"][:,:len(n)])
    result=TrajectoryView(target)
    for link in ET.parse(xml).iter("cref"): result.read(link.text)
    verify_provenance(out/(name+"Overlay_provenance.json"),[source,scene,template,target,xml,*code])
    for p in (source,scene):shutil.copyfile(p,out/p.name)
    return {"resistance_Ohm":R,"native_channels":len(n),"additional_channels":len(n2)-len(n),
            "initial_energy_J":float(total[0]),"max_energy_error_J":float(np.max(abs(total-8))),
            "peak_electrical_energy_J":float(electrical[j]),"time_of_peak_electrical_s":float(t[j]),
            "peak_electrical_fraction":float(electrical[j]/8),"final_heat_J":float(heat[-1]),
            "final_mechanical_J":float(mechanical[-1]),"final_electrical_J":float(electrical[-1]),
            "independent_max_errors_by_x_v_i_Vc_Q":errors.tolist(),
            "duplicate_time_rows":int(np.count_nonzero(np.diff(t)==0)),
            "native_data_metadata_exact":True}

report={"experiment":"Magnetically coupled mechanical and electrical oscillators, with and without resistance",
        "scope":"Ideal uniform field and frictionless translating rod; MSL components, original Sollab physics unchanged except case parameters and display shapes. Headless OMC 1.27.1. Visual force offsets schematic, not moment arms.",
        "visual_legend":{"green":"spring force, display scale 0.035 m/N","red":"electromagnetic force, display scale 0.035 m/N","blue":"velocity, display scale 0.075 m/(m/s)","purple":"rod COM"},
        "cases":{name:study(name,R) for name,R in (("Lossless",0.),("Resistive",.12))}}
shutil.copyfile(template,out/template.name)
for path in code:shutil.copyfile(path,out/path.name)
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
