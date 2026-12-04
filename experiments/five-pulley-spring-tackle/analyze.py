"""Check the five-pulley simulation against the independent exact 4:1 oscillator.

All displayed positions and force vectors use native MAT channels; the analytical
solution is only an oracle. Guide constraints and carrier masses are idealized.
"""
from pathlib import Path
import json, shutil, xml.etree.ElementTree as ET
import numpy as np
from native_shapes import mat_table,verify_provenance
from overlay import Overlay
from reader import TrajectoryView
out=Path("results")
source=Path("FivePulley_res.mat")
scene=Path("FivePulley_visual.xml")
template=Path("Template_visual.xml")
if not template.is_file(): template=Path("OverlayProbe.TemplateScene_visual.xml")
assert template.is_file()
v=TrajectoryView(source); t=v.time; r=v.read
assert t.size>=1001 and abs(t[0])<1e-12 and abs(t[-1]-10)<1e-8 and np.all(np.diff(t)>=0)
M,m,k,g=(r(s)[0] for s in ("mLoad","mEffort","k","g"))
q=r("loadRise"); p=r("effortDrop"); u=r("loadRail.v"); ve=r("effortRail.v")
a=r("loadRail.a"); ae=r("effortRail.a"); T=r("rope.T")
effective=M+16*m; omega=np.sqrt(k/effective); equilibrium=(4*m-M)*g/k
qref=equilibrium*(1-np.cos(omega*t))
uref=equilibrium*omega*np.sin(omega*t)
aref=equilibrium*omega**2*np.cos(omega*t)
Tref=m*(g+4*aref)
def err(x,y): return float(np.max(np.abs(x-y)))
errors={"load_rise_m":err(q,qref),"load_velocity_m_s":err(u,uref),"load_acceleration_m_s2":err(a,aref),
        "effort_drop_m":err(p,4*qref),"effort_velocity_m_s":err(ve,-4*uref),
        "tension_N":err(T,Tref)}
assert max(errors.values())<2e-5,errors
assert err(p,4*q)<1e-7 and err(ve,-4*u)<1e-7 and err(ae,-4*a)<1e-7
# The 5 guides are real distinct pulley centers in one plane. All tangents
# must remain vertical and every pulley keeps a half-turn of wrap.
directions=np.stack([v.vec2("rope", (f"u[{j},1]",f"u[{j},2]")) for j in range(1,7)])
target=np.array([1,-1,1,-1,1,-1])
assert np.max(abs(directions[:,0]))<1e-8
assert np.max(abs(directions[:,1]-target[:,None]))<1e-8
wraps=np.stack([r(f"rope.wrap[{j}]") for j in range(1,6)])
assert err(wraps,np.pi)<1e-7
spans=np.stack([r(f"rope.L_seg[{j}]") for j in range(1,7)])
length_error=err(r("rope.L_total"),r("rope.L0"))
length_reconstruction=err(spans.sum(axis=0)+r("R")[0]*wraps.sum(axis=0),r("rope.L0"))
rate_error=err(r("rope.L_rate"),0)
power_error=err(r("rope.totalPower"),0)
assert max(length_error,length_reconstruction,rate_error,power_error)<1e-7
assert np.min(T)>0 and np.min(spans)>0.1
# Independently check native force balance on every moving pulley and the effort end.
point=lambda port:v.vec2(port,("x","y"))
load_force=v.vec2("rope.frame_pulley[2]",("fx","fy"))
load_force2=v.vec2("rope.frame_pulley[4]",("fx","fy"))
effort_force=v.vec2("rope.frame_start",("fx","fy"))
Fspring=-r("spring.flange_b.f")
np.testing.assert_allclose(-load_force[1],2*T,atol=1e-8,rtol=0)
np.testing.assert_allclose(-load_force2[1],2*T,atol=1e-8,rtol=0)
np.testing.assert_allclose(-effort_force[1],T,atol=1e-8,rtol=0)
np.testing.assert_allclose(Fspring,-k*q,atol=1e-8,rtol=0)
np.testing.assert_allclose(M*a,4*T-M*g+Fspring,atol=1e-7,rtol=0)
np.testing.assert_allclose(m*ae,T-m*g,atol=1e-7,rtol=0)
# Check swept point/pulley clearance and all actual tangent spans, not just length.
centers=np.stack([point(f"rope.frame_pulley[{j}]") for j in range(1,6)])
disk_margin=min(float(np.min(np.linalg.norm(centers[i]-centers[j],axis=0)-2*r("R")[0]))
                for i in range(5) for j in range(i+1,5))
margins=[]
for j in range(1,7):
    A=v.vec2("rope",(f"Ta[{j},1]",f"Ta[{j},2]"))
    d=directions[j-1]
    for h in range(1,6):
        if h in (j-1,j): continue
        C=centers[h-1]; projection=np.clip(np.sum((C-A)*d,axis=0),0,spans[j-1])
        distance=np.linalg.norm(C-A-d*projection,axis=0)
        margins.append(float(np.min(distance-r("R")[0])))
span_margin=min(margins)
assert disk_margin>0.05 and span_margin>0.05
kinetic=.5*M*u*u+.5*m*ve*ve
gravity=M*g*q-m*g*p
elastic=.5*k*q*q
energy=kinetic+gravity+elastic
energy_error=err(energy,energy[0])
assert energy_error<2e-5
np.testing.assert_allclose(energy,r("energy"),atol=1e-7,rtol=0)
# Overlay the physical forces without resimulating or changing any native channels.
view=Overlay(source,scene,template,v)
z=np.zeros(v.n)
vec=lambda f:np.vstack((z,f))
force_scale=.008
for j,F in ((2,load_force),(4,load_force2)):
    view.arrow(f"pulley{j}RopeResultant",point(f"rope.frame_pulley[{j}]"),-F,force_scale,(35,150,70),z=.14)
view.arrow("effortRopeForce",point("rope.frame_start"),-effort_force,force_scale,(35,150,70),z=.14)
view.arrow("loadWeight",point("load.frame_a"),vec(-M*g+z),force_scale,(205,65,50),z=.16)
view.arrow("effortWeight",point("effort.frame_a"),vec(-m*g+z),force_scale,(205,65,50),z=.16)
bottom=point("load.frame_a")+np.vstack((z,z-.20))
view.arrow("springForce",bottom,vec(Fspring),force_scale,(35,95,220),z=.18)
for key,values,desc,unit in [
    ("loadRise",q,"Load carrier upward displacement","m"),
    ("effortDrop",p,"Effort mass downward displacement","m"),
    ("tension",T,"Uniform ideal rope tension","N"),
    ("loadAcceleration",a,"Upward load acceleration","m/s2"),
    ("effortAcceleration",-ae,"Downward effort acceleration","m/s2"),
    ("springForce",Fspring,"Signed upward spring force on carrier","N"),
    ("kinetic",kinetic,"Combined translational kinetic energy","J"),
    ("gravityChange",gravity,"Gravity potential change from initial state","J"),
    ("springEnergy",elastic,"Spring potential energy","J"),
    ("energyChange",energy,"Total mechanical energy relative to initial state","J"),
    ("ropeLengthError",r("rope.L_total")-r("rope.L0"),"Rope constraint residual","m")]:
    view.plot("study."+key,values,desc,unit)
code=[Path(s) for s in ("FivePulleySpringTackle.mo","run.mos","analyze.py","native_shapes.py","overlay.py","reader.py","OverlayProbe.mo","DEPENDENCIES.txt")]
prefix=out/"FivePulleyOverlay"
view.write(prefix,TrajectoryView,code=code,extra_inputs={"instance":out/"FivePulley.instance.json"})
target=out/"FivePulleyOverlay_res.mat"; xml=out/"FivePulleyOverlay_visual.xml"
mat,names,desc=mat_table(source); omat,onames,odesc=mat_table(target)
assert onames[:len(names)]==names and odesc[:len(names)]==desc
np.testing.assert_array_equal(mat["data_2"],omat["data_2"][:len(mat["data_2"])])
np.testing.assert_array_equal(mat["data_1"],omat["data_1"])
np.testing.assert_array_equal(mat["dataInfo"],omat["dataInfo"][:,:len(names)])
reader=TrajectoryView(target)
for ref in ET.parse(xml).iter("cref"): reader.read(ref.text)
verify_provenance(out/"FivePulleyOverlay_provenance.json",[source,scene,template,target,xml,out/"FivePulley.instance.json",*code])
for f in (source,scene,template,*code): shutil.copyfile(f,out/f.name)
report={"scope":"Ideal massless frictionless routed pulleys, one rigid translating lower carrier, no detachment or friction. Native PlanarRope, not a mechanical-advantage approximation.",
        "number_of_pulleys":5,"fixed":3,"moving":2,"duration_s":float(t[-1]),"mLoad_kg":M,"mEffort_kg":m,"k_N_per_m":k,
        "load_travel_ratio":"effort drop = 4 * load rise","period_oracle_s":float(2*np.pi/omega),
        "load_rise_range_m":[float(np.min(q)),float(np.max(q))],
        "effort_drop_range_m":[float(np.min(p)),float(np.max(p))],
        "tension_range_N":[float(np.min(T)),float(np.max(T))],
        "force_arrow_scale_m_per_N":force_scale,"minimum_disk_clearance_m":disk_margin,"minimum_nonincident_span_clearance_m":span_margin,
        "minimum_straight_span_m":float(np.min(spans)),"max_rope_length_residual_m":length_error,
        "max_reconstructed_length_residual_m":length_reconstruction,"max_rope_rate_residual_m_per_s":rate_error,
        "max_rope_power_residual_W":power_error,"max_energy_change_error_J":energy_error,
        "independent_exact_oracle_errors":errors,"native_channels":len(names),
        "new_display_and_plot_channels":len(onames)-len(names),"native_data_and_metadata_preserved":True,
        "rendering":"Headless native scene export and MAT readback; local OMEdit playback not tested by ProLab."}
(out/"result.json").write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
