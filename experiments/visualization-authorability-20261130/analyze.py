"""Small correctness probe, not a renderer benchmark or library proposal."""
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET

import numpy as np
from scipy.integrate import solve_ivp

out = Path('results')
out.mkdir(exist_ok=True)
source = Path('viz_probe_res.csv')
assert source.is_file(), 'OpenModelica result missing'
with source.open(newline='') as f:
    raw = list(csv.DictReader(f))
keys = ('time', 'theta', 'omega', 'x', 'y', 'h', 'v', 'impacts')
rows = [{k: float(r[k]) for k in keys} for r in raw]
a = {k: np.array([r[k] for r in rows]) for k in keys}
t = a['time']
assert np.isfinite(np.column_stack(list(a.values()))).all()
assert np.all(np.diff(t) >= -1e-13)
assert abs(t[-1]-1) < 1e-9 and len(t) >= 11
ref = solve_ivp(lambda t,z: (z[1], -9.81/2*math.sin(z[0])),
                (0,1), (1,0), rtol=2e-12, atol=2e-13, dense_output=True)
assert ref.success
smooth_error = float(np.max(np.abs(np.vstack((a['theta'],a['omega'])) - ref.sol(t))))
assert smooth_error < 2e-7, smooth_error
length_error = float(np.max(np.abs(np.hypot(a['x'],a['y'])-2)))
assert length_error < 1e-10
impact_time = math.sqrt(2/9.81)
vin, vout = -9.81*impact_time, .8*9.81*impact_time
incoming = [i for i,r in enumerate(rows) if abs(r['time']-impact_time)<2e-7 and abs(r['v']-vin)<2e-6]
outgoing = [i for i,r in enumerate(rows) if abs(r['time']-impact_time)<2e-7 and abs(r['v']-vout)<2e-6]
assert incoming and outgoing, 'Both event sides were not retained'
ii, oi = incoming[-1], outgoing[0]
assert abs(t[oi]-t[ii]) < 1e-8
assert int(a['impacts'][-1]) == 1
flight_errors = []
for r in rows:
    if r['impacts'] < .5:
        h, v = 1 - 9.81*r['time']**2/2, -9.81*r['time']
    else:
        dt = r['time']-impact_time
        h, v = vout*dt-9.81*dt**2/2, vout-9.81*dt
    flight_errors.append(max(abs(h-r['h']), abs(v-r['v'])))
assert max(flight_errors) < 2e-6
intervals = np.flatnonzero(np.diff(t)>1e-8)
mid = (t[intervals]+t[intervals+1])/2
xy_mid = np.column_stack(((a['x'][intervals]+a['x'][intervals+1])/2,
                          (a['y'][intervals]+a['y'][intervals+1])/2))
theta_mid = (a['theta'][intervals]+a['theta'][intervals+1])/2
reconstructed = np.column_stack((2*np.sin(theta_mid), -2*np.cos(theta_mid)))
true_theta = ref.sol(mid)[0]
true_xy = np.column_stack((2*np.sin(true_theta), -2*np.cos(true_theta)))
naive_shrink = float(np.max(2-np.linalg.norm(xy_mid,axis=1)))
reconstructed_length_error = float(np.max(np.abs(np.linalg.norm(reconstructed,axis=1)-2)))
reconstructed_position_error = float(np.max(np.linalg.norm(reconstructed-true_xy,axis=1)))
# Deliberately discard the event rows and interpolate between regular .4 and .5 samples.
i4 = int(np.argmin(abs(t-.4))); i5 = int(np.argmin(abs(t-.5)))
w = (impact_time-t[i4])/(t[i5]-t[i4])
naive_impact_velocity = float((1-w)*a['v'][i4]+w*a['v'][i5])
visual_files = sorted(Path('.').glob('*_visual.xml'))
assert visual_files, 'Native visualization XML was not generated'
xml_info=[]
for p in visual_files:
    root=ET.parse(p).getroot()
    text=p.read_text()
    xml_info.append(dict(file=p.name,bytes=p.stat().st_size,root=root.tag,
                         contains_pendulum_rod='pendulumRod' in text,
                         sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    shutil.copyfile(p,out/p.name)
assert any(r['contains_pendulum_rod'] for r in xml_info)
for p in [source,Path('viz_probe_init.xml'),Path('VizProbe.mo'),Path('run.mos'),Path('analyze.py')]:
    if p.is_file(): shutil.copyfile(p,out/p.name)
record=dict(schema='experimental-probe/1',
            description='Native stored samples. Sphere marker sizes are nonphysical glyph sizes.',
            coordinates=dict(handedness='right',up='+y',length_unit='m',time_unit='s'),
            rows=[dict(sample_index=i,**r) for i,r in enumerate(rows)],
            events=[dict(kind='impact',incoming_index=ii,outgoing_index=oi,
                         time=rows[oi]['time'],interpolation='forbidden-across-event')])
(out/'recording.json').write_text(json.dumps(record,indent=2,allow_nan=False))
result=dict(status='PASS',scope='Native output and mathematical replay correctness; no GUI or FPS claim',
            samples=len(rows),time_span=[float(t[0]),float(t[-1])],
            smooth_reference_max_abs_error=smooth_error,
            ballistic_reference_max_abs_error=max(flight_errors),
            stored_rod_length_max_abs_error_m=length_error,
            cartesian_midpoint_max_rod_shortening_m=naive_shrink,
            angle_reconstruction_max_rod_length_error_m=reconstructed_length_error,
            angle_reconstruction_max_position_error_m=reconstructed_position_error,
            event=dict(analytic_time=impact_time,incoming=rows[ii],outgoing=rows[oi],
                       naive_interpolated_velocity=naive_impact_velocity,
                       theoretical_incoming_velocity=vin,theoretical_outgoing_velocity=vout),
            native_visual_xml=xml_info)
(out/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False))
print(json.dumps(result,indent=2))
