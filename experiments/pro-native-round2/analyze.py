"""Native experiments plus independent analytic/SciPy references; no PhysLab imports."""
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

OUT = Path('results')
OUT.mkdir(exist_ok=True)
REPORT = {'experiment': 'pro-native-round2', 'author': 'Pro (GPT-6 Astra Pro)',
          'status': 'RUNNING', 'runs': [], 'findings': {},
          'revision': 'native-runtime-flags-v2',
          'supersedes_variation_evidence_from_run': 46461016900,
          'scope': 'Independent Linux native-model experiments, not frozen Windows PhysLab qualification.'}

def save():
    (OUT/'result.json').write_text(json.dumps(REPORT, indent=2, allow_nan=False)+'\n')

def require(ok, message):
    if not ok:
        raise AssertionError(message)

def effective_settings(log, expected, method):
    require('override variable name not found' not in log, 'Unapplied parameter/settings override')
    actual = {}
    for key,value in expected.items():
        match = re.search(r'\b'+key+r' = ([+\-0-9.eE]+)', log)
        require(match is not None, 'Native settings echo missing: '+key)
        actual[key] = float(match.group(1))
        # Native echo uses %g (six significant figures); CSV grid is checked separately.
        require(math.isclose(actual[key],value,rel_tol=1e-5,abs_tol=0.), 'Setting mismatch: '+key)
    require('solver method: '+method in log, 'Native solver echo mismatch')
    return actual

def simulate(exe, name, stop, intervals, tol, parameters=None, method='dassl', maxstep=0.02):
    parameters = parameters or {}
    require(Path(exe).is_file(), 'Missing compiled executable: '+exe)
    target = OUT/(name+'.csv')
    settings = {'startTime': 0., 'stopTime': stop, 'stepSize': stop/intervals, 'tolerance': tol}
    cmd = ['./'+exe, '-s='+method, '-r='+str(target),
           '-lv=LOG_SOLVER,LOG_STATS,LOG_SIMULATION', '-maxStepSize='+str(maxstep)]
    # In 1.27.1 numerical settings have their own flags; -override is for model variables.
    cmd += [f'-{k}={v:.17g}' for k,v in settings.items()]
    if parameters:
        cmd += ['-override='+','.join(f'{k}={v:.17g}' for k,v in parameters.items())]
    started = time.perf_counter()
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=90, check=False)
    elapsed = time.perf_counter()-started
    (OUT/(name+'.log')).write_text(proc.stdout)
    rec = {'id': name, 'command': cmd, 'method_requested': method,
           'parameters_requested': parameters, 'settings_requested': settings,
           'wall_s': elapsed, 'returncode': proc.returncode}
    REPORT['runs'].append(rec)
    require(proc.returncode == 0, name+': native process failed; see saved log')
    rec['settings_observed'] = effective_settings(proc.stdout, settings, method)
    rec['warnings'] = [line for line in proc.stdout.splitlines() if '| warning |' in line]
    if method == 'gbode':
        require('Chosen gbode method: esdirk4' in proc.stdout, 'Unexpected GBODE algorithm')
    require(target.is_file(), name+': missing CSV')
    with target.open(newline='') as f:
        rows = list(csv.DictReader(f))
    require(len(rows) >= 2, name+': too few rows')
    data = {k: np.array([float(row[k]) for row in rows]) for k in rows[0]}
    require(all(np.isfinite(a).all() for a in data.values()), name+': nonfinite CSV')
    ts = data['time']
    require(abs(ts[0]) < 1e-12 and abs(ts[-1]-stop) < 1e-8, name+': wrong horizon')
    require(np.all(np.diff(ts) >= 0), name+': unordered times')
    expected = np.linspace(0, stop, intervals+1)
    pos = np.clip(np.searchsorted(ts, expected), 0, len(ts)-1)
    distances = np.minimum(abs(ts[pos]-expected), abs(ts[np.maximum(pos-1,0)]-expected))
    grid_error = float(max(distances))
    require(grid_error < 1e-9*max(1.,stop), name+': requested output grid not emitted')
    rec.update(samples=len(rows), max_output_grid_time_error=grid_error,
               csv_sha256=hashlib.sha256(target.read_bytes()).hexdigest())
    return data

def orbit_reference(h):
    def rhs(t, y):
        A = np.array([[0.,1.],[-(1+h*math.cos(2*t)),-.1]])
        return (A@y.reshape(2,2)).ravel()
    sol = solve_ivp(rhs, (0,2*math.pi), np.eye(2).ravel(), method='DOP853',
                    rtol=1e-12, atol=1e-14, max_step=.005)
    require(sol.success, 'Independent orbit reference failed')
    return sol.y[:,-1].reshape(2,2)

def motor_reference(Vs, alpha):
    def rhs(t, y):
        i,w,T,Ws,Wc,Er = y
        R = 1+alpha*(T-300)
        return [(Vs-R*i-.1*w)/.1, (.1*i-.01*w)/.02,
                (R*i*i+.01*w*w-.5*(T-300))/10,
                Vs*i, .5*(T-300), max(-Vs*i,0.)]
    sol = solve_ivp(rhs, (0,20), [0,100,300,0,0,0], method='DOP853',
                    rtol=1e-11, atol=1e-12, dense_output=True, max_step=.01)
    require(sol.success, 'Independent motor reference failed')
    return sol

def main():
    for name in ('Witnesses.mo','run.mos','analyze.py','README.md'):
        shutil.copyfile(name, OUT/('source-'+name))
    for name in ('tail','orbit','motor'):
        require(Path(name).is_file(), 'Native build absent: '+name)
        shutil.copyfile(name+'_init.xml',OUT/(name+'-compiled-init.xml'))
    for name in ('motor-flat.mo','orbit-flat.mo','tail-flat.mo','motor-instance.json'):
        require((OUT/name).is_file() and (OUT/name).stat().st_size > 100,
                'Native mathematical export missing: '+name)
    json.loads((OUT/'motor-instance.json').read_text())

    # Full-state drift ratio: accurate trajectories, misleading extrapolation.
    data = simulate('tail','two-mode',8.,800,1e-11,maxstep=.02)
    ts = data['time']
    tail_error = max(np.max(abs(data['fast']-np.exp(-ts))),
                     np.max(abs(data['slow']-np.exp(-ts/1e6))))
    require(tail_error < 1e-7, 'Two-mode trajectory disagrees with closed form')
    states = {n: np.array([np.interp(n,ts,data['fast']),np.interp(n,ts,data['slow'])])
              for n in (4,5,6,7,8)}
    drift = {n: float(np.linalg.norm(states[n]-states[n-1])) for n in (5,6,7,8)}
    ratios = [drift[n]/drift[n-1] for n in (6,7,8)]
    rho = ratios[-1]
    tail_estimate = drift[8]*rho/(1-rho)
    true_error = float(np.linalg.norm([math.exp(-8),math.exp(-8e-6)]))
    require(tail_estimate < .001 and true_error > .99, 'Expected misleading-tail contrast absent')
    REPORT['findings']['two_mode_tail'] = {
        'max_trajectory_error': float(tail_error), 'full_state_cycle_differences': drift,
        'observed_ratios': ratios, 'empirical_tail_estimate': tail_estimate,
        'actual_distance_to_periodic_state': true_error, 'example_budget': .001,
        'interpretation': 'Recent drift ratios are not a certified contraction bound.'}

    # A genuinely periodic forced orbit; q=sin(t), v=cos(t), even when unstable.
    orbit_findings = []
    for name,h,method,tol in [('orbit-stable',0.,'dassl',1e-9),
                              ('orbit-base',.4,'dassl',1e-9),
                              ('orbit-tight',.4,'dassl',1e-11),
                              ('orbit-rk',.4,'gbode',1e-9)]:
        data = simulate('orbit',name,2*math.pi,1200,tol,{'h':h},method,maxstep=.01)
        require(np.max(abs(data['usedH']-h)) < 1e-12, 'h override not effective')
        M = np.array([[data[f'Phi[{i},{j}]'][-1] for j in (1,2)] for i in (1,2)])
        Mref = orbit_reference(h)
        matrix_error = float(np.max(abs(M-Mref)))
        require(matrix_error < 2e-6, name+': monodromy reference discrepancy')
        multipliers = np.linalg.eigvals(M)
        radius = float(max(abs(multipliers)))
        nominal_error = max(np.max(abs(data['q']-np.sin(data['time']))),
                            np.max(abs(data['v']-np.cos(data['time']))))
        require(nominal_error < 2e-6, name+': exact periodic orbit discrepancy')
        determinant_error = abs(np.linalg.det(M)-math.exp(-.1*2*math.pi))
        require(determinant_error < 2e-6, name+': Liouville determinant discrepancy')
        require((radius < 1) if h == 0 else (radius > 1.3), name+': stability contrast absent')
        orbit_findings.append({'id':name, 'h':h, 'monodromy':M.tolist(),
            'multipliers': [[float(z.real),float(z.imag)] for z in multipliers],
            'spectral_radius':radius,'frozen_eigenvalue_real_part':-.05,
            'naive_frozen_contraction':math.exp(-.05*2*math.pi),
            'matrix_error_vs_DOP853':matrix_error,'max_nominal_orbit_error':float(nominal_error),
            'determinant_error':float(determinant_error),
            'periodic_closure_residual':float(np.linalg.norm([data['q'][-1],data['v'][-1]-1]))})
    REPORT['findings']['periodic_orbit'] = orbit_findings

    # One MSL topology, multiple effective parameter values, independent ODE.
    motor_findings = []
    cases = [('motor-base',6.,.004,'dassl',1e-8,2000),
             ('motor-tight',6.,.004,'dassl',1e-10,2000),
             ('motor-grid',6.,.004,'dassl',1e-8,2003),
             ('motor-rk',6.,.004,'gbode',1e-8,2000),
             ('motor-linear-limit',6.,0.,'dassl',1e-9,2000)]
    cases += [(f'motor-v{int(V)}',V,.004,'dassl',1e-8,2000) for V in (0.,3.,9.,12.)]
    for name,Vs,alpha,method,tol,intervals in cases:
        data = simulate('motor',name,20.,intervals,tol,{'Vs':Vs,'alpha':alpha},method)
        require(np.max(abs(data['usedVs']-Vs)) < 1e-12, name+': voltage override failed')
        require(np.max(abs(data['usedAlpha']-alpha)) < 1e-12, name+': alpha override failed')
        ts = data['time']
        reference = motor_reference(Vs,alpha)
        ref = reference.sol(ts)
        keys = ['current','speed','temperature','supplied','rejected','returned']
        errors = {key:float(np.max(abs(data[key]-ref[j]))) for j,key in enumerate(keys)}
        limits = dict(zip(keys,[2e-5,2e-5,2e-5,2e-4,2e-4,2e-4]))
        require(all(errors[key] < limits[key] for key in keys),
                name+': physical/energy reference discrepancy')
        balance = float(np.max(abs(data['balanceResidual'])))
        require(balance < 2e-4, name+': independent inventory does not close')
        row = {'id':name,'Vs_V':Vs,'alpha_per_K':alpha,'errors_vs_independent_ODE':errors,
               'max_energy_residual_J':balance,'returned_energy_J':float(data['returned'][-1]),
               'net_supplied_energy_J':float(data['supplied'][-1]),
               'final_speed_rad_s':float(data['speed'][-1]),
               'final_temperature_K':float(data['temperature'][-1]),
               'minimum_sampled_current_A':float(min(data['current']))}
        crossings = np.where((data['current'][:-1] < 0) & (data['current'][1:] >= 0))[0]
        if len(crossings):
            j = int(crossings[0]); lo,hi = float(ts[j]),float(ts[j+1])
            root = brentq(lambda t: float(reference.sol(t)[0]),max(1e-8,lo-.02),hi+.02,xtol=1e-12)
            row['upward_zero_bracket_s'] = [lo,hi]
            row['independent_current_zero_s'] = float(root)
            require(lo-2e-5 <= root <= hi+2e-5, name+': crossing not resolved consistently')
        if alpha == 0:
            A = np.array([[-10.,-1.],[5.,-.5]])
            steady = -np.linalg.solve(A,np.array([Vs/.1,0.]))
            exact = np.array([steady+expm(A*t)@(np.array([0.,100.])-steady) for t in ts])
            err = float(max(np.max(abs(data['current']-exact[:,0])),
                            np.max(abs(data['speed']-exact[:,1]))))
            row['linear_limit_error_vs_matrix_exponential'] = err
            require(err < 2e-5, 'Native motor linear limit disagrees with exact dynamics')
        motor_findings.append(row)
    base = motor_findings[0]
    require(base['returned_energy_J'] > 0 and base['minimum_sampled_current_A'] < 0,
            'Expected regeneration absent')
    REPORT['findings']['motor'] = motor_findings
    REPORT['findings']['motor_observed_spread'] = {
        field:max(row[field] for row in motor_findings[:4])-min(row[field] for row in motor_findings[:4])
        for field in ('returned_energy_J','final_speed_rad_s','final_temperature_K')}
    REPORT['native_topology_builds'] = 3
    REPORT['native_simulations'] = len(REPORT['runs'])
    REPORT['status'] = 'PASS_EXPERIMENT_CHECKS'
    REPORT['limitations'] = ['No claim of general scientific certification.',
        'The motor is an ideal voltage bus, linear EMF, lumped shared temperature and viscous loss model.',
        'No converters, battery charge limits, magnetic saturation or real-device validation.',
        'This is not a blinded paired architecture/usability comparison.',
        'Elapsed runtime is one hosted-runner observation, not a benchmark.']
    save()
    # Store file identities separately; do not hash a manifest into itself.
    hashes = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
              for p in OUT.iterdir() if p.is_file() and p.name != 'sha256.json'}
    (OUT/'sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    print(json.dumps(REPORT,indent=2,allow_nan=False))

if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        REPORT['status']='FAILED_EXPERIMENT_CHECKS'
        REPORT['error']=repr(exc)
        save()
        raise
