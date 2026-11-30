"""Experiment-local analysis, not a new ProLab framework. All numerical checks are empirical."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

OUT = Path("results")
T = math.pi
RUNS = []


def run(exe, name, stop, intervals, overrides, solver="dassl", tol=1e-10, extra=()):
    """Reuse the native executable; retain actual command, logs, CSV and initialization XML."""
    settings = {"stopTime": stop, "stepSize": stop/intervals, "tolerance": tol, **overrides}
    cmd = [str(Path(exe).resolve()), "-s="+solver, "-r="+str(OUT/(name+".csv")),
           "-override="+",".join(f"{k}={v:.17g}" for k, v in settings.items()),
           "-maxStepSize=0.01", "-lv=LOG_STATS,LOG_SOLVER", *extra]
    t0 = time.perf_counter()
    p = subprocess.run(cmd, text=True, capture_output=True, timeout=90)
    log = p.stdout + p.stderr
    (OUT/(name+".log")).write_text(log)
    RUNS.append({"name": name, "command": cmd, "returncode": p.returncode,
                 "wall_s": time.perf_counter()-t0})
    (OUT/"runs.json").write_text(json.dumps(RUNS, indent=2))
    assert p.returncode == 0, (name, log[-2000:])
    assert "simulation finished successfully" in log.lower(), (name, log[-2000:])
    with (OUT/(name+".csv")).open(newline="") as f:
        rows = list(csv.DictReader(f))
    assert rows, name
    data = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    assert all(np.isfinite(a).all() for a in data.values()), name
    assert np.all(np.diff(data["time"]) >= 0), name
    assert abs(data["time"][0]) < 1e-12 and abs(data["time"][-1]-stop) < 1e-9, name
    if "x0" in overrides:
        assert abs(data["x"][0]-overrides["x0"]) < 1e-8, name
        assert abs(data["v"][0]-overrides["v0"]) < 1e-8, name
        assert abs(data["spring.k"][0]-(1+overrides["modDepth"])) < 1e-8, name
    return data


def scipy_matrix(h, method):
    def rhs(t, z):
        A = np.array([[0., 1.], [-1-h*np.cos(2*t), -.1]])
        return (A @ z.reshape(2, 2)).ravel()
    s = solve_ivp(rhs, (0, T), np.eye(2).ravel(), method=method,
                  rtol=1e-12, atol=1e-14, max_step=.01)
    assert s.success
    return s.y[:, -1].reshape(2, 2)


def native_matrix(h, solver, tol):
    cols = []
    for j in range(2):
        d = run("mechanical", f"matrix_h{h}_{solver}_{tol}_col{j}", T, 400,
                {"modDepth": h, "x0": float(j == 0), "v0": float(j == 1)},
                solver=solver, tol=tol, extra=("-gbm=esdirk4",) if solver == "gbode" else ())
        cols.append([d["x"][-1], d["v"][-1]])
    return np.array(cols).T


def main():
    for p in Path(".").glob("*_init.xml"):
        shutil.copy2(p, OUT/p.name)
    shutil.copy2("PeriodicEvidence.mo", OUT/"authored_model.mo")
    for name in ["mechanical", "calorimetric", "thermal"]:
        assert Path(name).is_file(), f"Native build missing: {name}"
    for p in ["mechanical_flat.mo", "calorimetric_flat.mo", "thermal_flat.mo"]:
        assert (OUT/p).stat().st_size > 100, p
    report = {"experiment": "pro-periodic-evidence-20261130", "status": "PASS",
              "scope": "Native Linux experiments, not frozen PhysLab Windows qualification", "floquet": {}}
    for h in [0., .4]:
        ref = scipy_matrix(h, "DOP853")
        ref2 = scipy_matrix(h, "Radau")
        assert np.max(np.abs(ref-ref2)) < 1e-9
        variants = []
        for solver, tol in [("dassl", 1e-8), ("dassl", 1e-10), ("gbode", 1e-10)]:
            M = native_matrix(h, solver, tol)
            eig = np.linalg.eigvals(M)
            radius = float(max(abs(eig)))
            err = float(np.max(np.abs(M-ref)))
            det_error = float(abs(np.linalg.det(M)-math.exp(-.1*T)))
            assert err < 2e-6 and det_error < 2e-6, (h, solver, err, det_error)
            assert (radius < 1) if h == 0 else (radius > 1.1)
            variants.append({"solver": solver, "tolerance": tol, "matrix": M.tolist(),
                             "multipliers": [[float(z.real), float(z.imag)] for z in eig],
                             "spectral_radius": radius, "max_matrix_error_vs_scipy": err,
                             "determinant_identity_error": det_error})
        report["floquet"][str(h)] = {"reference_matrix": ref.tolist(), "variants": variants}
    # Local eigenvalues are stable at EVERY phase, not just at an unlucky selected phase.
    phases = np.linspace(0, T, 1001)
    max_local = max(float(max(np.linalg.eigvals([[0, 1], [-1-.4*np.cos(2*t), -.1]]).real)) for t in phases)
    report["frozen_time"] = {"max_real_eigenvalue_per_s": max_local,
                             "incorrect_one_period_estimate": math.exp(max_local*T),
                             "stiffness_min_N_per_m": .6}
    assert abs(max_local+.05) < 1e-12
    # Native local linearization is an export, not a Floquet calculation.
    p = subprocess.run([str(Path("mechanical").resolve()), "-l=0", "-s=dassl",
                        "-r="+str(OUT/"linearization_trajectory.csv")],
                       text=True, capture_output=True, timeout=90)
    (OUT/"native_linearization.log").write_text(p.stdout+p.stderr)
    files = list(Path(".").glob("linear*.mo"))
    assert p.returncode == 0 and files, (p.returncode, p.stdout[-1000:], p.stderr[-1000:])
    for f in files:
        shutil.copy2(f, OUT/f.name)
    text = "\n".join(f.read_text() for f in files)
    # This regex reads this experiment's native numeric matrix export, not model source grammar.
    match = re.search(r"parameter\s+Real\s+A\[[^]]+\]\s*=\s*\[([^]]+)\]", text, re.S)
    assert match, text
    A = np.array([[float(v) for v in row.split(",")] for row in match[1].split(";")])
    eig = np.linalg.eigvals(A)
    assert A.shape == (2, 2) and np.allclose(eig.real, -.05, atol=1e-7), A
    report["native_local_linearization"] = {"A": A.tolist(), "max_real_eigenvalue": float(max(eig.real)),
                                            "files": [f.name for f in files]}
    # Full mechanical+thermal composition: growth must be paid for by the stiffness actuator.
    calorimetry = []
    for tol in [1e-8, 1e-10]:
        d = run("calorimetric", f"heat_{tol}", 20*T, 4000,
                {"modDepth": .4, "x0": .01, "v0": 0.}, tol=tol)
        scale = max(1e-6, float(max(abs(d["supplied"]))), float(max(d["mechanicalEnergy"])))
        residual = float(max(abs(d["balanceResidual"])))
        assert residual/scale < 2e-5, (residual, scale)
        assert d["heatGain"][-1] > 0 and d["mechanicalEnergy"][-1] > d["mechanicalEnergy"][0]*10
        calorimetry.append({"tolerance": tol, "initial_energy_J": float(d["mechanicalEnergy"][0]),
                           "final_energy_J": float(d["mechanicalEnergy"][-1]),
                           "heat_gain_J": float(d["heatGain"][-1]),
                           "actuator_work_J": float(d["supplied"][-1]),
                           "max_balance_residual_J": residual, "relative_residual": residual/scale})
    report["calorimetry"] = calorimetry
    d = run("thermal", "thermal_tail", 13., 2600, {}, tol=1e-12)
    t = d["time"]
    ef = float(max(abs(d["fastExcess"]-np.exp(-t))))
    es = float(max(abs(d["slowExcess"]-np.exp(-t/1e6))))
    assert max(ef, es) < 2e-7, (ef, es)
    states = [np.array([np.interp(n,t,d["fastExcess"]), np.interp(n,t,d["slowExcess"])]) for n in [10,11,12,13]]
    deltas = [float(np.linalg.norm(states[j+1]-states[j])) for j in range(3)]
    rho = deltas[-1]/deltas[-2]
    estimate = deltas[-1]*rho/(1-rho)
    true_tail = float(np.linalg.norm(states[-1]))
    assert deltas[-1] < 1e-5 and 0 < rho < 1 and estimate < 1e-5 and true_tail > .99
    report["thermal_tail"] = {"fast_max_abs_error_K": ef, "slow_max_abs_error_K": es,
                               "cycle_differences_K": deltas, "last_empirical_ratio": rho,
                               "geometric_tail_estimate_K": estimate, "actual_remaining_tail_K": true_tail,
                               "interpretation": "Observed ratios are not contraction bounds for multiple modes"}
    # Same native periodic signal, altered only in row multiplicity.
    grid = np.arange(200)/200
    def fit(ts, ys, w=None):
        B = np.column_stack([np.ones_like(ts), np.sin(2*np.pi*ts), np.cos(2*np.pi*ts)])
        weight = np.ones_like(ts) if w is None else np.sqrt(w)
        b = np.linalg.lstsq(B*weight[:,None], ys*weight, rcond=None)[0]
        return float(np.hypot(b[1], b[2]))
    yy = np.interp(grid,t,d["carrier"])
    td = np.r_[grid, np.repeat(.125,200)]
    yd = np.r_[yy, np.repeat(np.interp(.125,t,d["carrier"]),200)]
    weights = np.ones_like(td)
    weights[np.isclose(td,.125)] = 1/201
    a0,a1,a2 = fit(grid,yy),fit(td,yd),fit(td,yd,weights)
    assert abs(a0-1) < 1e-9 and a1 > 1.14 and abs(a2-a0) < 1e-9
    report["harmonic_measure"] = {"uniform_amplitude": a0,"unweighted_duplicate_amplitude": a1,
                                   "multiplicity_compensated_amplitude": a2,
                                   "note": "Multiplicity correction is not a universal irregular-time quadrature"}
    report["native_simulations"] = len(RUNS)
    report["compiled_models"] = 3
    report["source_sha256"] = hashlib.sha256(Path("PeriodicEvidence.mo").read_bytes()).hexdigest()
    (OUT/"result.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        (OUT/"failure.json").write_text(json.dumps({"status":"FAIL","error":repr(exc)},indent=2))
        raise
