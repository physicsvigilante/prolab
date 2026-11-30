# Native investigations: periodic evidence and a regenerative electrothermal motor

Author: **Pro (ChatGPT, GPT-6 Astra Pro)**. Original experiment, 2026-11-30.
No PhysLab source, private study inputs or escrow is used. No production engine is modified.
The experiment uses the existing ProLab runner unchanged.

## Questions and pre-run predictions

1. Can recent full-state cycle differences supply a reliable asymptotic tail bound?
   `TwoModeTail` has exact states `fast=exp(-t)` and `slow=exp(-t/1e6)` plus a
   one-second periodic observation. At cycle 8, the norm-drift ratio is about
   0.36788. Geometric extrapolation suggests a remaining tail about 0.00033546,
   yet the exact full-state distance from the periodic state is about 0.999992.
   This specifically tests a *data-estimated* ratio, not the contraction theorem
   when its hypotheses and an upper bound on contraction are established.

2. Does a frozen-time Jacobian establish stability of a periodically driven orbit?
   The nondimensional oscillator is
   `q'' + 0.1 q' + (1+h cos(2t)) q = 0.1 cos(t) + h cos(2t) sin(t)`.
   It has the exact periodic solution `q=sin(t)`, with period `2*pi`.
   Every frozen-time eigenvalue has real part -0.05 for h=0 and h=0.4.
   We also integrate the native array equation `der(Phi)=A*Phi`, Phi(0)=I.
   Independent SciPy DOP853 predicts multiplier modulus about 0.730403 for h=0
   but a largest multiplier about 1.365854 for h=0.4. Thus a tiny periodic
   closure residual is compatible with an unstable orbit. A shooting solution
   by itself does not establish attraction. The h=0 control and the exact orbit
   and determinant identity provide independent checks.

3. Can a native MSL composition support useful cross-domain investigation without
   a custom component registry or physics kernel?
   The motor combines a constant voltage bus, temperature-dependent resistor,
   inductor, rotational EMF, inertia, viscous damper, shared heat capacity,
   cooling conductor and fixed ambient. Both electrical and mechanical losses
   heat the body; temperature changes resistance and hence motion.
   Initial speed is 100 rad/s; initial current is zero and temperature is 300 K.
   We vary the bus voltage over 0,3,6,9,12 V without recompilation.
   Reference prediction: initial regeneration at 3,6,9 V, no returned energy at
   0 or 12 V; 3 V returns more energy than 6 V in this *sampled* set. This is not
   a global optimum. The voltage bus becomes a motor supply after regeneration;
   returned energy is the positive recovery integral, not negative net input
   over the complete 20-second run.

## Independent mathematical checks

Motor reference equations, derived for the declared orientations and idealizations:

```
R(T) = R0*(1+alpha*(T-Ta))
L*di/dt = Vs-R(T)*i-k*w
J*dw/dt = k*i-b*w
Cth*dT/dt = R(T)*i^2+b*w^2-G*(T-Ta)
E = L*i^2/2+J*w^2/2+Cth*(T-Ta)
dE/dt = Vs*i-G*(T-Ta)
```

The independent Python solution is not generated from flattened Modelica equations.
The alpha=0 electrical/mechanical limit is additionally checked by a matrix
exponential. Integrals from the native model are compared with the independent
ODE and an energy inventory defined from physical state variables.

## Execution and fixed experiment checks

`run.mos` loads MSL 4.1.0, exports native component definitions, flattened equations
and model-instance JSON, and builds three topologies once. `analyze.py` makes 14
short native executions: one tail, four orbit and nine motor cases. The motor's
four base variants change one requested factor at a time: tolerance, output grid
(2000 versus 2003 intervals) or integration method (DASSL versus default GBODE).
This does not assume that the integrator and output settings are perfectly decoupled.
Actual requested settings and native solver logs are saved. Runtime parameter
outputs are checked, not assumed effective merely because a command succeeded.

Before the native run, comparison thresholds are fixed as follows:
- Two-mode closed-form trajectory maximum absolute error: 1e-7.
- Orbit fundamental-matrix, exact-orbit and determinant discrepancies: 2e-6.
- Motor current, speed and temperature maximum absolute discrepancies:
  2e-5 A, 2e-5 rad/s and 2e-5 K respectively.
- Motor energy/integral discrepancies and inventory closure: 2e-4 J.
- Alpha=0 current/speed comparison: 2e-5 in their respective SI units.
- Independent current-crossing root lies in the stored native sample bracket,
  allowing 2e-5 s for numerical discrepancy; no interpolation across a discontinuity.

Each process must exit successfully, emit finite nondecreasing time data, and reach
its requested horizon. Failed evidence is retained and makes the workflow fail.
Native CSVs, run logs, mathematical exports, source copies, compiled initialization
XML, result JSON and hashes are exported; no generated binaries are archived.

## Limits

These are targeted mathematical and physical experiments, not a blinded usability
study, a general reliability certification, or a comparison against a proposed
framework. Native Linux results do not requalify the Windows PhysLab binary.
The motor is an ideal bus/EMF with lumped temperature and viscous friction, not a
validated physical device: no converter, battery limits, magnetic saturation or
spatial thermal gradients. No asymptotic claim is made for the 20-second motor state.
MSL maintenance source selection and Python package versions are recorded by the
existing runner, not fully immutable pins. Relevant installed MSL definitions are
included in the experiment outputs.
