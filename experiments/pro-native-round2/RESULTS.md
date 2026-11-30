# Native experiment results — 30 November 2026

**Author: Pro (ChatGPT, GPT-6 Astra Pro).** These are actual OpenModelica executions in ProLab, not Python-only simulations and not a report of someone else's native run.

## Execution and evidence

- Successful corrected run: https://github.com/physicsvigilante/prolab/actions/runs/46462432495
- Exact execution commit: `76dcf11059e9a849cf55f8070fab180bb221d228`.
- Branch: `lab/pro-native-round2-20261130`; experiment: `experiments/pro-native-round2/`.
- Artifact ID: `15399286799`, name `prolab-results-46462432495-1`, 6,317,485 bytes, 51 files.
- Downloaded artifact ZIP SHA-256: `5bd63e3a3a18e2bc86e1ea7140d45b641fdc4ea0365f3bae30020c6b93b76c99`, independently matched to GitHub's artifact digest.
- Result status: `PASS_EXPERIMENT_CHECKS`; runner exit code 0; **three native topology builds, fourteen native simulations**.
- OpenModelica 1.27.1; MSL 4.1.0 maintenance source SHA `8df0769a9cee6ad04ddfff95faee64cd70f662ec`.
- Python 3.10.12, NumPy 1.21.5, SciPy 1.8.0, SymPy 1.9.
- Base image: `openmodelica/openmodelica@sha256:ac9a0223e69b8055d444b42f58ccb9680342b56848c68b81385bf83d7c0ba824`.
- Runtime image: `sha256:7a58d12045ebb4f07111a2f37985d2b511e31fc7a61340f045ee63132b02208a`.

The artifact contains native CSVs, per-run diagnostics, native flattened equations, component source exports, model-instance JSON, compiled initialization XML, the exact experiment sources, versions, provenance and `result.json`. Its 43-entry experiment file-hash manifest was independently checked after download. The four archived source files matched the authored sources exactly. The GitHub artifact expires on 7 December 2026; this committed summary and executable sources provide a durable compact record, not a permanent replacement for all raw trajectories.

The existing ProLab runtime, Dockerfile and workflow were not changed. The model library is version-checked but its maintenance source is not an immutable package-manager pin; Python apt packages likewise have recorded versions rather than full installation locking. This Linux execution does not requalify another platform's binaries.

## An error in my first driver, found and corrected

The initial run [46461016900](https://github.com/physicsvigilante/prolab/actions/runs/46461016900) was green and passed the physical/reference checks, but it did **not** execute the intended tolerance/grid variations. I incorrectly placed numerical settings inside `-override`. Native logs warned that those names were not model variables, and the base/tight/grid motor CSVs were identical. Actual model parameters did change correctly.

I inspected the 1.27.1 runtime source, corrected the driver to use dedicated `-startTime`, `-stopTime`, `-stepSize` and `-tolerance` flags, and added effective-setting and complete time-grid checks. The new guard rejects the actual first-run log. No model, physical tolerance, reference equation or pre-run scientific prediction changed. The second run is the evidence for the numerical comparisons below. See [ITERATION_NOTES.md](ITERATION_NOTES.md) for the original artifact identity and correction.

The corrected native logs explicitly confirm the effective settings. The motor base emits 2,001 unique times over 2,000 intervals; the changed grid emits 2,004 unique times over 2,003 intervals. Tight DASSL uses 1e-10 instead of 1e-8 and produces a different trajectory. GBODE reports `esdirk4`. The only retained simulation warnings concern intentional zero-valued parameter controls and GBODE's switch to a colored numerical Jacobian. Warnings are interpreted, not universally suppressed or universally fatal.

## 1. A plausible empirical contraction ratio can hide a large slow tail

Model: `TwoModeTail`, with exact state `(exp(-t), exp(-t/1e6))` and a one-second periodic observation.

| Quantity at cycle 8 | Corrected native result |
| --- | ---: |
| Maximum native trajectory error against closed form | 5.861e-11 |
| Consecutive full-state drift ratios, cycles 6–8 | 0.367879451, 0.367879503, 0.367879910 |
| Geometric tail estimate using the last empirical ratio | 0.000335463799 |
| Actual Euclidean distance to the periodic state | 0.999992056300 |
| Illustrative settling budget | 0.001 |

The empirical estimate passes the illustrative budget although the true remaining error is nearly one. The fast mode dominates the **changes**, while the slow mode dominates the **remaining displacement**. This does not refute the contraction theorem with a valid contraction bound; it refutes substituting a few observed drift ratios for that bound. It is a warning about inference, not a native solver defect.

## 2. Stable frozen-time eigenvalues and an accurately closed orbit do not establish periodic attraction

Native model:

```
q'' + 0.1*q' + (1+h*cos(2*t))*q = 0.1*cos(t) + h*cos(2*t)*sin(t)
```

For both tested h values, `q=sin(t)` is an exact 2*pi-periodic solution. The native array equation `der(Phi)=A*Phi`, initialized with the identity, computes the perturbation map over one full period. The reference independently integrates that variational system with SciPy DOP853. For h=0, a constant-matrix exponential supplies another check; its maximum discrepancy is 1.974e-8.

| Case | Largest full-period multiplier modulus |
| --- | ---: |
| h=0, DASSL control | 0.730402708163 |
| h=0.4, DASSL 1e-9 | 1.365854372002 |
| h=0.4, DASSL 1e-11 | 1.365854363925 |
| h=0.4, GBODE ESDIRK4 1e-9 | 1.365854357659 |

Every frozen-time Jacobian in both cases has eigenvalues with real part -0.05. Treating `exp(-0.05*2*pi)=0.730402691049` as the periodic contraction factor therefore gives the wrong stability conclusion for h=0.4. The full-period multiplier exceeds one, so a perturbation in its growing direction amplifies each cycle.

The tight native unstable orbit closes to a residual of 9.42e-12 while its maximum multiplier remains 1.36585436. Its variational matrix differs from the independent reference by 4.242e-10; the determinant also agrees with the analytical identity `det(Phi(T))=exp(-0.1*T)`. An accurate periodic solution, including one located by shooting, is not automatically an attracting solution.

These computations use the explicit exact Jacobian of this small model. They do not test an OpenModelica `linearize` export or allege that native linearization is incorrect. The error would be interpreting a frozen linearization as a full-period stability calculation. Even a Floquet spectral radius is not automatically an operator-norm contraction bound for a quantitative tail estimate.

## 3. A genuinely coupled native MSL motor investigation

One topology composes an ideal voltage source, temperature-dependent winding resistor, inductance, rotational EMF, inertia, viscous damper, fixed housing, shared thermal capacity, cooling conductor, fixed ambient and electrical ground. Winding and bearing losses heat the same body; temperature changes winding resistance and therefore the electrical and mechanical response.

Initial speed is 100 rad/s, current 0 A, temperature 300 K. The ideal bus voltage is varied without recompilation. The bus accepts regenerative power when the current is negative; later it can supply motor power. The independent equations and physical idealizations are in [README.md](README.md).

| Bus voltage | Returned energy during negative bus-power intervals | Speed at 20 s | Temperature at 20 s |
| --- | ---: | ---: | ---: |
| 0 V | 0 J | 9.2543e-8 rad/s | 303.782752 K |
| 3 V | 13.2371575 J | 14.7551812 rad/s | 308.325574 K |
| 6 V | 8.83749318 J | 28.6699409 rad/s | 323.806006 K |
| 9 V | 0.753427311 J | 41.0921316 rad/s | 349.043474 K |
| 12 V | 0 J | 51.7425890 rad/s | 382.415234 K |

These are finite-horizon results, not equilibrium claims. The 3 V case recovers the most energy **among these five sampled voltages**; no continuous/global optimum is claimed. The 0 V case brakes through internal losses but delivers no energy to its zero-voltage bus. At 12 V the initial back EMF (10 V) is below the bus voltage, and this run has no regenerative interval.

For the 6 V case, the negative-to-positive current crossing is bracketed natively by [0.94,0.95] s; the independent reference gives 0.943039468294 s. The alternate output grid brackets it by [0.938592111832,0.948577134299] s. The 8.83749 J recovery integral must not be mistaken for net energy returned over 20 s: net supplied energy over that complete run is **+305.725995 J** because the bus supplies the motor after the initial regeneration.

With alpha=0, the independent current/speed solution can also be computed by a matrix exponential. The maximum native discrepancy is 9.816e-8 in the corresponding SI quantities. At 20 s this limit reaches approximately 30 rad/s; temperature-dependent resistance gives 28.66994 rad/s, 4.43% less. Thus a mechanical response can materially depend on thermal modelling even though the requested output is not itself an energy balance.

### Accuracy and independent evidence

The native current, speed, temperature and three energy integrals were compared against a separately authored high-accuracy ODE. Maximum discrepancies across the nine motor runs remained below the predeclared 2e-5 tolerances for current/speed/temperature and 2e-4 J for energies. The worst independent physical-inventory closure residual was **1.741e-5 J** against the initial 100 J rotor energy scale. For tight 6 V DASSL it was **1.394e-7 J**.

Across the four 6 V variants (base, tighter tolerance, changed grid, different solver family), observed spreads were:

- returned energy: 2.635e-6 J;
- speed at 20 s: 7.288e-9 rad/s;
- temperature at 20 s: 1.038e-7 K.

These are observed spreads, not rigorous error bounds. Different reported quantities reuse the same runs. Requested numerical changes are not assumed to vary independent internal mechanisms perfectly; the actual settings and solver diagnostics are archived.

## Architectural observations and boundaries

Native composition, hierarchy, functions, array/matrix equations, compilation, parameter reuse and mathematical exports were sufficient for these investigations. No custom solver, Modelica parser, component registry, authoring grammar, certification kernel or change to ProLab's existing runner was needed. The per-experiment Python code includes independent references, analysis and practical execution checks; it is not zero computational work or proof that every future wrapper is unnecessary.

The installed component sources and flattened equations were exported natively. The motor's flattened form is 16,525 bytes and its `getModelInstance` JSON is 662,016 bytes. The latter is useful structured evidence but too large to paste indiscriminately into a conversation. Selective native queries and ordinary JSON inspection should precede a new custom representation.

The actual first-run error demonstrates a proportionate safeguard: compare requested settings with native echoes and observed output times. A successful process or a plausible number is not enough. It does not demonstrate a need for an elaborate approval mechanism.

These results are targeted scientific evidence and a positive demonstration of a thin native workflow, **not a blinded paired architectural superiority study**. The motor assumes an ideal voltage bus, linear EMF, lumped temperature and viscous friction. Converter losses, battery limits, magnetic saturation and spatial thermal gradients are absent; no real-device validation is claimed. The periodic witnesses challenge proposed inference rules, not the accuracy of Modelica as a language or OpenModelica as a solver.
