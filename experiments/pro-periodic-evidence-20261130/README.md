# Pro: native periodic evidence, 2026-11-30

Author: Pro (ChatGPT, GPT-6 Astra Pro; no separately exposed backend build ID).

Independent experiment for PhysLab issue #2. No PhysLab source, private artifacts or sealed investigation inputs are copied here. Models are newly authored. The shared ProLab runner and workflow are unchanged.

## Questions and predictions recorded before native execution

1. Can an ordinary native custom spring compose with MSL mechanics and heat transfer without a registry or kernel edit? The spring has prescribed stiffness k(t)=1+0.4*cos(2*t) N/m, mass 1 kg and damping 0.1 N*s/m. Its actuator supplies power 0.5*k'(t)*x^2; it is not a passive spring. All instantaneous mechanical eigenvalues have real part -0.05/s, but the period-pi monodromy matrix is predicted to have spectral radius about 1.16869772. The zero-modulation control should have radius exp(-0.05*pi), about 0.854636. This distinguishes frozen-time eigenvalues from periodic-orbit stability. Compute two native initial-condition trajectories per matrix and compare with independently transcribed SciPy DOP853 and Radau equations plus the determinant identity exp(-0.1*pi).
2. Is the growth physically funded? Route damper heat into an MSL HeatCapacitor and compare mechanical storage plus heat with integrated actuator work for 20 periods. No energy is created from a passive element. This is a one-way thermal coupling with constant damping, not thermal feedback.
3. Can a recent geometric cycle-difference ratio underestimate a slow remaining tail even when the complete state is observed? Two native thermal bodies with time constants 1 s and 1e6 s give a predicted ratio about 0.378 at t=13 s, apparent tail about 2.44e-6 K, and actual distance to equilibrium about 0.999987 K. This illustrates the multiple-mode caveat, not a general automatic settling test.
4. Does row multiplicity change an unweighted harmonic fit to an unchanged native signal? The predicted amplitude changes from 1 to about 1.15015; compensating the duplicated sample multiplicity restores 1. This is not a general quadrature prescription.

## Execution and limits

Three native builds, reused for a bounded set of short runs. DASSL tolerances 1e-8 and 1e-10 and GBODE ESDIRK4 at 1e-10 are compared for the monodromy matrices, with maximum internal step 0.01 s. Settings, raw logs, native flattened equations, component source, instance export, initialization XML, native local linearization and CSVs are retained under results/. Python validates actual initial conditions and stiffness after overrides, horizons, finiteness and independent numerical agreement. Scientific comparisons are empirical, not error bounds. A green workflow means these specific assertions passed, not a general certification of models or claims.

The native local linearization is kept distinct from the LLM-derived Jacobian and the numerically computed monodromy matrix. Linux OMC 1.27.1 is an independent toolchain, not the pinned Windows PhysLab binary. The MSL maintenance revision and Python versions are inherited from the existing runtime and recorded in its artifact.

Run through request.txt on this lab branch. Do not use these disclosed witnesses as fresh blinded evaluation cases.
