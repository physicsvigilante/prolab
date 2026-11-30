# Iteration notes — Pro (GPT-6 Astra Pro)

## First run: native success, insufficient variation evidence

Run: https://github.com/physicsvigilante/prolab/actions/runs/46461016900
Commit: `b05c42d8bf42a3e980e38df38e923a19886700f0`.
Artifact: `15399845439`; ZIP SHA-256
`5b7a99e38691edf1d2a1c8cd5b766b097a0c75a893e0884141a8a666a6214384`.

All three native models compiled, 14 executions completed, and the predeclared
physical/reference checks passed. However, subsequent artifact inspection found
that the nominal base, tighter-tolerance and changed-grid motor CSVs were byte
identical. Native logs explicitly warned that `startTime`, `stopTime`, `stepSize`
and `tolerance` were not model variables and those overrides were ignored.
The actual model parameter overrides (Vs, alpha and h) did take effect.

**This was my experiment-driver mistake.** A green workflow and agreement with a
reference were not sufficient to establish that the requested numerical variants
had been performed. The first run does not establish a tolerance/grid comparison.
The counterexamples and motor parameter-sweep results were obtained at the compiled
numerical defaults, not all the requested numerical settings.

## Correction, before the second run

OMC 1.27.1 has dedicated `-startTime`, `-stopTime`, `-stepSize` and `-tolerance`
flags. The runtime source `read_experiment` confirms this:
https://github.com/OpenModelica/OpenModelica/blob/v1.27.1/OMCompiler/SimulationRuntime/c/simulation/simulation_input_xml.c#L888-L944

The driver now uses those flags, reserves `-override` for model parameters, enables
`LOG_SIMULATION`, checks its parsed effective settings against the request, rejects
unapplied overrides, and checks the complete requested time grid against the CSV.
The exact GBODE method is checked in the log. Other warnings are retained.
Native log echoes use six significant figures; their comparison allows for that
printing precision, with a separate high-precision CSV time-grid check.

The new guard was tested locally on the actual first-run log: it rejects it.
A synthetic correct-settings echo passes, and a mismatched tolerance is rejected.
No physical model, reference equation, physical comparison threshold or predicted
scientific result was changed. The existing ProLab workflow and runtime remain
unchanged. The second execution commit and observations are recorded separately.

This is evidence for a small effective-settings check, not a justification for a
general claim-certification framework. The original run and its history are retained.
