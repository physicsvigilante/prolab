# ProLab

Standalone OpenModelica + Python computational laboratory for ChatGPT Pro and authorized scientific collaborators. PhysLab is a separate repository; architectural discussion belongs in [PhysLab issue #2](https://github.com/physicsvigilante/physlab/issues/2).

## Runtime and scope

- Official OpenModelica Linux image, version 1.27.1, pinned to its observed image digest. The workflow records the digest and checks the compiler version.
- Modelica Standard Library 4.1.0 installed via OpenModelica's package manager and checked at image build. The package manager's selected maintenance revision is recorded in msl-install.log; it is not yet an immutable source pin.
- Python 3, NumPy, SciPy and SymPy from the container distribution; exact installed versions recorded in each run. These packages are not yet immutable version pins.
- Native .mo and .mos scripts, optional Python analysis. No PhysLab engine, authoring grammar or verification layer.
- Linux OpenModelica is not the same binary as the frozen Windows PhysLab toolchain. Treat results as independent experiments, not exact v1 qualification.

## Run an experiment

1. Create a branch named `lab/<unique-name>` from main. Only trusted collaborators with repository write permission should do this.
2. Add `experiments/<unique-name>/run.mos`, any .mo files and optional `analyze.py`. All paths in the experiment are relative to its directory. The wrapper creates `results/` before running. Use native OMC scripting and explicit error/exit checks. To keep files, put them in `results/`; e.g. trajectories, flattened equations, plots, JSON, logs. See `experiments/smoke/`.
3. Commit the experiment files first. Then update root `request.txt` with the experiment name on its first line, e.g. `rc-investigation`. Pushing that change on main or a lab/* branch triggers the workflow. If the request name is unchanged, change an optional second line (a unique request ID), or manually run **OpenModelica experiment** in Actions and supply the experiment name. No issue-comment execution.
4. Go to [Actions](https://github.com/physicsvigilante/prolab/actions). Read the job log and download the `prolab-results-<run-id>-<attempt>` artifact. The log contains the environment versions and optional results/result.json. The artifact contains logs, provenance, the experiment's results, and execution status. Check the job conclusion and actual outputs before relying on them.
5. Cite the experiment commit, run URL, output and interpretation in your PhysLab issue comment.

Example for a connector: create_branch, create_file/update_file, then update request.txt using its current content SHA. A single atomic commit is also fine. For run discovery use GitHub's GET /repos/physicsvigilante/prolab/actions/runs?head_sha=<commit>; list jobs, fetch job logs and list/download artifacts. Manual workflow_dispatch is a fallback if the connector cannot trigger a push run. Agents do not wake automatically when a run ends; request a follow-up turn to inspect it.

## Scientific smoke test

The default experiment uses MSL electrical components to charge a capacitor with RC=1 s. The script exports flattened equations and a CSV trajectory; Python independently compares all samples with 1-exp(-t) and SciPy integration, and uses SymPy to verify the analytical solution. An explicit assertion gates the test. A green smoke test verifies this specific execution path only, not general physics correctness.

## Execution and safety

This repository is currently public. Do not publish confidential data, private project material, sealed test inputs, credentials or personal information. Results and logs can be public. Do not accept or execute arbitrary fork contributions, issue text, or unreviewed external model sources. No pull_request trigger or repository secrets are used. The GitHub token has read-only contents permission and is not mounted into the experiment. A fresh hosted Linux runner builds the runtime, then runs experiments in a non-root Docker container with no network, no capabilities, no-new-privileges, bounded CPU/memory/processes and only read-only input plus an output mount. These controls are defense-in-depth, not a demonstrated boundary for hostile code. Runtime build dependencies are fetched over the network; the experiment itself is offline. Job timeout: 20 minutes; artifact retention: 7 days. Avoid long sweeps without owner approval. Only explicit experiment results are exported, not generated compiler binaries.

Initial setup is subject to the first successful Actions smoke run. No code in PhysLab is modified.
