# mizuRoute regression testing

Start with the [Quickstart](QUICKSTART.md) to run and compare the `GF_conus` example.

This document provides detailed mizuRoute regression test workflow.

Use this workflow to check whether a `route_runoff` executable reproduces approved results for a mizuRoute test case.
The baseline is the approved output from a tagged release. Run the same case with the executable you want to test,
then compare its NetCDF output with the baseline. See the [mizuRoute release tags](https://github.com/ESCOMP/mizuRoute/tags).

## 1. Overall workflow

1. Use an approved baseline for your case if one is listed in `manifests/baselines.json`. Otherwise,
   [generate a baseline simulation](#3-generate-a-baseline-simulation) from a release tag, review the validation report and logs,
   and [register the baseline](#31-register-and-select-a-baseline).
2. [Prepare a test run](#4-prepare-and-submit-a-test-run) using an already compiled executable. Select the reference with
   `--baseline`, submit the generated `job.submit`, and [compare the results](#5-compare) after the test simulation finishes.

## 2. Before you start

From `regression_testing/`, copy `mizuRoute.env.example` to `mizuRoute.env` and fill in the local settings.

- Set `PBS_ACCOUNT` to the account that should be charged for the jobs.
- Set `SOURCE` to the mizuRoute Git checkout. Keep `SOURCE=..` if you’re using the checkout that contains this directory.
- Set `RUNOFF_DIR` to the directory containing runoff datasets in subdirectories such as `maurer02/` and `clm5_spmip/`.
- Set `ANCILLARY_DIR` to the directory containing `network/`, which holds the river network topology files.
- Set `MAPPING_DIR` to a root directory containing the remapping datasets.
- Set `RUNS_DIR` to a writable location for run directories, which hold job scripts, logs, and baseline simulation outputs. If unset, it defaults to `regression_testing/runs/`.

Before preparing a test run, set `SCRATCH` in your shell to an existing writable directory. Test simulation outputs go under `$SCRATCH/mizuRoute_regression/`.

Set up the `GF_conus` example case.

```bash
tools/test_setup --case GF_conus
```

This creates symbolic links under `cases/GF_conus` that point to the input files specified in `manifests/cases.json`. If `RUNS_DIR` points to another directory, create `runs/` as a link to that directory. If `manifests/baselines.json` is missing, the test_setup creates it with an empty list of approved baselines. Rerun the test_setup script if `manifests/cases.json` and/or `mizuRoute.env` is updated. If it reports a missing dataset or a conflicting path, resolve the reported issue and rerun setup. Run tools/test_setup without --case to set up every case.

## 3. Generate a baseline simulation

A baseline is a set of approved simulation outputs from a known mizuRoute release and setups. It gives you a reference for checking
whether a later run of the same test case produces identical results. To generate a baseline output:

```bash
tools/run_tests baseline --case GF_conus --tag v3.2.0 --toolchain intel_cray-mpich
```

This example runs `GF_conus` with release `v3.2.0` from the checkout set by `SOURCE` in `mizuRoute.env`. `--toolchain` selects
the compiler and MPI libraries. `intel_cray-mpich` uses Intel Fortran and Cray MPICH and is the default. Use `--toolchain gnu_openmpi`
for GNU Fortran and Open MPI. Look up the name in [manifests/toolchains.json](manifests/toolchains.json). In this
file, the `modules` list a collection of modules for a specific toolchain. The PBS script passes the entries to `module load` in the
order listed.

Other optional arguments:

- Use `--source PATH` to build the release from a different local checkout.
- Use `--account NAME` to charge the PBS job to a different account.
- Use `--variant-setting NAME` to choose a [named control setup](#62-define-a-named-control-setup). `--variant` is an alias.
- Use `--configuration NAME` to set the MPI ranks and OpenMP threads. For example, `--configuration derecho_mpi-32` requests 32
  ranks and one thread per rank on Derecho. This is the baseline default. Find the names under `configurations` in
  [manifests/cases.json](manifests/cases.json). The settings appear in the `#PBS -l select` line of `job.submit` in run directory and in
  `manifest.json`. The configuration name is included in the default run ID.
- Add `--prepare-only` to inspect the workspace first. Repeat the command without it to submit the staged job.
- Use `--build-mode debug` for a debug build. The default is `fast` (See makefile in mizuRoute source).
- The job defaults to the `develop` queue with a 30-minute walltime. Use `--queue main` or `--walltime HH:MM:SS` to change those
  settings.

The command submits one PBS job to build and run the release. It prints the run directory and job ID on a terminal.

The run ID names the workspace under `runs/baselines/<case>/<run-id>/`. The default ID combines the case, release tag, toolchain,
MPI configuration, and mizuRoute control setup. This example uses `GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default`. A debug build adds
`_debug`. Optionally, specify run-id name with `--run-id NAME` to override the default run-id with a different name.

After the job finishes, open `baseline_validation.json` and check that its status is `PASS`. Review `logs/` before approving
the run. If the report is missing or shows `FAIL`, check the logs for details. For build and execution details, see the
`build` and `execution` entries in `manifest.json`.

### 3.1. Register and select a baseline

Once you’ve reviewed and approved the baseline, register it once by passing the baseline run directory to
`tools/register_baseline`.

```bash
tools/register_baseline runs/baselines/GF_conus/GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default
```

Registration checks for `PASS` in `baseline_validation.json` and verifies the output files against the checksums in that
json file. It records the approved run in `manifests/baselines.json`, using the run ID as the baseline ID. Keep the run directory
in place because comparisons read the output files there.

For each test run, pass the printed baseline ID to `tools/run_tests prepare` with `--baseline`. The value is the ID alone,
such as `GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default`. See the full command in
[Prepare and submit a test run](#4-prepare-and-submit-a-test-run). You can also look up an already registered baseline ID in
`manifests/baselines.json`.

## 4. Prepare and submit a test run

A test run uses the executable you want to check to simulate a case and produce outputs for comparison with an approved baseline.
From the regression root, run `prepare` to stage the inputs, write the run control file, and create `job.submit`. It prints the
directory it created.

```bash
RUN_DIR=$(tools/run_tests prepare --case GF_conus --candidate drainage-fix --run-id try-01 \
  --executable /absolute/path/to/route_runoff \
  --commit FULL_GIT_COMMIT \
  --baseline GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default)
```

Replace the executable path and commit with your own values. If you selected a different baseline, use its ID.

- `--case GF_conus` selects the case to run. `GF_conus` is the default.
- `--candidate drainage-fix` groups test runs under a label you choose for the code.
- `--run-id try-01` names one attempt within that group. Omit it to use a timestamp.
- `--executable PATH` points to the `route_runoff` executable you already compiled.
- `--commit COMMIT` identifies the revision you built. `prepare` checks its control keys using the checkout set by `SOURCE`.
  Pass `--source PATH` if you built from a different checkout.
- `--baseline ID` selects an approved reference. Use the same case and named control setup as the baseline. If the baseline
  used the default setup, omit `--variant-setting`. The resolved control files may differ by release. See
  [Control settings across releases](#63-control-settings-across-releases). Omit `--baseline` to run without a reference.

This example puts the test workspace under `runs/drainage-fix/try-01/`. Choose a new test run ID for each attempt.

Other options

- Use `--release-tag TAG` in place of `--commit` if the executable was built from a release tag.
- Use `--variant-setting NAME` to select a [named control setup](#62-define-a-named-control-setup).
- Use `--configuration NAME` to select MPI ranks and OpenMP threads from `manifests/cases.json`. The default is the selected baseline's
  configuration. For example, pass `--configuration derecho_mpi-64` to test 64 MPI ranks against a 32-rank baseline.
- Use `--toolchain NAME` to select the modules needed by your executable. `prepare` uses the baseline's toolchain if one is
  recorded and you omit this option. If you choose a different toolchain, supply an executable built with it. Use
  `--module NAME` once per module, in load order, to supply your own module list.
- Use `--account NAME` to override `PBS_ACCOUNT` from `mizuRoute.env` for this run.

Test run outputs go to `$SCRATCH/mizuRoute_regression/<candidate>/<run-id>/<case>/<configuration>/output/`. The `output/` link in
`RUN_DIR` opens that directory. The job script, logs, and reports stay in `RUN_DIR`. Set `SCRATCH` before running `prepare`.

Submit the generated script from the directory saved in `RUN_DIR`.

```bash
(cd "$RUN_DIR" && qsub job.submit)
```

`qsub` prints the PBS job ID. After the job finishes, follow the [Compare](#5-compare) instructions from `regression_testing/`.

## 5. Compare

### 5.1. Compare a finished test run

After the test run finishes, use `tools/compare_outputs` tool to compare the outputs.

```bash
tools/compare_outputs --run "$RUN_DIR"
```

The command prints a summary and saves the full report in `$RUN_DIR/comparison.json`. If all history and restart files match the baseline, the report shows `historical_comparison: PASS`.
The report can still show `overall: INCOMPLETE` because checks such as restart continuation are pending.

The command uses `ncdump` to check the expected NetCDF files and `nccmp` to compare their values, structure, and variable
attributes against the selected reference. It skips global attributes such as the Git hash. Both netcdf tools must be on `PATH`.
The report records the commands and per-file differences in `comparison.json`.

When the MPI rank counts differ, the comparison aligns history files by reach and basin ID. It writes a temporary candidate
file only when the order differs, then runs the same exact checks. Use a Python environment with `netCDF4` and NumPy, such as
Derecho's `npl-2026b`. The report lists both rank counts and the dimensions reordered for each file.

### 5.2. Read the comparison report

Open `comparison.json` in the test run directory. The `historical_comparison` field gives the result of comparing the files.

- `PASS` means all expected history and restart files matched the reference.
- `FAIL` means an expected file or mapping was missing, an approved output changed, or a comparison found a difference.
  Check `file_comparisons` for details.
- `NOT_VALIDATED` means history files matched and cross-MPI restart comparison is pending. See `history_comparison` and
  `restart_comparison` for the separate results.
- `UNCOMPARED` means the test run has no selected reference.

The `execution` and `output_validation` fields record the model exit and file checks. A zero model exit or readable NetCDF headers
give `NOT_VALIDATED` because full execution and time coverage still need to be checked. `restart_continuation` is `NOT_RUN` while
split-run restart testing is pending.

The `overall` field describes the whole regression test. It is `FAIL` if any recorded check fails. Otherwise it remains
`INCOMPLETE` in this prototype, even when `historical_comparison` is `PASS`. A command exit code of zero means the checks that ran
found no failure.

## 6. Reference and maintenance

### 6.1. Add a new case

1. Create `cases/<case-name>/` with a `settings/template.control` and the files it uses under `input/` and `ancillary_data/`.
   Use `./input/`, `./ancillary_data/`, and `./output/` so the template works from a run directory.
2. Add the case name under `cases` in [manifests/cases.json](manifests/cases.json). File paths are relative to
   `cases/<case-name>/`.

   - `control_template` points to `settings/template.control`.
   - `assets` lists the input and ancillary files to stage. If the control uses a runoff file list, include the list and
     every file it names.
   - `expected_outputs` lists the exact history and restart filenames for the template's simulation dates and output schedule.
   - `data_links` maps case assets to shared datasets. Its keys are asset paths or patterns matched against `assets`.
     Each rule names a root setting from `mizuRoute.env` and either a relative `path` or a `directory` for files with the same
     names. For example, `"input/*.nc": {"root": "RUNOFF_DIR", "directory": "clm5_spmip"}` uses the CLM5 dataset.
   - `variants` is optional and defines [named changes to the template](#62-define-a-named-control-setup).

Both `tools/run_tests prepare` and `tools/run_tests baseline` pick up the case from `cases.json`. Add new MPI/OpenMP configurations
under `configurations` in the same file. `tools/register_baseline` updates `baselines.json` when you approve a completed run.

### 6.2. Define a named control setup

A named control setup is allowed to change selected settings from a default setting. In `manifests/cases.json`, find the specific case under `cases` and add a name
under its `variants` object. Create `variants` if needed. In `control_overrides`, list only the settings you want to change and use
control keys without angle brackets.

For example, add this entry under `cases.GF_conus.variants` to test diffusive wave routing with the downstream pour point without floodplain.

```json
"variants": {
  "dw-bottom": {
    "control_overrides": {
      "route_opt": 5,
      "hw_drain_point": 2,
      "floodplain": "F"
    }
  }
}
```

Pass `--case CASE_NAME --variant-setting SETUP_NAME` to select the setup. For this example, use `--case GF_conus --variant-setting dw-bottom`. 
Use the same setup in `baseline` and `prepare` when comparing runs. The manifest records the choice in `variant`.

### 6.3. Control settings across releases

The runner writes a control file for each target release. The purpose is to preserve the simulation settings where possible.
For example, `v3.0.0` and `v3.0.1` use a fixed runoff minimum of `1e-15`, so their controls omit `<runoffMin>`. From `v3.1.0`,
the runner writes `<runoffMin> 1e-15` to preserve that behavior. `manifests/control_compatibility.json` defines this rule.
A case or named setup can request another value through `control_overrides` when the target accepts the key. The runner
stops before staging if an older release cannot express the requested value.

When a release intentionally removes a key, add it under `release_control_removals` in `manifests/control_compatibility.json`.
Set `removed_in` to the first release without the key. This hypothetical example also records why the key was removed.

```json
"release_control_removals": {
  "oldControlKey": {
    "removed_in": "v4.0.0",
    "reason": "The code now handles this setting internally."
  }
}
```

The runner omits the key from `v4.0.0` onward. For an untagged commit, it uses the source reader to see whether the documented
key is still accepted. The run manifest records the omission without assigning a value. If a case or variant still overrides
the removed key, preparation stops and asks you to remove that override. Renaming a key requires a separate translation rule.

Baseline preparation checks the keys against the tagged source. For a prebuilt candidate, provide `--release-tag vX.Y.Z` to apply
the release rules, or `--commit COMMIT` to check the actual source reader in the checkout set by `SOURCE`. Pass `--source PATH`
to check a different checkout. When the commit has a release tag, the source check records that tag. A candidate that selects
an approved reference must identify its own release or source commit.
Inspect the resolved `settings/run.control` and `control_compatibility` in `manifest.json` before submission.