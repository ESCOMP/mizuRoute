# mizuRoute regression testing

The regression testing tools help mizuRoute developers check whether code changes alter simulation results. A test case
defines the inputs and settings for a simulation. A baseline contains approved outputs for that case from a tagged release.
The tools compare the NetCDF outputs from the `route_runoff` executable you are testing with the baseline.

To run a regression test, start with the [Quickstart](QUICKSTART.md). It shows how to run the `GF_conus` case and compare
its outputs. See the [mizuRoute release tags](https://github.com/ESCOMP/mizuRoute/tags) for available releases.

If you are learning how to run mizuRoute and explore its outputs, start with the Cameo basin testCase in the
[User's Guide example setups](https://mizuroute.readthedocs.io/en/main/users_guide/testCase.html).

## 1. Overall workflow

1. Use an approved baseline for your case if one is listed in `manifests/baselines.json`. Otherwise,
   [generate a baseline simulation](#3-generate-a-baseline-simulation) from a release tag, review the validation report and logs,
   and [register the baseline](#31-register-and-select-a-baseline).
2. [Prepare a test run](#4-prepare-and-submit-a-test-run) using an already compiled executable. Select the reference with
   `--baseline`, submit the generated `job.submit`, and [compare the results](#5-compare) after the test simulation finishes.

## 2. Before you start

Work from `regression_testing/`. If you do not have a `mizuRoute.env` file, copy `mizuRoute.env.example` to `mizuRoute.env`.
Edit `mizuRoute.env` for your environment.

- Set `PBS_ACCOUNT` to the account that the Portable Batch System (PBS) job scheduler should charge for the jobs.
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

`tools/test_setup` creates symbolic links under `cases/GF_conus/` to the shared input files specified in `manifests/cases.json`.
If `RUNS_DIR` points to another directory, the command creates `runs/` as a symbolic link to that directory.
If `manifests/baselines.json` is missing, the command creates an empty baseline catalog at that path.

Rerun setup after you change the case's input paths in `manifests/cases.json` or the dataset paths in `mizuRoute.env`.
If setup reports a missing dataset or a conflicting path, resolve the issue and rerun it. Run `tools/test_setup` without
`--case` to set up every case.

## 3. Generate a baseline simulation

If you need a new baseline, make sure the checkout specified by `SOURCE` contains the release tag. Its `libraries/parallelio`
checkout must also contain the ParallelIO tag required by that release.

The following command submits one PBS job to build mizuRoute `v3.2.0` and run `GF_conus`. It prints the run directory and
PBS job ID. Use the run directory to find the validation report and later register the baseline.

```bash
tools/run_tests baseline --case GF_conus --tag v3.2.0 --toolchain intel_cray-mpich
```

Optional arguments include the following.

- Use `--toolchain NAME` to select a compiler and a Message Passing Interface (MPI) library. The default,
  `intel_cray-mpich`, uses Intel Fortran and Cray MPICH. Use `gnu_openmpi` for GNU Fortran and Open MPI.
  The `modules` entries in [manifests/toolchains.json](manifests/toolchains.json) specify which modules PBS loads and in what order.
- Use `--source PATH` to build the release from a different local checkout.
- Use `--account NAME` to charge the PBS job to a different account.
- Use `--variant-setting NAME` to choose a [named control setup](#62-define-a-named-control-setup). `--variant` is an alias.
- Use `--configuration NAME` to set the MPI ranks and OpenMP threads. For example, `--configuration derecho_mpi-32` requests 32
  ranks and one thread per rank on Derecho. This is the baseline default. Find the names under `configurations` in
  [manifests/cases.json](manifests/cases.json). The settings appear in the `#PBS -l select` line of `job.submit` in the run directory and in
  `manifest.json`. The configuration name is included in the default run ID.
- Add `--prepare-only` to inspect the workspace first. Repeat the command without it to submit the staged job.
- Use `--build-mode debug` for a debug build. The mizuRoute makefile defines both build modes. The default is `fast`.
- The job defaults to the `develop` queue with a 30-minute walltime. Use `--queue main` or `--walltime HH:MM:SS` to change those
  settings.

The baseline run directory is `runs/baselines/<case>/<run-id>/`. The default <run_id> name includes the case, release tag, toolchain,
parallel configuration, and control setup. This example uses `GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default`.
A debug build adds `_debug` to the default ID. Use `--run-id NAME` to choose a different ID.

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
From `regression_testing/`, run `tools/run_tests prepare` to stage the inputs, write the run control file, and create
`job.submit`. The example saves the directory printed by `prepare` in `RUN_DIR`.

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

After the test run finishes, make sure `ncdump` and `nccmp` are on `PATH`. Run the comparison from `regression_testing/`.

```bash
tools/compare_outputs --run "$RUN_DIR"
```

The command prints a summary and saves the full report in `$RUN_DIR/comparison.json`. In this example, both runs use the
same MPI rank count. Look for `historical_comparison: PASS` to confirm that all expected history and restart files matched
the baseline.

The command uses `ncdump` to validate the test run's NetCDF files. It uses `nccmp` to compare data values, file structure, and
variable attributes with the baseline. The comparison excludes global attributes such as the Git hash.

When the MPI rank counts differ, the command aligns history files by reach and basin ID. It writes a temporary copy of the test
output only when the order differs, then applies the same exact comparison. For this comparison, use a Python environment
with `netCDF4` and NumPy, such as Derecho's `npl-2026b`. The report lists both rank counts and the dimensions reordered for each file.

### 5.2. Read the comparison report

The `historical_comparison` field summarizes the comparison of history and restart files with the baseline.

- `PASS` means all expected history and restart files matched the baseline.
- `FAIL` means an expected file or filename mapping was missing, an approved baseline file changed, a file differed, or a check
  could not finish.
- `NOT_VALIDATED` means the history files matched in a comparison across different MPI rank counts. Restart comparison across
  different rank counts is pending. See `history_comparison` and `restart_comparison` for the separate results.
- `UNCOMPARED` means you ran the test without selecting a baseline.

For file-level results, see `file_comparisons`. The data and metadata checks run separately for each file. Each stops at its
first mismatch, so the diagnostic shows one example of a difference. A passing check covers the entire file. The report
records each command, its result, and up to 4 KiB from each output stream. It marks truncated diagnostics and distinguishes
a mismatch from a comparator error.

The report also records the following checks.

- **`execution`** checks whether the model completed as expected. It reports `PASS` when the model and its PBS job both exit with
  code zero and the model log confirms the configured end time. Either a nonzero exit code or a final logged timestep different
  from `<sim_end>` gives `FAIL`. Missing evidence, such as an expired PBS job record or a missing final timestep, gives
  `NOT_VALIDATED`. See `execution_validation` for exit codes, times, and the reason for the result. The report retains the finished
  PBS job status for later comparisons of the same run.
- **`output_validation`** reports `PASS` when the test run produced every expected NetCDF file with the required variables
  and timestamps. The current cases expect daily history records in each monthly file and one timestamp per restart file.
  This check runs independently of the comparison with the baseline. See `output_errors` if a file fails validation.
- **`restart_continuation`** would check whether resuming from a saved restart reproduces the corresponding part of a
  continuous run. This check is pending and currently reports `NOT_RUN`.

The `overall` field is `FAIL` if any recorded check fails. Otherwise, it remains `INCOMPLETE` while restart continuation is pending,
even when the file comparison passes. A zero exit code from `tools/compare_outputs` means the checks that ran found no failure.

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

A named control setup changes selected settings from the case's default control template. In `manifests/cases.json`, find
the case under `cases` and add an entry to its `variants` object. Create the object if needed. In `control_overrides`, list the
settings you want to change. Write each control key without angle brackets.

For example, add `dw-bottom` alongside the existing `dw-top` entry to test diffusive wave routing with the downstream pour
point and floodplain disabled. After the change, the `cases.GF_conus.variants` object contains both entries.

```json
{
  "dw-top": {
    "control_overrides": {
      "route_opt": 5,
      "hw_drain_point": 1,
      "floodplain": "F"
    }
  },
  "dw-bottom": {
    "control_overrides": {
      "route_opt": 5,
      "hw_drain_point": 2,
      "floodplain": "F"
    }
  }
}
```

Use `--case GF_conus --variant-setting dw-bottom` to select this setup. Use the same setup in `baseline` and `prepare` when
comparing runs. The run manifest records the selected setup in `variant`.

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

The runner omits the key from `v4.0.0` onward. For an untagged commit, it checks whether the code that reads the
control file still accepts the key. The run manifest records the omission without assigning a value. If a case or variant still overrides
the removed key, preparation stops and asks you to remove that override. Renaming a key requires a separate translation rule.

Baseline preparation checks the keys against the tagged source. For a prebuilt candidate, provide `--release-tag vX.Y.Z` to apply
the release rules, or `--commit COMMIT` to check the code that reads the control file in the checkout set by `SOURCE`. Pass `--source PATH`
to check a different checkout. When the commit has a release tag, the source check records that tag. A candidate that selects
an approved reference must identify its own release or source commit.
Inspect the resolved `settings/run.control` and `control_compatibility` in `manifest.json` before submission.
