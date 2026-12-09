# mizuRoute regression testing quickstart

Run the `GF_conus` case on Derecho and compare a compiled `route_runoff` executable with an approved baseline.

## 1. Set up the case

From the root of the mizuRoute checkout, enter `regression_testing/`. Create `mizuRoute.env` if needed.

```bash
cd regression_testing
test -e mizuRoute.env || cp mizuRoute.env.example mizuRoute.env
```

In `mizuRoute.env`, set `PBS_ACCOUNT`, `RUNOFF_DIR`, `ANCILLARY_DIR`, and `MAPPING_DIR`. Leave `SOURCE=..` if you are
using the parent checkout. Set `RUNS_DIR` if you want the run directories stored elsewhere. Before preparing the test run,
set `SCRATCH` in your shell to an existing writable scratch directory.

```bash
tools/test_setup --case GF_conus
```

## 2. Select a baseline

If `manifests/baselines.json` lists an approved `GF_conus` baseline for the default control setup, use its ID in step 3.

If you need to generate one, the following command submits a PBS job. The local checkout must contain the release tag
and the ParallelIO tag that release requires.

```bash
tools/run_tests baseline --case GF_conus --tag v3.2.0 --toolchain intel_cray-mpich
```

After the job finishes, check for `PASS` in `baseline_validation.json` and review `logs/` in the run directory. To register
the baseline, pass the run directory printed by the preceding command. With the example defaults, use the following command.

```bash
tools/register_baseline runs/baselines/GF_conus/GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default
```

Registration prints the baseline ID for step 3.

## 3. Prepare and submit the test run

Replace the executable path and Git commit with those of your build. Set `BASELINE_ID` to the ID you selected in step 2
and choose a new `--run-id` for each attempt.

```bash
BASELINE_ID=GF_conus_v3.2.0_intel_cray-mpich_derecho_mpi-32_default
RUN_DIR=$(tools/run_tests prepare --case GF_conus --candidate my-build --run-id try-01 \
  --executable /absolute/path/to/route_runoff \
  --commit FULL_GIT_COMMIT --baseline "$BASELINE_ID")
```

After preparation succeeds, submit the job.

```bash
(cd "$RUN_DIR" && qsub job.submit)
```

## 4. Compare the outputs

After the test job finishes, make sure `ncdump` and `nccmp` are on `PATH`. From `regression_testing/`, run the comparison
in the same shell where you set `RUN_DIR`.

```bash
tools/compare_outputs --run "$RUN_DIR"
```

In this example, the test uses the baseline's MPI rank count. In `$RUN_DIR/comparison.json`,
`historical_comparison: PASS` means the expected history and restart files matched. The report can still show
`overall: INCOMPLETE` because some checks, including restart continuation, are pending.

See the [full regression testing guide](README.md) for configuration options and detailed workflow.
