# mizuRoute regression test design

This document records the test coverage, baseline policy, and requirements for a full regression pass. For commands and
current workflow behavior, see the [quickstart](QUICKSTART.md) and [README](README.md).

## Case coverage

| Case | Routing coverage |
| --- | --- |
| `HDMA_global` | All routing methods with floodplain enabled |
| `HDMA_lake_global` | Diffusive wave routing |
| `MERIT_basin_global` | Flow accumulation and diffusive wave routing |
| `NHDPlus_conus` | Flow accumulation and diffusive wave routing |
| `GF_conus` | Flow accumulation and diffusive wave routing |

Each case must exercise multiple MPI rank counts and restart continuation. Document the purpose, data sources, and
dependencies for each case.

## Baseline policy and provenance

- Only runs from release tags are eligible for approved baselines. Approval and registration are explicit. Development
  commits produce candidate or test runs in separate workspaces, which are compared with baselines.
- Approved baselines are immutable. Document the reason for replacing a baseline, register the replacement separately, and
  preserve the previous reference. Test runs must never modify the baseline catalog.
- Keep the release tag and exact commit separate from the case, control setup, toolchain, and parallel configuration. A
  release can have separate baselines for different combinations of these settings.
- Retain the resolved control, inputs and their fingerprints, job script, executable checksum, logs, and outputs for approved
  runs. Record the planned toolchain profile and the actual loaded modules, compiler and MPI versions, and build command.
- Record baseline and test identities and toolchains separately in the comparison report. Apply the same comparison rules
  when the toolchains differ. Historical outputs with insufficient provenance remain unverified references.

## Comparison requirements

- Compare all expected history and restart files exactly, without numerical tolerances. The data check uses `nccmp -dsfN`.
  NaNs at matching positions count as equal. A NaN opposite a non-NaN value fails the comparison.
- The metadata check uses `nccmp -mf`. Compare variable names and types, dimensions, and variable attributes such as units,
  calendar, fill or missing values, and packing attributes. Exclude global attributes, compression, chunking, and storage encoding.
- Require matching times. Before reordering history output from a different MPI rank count, require unique IDs and identical
  ID sets for `reachID` and `basinID`. Apply each permutation to every variable that uses the dimension. Cross-MPI restart
  comparison requires a reliable HRU mapping and remains pending.

## Requirements for a full regression pass

- **Execution and output validation.** Require successful scheduler completion, a zero model exit status, the expected
  simulation end time, and readable history and restart files with the expected variables and time coverage. Preserve the model
  exit status through cleanup. Full candidate execution and output validation is pending.
- **Restart continuation.** Compare a continuous run with a run resumed from a saved restart using identical inputs and
  execution configuration. Compare history over the resumed interval and the final restart state using the same data, metadata,
  and NaN rules. Document each case's split time and output-boundary handling. This check is pending.
- **Overall result.** A full pass requires successful execution and output validation, file comparison against an approved
  baseline, and restart continuation. Record the checks separately with failure details. Any failed check makes the overall
  result `FAIL`. If the comparison is `UNCOMPARED` and all other checks pass, the overall result is `UNCOMPARED`.

## Directory layout

```text
regression_testing/
├── cases/<case>/{settings,ancillary_data,input}/
├── manifests/
├── tools/
│   ├── test_setup
│   ├── run_tests
│   ├── register_baseline
│   └── compare_outputs
└── runs/
    ├── baselines/<case>/<run-id>/
    └── <candidate>/<run-id>/<case>/<configuration>/
```

`runs/` can point to external storage. A test run's `output/` links to its output directory on scratch.
