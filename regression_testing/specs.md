*mizuRoute regression test*

The goal of regression test is to test the mizuRoute code changes generate the identical results as baseline.
Each case test different aspects of mizuRoute setting.
All cases are required to test with different tasks uses and restart test. 

**cases to be tested**
- HDMA_global (testing all the routing methods with floodplain on)
- HDMA_lake_global (testing diffusive wave routing)
- MERIT_basin_global (testing flow accumulation and diffusive wave routing)
- NHDPlus_conus (testing flow accumulation and diffusive wave routing)
- GF_conus (flow accumulation and diffusive wave routing)

Directory structure in case:
```
cases/<case_name>/
├── settings/          # selected control templates
├── ancillary_data/    # topology, mapping, parameters
├── input/             # forcing links and runoff file lists
└── README.md          # source, purpose, dependencies
```

**regression_testing directory structure**

```
regression_testing/
├── cases/
│   ├── GF_conus/
│   ├── HDMA_global/
│   ├── HDMA_lake_global/
│   ├── MERIT_basin_global/
│   └── NHDPlus_conus/
│
├── runs/
│   ├── baselines/
│   │   └── <case>/
│   │       └── <run-id>/
│   └── <code-commit-or-test-name>/
│       └── <run-id>/
│           └── <case>/<configuration>/
│
├── manifests/
│   ├── cases.json
│   ├── baselines.json
│   ├── toolchains.json
│   └── control_compatibility.json
│
└── tools/
    ├── run_tests
    ├── compare_outputs
    └── register_baseline
```

- cases/: input data, topology, control templates, and parameter files for each cases.
- runs/: test runs and baseline workspaces. Keep approved baseline workspaces in place for comparisons.
- tools/: common execution and comparison scripts.

**Approved baselines**

`manifests/baselines.json` records approved baseline IDs, their run setup, output paths, and checksums. After reviewing a
completed release run, use `tools/register_baseline RUN_DIRECTORY` to add it to the catalog. Its original run directory
retains the resolved control, run inputs, job script, executable checksum, logs, and outputs.

Keep the released tag and exact commit separate from the toolchain profile and
parallel configuration. A toolchain names the compiler, MPI implementation,
versioned modules, and launcher. Record the full profile at preparation time
and the actual loaded modules, compiler and MPI versions, and build command
after compilation. A release can have multiple baselines for a case and
variant, one for each toolchain and parallel configuration being tested.
Candidates normally use the reference profile and may explicitly select a
different one. Keep both profiles in the comparison report and apply the
same exact comparison rules.

***Baseline policy***
Released tags and development code should be handled differently:

- Only results from released tags are eligible for approved permanent baselines; approval is not automatic.
- Development commits produce candidate runs, not a new baseline.
- New baselines require explicit user approval and registration. Changes to an established reference require a documented reason.
- Approved baselines are immutable. Register a replacement separately and preserve the previous reference.
- Test runs must never automatically create or replace approved baselines.
- Historical outputs lacking sufficient provenance remain unverified references.

**Run code-change tests separately**

```
runs/
└── commit-a1b2c3d/
    └── run-20261110-001/
        └── GF_conus/
            └── intel_derecho_mpi-32/
                ├── output/  # symlink to the test output directory on scratch
                ├── logs/
                └── comparison.json
```

The testing sequence becomes:

1. Explicitly select an approved reference baseline by release tag, case, and execution configuration. Record its identity separately from the candidate code being tested.
2. Run the modified code in a clean candidate directory.
3. Require successful exit and valid expected outputs.
4. Compare candidate NetCDF structure and values with the baseline.
5. Test restart continuation.
6. Save execution, historical data/metadata comparison, restart-continuation, and overall results, including failure details.
7. Retain candidate outputs for FAIL and UNCOMPARED results, or specifically requested experiments. Outputs from PASS runs may be deleted; always retain manifests, logs, and comparison reports.

**Definitions**
- Execution success: require successful scheduler completion, zero model exit status, arrival at the expected simulation end time, and readable history/restart files with expected variables and time coverage. Preserve model exit status through cleanup commands.

- Historical comparison: require every expected history and restart file to pass nccmp -dsf, without tolerances. NaNs compare equal only when present at corresponding positions in both files. A NaN opposite a non-NaN value fails comparison. If no compatible approved baseline exists, report historical comparison as UNCOMPARED. Report execution and restart-continuation results independently. An uncompared test must not count as a regression pass.

- Metadata checks use `nccmp -mf` to compare variable names and types, dimensions, and variable attributes such as units,
  calendar, fill or missing values, and packing attributes. Global attributes, compression, chunking, and storage encoding
  are excluded.

- Ordering: Require matching time. When MPI rank counts differ, align candidate history files to baseline order using
  `reachID` for segments and `basinID` for HRUs. Require unique IDs and identical ID sets before alignment. Apply each
  permutation to every variable using its dimension and write only the temporary candidate copy. Compare values without
  tolerances after alignment. Cross-MPI restart comparison remains unvalidated until a reliable HRU mapping is available.

- Restart continuation: compare a continuous run with a split run resumed from its saved state, using identical inputs and execution configuration. Compare history over the resumed interval and the final restart state; document each case’s split time and output-boundary handling. Restart-continuation comparisons use the same exact-data, metadata, and NaN rules as historical comparisons.

- Baselines: explicitly select the reference release and configuration. Include case/input, control, parameter, build, and environment fingerprints. Historical outputs lacking provenance remain unverified references.

- Retention: Give each execution a unique run ID. Always retain manifests, logs, and comparison reports; successful large outputs may be deleted after comparison.

- overall result: A test passes only when execution, historical data/metadata comparison, and restart continuation all pass. Any failure makes the overall result FAIL. If historical comparison is UNCOMPARED and the other checks pass, the overall result remains UNCOMPARED.
