# GF_conus regression case assets

- `settings/template.control`: the reusable GF_conus control template.
- `ancillary_data/`: topology, mapping, and parameter assets.
- `input/`: forcing data, runoff file lists, and supporting input files.

## External dependencies

The following links were checked at import time. External data remain dependent
on the listed locations; resolved links do not imply validated scientific inputs.

| Link | Target | Status at import |
| --- | --- | --- |
| `ancillary_data/GF` | `/glade/campaign/ral/hap/mizukami/proj/mizuRoute_data/network/GF` | Resolved |
| `ancillary_data/ntopo_GF_conus.nc` | `/glade/campaign/ral/hap/mizukami/proj/mizuRoute_data/network/GF/ntopo_GF_conus.nc` | Resolved |
| `ancillary_data/spatialweights_usbr12km_nhru_conus_mod.nc` | `/glade/work/mizukami/py_mapping/geospatial_fabric/mapping/spatialweights_usbr12km_nhru_conus_mod.nc` | Resolved |
| `input/param.nml.default` | `../ancillary_data/param.nml.default` | Resolved |

## Execution status

`settings/template.control` provides valid default values based on the former
`v3.1.1.control`: a 1950 cold-start simulation using routing option 5, daily history
records, monthly history/restart files, and relative input/output directories.
The simulation name is `GF_conus`, independent of the executable version.

For each test, copy the template into its isolated run directory as
`runs/<commit>/<run-id>/GF_conus/<configuration>/settings/run.control`.
Adjust that run copy for test-specific dates, restart settings, and routing
options. Continuous and split-run stages each require their own resolved control
copy and workspace. Start the executable from the corresponding run workspace
so `./input/`, `./ancillary_data/`, and `./output/` resolve there. Keep the case
template unchanged during execution.

The five historical controls were removed from this case only after confirming
identical backups in the legacy source's `settings/` directory.
Compatibility with the selected executable has not yet been validated. Expected
outputs, execution configurations, and restart-continuation settings remain to
be defined before running tests.

Historical outputs, logs, timing results, job scripts, executable links, and other
top-level legacy files were excluded. No `output/` or `log/` directory was imported.
