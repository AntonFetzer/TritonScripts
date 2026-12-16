# Uppsala proton-log analysis: code

Streaming parser and Slurm workflow for the IBA data-recorder logs of the Skandion clinic from 27 and 28 June 2025. The code turns 14.4 GiB of recorder CSVs into delivered protons, fluence histories and beam maps for the RadEx and CRDS irradiations.

This file describes the code and its method. The data, the results and the checks of the fluence chain are in the README of the data folder, `/scratch/work/fetzera1/Radiation Testing/2025-06 Proton/Uppsala Accelerator Logs/README.md`. Inputs, caches, logs and results stay there.

## Modules

| File | Purpose |
|---|---|
| `uppsala_analysis.py` | Inventory, parsing of the records, calibration, reduction |
| `radex_isocentre_outputs.py` | Beam maps of the RadEx irradiations at the isocentre and the fluence at each RadFET |
| `crds_isocentre_outputs.py` | Estimated beam maps of the CRDS irradiations |
| `pld_analysis.py` | Planned field from the facility's PLD file, and the facility's table of spot sizes (`SPOT_SIGMA_MM`) |
| `register_fluence_maps.py` | Registration of the recorder maps to the planned field |
| `scan_cadence_analysis.py`, `time_spatial_uniformity.py` | Exploratory studies |
| `slurm/` | Batch scripts for parsing and reduction |

## Workflow

Run the Python commands from the root of the Python repository.

1. Build `metadata/manifest.json` with `python3 -m UppsalaAcceleratorLogs.uppsala_analysis inventory`.
2. Optionally parse a small sample with `--session-filter` and `--limit`.
3. Inspect the conservation of charge and the comparison of delivered and planned dose.
4. From the data folder submit `slurm/production_array.sbatch` (four tasks of several minutes). Extra arguments go to the parser. For example, `--experiments exp_01,...,exp_09 --kind part --no-resume` parses only the RadEx records again.
5. Submit `slurm/production_reduce.sbatch` with an `afterok` dependency.
6. Make the isocentre products with `python3 -m UppsalaAcceleratorLogs.radex_isocentre_outputs --aggregates results/final/aggregates`. The default applies the facility's spot size. `--spot-model recorder` gives the superseded products for comparison, and `--output-root DIR` writes elsewhere.
7. Make the CRDS maps with `python3 -m UppsalaAcceleratorLogs.crds_isocentre_outputs --aggregates results/final/aggregates`.

The input logs are never modified. Parsing writes charge per record first, so calibration and plots can be repeated without reading the CSVs again.

## Method

**Calibration.** The delivered monitor units of every `part` record follow from the charge of the primary monitor: `MU = sum(DOSE_PRIM(C)) / (3.0E-9 C/MU * K_FACTOR)`. `DOSE_PRIM(C)` is an increment and is summed directly. `K_FACTOR` is applied per record. The facility's protons per MU convert this to protons, 5.71E7 for the nominal 64 MeV setting (the facility used its value for 65 MeV) and 6.97E7 for 85 MeV.

`TOTAL_CHARGE` of the `map_specif` files is a check only. Cancelled and restarted attempts each repeat the full nominal value, so a sum would suggest a dose that was never delivered. `tuning` records are reported separately and are negligible.

**A repeated section.** One record of `exp_09` contains two complete serialisations of the same layer. The parser keeps the last numerical section of a record. Counting both would give 1.6679E13 protons for RadEx instead of 1.6556E13.

**Fluence history.** Mean incident fluence is the number of delivered protons divided by the requested area, 102.872 cm2 for RadEx (154.0 mm x 66.8 mm). Spot widths and maps do not enter. For CRDS the area changes with the irradiation, 28.08 cm2 for `exp_10` to `exp_12` and 51.8 cm2 for `exp_13`.

**Maps.** The recorder sits in the nozzle. `parse_record` writes two maps on a 1 mm grid of the chamber plane: `heatmap_charge_c` with the recorder's spot width, a diagnostic, and `heatmap_positions_c` with the spot positions alone.

- *Registration.* The 85 MeV map was fitted to the planned field with independent scales and offsets in X and Y by maximising the correlation in a window of +-110 x +-65 mm. The scales, 1.4806 and 1.3288, are geometric and hold at both energies. An absolute fluence map must be multiplied by the inverse Jacobian, 0.508263.
- *Isocentre products of RadEx.* `transform_positions_to_isocentre` carries the protons of each chamber pixel to the isocentre and conserves the charge. `gaussian_blur_mm` then applies the spot size at the isocentre, 6.68 mm at 64 MeV and 5.40 mm at 85 MeV, interpolated from the facility's table. The fluence at the RadFETs is sampled bilinearly at the nominal positions.
- *Isocentre products of CRDS.* They still use the chamber map with the recorder's spot width and transfer the 85 MeV registration to the 64 MeV fields. The width comes out about 1.5 times too large, so the edges of these maps are too soft. Better ones need the CRDS records parsed again.

## Outputs

| File | Content |
|---|---|
| `fluence_vs_time_1s.csv` | Charge and delivered protons per second |
| `fluence_vs_time_1s_RadEx_area.csv`, `..._CRDS_area.csv` | Mean fluence over the requested area |
| `calibration_qc.csv`, `reduction_report.json` | Calibration per irradiation, assumptions, completeness, warnings |
| `dose_prim_vs_sec_1s.csv` | Primary against secondary monitor |
| `heatmap_positions.npz` | Spot positions without width, with 0.05 mm projections. RadEx only |
| `heatmap_isocentre.npz`, `isocentre_summary.json` | Map at the isocentre, with the transform and the conservation checks |
| `radfet_location_fluence.{csv,md}` | Fluence at each RadFET |
| `row_profiles_spot_models.png`, `spot_lattice_64_vs_85.png` | Field along the two RadFET rows, spot lattice of the two energies |
| `heatmap.npz`, `fluence.png` | Recorder-plane maps, diagnostic only |
