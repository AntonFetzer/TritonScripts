# GPS SEE

The single event effect (SEE) rate estimate for the u-blox ZED-F9P GNSS receiver on the CHESS-1 orbit, as it stood in June 2023.
Anton Fetzer made it for Gregor Möller from the proton test data of the receiver (PSI, 50 to 200 MeV).
Its plots and numbers went into the manuscript "Upscreening of a Dual-Frequency Commercial Off-the-Shelf GNSS Receiver for Nanosatellite Missions".

This folder is a restored snapshot and is self-contained.
It imports nothing from `Dependencies/`, `Read/` or `SEE/`, so later changes to the shared code and to the Carrington SEE scripts do not reach it, and nothing here affects them.
Do not port it to the shared code. For a new analysis use `Dependencies/SEERates.py` and `Dependencies/TotalLETHistos.py`.

The scripts contain known errors (see below). They are kept on purpose, so that the 2023 results can be reproduced and understood.

## Origin

All scripts come from commit `310e87e` of this repository (21 June 2023, "SEE rate estimates impemented"), the only snapshot of the GNSS work.

| File here | Path in `310e87e` |
|---|---|
| `WeibulFitting.py` | `GRAS/SEE/WeibulFitting.py` |
| `SEE-RateEstimate.py` | `GRAS/SEE/SEE-RateEstimate.py` |
| `SEERatePlots.py` | `GRAS/SEE/SEERatePlots.py` |
| `StoppingPowerAndRanges.py` | `GRAS/SEE/StoppingPowerAndRanges.py` |
| `LETperEnery.py` | `GRAS/SEE/LETperEnery.py` |
| `TotalGRASLETHistos.py` | `GRAS/Dependencies/TotalGRASLETHistos.py` |
| `ReadGRASLETHistos.py` | `GRAS/Read/ReadGRASLETHistos.py` |
| `StoppingPower-Ranges.csv` | not in git. Copy of the NIST PSTAR and ESTAR table for silicon of 15 June 2023 from `GRAS/1Tile/LET_Histograms/Stopping Powers and Ranges/`. |

`Paths.py`, `run.sh` and this file are new.

Changes against `310e87e`, none of which alters a calculation:

- The workstation paths `/home/anton/Desktop/triton_work/...` are replaced by the two folders in `Paths.py`.
- The imports `GRAS.Dependencies...` and `GRAS.Read...` point to the copies in this folder.
- `HardSoft` (0 for soft resets, 1 for hard resets) can be given as the first argument. Without an argument it is 1, as in the committed scripts. In 2023 the value was edited by hand between runs.
- Output folders are created when missing.
- `SEE-RateEstimate.py` writes the header line of `SEERates.csv` when it creates the file. In 2023 the header was typed by hand.
- `StoppingPowerAndRanges.py` reads the NIST table next to the script.
- The `__main__` test of `ReadGRASLETHistos.py` takes the file as its argument.
- A comment marks the formula error in `SEE-RateEstimate.py`.

Show the changes of one file with, for example:

```bash
git show 310e87e:GRAS/SEE/SEE-RateEstimate.py | diff - "GPS SEE/SEE-RateEstimate.py"
```

## Workflow

| Step | Script | Reads | Writes into `AnalysisDir` |
|---|---|---|---|
| 1 | `LETperEnery.py` | Geant4 LET table typed into the script | `Stopping Powers and Ranges/Geant4 Stopping Power and Ranges.pdf` |
| 2 | `StoppingPowerAndRanges.py` | `StoppingPower-Ranges.csv` and the Geant4 table in the script | `Stopping Powers and Ranges/Stopping Power and Ranges in Silicon.pdf` |
| 3 | `WeibulFitting.py` | LET values and cross sections typed into the script | `Fits/Hard Resets.pdf`, `Fits/Soft Resets.pdf` |
| 4 | `SEE-RateEstimate.py` | Merged GRAS LET histograms under `LETDir`, cross-section parameters typed into the script | `Histograms/<source>/... LET-Hist.pdf` and `SEE-Hist.pdf`, one line per source and thickness appended to `SEERates.csv` |
| 5 | `SEERatePlots.py` | `SEERates.csv` | `Hard Error Rates.pdf`, `Soft Error Rates.pdf` |

Nothing passes automatically from one step to the next.
The LET values and cross sections in `WeibulFitting.py` were copied by hand from the spreadsheet `GNSS-SEE-Analysis.ods`, and the parameters in `SEE-RateEstimate.py` were copied by hand from the output of `WeibulFitting.py`.

`SEE-RateEstimate.py` uses `TotalGRASLETHistos.py`, which merges the result files of one `Res` folder with `ReadGRASLETHistos.py`.

## Running it on Triton

```bash
bash "/scratch/work/fetzera1/Python/GPS SEE/run.sh"
```

`run.sh` loads `scicomp-python-env` (the default Python has no SciPy and no pandas) and runs the five steps for soft and hard resets.
It is single-threaded. With ten result files per `Res` folder, step 4 takes about 2.5 minutes for both reset types.
The scripts can also be run one by one from this folder, for example `python3 WeibulFitting.py 0`.

Folders, set in `Paths.py`:

| Name | Folder | State |
|---|---|---|
| `LETDir` | `/scratch/work/fetzera1/GRAS/1Tile/LET_Histograms/Chess1/` | **Does not exist.** The GRAS outputs of 2023 are lost. Steps 4 and 5 need new simulations in `LETDir/<spectrum>/<thickness>/Res/`. |
| `AnalysisDir` | `LETDir/GNSS SEE Analysis/` | Created by the scripts. |

The spectra are `Chess1-Proton-Mission-AP8`, `Chess1-SolarProton-Mission-Sapphire`, `Chess1-Electron-Mission-AE8`, `Chess1-CosmicProton-Mission-ISO` and `Chess1-CosmicFe-Mission-ISO`, with the macros in `/scratch/work/fetzera1/Spectra/OLD/Chess1/`.
The thicknesses are `0mm`, `1mm`, `2mm`, `4mm`, `8mm` and `16mm`, with the geometries `1Tile-<thickness>.gdml` and the macro `LET.mac` in `GRAS/1Tile/LET_Histograms/`.

`SEE-RateEstimate.py` appends to `SEERates.csv`. Remove the file before repeating step 4, otherwise step 5 counts every line twice. `run.sh` stops before step 4 when the file exists.

The results of 21 June 2023 are in `/scratch/work/fetzera1/GRAS/OLD/Chess1 GNSS SEE Analysis/`. The scripts do not write there.

## Check of 11 December 2026

Run in a temporary copy with `scicomp-python-env/2025.2` (Python 3.12, NumPy 2.2, SciPy 1.16).

- `WeibulFitting.py` prints the parameters of the 2023 plots, and its two PDFs have the same text content as `Fits/Hard Resets.pdf` and `Fits/Soft Resets.pdf` of 21 June 2023.
- `SEERatePlots.py`, fed with the `SEERates.csv` of 21 June 2023, gives PDFs with the same text content as `Hard Error Rates.pdf` and `Soft Error Rates.pdf` of that day.
- `SEE-RateEstimate.py` ran through all five sources, six thicknesses and both reset types on stand-in LET data (Foresail-1 Hercules runs linked under the CHESS-1 names) and wrote 120 histogram PDFs and 60 rate lines. This shows that the code runs with the current GRAS output format. Its numbers could not be compared with 2023, because the CHESS-1 simulations are gone.

## Which version this is

The committed state is that of 21 June 2023. The plots for Gregor were made on 15 and 16 June 2023, and the code of those two days was never committed.
The differences, as far as they can be reconstructed:

| | Sent 15 June 2023 | Sent 16 June 2023, used in the manuscript | This folder (21 June 2023) |
|---|---|---|---|
| LET of the 50, 100, 150, 200 MeV points [MeV cm²/mg] | 0.0984, 0.0584, 0.0438, 0.0363 | the same | 0.00984, 0.00584, 0.00438, 0.00363 |
| LET axis of the simulated histograms | ten times too high | ten times too high | correct |
| A, hard / soft [cm²] | 9.0148e-10 / 2.5899e-09 | 1.00148e-09 / 2.68987e-09 | 1.00148e-09 / 2.68987e-09 |
| x0 [MeV cm²/mg] | 1e-10 | 0.0181422746781116 | 1e-10 |
| W [MeV cm²/mg] | 0.02399012436035362 | 0.0239901243603536 | 0.002399012436035362 |
| Sources | one, labelled "Chess1" | all five | all five |

The 15 June parameters are the commented "NO Cutoff" block in `SEE-RateEstimate.py`. The 16 June parameters are in the spreadsheet `GNSS-SEE-Analysis.ods` and on the emailed fit plots.
How the LET axis of the histograms came to be ten times too high on 15 and 16 June is not preserved. In this version `SEE-RateEstimate.py` divides the GRAS values in MeV/cm by 2330.

## Known errors

1. **The cross-section formula in `SEE-RateEstimate.py` is not the Weibull function.**
   `f_expr = A * (1 - sp.exp(-(LET - x0 / W)))` evaluates `x0 / W` first. The curve is A(1 − exp(−(LET − x0/W))). W acts only through the ratio x0/W, and the curve always rises on a scale of 1 MeV cm²/mg. With x0 = 1e-10 it is A(1 − exp(−LET)). With the 16 June parameters it is zero below LET = 0.756 on the LET scale of that day. The intended formula is `A * (1 - exp(-((LET - x0) / W) ** s))`, as in `Dependencies/SEERates.py`.
2. **`WeibulFitting.py` returns its start values.**
   The cross sections are of the order 1e-9 cm², so the sum of squared residuals is about 1e-19 and `curve_fit` meets its default tolerances before the first step. The result is A = largest data point, W = standard deviation of the four LET values, and x0 = 1e-10, which is only the start value 0 moved off the lower bound. With the cross sections multiplied by 1e9 before fitting, the hard reset data give A = 9.3e-10 cm², x0 = 0 and W = 0.0036 MeV cm²/mg.
   The threshold of the 16 June version, x0 = 0.01814, is half of the lowest LET value and was set by hand.
3. **The LET scale of 15 and 16 June 2023 was ten times too high**, in the data points and in the histograms. The Geant4 table in `LETperEnery.py` and in `StoppingPowerAndRanges.py` still has these values (229.38 at 50 MeV, where 22.9 MeV/cm is correct). `StoppingPowerAndRanges.py` compensates with `C = 23.30`.
4. **`TotalGRASLETHistos.py` is the merging code of 2023.** It assumes that all result files of a folder have the same number of primaries and divides by the number of files. The current `Dependencies/TotalLETHistos.py` weights by primaries and skips incomplete files, after normalisation errors were fixed in July 2026.
5. **The data do not support a fit.** Four proton energies with LET values within a factor of 2.7 and no trend in the cross section fix neither a threshold nor a saturation value. The curve is extrapolated over orders of magnitude in LET, down to electrons and up to heavy ions.

## More

The emails with Gregor Möller, the test report, the inventory of the 2023 remnants on Triton and the full account of these findings are on Anton's computer, in `C:\Users\Anton\OneDrive - Aalto University\GPS Chip Paper\Readme.md`.
