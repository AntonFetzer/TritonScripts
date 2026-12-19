"""Fold the response matrices of a log-flat GRAS fluence run with SPENVIS proton spectra.

Usage, from the repository root:
    python3 SEE/FoldFluenceResponse.py <run folder> <SPENVIS file> [<SPENVIS file> ...]

<run folder> holds Res/ with the GRAS csv files of a run whose source is flat in log energy over the
x range of its '*_vs_primary_kine' histograms, normalised per unit total source fluence. Every
proton 2D histogram in Res/ is folded with every spectrum. The spectrum type follows the file name:
    spenvis_tri*.txt       trapped protons, mission fluence (orbit-averaged flux times MIS_DUR)
    spenvis_sef*.txt       solar protons, mission fluence (SAPPHIRE, ESP-PSYCHIC)
    spenvis_sefflare*.txt  solar proton peak flux (CREME-96, SAPPHIRE), fluence per day at that flux
    spenvis_gcf*.txt       galactic cosmic-ray protons, mission fluence
Writes FoldedFluence_<run>.csv, FoldedFluence_<run>.pdf (tallied fluence against the energy at the
tally) and FoldedFluence_<run>_vsPrimary.pdf (the same fluence against the primary energy in space,
that is, which part of each spectrum causes it) into the run folder.

Two uncertainties are reported for the folded total: the error propagated from the GRAS bin errors
of the merged run, and, with three or more csv files, the standard error of the mean of the totals
folded file by file. For tallies with heavy-tailed weights, such as a fluence module with
surfaceCorrection true (1/cos weights), the GRAS errors understate the scatter between jobs, and the
second value is the one to use.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from Dependencies.FoldResponse import foldResponse, integralAbove
from Dependencies.MergeHistograms import completeResultFiles
from Read.ReadFluenceHistos2D import readFluenceHistos2D
from Dependencies.TotalFluenceHistos2D import totalFluenceHistos2D
from Read.ReadSpenvis_gcf import readSpenvis_gcf
from Read.ReadSpenvis_sef import readSpenvis_sef_duration, readSpenvis_sef_protons
from Read.ReadSpenvis_sefflare import readSpenvis_sefflare
from Read.ReadSpenvis_tri import readSpenvis_tri

DAY = 86400.0


def readSpectrum(path):
    """Return (label, unit, energy, integral) of the protons in a SPENVIS file, as fluence."""
    name = os.path.basename(path)
    if name.startswith("spenvis_sefflare"):
        s = readSpenvis_sefflare(path)
        return name, "/cm2 per day", s['Energy'], s['IFlux'] * DAY
    if name.startswith("spenvis_sef"):
        s = readSpenvis_sef_protons(path)
        return name, "/cm2 in the mission", s['Energy'], s['IFlux'] * s['Duration']
    if name.startswith("spenvis_tri"):
        protons, _ = readSpenvis_tri(path)
        return name, "/cm2 in the mission", protons['Energy'], protons['Integral'] * readSpenvis_sef_duration(path)
    if name.startswith("spenvis_gcf"):
        data = readSpenvis_gcf(path)
        return name, "/cm2 in the mission", data[0, :, 0], data[0, :, 1] * readSpenvis_sef_duration(path)
    sys.exit(f"ERROR !!! Unknown spectrum type: {path}")


if len(sys.argv) < 3:
    sys.exit(__doc__)
runFolder = os.path.abspath(sys.argv[1].rstrip("/"))
runName = os.path.basename(runFolder)
histograms = totalFluenceHistos2D(os.path.join(runFolder, "Res"))
if histograms is None:
    sys.exit(1)
names = [n for n in sorted(histograms) if "_proton_vs_primary_kine" in n]
resFolder = os.path.join(runFolder, "Res")
perFile = [readFluenceHistos2D(os.path.join(resFolder, f)) for f in completeResultFiles(resFolder, "Fluence")]
spectra = [readSpectrum(p) for p in sys.argv[2:]]

rows = []
fig, axes = plt.subplots(len(names), 1, figsize=(8, 4 * len(names)), squeeze=False)
fig2, axes2 = plt.subplots(len(names), 1, figsize=(8, 4 * len(names)), squeeze=False)
for ax, ax2, name in zip(axes[:, 0], axes2[:, 0], names):
    h = histograms[name]
    emin, emax = h['xlower'][0], h['xupper'][-1]
    for label, unit, energy, integral in spectra:
        folded = foldResponse(h, energy, integral)
        threshold = integralAbove(energy, integral, 14.7)[0]
        totals = np.array([foldResponse(h[name], energy, integral)['total'] for h in perFile])
        scatter = totals.std(ddof=1) / np.sqrt(len(totals)) if len(totals) >= 3 else float('nan')
        rows.append((name, label, unit, folded['total'], folded['totalError'], scatter, folded['inRange'],
                     folded['below'], folded['above'], threshold, folded['entries'].sum()))
        width = folded['upper'] - folded['lower']
        ax.step(folded['lower'], folded['value'] / width, where='post', label=label)
        byPrimary = folded['byPrimary']
        ax2.step(byPrimary['lower'], byPrimary['value'] / (byPrimary['upper'] - byPrimary['lower']), where='post', label=label)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlabel('Energy at the tally [MeV]'); ax.set_ylabel('Differential fluence [/cm2/MeV]')
    ax.set_title(f"{name}, source {emin:g}-{emax:g} MeV, {h['events']:.3g} primaries", fontsize=9)
    ax.grid(which='both', alpha=0.3); ax.legend(fontsize=7)
    ax2.set_xscale('log'); ax2.set_yscale('log')
    ax2.set_xlabel('Primary energy in space [MeV]'); ax2.set_ylabel('Tallied fluence [/cm2 per MeV of primary]')
    ax2.set_title(f"{name}\ntallied fluence by primary energy, source {emin:g}-{emax:g} MeV", fontsize=9)
    ax2.grid(which='both', alpha=0.3); ax2.legend(fontsize=7, loc='center left', bbox_to_anchor=(1.01, 0.5))
fig.savefig(os.path.join(runFolder, f"FoldedFluence_{runName}.pdf"), bbox_inches='tight')
fig2.tight_layout()
fig2.savefig(os.path.join(runFolder, f"FoldedFluence_{runName}_vsPrimary.pdf"), bbox_inches='tight')

header = ("Histogram,Spectrum,Unit,Folded fluence,Error from GRAS bin errors,Standard error from the scatter between jobs,Spectrum fluence in source range,"
          "Spectrum fluence below source range,Spectrum fluence above source range (not folded),"
          "Spectrum fluence above 14.7 MeV,Entries")
with open(os.path.join(runFolder, f"FoldedFluence_{runName}.csv"), "w") as f:
    f.write(header + "\n")
    for r in rows:
        f.write(",".join([r[0], r[1], r[2]] + [f"{x:.6g}" for x in r[3:10]] + [str(int(r[10]))]) + "\n")

print(f"\n{'Histogram':45s} {'Spectrum':30s} {'Folded':>11s} {'GRAS err':>9s} {'Job err':>8s} {'Above range':>12s}  Unit")
for r in rows:
    rel = (100 * r[4] / r[3], 100 * r[5] / r[3]) if r[3] else (0.0, 0.0)
    print(f"{r[0]:45s} {r[1]:30s} {r[3]:11.4g} {rel[0]:8.2f}% {rel[1]:7.2f}% {r[8]:12.4g}  {r[2]}")
print(f"\nWritten: FoldedFluence_{runName}.csv, .pdf and _vsPrimary.pdf in {runFolder}")
