"""Plot the response of a log-flat GRAS fluence run: what reaches the tally per unit incident fluence.

Usage, from the repository root:
    python3 Plotting/PlotFluenceResponse.py <run folder>

<run folder> holds Res/ with the GRAS csv files of a run whose source is flat in log energy over the
x range of its '*_vs_primary_kine' histograms, normalised per unit total source fluence. For every
such histogram, primary bin j (share s_j of the source fluence) gives
    transmission T_j = sum_k R[j, k] / s_j,
the tallied fluence per unit incident fluence of primaries at that energy, and the distribution of
the tallied energy for primaries in that bin, R[j, k] / sum_k R[j, k].

Writes Response_<run>_transmission.pdf and Response_<run>_<histogram>.pdf into the run folder.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from Dependencies.FoldResponse import logFlatShares
from Dependencies.TotalFluenceHistos2D import totalFluenceHistos2D

if len(sys.argv) != 2:
    sys.exit(__doc__)
runFolder = os.path.abspath(sys.argv[1].rstrip("/"))
runName = os.path.basename(runFolder)
histograms = totalFluenceHistos2D(os.path.join(runFolder, "Res"))
if histograms is None:
    sys.exit(1)
names = [n for n in sorted(histograms) if n.endswith("_vs_primary_kine")]

# Transmission against primary energy, all histograms on one figure.
fig, (top, bottom) = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw={'height_ratios': [3, 1]})
transmission = {}
for name in names:
    h = histograms[name]
    share = logFlatShares(h['xlower'], h['xupper'], h['xlower'][0], h['xupper'][-1])
    t = h['value'].sum(axis=1) / share
    e = np.sqrt((h['error'] ** 2).sum(axis=1)) / share
    transmission[name] = t
    centre = np.sqrt(h['xlower'] * h['xupper'])
    top.errorbar(centre, t, yerr=e, fmt='.', ms=3, elinewidth=0.6,
                 label=f"{name.replace('_vs_primary_kine', '')} ({h['entries'].sum():.3g} entries)")
top.set_yscale('log')
top.set_ylabel('Tallied fluence per unit incident fluence')
top.set_title(f"{runName}: transmission against primary energy, {histograms[names[0]]['events']:.3g} primaries", fontsize=10)
top.grid(which='both', alpha=0.3)
top.legend(fontsize=7)
pairs = [(n, n.replace('Scalar', 'Crossing')) for n in names if 'Scalar' in n and n.replace('Scalar', 'Crossing') in transmission]
for scalar, crossing in pairs:
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = transmission[scalar] / transmission[crossing]
    h = histograms[scalar]
    bottom.plot(np.sqrt(h['xlower'] * h['xupper']), ratio, '.', ms=3, label=scalar.split('_fluence_')[1].replace('_vs_primary_kine', ''))
bottom.set_ylabel('Scalar / crossing')
bottom.set_xlabel('Primary energy [MeV]')
bottom.set_xscale('log')
bottom.grid(which='both', alpha=0.3)
if pairs:
    bottom.legend(fontsize=7)
fig.savefig(os.path.join(runFolder, f"Response_{runName}_transmission.pdf"), bbox_inches='tight')
plt.close(fig)

# Distribution of the tallied energy for each primary energy.
for name in names:
    h = histograms[name]
    row = h['value'].sum(axis=1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        density = np.where(row > 0, h['value'] / row, 0.0)
    density = np.where(density > 0, density, np.nan)
    xEdges = np.append(h['xlower'], h['xupper'][-1])
    yEdges = np.append(h['ylower'], h['yupper'][-1])
    fig, ax = plt.subplots(figsize=(8, 6))
    mesh = ax.pcolormesh(xEdges, yEdges, density.T, norm=LogNorm(vmin=max(np.nanmin(density), 1e-6), vmax=1), shading='flat')
    ax.plot([xEdges[0], xEdges[-1]], [xEdges[0], xEdges[-1]], 'k--', lw=0.6, label='no energy loss')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlabel('Primary energy [MeV]'); ax.set_ylabel('Energy at the tally [MeV]')
    ax.set_title(f"{runName}: {name}\nshare of the tallied fluence per energy bin, for each primary energy", fontsize=9)
    ax.legend(fontsize=7, loc='upper left')
    fig.colorbar(mesh, ax=ax, label='Fraction of the tallied fluence of that primary energy')
    fig.savefig(os.path.join(runFolder, f"Response_{runName}_{name.replace('_vs_primary_kine', '')}.pdf"), bbox_inches='tight')
    plt.close(fig)

print(f"Written: Response_{runName}_*.pdf in {runFolder}")
