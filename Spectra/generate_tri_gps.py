#!/usr/bin/env python3
"""Write a Geant4 GPS source macro for SPENVIS trapped protons from the integral column of spenvis_tri.txt.

Usage, from the repository root:
    python3 Spectra/generate_tri_gps.py <spenvis_tri.txt> <output.mac> [--emin 5] [--emax 1000] [--bins 115]

The source is a GPS user histogram (/gps/ene/type User): the first point is the lower edge with weight
zero, every further point an upper bin edge with the mission fluence in that bin, I(E_i) - I(E_i+1).
GPS samples uniformly in energy within each bin. The integral spectrum is interpolated log-log with
Dependencies.FoldResponse.integralAbove, which continues the last tabulated segment as a power law
above the end of the table, so this source and a log-flat response folded with the same file use
identical bin fluences. The differential column of the export, a numerical derivative in SPENVIS,
is not used.

The bins are logarithmic between emin and emax. With the defaults they are the primary-energy bins
of the GRAS/3D/GPS_Chip response histograms.

NORM_FACTOR_SPECTRUM is the mission fluence between emin and emax in /cm2 (orbit-averaged integral
flux times MIS_DUR), the omnidirectional fluence of the source; NORM_FACTOR_ANGULAR is 0.25 as in the
SPENVIS exports (cosine-law sources normalised with FLUENCE and CURRENT).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from Dependencies.FoldResponse import integralAbove
from Read.ReadSpenvis_sef import readSpenvis_sef_duration
from Read.ReadSpenvis_tri import readSpenvis_tri

parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument("tri")
parser.add_argument("output")
parser.add_argument("--emin", type=float, default=5.0)
parser.add_argument("--emax", type=float, default=1000.0)
parser.add_argument("--bins", type=int, default=115)
args = parser.parse_args()

protons, _ = readSpenvis_tri(args.tri)
duration = readSpenvis_sef_duration(args.tri)
edges = args.emin * (args.emax / args.emin) ** (np.arange(args.bins + 1) / args.bins)
integral = integralAbove(protons['Energy'], protons['Integral'], edges) * duration
content = integral[:-1] - integral[1:]
if np.any(content < 0) or not np.all(np.isfinite(content)):
    sys.exit("ERROR !!! the integral spectrum is not decreasing and finite over the requested range")
total = integral[0] - integral[-1]
tableEnd = protons['Energy'][-1]
beyondTable = integral[0] - integral[-1] if tableEnd <= args.emin else (
    integralAbove(protons['Energy'], protons['Integral'], min(tableEnd, args.emax))[0] * duration - integral[-1])

lines = [
    "# Geant4 GPS source: SPENVIS trapped protons as a user histogram of bin fluences",
    f"# Written by Python/Spectra/generate_tri_gps.py from {os.path.abspath(args.tri)}",
    f"# Model: {next((l.split(',')[-1].strip().strip(chr(39)) for l in open(args.tri) if l.startswith(chr(39) + 'TRP_MOD')), 'unknown')},"
    f" mission duration {duration / 86400:g} days",
    f"# {args.bins} log bins from {args.emin:g} to {args.emax:g} MeV; each point is an upper bin edge [MeV] and the mission fluence",
    "# in that bin [/cm2], the first point the lower edge. The integral column is interpolated log-log and continued",
    f"# above the last tabulated energy ({tableEnd:g} MeV) as a power law; {beyondTable:.4g} /cm2 ({100 * beyondTable / total:.2f} %) of the",
    "# fluence comes from that continuation.",
    "/gps/particle proton",
    "/gps/ene/type User",
    "/gps/hist/type energy",
    f"/gps/hist/point {edges[0]:.6e} 0",
]
lines += [f"/gps/hist/point {e:.6e} {c:.6e}" for e, c in zip(edges[1:], content)]
lines += [
    f'/control/alias NORM_FACTOR_SPECTRUM "{total:.6e}"',
    '/control/alias NORM_FACTOR_ANGULAR "0.25"',
]
with open(args.output, "w") as f:
    f.write("\n".join(lines) + "\n")
print(f"Wrote {args.output}: {args.bins} bins, {args.emin:g}-{args.emax:g} MeV, mission fluence {total:.4e} /cm2,"
      f" {100 * beyondTable / total:.2f} % above the end of the table")
