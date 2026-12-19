"""Pool the 2D GRAS histograms (for example fluence versus primary kinetic energy) of the parallel jobs of one run."""
import os
import sys

import numpy as np

from Dependencies.MergeHistograms import completeResultFiles, mergeHistograms
from Read.ReadFluenceHistos2D import readFluenceHistos2D


def totalFluenceHistos2D(path, keyword="Fluence"):
    """
    Merge the 2D histograms of all complete GRAS csv files in a result folder.

    Every histogram is flattened bin by bin and merged with mergeHistograms, so the
    conventions are those of the 1D histograms: values and errors weighted by the
    number of primary events of each job, errors combined in quadrature, entries
    summed, and the Birge-ratio check between jobs.

    Args:
        path (str): the Res folder.
        keyword (str): text in the csv file names, 'Fluence' for the fluence module output.

    Returns:
        dict keyed by histogram name, in the format of Read.ReadFluenceHistos2D, with
        'events' the total number of primary events; None if the folder has no complete file.
    """
    print("\nReading in all csv files in folder:", path)
    files = completeResultFiles(path, keyword)
    if not files:
        print(f"ERROR !!! No complete csv files in {path}")
        return None

    perFile = [readFluenceHistos2D(os.path.join(path, f)) for f in files]
    names = sorted(perFile[0])
    for histograms, f in zip(perFile[1:], files[1:]):
        if sorted(histograms) != names:
            sys.exit(f"ERROR !!! {f} holds other 2D histograms than {files[0]}")

    total = {}
    for name in names:
        reference = perFile[0][name]
        shape = reference['value'].shape
        flat = []
        for histograms, f in zip(perFile, files):
            h = histograms[name]
            for key in ('xlower', 'xupper', 'ylower', 'yupper'):
                if h[key].shape != reference[key].shape or not np.allclose(h[key], reference[key]):
                    sys.exit(f"ERROR !!! {f}: bins of {name} differ from {files[0]}")
            index = np.arange(h['value'].size, dtype=float)
            flat.append({
                'lower': index, 'upper': index + 1.0, 'mean': np.zeros(h['value'].size),
                'value': h['value'].ravel(), 'error': h['error'].ravel(),
                'entries': h['entries'].ravel(), 'events': h['events'],
            })
        merged = flat[0] if len(flat) == 1 else mergeHistograms(flat)
        total[name] = {key: reference[key].copy() for key in ('xlower', 'xupper', 'ylower', 'yupper')}
        total[name]['value'] = merged['value'].reshape(shape)
        total[name]['error'] = merged['error'].reshape(shape)
        total[name]['entries'] = merged['entries'].reshape(shape)
        total[name]['events'] = float(sum(h[name]['events'] for h in perFile))
    print(f"Merged {len(files)} files, {total[names[0]]['events']:.4g} primary events")
    return total
