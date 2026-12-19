"""Read the 2D histograms of a GRAS result file, such as the fluence versus primary kinetic energy."""
import csv

import numpy as np


def readFluenceHistos2D(file):
    """
    Read every 'GRAS HISTOGRAM 2D' block of a GRAS csv file.

    GRAS writes one row per bin, with the x bin outer and the y bin inner:
    xlower, xupper, ylower, yupper, value, error, entries.

    Args:
        file: path to the GRAS csv file.

    Returns:
        dict keyed by the GRAS histogram name (HIST_NAME, for example
        'DieCrossing_fluence_proton_vs_primary_kine'). Each value is a dict with
            'xlower', 'xupper'   x bin edges, shape (nx,)
            'ylower', 'yupper'   y bin edges, shape (ny,)
            'value', 'error'     float arrays, shape (nx, ny), in the units GRAS wrote
            'entries'            integer array, shape (nx, ny)
            'events'             number of primary events of the run (NumOfEvt)
    """
    histograms = {}
    numOfEvt = 0.0
    state = "search"
    name, rows = None, []
    with open(file, 'r') as f:
        for line in csv.reader(f):
            if not line:
                continue
            first = line[0].strip()
            if state == "search":
                if first == "'GRAS HISTOGRAM 2D'":
                    state, name, rows = "header", None, []
                elif first == "'NumOfEvt'":
                    state = "general"
            elif state == "header":
                if first == "'HIST_NAME'":
                    name = line[2].strip().strip("'")
                elif first == "'entries'":
                    state = "rows"
            elif state == "rows":
                if first == "'End of Block'":
                    if name is None:
                        raise ValueError(f"{file}: 2D histogram block without HIST_NAME")
                    histograms[name] = _toHistogram(np.array(rows, dtype=float), file, name)
                    state = "search"
                else:
                    rows.append([float(x) for x in line[:7]])
            elif state == "general":
                # The first numeric line of the 'general' block starts with the number of events.
                if not first.startswith("'"):
                    numOfEvt = float(first)
                    state = "search"

    if not histograms:
        raise ValueError(f"No 2D histogram found in file: {file}")
    for histogram in histograms.values():
        histogram['events'] = numOfEvt
    return histograms


def _toHistogram(rows, file, name):
    """Reshape the bin rows of one 2D histogram, checking that the bins form a regular grid."""
    xlower, xIndex = np.unique(rows[:, 0], return_inverse=True)
    ylower, yIndex = np.unique(rows[:, 2], return_inverse=True)
    nx, ny = len(xlower), len(ylower)
    if nx * ny != len(rows):
        raise ValueError(f"{file}: histogram {name} has {len(rows)} rows, not {nx} x {ny}")
    histogram = {
        'xlower': xlower,
        'xupper': np.zeros(nx),
        'ylower': ylower,
        'yupper': np.zeros(ny),
        'value': np.zeros((nx, ny)),
        'error': np.zeros((nx, ny)),
        'entries': np.zeros((nx, ny), dtype=int),
    }
    histogram['xupper'][xIndex] = rows[:, 1]
    histogram['yupper'][yIndex] = rows[:, 3]
    histogram['value'][xIndex, yIndex] = rows[:, 4]
    histogram['error'][xIndex, yIndex] = rows[:, 5]
    histogram['entries'][xIndex, yIndex] = np.rint(rows[:, 6]).astype(int)
    return histogram
