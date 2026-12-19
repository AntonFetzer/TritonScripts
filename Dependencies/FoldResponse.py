"""Fold a response matrix from a log-flat GRAS run with an integral particle spectrum.

A run with a source that is flat in log energy between Emin and Emax gives, per unit of total
source fluence, a 2D histogram R[j, k]: the fluence (or any other tally) in output bin k caused by
primaries in primary-energy bin j. Primary bin j = [xl, xu] holds the fraction
    s_j = ln(xu / xl) / ln(Emax / Emin)
of the source fluence. A space spectrum with fluence Phi_j in that bin therefore gives
    T[k] = sum_j (Phi_j / s_j) R[j, k].
Phi_j comes from the integral spectrum, Phi_j = I(xl) - I(xu), interpolated log-log, so the
differential column of a SPENVIS export is never used.
"""
import numpy as np


def integralAbove(energy, integral, e):
    """
    Integral spectrum I(>e) at the energies e.

    Log-log interpolation between the tabulated points (linear where a value is zero). Below the
    first point I is taken as the first value. Above the last point the last segment is continued
    as a power law, so that a fluence tail beyond the table is spread over energy rather than lost.
    """
    energy = np.asarray(energy, dtype=float)
    integral = np.asarray(integral, dtype=float)
    e = np.atleast_1d(np.asarray(e, dtype=float))
    if np.any(np.diff(energy) <= 0):
        raise ValueError("integralAbove: energies must increase")
    result = np.empty_like(e)
    for n, x in enumerate(e):
        if x <= energy[0]:
            result[n] = integral[0]
            continue
        k = min(np.searchsorted(energy, x) - 1, len(energy) - 2)
        e1, e2, i1, i2 = energy[k], energy[k + 1], integral[k], integral[k + 1]
        if i1 > 0 and i2 > 0:
            result[n] = np.exp(np.log(i1) + np.log(i2 / i1) * np.log(x / e1) / np.log(e2 / e1))
        else:
            result[n] = max(i1 + (i2 - i1) * (x - e1) / (e2 - e1), 0.0)
    return result


def logFlatShares(xlower, xupper, emin, emax):
    """Fraction of the source fluence of a log-flat source between emin and emax in each primary bin."""
    return np.log(np.asarray(xupper) / np.asarray(xlower)) / np.log(emax / emin)


def foldResponse(histogram2D, energy, integral, emin=None, emax=None):
    """
    Fold a 2D histogram (x: primary energy, y: tallied energy) of a log-flat run with a spectrum.

    Args:
        histogram2D: dict from Read.ReadFluenceHistos2D or Dependencies.TotalFluenceHistos2D,
            normalised per unit total source fluence.
        energy, integral: the integral spectrum I(>E) of the environment (fluence or flux; the
            result carries the same unit times the tally unit per unit source fluence).
        emin, emax: energy range of the log-flat source. Default: the x range of the histogram,
            which must then equal the source range.

    Returns:
        dict with the folded 1D histogram over the tallied energy ('lower', 'upper', 'mean',
        'value', 'error', 'entries'), 'total' and 'totalError' (sum over the tallied energy, errors
        of different bins combined in quadrature), and the spectrum fluence 'inRange' between emin
        and emax, 'below' emin and 'above' emax. Only 'inRange' is folded.
        'byPrimary' is the same tally split by primary energy instead: a 1D histogram over the
        primary bins ('lower', 'upper', 'mean', 'value', 'error', 'entries') of the tallied fluence
        caused by the spectrum's primaries in each bin; its values also add up to 'total'.
    """
    xl, xu = histogram2D['xlower'], histogram2D['xupper']
    emin = xl[0] if emin is None else emin
    emax = xu[-1] if emax is None else emax
    if not (np.isclose(xl[0], emin) and np.isclose(xu[-1], emax)):
        raise ValueError(f"foldResponse: primary bins {xl[0]:g}-{xu[-1]:g} MeV do not cover the source range {emin:g}-{emax:g} MeV")

    phi = integralAbove(energy, integral, xl) - integralAbove(energy, integral, xu)
    if np.any(phi < -1e-12 * max(np.max(np.abs(phi)), 1e-300)):
        raise ValueError("foldResponse: the integral spectrum increases with energy")
    phi = np.clip(phi, 0.0, None)
    weight = phi / logFlatShares(xl, xu, emin, emax)

    value = weight @ histogram2D['value']
    error = np.sqrt((weight ** 2) @ (histogram2D['error'] ** 2))
    entries = histogram2D['entries'][weight > 0].sum(axis=0)
    for name, array in (("value", value), ("error", error)):
        if not np.all(np.isfinite(array)):
            raise ValueError(f"foldResponse: non-finite {name} after folding")

    byPrimary = {
        'lower': xl.copy(), 'upper': xu.copy(), 'mean': np.sqrt(xl * xu),
        'value': weight * histogram2D['value'].sum(axis=1),
        'error': weight * np.sqrt((histogram2D['error'] ** 2).sum(axis=1)),
        'entries': np.where(weight > 0, histogram2D['entries'].sum(axis=1), 0),
    }

    lower, upper = histogram2D['ylower'], histogram2D['yupper']
    first = integralAbove(energy, integral, energy[0])[0]
    return {
        'lower': lower.copy(), 'upper': upper.copy(), 'mean': np.sqrt(lower * upper),
        'value': value, 'error': error, 'entries': entries,
        'total': float(value.sum()), 'totalError': float(np.sqrt(np.sum(error ** 2))),
        'inRange': float(phi.sum()),
        'below': float(first - integralAbove(energy, integral, emin)[0]) if energy[0] < emin else 0.0,
        'above': float(integralAbove(energy, integral, emax)[0]),
        'byPrimary': byPrimary,
    }
