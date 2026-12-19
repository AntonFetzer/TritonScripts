"""Read.ReadFluenceHistos2D and Dependencies.FoldResponse: 2D block layout and the log-flat folding weights."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from Dependencies.FoldResponse import foldResponse, integralAbove, logFlatShares
from Read.ReadFluenceHistos2D import readFluenceHistos2D

# Shortened GRAS 2D block in the layout of real files: x outer, y inner, then the 'general' block.
BLOCK = """'*', 31, 1, 23, 0, 7, 7, 4, 2
'GRAS HISTOGRAM 2D'
'GRAS_MODULE_NAME',   -1,'DieCrossing'
'HIST_NAME',   -1,'DieCrossing_fluence_proton_vs_primary_kine'
'X_AXIS_NBINS',    1,     2, ' '
'xlower','MeV',    1,'X Bin lower edge'
'xupper','MeV',    1,'X Bin upper edge'
'ylower','MeV',    1,'Y Bin lower edge'
'yupper','MeV',    1,'Y Bin upper edge'
'value','counts/cm2',    1,'Bin value'
'error','counts/cm2',    1,'Bin error'
'entries','',    1,'Bin entries'
          1,          10,           1,          10,         0.5,        0.05,         100
          1,          10,          10,         100,           0,           0,           0
         10,         100,           1,          10,           0,           0,           0
         10,         100,          10,         100,         0.5,        0.05,         100
'End of Block'
'*', 12, 0, 2, 0, 9, 9, 1, 0
'GRAS_MODULE_NAME',   -1,'general'
'NumOfEvt','',    1,'Number of events'
      20000,      96.072
'End of Block'
'End of File'
"""


class TestFoldResponse(unittest.TestCase):

    def setUp(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "Fluence_1_2.csv"
            path.write_text(BLOCK, encoding="ascii")
            self.histograms = readFluenceHistos2D(path)

    def test_read(self):
        h = self.histograms['DieCrossing_fluence_proton_vs_primary_kine']
        np.testing.assert_allclose(h['xlower'], [1, 10])
        np.testing.assert_allclose(h['yupper'], [10, 100])
        np.testing.assert_allclose(h['value'], [[0.5, 0], [0, 0.5]])
        self.assertEqual(h['entries'].dtype.kind, 'i')
        self.assertEqual(h['events'], 20000)

    def test_power_law_interpolation_is_exact(self):
        energy, integral = np.array([1.0, 100.0]), np.array([100.0, 1.0])
        np.testing.assert_allclose(integralAbove(energy, integral, [10.0, 1000.0]), [10.0, 0.1])

    def test_fold_transparent_response(self):
        # Each primary bin holds half of a log-flat 1-100 MeV source; a response that passes every
        # primary unchanged into its own energy bin must return the spectrum fluence per bin.
        h = self.histograms['DieCrossing_fluence_proton_vs_primary_kine']
        np.testing.assert_allclose(logFlatShares(h['xlower'], h['xupper'], 1, 100), [0.5, 0.5])
        folded = foldResponse(h, np.array([1.0, 100.0]), np.array([100.0, 1.0]))
        np.testing.assert_allclose(folded['value'], [90.0, 9.0])
        np.testing.assert_allclose(folded['error'], [9.0, 0.9])
        self.assertAlmostEqual(folded['total'], 99.0)
        self.assertAlmostEqual(folded['inRange'], 99.0)
        self.assertAlmostEqual(folded['above'], 1.0)
        # Split by primary energy, the same transparent response gives the same bins and total.
        np.testing.assert_allclose(folded['byPrimary']['value'], [90.0, 9.0])
        self.assertAlmostEqual(folded['byPrimary']['value'].sum(), folded['total'])


if __name__ == "__main__":
    unittest.main()
