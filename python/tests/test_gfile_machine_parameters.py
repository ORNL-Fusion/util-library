"""Checks for boundary shape, axis fields and current derived from a gfile."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from EFITutils import calc_gfile_machine_parameters, postprocess_gfile
from test_compute_flux_surface_geometry import make_elliptical_gfile


class MachineParameterTests(unittest.TestCase):
    def test_shape_fields_and_signs(self):
        # This boundary has known elongation and triangularity. Its geometric
        # centre is displaced vertically from the magnetic axis.
        theta = np.linspace(0, 2*np.pi, 721)
        g = make_elliptical_gfile()
        g.update(bdry=np.array([2+.5*np.cos(theta+np.arcsin(.3)*np.sin(theta)),
                                .1+.8*np.sin(theta)]),
                 cpasma=-2e6, bcentr=-3., rzero=2., fpol=np.full(65, -7.))
        machine = calc_gfile_machine_parameters(g)
        expected = dict(Rmin=1.5, Rmax=2.5, Zmin=-.7, Zmax=.9,
                        aminor=.5, Rgeo=2., Zgeo=.1, kappa=1.6, epsilon=.25,
                        triUpper=.3, triLower=.3, delta=.3, rmaxis=2., zmaxis=0.,
                        ipMA=-2., b0Axis=-3., bTorAxis=-3.5)
        self.assertEqual(set(machine), set(expected))
        for name, value in expected.items():
            with self.subTest(field=name):
                self.assertAlmostEqual(machine[name], value)

        # Postprocessing replaces any previously derived values.
        g['aminor'] = 99.
        postprocess_gfile(g)
        for name, value in machine.items():
            self.assertAlmostEqual(g[name], value)

    def test_missing_boundary(self):
        g = make_elliptical_gfile()
        g['aminor'] = .6
        g.pop('bdry', None)
        postprocess_gfile(g)
        for name in ['Rmin', 'Rmax', 'Zmin', 'Zmax', 'aminor', 'Rgeo', 'Zgeo',
                     'kappa', 'epsilon', 'triUpper', 'triLower', 'delta']:
            self.assertTrue(np.isnan(g[name]), name)
        self.assertTrue(np.isfinite(g['bTorAxis']))

    def test_degenerate_boundary(self):
        g = make_elliptical_gfile()
        g['bdry'] = np.array([[2., 2., 2.], [-1., 0., 1.]])
        machine = calc_gfile_machine_parameters(g)
        self.assertTrue(np.isnan(machine['aminor']))
        self.assertTrue(np.isnan(machine['kappa']))

    def test_missing_reference_and_current(self):
        g = make_elliptical_gfile()
        g.pop('bcentr')
        g['cpasma'] = []
        machine = calc_gfile_machine_parameters(g)
        self.assertTrue(np.isnan(machine['b0Axis']))
        self.assertTrue(np.isnan(machine['ipMA']))
        self.assertTrue(np.isfinite(machine['bTorAxis']))


if __name__ == '__main__':
    unittest.main()
