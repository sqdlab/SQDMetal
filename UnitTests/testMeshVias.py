"""
Tests for the through-substrate vias in the Palace simulations. Nothing here needs Palace itself: the API tests check the
options and names, and the integration test builds the GMSH mesh and the Palace config file and checks what ends up in them.
"""
from SQDMetal.PALACE.Eigenmode_Simulation import PALACE_Eigenmode_Simulation
from UnitTests.testMeshWireBonds import build_feedline_design, quiet, output_dir, physical_group_extents, _TempDirTest

import contextlib
import io
import json
import os
import unittest

import numpy as np

VIA_POSITIONS = [(-0.6e-3, -0.4e-3), (-0.6e-3, 0.4e-3), (0.6e-3, -0.4e-3), (0.6e-3, 0.4e-3)]   #All in the ground plane


def chip_thickness(design):
    #e.g. '-750um' -> 750e-6
    val = design.chips.main.size['size_z'].strip()
    assert val.endswith('um') or val.endswith('mm')
    return abs(float(val[:-2])) * (1e-6 if val.endswith('um') else 1e-3)


class TestViaAPI(_TempDirTest):
    @classmethod
    def setUpClass(cls):
        cls.design = build_feedline_design()

    def make_sim(self):
        return quiet(PALACE_Eigenmode_Simulation, name='via_api_test', metal_design=self.design, sim_parent_directory=self._dir + '/',
                     mode='simPC', meshing='GMSH', create_files=False, user_options={'mesh_max': 100e-6})

    def test_option_validation(self):
        sim = self.make_sim()
        with self.assertRaises(AssertionError):
            sim.add_via([0, 0.4e-3], diameter=50e-6)

    def test_names(self):
        sim = self.make_sim()
        sim.add_via([0, 0.4e-3])
        sim.add_vias(VIA_POSITIONS[:2], name_prefix='stitch')
        self.assertEqual([x['name'] for x in sim._vias], ['via_0', 'stitch_1', 'stitch_2'])
        with self.assertRaises(AssertionError):
            sim.add_via([0, -0.4e-3], name='via_0')
        with self.assertRaises(AssertionError):
            sim.add_via([0, -0.4e-3], name='air_box')
        sim.add_wirebond([0.3e-3, -45e-6], [0.3e-3, 45e-6], name='bond')
        with self.assertRaises(AssertionError):
            sim.add_via([0, -0.4e-3], name='bond')

    def test_resolve_defaults(self):
        sim = self.make_sim()
        sim.add_via([0, 0.4e-3], radius=40e-6)
        sim.add_via([0, -0.4e-3], radius=40e-6, mesh_min=5e-6)
        a, b = sim._resolve_vias()
        self.assertAlmostEqual(a['mesh_min'], 24e-6)
        self.assertAlmostEqual(a['mesh_max'], 100e-6)
        self.assertAlmostEqual(a['taper_dist_min'], 8e-6)
        self.assertAlmostEqual(a['taper_dist_max'], 120e-6)
        self.assertAlmostEqual(b['mesh_min'], 5e-6)
        self.assertTrue(a['fine_mesh'])

    def test_gap_under_chip_warns(self):
        sim = self.make_sim()
        sim.add_via([0, 0.4e-3])
        sim.set_zBoundary_as_proportion(1.0, 0.5)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            sim._resolve_vias()
        self.assertIn('gap under the chip', buf.getvalue())


class TestViaEigenmodeMesh(unittest.TestCase):
    """One eigenmode simulation with four vias in the ground plane; the mesh/config are built once and then inspected."""

    @classmethod
    def setUpClass(cls):
        cls._dir = output_dir(cls.__name__)
        cls.design = build_feedline_design()
        cls.radius = 30e-6
        sim = quiet(PALACE_Eigenmode_Simulation, name='via_eig', metal_design=cls.design, sim_parent_directory=cls._dir + '/',
                    mode='simPC', meshing='GMSH', create_files=True,
                    user_options={'mesh_max': 200e-6, 'mesh_min': 20e-6, 'number_of_freqs': 2, 'starting_freq': 4e9})
        sim.add_metallic(1)
        sim.add_ground_plane()
        sim.set_xBoundary_as_proportion(0.2)
        sim.set_yBoundary_as_proportion(0.4)
        sim.add_vias(VIA_POSITIONS, radius=cls.radius)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            sim.prepare_simulation()
        cls.log = buf.getvalue()
        cls.via_attrs = {x['name']: x for x in sim._via_attrs}
        with open(os.path.join(cls._dir, 'via_eig', 'via_eig.json')) as f:
            cls.config = json.load(f)
        cls.extents = physical_group_extents(os.path.join(cls._dir, 'via_eig', 'via_eig.msh'), ['via_'])

    def test_every_via_built(self):
        self.assertEqual(set(self.via_attrs), {f'via_{m}' for m in range(len(VIA_POSITIONS))})
        self.assertEqual(set(self.extents), set(self.via_attrs))
        self.assertNotIn('WARNING: Via', self.log)    #All vias lie in the ground plane

    def test_vias_are_pec(self):
        pec = self.config['Boundaries']['PEC']['Attributes']
        for name, x in self.via_attrs.items():
            self.assertIn(x['physical_group'], pec, msg=name)

    def test_via_geometry(self):
        #Each wall spans the whole substrate (z from -h to 0) and is a tube of the given radius at the given position
        h = chip_thickness(self.design)
        for name, (lo, hi) in self.extents.items():
            pos = self.via_attrs[name]['pos']
            self.assertAlmostEqual(lo[2], -h, delta=1e-9, msg=name)
            self.assertAlmostEqual(hi[2], 0, delta=1e-9, msg=name)
            self.assertAlmostEqual((lo[0]+hi[0])/2, pos[0], delta=1e-6, msg=name)
            self.assertAlmostEqual((lo[1]+hi[1])/2, pos[1], delta=1e-6, msg=name)
            self.assertAlmostEqual(hi[0]-lo[0], 2*self.radius, delta=0.1*self.radius, msg=name)
            self.assertAlmostEqual(hi[1]-lo[1], 2*self.radius, delta=0.1*self.radius, msg=name)


class TestViaOffMetal(unittest.TestCase):
    def test_off_metal_warns(self):
        d = output_dir(self.__class__.__name__)
        design = build_feedline_design()
        sim = quiet(PALACE_Eigenmode_Simulation, name='via_off', metal_design=design, sim_parent_directory=d + '/',
                    mode='simPC', meshing='GMSH', create_files=False, user_options={'mesh_max': 200e-6, 'mesh_min': 20e-6})
        sim.add_metallic(1)
        sim.add_ground_plane()
        sim.add_via([0, 0], radius=20e-6)     #On the feedline gap/trace, not in the ground plane
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            sim.prepare_simulation()
        self.assertIn('WARNING: Via via_0', buf.getvalue())


if __name__ == '__main__':
    unittest.main()
