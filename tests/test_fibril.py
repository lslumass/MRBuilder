"""Fibril cores and full fibrils. Offline; the fixture is three layers of the
two protofilaments of PDB 6CU7 (alpha-synuclein, residues 38-97)."""
import contextlib
import io
import os
import tempfile
import unittest

import gemmi
import numpy as np

from mrbuilder import build_core, build_fibril
from mrbuilder import fibril as F
from mrbuilder.cli import fibril_main

DATA = os.path.join(os.path.dirname(__file__), 'data', 'fibril_two_protofilaments.cif')
ASYN = ('MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEG'
        'APQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA')


def ca_by_chain(path):
    st = gemmi.read_structure(path)
    return [{r.seqid.num: np.array(r['CA'][0].pos.tolist()) for r in ch} for ch in st[0]]


class Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def core(self, structure=DATA, **kw):
        kw.setdefault('layers', 5)
        with contextlib.redirect_stderr(io.StringIO()):
            return build_core(structure, workdir=self.dir, offline=True, **kw)


class TestHelicalParameters(unittest.TestCase):
    def test_per_layer(self):
        h = lambda rot, rise: F._header_screw(dict(angular_rotation_per_subunit=str(rot), axial_rise_per_subunit=str(rise)))
        self.assertEqual(h(-1.05, 4.81)[:2], (-1.05, 4.81))
        tw, rise, _ = h(179.4, 2.4)                              # pseudo-2_1 screw
        self.assertAlmostEqual(tw, -1.2, places=6)
        self.assertAlmostEqual(rise, 4.8)
        tw, rise, _ = h(-179.38, 2.40454)
        self.assertAlmostEqual(tw, 1.24, places=6)
        tw, rise, remark = h(4.791, 0.775)                       # the two values in each other's place
        self.assertEqual((tw, rise), (0.775, 4.791))
        self.assertTrue(remark)
        self.assertEqual(h(30.0, 12.0)[:2], (None, None))
        self.assertEqual(F._header_screw({})[:2], (None, None))

    def test_choice(self):
        hdr = dict(angular_rotation_per_subunit='179.4', axial_rise_per_subunit='2.4')
        notes = []
        tw, rise, st, sr, _ = F._choose_screw(None, None, hdr, (-1.5, 5.2), notes)      # the entry wins
        self.assertAlmostEqual(tw, -1.2, places=6)
        self.assertAlmostEqual(rise, 4.8)
        tw = F._choose_screw(None, None, hdr, (1.3, 4.8), [])[0]                        # hand from the coordinates
        self.assertAlmostEqual(tw, 1.2, places=6)
        self.assertEqual(F._choose_screw(None, None, {}, (-0.9, 4.75), [])[:2], (-0.9, 4.75))
        self.assertEqual(F._choose_screw(-1.0, 4.7, hdr, (None, None), [])[:2], (-1.0, 4.7))
        with self.assertRaises(F.FibrilError):
            F._choose_screw(None, None, {}, (None, None), [])
        with self.assertRaises(F.FibrilError):
            F._choose_screw(1.0, 4.8, {}, (-1.0, 4.8), [])


class TestCore(Case):
    def test_core_is_an_exact_screw(self):
        c = self.core()
        self.assertEqual((c.protofilaments, c.layers), (2, 5))
        self.assertAlmostEqual(c.twist, -0.94, places=3)         # 2 x 179.53 deg
        self.assertAlmostEqual(c.rise, 4.8, places=3)
        self.assertEqual(c.core_ranges, ['38-97', '38-97'])
        self.assertLess(np.hypot(*c.axis_xy), 0.3)
        self.assertLess(c.info['deposit_vs_screw_rmsd_max'], 0.5)
        ch = ca_by_chain(c.structure)
        self.assertEqual(len(ch), 10)
        for q in range(2):
            for k in range(4):
                A = np.array(list(ch[k * 2 + q].values()))
                B = np.array(list(ch[(k + 1) * 2 + q].values()))
                self.assertLess(np.abs(F.screw(A, 1, c.twist, c.rise, np.array(c.axis_xy)) - B).max(), 0.002)
        from mrbuilder.alignment import parse_ali, pick_template_and_target
        t, g = pick_template_and_target(parse_ali(c.alignment))
        self.assertEqual(len(t.seq.split('/')), 10)
        self.assertEqual(set(g.seq.split('/')), {ASYN})
        self.assertEqual(t.seq.split('/')[0].strip('-'), ASYN[37:97])

    def test_given_twist_and_axis(self):
        c = self.core(twist=-1.5, rise=4.7, axis_xy=(3.0, -2.0))
        self.assertEqual((c.twist, c.rise, c.axis_source, c.axis_xy), (-1.5, 4.7, 'given', [3.0, -2.0]))
        with self.assertRaises(F.FibrilError):
            self.core(twist=1.5)                                  # wrong hand

    def test_tilted_file_gives_the_same_fibril(self):
        ref = ca_by_chain(self.core().structure)
        st = gemmi.read_structure(DATA)
        t = np.radians(35.0)
        Rx = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
        for ch in st[0]:
            for r in ch:
                for a in r:
                    a.pos = gemmi.Position(*(Rx @ np.array(a.pos.tolist()) + [5.0, 2.0, -3.0]))
        doc = st.make_mmcif_document()
        b = doc.sole_block()
        b.set_pair('_em_helical_entity.angular_rotation_per_subunit', '179.53')
        b.set_pair('_em_helical_entity.axial_rise_per_subunit', '2.4')
        doc.write_file(os.path.join(self.dir, 'tilted.cif'))
        c = self.core(os.path.join(self.dir, 'tilted.cif'))
        self.assertAlmostEqual(c.info['axis_tilt_from_z_deg'], 35.0, delta=0.5)
        new = ca_by_chain(c.structure)
        P = np.vstack([np.array(list(m.values())) for m in new])
        Q = np.vstack([np.array(list(m.values())) for m in ref])
        self.assertLess(F._fit(P, Q)[2], 0.3)

    def test_sequence_and_mutation(self):
        seq = ASYN[:52] + 'T' + ASYN[53:]                         # A53T; the deposit has alanine and keeps it
        c = self.core(sequence=seq)
        self.assertEqual(c.core_ranges, ['38-97', '38-97'])
        self.assertEqual(c.sequences[0], ASYN)
        self.assertEqual(c.info['mutations'], ['T53A'])
        with self.assertRaises(F.FibrilError):
            self.core(sequence='GS' * 60)
        short = ASYN[30:105]                                      # numbers of the file do not fit: alignment
        c = self.core(sequence=short)
        self.assertEqual(c.core_ranges, ['8-67', '8-67'])

    def test_errors(self):
        with self.assertRaises(F.FibrilError):
            self.core(layers=1)
        with self.assertRaises(F.FibrilError):
            self.core(min_core=100)
        with self.assertRaises(SystemExit) as e, contextlib.redirect_stderr(io.StringIO()):
            fibril_main([DATA, '--core-only', '--workdir', self.dir, '--offline', '--twist', '2'])
        self.assertEqual(e.exception.code, 1)


class TestFullFibril(Case):
    def test_build_relax_and_check(self):
        with contextlib.redirect_stderr(io.StringIO()):
            r = build_fibril(DATA, layers=3, sequence=ASYN[27:107], workdir=self.dir, offline=True, jobs=2,
                             verbose=False)
        self.assertTrue(r.check['ok'], r.check['problems'])
        self.assertEqual(r.check['chains'], 6)
        self.assertLess(r.check['core_rmsd'], 0.5)
        self.assertAlmostEqual(r.check['twist'], r.core.twist, delta=0.1)
        m = ca_by_chain(r.build.model_unique_ids)
        self.assertTrue(all(sorted(x) == list(range(1, 81)) for x in m))
        self.assertTrue(os.path.exists(r.report) and os.path.exists(r.model))


if __name__ == '__main__':
    unittest.main()
