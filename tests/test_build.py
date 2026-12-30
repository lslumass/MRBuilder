"""End-to-end builds on small systems. Offline; run with: python -m unittest"""
import tempfile
import unittest

import numpy as np
from scipy.spatial import cKDTree

from mrbuilder import build
from mrbuilder.constants import AA1TO3
from tests.util import (domain, linker, moved, read_built, rmsd_after_fit, write_input, write_model)

N_HEAVY = dict(G=4, A=5, S=6, C=6, T=7, V=7, P=7, I=8, L=8, N=8, D=8, M=8, Q=9, E=9, K=9, H=10, F=11, R=11, Y=12, W=14)


class Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def run_build(self, residues, missing, sequence=None, out='out.pdb', **options):
        pdb, ali = write_input(self.dir, residues, missing, sequence=sequence)
        options.setdefault('jobs', 1)
        return build(pdb=pdb, ali=ali, out=f'{self.dir}/{out}', workdir=self.dir, verbose=False, **options)

    def check_model(self, result, sequence):
        """Complete, right residue types, sound peptide bonds, L residues, no severe clash."""
        m = read_built(result.model)
        self.assertEqual(sorted(m), list(range(1, len(sequence) + 1)))
        for num, one in enumerate(sequence, 1):
            name, atoms = m[num]
            self.assertEqual(name, AA1TO3[one], f'residue {num}')
            heavy = len([a for a in atoms if a != 'OXT'])
            self.assertEqual(heavy, N_HEAVY[one], f'{name}{num}: {sorted(atoms)}')
            if one != 'G':
                n, ca, c, cb = (atoms[a] for a in ('N', 'CA', 'C', 'CB'))
                self.assertGreater(np.dot(np.cross(n - ca, c - ca), cb - ca), 0.5, f'{name}{num} is not L')
        for num in range(1, len(sequence)):
            d = np.linalg.norm(m[num][1]['C'] - m[num + 1][1]['N'])
            self.assertAlmostEqual(d, 1.33, delta=0.16, msg=f'C-N {num}-{num + 1}')
        xyz = np.array([x for num in m for x in m[num][1].values()])
        res = np.array([num for num in m for _ in m[num][1]])
        i, j = cKDTree(xyz).query_pairs(1.7, output_type='ndarray').T
        far = np.abs(res[i] - res[j]) > 1
        self.assertFalse(far.any(), sorted({(int(a), int(b)) for a, b in zip(res[i][far], res[j][far])}))
        return m


class TestCoil(Case):
    def test_loop_and_tails(self):
        res = domain('A')
        seq = ''.join(r[0] for r in res)
        missing = set(range(1, 8)) | set(range(34, 41)) | set(range(100, 109))
        r = self.run_build(res, missing)
        m = self.check_model(r, seq)
        self.assertEqual(len(r.segments), 3)
        self.assertEqual(r.rigid_bodies, [])
        hinge = {8, 33, 41, 99}                       # may bend next to a gap
        for num in set(m) - missing - hinge:
            for a, x in res[num - 1][2].items():
                self.assertLess(np.abs(m[num][1][a] - x).max(), 0.002, f'deposited {num} {a} moved')

    def test_same_result_for_any_number_of_workers(self):
        res, missing = domain('A'), set(range(1, 8)) | set(range(34, 41)) | set(range(100, 109))
        out = []
        for jobs in (1, 3):
            r = self.run_build(res, missing, out=f'j{jobs}.pdb', jobs=jobs)
            with open(r.model) as fh:
                out.append(fh.read())
        self.assertEqual(*out)


class TestTemplates(Case):
    def test_long_loop_is_copied(self):
        res = domain('A')
        missing = set(range(28, 44))                                  # 16 residues inside the domain
        write_model(f'{self.dir}/models', moved(res), [(1, len(res))])
        r = self.run_build(res, missing, missing_model='template', template_dir=f'{self.dir}/models')
        m = self.check_model(r, ''.join(x[0] for x in res))
        for num in missing:                                          # the true coordinates come back
            for a, x in res[num - 1][2].items():
                self.assertLess(np.linalg.norm(m[num][1][a] - x), 0.05, f'{num} {a}')
        self.assertEqual([b['source'] for b in r.rigid_bodies], ['crystal+template'])

    def test_mutation_in_a_copied_loop(self):
        res = domain('A')
        write_model(f'{self.dir}/models', moved(res), [(1, len(res))])
        seq = [x[0] for x in res]
        seq[34] = 'A' if seq[34] != 'A' else 'S'
        r = self.run_build(res, set(range(28, 44)), sequence=''.join(seq), missing_model='template',
                           template_dir=f'{self.dir}/models')
        m = self.check_model(r, ''.join(seq))
        self.assertLess(np.linalg.norm(m[35][1]['CA'] - res[34][2]['CA']), 0.05)

    def test_bad_junction_is_trimmed_and_rebuilt(self):
        res = domain('A')
        missing = set(range(28, 44))
        model = moved(res)
        for num in (28, 29):                                         # template ends that cannot join
            one, name, at = model[num - 1]
            model[num - 1] = (one, name, {a: x + np.array([1.2, 0.8, -0.9]) for a, x in at.items()})
        write_model(f'{self.dir}/models', model, [(1, len(res))])
        r = self.run_build(res, missing, missing_model='template', template_dir=f'{self.dir}/models')
        m = self.check_model(r, ''.join(x[0] for x in res))
        for num in range(32, 44):
            self.assertLess(np.linalg.norm(m[num][1]['CA'] - res[num - 1][2]['CA']), 0.05, f'{num}')

    def fused(self, tail):
        """barnase - linker - barstar [- linker - rest of barnase]"""
        a, d = domain('A'), domain('D')
        if tail:
            full = a + linker(14) + d
            dom = (len(a) + 15, len(a) + 14 + len(d))
            groups = [(1, len(a)), dom]
        else:                                                        # barstar inserted in a barnase loop
            full = a[:63] + linker(14) + d + linker(14) + a[63:]
            dom = (63 + 15, 63 + 14 + len(d))
            groups = [(1, 59), dom, (dom[1] + 19, len(full))]         # the loop itself is flexible
        model = [x if x[2] is None else y for x, y in zip(full, moved(full))]
        return full, model, groups, dom

    def check_domain(self, m, model, dom, skip=()):
        P, Q = [], []
        for num in range(dom[0], dom[1] + 1):
            for a, x in model[num - 1][2].items():
                if num in skip and a not in ('N', 'CA', 'C'):
                    continue
                if a != 'O' or dom[0] < num < dom[1]:                # O at the edges follows the new bond
                    P.append(x)
                    Q.append(m[num][1][a])
        self.assertLess(rmsd_after_fit(P, Q), 0.02)

    def test_domain_in_a_tail(self):
        full, model, groups, dom = self.fused(tail=True)
        write_model(f'{self.dir}/models', model, groups)
        r = self.run_build(full, set(range(109, len(full) + 1)), missing_model='template',
                           template_dir=f'{self.dir}/models')
        m = self.check_model(r, ''.join(x[0] for x in full))
        self.check_domain(m, model, dom)
        placed = [b for b in r.rigid_bodies if b['source'] == 'template']
        self.assertEqual([(b['segment'], b['residues']) for b in placed], [('P001', f'{dom[0]}-{dom[1]}')])

    def test_domain_inside_a_loop(self):
        full, model, groups, dom = self.fused(tail=False)
        write_model(f'{self.dir}/models', model, groups)
        r = self.run_build(full, set(range(60, groups[2][0])), missing_model='template',
                           template_dir=f'{self.dir}/models')
        m = self.check_model(r, ''.join(x[0] for x in full))
        self.check_domain(m, model, dom)

    def test_mutations_in_a_placed_domain(self):
        full, model, groups, dom = self.fused(tail=True)
        write_model(f'{self.dir}/models', model, groups)
        seq = [x[0] for x in full]
        new = {}
        for off, one in ((20, 'F'), (40, 'G'), (60, 'K')):            # larger, none, charged
            num = dom[0] + off
            self.assertNotEqual(seq[num - 1], one)
            seq[num - 1] = new[num] = one
        r = self.run_build(full, set(range(109, len(full) + 1)), sequence=''.join(seq),
                           missing_model='template', template_dir=f'{self.dir}/models')
        m = self.check_model(r, ''.join(seq))
        self.check_domain(m, model, dom, skip=new)

    def test_unrelated_model_is_not_used(self):
        write_model(f'{self.dir}/models', domain('D'), [(1, 89)])
        res = domain('A')
        r = self.run_build(res, set(range(100, 109)), missing_model='template', template_dir=f'{self.dir}/models')
        self.check_model(r, ''.join(x[0] for x in res))
        self.assertEqual(r.rigid_bodies, [])


class TestRelax(Case):
    def test_relax_removes_a_clash(self):
        from mrbuilder import relax
        res = domain('A')
        one, name, at = res[53]
        far = max(at, key=lambda k: np.linalg.norm(at[k] - at['CA']))
        near = min((x for i, r in enumerate(res) if abs(i - 53) > 2 for x in r[2].values()),
                   key=lambda x: np.linalg.norm(x - at[far]))
        res[53] = (one, name, {**at, far: near + np.array([0.6, 0.5, 0.4])})      # push an atom onto another
        pdb, _ = write_input(self.dir, res, set())
        out = relax(pdb, f'{self.dir}/relaxed.pdb', verbose=False)
        self.check_model(type('R', (), {'model': out}), ''.join(x[0] for x in res))


if __name__ == '__main__':
    unittest.main()
