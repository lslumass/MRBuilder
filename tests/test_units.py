"""Fast checks of settings, alignment files, templates and logging."""
import argparse
import contextlib
import dataclasses
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from mrbuilder import Config, build
from mrbuilder._log import one_blas_thread
from mrbuilder.alignment import _ali_chains, parse_ali
from mrbuilder.cli import main, parser
from mrbuilder.constants import _ranges
from mrbuilder.templates import TemplatePool, load_pae, rigid_groups
from tests.util import domain, moved, write_model


class TestSettings(unittest.TestCase):
    def test_cli_defaults_equal_config(self):
        args, cfg = parser().parse_args(['1ABC']), Config()
        for f in dataclasses.fields(Config):
            self.assertEqual(getattr(args, f.name), getattr(cfg, f.name), f.name)

    def test_validation(self):
        for bad in (dict(relax='yes'), dict(missing_model='x'), dict(jobs=0)):
            with self.assertRaises(ValueError):
                Config(**bad)
        for kw in ({}, dict(pdb='a.pdb'), dict(pdb='a.pdb', ali='a.ali'),
                   dict(pdb_id='1ABC', pdb='a.pdb', ali='a.ali', out='b.pdb')):
            with self.assertRaises(ValueError):
                build(verbose=False, **kw)

    def test_template_implies_template_mode(self):
        self.assertEqual(Config(template='P10515').missing_model, 'template')
        self.assertEqual(Config(template='P10515').template, ['P10515'])

    def test_cli_errors(self):
        for argv in ([], ['--pdb', 'a.pdb'], ['--pdb', 'a.pdb', '--ali', 'a.ali'], ['1ABC', '--pdb', 'x'],
                     ['--relax-only', 'a.pdb']):
            with self.assertRaises(SystemExit) as e, contextlib.redirect_stderr(io.StringIO()):
                main(argv)
            self.assertEqual(e.exception.code, 2, argv)

    def test_import_is_light_and_leaves_the_environment_alone(self):
        code = ("import os, sys; before = dict(os.environ); import mrbuilder, mrbuilder.cli; "
                "assert 'numpy' not in sys.modules; import mrbuilder.api; assert dict(os.environ) == before")
        subprocess.run([sys.executable, '-c', code], check=True)

    def test_public_names_are_not_hidden_by_modules(self):
        import mrbuilder
        import mrbuilder.api  # noqa: F401  (loads every module)
        for name in ('build', 'relax', 'Config', 'BuildResult'):
            self.assertTrue(callable(getattr(mrbuilder, name)), name)

    def test_blas_limit_is_restored(self):
        before = dict(os.environ)
        with one_blas_thread():
            self.assertIn('OMP_NUM_THREADS', os.environ)
        self.assertEqual(dict(os.environ), before)


class TestFiles(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def path(self, name):
        return os.path.join(self.dir, name)

    def test_ali_layouts_read_the_same(self):
        chains = ['ACDE' * 30, '--KLM' * 20]
        flat = '/'.join(chains) + '*'
        for k, body in enumerate((_ali_chains(chains), '\n'.join(flat[i:i + 75] for i in range(0, len(flat), 75)))):
            with open(self.path(f'{k}.ali'), 'w') as fh:
                fh.write(f'>P1;x\nsequence:x::::::::\n{body}\n')
            self.assertEqual(parse_ali(self.path(f'{k}.ali'))['x'].seq.split('/'), chains)

    def test_pae_formats(self):
        m = [[0.0, 5.0], [6.0, 0.0]]
        flat = {'residue1': [1, 1, 2, 2], 'residue2': [1, 2, 1, 2], 'distance': [0.0, 5.0, 6.0, 0.0]}
        for d in ([{'predicted_aligned_error': m}], {'pae': m}, [flat]):
            with open(self.path('p.json'), 'w') as fh:
                json.dump(d, fh)
            np.testing.assert_array_equal(load_pae(self.path('p.json')), m)

    def pool(self, **kw):
        base = dict(template_dir=self.path('models'), template=None, template_map=None)
        base.update(kw)
        ns = argparse.Namespace(**{**vars(Config()), **base})
        return TemplatePool(ns, None)

    def test_matching_and_pinning(self):
        a, d = domain('A'), domain('D')
        write_model(self.path('models'), a, [(1, len(a))], 'enzyme')
        write_model(self.path('models'), moved(d), [(1, len(d))], 'inhibitor')
        sa, sd = (''.join(r[0] for r in x) for x in (a, d))
        seqs = {'1': sa, '2': sd, '3': sa[5:90], '4': 'GS' * 40}
        got, _ = self.pool().assign(seqs)
        self.assertEqual({c: t.acc for c, t in got.items()}, {'1': 'enzyme', '2': 'inhibitor', '3': 'enzyme'})
        with open(self.path('pins.txt'), 'w') as fh:
            fh.write(f"# comment\n1  {self.path('models/inhibitor.pdb')}  # pinned\n")
        got, rows = self.pool(template_map=self.path('pins.txt')).assign(seqs)
        self.assertEqual(got['1'].acc, 'inhibitor')
        self.assertEqual([r[-1] for r in rows if r[0] == '1'], ['pinned'])


class TestDomains(unittest.TestCase):
    def test_rigid_groups(self):
        n, cfg = 100, Config()
        grp = np.array([0] * 40 + [-1] * 20 + [1] * 40)
        pae = np.where((grp[:, None] == grp[None]) & (grp[:, None] >= 0), 3.0, 25.0)
        plddt = np.where(grp >= 0, 90.0, 40.0)
        plddt[20:23] = 50.0                                          # a short dip stays in its domain
        self.assertEqual([_ranges(g) for g in rigid_groups(plddt, pae, cfg)], ['0-39', '60-99'])
        self.assertEqual([_ranges(g) for g in rigid_groups(np.full(n, 40.0), pae, cfg)], [])

    def test_ranges(self):
        self.assertEqual(_ranges([3, 1, 2, 7, 9, 10]), '1-3,7,9-10')
        self.assertEqual(_ranges([]), '')


if __name__ == '__main__':
    unittest.main()
