"""Writes source/options.rst from the command-line parsers; run after changing an option:

    python docs/gen_options.py docs/source/options.rst
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from mrbuilder.cli import parser, fibril_parser

TITLES = {
    'positional arguments': None, 'options': 'General',
    'Phase 1: assembly + alignment (pdb_id mode)': 'Phase 1: assembly and alignment (PDB ID)',
    'manual mode': 'Your own structure',
    'Phase 2: missing atoms of deposited residues (PDBFixer)': 'Phase 2: missing atoms of deposited residues',
    'Missing parts: random coil or template': 'Templates',
    'Phase 3: loops and tails': 'Phase 3: loops and tails',
    'Phase 4: clash relaxation': 'Phase 4: relaxation',
    'Fibril': 'Fibril',
}

def esc(t):
    return t.replace('*', r'\*').replace('|', r'\|')

def rows(group, skip=()):
    out = []
    for a in group._group_actions:
        if isinstance(a, (argparse._HelpAction, argparse._VersionAction)) or a.dest in skip:
            continue
        if a.option_strings:
            name = a.option_strings[0]
            if a.nargs != 0:
                mv = a.metavar if a.metavar else a.dest.upper()
                name += ' ' + (' '.join(mv) if isinstance(mv, tuple) else mv)
        else:
            name = a.dest
        d = a.default
        default = '' if d is None or d is False or a.nargs == 0 or a.dest == 'jobs' else f'``{d}``'
        if a.dest == 'jobs':
            default = 'all CPUs'
        h = (a.help or '') % {'default': d, 'prog': ''}
        h = h[0].upper() + h[1:] if h else ''
        if a.choices:
            h = (h + ' ' if h else '') + '(' + ', '.join(f'``{c}``' for c in a.choices) + ')'
        out.append((f'``{name}``', default, esc(h)))
    return out

def table(group, skip=()):
    r = rows(group, skip)
    if not r:
        return ''
    s = ['.. list-table::', '   :header-rows: 1', '   :widths: 30 12 58', '', '   * - Option', '     - Default', '     - Meaning']
    for n, d, h in r:
        s += [f'   * - {n}', f'     - {d}', f'     - {h}']
    return '\n'.join(s) + '\n'

def section(title, ch='-'):
    return f'{title}\n{ch * len(title)}\n'

out = ['Options', '=======', '',
       'All options of the two commands, with their defaults. In Python each one is a',
       'keyword of :func:`~mrbuilder.api.build` or :func:`~mrbuilder.fibril.build_fibril`',
       'with the same name: ``--long-tail 200`` is ``long_tail=200``. The defaults are',
       'the fields of :class:`~mrbuilder.config.Config`.', '',
       '.. contents::', '   :local:', '   :depth: 2', '', '----', '', section('mrbuilder')]
out += ['.. code-block:: text', '', '   mrbuilder PDB_ID [options]',
        '   mrbuilder --pdb FILE --ali FILE --out FILE [options]',
        '   mrbuilder --relax-only FILE --out FILE', '']
order = ['options', 'Phase 1: assembly + alignment (pdb_id mode)', 'manual mode',
         'Missing parts: random coil or template', 'Phase 2: missing atoms of deposited residues (PDBFixer)',
         'Phase 3: loops and tails', 'Phase 4: clash relaxation']
groups = {g.title: g for g in parser()._action_groups}
for t in order:
    out += [section(TITLES[t], '~'), table(groups[t])]
out += ['----', '', section('buildfibril'), '.. code-block:: text', '', '   buildfibril STRUCTURE [options]', '',
        '``STRUCTURE`` is a PDB ID, which is downloaded, or a file (mmCIF or PDB) with the',
        'deposited fibril.', '']
fg = {g.title: g for g in fibril_parser()._action_groups}
out += [section('Fibril', '~'), table(fg['Fibril'])]
out += ['The options of ``mrbuilder`` under General, Templates, Phase 2, Phase 3 and Phase 4',
        'apply as well, with one difference: ``--relax`` is ``local`` by default.', '']
open(sys.argv[1], 'w').write('\n'.join(out))
