# MRBuilder

**M**issing **R**esidue **Builder**: build missing loops, tails and domains in protein structures, from single chains to very large assemblies.

For installation, usage and the API, see the [docs](https://mrbuilder.readthedocs.io).

- Loops, N- and C-terminal tails of any length, built around everything already in the structure
- Optional templates (AlphaFold DB, ColabFold, AlphaFold 3) for folded domains: copied where a domain is partly resolved, placed as rigid bodies on flexible linkers where it is not
- Biological assemblies straight from a PDB ID, or your own PDB file and alignment
- Parallel; without relaxation, Phase 3 gives the same result for any number of workers

![Building scheme](docs/source/_static/building_scheme.png)

## Install

```bash
git clone https://github.com/lslumass/MRBuilder.git
cd MRBuilder
pip install .
```

Needs Python 3.9 or newer. Dependencies: numpy, scipy, biopython, gemmi, openmm, pdbfixer.

## Command line

```bash
mrbuilder 6CT0 --jobs 16                                      # download, expand the assembly, fill as random coil
mrbuilder 6CT0 --missing-model template --jobs 16             # folded domains from the AlphaFold DB
mrbuilder --pdb my.pdb --ali my.ali --out filled.pdb          # your own structure
mrbuilder --pdb my.pdb --ali my.ali --out filled.pdb --template P10515,P52948
mrbuilder --pdb my.pdb --ali my.ali --out filled.pdb --missing-model template --template-dir models/
mrbuilder --relax-only filled.pdb --out relaxed.pdb           # remove close contacts
```

`mrbuilder --help` lists every option.

## Python

```python
from mrbuilder import build

if __name__ == "__main__":                 # needed: worker processes are started
    result = build("6CT0", missing_model="template", jobs=16)
    print(result.model)                    # path of the filled PDB
    print(result.flagged)                  # segments with an overlap left
    print(result.rigid_bodies[0])          # {'segment': 'P001', 'residues': '90-170', ...}
```

Every command-line option is a keyword (`--long-tail 200` is `long_tail=200`); defaults are in `mrbuilder/config.py`. Pass `verbose=False` to silence progress.

## Fibrils

`buildfibril` makes a full-length amyloid fibril from a deposited core. One deposited layer is repeated with an exact twist and rise, then the residues the deposit does not resolve (the fuzzy coat, internal loops) are built around the fixed core and relaxed.

```bash
buildfibril 6CU7 --layers 40 --jobs 16                        # twist, rise and axis from the entry
buildfibril 9W1T --uniprot P37840 --layers 40                 # entry lists only the core: full protein from UniProt
buildfibril core.cif --twist -1.05 --rise 4.81 --sequence full.fasta
buildfibril 6CU7 --core-only                                  # long core and alignment only
```

```python
from mrbuilder import build_fibril

if __name__ == "__main__":
    r = build_fibril("6CU7", layers=40, jobs=16)
    print(r.model, r.core.twist, r.core.core_ranges, r.check["ok"])
```

How the fibril is set up, all of it written to `<out>_fibril.json`:

- **Twist and rise** per layer come from the helical parameters of the entry, which are those of the map. Descriptions per half layer (such as 179.4° and 2.4 Å) are multiplied out. The coordinates are used only when the entry has none, and for the hand. `--twist` and `--rise` override; twist is negative for a left-handed fibril.
- **Axis** along z, as in cryo-EM maps; a file in another frame is rotated first. Its position comes from the symmetry operators of the entry, the symmetry between protofilaments, a fit over the layers or the map box centre (looked up at EMDB). `--axis-xy` overrides.
- **Sequence** is the one of the entry. Many entries list only the resolved core; give `--uniprot` or `--sequence` for the full protein. Residues the deposit has differently (mutations) are kept.
- **Check**: the finished model is compared with the core (core RMSD, twist, rise, protofilament spacing, chain breaks) and problems are reported.

It handles one or more protofilaments, of the same or of different proteins.

Limitations:

- **One chain per layer.** Each protofilament must be a stack of one chain per layer. A repeat along the axis of more than one chain per protofilament is not handled.
- **Ideal helix.** Every layer is an exact copy of one deposited layer, so the fibril is straight and uniform: no variation between layers, no bending, and the two ends are like the middle.
- **Single-layer entries.** An entry with one layer and no helical parameters needs `--twist` and `--rise`.
- **Core-only entries.** Many entries list only the resolved core as their sequence; the full protein then has to be given with `--uniprot` or `--sequence`.
- **NMR models.** Entries whose layers are not related by an exact screw are built with a warning; check the report.
- **Protein only.** Ligands, cofactors, lipids, nucleic acids and other non-protein parts of the deposit are left out, and chains shorter than `--min-core` residues too. Modified residues are built as the unmodified ones.
- **The coat is not a prediction.** It is a clash-free random conformation, and the same holds for internal loops.
- **Internet.** The map box centre (EMDB) and `--uniprot` need a connection; use `--offline` with `--sequence` and, if needed, `--axis-xy` on a node without one.
- **Testing.** The set-up of twist, rise and axis was checked on 77 alpha-synuclein fibrils and on a few tau and amyloid-beta entries. Other proteins should be checked with the report.

## Your own structure

The alignment is MODELLER style: a template record with `-` for each missing residue and a target record with the full sequence. Chains are in file order and separated by `/`; line breaks are free.

```
>P1;my_template
structureX:my_template::::::::
---KADVERY--ASVQ/
MKTAYIAKQR*

>P1;my_target
sequence:my_target::::::::
MSSKADVERYIGASVQ/
MKTAYIAKQR*
```

## Templates

Models are matched to chains by sequence (at least 90% identity), so file names do not matter. A model's PAE file is found by name: `<model>_pae.json`, ColabFold `*_scores_*.json`, or AlphaFold 3 `*_confidences.json`. Without one, domains are split by pLDDT alone. To force a template for some chains, use `--template-map` with lines like

```
A,B     P10515
C       models/complex_model.cif#B
```

## Output

| file | contents |
|---|---|
| `<out>.pdb` | filled structure with the deposited chain IDs |
| `<out>_unique_ids.cif` | the same with one unique ID per chain |
| `<out>_chain_ids.csv` | how the two sets of IDs correspond |
| `<out>_rigid_bodies.csv` | template mode: rigid domains per chain (`P001`, `P002`, ... in file order) |
| `<out>_template_assignment.csv` | template mode: which model was used for which chain |

## Limits

- Protein only. DNA and RNA are kept as they are; their missing nucleotides are reported, not built.
- Residues without a template are a clash-free random conformation, not a prediction.
- One template per chain, so fusions of two proteins need a model of the whole chain.
- The AlphaFold DB has no single model for some very long proteins; supply your own.
- Template domains are placed without clashes, but where they sit relative to each other is not predicted.

## Tests

```bash
python -m unittest
```

The fibril builder was also compared with 77 α-synuclein fibrils set up by hand: for the 74 with helical parameters or more than one layer, twist, rise and core residues were the same and the axis within 0.15 Å.

## License

MIT. The test structures come from PDB entries 1BRS and 6CU7. AlphaFold DB models are CC BY 4.0; cite AlphaFold if you use them.
