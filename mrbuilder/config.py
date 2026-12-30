"""All settings and their defaults (the command line reads its defaults here)."""

import dataclasses
import os
from typing import List, Optional

CHOICES = {
    'nucleic_mode': ('copy', 'drop'),
    'missing_model': ('coil', 'template'),
    'tail_mode': ('extended', 'default'),
    'relax': ('none', 'local', 'built', 'all'),
}


@dataclasses.dataclass
class Config:
    """All settings of a build, with their defaults.

    Each field is the command-line option of the same name (``--long-tail``
    is ``long_tail``). Values are checked when the object is created.
    ``jobs=None`` becomes the number of CPUs, and giving ``template`` or
    ``template_map`` sets ``missing_model`` to ``'template'``.
    """
    # general
    seed: int = 0
    jobs: Optional[int] = None              # parallel workers; None: all CPUs
    keep_intermediate: bool = False
    # Phase 1: assembly + alignment
    assembly_id: Optional[str] = None
    asu: bool = False
    nucleic_mode: str = 'copy'
    # templates
    missing_model: str = 'coil'
    template: Optional[List[str]] = None
    template_dir: Optional[str] = None      # None: <workdir>/templates
    template_map: Optional[str] = None
    plddt_cut: float = 70.0
    pae_cut: float = 8.0
    min_domain: int = 20
    gap_fill: int = 8
    min_anchor: int = 10
    template_rmsd: float = 3.0
    # Phase 2: missing atoms
    no_crop: bool = False
    crop_margin: float = 10.0
    # Phase 3: loops and tails
    tail_mode: str = 'extended'
    hinge: int = 1
    hinge_cap: float = 30.0
    hinge_k: float = 40.0
    closure_tol: float = 0.08
    ccd_sweeps: int = 300
    clash_radius: float = 2.2
    cb_scale: float = 1.0
    attempts: int = 8
    candidates: int = 12
    retries: int = 40
    backtrack: int = 3
    mc_steps: int = 5000
    mc_t_start: float = 1.0
    mc_t_end: float = 0.01
    mc_sigma: float = 15.0
    w_rama: float = 0.1
    w_bulk: float = 1.0
    ignore_water: bool = False
    long_tail: int = 150
    crop_reach: float = 60.0
    rotamer_budget: int = 4000
    # Phase 4: relaxation
    relax: str = 'none'
    relax_sigma: float = 2.7
    relax_detect: float = 2.5
    relax_k: float = 1000.0
    relax_shell: int = 1

    def __post_init__(self):
        for name, allowed in CHOICES.items():
            if getattr(self, name) not in allowed:
                raise ValueError(f"{name}={getattr(self, name)!r}: choose from {', '.join(allowed)}")
        if self.jobs is None:
            self.jobs = os.cpu_count() or 1
        if self.jobs < 1 or self.attempts < 1:
            raise ValueError("jobs and attempts must be at least 1")
        if isinstance(self.template, (str, os.PathLike)):
            self.template = [os.fspath(self.template)]
        elif self.template is not None:
            self.template = [os.fspath(t) for t in self.template]
        if self.assembly_id is not None:
            self.assembly_id = str(self.assembly_id)
        if self.template or self.template_map:
            self.missing_model = 'template'
