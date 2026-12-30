"""Geometry constants, sampling parameters and small lookups."""


BOND_C_N, BOND_N_CA, BOND_CA_C, BOND_C_O = 1.329, 1.458, 1.525, 1.231
ANG_CA_C_N, ANG_C_N_CA, ANG_N_CA_C, ANG_CA_C_O = 116.2, 121.7, 111.2, 120.5
OMEGA_TRANS = 180.0
DEFAULT_ROTAMER_BUDGET = 4000
SELF_CLASH_CUTOFF = 2.7

# (phi, psi, weight) basins used for sampling AND for the MC Ramachandran prior
RAMA_DEFAULT = [(-120, 130, 0.55), (-75, 145, 0.35), (-90, 0, 0.08), (-60, -45, 0.02)]
RAMA_EXTENDED = [(-125, 135, 0.70), (-78, 148, 0.25), (-95, 20, 0.05)]
RAMA_SIGMA = 12.0          # sampling spread (deg)
RAMA_PRIOR_SIGMA = 25.0    # prior width used by the MC energy (deg)

# Soft "room for the side chain" radius around CB, by residue type.
CB_BUFFER = {**{a: 4.5 for a in 'WYFR'}, **{a: 3.8 for a in 'KMQEHL'},
             **{a: 3.2 for a in 'IVTPNDC'}}
CB_BUFFER_DEFAULT = 2.5

# A tail atom can be at most ~3.8 A/residue from the anchor CA, plus side chain.
REPORT_TOL = 0.1          # overlaps below this (A) are reported as clean
REACH_PER_RES = 3.8
REACH_MARGIN = 10.0

# Segments with more mobile atoms than this use neighbour searches instead of
# dense all-pairs arrays, and tails apply MC moves as rigid rotations. 0: every
# segment (same scores; only floating-point rounding differs from the dense code).
BIG_SEGMENT_ATOMS = 0
SIDECHAIN_REACH = 10.0     # max side-chain atom distance from its CA (A), with margin
GROW_REACH = 6.0           # max candidate-atom distance from the previous chain atom (A), with margin
CROP_GROW_MARGIN = 20.0    # extra radius when a segment reached beyond its crop
TAIL_CROP_PER_RES = 2.0    # first crop of a tail: max(--crop-reach, this * residues + margin)
TAIL_CROP_MARGIN = 20.0    #   (built tails reach ~1.7 A per residue from their anchor)
AA3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    'MSE': 'M', 'SEC': 'U', 'PYL': 'O',
}
AA1TO3 = {v: k for k, v in AA3TO1.items() if k not in ('MSE', 'SEC', 'PYL')}


def aa3(aa1):
    return AA1TO3.get(aa1, 'ALA')


BACKBONE = ('N', 'CA', 'C', 'O')


def _ranges(nums):
    """[1,2,3,7,8] -> '1-3,7-8'"""
    nums = sorted(nums)
    if not nums:
        return ''
    out, a, p = [], nums[0], nums[0]
    for x in nums[1:]:
        if x != p + 1:
            out.append(f"{a}-{p}" if p > a else f"{a}")
            a = x
        p = x
    out.append(f"{a}-{p}" if p > a else f"{a}")
    return ','.join(out)
