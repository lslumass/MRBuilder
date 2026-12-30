"""Vector geometry: NeRF placement, frames, superposition."""

import math

import numpy as np


def _cross(a, b):
    return np.stack([a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1],
                     a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2],
                     a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]], axis=-1)


def _unit(v):
    return v / np.sqrt((v * v).sum(axis=-1, keepdims=True))


def nerf(a, b, c, bond, angle_deg, torsion_deg):
    """Place D bonded to C at distance bond, with angle B-C-D = angle and dihedral
    A-B-C-D = torsion. Broadcasts over leading dimensions (batched candidates)."""
    a, b, c = np.asarray(a, float), np.asarray(b, float), np.asarray(c, float)
    t = np.radians(np.asarray(torsion_deg, float))[..., None]
    ang = math.radians(angle_deg)
    bc = _unit(c - b)
    n = _unit(_cross(b - a, bc))
    m = _cross(n, bc)
    return c + (-bond * math.cos(ang)) * bc + (bond * math.sin(ang)) * (np.cos(t) * m + np.sin(t) * n)


def place_cb(n, ca, c):
    b = ca - n
    cc = c - ca
    a = _cross(b, cc)
    return ca + (-0.58273431 * a + 0.56802827 * b - 0.54067466 * cc)


def dihedral_deg(p0, p1, p2, p3):
    b0 = np.asarray(p0, float) - np.asarray(p1, float)
    b1 = np.asarray(p2, float) - np.asarray(p1, float)
    b2 = np.asarray(p3, float) - np.asarray(p2, float)
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1, v), w), np.dot(v, w))))


def rotation_matrix(axis, angle_deg):
    """Right-handed rotation about `axis` (Rodrigues)."""
    k = np.asarray(axis, float)
    k = k / math.sqrt(float(k.dot(k)))
    th = math.radians(angle_deg)
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K.dot(K)


def residue_frame(N, CA, C):
    """Orthonormal frame (rows) of a residue from N, CA, C."""
    e1 = _unit(np.asarray(C, float) - CA)
    v = np.asarray(N, float) - CA
    e2 = _unit(v - v.dot(e1) * e1)
    return np.array([e1, e2, np.cross(e1, e2)])


def wrap_deg(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def _kabsch(P, Q):
    """R, t minimising |R p + t - q|; returns (R, t, rmsd)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = qc - R @ pc
    return R, t, float(np.sqrt((((P @ R.T + t) - Q) ** 2).sum(1).mean()))


def _frames(a, b, c):
    """Orthonormal frames (rows e1, e2, e3; origin b), batched over leading dims."""
    e1 = _unit(c - b)
    v = a - b
    e2 = _unit(v - (v * e1).sum(-1, keepdims=True) * e1)
    return np.stack([e1, e2, _cross(e1, e2)], axis=-2)


def _to_local(a, b, c, x):
    a, b, c, x = (np.asarray(v, float) for v in (a, b, c, x))
    return _frames(a, b, c).dot(x - b)


def _place_py(a, b, c, bond, cos_a, sin_a, t):
    """Scalar NeRF in plain Python (fast for one atom at a time)."""
    bx, by, bz = c[0] - b[0], c[1] - b[1], c[2] - b[2]
    ln = math.sqrt(bx * bx + by * by + bz * bz)
    bx, by, bz = bx / ln, by / ln, bz / ln
    ax, ay, az = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    nx, ny, nz = ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx
    ln = math.sqrt(nx * nx + ny * ny + nz * nz)
    nx, ny, nz = nx / ln, ny / ln, nz / ln
    mx, my, mz = ny * bz - nz * by, nz * bx - nx * bz, nx * by - ny * bx
    x = -bond * cos_a
    y, z = bond * sin_a * math.cos(t), bond * sin_a * math.sin(t)
    return (c[0] + x * bx + y * mx + z * nx, c[1] + x * by + y * my + z * ny, c[2] + x * bz + y * mz + z * nz)


def _angle_deg(a, b, c):
    v1, v2 = np.asarray(a, float) - b, np.asarray(c, float) - b
    return math.degrees(math.acos(max(-1.0, min(1.0, v1.dot(v2) / np.linalg.norm(v1) / np.linalg.norm(v2)))))
