#!/usr/bin/env python3
"""Rigid mapping  experimental framework -> st framework, from local coordination.

For every pair (experimental Y, st Y): take the Y and its six nearest O in each
structure.  For every assignment of the six st O to the six experimental O whose
bond lengths agree within 0.08 A, fit a proper rotation + translation on the seven
atoms and score it by the number of ALL 72 framework atoms that land on an st atom
of the same element.  No lattice relation is assumed.
"""
import sys, itertools, json
sys.path.insert(0, '/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2')
import numpy as np
from lib_structs import load_exp, load_st, FW

TOL = 0.45
Me, ex = load_exp(); Ms, s_el, s_fr = load_st()
e_sym = [k for n, e, f, k in ex if n in FW]
e_lab = [n for n, e, f, k in ex if n in FW]
e_el = np.array([e for n, e, f, k in ex if n in FW])
e_fr = np.array([f for n, e, f, k in ex if n in FW])
IMS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)


def mic(M, d):
    """nearest-image distances and the matching image shifts for fractional d (n,3)"""
    out_d = np.full(len(d), 1e9)
    out_s = np.zeros((len(d), 3))
    for im in IMS:
        r = np.linalg.norm((d + im) @ M, axis=1)
        better = r < out_d
        out_d[better] = r[better]
        out_s[better] = im
    return out_d, out_s


def cluster(el, fr, M, i, n=6):
    """Y i plus its n nearest O: list of (atom index, image shift)"""
    d, sh = mic(M, fr - fr[i])
    order = sorted((d[j], j) for j in range(len(el)) if el[j] == 'O')[:n]
    return [(i, np.zeros(3))] + [(j, sh[j]) for dd, j in order]


def xyz(fr, M, cl):
    return np.array([(fr[j] + sh) @ M for j, sh in cl])


def kabsch(P, Q):
    """proper rotation R minimising |R p - q| for centred P, Q"""
    H = P.T @ Q
    U_, _, Vt = np.linalg.svd(H)
    R = Vt.T @ np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U_.T))]) @ U_.T
    return R


def score(R, t):
    """number of experimental atoms mapped onto an st atom of the same element"""
    Xf = (e_fr @ Me @ R.T + t) @ np.linalg.inv(Ms)
    D = Xf[:, None, :] - s_fr[None, :, :]
    D -= np.round(D)
    r = np.linalg.norm(D @ Ms, axis=2) + 100 * (e_el[:, None] != s_el[None, :])
    dmin = r.min(1)
    ok = dmin < TOL
    return int(ok.sum()), (float(np.sqrt((dmin[ok] ** 2).mean())) if ok.any() else 9.0), dmin


eY = [i for i in range(72) if e_el[i] == 'Y']
sY = [i for i in range(72) if s_el[i] == 'Y']
results = []
for a in eY:
    ca = xyz(e_fr, Me, cluster(e_el, e_fr, Me, a))
    la = np.linalg.norm(ca[1:] - ca[0], axis=1)
    for b in sY:
        cb = xyz(s_fr, Ms, cluster(s_el, s_fr, Ms, b))
        lb = np.linalg.norm(cb[1:] - cb[0], axis=1)
        best_ab = (-1, 9.0, None, None, None)
        for p in itertools.permutations(range(6)):
            if any(abs(la[k] - lb[p[k]]) > 0.08 for k in range(6)):
                continue
            Pc = np.vstack([ca[0], ca[1:][list(p)]])   # exp Y + exp O reordered to match st
            R = kabsch(Pc - Pc[0], cb - cb[0])
            t = cb[0] - R @ Pc[0]
            n, rms, dmin = score(R, t)
            if (n, -rms) > (best_ab[0], -best_ab[1]):
                best_ab = (n, rms, R, t, dmin)
        results.append((best_ab[0], best_ab[1], a, b, best_ab[2], best_ab[3], best_ab[4]))

results.sort(key=lambda x: (-x[0], x[1]))
print(f'scoring: atoms landing on an st atom of the same element within {TOL} A (of 72)')
for n, rms, a, b, R, t, dmin in results:
    by = ', '.join(f'{e} {int(((dmin < TOL) & (e_el == e)).sum())}/{int((e_el == e).sum())}' for e in 'YOC')
    print(f'  exp Y symop {e_sym[a] + 1} -> st Y index {sY.index(b) + 1}:  {n:2d}/72  (RMS {rms:.2f}; {by})')
n, rms, a, b, R, t, dmin = results[0]
Xf = (e_fr @ Me @ R.T + t) @ np.linalg.inv(Ms)
print('\nbest mapping: lattice transform implied by R (st fractional per experimental fractional):')
print(np.round(np.linalg.inv(Ms) @ R @ Me, 4))
json.dump({'R': R.tolist(), 't': t.tolist(), 'a': int(a), 'b': int(b), 'matched': n},
          open('/tmp/transform.json', 'w'))
