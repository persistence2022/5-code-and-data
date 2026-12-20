from pathlib import Path
import argparse, csv, hashlib, itertools, json, math, sys
import numpy as np
from numpy.polynomial import Polynomial as Poly
RK = 90 * 0.2 ** (1 / 3)

def phi(r):
    z = np.maximum(0, np.asarray(r)) / RK
    return 1e-07 * np.where(z < 1, z ** 5, z ** 3)

def rng(c, u, v):
    x = np.asarray(c['x'])
    y = np.asarray(c['y'])
    s = np.diff(y) / np.diff(x)
    u = np.asarray(u)
    v = np.asarray(v)
    lo = np.minimum(u, v)
    hi = np.maximum(u, v)
    r = np.zeros_like(lo, dtype=float)
    for k in range(len(s)):
        r += s[k] * np.maximum(0, np.minimum(hi, x[k + 1]) - np.maximum(lo, x[k]))
    return r * np.sign(v - u)

def slope(c, x):
    j = min(np.searchsorted(c['x'], x, side='right') - 1, len(c['x']) - 2)
    return (c['y'][j + 1] - c['y'][j]) / (c['x'][j + 1] - c['x'][j])

def kernel(A, B, u, v):
    return A.get('factor', 1) * phi(rng(A, u, v)) - B.get('factor', 1) * phi(rng(B, u, v))

def edge_ext(A, B, P, Q, p, q):
    za = float(rng(A, *P)) / RK
    zb = float(rng(B, *P)) / RK
    ea = float(rng(A, *Q)) / RK
    eb = float(rng(B, *Q)) / RK
    f = A.get('factor', 1) * Poly([za, ea - za]) ** p - B.get('factor', 1) * Poly([zb, eb - zb]) ** q
    der = f.deriv()
    roots = der.roots() if np.any(der.coef) else []
    ts = [0.0, 1.0]
    for r in roots:
        if abs(np.imag(r)) <= 1e-08 and 0 < float(np.real(r)) < 1:
            ts.append(float(np.real(r)))
    pts = [P + t * (Q - P) for t in ts]
    vals = [float(kernel(A, B, *z)) for z in pts]
    return list(zip(vals, pts))

def independent_extreme(C):
    A, B = (C['A'], C['B'])
    u0, u1, v0, v1 = C['G'][:4]
    ux = sorted(set([u0, u1] + [x for x in A['x'] + B['x'] if u0 < x < u1]))
    vx = sorted(set([v0, v1] + [x for x in A['x'] + B['x'] if v0 < x < v1]))
    if len(ux) == 1:
        ux = ux * 2
    if len(vx) == 1:
        vx = vx * 2
    cand = []
    for ua, ub in zip(ux[:-1], ux[1:]):
        for va, vb in zip(vx[:-1], vx[1:]):
            if ua > vb:
                continue
            du, dv = (ub - ua, vb - va)
            if du == 0 and dv == 0:
                cand.append((float(kernel(A, B, ua, va)), np.array([ua, va])))
                continue
            if du == 0 or dv == 0:
                P = np.array([ua, va])
                Q = np.array([ub, vb])
                ts = [0.0, 1.0]
                ord0 = P[0] - P[1]
                ordd = (Q - P)[0] - (Q - P)[1]
                if ordd and 0 < -ord0 / ordd < 1:
                    ts.append(-ord0 / ordd)
                for curve in [A, B]:
                    r0 = float(rng(curve, *P))
                    r1 = float(rng(curve, *Q))
                    if r0 != r1 and 0 < (RK - r0) / (r1 - r0) < 1:
                        ts.append((RK - r0) / (r1 - r0))
                ts = sorted(set(ts))
                for l, h in zip(ts[:-1], ts[1:]):
                    P0 = P + l * (Q - P)
                    P1 = P + h * (Q - P)
                    M = (P0 + P1) / 2
                    if M[0] > M[1]:
                        continue
                    p = 5 if rng(A, *M) < RK else 3
                    q = 5 if rng(B, *M) < RK else 3
                    cand.extend(edge_ext(A, B, P0, P1, p, q))
                continue
            ra = np.array([rng(A, ua, va), -slope(A, (ua + ub) / 2) * du, slope(A, (va + vb) / 2) * dv]) / RK
            rb = np.array([rng(B, ua, va), -slope(B, (ua + ub) / 2) * du, slope(B, (va + vb) / 2) * dv]) / RK
            for p, q in itertools.product([3, 5], repeat=2):
                cons = [np.array([0, -1, 0.0]), np.array([-1, 1, 0.0]), np.array([0, 0, -1.0]), np.array([-1, 0, 1.0]), np.array([ua - va, du, -dv])]
                for r, k in [(ra, p), (rb, q)]:
                    cons.append((1 if k == 5 else -1) * (r - np.array([1, 0, 0])))
                cons = np.asarray([c / max(abs(c)) if max(abs(c)) else c for c in cons])
                verts = []
                for i, j in itertools.combinations(range(len(cons)), 2):
                    M = cons[[i, j], 1:]
                    det = np.linalg.det(M)
                    if abs(det) < 1e-14:
                        continue
                    z = np.linalg.solve(M, -cons[[i, j], 0])
                    if np.max(cons[:, 0] + cons[:, 1:] @ z) <= 2e-13:
                        if not any((np.max(abs(z - old)) < 2e-13 for old in verts)):
                            verts.append(z)
                if not verts:
                    continue
                V = np.asarray(verts)
                ctr = V.mean(axis=0)
                V = V[np.argsort(np.arctan2(V[:, 1] - ctr[1], V[:, 0] - ctr[0]))]
                P = V * np.array([du, dv]) + np.array([ua, va])
                P[:, 0] = np.clip(P[:, 0], ua, ub)
                P[:, 1] = np.clip(P[:, 1], va, vb)
                for z in P:
                    if z[0] > z[1]:
                        z[:] = z.mean()
                if len(P) == 1:
                    cand.append((float(kernel(A, B, *P[0])), P[0]))
                else:
                    for i in range(len(P)):
                        cand.extend(edge_ext(A, B, P[i], P[(i + 1) % len(P)], p, q))
    if not cand:
        raise RuntimeError(C['id'])
    vals = [z[0] for z in cand]
    return (min(vals), max(vals), len(vals))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, default=Path(__file__).with_name('boundary_cases.json'))
    parser.add_argument('--output', type=Path, required=True, help='New output directory; must not exist')
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError('Choose a new output directory')
    args.output.mkdir(parents=True)
    cases = json.loads(args.input.read_text(encoding='utf-8-sig'))
    results = []
    for c in cases:
        lower, upper, n = independent_extreme(c)
        g = c['G']
        scale = float(c['A'].get('factor', 1) * phi(rng(c['A'], g[0], g[3])) + c['B'].get('factor', 1) * phi(rng(c['B'], g[0], g[3])))
        err = max(abs(c['reference_lower'] - lower), abs(c['reference_upper'] - upper)) / max(scale, np.finfo(float).tiny)
        results.append(dict(id=c['id'], stratum=c['stratum'], reference_lower=c['reference_lower'], reference_upper=c['reference_upper'], independent_lower=lower, independent_upper=upper, scale=scale, normalized_difference=err, candidates=n, passed=bool(err <= 1e-10)))
    with (args.output / 'case_results.csv').open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=results[0])
        w.writeheader()
        w.writerows(results)
    summary = dict(python=sys.version, numpy=np.__version__, cases=len(results), failed=sum((not x['passed'] for x in results)), maximum_normalized_difference=max((x['normalized_difference'] for x in results)), criterion=1e-10, input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(), code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), scope='Full-degree polynomial extrema on the supplied support cases')
    (args.output / 'summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(json.dumps(summary, indent=2))
    if summary['failed']:
        raise SystemExit(1)
if __name__ == '__main__':
    main()
