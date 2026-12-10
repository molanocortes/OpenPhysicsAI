#!/usr/bin/env python3
"""optim.py - the samplers and the derivative-free optimiser of design_sweep, pure Python (no numpy).

  lhs_unit, lhs_maximin   Latin hypercube samples in the unit cube: exactly one point in each of the n strata of every
                          axis (McKay, Beckman and Conover 1979); maximin keeps the best of several by the smallest
                          distance between two points
  grid_levels             evenly spaced levels of a range (geometric on request, distinct integers on request)
  jacobi_eigh             eigenvalues and vectors of a small symmetric matrix by cyclic Jacobi rotations
  cmaes                   CMA-ES, the (mu/mu_w, lambda) form of Hansen's tutorial (arXiv:1604.00772), with the weights,
                          step-size control and rank-one and rank-mu updates of the tutorial; a sample outside the unit cube is drawn
                          again (twelve tries), then clipped and ranked after every sample inside. It uses only the ranks of
                          the offspring, so a constrained problem is ranked by Deb's rule (Deb 2000): feasible by
                          objective, then infeasible by violation, then failed evaluations.

The Bayesian optimiser (Gaussian process, expected improvement, probability of feasibility) is bo.py and needs numpy.
"""
import math
import random


def lhs_unit(n, d, rng, centred=False):
    """n points in [0,1)^d; in every axis the points fall in n different strata [k/n, (k+1)/n)"""
    cols = []
    for _ in range(d):
        perm = list(range(n))
        rng.shuffle(perm)
        cols.append([(perm[i] + (0.5 if centred else rng.random())) / n for i in range(n)])
    return [[cols[j][i] for j in range(d)] for i in range(n)]


def lhs_maximin(n, d, rng, tries=50):
    best, bestd = None, -1.0
    for _ in range(max(1, tries)):
        X = lhs_unit(n, d, rng)
        m = min((sum((a - b) ** 2 for a, b in zip(X[i], X[j])) for i in range(n) for j in range(i)), default=0.0)
        if m > bestd:
            best, bestd = X, m
    return best


def grid_levels(lo, hi, n, log=False, integer=False):
    """n levels from lo to hi inclusive (fewer for an integer range with fewer integers)"""
    if integer:
        lo, hi = math.ceil(lo - 1e-9), math.floor(hi + 1e-9)
        n = min(n, hi - lo + 1)
    if n <= 1:
        return [lo if not log else math.sqrt(lo * hi)] if not integer else [lo]
    out = []
    for k in range(n):
        u = k / (n - 1)
        v = math.exp(math.log(lo) + u * (math.log(hi) - math.log(lo))) if log else lo + u * (hi - lo)
        out.append(int(round(v)) if integer else v)
    if integer:
        out = sorted(set(out))
    else:
        out[0], out[-1] = lo, hi  # the ends exactly, whatever the rounding of the middle
    return out


def jacobi_eigh(A, sweeps=80):
    """(eigenvalues, V) of the symmetric matrix A (list of lists), V's columns the eigenvectors, A = V diag(w) V^T"""
    n = len(A)
    a = [list(map(float, r)) for r in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(sweeps):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(i))
        if off < 1e-26:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-300:
                    continue
                th = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + math.sqrt(th * th + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(n):
                    kp, kq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * kp - s * kq, s * kp + c * kq
                for k in range(n):
                    pk, qk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * pk - s * qk, s * pk + c * qk
                for k in range(n):
                    kp, kq = V[k][p], V[k][q]
                    V[k][p], V[k][q] = c * kp - s * kq, s * kp + c * kq
    return [a[i][i] for i in range(n)], V


def cmaes(evaluate, n, rng, budget, x0=None, sigma0=0.3, popsize=None, stop=lambda: False):
    """Minimise over the unit cube [0,1]^n by CMA-ES.

    evaluate(points) -> list of sort keys, one per point (smaller is better; any comparable tuples). The points are
    clipped into the cube before they are handed over. At most `budget` points are evaluated; stop() ends the run
    early. Returns the number of points evaluated."""
    lam = popsize or 4 + int(3 * math.log(n))
    lam = max(lam, 4)
    mu = lam // 2
    w = [math.log(mu + 0.5) - math.log(i + 1) for i in range(mu)]
    sw = sum(w)
    w = [x / sw for x in w]
    mueff = 1.0 / sum(x * x for x in w)
    cc = (4 + mueff / n) / (n + 4 + 2 * mueff / n)
    cs = (mueff + 2) / (n + mueff + 5)
    c1 = 2 / ((n + 1.3) ** 2 + mueff)
    cmu = min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((n + 2) ** 2 + mueff))
    damps = 1 + 2 * max(0.0, math.sqrt((mueff - 1) / (n + 1)) - 1) + cs
    chin = math.sqrt(n) * (1 - 1 / (4 * n) + 1 / (21 * n * n))
    m = list(x0) if x0 is not None else [0.5] * n
    sigma = sigma0
    pc, ps = [0.0] * n, [0.0] * n
    C = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    B = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    D = [1.0] * n
    evals, gen = 0, 0

    def clip(x):
        return [min(1.0, max(0.0, v)) for v in x]

    while evals < budget and not stop():
        k = min(lam, budget - evals)
        zs, ys, xs = [], [], []
        for _ in range(k):
            for attempt in range(12):  # a sample outside the cube is drawn again; the last try is clipped
                z = [rng.gauss(0, 1) for _ in range(n)]
                y = [sum(B[i][j] * D[j] * z[j] for j in range(n)) for i in range(n)]
                x = [m[i] + sigma * y[i] for i in range(n)]
                if all(0.0 <= v <= 1.0 for v in x):
                    break
            zs.append(z), ys.append(y), xs.append(x)
        cl = [clip(x) for x in xs]
        keys = evaluate(cl)
        evals += k
        if k < lam or stop():
            break  # a last short generation is evaluated for its points but not used to adapt
        # a point still outside the cube was evaluated at its clipped copy; it ranks after every point inside, by distance
        dist = [sum((a - b) ** 2 for a, b in zip(xs[i], cl[i])) for i in range(lam)]
        order = sorted(range(lam), key=lambda i: (1, dist[i]) if dist[i] > 0.0 else (0, keys[i]))
        sel = order[:mu]
        yw = [sum(w[r] * ys[sel[r]][i] for r in range(mu)) for i in range(n)]
        m = [m[i] + sigma * yw[i] for i in range(n)]
        # C^(-1/2) yw = B diag(1/D) B^T yw
        bt = [sum(B[i][j] * yw[i] for i in range(n)) / D[j] for j in range(n)]
        cinv = [sum(B[i][j] * bt[j] for j in range(n)) for i in range(n)]
        ps = [(1 - cs) * ps[i] + math.sqrt(cs * (2 - cs) * mueff) * cinv[i] for i in range(n)]
        gen += 1
        nps = math.sqrt(sum(v * v for v in ps))
        hs = 1.0 if nps / math.sqrt(1 - (1 - cs) ** (2 * gen)) < (1.4 + 2 / (n + 1)) * chin else 0.0
        pc = [(1 - cc) * pc[i] + hs * math.sqrt(cc * (2 - cc) * mueff) * yw[i] for i in range(n)]
        for i in range(n):
            for j in range(n):
                rmu = sum(w[r] * ys[sel[r]][i] * ys[sel[r]][j] for r in range(mu))
                C[i][j] = ((1 - c1 - cmu) * C[i][j] + c1 * (pc[i] * pc[j] + (1 - hs) * cc * (2 - cc) * C[i][j]) + cmu * rmu)
        sigma *= math.exp((cs / damps) * (nps / chin - 1))
        for i in range(n):
            for j in range(i):
                C[i][j] = C[j][i] = 0.5 * (C[i][j] + C[j][i])
        ev, B = jacobi_eigh(C)
        D = [math.sqrt(max(e, 1e-20)) for e in ev]
        if sigma * max(D) < 1e-12 or sigma > 1e6:
            break
    return evals
