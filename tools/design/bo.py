#!/usr/bin/env python3
"""The AI design loop's optimiser, numpy only (design_sweep's Bayesian optimiser, tools/design/sweep.py; adapted
unchanged from the project's earlier design-loop optimiser).

  GP            Gaussian-process regression, Matern 5/2 kernel with one length scale per input (ARD), a fitted noise
                floor; hyperparameters by the log marginal likelihood (Nelder-Mead in log space from several starts),
                with the dimension-scaled log-normal prior on the length scales of Hvarfner, Hellsten and Nardi (ICML
                2024, arXiv:2402.02229): log l ~ N(sqrt(2) + log(d) / 2, 3), adopted after the first ten-seed check
                failed on Hartmann-6
  log_ei        the logarithm of expected improvement for minimisation, with Ament et al.'s (NeurIPS 2023) asymptotic
                form far below the incumbent so that the acquisition stays optimisable late in a run
  log_pof       the log probability of feasibility of constraints g(x) <= 0 modelled by GPs (Gardner et al. 2014)
  BO            constrained Bayesian optimisation in the unit cube: an initial maximin Latin hypercube, then batches
                chosen by maximising log EI + log PoF over quasi-random candidates refined by Nelder-Mead, filled by the
                kriging believer; optional low fidelity f_lo(x) evaluated exactly at every candidate, with the high
                fidelity modelled as rho f_lo(x) + delta(x) (Kennedy and O'Hagan 2000; review-ai-design.md section 4)
  cmaes         CMA-ES, the (mu/mu_w, lambda) form of Hansen's tutorial (arXiv:1604.00772), for cheap objectives
Everything random draws from numpy.random.default_rng(seed).
"""
import math

import numpy as np

SQ5 = math.sqrt(5.0)


def matern52(X1, X2, ls, sf2):
    d = (X1[:, None, :] - X2[None, :, :]) / ls
    r = np.sqrt(np.maximum((d * d).sum(-1), 0.0))
    return sf2 * (1.0 + SQ5 * r + 5.0 / 3.0 * r * r) * np.exp(-SQ5 * r)


def nelder_mead(f, x0, step=0.5, iters=300, tol=1e-9):
    n = len(x0)
    pts = [np.array(x0, float)]
    for i in range(n):
        p = np.array(x0, float)
        p[i] += step
        pts.append(p)
    vals = [f(p) for p in pts]
    for _ in range(iters):
        order = np.argsort(vals)
        pts = [pts[i] for i in order]
        vals = [vals[i] for i in order]
        if abs(vals[-1] - vals[0]) < tol * (1 + abs(vals[0])):
            break
        c = np.mean(pts[:-1], axis=0)
        xr = c + (c - pts[-1])
        fr = f(xr)
        if fr < vals[0]:
            xe = c + 2 * (c - pts[-1])
            fe = f(xe)
            pts[-1], vals[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < vals[-2]:
            pts[-1], vals[-1] = xr, fr
        else:
            xc = c + 0.5 * (pts[-1] - c)
            fc = f(xc)
            if fc < vals[-1]:
                pts[-1], vals[-1] = xc, fc
            else:
                for i in range(1, len(pts)):
                    pts[i] = pts[0] + 0.5 * (pts[i] - pts[0])
                    vals[i] = f(pts[i])
    i = int(np.argmin(vals))
    return pts[i], vals[i]


class GP:
    """zero-mean GP on standardised outputs; inputs in the unit cube"""

    def __init__(self, X, y, rng, noise_floor=1e-6, restarts=6):
        self.X = np.asarray(X, float)
        y = np.asarray(y, float)
        self.ym, self.ys = y.mean(), y.std() if y.std() > 0 else 1.0
        self.y = (y - self.ym) / self.ys
        d = self.X.shape[1]
        self.noise_floor = noise_floor
        best = None
        starts = [np.r_[np.log(0.3 * np.ones(d)), 0.0, np.log(1e-4)],
                  np.r_[(math.sqrt(2.0) + 0.5 * math.log(d)) * np.ones(d), 0.0, np.log(1e-4)]]
        for _ in range(restarts - 2):
            starts.append(np.r_[np.log(rng.uniform(0.05, 1.0, d)), rng.normal(0, 0.5), np.log(rng.uniform(1e-6, 1e-2))])
        for s in starts:
            th, v = nelder_mead(self._nll, s, step=0.7, iters=150 * (d + 2))
            if best is None or v < best[1]:
                best = (th, v)
        self._set(best[0])

    def _unpack(self, th):
        d = self.X.shape[1]
        ls = np.exp(np.clip(th[:d], math.log(0.01), math.log(100.0)))
        sf2 = math.exp(min(max(th[d], -6), 6))
        sn2 = max(math.exp(min(th[d + 1], 0.0)), self.noise_floor)
        return ls, sf2, sn2

    def _nll(self, th):
        ls, sf2, sn2 = self._unpack(th)
        K = matern52(self.X, self.X, ls, sf2) + (sn2 + 1e-8 * sf2) * np.eye(len(self.X))
        try:
            L = np.linalg.cholesky(K)
        except np.linalg.LinAlgError:
            return 1e30
        a = np.linalg.solve(L.T, np.linalg.solve(L, self.y))
        d = self.X.shape[1]
        loc = math.sqrt(2.0) + 0.5 * math.log(d)
        prior = ((np.log(ls) - loc) ** 2).sum() / (2.0 * 3.0)
        return 0.5 * self.y @ a + np.log(np.diag(L)).sum() + prior

    def _set(self, th):
        self.ls, self.sf2, self.sn2 = self._unpack(th)
        K = matern52(self.X, self.X, self.ls, self.sf2) + (self.sn2 + 1e-8 * self.sf2) * np.eye(len(self.X))
        self.L = np.linalg.cholesky(K)
        self.alpha = np.linalg.solve(self.L.T, np.linalg.solve(self.L, self.y))

    def predict(self, Xs):
        Xs = np.atleast_2d(Xs)
        Ks = matern52(Xs, self.X, self.ls, self.sf2)
        mu = Ks @ self.alpha
        v = np.linalg.solve(self.L, Ks.T)
        var = np.maximum(self.sf2 - (v * v).sum(0), 1e-12)
        return mu * self.ys + self.ym, np.sqrt(var) * self.ys


_SQRT2 = math.sqrt(2.0)
_LOG_SQRT_2PI = 0.5 * math.log(2 * math.pi)
def _erfc(x):
    """complementary error function, fractional error below 1.2e-7 (Numerical Recipes' erfcc, a Chebyshev fit)"""
    x = np.asarray(x, float)
    z = np.abs(x)
    t = 1.0 / (1.0 + 0.5 * z)
    r = t * np.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (
        0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
    return np.where(x >= 0, r, 2.0 - r)


def log_ei(mu, sd, best):
    """log expected improvement below best (minimisation), stable for z far negative"""
    z = (best - mu) / sd
    out = np.empty_like(z)
    small = z < -5.0
    zs = z[~small]
    phi = np.exp(-0.5 * zs * zs - _LOG_SQRT_2PI)
    Phi = 0.5 * _erfc(-zs / _SQRT2)
    out[~small] = np.log(np.maximum(phi + zs * Phi, 1e-300))
    zl = z[small]
    out[small] = -0.5 * zl * zl - _LOG_SQRT_2PI - 2 * np.log(-zl) + np.log1p(-3 / zl ** 2 + 15 / zl ** 4 - 105 / zl ** 6)
    return out + np.log(sd)


def log_pof(mu, sd):
    """log P(g <= 0) for a GP of a constraint g"""
    z = -mu / sd
    return np.log(np.maximum(0.5 * _erfc(-z / _SQRT2), 1e-300))


def halton(n, d, rng):
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71]
    shift = rng.random(d)
    out = np.empty((n, d))
    for j in range(d):
        b, k = primes[j], np.arange(1, n + 1)
        f, r = np.ones(n), np.zeros(n)
        kk = k.copy()
        while np.any(kk > 0):
            f = f / b
            r = r + f * (kk % b)
            kk = kk // b
        out[:, j] = (r + shift[j]) % 1.0
    return out


def maximin_lhs(n, d, rng, tries=200):
    best, bestd = None, -1
    for _ in range(tries):
        X = (np.argsort(rng.random((n, d)), axis=0) + rng.random((n, d))) / n
        D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)) + np.eye(n) * 9
        m = D.min()
        if m > bestd:
            best, bestd = X, m
    return best


class BO:
    """constrained (multi-fidelity) Bayesian optimisation in the unit cube

    f(x) -> (objective, [constraint values <= 0 feasible]) for the expensive evaluation;
    f_lo(x) -> cheap objective (optional) evaluated at every candidate
    """

    def __init__(self, f, d, rng, n_init=None, batch=1, f_lo=None, n_cand=4000, log=None):
        self.f, self.d, self.rng, self.batch, self.f_lo, self.n_cand = f, d, rng, batch, f_lo, n_cand
        self.n_init = n_init or max(2 * d, 6)
        self.X, self.Y, self.G = [], [], []
        self.log = log

    def _evaluate(self, x):
        y, g = self.f(x)
        self.X.append(np.array(x, float))
        self.Y.append(float(y))
        self.G.append(np.array(g, float) if g is not None else np.zeros(0))
        if self.log is not None:
            self.log.append({"x": list(map(float, x)), "y": float(y), "g": list(map(float, self.G[-1]))})

    def best(self):
        Y = np.array(self.Y)
        if self.G and len(self.G[0]):
            feas = np.array([np.all(g <= 0) for g in self.G])
            if feas.any():
                i = int(np.argmin(np.where(feas, Y, np.inf)))
                return self.X[i], Y[i]
        i = int(np.argmin(Y))
        return self.X[i], Y[i]

    def _models(self, X, Y):
        lo = None
        if self.f_lo is not None:
            ylo = np.array([self.f_lo(x) for x in X])
            A = np.c_[ylo, np.ones_like(ylo)]
            coef, *_ = np.linalg.lstsq(A, Y, rcond=None)
            rho, c0 = coef
            lo = (rho, c0)
            res = Y - (rho * ylo + c0)
            gp = GP(X, res, self.rng)
        else:
            gp = GP(X, Y, self.rng)
        cgps = []
        if self.G and len(self.G[0]):
            Gm = np.array(self.G)
            for j in range(Gm.shape[1]):
                cgps.append(GP(X, Gm[:, j], self.rng))
        return gp, lo, cgps

    def _predict(self, gp, lo, Xc):
        mu, sd = gp.predict(Xc)
        if lo is not None:
            ylo = np.array([self.f_lo(x) for x in Xc])
            mu = mu + lo[0] * ylo + lo[1]
        return mu, sd

    def step(self):
        if len(self.X) < self.n_init:
            for x in maximin_lhs(self.n_init, self.d, self.rng):
                self._evaluate(x)
            return
        X, Y = np.array(self.X), np.array(self.Y)
        pend = []
        for b in range(self.batch):
            Xb = np.vstack([X] + ([np.array(pend)] if pend else []))
            Yb = np.r_[Y, [self._fantasy] * len(pend)] if pend else Y
            gp, lo, cgps = self._models(Xb, Yb)
            best = self.best()[1]
            cand = halton(self.n_cand, self.d, self.rng)
            # local candidates around the incumbent too
            xb = self.best()[0]
            cand = np.vstack([cand, np.clip(xb + 0.05 * self.rng.standard_normal((self.n_cand // 4, self.d)), 0, 1)])

            def acq(Xc):
                mu, sd = self._predict(gp, lo, Xc)
                a = log_ei(mu, sd, best)
                for cg in cgps:
                    m, s = cg.predict(Xc)
                    a = a + log_pof(m, s)
                return a

            a = acq(cand)
            top = np.argsort(-a)[:5]
            bestx, besta = cand[top[0]], a[top[0]]
            for t in top:
                xo, vo = nelder_mead(lambda z: -acq(np.clip(z, 0, 1)[None])[0], cand[t], step=0.05, iters=60 * self.d)
                if -vo > besta:
                    bestx, besta = np.clip(xo, 0, 1), -vo
            pend.append(bestx)
            mu, _ = self._predict(gp, lo, bestx[None])
            self._fantasy = float(mu[0])  # kriging believer
        for x in pend:
            self._evaluate(x)

    def run(self, budget):
        while len(self.X) < budget:
            self.step()
        return self.best()


def cmaes(f, x0, sigma0, rng, budget, lam=None, bounds=(0.0, 1.0)):
    """minimise f over the box with CMA-ES (Hansen's tutorial, arXiv:1604.00772); returns (x, f(x), evaluations)"""
    n = len(x0)
    lam = lam or 4 + int(3 * math.log(n))
    mu = lam // 2
    w = np.log(mu + 0.5) - np.log(np.arange(1, mu + 1))
    w /= w.sum()
    mueff = 1 / (w * w).sum()
    cc, cs = (4 + mueff / n) / (n + 4 + 2 * mueff / n), (mueff + 2) / (n + mueff + 5)
    c1 = 2 / ((n + 1.3) ** 2 + mueff)
    cmu = min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((n + 2) ** 2 + mueff))
    damps = 1 + 2 * max(0, math.sqrt((mueff - 1) / (n + 1)) - 1) + cs
    chin = math.sqrt(n) * (1 - 1 / (4 * n) + 1 / (21 * n * n))
    m, sigma = np.array(x0, float), sigma0
    pc, ps, C = np.zeros(n), np.zeros(n), np.eye(n)
    B, D = np.eye(n), np.ones(n)
    best = (m.copy(), f(np.clip(m, *bounds)))
    evals, gen = 1, 0
    while evals + lam <= budget:
        z = rng.standard_normal((lam, n))
        y = z @ (B * D).T
        X = m + sigma * y
        Xc = np.clip(X, *bounds)
        fx = np.array([f(x) + 1e3 * np.sum((x - xc) ** 2) for x, xc in zip(X, Xc)])
        evals += lam
        idx = np.argsort(fx)
        if fx[idx[0]] < best[1]:
            best = (Xc[idx[0]].copy(), float(fx[idx[0]]))
        yw = (w[:, None] * y[idx[:mu]]).sum(0)
        m = m + sigma * yw
        Cih = B @ np.diag(1 / D) @ B.T
        ps = (1 - cs) * ps + math.sqrt(cs * (2 - cs) * mueff) * (Cih @ yw)
        gen += 1
        hs = np.linalg.norm(ps) / math.sqrt(1 - (1 - cs) ** (2 * gen)) < (1.4 + 2 / (n + 1)) * chin
        pc = (1 - cc) * pc + hs * math.sqrt(cc * (2 - cc) * mueff) * yw
        ymu = y[idx[:mu]]
        C = (1 - c1 - cmu) * C + c1 * (np.outer(pc, pc) + (not hs) * cc * (2 - cc) * C) + cmu * (ymu.T * w) @ ymu
        sigma *= math.exp((cs / damps) * (np.linalg.norm(ps) / chin - 1))
        C = np.triu(C) + np.triu(C, 1).T
        Dsq, B = np.linalg.eigh(C)
        D = np.sqrt(np.maximum(Dsq, 1e-20))
        if sigma * D.max() < 1e-12:
            break
    return best[0], best[1], evals
