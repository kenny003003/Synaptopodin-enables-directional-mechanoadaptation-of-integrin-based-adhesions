#!/usr/bin/env python3
"""
sensitivity_analysis.py
=======================
Parameter sensitivity of the orthogonal force-balance catch-slip detachment
model (Qu et al., "Synaptopodin enables directional mechanoadaptation of
integrin-based adhesions"). Reproduces Supplementary Tables 2-3 and the data
for Supplementary Figure 15.

Model (see Supplementary Table 1 and Methods Eqs. 7-16): N stress fibers around
an elliptical cell apply force to integrin bonds; each timestep a vertical
displacement delta is solved so the bonded fibers balance the applied
perpendicular force. Each bond's normal (N_i) and shear (S_i) load set a
catch-slip off-rate
    k_off = k_off0 * exp[ (N_i/N0) * (Ks^n/(Ks^n+S_i^n)) * (1 + C*S_i^m/(K0^m+S_i^m)) ].
Genotypes differ only in C (WT 1.5, synaptopodin-deficient 2.7).

Force balance: solved by bracketed Newton iteration until the residual
|sum(F_i sin phi_i) - F| / F is below RTOL for every attached cell at every
timestep. The script stops with an error if any solve misses that tolerance, and
prints the largest residual encountered. If fiber pre-tension alone exceeds the
applied load, the displacement is held at its lower bound, delta = 0.

Outputs
    results_local_OAT.csv : local one-at-a-time elasticities S = (dY/Y)/(dtheta/theta),
                            uniform +/-10% perturbation, for WT and KO, with
                            Monte Carlo standard errors.
    results_sobol.csv     : variance-based Sobol first-order (S1, Saltelli) and
                            total-effect (ST, Jansen) indices for WT detachment
                            (+/-30% box), with bootstrap 95% intervals.

Run:  python3 sensitivity_analysis.py
"""
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

SEED = 7
RTOL = 1e-9            # force-balance tolerance, relative to the applied force
MAX_ITER = 100

AR = 1.4               # cell aspect ratio
PHYS = dict(a=1.0/np.sqrt(AR), b=np.sqrt(AR), r0=0.3, h=0.1,
            k0=1.0e6, F0=2.5, k_off0=0.8, N0=2.5, K_s=2.5, K_0=2.5,
            n_exp=1.1, m_exp=4, N=100, dt=0.01, nt=250, DET=0.05)
C_WT, C_KO = 1.5, 2.7

# Monte Carlo sizes
R_FORCE = 10000        # cells per force evaluation when locating the operating point
R_OAT = 2000           # cells per batch, local analysis
B_OAT = 20             # independent batches, local analysis (40,000 cells in total)
NB_SOBOL = 512         # Sobol base samples
R_SOBOL = 500          # cells per Sobol model evaluation

OAT_PARAMS = ["a", "b", "r0", "h", "k0", "F0", "k_off0", "N0", "K_s", "K_0",
              "n_exp", "m_exp", "N"]
SOBOL_PARAMS = OAT_PARAMS[:-1]


# --------------------------- model -------------------------------------------
def geom(P):
    N = int(P["N"])
    theta = np.linspace(0, 2*np.pi*(N-1)/N, N)
    r = P["a"]/np.sqrt(np.cos(theta)**2 + (P["a"]/P["b"])**2*np.sin(theta)**2)
    dr = r - P["r0"]
    L0 = np.sqrt(dr**2 + P["h"]**2)
    k_i = P["k0"]*P["h"]/L0
    return dr, L0, k_i


def fiber_state(delta, dr, L0, k_i, P):
    """Fiber force and direction. sin(phi) = hpd/L_f, cos(phi) = dr/L_f."""
    hpd = (P["h"] + delta)[:, None]
    L_f = np.sqrt(dr**2 + hpd**2)
    F_i = P["F0"] + k_i*P["h"]*(L_f/L0 - 1.0)
    return F_i, hpd/L_f, dr/L_f, L_f


def solve_delta(delta, dr, L0, k_i, P, bonded, F):
    """Solve the vertical force balance for each cell (row of `bonded`).

    The vertical fiber force increases monotonically with delta, so the root is
    unique; Newton steps that leave the current bracket are replaced by bisection.
    Returns delta, the largest relative residual, and the number of cells held at
    delta = 0 because pre-tension alone exceeds the applied force.
    """
    F_i, sinphi, _, _ = fiber_state(np.zeros_like(delta), dr, L0, k_i, P)
    at_bound = np.sum(F_i*sinphi*bonded, axis=1) >= F
    delta = np.where(at_bound, 0.0, delta)
    lo, hi = np.zeros_like(delta), np.full_like(delta, np.inf)
    for _ in range(MAX_ITER):
        F_i, sinphi, cosphi, L_f = fiber_state(delta, dr, L0, k_i, P)
        resid = np.sum(F_i*sinphi*bonded, axis=1) - F
        rel = np.where(at_bound, 0.0, np.abs(resid)/F)
        if rel.max() <= RTOL:
            return delta, rel.max(), int(at_bound.sum())
        slope = np.sum((k_i*P["h"]/L0*sinphi**2 + F_i*cosphi**2/L_f)*bonded, axis=1)
        lo = np.where(resid < 0, delta, lo)
        hi = np.where(resid > 0, delta, hi)
        new = delta - resid/slope
        outside = (new < lo) | (new > hi)
        bisect = np.where(np.isfinite(hi), 0.5*(lo + hi), 2.0*lo + 1e-6)
        new = np.where(outside, bisect, new)
        delta = np.where(rel <= RTOL, delta, new)
    raise RuntimeError(f"force balance not converged: residual {rel.max():.2e} > {RTOL:.0e}")


def simulate(C, F, P, R, seed):
    """Detached fraction of R Monte Carlo cells at applied force F.

    Returns (fraction, largest relative residual, fraction of solves at delta = 0).
    The same seed gives the same random numbers, so parameter perturbations are
    compared on common random numbers.
    """
    rng = np.random.default_rng(seed)
    N, dt = int(P["N"]), P["dt"]
    dr, L0, k_i = geom(P)
    Ksn, K0m = P["K_s"]**P["n_exp"], P["K_0"]**P["m_exp"]
    bonded = np.ones((R, N), dtype=bool)
    delta = np.zeros(R)
    alive = np.arange(R)                  # cells still attached
    worst, n_bound, n_solve = 0.0, 0, 0
    for _ in range(int(P["nt"])):
        u = rng.random((R, N))[alive]     # draw for all cells to keep streams aligned
        delta, res, nb = solve_delta(delta, dr, L0, k_i, P, bonded, F)
        worst, n_bound, n_solve = max(worst, res), n_bound + nb, n_solve + len(alive)
        F_i, sinphi, cosphi, _ = fiber_state(delta, dr, L0, k_i, P)
        N_i, S_i = F_i*sinphi, F_i*cosphi
        arg = (N_i/P["N0"])*(Ksn/(Ksn + S_i**P["n_exp"])) \
            * (1 + C*S_i**P["m_exp"]/(K0m + S_i**P["m_exp"]))
        prob = 1 - np.exp(-P["k_off0"]*np.exp(np.minimum(arg, 700.0))*dt)
        bonded &= u > prob
        keep = bonded.mean(1) >= P["DET"]
        bonded, delta, alive = bonded[keep], delta[keep], alive[keep]
        if len(alive) == 0:
            break
    return 1.0 - len(alive)/R, worst, n_bound/n_solve


def _job(args):
    return simulate(*args)


def run(pool, jobs, stats, chunksize=1):
    out = np.array(list(pool.map(_job, jobs, chunksize=chunksize)))
    stats["worst"] = max(stats["worst"], out[:, 1].max())
    stats["bound"] = max(stats["bound"], out[:, 2].max())
    return out[:, 0]


# --------------------------- analyses ----------------------------------------
def operating_force(pool, stats, target=0.50, lo=5.0, hi=320.0):
    """Applied force at which the knockout reaches the target detachment."""
    for _ in range(14):
        mid = np.sqrt(lo*hi)
        y = run(pool, [(C_KO, mid, PHYS, R_FORCE//10, (SEED, 0, i)) for i in range(10)],
                stats).mean()
        lo, hi = (mid, hi) if y < target else (lo, mid)
    return np.sqrt(lo*hi)


def local_oat(pool, F, stats):
    variants = [("base", 0.0, PHYS)]
    for p in OAT_PARAMS:
        for s in (0.9, 1.1):
            v = int(round(PHYS[p]*s)) if p == "N" else PHYS[p]*s
            variants.append((p, v, dict(PHYS, **{p: v})))
    jobs = [(C, F, P, R_OAT, (SEED, 1, b)) for C in (C_WT, C_KO)
            for _, _, P in variants for b in range(B_OAT)]
    Y = run(pool, jobs, stats).reshape(2, len(variants), B_OAT)
    rows = []
    for j, p in enumerate(OAT_PARAMS):
        ilo, ihi = 1 + 2*j, 2 + 2*j
        rel_step = (variants[ihi][1] - variants[ilo][1])/PHYS[p]
        row = dict(param=p)
        for g, name in enumerate(("WT", "KO")):
            d = (Y[g, ihi] - Y[g, ilo])/Y[g, 0].mean()/rel_step
            row[f"S_{name}"] = d.mean()
            row[f"SE_{name}"] = d.std(ddof=1)/np.sqrt(B_OAT)
        rows.append(row)
    df = pd.DataFrame(rows).sort_values("S_WT", key=lambda s: s.abs(), ascending=False)
    return df, Y[0, 0].mean(), Y[1, 0].mean()


def sobol(pool, F, stats, n_boot=2000):
    d = len(SOBOL_PARAMS)
    base = np.array([PHYS[p] for p in SOBOL_PARAMS])
    rng = np.random.default_rng((SEED, 2))
    A = base*(0.7 + 0.6*rng.random((NB_SOBOL, d)))
    B = base*(0.7 + 0.6*rng.random((NB_SOBOL, d)))
    blocks = [A, B]
    for j in range(d):
        AB = A.copy()
        AB[:, j] = B[:, j]
        blocks.append(AB)
    # A and AB share random numbers row by row; B uses its own.
    jobs = [(C_WT, F, dict(PHYS, **dict(zip(SOBOL_PARAMS, X[i]))), R_SOBOL,
             (SEED, 4 if k == 1 else 3, i))
            for k, X in enumerate(blocks) for i in range(NB_SOBOL)]
    Y = run(pool, jobs, stats, chunksize=8).reshape(d + 2, NB_SOBOL)

    def indices(ix):
        fA, fB, fAB = Y[0, ix], Y[1, ix], Y[2:][:, ix]
        fAll = np.concatenate([fA, fB])
        var = fAll.var(ddof=1)
        return (np.mean((fB - fAll.mean())*(fAB - fA), axis=1)/var,
                np.mean((fA - fAB)**2, axis=1)/(2*var))

    S1, ST = indices(np.arange(NB_SOBOL))
    boot = np.array([indices(rng.integers(0, NB_SOBOL, NB_SOBOL)) for _ in range(n_boot)])
    q = np.quantile(boot, [0.025, 0.975], axis=0)
    return pd.DataFrame(dict(param=SOBOL_PARAMS, S1=S1, ST=ST,
                             S1_lo=q[0, 0], S1_hi=q[1, 0], ST_lo=q[0, 1], ST_hi=q[1, 1])
                        ).sort_values("ST", ascending=False)


def main():
    t0 = time.time()
    stats = dict(worst=0.0, bound=0.0)
    workers = max(1, (os.cpu_count() or 2) - 1)
    with ProcessPoolExecutor(workers) as pool:
        print(f"Using {workers} worker processes")
        F = operating_force(pool, stats)
        print(f"Operating force (KO ~ 50% detachment): F = {F:.2f}  [{time.time()-t0:.0f} s]",
              flush=True)

        dfO, wt, ko = local_oat(pool, F, stats)
        dfO.to_csv("results_local_OAT.csv", index=False, float_format="%.6g")
        print(f"  WT = {100*wt:.1f}%   KO = {100*ko:.1f}%   gap = {100*(ko-wt):+.1f} pp")
        print("\nLocal one-at-a-time sensitivity (+/-10%)")
        print(dfO.to_string(index=False, float_format=lambda v: f"{v:+.2f}"))
        print(f"  -> results_local_OAT.csv  [{time.time()-t0:.0f} s]", flush=True)

        dfS = sobol(pool, F, stats)
        dfS.to_csv("results_sobol.csv", index=False, float_format="%.6g")
        print("\nSobol indices (+/-30% box, WT)")
        print(dfS.to_string(index=False, float_format=lambda v: f"{v:+.3f}"))
        print(f"  -> results_sobol.csv  [{time.time()-t0:.0f} s]")

    print(f"\nLargest relative force-balance residual: {stats['worst']:.1e} (tolerance {RTOL:.0e})")
    print(f"Largest share of solves held at delta = 0 in any run: {100*stats['bound']:.1f}%")


if __name__ == "__main__":
    main()
