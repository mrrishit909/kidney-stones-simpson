"""Step 5: the project's check. Recompute everything in Python from the two raw tables, with textbook formulas, and require it to agree
with what R wrote to results/. Python has no code in common with analyze.R: Wilson intervals, the chi-square test, Fisher's exact test
(hypergeometric sums), the Mantel-Haenszel estimate and its Robins-Breslow-Greenland variance, logistic regression by Newton-Raphson on
grouped counts, the likelihood-ratio test for interaction, direct standardisation, and a bootstrap with another random generator.

    ./venv/bin/python check.py
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).parent
R = HERE / "results"
n_ok = 0


def close(label, got, want, tol, absolute=False):
    global n_ok
    n_ok += 1
    limit = tol if absolute else tol * max(1.0, abs(float(want)))
    assert abs(float(got) - float(want)) <= limit, f"{label}: recount {got} != R {want}"


def wilson(x, n):
    z, p = 1.959963984540054, x / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return 100 * (centre - half), 100 * (centre + half)


def fisher_two_sided(a, b, c, d):
    """R's definition: the sum of the probabilities of all tables, with the same margins, that are no more likely than the observed one."""
    a, b, c, d = int(a), int(b), int(c), int(d)
    r1, c1, n = a + b, a + c, a + b + c + d
    pmf = lambda x: math.comb(r1, x) * math.comb(n - r1, c1 - x) / math.comb(n, c1)
    p0 = pmf(a)
    return sum(pmf(x) for x in range(max(0, c1 - (n - r1)), min(r1, c1) + 1) if pmf(x) <= p0 * (1 + 1e-7))


def irls(X, s, n):
    """Binomial logistic regression on grouped counts by Newton-Raphson. Returns coefficients, covariance matrix and log-likelihood."""
    b = np.zeros(X.shape[1])
    for _ in range(100):
        p = 1 / (1 + np.exp(-X @ b))
        info = X.T @ (X * (n * p * (1 - p))[:, None])
        step = np.linalg.solve(info, X.T @ (s - n * p))
        b += step
        if np.abs(step).max() < 1e-12:
            break
    p = 1 / (1 + np.exp(-X @ b))
    ll = float(np.sum(s * np.log(p) + (n - s) * np.log(1 - p)))
    return b, np.linalg.inv(X.T @ (X * (n * p * (1 - p))[:, None])), ll


def tables():
    """arm1/arm2 success and n per stratum, in the order the analysis uses."""
    k = list(csv.DictReader(open(HERE / "data" / "kidney_stones.csv")))
    kid = {(r["treatment"], r["size"]): (int(r["success"]), int(r["n"])) for r in k}
    b = list(csv.DictReader(open(HERE / "data" / "berkeley.csv")))
    ber = {}
    for r in b:
        s, t = ber.get((r["gender"], r["dept"]), (0, 0))
        ber[r["gender"], r["dept"]] = (s + (r["admit"] == "Admitted") * int(r["applicants"]), t + int(r["applicants"]))
    return [("kidney", "A", "B", ["small", "large"], kid), ("berkeley", "Male", "Female", list("ABCDEF"), ber)]


def check(tag, a1, a2, strata, cells):
    s1 = np.array([cells[a1, k][0] for k in strata], float); n1 = np.array([cells[a1, k][1] for k in strata], float)
    s2 = np.array([cells[a2, k][0] for k in strata], float); n2 = np.array([cells[a2, k][1] for k in strata], float)
    K = len(strata)
    # rates and Wilson intervals
    for r in csv.DictReader(open(R / f"{tag}_rates.csv")):
        i = 0 if r["arm"] == a1 else 1
        s, n = [(s1, n1), (s2, n2)][i]
        x, m = (s.sum(), n.sum()) if r["stratum"] == "all" else (s[strata.index(r["stratum"])], n[strata.index(r["stratum"])])
        lo, hi = wilson(x, m)
        close(f"{tag} {r['arm']} {r['stratum']} n", m, r["n"], 0); close(f"{tag} {r['arm']} {r['stratum']} successes", x, r["success"], 0)
        close(f"{tag} {r['arm']} {r['stratum']} rate", 100 * x / m, r["rate"], 1e-9)
        close(f"{tag} {r['arm']} {r['stratum']} lo", lo, r["lo"], 1e-7); close(f"{tag} {r['arm']} {r['stratum']} hi", hi, r["hi"], 1e-7)
    # strata: rate gap and Fisher's exact test
    for r in csv.DictReader(open(R / f"{tag}_strata.csv")):
        k = strata.index(r["stratum"])
        close(f"{tag} {r['stratum']} gap", 100 * (s1[k] / n1[k] - s2[k] / n2[k]), r["diff_pts"], 1e-9)
        close(f"{tag} {r['stratum']} Fisher p", fisher_two_sided(s1[k], n1[k] - s1[k], s2[k], n2[k] - s2[k]), r["fisher_p"], 1e-6)
    # the mix of strata inside each arm, and each stratum's pooled rate
    for r in csv.DictReader(open(R / f"{tag}_mix.csv")):
        k = strata.index(r["stratum"]); n = n1 if r["arm"] == a1 else n2
        close(f"{tag} mix {r['arm']} {r['stratum']}", 100 * n[k] / n.sum(), r["share_pct"], 1e-9)
        close(f"{tag} stratum rate {r['stratum']}", 100 * (s1[k] + s2[k]) / (n1[k] + n2[k]), r["stratum_rate_pct"], 1e-9)
    t = json.load(open(R / f"{tag}_tests.json"))
    # crude: chi-square without continuity correction, Fisher, Woolf odds ratio
    a, b, c, d = s1.sum(), n1.sum() - s1.sum(), s2.sum(), n2.sum() - s2.sum(); N = a + b + c + d
    chi2 = N * (a * d - b * c) ** 2 / ((a + b) * (c + d) * (a + c) * (b + d))
    close(f"{tag} crude chi-square p", stats.chi2.sf(chi2, 1), t["crude_chisq_p"], 1e-7)
    close(f"{tag} crude Fisher p", fisher_two_sided(a, b, c, d), t["crude_fisher_p"], 1e-6)
    or_, se = a * d / (b * c), math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    for k, v in [("crude_or", or_), ("crude_or_lo", or_ * math.exp(-1.959963984540054 * se)), ("crude_or_hi", or_ * math.exp(1.959963984540054 * se))]:
        close(f"{tag} {k}", v, t[k], 1e-9)
    close(f"{tag} strata where arm 1 is higher", int(np.sum(s1 / n1 > s2 / n2)), t["strata_arm1_higher"], 0)
    hard = (s1 + s2) / (n1 + n2) < (s1.sum() + s2.sum()) / (n1.sum() + n2.sum())
    close(f"{tag} hard strata", hard.sum(), t["hard_strata"], 0)
    close(f"{tag} arm 1 share in hard strata", 100 * n1[hard].sum() / n1.sum(), t["arm1_share_in_hard"], 1e-9)
    close(f"{tag} arm 2 share in hard strata", 100 * n2[hard].sum() / n2.sum(), t["arm2_share_in_hard"], 1e-9)
    # Mantel-Haenszel common odds ratio with the Robins-Breslow-Greenland variance, and the Cochran-Mantel-Haenszel test
    A_, B_, C_, D_ = s1, n1 - s1, s2, n2 - s2; nn = n1 + n2
    Rk, Sk, Pk, Qk = A_ * D_ / nn, B_ * C_ / nn, (A_ + D_) / nn, (B_ + C_) / nn
    mh = Rk.sum() / Sk.sum()
    var = (Pk * Rk).sum() / (2 * Rk.sum() ** 2) + (Pk * Sk + Qk * Rk).sum() / (2 * Rk.sum() * Sk.sum()) + (Qk * Sk).sum() / (2 * Sk.sum() ** 2)
    close(f"{tag} MH odds ratio", mh, t["mh_or"], 1e-9)
    close(f"{tag} MH lo", mh * math.exp(-1.959963984540054 * math.sqrt(var)), t["mh_or_lo"], 1e-7); close(f"{tag} MH hi", mh * math.exp(1.959963984540054 * math.sqrt(var)), t["mh_or_hi"], 1e-7)
    e = (A_ + B_) * (A_ + C_) / nn; v = (A_ + B_) * (C_ + D_) * (A_ + C_) * (B_ + D_) / (nn ** 2 * (nn - 1))
    close(f"{tag} CMH p", stats.chi2.sf((A_ - e).sum() ** 2 / v.sum(), 1), t["mh_p"], 1e-7)
    # logistic regression on the grouped counts: arm + stratum, and with the interaction
    rows, S, Nn = [], [], []
    for i, (s, n) in enumerate([(s1, n1), (s2, n2)]):
        for k in range(K):
            rows.append([1.0, 1.0 if i == 0 else 0.0] + [1.0 if k == j else 0.0 for j in range(1, K)]); S.append(s[k]); Nn.append(n[k])
    X, S, Nn = np.array(rows), np.array(S), np.array(Nn)
    beta, cov, ll_add = irls(X, S, Nn)                                # R's glm stops at a deviance tolerance of 1e-8, so agree to ~1e-6
    close(f"{tag} logistic odds ratio", math.exp(beta[1]), t["glm_or"], 1e-5)
    close(f"{tag} logistic lo", math.exp(beta[1] - 1.959963984540054 * math.sqrt(cov[1, 1])), t["glm_or_lo"], 1e-5)
    close(f"{tag} logistic hi", math.exp(beta[1] + 1.959963984540054 * math.sqrt(cov[1, 1])), t["glm_or_hi"], 1e-5)
    close(f"{tag} logistic Wald p", 2 * stats.norm.sf(abs(beta[1] / math.sqrt(cov[1, 1]))), t["glm_p"], 1e-5)
    ll_sat = float(np.sum(S * np.log(S / Nn) + (Nn - S) * np.log(1 - S / Nn)))                # the saturated model fits every cell exactly
    close(f"{tag} interaction LR p", stats.chi2.sf(2 * (ll_sat - ll_add), K - 1), t["interaction_lr_p"], 1e-5)
    # direct standardisation to the pooled stratum mix, and a bootstrap with another random generator
    w = nn / nn.sum()
    close(f"{tag} standardised rate 1", 100 * np.sum(w * s1 / n1), t["std_rate1"], 1e-9); close(f"{tag} standardised rate 2", 100 * np.sum(w * s2 / n2), t["std_rate2"], 1e-9)
    rng = np.random.default_rng(12345)
    boot = 100 * (np.sum(w * rng.binomial(n1.astype(int), s1 / n1, (40000, K)) / n1, axis=1) - np.sum(w * rng.binomial(n2.astype(int), s2 / n2, (40000, K)) / n2, axis=1))
    # R drew 10,000 samples (the 2.5th percentile has a standard error of about 0.09 points), Python 40,000: allow 0.35 points
    close(f"{tag} bootstrap lo", np.percentile(boot, 2.5), t["std_diff_lo"], 0.35, absolute=True)
    close(f"{tag} bootstrap hi", np.percentile(boot, 97.5), t["std_diff_hi"], 0.35, absolute=True)


def main():
    for tag, a1, a2, strata, cells in tables():
        check(tag, a1, a2, strata, cells)
    print(f"check.py: {n_ok} recomputed numbers agree with R's results/")


if __name__ == "__main__":
    main()
