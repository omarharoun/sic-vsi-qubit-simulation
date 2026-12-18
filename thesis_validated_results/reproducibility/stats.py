"""Exact statistics used by the frozen error-correction studies (notebooks 11, 18, 20, 21).

Written in December 2026 to recompute the published intervals from the saved counts.
It is a reconstruction of the analysis layer, not the original sampling code.
"""
from math import comb

from scipy.stats import beta


def clopper_pearson(k, n, alpha):
    """Two-sided exact (Clopper-Pearson) interval with total miscoverage alpha."""
    lo = 0.0 if k == 0 else float(beta.ppf(alpha / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - alpha / 2, k + 1, n - k))
    return lo, hi


def bonferroni_family(rows, family_alpha=0.05):
    """Interval family for known failures and unknown (unresolved) outcomes.

    Each case contributes two intervals (known-failure and unknown mass), so a
    study with c cases has 2c intervals, each at alpha = family_alpha / (2c).
    The conservative failure-risk bound is [known LB, min(1, known UB + unknown UB)].
    """
    m = 2 * len(rows)
    alpha = family_alpha / m
    out = []
    for r in rows:
        known = clopper_pearson(r["known_failures"], r["shots"], alpha)
        unknown = clopper_pearson(r["unknown"], r["shots"], alpha)
        risk = (known[0], min(1.0, known[1] + unknown[1]))
        out.append(dict(known_failure_interval=known, unknown_interval=unknown,
                        failure_probability_bounds=risk))
    return out


def difference_bounds(risk_from, risk_to):
    """Conservative bounds on p_to - p_from from two simultaneous risk intervals."""
    return risk_to[0] - risk_from[1], risk_to[1] - risk_from[0]


def paired_sign_test_two_sided(improved, worsened):
    """Exact two-sided sign (McNemar exact) test on discordant pairs."""
    n = improved + worsened
    k = min(improved, worsened)
    tail = sum(comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def fisher_exact_two_sided(a, n1, b, n2):
    """Two-sided Fisher exact test for a/n1 versus b/n2 failures (sum of
    hypergeometric probabilities no larger than the observed one)."""
    total = a + b
    denom = comb(n1 + n2, total)

    def prob(x):
        return comb(n1, x) * comb(n2, total - x) / denom

    observed = prob(a)
    lo, hi = max(0, total - n2), min(n1, total)
    return sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= observed * (1 + 1e-9))
