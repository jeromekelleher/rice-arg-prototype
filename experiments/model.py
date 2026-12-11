"""Haplotype copying, with the unknown phases of a diploid array call integrated out."""

import itertools

import numpy as np
import tsls


def phase_pairs(dose, ids, n_sites):
    """Enumerate unordered pairs; complementary orientations have equal multiplicity."""
    het = np.flatnonzero(dose == 1)
    h = np.full(n_sites, tsls.MISSING_DATA, dtype=np.int8)
    homo = (dose == 0) | (dose == 2)
    h[ids[homo]] = dose[homo] // 2
    if not len(het):
        yield h, h
        return
    if len(het) > 12:
        raise ValueError(
            "Exact phase enumeration is limited to 12 heterozygous markers"
        )
    for bits in itertools.product([0, 1], repeat=len(het) - 1):
        first, second = h.copy(), h.copy()
        first[ids[het]] = [0, *bits]
        second[ids[het]] = 1 - first[ids[het]]
        yield first, second


class Model:
    def __init__(self, ts, alleles, rate=1e-5, error=0.015, model="tree_nodes"):
        self.index = tsls.Index(ts, alleles=alleles)
        # The original tree sequence has no edges left of the first site.
        self.r = -np.expm1(-rate * np.diff(ts.sites_position, prepend=0))
        self.error = error
        self.posterior = tsls.AlleleProbabilities(self.index, model=model)
        self.viterbi = tsls.Viterbi(self.index, model=model)

    def probabilities(self, h):
        p, norm = self.posterior.run(h, self.r, self.error)
        if not np.isfinite(p).all() or np.max(np.abs(p.sum(axis=1) - 1)) > 1e-6:
            raise ArithmeticError("Invalid allele posterior")
        return np.clip(p[:, 1], 0, 1), np.log(norm).sum()

    def diploid(self, dose, ids):
        """Return genotype probabilities and the marginal-MAP assignment of typed phase."""
        gps, log_weights, phases = [], [], []
        for h, k in phase_pairs(dose, ids, self.index.ts.num_sites):
            p, lh = self.probabilities(h)
            q, lk = (p, lh) if h is k else self.probabilities(k)
            gps.append(
                np.stack([(1 - p) * (1 - q), p * (1 - q) + (1 - p) * q, p * q], axis=-1)
            )
            log_weights.append(lh + lk)
            phases.append((h, k))
        weights = np.exp(log_weights - np.max(log_weights))
        weights /= weights.sum()
        return np.einsum("i,ijk->jk", weights, gps), phases[np.argmax(weights)]

    def path(self, h):
        return self.viterbi.run(h, self.r, self.error)


def dosage(gp):
    return gp[..., 1] + 2 * gp[..., 2]


def borrow(doses, minimum_shared=40):
    """Fill a missing assay from two independently observed, concordant close neighbors."""
    out = doses.copy()
    for t, focal in enumerate(doses):
        common = (doses >= 0) & (focal >= 0)
        n = common.sum(axis=1)
        discord = (common & (doses != focal)).sum(axis=1)
        near = (n >= minimum_shared) & (discord <= 0.025 * n)
        near[t] = False
        for j in np.flatnonzero(focal < 0):
            votes = doses[near, j]
            votes = votes[votes >= 0]
            if len(votes) >= 2 and (votes == votes[0]).all() and votes[0] != 1:
                out[t, j] = votes[0]
    return out
