"""SSR pairwise relatedness estimators transcribed from the original papers.

Wang (2002), Genetics 160:1203-1215, equations 1-14:
  r = phi/2 + Delta. Pair-specific, information-weighted multilocus category
  probabilities and corrected allele-frequency moments; WLS under null
  relatedness. a2 and a2^2 are weighted separately across loci.
Queller & Goodnight (1989), Evolution 43:258-275:
  Reciprocal estimates, ratio-of-sums across loci, pair-excluded reference
  frequencies, and no truncation of negative estimates.
"""
from __future__ import annotations

import numpy as np


def allele_frequencies(a1: np.ndarray, a2: np.ndarray):
    """Return per-locus allele probabilities, individual counts and gene N."""
    n, nl = a1.shape
    freqs, counts, gene_ns = [], [], []
    for l in range(nl):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        alleles = np.concatenate([a1[valid, l], a2[valid, l]])
        if len(alleles) < 4:
            raise ValueError(f"Too few called genes at locus {l}: {len(alleles)}")
        kmax = int(alleles.max()) + 1
        c = np.bincount(alleles, minlength=kmax).astype(float)
        p = c / c.sum()
        onehot = np.zeros((n, kmax), dtype=float)
        for k in range(kmax):
            onehot[:, k] = (a1[:, l] == k).astype(float) + (a2[:, l] == k).astype(float)
        freqs.append(p)
        counts.append(onehot)
        gene_ns.append(int(c.sum()))
    return freqs, counts, gene_ns


def corrected_moments(a1: np.ndarray, a2: np.ndarray):
    """Wang equations 12-14; N is the number of sampled genes per locus."""
    freqs, _, gene_ns = allele_frequencies(a1, a2)
    result = []
    for p, n in zip(freqs, gene_ns):
        ah2 = float(np.sum(p ** 2))
        ah3 = float(np.sum(p ** 3))
        ah4 = float(np.sum(p ** 4))
        a2 = (n * ah2 - 1.0) / (n - 1.0)
        a3 = (n * n * ah3 - 3.0 * (n - 1.0) * a2 - 1.0) / ((n - 1.0) * (n - 2.0))
        a4 = (
            n ** 3 * ah4
            - 6.0 * (n - 1.0) * (n - 2.0) * a3
            - 7.0 * (n - 1.0) * a2
            - 1.0
        ) / (n ** 3 - 6.0 * n ** 2 + 11.0 * n - 6.0)
        result.append((a2, a3, a4))
    return result


def solve_wang(p1, p2, p3, a2, a3, a4, a2sq=None):
    """Jointly estimate phi and Delta using Wang's null-relatedness WLS.

    The category equations are Wang equations 2-4. The covariance is the
    three-category multinomial covariance under phi=Delta=0; equations 9-11
    are its explicit algebraic WLS solution. a2sq is the independently
    weighted multilocus mean of a2^2, not the square of weighted a2.
    """
    values = [np.asarray(x, dtype=float) for x in (p1, p2, p3, a2, a3, a4)]
    if a2sq is None:
        a2sq = values[3] ** 2
    else:
        a2sq = np.asarray(a2sq, dtype=float)
    original_shape = values[0].shape
    values.append(a2sq)
    flat = [np.ravel(x) for x in values]
    if any(x.shape != flat[0].shape for x in flat):
        raise ValueError("All Wang inputs must have the same shape")
    p1, p2, p3, a2, a3, a4, a2sq = flat
    out_r = np.full(p1.shape, np.nan)
    out_phi = np.full(p1.shape, np.nan)
    out_delta = np.full(p1.shape, np.nan)
    chunk = 20000
    for start in range(0, len(p1), chunk):
        sl = slice(start, min(start + chunk, len(p1)))
        x1, x2, x3 = p1[sl], p2[sl], p3[sl]
        m2, m3, m4, m2sq = a2[sl], a3[sl], a4[sl], a2sq[sl]
        b = 2.0 * m2sq - m4
        c = m2 - 2.0 * m2sq + m4
        d = 4.0 * (m3 - m4)
        e = 2.0 * (m2 - 3.0 * m3 + 2.0 * m4)
        f = 4.0 * (m2 - m2sq - 2.0 * m3 + 2.0 * m4)
        g = 1.0 - 7.0 * m2 + 4.0 * m2sq + 10.0 * m3 - 8.0 * m4
        # A @ [phi, Delta] = y, from equations 2-4.
        A = np.stack([
            np.stack([c, 1.0 - b], axis=-1),
            np.stack([e, -d], axis=-1),
            np.stack([g, -f], axis=-1),
        ], axis=1)
        y = np.stack([x1 - b, x2 - d, x3 - f], axis=-1)
        cov = np.zeros((len(x1), 3, 3), dtype=float)
        cov[:, 0, 0] = b * (1.0 - b)
        cov[:, 1, 1] = d * (1.0 - d)
        cov[:, 2, 2] = f * (1.0 - f)
        cov[:, 0, 1] = cov[:, 1, 0] = -b * d
        cov[:, 0, 2] = cov[:, 2, 0] = -b * f
        cov[:, 1, 2] = cov[:, 2, 1] = -d * f
        good = np.isfinite(cov).all(axis=(1, 2)) & np.isfinite(A).all(axis=(1, 2)) & np.isfinite(y).all(axis=1)
        good &= (b > 0) & (d > 0) & (f > 0)
        if not np.any(good):
            continue
        Ag, yg, cg = A[good], y[good], cov[good]
        precision = np.linalg.pinv(cg, hermitian=True)
        normal = np.matmul(np.swapaxes(Ag, 1, 2), np.matmul(precision, Ag))
        rhs = np.matmul(np.swapaxes(Ag, 1, 2), np.matmul(precision, yg[..., None]))
        solved = np.matmul(np.linalg.pinv(normal, hermitian=True), rhs)[..., 0]
        estimates = np.full((len(x1), 2), np.nan)
        estimates[good] = solved
        out_phi[sl] = estimates[:, 0]
        out_delta[sl] = estimates[:, 1]
        out_r[sl] = estimates[:, 0] / 2.0 + estimates[:, 1]
    return tuple(x.reshape(original_shape) for x in (out_r, out_phi, out_delta))


def category_matrices(a1: np.ndarray, a2: np.ndarray, locus: int):
    """Return valid-pair and Wang's four genotype-category indicator matrices."""
    a, b = a1[:, locus], a2[:, locus]
    valid = (a >= 0) & (b >= 0)
    pair_valid = valid[:, None] & valid[None, :]
    raw_shared = (
        (a[:, None] == a[None, :]).astype(np.int8)
        + (a[:, None] == b[None, :]).astype(np.int8)
        + (b[:, None] == a[None, :]).astype(np.int8)
        + (b[:, None] == b[None, :]).astype(np.int8)
    )
    identical = (
        ((a[:, None] == a[None, :]) & (b[:, None] == b[None, :]))
        | ((a[:, None] == b[None, :]) & (b[:, None] == a[None, :]))
    )
    homo = (a == b) & valid
    p1 = identical & pair_valid
    # One homozygote and one heterozygote sharing exactly one allele (S=3/4).
    p2 = (raw_shared == 2) & ~p1 & pair_valid
    # Two different heterozygotes sharing exactly one allele (S=1/2).
    p3 = (raw_shared == 1) & ~homo[:, None] & ~homo[None, :] & pair_valid
    p4 = pair_valid & ~(p1 | p2 | p3)
    return pair_valid, (p1, p2, p3, p4)


def wang_matrix(a1: np.ndarray, a2: np.ndarray, eligible: np.ndarray):
    """Pairwise Wang r, phi and Delta with pair-specific valid-locus weighting."""
    n, nl = a1.shape
    moments = corrected_moments(a1, a2)
    # P1, P2, P3, a2, a3, a4, a2^2.
    sums = [np.zeros((n, n), dtype=float) for _ in range(7)]
    weight_sum = np.zeros((n, n), dtype=float)
    for l, (m2, m3, m4) in enumerate(moments):
        u = 2.0 * m2 - m3
        if not np.isfinite(u) or u <= 0:
            raise ValueError(f"Nonpositive Wang information at locus {l}: {u}")
        w = 1.0 / u
        pair_valid, categories = category_matrices(a1, a2, l)
        use = pair_valid & eligible
        wf = use.astype(float) * w
        weight_sum += wf
        for j in range(3):
            sums[j] += wf * categories[j]
        sums[3] += wf * m2
        sums[4] += wf * m3
        sums[5] += wf * m4
        sums[6] += wf * (m2 ** 2)
    valid_pairs = weight_sum > 0
    averaged = [np.divide(s, weight_sum, out=np.full_like(s, np.nan), where=valid_pairs) for s in sums]
    r, phi, delta = solve_wang(*averaged[:6], a2sq=averaged[6])
    r[~valid_pairs] = np.nan
    phi[~valid_pairs] = np.nan
    delta[~valid_pairs] = np.nan
    np.fill_diagonal(r, np.nan)
    np.fill_diagonal(phi, np.nan)
    np.fill_diagonal(delta, np.nan)
    return r, phi, delta


def qg_matrix(a1: np.ndarray, a2: np.ndarray, eligible: np.ndarray):
    """Queller-Goodnight r with pair exclusion and ratio-of-sums aggregation."""
    n, nl = a1.shape
    freqs, counts, gene_ns = allele_frequencies(a1, a2)
    numx = np.zeros((n, n), dtype=float)
    denx = np.zeros((n, n), dtype=float)
    numy = np.zeros((n, n), dtype=float)
    deny = np.zeros((n, n), dtype=float)
    for l in range(nl):
        a, b = a1[:, l], a2[:, l]
        valid = (a >= 0) & (b >= 0)
        use = valid[:, None] & valid[None, :] & eligible
        p = freqs[l]
        g = counts[l]
        total = g.sum(axis=0)
        denom_genes = gene_ns[l] - 4.0
        if denom_genes <= 0:
            raise ValueError(f"Too few reference genes after pair exclusion at locus {l}")

        def pair_freq(allele_index):
            # Rows are x, columns are y; the allele index belongs to x.
            own = g[np.arange(n), allele_index]
            other = g[:, allele_index]
            return (total[allele_index][:, None] - own[:, None] - other) / denom_genes

        pa = pair_freq(a)
        pb = pair_freq(b)
        pc = pa.T
        pd = pb.T
        sab = (a == b).astype(float)
        scd = sab.astype(float)
        sac = (a[:, None] == a[None, :]).astype(float)
        sad = (a[:, None] == b[None, :]).astype(float)
        sbc = (b[:, None] == a[None, :]).astype(float)
        sbd = (b[:, None] == b[None, :]).astype(float)
        mean_s = 0.5 * (sac + sad + sbc + sbd)
        numx += use * (mean_s - pa - pb)
        denx += use * (1.0 + sab[:, None] - pa - pb)
        numy += use * (mean_s - pc - pd)
        deny += use * (1.0 + scd[None, :] - pc - pd)
    rx = np.divide(numx, denx, out=np.full_like(numx, np.nan), where=np.abs(denx) > 1e-12)
    ry = np.divide(numy, deny, out=np.full_like(numy, np.nan), where=np.abs(deny) > 1e-12)
    r = (rx + ry) / 2.0
    r[~eligible] = np.nan
    np.fill_diagonal(r, np.nan)
    return r
