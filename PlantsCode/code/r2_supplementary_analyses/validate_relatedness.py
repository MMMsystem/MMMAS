"""Pre-analysis validation gates for the SSR relatedness implementation."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from relatedness import corrected_moments, qg_matrix, solve_wang, wang_matrix

ROOT = Path(__file__).resolve().parents[2]
SEED = 20261209
rng = np.random.default_rng(SEED)


def null_parameters(phi, delta, a2, a3, a4):
    a2sq = a2 ** 2
    b = 2 * a2sq - a4
    c = a2 - 2 * a2sq + a4
    d = 4 * (a3 - a4)
    e = 2 * (a2 - 3 * a3 + 2 * a4)
    f = 4 * (a2 - a2sq - 2 * a3 + 2 * a4)
    g = 1 - 7 * a2 + 4 * a2sq + 10 * a3 - 8 * a4
    p1 = b + c * phi + (1 - b) * delta
    p2 = d * (1 - delta) + e * phi
    p3 = f * (1 - delta) + g * phi
    return np.array([p1, p2, p3])


def draw_genotypes(n, nl, probabilities):
    a = np.empty((n, nl), dtype=np.int16)
    b = np.empty_like(a)
    for l, p in enumerate(probabilities):
        a[:, l] = rng.choice(len(p), size=n, p=p)
        b[:, l] = rng.choice(len(p), size=n, p=p)
    return a, b


def make_pairs(kind, npairs, probabilities):
    nl = len(probabilities)
    if kind == "unrelated":
        return (*draw_genotypes(npairs, nl, probabilities), *draw_genotypes(npairs, nl, probabilities))
    p1a, p1b = draw_genotypes(npairs, nl, probabilities)
    if kind == "parent_offspring":
        x1, x2 = p1a, p1b
        y1 = np.empty_like(x1)
        y2 = np.empty_like(x2)
        for l, p in enumerate(probabilities):
            choose_first = rng.random(npairs) < 0.5
            y1[:, l] = np.where(choose_first, x1[:, l], x2[:, l])
            y2[:, l] = rng.choice(len(p), size=npairs, p=p)
        return x1, x2, y1, y2
    p2a, p2b = draw_genotypes(npairs, nl, probabilities)
    x1 = np.empty_like(p1a)
    x2 = np.empty_like(p1a)
    y1 = np.empty_like(p1a)
    y2 = np.empty_like(p1a)
    for l in range(nl):
        take_p1a = rng.random(npairs) < 0.5
        take_p2a = rng.random(npairs) < 0.5
        x1[:, l] = np.where(take_p1a, p1a[:, l], p1b[:, l])
        x2[:, l] = np.where(take_p2a, p2a[:, l], p2b[:, l])
        take_p1a = rng.random(npairs) < 0.5
        take_p2a = rng.random(npairs) < 0.5
        y1[:, l] = np.where(take_p1a, p1a[:, l], p1b[:, l])
        y2[:, l] = np.where(take_p2a, p2a[:, l], p2b[:, l])
    if kind == "full_sib":
        return x1, x2, y1, y2
    if kind == "half_sib":
        # Redraw the second parents independently: only p1 is shared.
        _, y2 = draw_genotypes(npairs, nl, probabilities)
        return x1, x2, y1, y2
    raise ValueError(kind)


def categories_for_pairs(x1, x2, y1, y2):
    raw = ((x1 == y1).astype(np.int8) + (x1 == y2) + (x2 == y1) + (x2 == y2))
    p1 = ((x1 == y1) & (x2 == y2)) | ((x1 == y2) & (x2 == y1))
    p2 = (raw == 2) & ~p1
    p3 = (raw == 1) & (x1 != x2) & (y1 != y2)
    return p1.astype(float), p2.astype(float), p3.astype(float)


def pair_estimates(x1, x2, y1, y2, ref1, ref2):
    moments = corrected_moments(ref1, ref2)
    nl = x1.shape[1]
    weights = np.array([1 / (2 * m[0] - m[1]) for m in moments])
    weights /= weights.sum()
    sums = np.zeros((x1.shape[0], 7))
    qnumx = np.zeros(x1.shape[0])
    qdenx = np.zeros(x1.shape[0])
    qnumy = np.zeros(x1.shape[0])
    qdeny = np.zeros(x1.shape[0])
    for l, (m2, m3, m4) in enumerate(moments):
        p1, p2, p3 = categories_for_pairs(x1[:, l], x2[:, l], y1[:, l], y2[:, l])
        sums[:, :3] += weights[l] * np.column_stack([p1, p2, p3])
        sums[:, 3] += weights[l] * m2
        sums[:, 4] += weights[l] * m3
        sums[:, 5] += weights[l] * m4
        sums[:, 6] += weights[l] * m2 ** 2
        # Reference allele probabilities; simulated target pairs are external.
        alleles = np.concatenate([ref1[:, l], ref2[:, l]])
        p = np.bincount(alleles) / len(alleles)
        a, b, c, d = x1[:, l], x2[:, l], y1[:, l], y2[:, l]
        pa, pb, pc, pd = p[a], p[b], p[c], p[d]
        s = 0.5 * ((a == c).astype(float) + (a == d) + (b == c) + (b == d))
        qnumx += s - pa - pb
        qdenx += 1 + (a == b) - pa - pb
        qnumy += s - pc - pd
        qdeny += 1 + (c == d) - pc - pd
    rw, phi, delta = solve_wang(*[sums[:, j] for j in range(6)], a2sq=sums[:, 6])
    rqg = 0.5 * (qnumx / qdenx + qnumy / qdeny)
    return rw, rqg, phi, delta


def theoretical_checks():
    p = np.array([0.1, 0.2, 0.3, 0.4])
    a2, a3, a4 = [np.sum(p ** k) for k in (2, 3, 4)]
    expected = {
        "unrelated": (0, 0, 0),
        "parent_offspring": (0.5, 1, 0),
        "full_sib": (0.5, 0.5, 0.25),
    }
    result = {}
    for kind, target in expected.items():
        probs = null_parameters(target[1], target[2], a2, a3, a4)
        r, phi, delta = solve_wang(*probs, a2, a3, a4)
        observed = np.array([r, phi, delta])
        assert np.max(np.abs(observed - target)) < 1e-12, (kind, observed, target)
        result[kind] = {"r": float(r), "phi": float(phi), "Delta": float(delta)}

    # Independent genotype-pair enumeration under HWE checks the null category
    # probabilities themselves, rather than only testing solver back-substitution.
    enumeration = {}
    for distribution in (np.array([0.5, 0.5]), p):
        genotypes = [(i, j) for i in range(len(distribution)) for j in range(i, len(distribution))]
        gp = np.array([
            distribution[i] ** 2 if i == j else 2 * distribution[i] * distribution[j]
            for i, j in genotypes
        ])
        ga = np.array([g[0] for g in genotypes])
        gb = np.array([g[1] for g in genotypes])
        ng = len(genotypes)
        joint = (gp[:, None] * gp[None, :]).ravel()
        cats = categories_for_pairs(np.repeat(ga, ng), np.repeat(gb, ng), np.tile(ga, ng), np.tile(gb, ng))
        enumerated = np.array([np.sum(joint * c) for c in cats])
        moments = tuple(np.sum(distribution ** k) for k in (2, 3, 4))
        formula = null_parameters(0, 0, *moments)
        assert np.max(np.abs(enumerated - formula)) < 1e-12, (enumerated, formula)
        assert np.all(enumerated >= -1e-12) and enumerated.sum() <= 1 + 1e-12
        enumeration[str(distribution.tolist())] = {"P1_P2_P3": enumerated.tolist(), "P4": float(1 - enumerated.sum())}
    result["independent_unrelated_genotype_enumeration"] = enumeration

    # A multi-locus check that specifically fails if weighted a2 is squared
    # instead of independently weighting each locus's a2^2.
    distributions = [np.array([0.1, 0.2, 0.3, 0.4]), np.array([0.25, 0.25, 0.25, 0.25])]
    moments = [tuple(np.sum(p ** k) for k in (2, 3, 4)) for p in distributions]
    weights = np.array([1 / (2 * m[0] - m[1]) for m in moments])
    weights /= weights.sum()
    probs = np.array([null_parameters(1, 0, *m) for m in moments])
    avgp = weights @ probs
    avgm = weights @ np.array(moments)
    avg2sq = np.sum(weights * np.array([m[0] ** 2 for m in moments]))
    r, phi, delta = solve_wang(*avgp, *avgm, a2sq=avg2sq)
    assert abs(r - 0.5) < 1e-12 and abs(phi - 1) < 1e-12 and abs(delta) < 1e-12
    assert abs(avg2sq - avgm[0] ** 2) > 1e-8
    result["multilocus_separate_a2sq"] = {"r": float(r), "phi": float(phi), "Delta": float(delta)}
    return result


def matrix_checks(probabilities):
    a1, a2 = draw_genotypes(40, 6, probabilities[:6])
    a1[0, 0] = -1
    a2[0, 0] = -1
    a1[1, 1] = -1
    a2[1, 1] = -1
    shared = ((a1 >= 0) & (a2 >= 0)).astype(int)
    shared_loci = shared @ shared.T
    eligible = shared_loci >= 5
    np.fill_diagonal(eligible, False)
    rw, phi, delta = wang_matrix(a1, a2, eligible)
    rqg = qg_matrix(a1, a2, eligible)
    for name, matrix in (("Wang_r", rw), ("Wang_phi", phi), ("Wang_Delta", delta), ("QG_r", rqg)):
        assert np.all(np.isfinite(matrix[eligible])), f"Nonfinite {name} among eligible pairs"
        assert np.all(np.isnan(matrix[~eligible])), f"Unmasked ineligible pairs in {name}"
        assert np.allclose(matrix, matrix.T, equal_nan=True), f"Asymmetric {name}"
        assert np.all(np.isnan(np.diag(matrix))), f"Diagonal not excluded in {name}"
    missing_pair = np.argwhere(shared_loci == 4)
    assert len(missing_pair) > 0, "Missing-data test did not produce an excluded pair"
    return {
        "n": 40,
        "loci": 6,
        "minimum_shared_loci": 5,
        "eligible_pairs": int(eligible.sum() // 2),
        "excluded_pairs": int((~eligible).sum() // 2),
        "symmetric": True,
        "all_eligible_estimates_finite": True,
    }


def main():
    theory = theoretical_checks()
    # Empirical-like triangular SSR frequencies: 8-14 alleles at 15 loci.
    probabilities = []
    for k in range(8, 16):
        p = np.arange(1, k + 1, dtype=float)
        probabilities.append(p / p.sum())
        p = np.arange(1, k + 1, dtype=float)
        probabilities.append(p / p.sum())
    probabilities = probabilities[:15]
    ref1, ref2 = draw_genotypes(1200, 15, probabilities)
    expected = {"unrelated": 0.0, "parent_offspring": 0.5, "full_sib": 0.5, "half_sib": 0.25}
    simulations = {}
    for kind, target in expected.items():
        x1, x2, y1, y2 = make_pairs(kind, 1000, probabilities)
        rw, rqg, phi, delta = pair_estimates(x1, x2, y1, y2, ref1, ref2)
        assert np.isfinite(rw).all() and np.isfinite(rqg).all()
        assert abs(np.mean(rw) - target) < 0.04, (kind, "Wang", np.mean(rw), target)
        assert abs(np.mean(rqg) - target) < 0.04, (kind, "QG", np.mean(rqg), target)
        simulations[kind] = {
            "pairs": len(rw),
            "expected_r": target,
            "Wang_r_mean": float(np.mean(rw)),
            "Wang_r_sd": float(np.std(rw, ddof=1)),
            "QG_r_mean": float(np.mean(rqg)),
            "QG_r_sd": float(np.std(rqg, ddof=1)),
            "Wang_phi_mean": float(np.mean(phi)),
            "Wang_Delta_mean": float(np.mean(delta)),
        }
    delta_difference = simulations["full_sib"]["Wang_Delta_mean"] - simulations["parent_offspring"]["Wang_Delta_mean"]
    assert delta_difference > 0.15, f"Delta failed to distinguish full-sib from parent-offspring: {delta_difference}"
    matrices = matrix_checks(probabilities)
    report = {
        "seed": SEED,
        "status": "PASS",
        "theoretical_probability_recovery": theory,
        "simulation": simulations,
        "full_sib_minus_parent_offspring_Delta": float(delta_difference),
        "matrix_and_missing_data_checks": matrices,
        "acceptance": {
            "theoretical_absolute_error": "<1e-12",
            "simulated_absolute_mean_error": "<0.04",
            "full_sib_minus_parent_offspring_Delta": ">0.15",
            "finite_symmetric_estimates_and_missing_mask": True,
        },
    }
    out = ROOT / "results" / "relatedness_validation.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
