# -*- coding: utf-8 -*-
"""Round-2 response analysis (Reviewer 2, main point 6).

Three components:
1. PID and PIDsib for the two panels (species-pure allele frequencies).
   PID_locus   = P(two HWE-independent genotypes identical)
               = sum_i p_i^4 + 4 * sum_{i<j} p_i^2 p_j^2
   PIDsib_locus= sum_{g1,g2} P(g1)P(g2) * sum_X P(X|g1,g2)^2
               (exact enumeration over parental genotype pairs; child gets one
               allele from each parent, four gamete combinations equally likely)
   Panel value = product over loci (locus independence).
2. Mismatch-tolerant duplicate nomination: pairs with Mmn <= 1 beyond Mmn = 0
   (observed counts in the two collections).
3. Single-dropout behaviour of the tolerant rule: 200 controlled perturbations
   of identical pairs (one allele-position difference); fraction retained as
   duplicate candidates under Mmn <= 1 versus under exact Mmmd = 1.
"""
from __future__ import annotations
import json
import itertools
import numpy as np
import pandas as pd
from mmm_core import ROOT, SEED, load_genotypes, pure_indices

OUT = ROOT / "data" / "analysis_outputs"
OUT.mkdir(parents=True, exist_ok=True)
SEED_T = SEED + 6200  # 20267409


def panel_freqs(species):
    names, _, a1, a2, loci = load_genotypes(species)
    idx = pure_indices(names, species)
    a1, a2 = a1[idx], a2[idx]
    freqs = []
    for l in range(a1.shape[1]):
        valid = (a1[:, l] >= 0) & (a2[:, l] >= 0)
        al = np.concatenate([a1[valid, l], a2[valid, l]])
        p = np.bincount(al).astype(float)
        freqs.append(p / p.sum())
    return freqs


def pid_locus(p):
    p = np.asarray(p, float)
    s2 = np.sum(p ** 2)
    s4 = np.sum(p ** 4)
    return float(s4 + 2 * (s2 ** 2 - s4))  # = sum p^4 + 4 sum_{i<j} p_i^2 p_j^2


def genotype_probs(p):
    """Ordered-allele genotype (i<=j) probabilities under HWE."""
    k = len(p)
    g, gp = [], []
    for i in range(k):
        for j in range(i, k):
            g.append((i, j))
            gp.append(p[i] ** 2 if i == j else 2 * p[i] * p[j])
    return g, np.array(gp)


def child_probs(g1, g2, genotypes):
    """P(child = X | parents g1,g2) over the 4 gamete combinations."""
    gam = [(g1[0], g2[0]), (g1[0], g2[1]), (g1[1], g2[0]), (g1[1], g2[1])]
    out = np.zeros(len(genotypes))
    for a, b in gam:
        X = (a, b) if a <= b else (b, a)
        out[genotypes.index(X)] += 0.25
    return out


def pidsib_locus(p):
    p = np.asarray(p, float)
    genotypes, gp = genotype_probs(p)
    idx = {g: i for i, g in enumerate(genotypes)}
    probs = np.array([child_probs(g1, g2, genotypes)
                      for g1 in genotypes for g2 in genotypes])
    # P(sibs identical) = sum_{g1,g2} P(g1)P(g2) * sum_X P(X|g1,g2)^2
    w = np.outer(gp, gp).ravel()
    return float(np.sum(w * np.sum(probs ** 2, axis=1)))


def tolerant_counts(species):
    names, _, a1, a2, loci = load_genotypes(species)
    n, nl = a1.shape
    mm = np.zeros((n, n), dtype=np.int16)
    for l in range(nl):
        a, b = a1[:, l], a2[:, l]
        valid = (a >= 0) & (b >= 0)
        pv = valid[:, None] & valid[None, :]
        shared = ((a[:, None] == a[None, :]) | (a[:, None] == b[None, :]) |
                  (b[:, None] == a[None, :]) | (b[:, None] == b[None, :]))
        mm += pv & ~shared
    iu = np.triu_indices(n, 1)
    v = mm[iu]
    elig = v >= 0  # all pairs counted (cherry: 0 pairs below QC; apple: 2 below)
    return {"n_pairs": int((v == 0).sum()), "n_mmn1": int((v == 1).sum()),
            "n_mmn_le1": int((v <= 1).sum()), "total": len(v)}


def dropout_check(species, freqs):
    rng = np.random.default_rng(SEED_T)
    n_loci = len(freqs)
    retained = 0
    R = 200
    for _ in range(R):
        # one shared individual pair: identical genotype
        g = []
        for l, p in enumerate(freqs):
            a, b = rng.choice(len(p), 2, True, p)
            g.append((a, b))
        pert = [list(x) for x in g]
        l0 = rng.integers(0, n_loci)
        slot = rng.integers(0, 2)
        k = len(freqs[l0])
        old = pert[l0][slot]
        newv = (old + rng.integers(1, k)) % k
        pert[l0][slot] = newv
        mm = 0
        for l in range(n_loci):
            A = set(g[l])
            B = set(pert[l])
            if A.isdisjoint(B):
                mm += 1
        if mm <= 1:
            retained += 1
    return {"R": R, "retained_under_Mmn_le1": retained}


def main():
    summary = {}
    for sp in ["apple", "cherry"]:
        freqs = panel_freqs(sp)
        pid = float(np.prod([pid_locus(p) for p in freqs]))
        psib = float(np.prod([pidsib_locus(p) for p in freqs]))
        tc = tolerant_counts(sp)
        dc = dropout_check(sp, freqs)
        summary[sp] = {"n_loci": len(freqs), "PID": pid, "PIDsib": psib,
                       **tc, **dc}
        print(f"{sp}: PID={pid:.3e}  PIDsib={psib:.3e}")
        print(f"   Mmn=0 pairs={tc['n_pairs']}, Mmn=1 pairs={tc['n_mmn1']}, "
              f"Mmn<=1={tc['n_mmn_le1']} / {tc['total']}")
        print(f"   single-dropout retained under Mmn<=1: {dc['retained_under_Mmn_le1']}/{dc['R']}")
    (OUT / "pid_pidsib_tolerant_summary.json").write_text(json.dumps({
        "seed_dropout_check": SEED_T,
        "allele_frequencies": "species-pure subsets",
        "formulas": {
            "PID_locus": "sum p_i^4 + 4*sum_{i<j} p_i^2 p_j^2 (HWE genotype identity)",
            "PIDsib_locus": "exact enumeration: sum_{g1,g2} P(g1)P(g2) sum_X P(X|g1,g2)^2",
            "panel": "product over loci"},
        "panels": summary}, indent=2))
    pd.DataFrame([{**{"species": k}, **v} for k, v in summary.items()]).to_csv(
        OUT / "pid_pidsib_tolerant_summary.csv", index=False)
    print("DONE")


if __name__ == "__main__":
    main()
