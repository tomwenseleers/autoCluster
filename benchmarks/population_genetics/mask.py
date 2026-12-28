"""Diagnostic for structure introduced by filling whole chromosomes with SNP means.

Uses fitted training scores and the known mask only. A 100% index means the
score space contains every difference between fold-specific copies of PC1.
The shuffled index is a descriptive reference conditional on fitted scores.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from panel import writer


def basis(S):
    U, d, _ = np.linalg.svd(S - S.mean(0), full_matrices=False)
    return U[:, d > 1e-8 * d[0]]


def read_score(folder, tag):
    fn = folder / tag
    if fn.with_suffix(".scores").exists():
        s = np.loadtxt(fn.with_suffix(".scores"), delimiter=",", skiprows=1, ndmin=2)
        if tag.startswith(("admixture", "fm2_")):
            assert np.allclose(s.sum(1), 1, atol=0.001)
            s = s[:, :-1]
    else:
        s = np.load(fn.with_suffix(".npy"))
    assert np.isfinite(s).all()
    return s


def interactions(q, fold):
    # q has unit length and is centred. Remove the intercept and PC1.
    z = q[:, None] * (np.arange(11)[None, :] == fold[:, None])
    z -= z.mean(0)
    z -= np.outer(q, q @ z)
    h = basis(z)
    assert h.shape == (len(q), 10) and np.abs(q @ h).max() < 1e-8
    return h


def run(dataset, per, seed=20261228, rep=200):
    folder = Path("main") / str(per) / dataset
    with Path("panels", str(per), dataset + ".people").open() as f:
        fold = np.array([int(r["fold"]) for r in csv.DictReader(f)])
    with (folder / "metrics.csv").open() as f:
        available = {r["method"] for r in csv.DictReader(f)}
    if "spectral48" not in available:
        return
    q = read_score(folder, "spectral48")[:, 0]
    q = q - q.mean()
    q /= np.linalg.norm(q)
    # PLINK and Gaussian autoGMF must agree on the leading training direction.
    top = read_score(folder, "plink10")[:, 0]
    assert abs(np.corrcoef(q, top)[0, 1]) > 0.999
    tags = ["spectral48", "admixture16", "plink10"]
    if per == 1000:
        k = str(read_score(folder, "auto48").shape[1])
        tags += ["auto48", "masked48", "emu" + k, "lfa" + k, "plink" + k]
    cols = {key: basis(read_score(folder, key)) for key in tags if key in available}
    rng = np.random.default_rng(seed)
    scores = {key: [] for key in cols}
    for i in range(rep + 1):
        H = interactions(q, fold if i == 0 else rng.permutation(fold))
        for key, V in cols.items():
            overlap = np.sum((H.T @ V) ** 2) / H.shape[1]
            assert 0 <= overlap <= 1 + 1e-10
            scores[key].append(100 * overlap)
    rows = []
    for key, v in scores.items():
        row = dict(
            cohort=dataset,
            panel="balanced" if per else "full",
            method=key,
            dimension=cols[key].shape[1],
            contrasts=10,
            overlap_pct=v[0],
            shuffle_mean_pct=np.mean(v[1:]),
            shuffle_sd_pct=np.std(v[1:], ddof=1),
            shuffles=rep,
            seed=seed,
        )
        print(dataset, per, key, round(v[0], 3), round(row["shuffle_mean_pct"], 3), flush=True)
        rows.append(row)
    writer(folder / "mask.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", nargs="+", choices=["1kg", "hgdp"], default=["1kg", "hgdp"])
    parser.add_argument("--full", action="store_true")
    opt = parser.parse_args()
    with threadpool_limits(limits=1):
        for ds in opt.cohort:
            run(ds, 1000)
            if opt.full:
                run(ds, 0)
