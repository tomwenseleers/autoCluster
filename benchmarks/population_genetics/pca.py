"""Fit population-genetics PCA on a masked BED, then predict the masked entries.

No phenotypes or population labels are passed to PCA. Validation uses a second
fold of two chromosomes; the outer targets are absent throughout tuning.
"""

import argparse
import csv
import json
import re
import subprocess as sp
import time
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits


def load_panel(src):
    with open(str(src) + ".csv", newline="") as f:
        meta = list(csv.DictReader(f))
    with open(str(src) + ".people", newline="") as f:
        folds = np.array([int(r["fold"]) for r in csv.DictReader(f)])
    n = len(folds)
    widths = [int(r["panel"]) for r in meta]
    assert len(meta) == 22 and all(int(r["n"]) == n for r in meta)
    A = np.memmap(str(src) + ".train", mode="r", dtype="u1").reshape(sum(widths), n)
    G = np.split(A, np.cumsum(widths)[:-1])
    targets = [
        np.nonzero(folds == ((a + int(str(src).endswith("_cv"))) % 11))[0] for a in range(22)
    ]
    assert all(len(t) * p == int(r["hidden"]) for t, p, r in zip(targets, widths, meta))
    return G, targets


def read_hold(src):
    # Load only during evaluation, or to choose k within the training data.
    return np.fromfile(str(src) + ".truth", dtype="u1")


def get_scores(engine, src, out, k, threads, plink, pcaone, wsl, max_iter=None):
    if engine in ("plink", "approx"):
        extra = ["approx"] if engine == "approx" else ["meanimpute"]
        cmd = (
            [
                plink,
                "--memory",
                "7200",
                "--bfile",
                str(src),
                "--threads",
                str(threads),
                "--pca",
                str(k),
            ]
            + extra
            + ["--seed", "20261228", "--out", str(out)]
        )
    else:
        d = {"exact": 3, "window": 2, "iram": 0, "emu": 2}[engine]
        cmd = [
            pcaone,
            "-b",
            str(src),
            "-k",
            str(k),
            "-n",
            str(threads),
            "-d",
            str(d),
            "--no-loadings",
            "--seed",
            "20261228",
            "-o",
            str(out),
        ]
        if engine == "emu":
            cmd += ["--emu"]
            if max_iter is not None:
                cmd += ["--maxiter", str(max_iter)]
        if wsl:
            wd = Path.cwd().resolve().as_posix()
            cmd = ["wsl.exe", "-d", wsl, "--cd", "/mnt/" + wd[0].lower() + wd[2:], "--"] + [
                s.replace("\\", "/") for s in cmd
            ]
    t = time.perf_counter()
    r = sp.run(cmd, capture_output=True)
    wall = time.perf_counter() - t
    if r.returncode:
        raise RuntimeError((r.stdout + r.stderr).decode(errors="replace")[-1000:])
    if engine in ("plink", "approx"):
        raw = np.loadtxt(str(out) + ".eigenvec", skiprows=1)
        assert np.all(raw[:, 1] == np.arange(1, len(raw) + 1))
        q = raw[:, 2:]
        secs = wall
    else:
        q = np.loadtxt(str(out) + ".eigvecs", ndmin=2)
        log = Path(str(out) + ".log").read_text()
        hit = re.search(r"total elapsed wall time:\s*([0-9.]+)", log)
        secs = float(hit[1]) if hit else wall
    assert q.shape[1] == k and np.all(np.isfinite(q))
    # Undo text rounding in the orthonormal basis without changing the spans.
    return np.linalg.qr(q, mode="reduced")[0], secs, wall


def predict(G, targets, Q, validation=None):
    """Project mean-imputed, centred dosages onto the fitted sample eigenvectors.

    Variant standardisation cancels with the back-transformation. In validation,
    return the entire nested path with dimension zero as a candidate.
    """
    cap = Q.shape[1]
    result = []
    sse = np.zeros(cap + 1)
    begin = 0
    for block, ix in zip(G, targets):
        assert np.all(block[:, ix] == 3)
        idx = block != 3
        base = np.sum(block, axis=1, where=idx) / idx.sum(1)
        centered = np.where(idx, block - base[:, None], 0)
        beta = centered @ Q
        if validation is None:
            result.append(((base[:, None] + beta @ Q[ix].T) / 2).ravel())
        else:
            width = len(ix) * len(block)
            val = validation[begin : begin + width].reshape(len(block), -1)
            begin += width
            present = val != 3
            est = np.broadcast_to(base[:, None], val.shape).copy()
            for h in range(cap + 1):
                if h:
                    est += beta[:, h - 1, None] * Q[ix, h - 1]
                err = np.clip(est, 0, 2) - val
                sse[h] += np.sum(err * err, where=present)
    if validation is not None:
        assert begin == len(validation)
        return sse / np.sum(validation != 3)
    return np.concatenate(result)


def benchmark(src, folder, engine, k, threads=16, plink="plink2", pcaone="PCAone", wsl=None):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    out = folder / (engine + str(k))
    G, ix = load_panel(src)
    cv = str(src).endswith("_cv")
    print(src, out, time.ctime(), flush=True)
    if k == 0:
        q = np.empty((G[0].shape[1], 0))
        secs = wall = 0
    else:
        q, secs, wall = get_scores(engine, src, out, k, threads, plink, pcaone, wsl)
    assert q.shape == (G[0].shape[1], k)
    t = time.perf_counter()
    pred = predict(G, ix, q, read_hold(src) if cv else None)
    if cv:
        np.savetxt(str(out) + ".cv", pred)
    else:
        pred.astype("<f8", copy=False).tofile(str(out) + ".bin")
    pr = time.perf_counter() - t
    np.save(str(out) + ".npy", q)
    res = {
        "engine": engine,
        "k": k,
        "native_s": secs,
        "process_s": wall,
        "prediction_s": pr,
        "total_s": wall + pr,
        "native_total_s": secs + pr,
        "best_cv": int(np.argmin(pred)) if cv else None,
    }
    Path(str(out) + ".json").write_text(json.dumps(res, indent=2))
    print({k: round(v, 5) if isinstance(v, float) else v for k, v in res.items()}, flush=True)
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--per", type=int, default=1000)
    p.add_argument("--cohort", nargs="+", default=["hgdp", "1kg"])
    p.add_argument(
        "--engine",
        nargs="+",
        choices=["plink", "approx", "exact", "window", "iram", "emu"],
        default=["plink", "exact"],
    )
    p.add_argument("--k", type=int, nargs="+", default=[10])
    p.add_argument(
        "--cv", type=int, default=0, help="Select rank inside training data up to this dimension"
    )
    p.add_argument("--folder", default="main")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--plink", default="plink2")
    p.add_argument("--pcaone", default="PCAone")
    p.add_argument("--wsl")
    opt = p.parse_args()
    args = (opt.threads, opt.plink, opt.pcaone, opt.wsl)
    with threadpool_limits(limits=min(4, opt.threads), user_api="blas"):
        for name in opt.cohort:
            src = Path("panels") / str(opt.per) / name
            out = Path(opt.folder) / str(opt.per) / name
            for engine in opt.engine:
                ks = opt.k.copy()
                if opt.cv:
                    best = benchmark(str(src) + "_cv", out / "cv", engine, opt.cv, *args)["best_cv"]
                    if best not in ks:
                        ks.append(best)
                for k in ks:
                    benchmark(src, out, engine, k, *args)
