"""Check sensitivity to the upper bound without selecting models on the outer test.

Run after the primary comparison. The extra dimensions are a separate analysis,
not a replacement for the pre-specified comparison on K=1,...,16.
"""

import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from admixture import call
from evaluate import aggregate, grouped
from panel import writer
from pca import load_panel, read_hold


def score(src, directory, key):
    blocks, target = load_panel(src)
    held = read_hold(src)
    pred = np.memmap(directory / (key + ".bin"), dtype="<f8", mode="r")
    assert len(held) == len(pred)
    rows = []
    offset = 0
    for block, ix in zip(blocks, target):
        valid = block != 3
        p = np.sum(block, axis=1, where=valid) / (2 * valid.sum(1))
        assert np.all(block[:, ix] == 3)
        end = offset + len(ix) * len(block)
        rows += aggregate(
            held[offset:end], dict(mean=np.repeat(p, len(ix)), model=pred[offset:end]), None
        )
        offset = end
    assert offset == len(held)
    return grouped(rows)[1]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", choices=["1kg", "hgdp"], required=True)
    p.add_argument("--per", type=int, choices=[0, 1000], default=1000)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--grid", type=int, nargs="+", default=[16, 17, 20, 24, 32])
    opts = p.parse_args()
    args = SimpleNamespace(threads=opts.threads, rscript=opts.rscript, reuse=True)
    dst = Path("main") / str(opts.per) / opts.cohort
    src = Path("panels") / str(opts.per) / (opts.cohort + "_cv")
    data = []
    for k in opts.grid:
        tag, tm = call(src, dst / "cv", k, "fixed", args)
        pred = score(src, dst / "cv", tag)
        dim = np.loadtxt(dst / "cv" / (tag + ".scores"), delimiter=",", skiprows=1, ndmin=2)
        assert dim.shape[1] == k
        data.append(
            dict(
                cohort=opts.cohort,
                panel="full" if opts.per == 0 else "balanced",
                K=k,
                matrix_rank=np.linalg.matrix_rank(dim, tol=1.0e-6),
                n=pred["n"],
                rmse=pred["rmse"],
                improvement_pct=pred["improvement_pct"],
                nll_nat=pred["nll_nat"],
                seconds=tm["total_s"],
            )
        )
        writer(dst / "sensitivity.csv", data)
        print(data[-1], flush=True)
