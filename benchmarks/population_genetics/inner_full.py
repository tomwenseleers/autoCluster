"""Make one more (inner) full marker mask for the K sensitivity analysis."""

import argparse
import shutil
from pathlib import Path

import numpy as np
from verify import verify

from panel import panel

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", required=True, choices=["1kg", "hgdp"])
    p.add_argument("--plink", default="plink2")
    opt = p.parse_args()
    plink = Path(shutil.which(opt.plink) or opt.plink).resolve(strict=True)
    root = Path.cwd()
    panel(root, opt.cohort, 0, plink, True)
    base = root / "panels/0" / opt.cohort
    X, I, _ = verify(base)
    Y, J, V = verify(str(base) + "_cv")
    for a, i, b, j, v in zip(X, I, Y, J, V):
        assert np.intersect1d(i, j).size == 0 and np.array_equal(a[:, j].ravel(), v)
        train = a.copy()
        train[:, j] = 3
        assert np.array_equal(train, b)
    print("Validated the inner mask at all retained SNPs")
