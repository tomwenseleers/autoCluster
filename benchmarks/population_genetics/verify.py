"""Check both PLINK masks, the linkage-pruned panel and the optional full dataset.
Run after panel.py, before fitting. Only counts and file digests are recorded.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

from panel import unpack
from pca import load_panel, read_hold
from prepare import SOURCES, file_sha

here = Path(__file__).resolve().parent


def verify(src):
    blocks, targets = load_panel(src)
    held = read_hold(src)
    n = blocks[0].shape[1]
    chunks = []
    with open(str(src) + ".bed", "rb") as f:
        assert f.read(3) == bytes([108, 27, 1])
        for x, t in zip(blocks, targets):
            assert (x[:, t] == 3).all()
            codes = np.fromfile(f, "u1", len(x) * ((n + 3) // 4)).reshape(len(x), -1)
            assert np.array_equal(unpack(codes, n), x)
            chunks.append(len(x) * len(t))
        assert not f.read(1)
    assert np.all(np.bincount(np.concatenate(targets), minlength=n) == 2)
    assert held.size == sum(chunks) and held.max() <= 3
    return blocks, targets, np.split(held, np.cumsum(chunks)[:-1])


def check(co, full=False, strict=True):
    base = Path("panels/1000") / co
    with open(here / "panels.csv") as f:
        for i in csv.DictReader(f):
            if i["cohort"] != co:
                continue
            if i["mask"] == "full" and not full:
                continue
            p = Path("panels") / ("0" if i["mask"] == "full" else "1000") / i["file"]
            if strict and (p.stat().st_size != int(i["bytes"]) or file_sha(p) != i["sha256"]):
                raise ValueError(f"Check PLINK version or panel provenance for {p}")
    train, outer, truth = verify(base)
    nested, inner, val = verify(str(base) + "_cv")
    if full:
        alltrain, alltest, alltruth = verify(Path("panels/0") / co)
        loci = {v.split()[1] for v in base.with_suffix(".bim").read_text().splitlines()}
    n = train[0].shape[1]
    for j in range(22):
        assert np.intersect1d(inner[j], outer[j]).size == 0
        assert np.array_equal(train[j][:, inner[j]].ravel(), val[j])
        check = train[j].copy()
        check[:, inner[j]] = 3
        assert np.array_equal(check, nested[j])
        if full:
            assert np.array_equal(outer[j], alltest[j])
            pref = Path("chrom") / co / str(j + 1)
            ids = [line.split()[1] for line in pref.with_suffix(".bim").read_text().splitlines()]
            choose = [v in loci for v in ids]
            x = np.memmap(
                pref.with_suffix(".bed"),
                mode="r",
                dtype="u1",
                offset=3,
                shape=(len(ids), (n + 3) // 4),
            )
            original = unpack(x, n)
            assert np.array_equal(original[:, outer[j]].ravel(), alltruth[j])
            assert np.array_equal(original[choose][:, outer[j]].ravel(), truth[j])
            original[:, outer[j]] = 3
            assert np.array_equal(original, alltrain[j])
            assert np.array_equal(original[choose], train[j])
    print(
        "Verified",
        co,
        n,
        "samples. Held calls:",
        sum(int(np.sum(x < 3)) for x in truth),
        "full:",
        sum(int(np.sum(x < 3)) for x in alltruth) if full else "skipped",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", nargs="+", choices=SOURCES, default=list(SOURCES))
    parser.add_argument("--full", action="store_true")
    parser.add_argument(
        "--new-version",
        action="store_true",
        help="Allow PLINK version changes. Do not compare to published panel hashes.",
    )
    args = parser.parse_args()
    for cohort in args.cohort:
        check(cohort, args.full, not args.new_version)
