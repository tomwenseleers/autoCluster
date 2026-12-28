"""Read the complement of the balanced panel, one chromosome at a time."""

import argparse
from pathlib import Path

import numpy as np

from panel import unpack
from pca import load_panel


def get_blocks(src, cohort):
    G, ix = load_panel(src)
    snps = {z.split()[1] for z in Path(str(src) + ".bim").read_text().splitlines()}
    n = G[0].shape[-1]
    assert len(snps) == sum(map(len, G))
    for ch in range(1, 23):
        pref = Path("chrom") / cohort / str(ch)
        s = [z.split()[1] for z in pref.with_suffix(".bim").read_text().splitlines()]
        block = np.memmap(
            pref.with_suffix(".bed"), mode="r", dtype="u1", offset=3, shape=(len(s), (n + 3) // 4)
        )
        keep = np.array([v not in snps for v in s])
        assert (~keep).sum() == len(G[ch - 1]) and keep.sum() > 0
        check = unpack(block[~keep], n)
        check[:, ix[ch - 1]] = 3
        assert np.array_equal(check, G[ch - 1])
        new = unpack(block[keep], n)
        held = new[:, ix[ch - 1]].copy()
        new[:, ix[ch - 1]] = 3
        yield ch, new, held


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--per", type=int, default=1000)
    p.add_argument("--cohort", nargs="+", default=["hgdp", "1kg"])
    opt = p.parse_args()
    for c in opt.cohort:
        dest = Path("transfer") / str(opt.per) / c
        dest.mkdir(exist_ok=True, parents=True)
        for ch, train, val in get_blocks(Path("panels") / str(opt.per) / c, c):
            train.tofile(dest / (str(ch) + ".train"))
            val.tofile(dest / (str(ch) + ".truth"))
            print(c, ch, len(train), np.sum(train != 3), np.sum(val != 3), flush=True)
