"""Select balanced common-SNP panels, generate the masks and check PLINK coding.

All inputs from prepare.py. Never give the *.truth files to a training routine.
An inner fold (when requested) is for selecting a comparator's dimension.
"""

import argparse
import csv
import shutil
import subprocess as sp
from pathlib import Path

import numpy as np

from prepare import SOURCES, file_sha, sha, submission


# SNP-major BED: bits 00,01,10,11 mean A1/A1, missing, A1/A2, A2/A2.
def unpack(x, n):
    bits = (x[:, :, None] >> np.array([0, 2, 4, 6], dtype="u1")) & 3
    return np.array([2, 3, 1, 0], dtype="u1")[bits.reshape(len(x), -1)[:, :n]]


def pack(x):
    p, n = x.shape
    bits = np.zeros((p, (n + 3) // 4 * 4), dtype="u1")
    bits[:, :n] = np.array([3, 2, 0, 1], dtype="u1")[x]
    return np.bitwise_or.reduce(
        bits.reshape(p, -1, 4) << np.array([0, 2, 4, 6], dtype="u1"), axis=2
    )


def writer(p, rows):
    with p.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)


def check_bed(dst, exe, n):
    # Independent allele count/missingness check on every training SNP.
    c = sp.run(
        [exe, "--bfile", dst, "--memory", "4096", "--freq", "counts", "--out", dst],
        capture_output=True,
    )
    if c.returncode:
        raise RuntimeError(c.stderr.decode(errors="replace")[-350:])
    G = np.memmap(dst.with_suffix(".train"), mode="r", dtype="u1").reshape(-1, n)
    snps = [v.split() for v in dst.with_suffix(".bim").read_text().splitlines()]
    with dst.with_suffix(".acount").open() as f:
        for i, r in enumerate(csv.DictReader(f, delimiter="\t")):
            assert r["ID"] == snps[i][1] and r["ALT"] == snps[i][4]
            assert int(r["ALT_CTS"]) == G[i, G[i] != 3].sum()
            assert int(r["OBS_CT"]) == 2 * np.sum(G[i] != 3)
    assert i == len(G) - 1


def panel(root, cohort, per, exe, nested=False):
    psam, ids, folds = submission(cohort, root / "raw")
    n = len(ids)
    group = np.array([folds[s] for s in ids])
    d = root / "panels" / str(per)
    d.mkdir(exist_ok=True, parents=True)
    dst = d / (cohort + ("_cv" if nested else ""))
    excluded = (
        set((root / "raw/deg2_phase3.king.cutoff.out.id").read_text().split()[1:])
        if cohort == "1kg" and (root / "raw/deg2_phase3.king.cutoff.out.id").is_file()
        else set()
    )
    assert excluded <= set(ids)
    with psam.open() as f:
        rows = [
            dict(fold=folds[r["#IID"]], keep=int(r["#IID"] not in excluded))
            for r in csv.DictReader(f, delimiter="\t")
        ]
    writer(dst.with_suffix(".people"), rows)
    dst.with_suffix(".fam").write_text("".join(f"0 {i + 1} 0 0 0 -9\n" for i in range(n)))
    info = []
    with (
        dst.with_suffix(".train").open("wb") as training,
        dst.with_suffix(".bed").open("wb") as bed,
        dst.with_suffix(".bim").open("w") as bim,
        dst.with_suffix(".truth").open("wb") as truth,
    ):
        bed.write(bytes([108, 27, 1]))
        for ch in range(1, 23):
            src = root / "chrom" / cohort / str(ch)
            with src.with_suffix(".csv").open() as f:
                meta = next(csv.DictReader(f))
            assert file_sha(src.with_suffix(".bed")) == meta["bed_sha256"]
            assert file_sha(src.with_suffix(".bim")) == meta["bim_sha256"]
            assert [v.split()[1] for v in src.with_suffix(".fam").read_text().splitlines()] == ids
            variants = src.with_suffix(".bim").read_text().splitlines()
            assert len(variants) == int(meta["pruned"]) >= per >= 0
            # Fixed SHA-256 lottery within each chromosome. Smaller panels nest in larger ones.
            idx = (
                list(range(len(variants)))
                if per == 0
                else sorted(
                    sorted(
                        range(len(variants)),
                        key=lambda i: sha("gmf-snp-" + cohort + "-" + variants[i].split()[1]),
                    )[:per]
                )
            )
            bim.writelines(variants[i] + "\n" for i in idx)
            with src.with_suffix(".bed").open("rb") as f:
                assert f.read(3) == bytes([108, 27, 1])
            block = np.memmap(
                src.with_suffix(".bed"),
                mode="r",
                dtype="u1",
                offset=3,
                shape=(len(variants), (n + 3) // 4),
            )
            G = unpack(block[idx], n)
            assert np.array_equal(unpack(pack(G), n), G)
            outer = group == (ch - 1) % 11
            assert np.sum(outer) == int(meta["held_people"])
            assert set(src.with_suffix(".hold").read_text().split()[1:]) == set(
                np.array(ids)[outer]
            )
            train = G.copy()
            train[:, outer] = 3
            if nested:
                train[:, group == ch % 11] = 3
            target = (group == ch % 11) if nested else outer
            held = G[:, target]
            observed = train < 3
            ac = np.sum(train, axis=1, where=observed)
            den = 2 * observed.sum(axis=1)
            assert np.all((ac > 0) & (ac < den))
            assert np.all(train[:, target] == 3)
            train.tofile(training)
            held.tofile(truth)
            pack(train).tofile(bed)
            info.append(
                dict(
                    dataset=cohort,
                    chr=ch,
                    n=n,
                    raw=meta["raw"],
                    filtered=meta["filtered"],
                    pruned=meta["pruned"],
                    panel=len(idx),
                    train=int(observed.sum()),
                    no_call=int(np.sum(G == 3)),
                    test=int(np.sum(held < 3)),
                    hidden=int(held.size),
                    mf=round(float(np.min(np.minimum(ac / den, 1 - ac / den))), 6),
                )
            )
    writer(dst.with_suffix(".csv"), info)
    check_bed(dst, exe, n)
    print(
        dst.name,
        "per chr",
        per,
        "n",
        n,
        "SNPs",
        sum(r["panel"] for r in info),
        "train",
        sum(r["train"] for r in info),
        "test",
        sum(r["test"] for r in info),
        "natural gaps",
        sum(r["no_call"] for r in info),
        "SHA256",
        file_sha(dst.with_suffix(".train")),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--plink", default="plink2")
    parser.add_argument(
        "--per", type=int, nargs="+", default=[1000], help="0 keeps all LD-pruned variants"
    )
    parser.add_argument("--cohort", nargs="+", choices=SOURCES, default=list(SOURCES))
    parser.add_argument("--cv", action="store_true")
    cfg = parser.parse_args()
    exe = Path(shutil.which(cfg.plink) or cfg.plink).resolve(strict=True)
    for per in cfg.per:
        for ds in cfg.cohort:
            panel(cfg.root.resolve(), ds, per, exe)
            if cfg.cv and per > 0:
                panel(cfg.root.resolve(), ds, per, exe, True)
