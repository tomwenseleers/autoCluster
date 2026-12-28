"""Build matched, training-filtered genotype panels from the PLINK 2 resources.
Use a private working directory. Inputs stay there. This does not publish genotypes.
"""

import argparse
import csv
import hashlib
import re
import shutil
import subprocess as sp
import tempfile
import time
from pathlib import Path

import zstandard as zstd

SOURCES = {"1kg": ("phase3_corrected.psam", 2504), "hgdp": ("hgdp.psam", 929)}


def file_pair(dataset, chrom):
    base = f"chr{chrom}_phase3" if dataset == "1kg" else f"hgdp_chr{chrom}"
    return (base + ".pgen.zst", base + "_noannot.pvar.zst")


def sha(x):
    return hashlib.sha256(x.encode("ascii")).hexdigest()


def file_sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def submission(dataset, path):
    psam = path / SOURCES[dataset][0]
    with psam.open() as f:
        ids = [r["#IID"] for r in csv.DictReader(f, delimiter="\t")]
    assert len(set(ids)) == len(ids) == SOURCES[dataset][1]
    # One fold per person. Exclude that fold on two chromosomes 11 apart.
    order = sorted(ids, key=lambda x: sha("gmf-genomes-2026-" + x))
    folds = {x: i % 11 for i, x in enumerate(order)}
    return psam, ids, folds


def batch(dataset, chrom, root, exe, threads):
    path = root / "raw"
    out = root / "chrom" / dataset
    out.mkdir(parents=True, exist_ok=True)
    tag = out / str(chrom)
    final = tag.with_suffix(".csv")
    if final.exists():
        print("already prepared", dataset, chrom)
        return
    start = time.monotonic()
    pgen, pvar = [path / p for p in file_pair(dataset, chrom)]
    if not (pgen.is_file() and pvar.is_file()):
        raise FileNotFoundError((pgen, pvar))
    if shutil.disk_usage(root).free < 15 * 2**30:
        raise OSError("Please run on storage with more free space")
    psam, ids, folds = submission(dataset, path)
    test = [x for x in ids if folds[x] == (chrom - 1) % 11]
    rem = tag.with_suffix(".hold")
    rem.write_text("#IID\n" + "\n".join(test) + "\n")
    assert set(ids) - set(test)
    with tempfile.TemporaryDirectory(prefix="prepare-", dir=out) as td:
        g = Path(td) / "raw.pgen"
        with pgen.open("rb") as inp, g.open("wb") as dest:
            zstd.ZstdDecompressor().copy_stream(inp, dest)
        base = [
            exe,
            "--pgen",
            g,
            "--pvar",
            pvar,
            "--psam",
            psam,
            "--chr",
            str(chrom),
            "--snps-only",
            "just-acgt",
            "--min-alleles",
            "2",
            "--max-alleles",
            "2",
            "--set-all-var-ids",
            "@:#",
            "--rm-dup",
            "exclude-all",
            "--threads",
            str(threads),
            "--memory",
            "4096",
            "--seed",
            "20261228",
        ]

        def plink(*args):
            r = sp.run(base + list(args), cwd=td, stdout=sp.PIPE, stderr=sp.STDOUT)
            s = r.stdout.decode(errors="replace")
            if r.returncode:
                raise RuntimeError(s[-1408:])
            return s

        # Both frequency and LD filters see training individuals only.
        qc = tag.with_suffix(".ld")
        msg = plink(
            "--out",
            qc,
            "--remove",
            rem,
            "--maf",
            "0.05",
            "--geno",
            "0.02",
            "--indep-pairwise",
            "200kb",
            "1",
            "0.2",
        )
        saved = Path(str(qc) + ".prune.in")
        size = sum(1 for _ in saved.open())
        assert size > 0 and f"--remove: {len(ids) - len(test)} samples remaining." in msg
        plink("--out", tag, "--extract", saved, "--make-bed")
        order = [x.split()[1] for x in tag.with_suffix(".fam").read_text().splitlines()]
        assert order == ids
        assert tag.with_suffix(".bed").stat().st_size == 3 + ((len(ids) + 3) // 4) * size
        with tag.with_suffix(".bim").open() as f:
            pos = [int(z.split()[3]) for z in f]
        assert len(pos) == len(set(pos)) == size and pos == sorted(pos)
        raw_count = re.search(r"([0-9]+) variants? (?:loaded|in\s)", msg)
        passed = re.search(r"([0-9]+) variants? remaining after", msg)
        assert raw_count and passed
        info = dict(
            cohort=dataset,
            chromosome=chrom,
            n=len(ids),
            held_people=len(test),
            raw=int(raw_count[1]) if raw_count else "",
            filtered=int(passed[1]) if passed else "",
            pruned=size,
            seconds=round(time.monotonic() - start, 2),
            pgen_sha256=file_sha(pgen),
            pvar_sha256=file_sha(pvar),
            psam_sha256=file_sha(psam),
            bim_sha256=file_sha(tag.with_suffix(".bim")),
            bed_sha256=file_sha(tag.with_suffix(".bed")),
        )
    with final.open("w", newline="") as f:
        z = csv.DictWriter(f, fieldnames=info)
        z.writeheader()
        z.writerow(info)
    print(
        dataset,
        chrom,
        "train",
        len(ids) - len(test),
        "raw",
        info["raw"],
        "freq+geno",
        info["filtered"],
        "retained",
        size,
        "seconds",
        info["seconds"],
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--plink", default="plink2")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--chrom", type=int, nargs="+", default=list(range(22, 0, -1)))
    parser.add_argument("--cohort", nargs="+", choices=SOURCES, default=list(SOURCES))
    cfg = parser.parse_args()
    exe = Path(shutil.which(cfg.plink) or cfg.plink).resolve(strict=True)
    for chrom in cfg.chrom:
        assert 1 <= chrom <= 22
        for dataset in cfg.cohort:
            batch(dataset, chrom, cfg.root.resolve(), exe, cfg.threads)


if __name__ == "__main__":
    main()
