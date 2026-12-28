"""Reproduce the two-cohort benchmark in an otherwise empty, private directory.

Run this script by path from the work directory. Every model gets the same
training mask. Each subprocess exits before the next measurement begins.
"""

import argparse
import csv
import os
import subprocess as sp
import sys
from pathlib import Path

base = Path(__file__).resolve().parent
steps = [
    "download",
    "prepare",
    "verify",
    "pca",
    "factors",
    "admixture",
    "validation",
    "matched",
    "score",
    "transfer",
    "large",
    "sensitivity",
    "report",
]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument("steps", nargs="+", choices=steps)
p.add_argument("--cohort", nargs="+", choices=["1kg", "hgdp"], default=["hgdp", "1kg"])
p.add_argument("--threads", type=int, default=16)
p.add_argument("--rscript", default="Rscript")
p.add_argument("--plink", default="plink2")
p.add_argument("--pcaone", default="PCAone")
p.add_argument("--fastmixture2", default="fastmixture2")
p.add_argument("--wsl", help="Optional WSL distribution for fastmixture2 and PCAone on Windows")
p.add_argument(
    "--full", action="store_true", help="Also prepare and check the full linkage-pruned matrices"
)
opt = p.parse_args()
if any((up / ".git").exists() for up in (Path.cwd(), *Path.cwd().parents)):
    p.error("Choose a private working directory outside the source repository.")
if not __debug__ or opt.threads < 1:
    p.error("Use a positive number of threads and leave Python assertions enabled.")
os.environ.update(
    R_GC_MEM_GROW="0",
    OMP_NUM_THREADS=str(opt.threads),
    MKL_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
)
co = ["--cohort", *opt.cohort]
ws = ["--wsl", opt.wsl] if opt.wsl else []
threads = ["--threads", str(opt.threads)]
plink = ["--plink", opt.plink]
admix = ["--binary", opt.fastmixture2, *ws]
pc = [*plink, "--pcaone", opt.pcaone, *ws]


def run(script, *args):
    cli = [opt.rscript, "--vanilla"] if script.endswith(".R") else [sys.executable, "-u"]
    print("Running", script, *args, flush=True)
    sp.run([*cli, base / script, *map(str, args)], check=True)


def best(folder, engine):
    with (folder / "cv" / (engine + "_inner.csv")).open() as f:
        return min(csv.DictReader(f), key=lambda x: float(x["rmse"]))["K"]


for step in opt.steps:
    if step == "download":
        run("download.py", *co)
    elif step == "prepare":
        run("prepare.py", *plink, "--threads", min(8, opt.threads), *co)
        run("panel.py", *plink, "--per", 1000, *([0] if opt.full else []), "--cv", *co)
    elif step == "verify":
        run("verify.py", *co, *(["--full"] if opt.full else []))
        run("verify.R", *["panels/1000/" + ds for ds in opt.cohort])
        run("validate_transfer.R")
    elif step == "pca":
        run("pca.py", *pc, *co, *threads, "--cv", 48, "--k", 10)
        run("pca.py", *pc, *co, *threads, "--engine", "approx", "window", "--k", 10)
    elif step == "factors":
        for ds in opt.cohort:
            mask = "panels/1000/" + ds
            out = Path("main/1000") / ds
            run("factor.R", mask, out / "auto48", "auto", 48, opt.threads)
            run("factor.R", mask, out / "lfa10", "lfa", 10, opt.threads)
            run("spectral.R", mask, out / "spectral48", 48, opt.threads)
            run("spectral.R", mask, out / "masked48", 48, opt.threads, "masked")
    elif step == "admixture":
        run("admixture.py", "--engine", "auto", "--rscript", opt.rscript, *threads, *co)
        run("admixture.py", "--engine", "fixed", "--rscript", opt.rscript, *threads, *co)
        run("admixture.py", "--engine", "fastmixture2", *admix, *threads, *co)
    elif step == "validation":
        for engine, cli in [("fixed", ["--rscript", opt.rscript]), ("fastmixture2", admix)]:
            run(
                "admixture.py",
                "--engine",
                engine,
                *cli,
                *threads,
                *co,
                "--grid",
                *range(1, 17),
                "--reuse",
            )
        run("matched.py", *pc, *co, *threads, "--validate-emu")
        run("matched.py", *pc, *co, *threads, "--retry-emu")
    elif step == "matched":
        run("matched.py", *pc, *co, *threads, "--rscript", opt.rscript)
        for limit in [8, 32]:
            run(
                "admixture.py",
                "--engine",
                "auto",
                "--rscript",
                opt.rscript,
                *threads,
                *co,
                "--cap",
                limit,
            )
    elif step == "score":
        run("evaluate.py", *co)
    elif step == "transfer":
        run("new_loci.py", *co)
        for ds in opt.cohort:
            out = Path("main/1000") / ds
            mse = (out / "cv/plink48.cv").read_text().splitlines()
            k = str(min(range(len(mse)), key=lambda i: float(mse[i])))
            with (out / "auto48.time").open() as meta:
                rank = next(csv.DictReader(meta))["rank"]
            methods = [
                "auto48",
                "plink10",
                "plink" + k,
                "spectral48",
                "lfa10",
                "admixture16",
                "fixed11",
                "fm2_k11",
                "fm2_k15",
                "fixed" + best(out, "fixed"),
                "fm2_k" + best(out, "fastmixture2"),
                "emu10",
                "emu" + rank,
                "lfa" + rank,
                "plink" + rank,
            ]
            methods.append("masked48")
            with (out / "cv/emu_inner.csv").open() as meta:
                emu_rank = next(
                    row["dimension"] for row in csv.DictReader(meta) if int(row["selected"])
                )
            if emu_rank != "0":
                methods.append("emu" + emu_rank)
            run("transfer.R", 1000, ds, opt.threads, "main", *dict.fromkeys(methods))
    elif step == "large":
        run("admixture.py", "--engine", "auto", "--rscript", opt.rscript, *threads, *co, "--per", 0)
        run("pca.py", *pc, *co, *threads, "--per", 0, "--k", 10)
        for ds in opt.cohort:
            run("spectral.R", "panels/0/" + ds, "main/0/" + ds + "/spectral48", 48, opt.threads)
        run(
            "admixture.py", "--engine", "fastmixture2", *admix, *threads, *co, "--per", 0, "--k", 15
        )
        if "hgdp" in opt.cohort:
            run(
                "admixture.py",
                "--engine",
                "fastmixture2",
                *admix,
                *threads,
                "--cohort",
                "hgdp",
                "--per",
                0,
                "--k",
                16,
            )
        run("evaluate.py", *co, "--per", 0)
    elif step == "sensitivity" and "hgdp" in opt.cohort:
        run("sensitivity.py", "--per", 1000, "--cohort", "hgdp", *threads, "--rscript", opt.rscript)
        if opt.full:
            run("inner_full.py", "--cohort", "hgdp", *plink)
            run(
                "sensitivity.py",
                "--per",
                0,
                "--cohort",
                "hgdp",
                *threads,
                "--rscript",
                opt.rscript,
                "--grid",
                16,
                17,
                20,
                24,
            )
            with Path("main/0/hgdp/sensitivity.csv").open() as f:
                k = min(csv.DictReader(f), key=lambda x: float(x["rmse"]))["K"]
            settings = ["--rscript", opt.rscript, *threads, "--cohort", "hgdp", "--per", 0]
            run("admixture.py", "--engine", "auto", *settings, "--cap", 32)
            run("admixture.py", "--engine", "fixed", *settings, "--k", k)
            run("evaluate.py", "--per", 0, "--cohort", "hgdp")
    elif step == "report":
        run("mask.py", *co, *(["--full"] if opt.full else []))
        run("report.py", *co)
