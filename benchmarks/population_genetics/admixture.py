"""Admixture, fixed and automatic K, on the same masked two-bit inputs.

The default mode compares the published settings. --grid performs a separate
inner cross-validation among specified dimensions. It never reads outer test
genotypes. On Windows, --wsl Ubuntu uses fastmixture2 inside Linux.
"""

import argparse
import csv
import json
import subprocess as sp
import time
from pathlib import Path

import numpy as np

from evaluate import aggregate, grouped
from panel import writer
from pca import load_panel, read_hold


def fm(src, tag, k, threads, binary, wsl=None, version=2):
    G, ix = load_panel(src)
    n = G[0].shape[1]
    p = sum(map(len, G))
    tag.parent.mkdir(exist_ok=True, parents=True)
    seed = 42 if version == 2 else 1
    cmd = [
        binary,
        "--bfile",
        str(src),
        "--K",
        str(k),
        "--threads",
        str(threads),
        "--seed",
        str(seed),
        "--out",
        str(tag),
    ]
    if version == 1:
        cmd = [
            binary,
            "-b",
            str(src),
            "-k",
            str(k),
            "-t",
            str(threads),
            "-s",
            str(seed),
            "-o",
            str(tag),
        ]
    if wsl:
        wd = Path.cwd().resolve().as_posix()
        cmd = ["wsl.exe", "-d", wsl, "--cd", "/mnt/" + wd[0].lower() + wd[2:], "--"] + [
            s.replace("\\", "/") for s in cmd
        ]
    start = time.perf_counter()
    res = sp.run(cmd, stdout=sp.PIPE, stderr=sp.STDOUT)
    end = time.perf_counter()
    Path(str(tag) + ".stdout").write_bytes(res.stdout)
    if res.returncode:
        raise RuntimeError(res.stdout.decode(errors="replace")[-900:])
    q = np.loadtxt(str(tag) + f".K{k}.s{seed}.Q", ndmin=2)
    a = np.loadtxt(str(tag) + f".K{k}.s{seed}.P", ndmin=2)
    if a.shape == (k, p):
        a = a.T
    assert a.shape == (p, k) and q.shape == (n, k)
    assert np.max(abs(q.sum(1) - 1)) < 0.001 and a.min() >= 0 and a.max() <= 1 and q.min() >= -1e-8
    # Check allele orientation using training genotypes only.
    means = []
    for block in G:
        ixok = block != 3
        means.append(np.sum(block, axis=1, where=ixok) / (2 * ixok.sum(1)))
    mu = np.concatenate(means)
    cond = a @ q.mean(0)
    rho = np.corrcoef(mu, cond)[0, 1]
    assert abs(rho) > 0.98
    if version == 2:
        assert rho > 0  # P is the frequency of BIM A1
    if rho < 0:
        a = 1 - a
    with open(str(tag) + ".bin", "wb") as f:
        off = 0
        for block, ids in zip(G, ix):
            endrow = off + len(block)
            y = a[off:endrow] @ q[ids].T
            y.astype("<f8").tofile(f)
            off = endrow
        assert off == p
    pr = time.perf_counter() - end
    np.savetxt(
        str(tag) + ".scores",
        q,
        delimiter=",",
        header=",".join("C" + str(i + 1) for i in range(k)),
        comments="",
    )
    info = dict(
        engine="fastmixture" + ("2" if version == 2 else ""),
        rank=k,
        training_correlation=float(rho),
        fit_s=end - start,
        predict_s=pr,
        total_s=end - start + pr,
    )
    Path(str(tag) + ".json").write_text(json.dumps(info))
    return info


def call(src, folder, k, engine, opt):
    autok = engine == "auto"
    key = {
        "auto": "admixture",
        "fixed": "fixed",
        "fastmixture": "fastmixture",
        "fastmixture2": "fm2_k",
    }[engine] + str(k)
    tag = folder / key
    folder.mkdir(exist_ok=True, parents=True)
    if opt.reuse and Path(str(tag) + ".bin").is_file():
        if engine.startswith("fast") and Path(str(tag) + ".json").is_file():
            return key, json.loads(Path(str(tag) + ".json").read_text())
        if not engine.startswith("fast") and Path(str(tag) + ".time").is_file():
            return key, next(csv.DictReader(open(str(tag) + ".time")))
    print(src, tag, time.ctime(), flush=True)
    if engine in ("auto", "fixed"):
        cmd = [
            opt.rscript,
            "--vanilla",
            str(Path(__file__).with_name("admixture.R")),
            str(src),
            str(tag),
            str(k),
            str(opt.threads),
        ]
        if not autok:
            cmd.append("fixed")
        with open(str(tag) + ".runlog", "wb") as f:
            sp.run(cmd, stdout=f, stderr=sp.STDOUT, check=True)
        result = next(csv.DictReader(open(str(tag) + ".time")))
    else:
        result = fm(
            src,
            tag,
            k,
            opt.threads,
            opt.binary or engine,
            opt.wsl,
            1 if engine == "fastmixture" else 2,
        )
    print(result, flush=True)
    return key, result


def inner(src, folder, engine, opts):
    G, ix = load_panel(src)
    held = read_hold(src)
    base = []
    for block, people in zip(G, ix):
        ok = block != 3
        p = np.sum(block, axis=1, where=ok) / (2 * ok.sum(1))
        base.append(np.repeat(p, len(people)))
    baseline = np.concatenate(base)
    assert len(held) == len(baseline)

    def score(y, p):
        # One chromosome at a time to keep memory bounded.
        off = 0
        rows = []
        for j, t in enumerate(ix):
            h = slice(off, off + len(t) * len(G[j]))
            rows += aggregate(y[h], dict(mean=baseline[h], model=p[h]), None)
            off = h.stop
        assert off == len(y)
        return grouped(rows)[1]

    options = []
    if 1 in opts.grid:
        options.append(dict(K=1, **score(held, baseline), seconds=0.0))
    for k in opts.grid:
        if k == 1:
            continue
        tag, z = call(src, folder, k, engine, opts)
        p = np.memmap(str(folder / tag) + ".bin", mode="r", dtype="<f8")
        assert len(p) == len(held)
        options.append(dict(K=k, **score(held, p), seconds=float(z["total_s"])))
        writer(folder / (engine + "_inner.csv"), options)
    return min(options, key=lambda r: (r["rmse"], r["K"]))["K"]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--per", type=int, default=1000)
    p.add_argument("--cohort", nargs="+", default=["hgdp", "1kg"])
    p.add_argument("--k", type=int, nargs="*", default=[11, 15])
    p.add_argument(
        "--engine", choices=["auto", "fixed", "fastmixture", "fastmixture2"], default="auto"
    )
    p.add_argument("--grid", type=int, nargs="+")
    p.add_argument("--folder", default="main")
    p.add_argument("--cap", type=int, default=16)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--binary")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--wsl")
    p.add_argument("--reuse", action="store_true")
    opt = p.parse_args()
    for cohort in opt.cohort:
        src = Path("panels") / str(opt.per) / cohort
        d = Path(opt.folder) / str(opt.per) / cohort
        ks = opt.k if opt.engine != "auto" else [opt.cap]
        ks = list(ks)
        if opt.grid:
            assert opt.engine != "auto"
            best = inner(str(src) + "_cv", d / "cv", opt.engine, opt)
            print("inner-fold dosage RMSE optimum", cohort, opt.engine, best, flush=True)
            if best > 1 and best not in ks:
                ks.append(best)
        for k in ks:
            call(src, d, k, opt.engine, opt)
