"""Compare logistic factors at the fitted GMF rank and assess two PCA decoders.
The chosen GMF dimension comes only from the training matrix.
"""

import argparse
import csv
import json
import subprocess as sp
import time
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from pca import benchmark, get_scores, load_panel


def fit_observed(data, target, U):
    """OLS with an intercept on observed calls at each SNP, with no test imputation."""
    q = np.column_stack((np.ones(len(U)), np.sqrt(len(U)) * U))
    result = []
    for block, ix in zip(data, target):
        assert np.all(block[:, ix] == 3)
        observed = block != 3
        # Every SNP starts with the same held group. Remove any extra non-calls.
        keep = np.ones(len(q), dtype=bool)
        keep[ix] = False
        A = q[keep]
        usable = observed[:, keep]
        gt = np.where(usable, block[:, keep], 0.0)
        xy = gt @ A
        xx = A.T @ A
        if usable.all():
            b = np.linalg.solve(xx, xy.T).T
        else:
            xtx = xx - ((~usable) @ (A[:, :, None] * A[:, None, :]).reshape(len(A), -1)).reshape(
                -1, len(xx), len(xx)
            )
            b = np.linalg.solve(xtx, xy[:, :, None])[:, :, 0]
        check = usable[0]
        ref, _, d, _ = np.linalg.lstsq(A[check], gt[0, check], rcond=None)
        assert d == q.shape[1] and np.allclose(b[0], ref, rtol=1e-8, atol=1e-8)
        result.append(((b @ q[ix].T) / 2).ravel())
    return np.concatenate(result)


def compare(co, opt):
    src = Path("panels/1000") / co
    out = Path("main/1000") / co
    with (out / "auto48.time").open() as f:
        k = int(next(csv.DictReader(f))["rank"])
    if k != 10 and not (out / f"lfa{k}.time").is_file():
        sp.run(
            [
                opt.rscript,
                "--vanilla",
                Path(__file__).with_name("factor.R"),
                src,
                out / f"lfa{k}",
                "lfa",
                str(k),
                str(opt.threads),
            ],
            check=True,
        )
    arg = (opt.threads, opt.plink, opt.pcaone, opt.wsl)
    if not (out / f"plink{k}.json").is_file():
        benchmark(src, out, "plink", k, *arg)
    cv = np.argmin(np.loadtxt(out / "cv/plink48.cv"))
    G, ix = load_panel(src)
    for count in dict.fromkeys((10, k, cv)):
        if count <= 0:
            continue
        for model in ("ols", "emu"):
            prefix = out / (model + str(count))
            if prefix.with_suffix(".json").is_file():
                continue
            if model == "ols":
                eig = out / f"plink{count}"
                u = np.load(eig.with_suffix(".npy"))
                meta = json.loads(eig.with_suffix(".json").read_text())
                t = meta["process_s"]
                native = meta["native_s"]
            else:
                u, native, t = get_scores("emu", src, prefix, count, *arg)
            tic = time.perf_counter()
            score = fit_observed(G, ix, u)
            assert np.all(np.isfinite(score))
            score.astype("<f8", copy=False).tofile(prefix.with_suffix(".bin"))
            pred = time.perf_counter() - tic
            meta = dict(
                engine=model,
                k=int(count),
                process_s=t,
                native_s=native,
                prediction_s=pred,
                total_s=t + pred,
            )
            print(co, meta, flush=True)
            prefix.with_suffix(".json").write_text(json.dumps(meta))
            np.save(prefix.with_suffix(".npy"), u)


def emu_validation(co, opt):
    """Refit EMU at every candidate dimension because its input completion depends on rank."""
    from panel import writer
    from pca import read_hold

    src = Path("panels/1000") / (co + "_cv")
    folder = Path("main/1000") / co
    cv = folder / "cv"
    cv.mkdir(parents=True, exist_ok=True)
    arg = (opt.threads, opt.plink, opt.pcaone, opt.wsl)
    G, ix = load_panel(src)
    y = read_hold(src)
    keep = y != 3
    target = y[keep].astype(float)
    ref = np.loadtxt(cv / "plink48.cv")[0]
    rows = []
    for k in (0, *range(1, 17), 20, 24):
        name = cv / ("emu" + str(k))
        record = name.with_suffix(".json")
        if record.exists():
            row = json.loads(record.read_text())
        else:
            if k:
                u, native, t = get_scores("emu", src, name, k, *arg)
                status = (
                    "Converged"
                    if "come to convergence!" in name.with_suffix(".log").read_text()
                    else "No convergence message"
                )
            else:
                u = np.empty((G[0].shape[1], 0))
                native = t = 0.0
                status = ""
            begin = time.perf_counter()
            est = fit_observed(G, ix, u)
            tm = time.perf_counter() - begin
            assert np.all(np.isfinite(est)) and est.shape == y.shape
            mse = np.mean((np.clip(2 * est[keep], 0, 2) - target) ** 2)
            if k == 0:
                assert abs(mse - ref) < 1e-12
            row = dict(
                dimension=k,
                n=len(target),
                rmse=np.sqrt(mse),
                improvement_pct=100 * (1 - mse / ref),
                seconds=t + tm,
                status=status,
            )
            record.write_text(json.dumps(row))
        assert row["dimension"] == k and row["n"] == len(target)
        print(co, "inner", row, flush=True)
        rows.append(row)
    best = min(rows, key=lambda x: x["rmse"])["dimension"]
    for row in rows:
        row["selected"] = int(best == row["dimension"])
    writer(cv / "emu_inner.csv", rows)
    print(co, "validation winner", best, "total s", sum(row["seconds"] for row in rows), flush=True)
    if not best:
        return
    prefix = folder / ("emu" + str(best))
    if prefix.with_suffix(".json").is_file():
        assert prefix.with_suffix(".bin").is_file()
        return
    src = Path("panels/1000") / co
    G, ix = load_panel(src)
    u, native, t = get_scores("emu", src, prefix, best, *arg)
    start = time.perf_counter()
    score = fit_observed(G, ix, u)
    assert np.all(np.isfinite(score))
    score.astype("<f8", copy=False).tofile(prefix.with_suffix(".bin"))
    pred = time.perf_counter() - start
    meta = dict(
        engine="emu", k=best, process_s=t, native_s=native, prediction_s=pred, total_s=t + pred
    )
    print(co, meta, flush=True)
    prefix.with_suffix(".json").write_text(json.dumps(meta))
    np.save(prefix.with_suffix(".npy"), u)


def retry_emu(co, opt):
    """Check that the 100-iteration stopping limit did not drive dimension selection."""
    from panel import writer
    from pca import read_hold

    src = Path("panels/1000") / (co + "_cv")
    cv = Path("main/1000") / co / "cv"
    with (cv / "emu_inner.csv").open() as f:
        grid = list(csv.DictReader(f))
    G, ix = load_panel(src)
    y = read_hold(src)
    keep = y != 3
    target = y[keep].astype(float)
    rows = []
    for rec in grid:
        k = int(rec["dimension"])
        if not k or rec["status"] == "Converged":
            continue
        assert "EM-PCA did not converge" in (cv / f"emu{k}.log").read_text()
        name = cv / ("long_emu" + str(k))
        record = name.with_suffix(".json")
        if record.exists():
            row = json.loads(record.read_text())
        else:
            u, _, wall = get_scores(
                "emu", src, name, k, opt.threads, opt.plink, opt.pcaone, opt.wsl, max_iter=400
            )
            toc = time.perf_counter()
            est = fit_observed(G, ix, u)
            tm = time.perf_counter() - toc
            rmse = np.sqrt(np.mean((np.clip(2 * est[keep], 0, 2) - target) ** 2))
            status = (
                "Converged"
                if "come to convergence!" in name.with_suffix(".log").read_text()
                else "Iteration limit"
            )
            assert np.isfinite(rmse)
            row = dict(dimension=k, retry_rmse=rmse, retry_seconds=wall + tm, retry_status=status)
            record.write_text(json.dumps(row))
        rows.append(row)
        print(co, k, float(rec["rmse"]), row, flush=True)
    if rows:
        writer(cv / "emu_retry.csv", rows)
    updated = {str(item["dimension"]): item["retry_rmse"] for item in rows}
    print(
        "Selection before and after the check",
        co,
        min(grid, key=lambda x: float(x["rmse"]))["dimension"],
        min(grid, key=lambda x: updated.get(x["dimension"], float(x["rmse"])))["dimension"],
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", nargs="+", choices=["1kg", "hgdp"], default=["hgdp", "1kg"])
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--plink", default="plink2")
    p.add_argument("--pcaone", default="PCAone")
    p.add_argument("--wsl")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument(
        "--validate-emu",
        action="store_true",
        help="Tune EMU by an inner chromosome holdout, then refit only the selected model",
    )
    p.add_argument(
        "--retry-emu",
        action="store_true",
        help="Check the effect of increasing the EM iteration limit for unfinished validation fits",
    )
    opt = p.parse_args()
    with threadpool_limits(limits=min(4, opt.threads), user_api="blas"):
        for ds in opt.cohort:
            if opt.retry_emu:
                retry_emu(ds, opt)
            elif opt.validate_emu:
                emu_validation(ds, opt)
            else:
                compare(ds, opt)
