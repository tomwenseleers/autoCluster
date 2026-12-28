"""Score observed masked genotypes only. Write aggregate metrics and no personal data."""

import argparse
import csv
from pathlib import Path

import numpy as np

from panel import writer
from pca import load_panel, read_hold


def aggregate(Y, models, idx, exclude=False):
    # All estimators are evaluated on the *same* cells.
    keep = Y != 3
    if exclude:
        keep &= idx["unrelated"]
    y = Y[keep].astype(float)
    ref = models["mean"][keep]
    base_err = 2 * ref - y
    base = base_err @ base_err
    assert base > 0
    values = []
    for name, p in models.items():
        p = p[keep]
        assert np.isfinite(p).all()
        outside = np.sum((p < 0) | (p > 1))
        p = np.clip(p, 0.0, 1.0)
        err = 2 * p - y
        sse = err @ err
        # The modal genotype of Bin(2,p), breaking boundary ties in favour of 1.
        modal = (p >= 1 / 3).astype(int) + (p > 2 / 3).astype(int)
        # Common finite log-score convention. No trimming of calls.
        t = np.clip(p, 1e-6, 1 - 1e-6)
        nll = -np.sum(y * np.log(t) + (2 - y) * np.log1p(-t) + (y == 1) * np.log(2))
        values.append(
            dict(
                method=name,
                n=len(y),
                sse=sse,
                sse0=base,
                improvement_pct=100 * (1 - sse / base),
                rmse=np.sqrt(sse / len(y)),
                mae=np.mean(np.abs(err)),
                nll_nat=nll / len(y),
                modal_acc=100 * np.mean(modal == y),
                round_acc=100 * np.mean(np.rint(2 * p) == y),
                outside=int(outside),
            )
        )
    return values


def grouped(records):
    out = []
    for method in dict.fromkeys(r["method"] for r in records):
        sub = [r for r in records if r["method"] == method]
        n = sum(r["n"] for r in sub)
        total = lambda col: sum(r[col] for r in sub)
        avg = lambda col: sum(r[col] * r["n"] for r in sub) / n
        x = total("sse")
        b = total("sse0")
        pct = np.array([r["improvement_pct"] for r in sub])
        out.append(
            dict(
                method=method,
                n=n,
                rmse=np.sqrt(x / n),
                improvement_pct=100 * (1 - x / b),
                nll_nat=avg("nll_nat"),
                modal_acc=avg("modal_acc"),
                round_acc=avg("round_acc"),
                mae=avg("mae"),
                low_pct=pct.min(),
                high_pct=pct.max(),
                better=int(np.sum(pct > 1e-10)),
                outside=total("outside"),
            )
        )
    return out


def evaluate(per, name, folder, select=None):
    src = Path("panels") / str(per) / name
    G, ix = load_panel(src)
    held = read_hold(src)
    with open(str(src) + ".people") as f:
        keep = np.array([int(r["keep"]) == 1 for r in csv.DictReader(f)])
    d = Path(folder) / str(per) / name
    all_files = sorted(d.glob("*.bin"))
    preds = {
        f.stem: np.memmap(f, mode="r", dtype="<f8")
        for f in all_files
        if select is None or f.stem in select
    }
    assert preds and all(len(p) == len(held) for p in preds.values())
    start = 0
    all_rows = []
    unrel = []
    for c, (block, idx) in enumerate(zip(G, ix), start=1):
        end = start + len(block) * len(idx)
        assert np.all(block[:, idx] == 3)
        mask = block != 3
        avg = np.sum(block, axis=1, where=mask) / (2 * mask.sum(1))
        models = dict(mean=np.repeat(avg, len(idx)))
        models.update({k: v[start:end] for k, v in preds.items()})
        info = {"unrelated": np.tile(keep[idx], len(block))}
        events = held[start:end]
        for excluding, rows in ((False, all_rows), (True, unrel)):
            if excluding and keep.all():
                continue
            rows.extend(
                [dict(chr=c, **v) for v in aggregate(events, models, info, exclude=excluding)]
            )
        start = end
    assert start == len(held) and np.sum(held != 3) == sum(
        int(r["test"]) for r in csv.DictReader(open(str(src) + ".csv"))
    )
    writer(d / "by_chromosome.csv", all_rows)
    summary = grouped(all_rows)
    writer(d / "metrics.csv", summary)
    if unrel:
        writer(d / "restricted.csv", grouped(unrel))
    print(name, sum(map(len, G)), "SNPs,", summary[0]["n"], "called targets")
    for s in summary:
        print(
            "{method:>18}: {rmse:.6f} RMSE, {improvement_pct:.3f}% reduction in MSE, {nll_nat:.6f} log loss, {modal_acc:.2f}% modal, {better}/22".format(
                **s
            )
        )
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--per", type=int, default=1000)
    p.add_argument("--folder", default="main")
    p.add_argument("--cohort", nargs="+", default=["hgdp", "1kg"])
    p.add_argument("--select", nargs="+")
    opts = p.parse_args()
    for ds in opts.cohort:
        evaluate(opts.per, ds, opts.folder, opts.select)
