"""Collate the public numerical results. Only cohort/chromosome-level values leave the work directory."""

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path

from panel import writer


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def meta(folder, key):
    """Time to fit and predict, excluding downloads, preprocessing and scoring."""
    output = folder / key
    rec = dict(dimension=0, seconds=0.0, fit_s=0.0, status="")
    if key == "mean":
        return rec
    if key.startswith("fm2_"):
        r = json.loads(output.with_suffix(".json").read_text())
        log = (folder / (key + ".K" + str(r["rank"]) + ".s42.log")).read_text()
        rec.update(
            dimension=r["rank"],
            seconds=r["total_s"],
            fit_s=r["fit_s"],
            status=re.search(r"Status: ([^\n]+)", log)[1].strip(),
        )
    elif key.startswith(("exact", "plink", "window", "approx", "ols", "emu")):
        r = json.loads(output.with_suffix(".json").read_text())
        rec.update(dimension=r["k"], seconds=r["total_s"], fit_s=r["process_s"])
    else:
        r = rows(output.with_suffix(".time"))[0]
        rec.update(dimension=int(r["rank"]), seconds=float(r["total_s"]), fit_s=float(r["fit_s"]))
        if r.get("cap_reached") == "TRUE":
            rec["status"] = "Rank cap"
    return rec


def inner(folder, co, report):
    inner_dir = folder / "cv"
    for engine, prefix in [("fixed", "fixed"), ("fastmixture2", "fm2_k")]:
        file = inner_dir / (engine + "_inner.csv")
        if not file.exists():
            continue
        curve = rows(file)
        if len(curve) != 16:
            continue
        k = min(curve, key=lambda r: float(r["rmse"]))["K"]
        for r in curve:
            assert r["K"] == "1" or r["method"] == "model"
            info = meta(inner_dir, prefix + r["K"]) if r["K"] != "1" else {"status": ""}
            report["validation"].append(
                dict(
                    cohort=co,
                    engine=engine,
                    dimension=r["K"],
                    n=r["n"],
                    rmse=r["rmse"],
                    improvement_pct=r["improvement_pct"],
                    selected=int(r["K"] == k),
                    seconds=r["seconds"],
                    status=info["status"],
                )
            )
    path = inner_dir / "emu_inner.csv"
    if path.exists():
        grid = rows(path)
        assert len(grid) == 19 and sum(int(row["selected"]) for row in grid) == 1
        retried = inner_dir / "emu_retry.csv"
        extra = {q["dimension"]: q for q in rows(retried)} if retried.exists() else {}
        for row in grid:
            if row["dimension"] in extra:
                row.update(extra[row["dimension"]])
                row["status"] = "Iteration limit"
            report["validation"].append(dict(cohort=co, engine="emu", **row))
    for engine in ["plink", "exact"]:
        file = inner_dir / (engine + "48.cv")
        if not file.exists():
            continue
        mse = list(map(float, file.read_text().splitlines()))
        assert len(mse) == 49
        j = mse.index(min(mse))
        n = sum(int(r["test"]) for r in rows(Path("panels/1000") / (co + "_cv.csv")))
        for d, y in enumerate(mse):
            # One nested eigendecomposition, charge the full path once.
            seconds = meta(inner_dir, engine + "48")["seconds"] if d == 48 else 0
            report["validation"].append(
                dict(
                    cohort=co,
                    engine=engine,
                    dimension=d,
                    n=n,
                    rmse=math.sqrt(y),
                    improvement_pct=100 * (1 - y / mse[0]),
                    selected=int(d == j),
                    seconds=seconds,
                    status="",
                )
            )


def transferred(folder, co, report):
    if not (folder / "new_markers.csv").exists():
        return
    data = rows(folder / "new_markers.csv")
    if not data or data[-1]["chr"] != "22":
        return
    reference = sum(float(r["sse"]) for r in data if r["method"] == "mean")
    for key in dict.fromkeys(r["method"] for r in data):
        block = [r for r in data if r["method"] == key]
        assert [int(r["chr"]) for r in block] == list(range(1, 23))
        assert len({r["rank"] for r in block}) == 1
        total = lambda col: sum(float(r[col]) for r in block)
        n = int(total("n"))
        report["transfer"].append(
            dict(
                cohort=co,
                method=key,
                dimension=block[0]["rank"],
                loci=int(total("p")),
                n=n,
                rmse=math.sqrt(total("sse") / n),
                improvement_pct=100 * (1 - total("sse") / reference),
                nll_nat=total("nll") / n,
                modal_acc=100 * total("called") / n,
                decoder_s=total("seconds"),
            )
        )
    report["transfer_by_chromosome"].extend(data)


def direct(per, co, root, report):
    base = root / str(per) / co
    if not (base / "metrics.csv").exists():
        return
    samples = rows(Path("panels") / str(per) / (co + ".csv"))
    n = sum(int(r["test"]) for r in samples)
    loci = sum(int(r["panel"]) for r in samples)
    des = dict(cohort=co, panel="full" if per == 0 else "balanced", loci=loci)
    calls = rows(base / "by_chromosome.csv")
    for row in rows(base / "metrics.csv"):
        key = row["method"]
        if key.startswith("fastmixture") or key.endswith("-shrink"):
            continue
        part = [r for r in calls if r["method"] == key]
        assert len(part) == 22 and sum(int(r["n"]) for r in part) == n == int(row["n"])
        sse = sum(float(r["sse"]) for r in part)
        sse0 = sum(float(r["sse0"]) for r in part)
        assert abs(float(row["rmse"]) - math.sqrt(sse / n)) < 1e-10
        assert abs(float(row["improvement_pct"]) - 100 * (1 - sse / sse0)) < 1e-8
        report["performance"].append(dict(**des, **row, **meta(base, key)))
        report["chromosomes"].extend(dict(**des, **r) for r in part)
        if (base / "restricted.csv").exists():
            sub = next(r for r in rows(base / "restricted.csv") if r["method"] == key)
            report["restricted"].append(dict(**des, **sub))
    for cap in (8, 16, 32):
        file = base / ("admixture" + str(cap) + "-trace.csv")
        if not file.exists():
            continue
        for r in rows(file):
            report["screen"].append(
                dict(**des, cap=cap, K=r["K"], loglik=r["loglik"], score=r["score"])
            )
    if (base / "mask.csv").exists():
        report["mask_overlap"].extend(rows(base / "mask.csv"))
    if (base / "sensitivity.csv").exists():
        report["sensitivity"].extend(rows(base / "sensitivity.csv"))
    if per == 1000:
        if (base / "auto48-trace.csv").exists():
            for r in rows(base / "auto48-trace.csv"):
                report["rank_path"].append(dict(cohort=co, **r))
        inner(base, co, report)
        transferred(base, co, report)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", nargs="+", choices=["hgdp", "1kg"], default=["1kg", "hgdp"])
    p.add_argument("--output", type=Path, default=Path("summary"))
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data = defaultdict(list)
    for co in sorted(args.cohort):
        for size in (1000, 0):
            direct(size, co, Path("main"), data)
    for row in data.get("validation", []):
        for field in ("retry_rmse", "retry_seconds", "retry_status"):
            row.setdefault(field, "")
    for name, table in data.items():
        writer(args.output / (name + ".csv"), table)
        print(name, len(table), "rows")
