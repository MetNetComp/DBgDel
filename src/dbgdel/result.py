"""Portable run directories and round-trip strategy checks."""

import csv
import json
import platform
from importlib.metadata import version
from pathlib import Path

import scipy


def write_csv(path, header, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def read_strategy(model, path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f, strict=True)
        if next(rows, None) != ["gene", "retained"]:
            raise ValueError("Expected gene,retained")
        flags = {}
        for row in rows:
            if len(row) != 2 or row[1] not in ("0", "1") or row[0] in flags:
                raise ValueError(f"Invalid strategy at line {rows.line_num}")
            flags[row[0]] = row[1]
        if set(flags) != set(model.genes):
            raise ValueError("Strategy must cover exactly the model genes")
        return {gene for gene, flag in flags.items() if flag == "0"}


def save_run(model, result, output, *, source="custom", pool_source="provided"):
    folder = Path(output)
    folder.mkdir(parents=True, exist_ok=False)
    write_csv(folder / "pool.csv", ["Remaining_gene"], ([g] for g in result["pool"]))
    history = result["history"]
    fields = ["iteration", "deletions", "growth", "production", "min_production"]
    write_csv(
        folder / "history.csv", fields, ([row[k] for k in fields] for row in history)
    )
    deleted = result["deleted"]
    if deleted is not None:
        removed = set(deleted)
        write_csv(
            folder / "strategy.csv",
            ["gene", "retained"],
            ([g, int(g not in removed)] for g in model.genes),
        )
    summary = {
        "model": str(source),
        "pool_source": str(pool_source),
        "pool_size": len(result["pool"]),
        "target": result["target"],
        "settings": result["settings"],
        "status": result["status"],
        "iterations": len(history),
        "verified_result": history[-1] if deleted is not None else None,
        "versions": {
            "dbgdel": version("dbgdel"),
            "python": platform.python_version(),
            "scipy": scipy.__version__,
        },
    }
    (folder / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return summary
