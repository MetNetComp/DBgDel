"""Command-line interface for DBgDel."""

import argparse
import csv
import json
import random
import sys
from pathlib import Path
from zipfile import BadZipFile

from .model import DATASETS, intersect, load_model, read_pool
from .result import read_strategy, save_run, write_csv
from .solver import evaluate, search


def parser():
    root = argparse.ArgumentParser(
        prog="dbgdel",
        description="Search and check growth-coupled strategies in COBRA models.",
    )
    commands = root.add_subparsers(dest="command", required=True)
    commands.add_parser("datasets", help="List bundled models and pool sizes")
    pool = commands.add_parser("pool", help="Intersect remaining-gene CSVs")
    pool.add_argument(
        "--input", type=Path, help="Directory of CSVs (default: bundled 41 strategies)"
    )
    pool.add_argument("--output", required=True, type=Path, help="New CSV path")
    for name, desc in [
        ("validate", "Check model, target and gene pool"),
        ("run", "Search and verify a strategy"),
        ("check", "Re-evaluate a strategy CSV"),
    ]:
        sub = commands.add_parser(
            name, help=desc, formatter_class=argparse.ArgumentDefaultsHelpFormatter
        )
        source = sub.add_mutually_exclusive_group(required=True)
        source.add_argument("--dataset", choices=DATASETS, help="Bundled model")
        source.add_argument("--model", type=Path, help="Custom COBRA MAT file")
        sub.add_argument("--target", required=True, help="Exact metabolite ID")
        if name == "check":
            sub.add_argument("--strategy", type=Path, required=True)
            continue
        selection = sub.add_mutually_exclusive_group()
        selection.add_argument(
            "--pool", type=Path, help="Remaining_gene CSV overriding the preset"
        )
        selection.add_argument(
            "--random-size", type=int, help="Random control pool size"
        )
        selection.add_argument(
            "--no-pool", action="store_true", help="Allow all genes to vary"
        )
        sub.add_argument("--seed", type=int, help="Random control seed (default 0)")
        if name == "run":
            sub.add_argument(
                "--min-growth", type=float, default=0.001, help="Growth threshold"
            )
            sub.add_argument(
                "--min-production",
                type=float,
                default=0.001,
                help="Production threshold",
            )
            sub.add_argument(
                "--max-iter", type=int, default=10, help="Maximum candidates"
            )
            sub.add_argument(
                "--output", required=True, type=Path, help="New run directory"
            )
    return root


def execute(a):
    if a.command == "datasets":
        print("model\tgenes\treactions\tmetabolites\tpool")
        for s in DATASETS:
            m = load_model(s)
            print(s, len(m.genes), len(m.rxns), len(m.mets), len(m.pool), sep="\t")
        return 0
    if a.command == "pool":
        if a.input and a.output.resolve().parent == a.input.resolve():
            raise ValueError("Choose an output outside the strategy directory")
        genes = intersect(a.input) if a.input else intersect()
        if not genes:
            raise ValueError("The intersection is empty")
        a.output.parent.mkdir(parents=True, exist_ok=True)
        write_csv(a.output, ["Remaining_gene"], ([g] for g in sorted(genes)))
        print(f"{len(genes)} genes written to {a.output}")
        return 0
    source = a.dataset or a.model
    m = load_model(source)
    p = m.target(a.target)[-1]
    if p == m.growth:
        raise ValueError("Production and growth reactions must differ")
    if a.command == "check":
        print(json.dumps(evaluate(m, a.target, read_strategy(m, a.strategy)), indent=2))
        return 0
    if a.seed is not None and a.random_size is None:
        raise ValueError("--seed needs --random-size")
    if a.pool:
        pool, origin = read_pool(a.pool), a.pool
    elif a.random_size is not None:
        seed = a.seed or 0
        pool = set(random.Random(seed).sample(m.genes, a.random_size))
        origin = f"random size={a.random_size} seed={seed}"
    elif a.no_pool:
        pool, origin = set(), "none"
    elif a.dataset:
        pool, origin = m.pool, "preset"
    else:
        raise ValueError("Custom models require --pool, --random-size or --no-pool")
    m.check_pool(pool)
    if a.command == "validate":
        print(
            json.dumps(
                {
                    "model": str(source),
                    "genes": len(m.genes),
                    "reactions": len(m.rxns),
                    "target": a.target,
                    "reaction": m.rxns[p] if p < len(m.rxns) else "auxiliary demand",
                    "pool_size": len(pool),
                },
                indent=2,
            )
        )
        return 0
    if a.output.exists():
        raise ValueError(f"Output already exists: {a.output}")
    result = search(
        m,
        a.target,
        pool=pool,
        min_growth=a.min_growth,
        min_production=a.min_production,
        max_iter=a.max_iter,
    )
    print(
        json.dumps(
            save_run(m, result, a.output, source=source, pool_source=origin), indent=2
        )
    )
    return 0 if result["status"] == "verified" else 1


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        return execute(args)
    except (
        ValueError,
        OSError,
        RuntimeError,
        TypeError,
        IndexError,
        NotImplementedError,
        EOFError,
        csv.Error,
        BadZipFile,
    ) as e:
        print(f"dbgdel: {e}", file=sys.stderr)
        return 2
