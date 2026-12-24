"""Read COBRA MAT structures and remaining-gene tables."""

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy import sparse
from scipy.io import loadmat

DATA = Path(__file__).parent / "data"
DATASETS = ("e_coli_core", "iMM904", "iML1515")


def read_pool(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f, strict=True)
        if next(rows, None) not in (["Remaining_gene"], ["Remaining genes"]):
            raise ValueError(f"{path}: expected a Remaining_gene column")
        genes = set()
        for row in rows:
            if len(row) != 1 or not row[0].strip():
                raise ValueError(f"{path}:{rows.line_num}: expected one gene ID")
            genes.add(row[0].strip())
        if not genes:
            raise ValueError(f"{path}: empty gene list")
        return genes


def intersect(directory=DATA / "strategies"):
    files = sorted(Path(directory).glob("*.csv"))
    if not files:
        raise ValueError("No strategy CSV files found")
    return set.intersection(*(read_pool(p) for p in files))


def parse_rule(rule, index):
    """Emit postfix gates. Each input refers to a gene or a previous gate."""
    tokens = iter(re.findall(r"[^()\s]+|[()]", rule))
    token = next(tokens, None)
    gates = []

    def expression(level=0):
        nonlocal token
        if level < 2:
            op = ("or", "and")[level]
            args = [expression(level + 1)]
            while token == op:
                token = next(tokens, None)
                args.append(expression(level + 1))
            if len(args) == 1:
                return args[0]
            gates.append((op, tuple(dict.fromkeys(args))))
            return len(index) + len(gates) - 1
        if token == "(":
            token = next(tokens, None)
            value = expression()
            if token != ")":
                raise ValueError(f"Unbalanced rule: {rule}")
        elif token in index:
            value = index[token]
        else:
            raise ValueError(f"Unknown gene or invalid rule: {rule}")
        token = next(tokens, None)
        return value

    root = expression()
    if token is not None:
        raise ValueError(f"Invalid rule: {rule}")
    return gates, root


@dataclass
class Model:
    genes: list
    rxns: list
    mets: list
    S: sparse.csc_matrix
    lb: np.ndarray
    ub: np.ndarray
    growth: int
    rules: dict
    pool: set

    def check_pool(self, pool):
        unknown = set(pool) - set(self.genes)
        if unknown:
            raise ValueError(f"Unknown genes: {sorted(unknown)[:5]}")

    def target(self, name):
        if name not in self.mets:
            raise ValueError(f"Unknown metabolite: {name}")
        for prefix in ("EX_", "DM_"):
            if prefix + name in self.rxns:
                return (
                    self.S,
                    self.lb.copy(),
                    self.ub.copy(),
                    self.rxns.index(prefix + name),
                )
        col = sparse.csc_matrix(
            ([-1.0], ([self.mets.index(name)], [0])), shape=(len(self.mets), 1)
        )
        return (
            sparse.hstack([self.S, col], format="csc"),
            np.r_[self.lb, 0.0],
            np.r_[self.ub, 999999.0],
            len(self.rxns),
        )


def load_model(source="e_coli_core"):
    bundled = source in DATASETS
    if source == "iML1515":
        with ZipFile(DATA / "iML1515.mat.zip") as z, z.open("iML1515.mat") as f:
            raw = loadmat(f, simplify_cells=True)
    else:
        path = DATA / f"{source}.mat" if bundled else Path(source)
        raw = loadmat(str(path), simplify_cells=True, appendmat=False)
    models = [v for v in raw.values() if isinstance(v, dict) and "S" in v]
    if len(models) != 1:
        raise ValueError("Expected one COBRA structure with S")
    m = models[0]
    missing = {"genes", "rxns", "mets", "lb", "ub", "c", "grRules"} - m.keys()
    if missing:
        raise ValueError(f"Missing fields: {sorted(missing)}")

    def ids(key):
        values = list(np.atleast_1d(m[key]))
        if (
            not values
            or any(not isinstance(x, str) or not x.strip() for x in values)
            or len(set(values)) != len(values)
        ):
            raise ValueError(f"Invalid or duplicate IDs in {key}")
        return values

    genes, rxns, mets = map(ids, ("genes", "rxns", "mets"))
    index = {g: i for i, g in enumerate(genes)}
    if any(re.search(r"[()\s]", g) or g in ("and", "or") for g in genes):
        raise ValueError("Gene IDs cannot contain parentheses, spaces or be and/or")
    n = len(rxns)
    S = sparse.csc_matrix(m["S"], dtype=float)
    if (
        S.shape != (len(mets), n)
        and 1 in (len(mets), n)
        and np.size(m["S"]) == len(mets) * n
    ):
        S = S.reshape((len(mets), n)).tocsc()
    lb, ub, c = (np.asarray(m[k], float).ravel() for k in ("lb", "ub", "c"))
    if (
        S.shape != (len(mets), n)
        or any(len(v) != n for v in (lb, ub, c))
        or len(np.atleast_1d(m["grRules"])) != n
    ):
        raise ValueError("Inconsistent model dimensions")
    if not np.isfinite(np.r_[S.data, lb, ub, c]).all() or (lb > ub).any():
        raise ValueError("Invalid bounds or nonfinite coefficients")
    senses = "".join(
        str(v) for v in np.asarray(m.get("csense", "E" * len(mets))).ravel()
    )
    if (
        np.any(m.get("b", 0))
        or ("b" in m and np.size(m["b"]) != len(mets))
        or senses != "E" * len(mets)
        or "C" in m
    ):
        raise ValueError(
            "Only equality balances S v = 0 without extra constraints are supported"
        )
    if np.count_nonzero(c) != 1 or c.max() != 1:
        raise ValueError("Expected one unit growth objective")
    rules = {}
    for i, r in enumerate(np.atleast_1d(m["grRules"])):
        if np.size(r) and str(r).strip():
            rules[i] = parse_rule(str(r), index)
    pool = read_pool(DATA / f"{source}_ex.csv") if bundled else set()
    model = Model(genes, rxns, mets, S, lb, ub, int(c.argmax()), rules, pool)
    model.check_pool(pool)
    return model
