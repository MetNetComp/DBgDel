"""Sparse DBgDel formulation and independent growth/production checks."""

from math import isfinite
from numbers import Integral

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def _lp(S, lb, ub, objective, sign=-1):
    cost = np.zeros(len(lb))
    cost[objective] = sign
    fit = linprog(
        cost,
        A_eq=S,
        b_eq=np.zeros(S.shape[0]),
        bounds=np.column_stack((lb, ub)),
        method="highs",
    )
    if fit.status == 2:
        return None
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x


def evaluate(model, target, deleted):
    """Report maximum growth, one optimum's production and its lower envelope."""
    deleted = set(deleted)
    model.check_pool(deleted)
    S, lb, ub, p = model.target(target)
    g = model.growth
    kept = [gene not in deleted for gene in model.genes]
    for i, (gates, root) in model.rules.items():
        values = kept.copy()
        for op, args in gates:
            reduce = all if op == "and" else any
            values.append(reduce(values[j] for j in args))
        if not values[root]:
            lb[i] = ub[i] = 0
    x = _lp(S, lb, ub, g)
    if x is None:
        raise ValueError("Infeasible strategy")
    lb[g] = ub[g] = x[g]
    worst = _lp(S, lb, ub, p, 1)
    if worst is None:
        raise RuntimeError("Cannot verify production at maximum growth")
    return {
        "growth": float(x[g]),
        "production": float(x[p]),
        "min_production": float(worst[p]),
    }


def _formulate(model, S, lb, ub, pool, weight):
    n = len(lb)
    lower = list(lb) + [int(g in pool) for g in model.genes]
    upper = list(ub) + [1] * len(model.genes)
    costs = [0.0] * len(lower)
    costs[model.growth] = -1.0
    rows = []
    cols = []
    data = []
    rhs = []

    def le(terms, limit):
        for col, val in terms:
            rows.append(len(rhs))
            cols.append(col)
            data.append(val)
        rhs.append(limit)

    def binary(cost=0.0):
        lower.append(0)
        upper.append(1)
        costs.append(cost)
        return len(costs) - 1

    switches = []
    for i, (gates, root) in model.rules.items():
        offset = len(costs) - len(model.genes)

        def locate(j, offset=offset):
            return n + j if j < len(model.genes) else offset + j

        for op, args in gates:
            y = binary()
            k = len(args)
            # AND: k*y <= sum <= y+k-1. OR: y <= sum <= k*y.
            inputs = [locate(j) for j in args]
            is_and = op == "and"
            le([(y, k if is_and else 1)] + [(a, -1) for a in inputs], 0)
            le(
                [(y, -1 if is_and else -k)] + [(a, 1) for a in inputs],
                k - 1 if is_and else 0,
            )
        z = binary(weight)
        switches.append(z)
        le([(z, 1), (locate(root), -1)], 0)
        le([(z, -1), (locate(root), 1)], 0)
        le([(i, 1), (z, -ub[i])], 0)
        le([(i, -1), (z, lb[i])], 0)
    A = sparse.csc_matrix((data, (rows, cols)), shape=(len(rhs), len(costs)))
    balance = sparse.hstack([S, sparse.csc_matrix((S.shape[0], len(costs) - n))])
    constraints = [LinearConstraint(balance, 0, 0), LinearConstraint(A, -np.inf, rhs)]
    return {
        "c": costs,
        "integrality": np.arange(len(costs)) >= n,
        "bounds": Bounds(lower, upper),
        "constraints": constraints,
    }, np.array(switches, dtype=int)


def search(
    model, target, *, pool=None, min_growth=0.001, min_production=0.001, max_iter=10
):
    """Search for candidates and verify the minimum production at maximal growth."""
    if (
        not isinstance(max_iter, Integral)
        or max_iter < 1
        or any(not isfinite(x) or x <= 0 for x in (min_growth, min_production))
    ):
        raise ValueError("Thresholds and iteration limit must be positive and finite")
    pool = model.pool if pool is None else set(pool)
    model.check_pool(pool)
    S, lb, ub, p = model.target(target)
    n = len(lb)
    g = model.growth
    if g == p:
        raise ValueError("Production and growth reactions must differ")
    # The submission caps extreme bounds before adding the auxiliary demand.
    lb[: len(model.rxns)][lb[: len(model.rxns)] < -9999] = -1000
    ub[: len(model.rxns)][ub[: len(model.rxns)] > 9999] = 1000
    lb[g] = max(lb[g], min_growth)
    lb[p] = max(lb[p], min_production)
    history = []

    def result(status, deleted=None):
        return {
            "status": status,
            "target": target,
            "pool": sorted(pool),
            "deleted": deleted,
            "history": history,
            "settings": {
                "min_growth": min_growth,
                "min_production": min_production,
                "max_iter": max_iter,
            },
        }

    x = _lp(S, lb, ub, g)
    if x is None:
        return result("infeasible")
    problem, switches = _formulate(model, S, lb, ub, pool, x[g])
    for iteration in range(1, max_iter + 1):
        fit = milp(**problem, options={"mip_rel_gap": 0.0})
        if fit.status == 2:
            return result("exhausted")
        if not fit.success:
            raise RuntimeError(fit.message)
        deleted = [gene for gene, val in zip(model.genes, fit.x[n:]) if val < 0.5]
        rates = evaluate(model, target, deleted)
        history.append(dict(iteration=iteration, deletions=len(deleted), **rates))
        if rates["growth"] >= min_growth * (1 - 1e-8) and rates[
            "min_production"
        ] >= min_production * (1 - 1e-8):
            return result("verified", deleted)
        # Subsequent candidates must enable at least one previously disabled reaction.
        off = switches[fit.x[switches] < 0.5]
        if not len(off):
            return result("exhausted")
        cut = sparse.csr_matrix(
            (np.ones(len(off)), (np.zeros(len(off), int), off)), shape=(1, len(fit.x))
        )
        problem["constraints"].append(LinearConstraint(cut, 1, np.inf))
    return result("iteration_limit")
