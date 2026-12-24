"""Write a small COBRA model and run both stages from Python."""

import argparse
from pathlib import Path

import numpy as np
from scipy.io import savemat

from dbgdel import load_model, read_pool, save_run, search


def make_model(path):
    # Each unit of growth releases one unit of product. A bypass can consume it.
    model = {
        "genes": np.array(["G1", "G2", "G3"], object),
        "mets": np.array(["resource", "product"], object),
        "rxns": np.array(["input", "growth", "bypass", "EX_product"], object),
        "S": [[1, -1, 0, 0], [0, 1, -1, -1]],
        "lb": [0] * 4,
        "ub": [10] * 4,
        "c": [0, 1, 0, 0],
        "grRules": np.array(["", "G1", "G2 or (G1 and G3)", ""], object),
    }
    with path.open("xb") as f:
        savemat(f, {"toy": model})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    root = parser.parse_args().output
    root.mkdir(parents=True)
    path = root / "toy.mat"
    make_model(path)
    model = load_model(path)
    pool = Path(__file__).with_name("pool.csv")
    result = search(model, "product", pool=read_pool(pool))
    print(save_run(model, result, root / "result", source=path, pool_source=pool))
