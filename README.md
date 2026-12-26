# DBgDel

**[Download Python (.whl)](https://github.com/MetNetComp/DBgDel/releases/download/v0.1.1/dbgdel-0.1.1-py3-none-any.whl)**  ·  **[Download MATLAB (.zip)](https://github.com/MetNetComp/DBgDel/releases/download/v0.1.1/DBgDel-MATLAB-0.1.1.zip)**  ·  [v0.1.1 release notes](https://github.com/MetNetComp/DBgDel/releases/tag/v0.1.1)

**DBgDel searches for gene deletions that couple growth to production of a chosen metabolite.** Give it a constraint-based metabolic model, a target metabolite ID and a set of genes to retain. It returns a gene-by-gene strategy and the minimum target flux the model predicts at maximum growth.

[Paper · IEEE TCBB 2025](https://doi.org/10.1109/TCBBIO.2025.3555999) · [MATLAB](matlab/README.md) · [Python installation](#python) · [Quick start](#quick-start) · [Your own data](#use-your-own-data) · [Outputs](#read-the-results) · [Python API](#python-api)

## How DBgDel works

![DBgDel workflow from database-derived remaining genes to candidate search](docs/figures/dbgdel-overview.png)

1. **Choose genes to retain.** Use a bundled pool or build one from gene deletion strategies available in [MetNetComp](https://www.genome.jp/metnetcomp/database1/indexFiles/). DBgDel narrows the search by fixing genes that all selected strategies retain.
2. **Search for a candidate.** Fix those genes as present. A mixed-integer program uses the model's gene–protein–reaction rules to favor smaller active reaction networks while meeting growth and production thresholds.
3. **Check the candidate.** Remove the search thresholds, maximize growth, then minimize production at that growth rate. Both rates must meet the requested thresholds before DBgDel writes a strategy.

The Python edition uses SciPy/HiGHS. The native MATLAB edition uses Optimization Toolbox or CPLEX. The [original MATLAB/CPLEX implementation](https://github.com/MetNetComp/DBgDel/tree/cffff4e789cc6bf29f2e81e86af94e78d07776b6) checked minimum production separately. See [solver differences and regression results](docs/solver.md) before comparing runs.

## Installation

### MATLAB

Extract the ZIP and open the folder containing both `matlab` and `src`. Run the [native MATLAB package](matlab/README.md) with Optimization Toolbox or select CPLEX with the additional arguments `'Solver','cplex'`.

```matlab
addpath('matlab')
r = dbgdel.search('e_coli_core','succ_e','Output','runs/matlab-core');
disp(r.summary)
```

### Python

Use Python 3.10 or newer in a virtual environment. From the folder containing the downloaded wheel, run

```bash
python -m pip install ./dbgdel-0.1.1-py3-none-any.whl
dbgdel --help
```

To install from source, run `python -m pip install .` from the repository root. Both methods install NumPy, SciPy and the bundled models. All examples run locally on CPU.

## Quick start

Search for a strategy for succinate in the E. coli core model.

```bash
dbgdel datasets
dbgdel run --dataset e_coli_core --target succ_e --output runs/core
dbgdel check --dataset e_coli_core --target succ_e --strategy runs/core/strategy.csv
```

Open `runs/core/summary.json`. If the status is `verified`, compare `min_production` with your threshold. Choose a new output directory for each run. Existing results are never overwritten.

| Model | Genes | Reactions | Metabolites | Preset genes retained | Example target |
| --- | ---: | ---: | ---: | ---: | --- |
| e_coli_core | 137 | 95 | 72 | 23 | succ_e |
| iMM904 | 905 | 1,577 | 1,226 | 195 | pnto__R_c |
| iML1515 | 1,516 | 2,712 | 1,877 | 267 | btn_c |

See [datasets and example settings](docs/datasets.md) for all four paper examples. Large integer programs can take substantially longer than the core example.

## Use your own data

Try the [synthetic model](examples/toy.py) first. The script creates a MAT file and runs the Python API. The commands below repeat the search using the CLI.

```bash
python examples/toy.py --output runs/toy
dbgdel validate --model runs/toy/toy.mat --target product --pool examples/pool.csv
dbgdel run --model runs/toy/toy.mat --target product --pool examples/pool.csv --output runs/custom
```

Replace the MAT file with your COBRA model, `product` with an exact metabolite ID and [pool.csv](examples/pool.csv) with your own single-column table. See [custom data](docs/custom-data.md) for supported fields, gene rules and controls.

To build a pool from [MetNetComp](https://www.genome.jp/metnetcomp/database1/indexFiles/), select strategies for a single metabolic model. Save each list of retained genes as a separate CSV in `my_strategies`, then run `dbgdel pool --input my_strategies --output runs/pool.csv`. Omitting `--input` uses the bundled 41 example files. Their intersection contains **11 genes**. The original quick start uses a separate **23-gene preset**.

```bash
dbgdel pool --output runs/intersection.csv
dbgdel run --dataset e_coli_core --target succ_e --pool runs/intersection.csv --output runs/from-csv
```

## Read the results

| File | What to look for |
| --- | --- |
| `summary.json` | Status, model, pool source, thresholds, software versions and verified rates |
| `strategy.csv` | One row per gene, with `retained=0` for deletion and `1` for retention. Only written for verified runs |
| `pool.csv` | Genes fixed as present during the search |
| `history.csv` | Each candidate's deletion count, maximum growth, production at one optimum and minimum production across growth optima |

A verified strategy is a prediction under the supplied model and flux bounds. Different optimal strategies may exist. The deletion count is not minimized. See [statuses and interpretation](docs/solver.md).

## Python API

```python
from dbgdel import load_model, search, evaluate

model = load_model("e_coli_core")
result = search(model, "succ_e", min_growth=0.001, min_production=0.001)
if result["status"] == "verified":
    print(evaluate(model, "succ_e", result["deleted"]))
```

The [API reference](docs/api.md) covers custom pools, strategy files and saving results.

## Repository guide

| Directory | Contents |
| --- | --- |
| [matlab](matlab/) | Native MATLAB package, examples and regression tests |
| [src/dbgdel](src/dbgdel/) | Model reader, solver, result files, CLI and packaged data |
| [examples](examples/) | Standalone Python example and sample CSV |
| [docs](docs/) | Input formats, data sources and solver behavior |
| [tests](tests/) | CLI, model validation and archived strategy checks |

See [Contributing](CONTRIBUTING.md) for tests and packaging.

## License

The DBgDel software is available under the [MIT License](LICENSE). The [bundled models, data and figure](docs/datasets.md#terms) retain their original terms.

## Citation

If you use DBgDel, please cite the [original paper](https://doi.org/10.1109/TCBBIO.2025.3555999).

```bibtex
@article{yang2025dbgdel,
  title = {{DBgDel}: Database-Enhanced Gene Deletion Framework for Growth-Coupled Production in Genome-Scale Metabolic Models},
  author = {Yang, Ziwei and Tamura, Takeyuki},
  journal = {IEEE Transactions on Computational Biology and Bioinformatics},
  year = {2025},
  doi = {10.1109/TCBBIO.2025.3555999}
}
```
