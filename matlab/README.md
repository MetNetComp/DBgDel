# DBgDel for MATLAB

Search and check growth-coupled strategies directly in MATLAB. The native package uses the same models and CSV formats as the Python edition. It needs no Python installation or COBRA Toolbox initialization.

## Quick start

Use MATLAB R2019b or later with Optimization Toolbox, or a compatible IBM CPLEX MATLAB interface. Open the folder containing both `matlab/` and `src/`. Keep the directory layout intact. Add only the parent of the package folder to the path.

```matlab
addpath('matlab')
dbgdel.datasets()
r = dbgdel.search('e_coli_core','succ_e','Output','runs/matlab-core');
disp(r.summary)
disp(r.history)
```

If the status is `verified`, read the gene flags in `r.strategy` or recheck the saved result.

```matlab
v = dbgdel.evaluate('e_coli_core','succ_e','runs/matlab-core/strategy.csv');
disp(v)
```

For CPLEX, confirm that `which cplexlp`, `which cplexmilp` and `which cplexoptimset` find the installed interface. Select the solver explicitly for each call.

```matlab
r = dbgdel.search('e_coli_core','succ_e','Solver','cplex');
v = dbgdel.evaluate('e_coli_core','succ_e',r.strategy,'cplex');
```

## Your own data

Try the two examples with `addpath('matlab/examples')`, then enter `quickstart` or `custom_model`. Use a fresh output folder for each saved run. Omit Output to keep results in memory.

```matlab
genes = dbgdel.pool();                 % 11 genes from 41 bundled tables
[m,preset] = dbgdel.loadModel('e_coli_core');  % 23 preset genes
info = dbgdel.validate(m,'succ_e');
r = dbgdel.search(m,'succ_e','Pool',genes);
```

For your own data, replace the first argument with a COBRA structure or trusted MAT path. See [model fields](../docs/custom-data.md). Use `dbgdel.pool('my_tables','pool.csv')` to intersect single-column CSVs. Store the output outside the input folder. For a custom model pass Pool or RandomSize explicitly.

| Name-value pair | Meaning |
| --- | --- |
| Solver | 'matlab' (default) uses linprog and intlinprog. 'cplex' uses cplexlp and cplexmilp |
| Pool | CSV path, cell array of IDs or string vector. Use {} for no fixed genes |
| RandomSize, Seed | Sample distinct model genes using a local stream. Default seed 0. Omit Pool for this control |
| MinGrowth, MinProduction | Positive thresholds, default 0.001 each |
| MaxIter | Candidate budget, default 10 |
| Output | New folder for summary.json, history.csv, pool.csv and a verified strategy.csv |

The [paper example settings](../docs/datasets.md) also apply to MATLAB. For example 1 use `dbgdel.search('iMM904','pnto__R_c','MinGrowth',0.1,'MinProduction',0.1,'MaxIter',50)`.

## Read the result

A retained flag of 0 denotes deletion. The reported minimum is the lowest production at maximum growth. As in the Python edition, both thresholds must pass this check. The original MATLAB submission checked the minimum separately. See [solver behavior](../docs/solver.md). For archived strategies, pass the two-column gvalue cell array to dbgdel.evaluate.

A core-model run on MATLAB R2019b produced growth 0.40412 and minimum production 6.929 with both solvers. The strategies contained 81 deletions with Optimization Toolbox and 59 with CPLEX 12.10. The objective penalizes enabled reactions, so the number of deleted genes can differ. These counts are observations from one environment.

## Tests

```matlab
addpath('matlab','matlab/tests')
test_dbgdel('matlab')
test_dbgdel('cplex')  % if installed
```

The suite runs the core search and rechecks the four archived strategies. It does not repeat the large-model searches. The models and reference files retain their [source terms](../docs/datasets.md#terms).

## Numerical details

For models with bounds of magnitude 1000 or larger, the MATLAB LP backend first scales fluxes by 1000 and relaxes extreme bounds in the direction of unbounded flux. It accepts a relaxed optimum only if it lies within the original bounds after rescaling. Otherwise it solves the original LP. This limits cancellation in R2019b. Verification keeps growth fixed at the computed optimum. CPLEX uses the original LP directly.

## License

The DBgDel software is available under the [MIT License](../LICENSE). The [bundled models, data and figure](../docs/datasets.md#terms) retain their original terms.
