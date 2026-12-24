# Custom data

Use a trusted MATLAB v5 through v7.2 MAT file with one scalar COBRA structure. Save a MATLAB model with `save('model.mat','model','-v7')`. For a minimal working file, run [toy.py](../examples/toy.py) as shown in the [quick start](../README.md#use-your-own-data).

| Field | Requirement |
| --- | --- |
| mets, rxns, genes | Unique nonempty IDs in cell vectors |
| S | Finite stoichiometric matrix with metabolites in rows and reactions in columns |
| lb, ub | Finite lower and upper bounds in reaction order |
| c | One growth reaction with coefficient 1, all others zero |
| grRules | Cell vector with one text rule per reaction. Use empty text for unregulated reactions |
| b, csense | If supplied, zero right-hand sides and equality balances only |

Use lowercase `and` and `or` with parentheses, e.g. `G2 or (G1 and G3)`. AND binds more tightly than OR. Each gene must appear in `genes`. Gene IDs cannot contain whitespace or parentheses. The reader does not execute expressions. Convert models with additional coupling constraints, nonzero balances or multiple objectives before use and verify that the conversion preserves the intended problem.

Choose a metabolite ID from `mets`. The solver looks for `EX_<ID>`, then `DM_<ID>`, then adds an irreversible demand column with coefficient −1. Confirm the sign and meaning of the selected flux. An auxiliary demand measures a modeled sink and does not demonstrate export.

## Gene pools

CSV files use UTF-8, a single header (`Remaining_gene` or `Remaining genes`) and one retained gene per row. Exact IDs are case sensitive. Duplicates collapse to a set. Empty lists, empty intersections and unknown model genes are rejected by the CLI. Keep output outside the input directory. Use the same model and ID convention across every strategy.

For a custom model, choose one of these options. Each also overrides a bundled preset.

| Option | Effect |
| --- | --- |
| `--pool genes.csv` | Fix the listed genes as present |
| `--random-size 10 --seed 7` | Sample 10 distinct model genes. The default seed is 0 |
| `--no-pool` | Leave every gene free |

Run `dbgdel validate` before a long search. It checks structure, rules, target selection and pool membership. Feasibility is evaluated during `run`. To check an external strategy use `dbgdel check --model model.mat --target product --strategy strategy.csv`. Include every model gene exactly once under `gene,retained` with a binary flag.
