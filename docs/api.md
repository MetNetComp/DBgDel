# Python API

Import public functions from `dbgdel`. See [toy.py](../examples/toy.py) for a complete example.

| Call | Return value |
| --- | --- |
| `load_model(source="e_coli_core")` | Model from a name in `DATASETS` or a path to a MAT file. Inspect `genes`, `rxns`, `mets` and `pool` |
| `intersect(directory)` | Set of IDs common to all CSVs. Omit the directory for the bundled strategies |
| `read_pool(path)` | Set of retained genes |
| `search(model, target, *, pool=None, min_growth=0.001, min_production=0.001, max_iter=10)` | Dictionary with status, target, settings, pool, history and deleted gene IDs. On failure deleted is None |
| `evaluate(model, target, deleted)` | Dictionary containing growth, production and min_production |
| `read_strategy(model, path)` | Set of deleted IDs from a complete strategy CSV |
| `save_run(model, result, output, *, source="custom", pool_source="provided")` | Writes a new directory and returns its summary dictionary |

In Python, `pool=None` uses the model's preset, empty for a custom MAT file. Pass an explicit empty set to remove a preset. Use the same model for search and saving.

```python
from dbgdel import intersect, load_model, save_run, search

model = load_model()
result = search(model, "succ_e", pool=intersect())
summary = save_run(model, result, "runs/api", source="e_coli_core", pool_source="41 CSVs")
print(summary["status"])
```
