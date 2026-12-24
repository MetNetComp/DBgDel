# Development

From the repository root, activate a Python 3.10+ virtual environment and run

```bash
python -m pip install -e . pytest build
python -m pytest -q
python -m build
```

Verify the wheel in a clean environment outside the checkout. Run `dbgdel datasets` and the README quick start. Keep generated runs out of version control. When changing model parsing or solver behavior, add a small regression case and compare the four archived strategies. Document any changes to acceptance criteria in [the solver guide](docs/solver.md).
