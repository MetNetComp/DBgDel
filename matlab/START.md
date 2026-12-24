# DBgDel for MATLAB

Open the extracted folder containing both `matlab` and `src` in MATLAB. Keep both folders together. The [MATLAB guide](matlab/README.md) covers installation, custom data, CPLEX and tests. With Optimization Toolbox, run

```matlab
addpath('matlab')
r = dbgdel.search('e_coli_core','succ_e','Output','runs/matlab-core');
disp(r.summary)
```

Choose a fresh output folder for each run. Python examples in the shared documentation require the separate Python distribution.

## License

The DBgDel software is available under the [MIT License](LICENSE). The [bundled models, data and figure](docs/datasets.md#terms) retain their original terms.
