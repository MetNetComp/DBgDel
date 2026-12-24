# Bundled data

All files come from the [submission snapshot](https://github.com/yangziwei96/DBgDel/tree/cffff4e789cc6bf29f2e81e86af94e78d07776b6). The wheel contains the original CBM_model files, three initial_remaining_gene/*_ex.csv presets and 41 Example_gene_deletion_data CSVs. The iML1515 archive is read directly. No downloads or manual extraction are needed.

The submission names [MetNetComp](https://metnetcomp.github.io/database1/indexFiles/index.html) as its strategy source. The 41-file intersection differs from the e_coli_core preset. The files alone do not establish how that preset was derived.

## Original settings

| Script | Model | Target | Both thresholds | Iterations | Random control size |
| --- | --- | --- | ---: | ---: | ---: |
| test | e_coli_core | succ_e | 0.001 | 10 | — |
| example1 | iMM904 | pnto__R_c | 0.1 | 50 | 195 |
| example2 | iMM904 | succ_e | 0.1 | 50 | 195 |
| example3 | iML1515 | btn_c | 0.1 | 50 | 267 |
| example4 | iML1515 | ribflv_c | 0.1 | 50 | 267 |

For example 1, run

```bash
dbgdel run --dataset iMM904 --target pnto__R_c --min-growth 0.1 --min-production 0.1 --max-iter 50 --output runs/example1
```

For a random control, add `--random-size 195 --seed 7` and change the output directory. The seed makes this edition's sample repeatable. The original scripts used a shuffled MATLAB generator.

## Terms

The models, figure, reference strategies and source tables retain their original terms. The snapshot does not establish separate redistribution rights for all assets. Check with the rights holders before publishing a distribution. The original baselines and MATLAB scripts remain available at the pinned snapshot above.
