# Search and verification

The search sets the two flux floors and computes the highest feasible growth M. As in the submission, it minimizes M times the number of enabled gene-regulated reactions minus growth. A binary gene variable equals one when retained. Boolean gates propagate gene states to reaction switches. A disabled reaction has zero flux. After a failed check, the next solution must re-enable at least one previously disabled reaction.

The implementation follows the submission's search convention of replacing lower bounds below −9999 by −1000 and upper bounds above 9999 by 1000 before adding a demand. It preserves stricter existing growth and product floors. Evaluation returns to the original bounds with the disabled reactions fixed at zero.

## Reading a candidate

- **growth** is the maximum growth flux after applying the strategy.
- **production** is the product flux in one growth-maximizing solution.
- **min_production** is the lowest product flux at that same growth. Alternative optima can make this lower than production.

The MATLAB search tested production at one optimum, then example scripts called GRPRchecker separately. This edition uses the latter minimum for acceptance, with relative comparison tolerance 1e-8. SciPy/HiGHS can choose different ties from CPLEX. Avoid thresholds near solver feasibility tolerances. The Python search can take different iterations or return a different strategy.

| Status | Meaning |
| --- | --- |
| verified | Growth and minimum production meet the thresholds |
| infeasible | Initial flux problem cannot meet both thresholds |
| exhausted | No further candidate under the current search constraints |
| iteration_limit | Candidate budget reached before verification |

The CLI returns 0 on success, 1 for a completed search without verification and 2 for input or solver errors. The iteration limit bounds candidate count, not elapsed time. Search failure does not prove that no biological solution exists.

## Regression evidence

The tests load the four [archived strategies](../tests/reference/) and compare growth and minimum production with GR and PR in the submission's Example_results/example1.mat through example4.mat. The absolute test tolerance is 1e-7.

| Reference strategy | Growth | Minimum production |
| --- | ---: | ---: |
| Pantothenate | 0.11759844 | 0.10256936 |
| Succinate | 0.12154536 | 7.57876026 |
| Biotin | 0.14928748 | 0.13132365 |
| Riboflavin | 0.12119209 | 0.11993957 |

These comparisons test evaluation of fixed strategies. Full search tests cover the core model and a synthetic model. No equivalence claim is made for large-model searches or benchmark runtime.
