# Follow-up: exact QPD terms and official find_cuts

100 trials per plan, seeds 0--99; 4096 total fragment shots/trial; all QPD terms enumerated.
Allocation: one shot minimum per fragment experiment, remaining shots proportional to |coefficient|, largest-remainder rounding. This is not a variance-optimal allocation for products of fragment estimators.
Two observable groups are included; exact fragment-shot budgets are checked.

| Representation | Allocation | Observable | RMSE P0 | RMSE P1 | Ratio | Paired bootstrap 95% interval |
|---|---|---|---:|---:|---:|---|
| native | uniform | ZZZZ | 0.105797 | 0.018519 | 5.713 | [4.686, 6.876] |
| native | uniform | XIII | 0.026569 | 0.048832 | 0.544 | [0.461, 0.646] |
| native | coefficient | ZZZZ | 0.031318 | 0.018519 | 1.691 | [1.393, 2.069] |
| native | coefficient | XIII | 0.027706 | 0.048832 | 0.567 | [0.467, 0.688] |
| expanded | uniform | ZZZZ | 0.381948 | 0.018519 | 20.624 | [16.843, 25.009] |
| expanded | uniform | XIII | 0.364317 | 0.048832 | 7.461 | [6.139, 9.099] |
| expanded | coefficient | ZZZZ | 0.209922 | 0.018519 | 11.335 | [9.223, 13.966] |
| expanded | coefficient | XIII | 0.261237 | 0.048832 | 5.350 | [4.325, 6.572] |

## Official find_cuts
Gate cuts only, width <=7, seed 0, max_backjumps=10000, max_gamma=infinity.
This feasible space does not fix K=2 or exact balance. All searches returned minimum_reached=False; results are incumbents, not proven optima.

| Representation | Overhead | Cut count | Seconds |
|---|---:|---:|---:|
| cx | 3.279185e+93 | 98 | 2.406 |
| native | 2.506827e+17 | 52 | 1.740 |
| cx_grouped | 3.2926219e+12 | 49 | 2.289 |
| native_grouped | 3.2926219e+12 | 49 | 2.312 |

## Grover graph support diagnostic
Differences below concern the tested extraction policy, not irreducibility.
- grover_6 raw: positive-weight edges CX=15, native=15, symmetric difference=0, common edges with different weights=13.
- grover_6 _grouped: positive-weight edges CX=15, native=15, symmetric difference=0, common edges with different weights=13.
- grover_10 raw: positive-weight edges CX=35, native=32, symmetric difference=3, common edges with different weights=29.
- grover_10 _grouped: positive-weight edges CX=35, native=32, symmetric difference=3, common edges with different weights=29.

## Interpretation
The allocation control substantially reduces the earlier RMSE ratios. Nevertheless, native P0 remains worse for ZZZZ and better for XIII under coefficient allocation. The modeled overhead is not an exact prediction of observable-specific RMSE.
All-term enumeration removes QPD-term sampling variance; both allocation and estimator changes matter, so differences from the previous 20-trial pilot are not attributable to allocation alone.
The square-root overhead ratio is a bound-based scale, not an equality for measured RMSE. No claim of a fundamentally physical reversal is made.
Full-text prior-art review and optimal arbitrary-unitary cost oracle remain outstanding.
