# Follow-up: exact QPD terms and official find_cuts

100 trials per plan, independent random streams; 4096 total fragment shots/trial; all QPD terms enumerated.
Allocation: one shot minimum per fragment experiment, remaining shots proportional to |coefficient|, largest-remainder rounding. This is not a variance-optimal allocation for products of fragment estimators.
Two observable groups are included; exact fragment-shot budgets are checked.

| Representation | Allocation | Observable | RMSE P0 | RMSE P1 | Ratio | Paired bootstrap 95% interval |
|---|---|---|---:|---:|---:|---|
| native | uniform | ZZZZ | 0.096532 | 0.016885 | 5.717 | [4.814, 6.786] |
| native | uniform | XIII | 0.039251 | 0.054179 | 0.724 | [0.602, 0.864] |
| native | coefficient | ZZZZ | 0.028381 | 0.016885 | 1.681 | [1.386, 2.028] |
| native | coefficient | XIII | 0.030030 | 0.054179 | 0.554 | [0.466, 0.658] |
| expanded | uniform | ZZZZ | 0.362481 | 0.019552 | 18.539 | [15.245, 22.678] |
| expanded | uniform | XIII | 0.341494 | 0.056117 | 6.085 | [5.195, 7.157] |
| expanded | coefficient | ZZZZ | 0.230349 | 0.019552 | 11.781 | [9.848, 14.190] |
| expanded | coefficient | XIII | 0.224838 | 0.056117 | 4.007 | [3.301, 4.817] |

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
