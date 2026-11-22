# Numbers for the paper's tables

All values computed from data/boscovich_dataset.json (scaled: x = 10^4 sin^2(theta)/1000, y = toises/1000).

## Data

| Label | Location | x | y | Laplace weight (deg) |
|---|---|---|---|---|
| A | Quito (equator) | 0.000 | 56.751 | 3.12 |
| B | Rome | 4.648 | 56.979 | 2.16 |
| C | Cape of Good Hope | 2.988 | 57.037 | 1.22 |
| D | Paris | 5.762 | 57.074 | 1.38 |
| E | Lapland | 8.386 | 57.422 | 0.96 |

## Boscovich (unweighted)

Centroid: (4.357, 57.053)

| Point | dx | dy | slope dy/dx | weight x abs(dx) |
|---|---|---|---|---|
| A | -4.357 | -0.302 | +0.069 | 4.357 |
| B | +0.291 | -0.074 | -0.253 | 0.291 |
| C | -1.369 | -0.016 | +0.011 | 1.369 |
| D | +1.405 | +0.021 | +0.015 | 1.405 |
| E | +4.030 | +0.369 | +0.092 | 4.030 |

Total 11.452; half 5.726

Order of alignment (largest slope first) and running total:

- E: slope +0.0917, add 4.030, cumulative 4.030
- A: slope +0.0692, add 4.357, cumulative 8.386

Stop at A. Fitted line: y = 56.751 + 0.0692 x
In toises: y = 56751 + 692 sin^2(theta)
Weighted sum of residuals -0.0000; weighted sum of |residuals| 0.3393

## Laplace (weighted by arc span)

Centroid: (3.358, 56.969)

| Point | dx | dy | slope dy/dx | weight x abs(dx) |
|---|---|---|---|---|
| A | -3.358 | -0.218 | +0.065 | 10.478 |
| B | +1.290 | +0.010 | +0.007 | 2.786 |
| C | -0.371 | +0.068 | -0.182 | 0.452 |
| D | +2.404 | +0.105 | +0.043 | 3.317 |
| E | +5.028 | +0.453 | +0.090 | 4.827 |

Total 21.861; half 10.930

Order of alignment (largest slope first) and running total:

- E: slope +0.0900, add 4.827, cumulative 4.827
- A: slope +0.0651, add 10.478, cumulative 15.305

Stop at A. Fitted line: y = 56.751 + 0.0651 x
In toises: y = 56751 + 651 sin^2(theta)
Weighted sum of residuals +0.0000; weighted sum of |residuals| 0.4644

## Least squares (L2)

Centroid: (4.357, 57.053); Sxy = 2.833; Sxx = 39.155
Fitted line: y = 56.737 + 0.0723 x
| Point | fitted | residual |
|---|---|---|
| A | 56.737 | +0.014 |
| B | 57.074 | -0.095 |
| C | 56.954 | +0.083 |
| D | 57.154 | -0.080 |
| E | 57.344 | +0.078 |

Sum of squared residuals: 0.0286

## Unconstrained L1 (for comparison)

y = 56.751 + 0.0800 x; sum |r| = 0.3289

## Outlier experiment

| Step | Outlier | Method | Fitted line | Total error |
|---|---|---|---|---|
| S0 | (6, 9) | Boscovich (through centroid) | y = 2.00 + 1.00x | sum abs(r) = 2.00 |
| S0 | (6, 9) | L1 (least absolute deviations) | y = 2.00 + 1.00x | sum abs(r) = 2.00 |
| S0 | (6, 9) | L2 (least squares) | y = 2.14 + 0.96x | SSR = 1.96 |
| S1 | (6, 19) | Boscovich (through centroid) | y = 1.52 + 1.48x | sum abs(r) = 17.24 |
| S1 | (6, 19) | L1 (least absolute deviations) | y = 2.00 + 1.00x | sum abs(r) = 12.00 |
| S1 | (6, 19) | L2 (least squares) | y = 0.71 + 1.68x | SSR = 94.82 |
| S2 | (6, 109) | Boscovich (through centroid) | y = -2.76 + 5.76x | sum abs(r) = 154.38 |
| S2 | (6, 109) | L1 (least absolute deviations) | y = 2.00 + 1.00x | sum abs(r) = 102.00 |
| S2 | (6, 109) | L2 (least squares) | y = -12.14 + 8.11x | SSR = 7359.11 |
