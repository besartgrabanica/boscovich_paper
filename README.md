# Boscovich, Laplace, Legendre and Gauss: L1 and L2 fitting on the meridian-arc data

Code and data for the paper *Least Absolute Deviations Method: Historic Development From Boscovich to Laplace, and Its Comparison to the Method of Least Squares of Legendre and Gauss*.

One script recomputes every number in the paper's tables and regenerates every computed figure, using the same file names as the LaTeX source.

## Contents

| Path | What it is |
|---|---|
| `data/boscovich_dataset.json` | The five meridian-arc measurements used by Boscovich (1755), with latitudes, 10⁴·sin²θ, degree lengths in toises and Laplace's arc-span weights |
| `boscovich.py` | All methods (Boscovich, Laplace, least squares, unconstrained least absolute deviations), the outlier experiment, and every figure |
| `reproduce.ipynb` | Notebook that runs `boscovich.py` and shows every table and figure (already executed) |
| `results/paper_numbers.md` | Every value used in the paper's tables, as computed by the code |
| `figures/` | Generated figures, named as in the paper |

## Quick start

```bash
pip install -r requirements.txt
python boscovich.py            # writes figures/ and results/paper_numbers.md
```

Or open `reproduce.ipynb` in Jupyter and run all cells.

## Point labels

Labels follow the paper's tables throughout:

| Label | Location | Latitude | 10⁴·sin²θ | Toises per degree |
|---|---|---|---|---|
| A | Quito | 0°0′ | 0 | 56,751 |
| B | Rome | 42°59′ | 4,648 | 56,979 |
| C | Cape of Good Hope | 33°18′ (Boscovich used 33°8′) | 2,988 | 57,037 |
| D | Paris | 49°23′ | 5,762 | 57,074 |
| E | Lapland | 66°19′ | 8,386 | 57,422 |

For the Cape of Good Hope, 10⁴·sin²θ reproduces Boscovich's own value, which he computed with 33°8′ instead of 33°18′.

## Which code produces which figure

| Figure file | Produced by |
|---|---|
| `five_points_centroid.png` | `five_point_figures()` |
| `simple_rot_step0_vertical.png`, `simple_rot_step1_G_to_E.png`, `simple_rot_step2_G_to_A.png` | `five_point_figures()` (Boscovich rotation) |
| `weighted_centroid_1.png` to `weighted_centroid_3.png` | `five_point_figures()` (Laplace weighted rotation) |
| `l2_fitted_line.png` | `five_point_figures()` |
| `l1_vs_l2_first.png`, `l1_vs_l2_second.png`, `l1_vs_l2_third.png` | `outlier_figures()` |
| `globe_*.png` | `globe_figures()` (flattening exaggerated to 1/20 for visibility) |

The remaining images in the paper (title pages, historical maps and plates) are scans of historical sources and are not generated here.

## Main results

| Method | Fitted line (scaled units) | In toises |
|---|---|---|
| Boscovich | y = 56.751 + 0.0692 x | 56,751 + 692 sin²θ |
| Laplace (weighted by arc span) | y = 56.751 + 0.0651 x | 56,751 + 651 sin²θ |
| Least squares | y = 56.737 + 0.0723 x | 56,737 + 723 sin²θ |

Boscovich's line matches the classical result reported by Stigler (1986) and Hald (1998).

## Note on robustness

Boscovich's method minimizes the sum of absolute residuals *subject to* the residuals summing to zero, which forces the line through the centroid. Because an outlier pulls the centroid, the constrained method is not robust. The outlier experiment therefore shows three fits: unconstrained least absolute deviations (which ignores the outlier), Boscovich's constrained method, and least squares.

## Requirements

Python 3.9 or later, with NumPy, SciPy and Matplotlib. Jupyter is needed only for the notebook.
