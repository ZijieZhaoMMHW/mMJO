# Review of the original MATLAB functions

Reviewed [commit 4ecf156](https://github.com/ZijieZhaoMMHW/mMJO/tree/4ecf1561aee2c3bd55c94c4ce9b134f1830ab395) against [Wheeler and Hendon (2004), section 2](https://www.atmos.albany.edu/daes/atmclasses/atm421/Reference_Material_files/WheelerHendon_2004.pdf). The input order, three main outputs, field concatenation order and basic per-grid-cell workflow are retained.

| Original location | Finding and consequence | Change |
|---|---|---|
| `rmm.m`, line 13 | `movmean(x,[120 0])` includes today and 120 earlier days. At the beginning, MATLAB shortens the window. The first anomaly is zero by construction. | Subtract exactly days t−120 through t−1. Return NaN during warm-up or when that grid cell lacks a complete history. |
| `rmm.m`, lines 20–25 | `nanstd(...,0,2)` sets each longitude to unit variance. This discards the longitudinal variance pattern that WH04 deliberately retained. | Divide each variable by a single scale derived from the mean of its longitudinal gridpoint variances. |
| `rmm.m`, lines 21–22 | `lat'` assumes a column input. A row input may fail or weight the longitude dimension. All supplied latitudes enter the average, and the denominator includes missing cells. Even a wholly missing band can return zero. | Select 15°S–15°N, normalize the vector orientation and divide by the weights of finite contributors. Preserve wholly missing averages. |
| `harmonic.m` and `rmenso.m` | A missing sample can contaminate all regression coefficients. A single year-round ENSO coefficient also misses the seasonality of the WH04 regression. | Fit on paired finite calibration values. With dates, estimate coefficients by month and interpolate cyclically. Handle constant predictors explicitly. |
| `rmm.m`, lines 9–28 | Seasonal cycles, ENSO, variances and EOFs use the supplied record. Appending a validation year can alter the indices for earlier years. | Add an optional training mask that applies to all fitted quantities. Verify the projection on a later year. |
| `eof.m`, final two lines | Standardizing a zero-variance PC divides by zero. Explicitly forming the cross-product also squares numerical conditioning. | Use an economy SVD, discard numerically unresolved modes and return unit-sample-variance training PCs. |
| `rmm.m`, lines 27–30 | Locally fitted EOFs have arbitrary signs. Two close modes can also change orientation as the sample changes. Interpreting them directly as WH04 axes can assign the wrong physical phase. | Expose calibration and phase as separate functions. Calibrate on historical days only and preserve amplitude. |
| `README.md` | The EOF link pointed to the harmonic function. Array dimensions, dates, units and output conventions were unspecified. | Correct the link and document the public interface and its limits. |

The [regression tests](tests/test_mmjo.m) check the previous-day filter against an explicit day-by-day reference, valid latitude weights, field scales, missing observations, EOF reconstruction and variance, calendar continuity, phase convention and isolation of held-out data. The [case study](examples/CASE_STUDY.md) provides an observational check.
