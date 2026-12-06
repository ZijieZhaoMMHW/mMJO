# mMJO

MATLAB functions for estimating the two leading components of the Madden–Julian Oscillation from daily outgoing longwave radiation (OLR) and 850 and 200 hPa zonal wind. The method follows [Wheeler and Hendon (2004)](https://www.atmos.albany.edu/daes/atmclasses/atm421/Reference_Material_files/WheelerHendon_2004.pdf). The toolbox fits its own EOFs. The supplied example calibrates their orientation against the Australian Bureau of Meteorology (BoM) and evaluates a separate year.

## Quick start

From the toolbox folder in MATLAB R2020a or later, run

```matlab
addpath(pwd,'examples','tests');
test_mmjo
results=case_dynamo_2011;
```

The [2011 DYNAMO case study](examples/CASE_STUDY.md) includes the observed fields and reference data. It runs offline and writes a phase diagram, a daily comparison and a validation summary under `examples/results`.

## Calculate an index

```matlab
% Original five-input interface, fitted over the supplied record
[PCs,EOFs,Ds]=rmm(olr,u200,u850,enso_index,lat);

% A dated analysis with a fixed calibration period and later projections
base=time<datetime(2011,1,1); % time is a daily datetime vector in this example
[PCs,EOFs,Ds,info]=rmm(olr,u200,u850,enso_index,lat,time,base);
[RMMs,Q]=rmm_align(PCs,reference,info.fit);
[phase,amplitude]=rmm_phase(RMMs);
```

- Supply real arrays of size `longitude x latitude x day` on the same regular grid and dates. Cover all longitudes, without a duplicate endpoint. The API does not take a longitude vector, so the caller must check the coverage, spacing and ordering. Pass **U200 before U850**. Internally the EOF rows follow **OLR, U850, U200**.
- Use daily OLR in W m⁻² (positive outgoing) and eastward wind in m s⁻¹. Supply latitude in degrees, as a row or column vector. Only grid centres between 15°S and 15°N inclusive are used. For an area average on this regular latitude grid the weights are proportional to the cosine of latitude.
- Supply a daily, time-aligned ENSO predictor, or pass `[]` to skip the regression. With dates, monthly regression coefficients are interpolated between month centres across the year boundary. The undated five-input call uses a single regression for the whole year, as in the original interface. The annual harmonics use a 365.25-day period in both paths. Use several years spanning all seasons for calibration.
- Supply consecutive daily `datetime` values or MATLAB serial dates. Represent a missing day by a column of NaNs. Convert finite fill values to NaN before calling. Each grid cell needs a full 120-day history. Latitudes with a missing filtered value on a given day are excluded from both sums. A missing longitude in any field makes both PCs missing that day. The first 120 days always have NaN PCs.
- The logical vector `base` selects fitting days. It defaults to the entire record. For an out-of-sample evaluation use a **leading** calibration period, and supply its data along with the later dates. The mean and first three annual harmonics, ENSO regression, field scaling, centring and EOFs all use training data. Later days are projected without refitting to them. A fit to the entire record is retrospective.
- `PCs` is 2 × time. `EOFs` contains the two spatial loadings for unit-variance training PCs. `Ds` contains fractions of training variance, before orientation. `info.field_scale` lists the three field standard deviations and `info.fit` identifies the complete days used for the EOF fit.
- The amplitude is invariant to an orthogonal change of axes. To attach WH04 phase numbers, use a dated 2 × time reference in the same daily order (NaNs outside calibration are fine). `rmm_align` returns the orthogonal transformation `Q`. For aligned spatial patterns use `EOFs*Q'`. The sum of the two explained fractions is unchanged. Keep the individual fractions associated with the original EOFs.
- `rmm_phase` reports octants 1–8. At zero amplitude the phase is undefined. For the case study an active day has amplitude ≥ 1. Avoid interpreting phase when the amplitude is small.

## Functions

| Function | Purpose |
|---|---|
| [rmm](rmm.m) | Preprocess the three fields, calculate their combined EOFs and project daily anomalies |
| [harmonic](harmonic.m) | Fit the time mean and first three annual harmonics using finite training values |
| [rmenso](rmenso.m) | Remove the component associated with a supplied ENSO predictor |
| [eof](eof.m) | Compute covariance EOFs and unit-variance PCs by SVD, dropping unresolved modes |
| [rmm_align](rmm_align.m) | Align a local pair to reference axes on calibration days |
| [rmm_phase](rmm_phase.m) | Calculate amplitude and phase on oriented axes |

The changes to the [original code](https://github.com/ZijieZhaoMMHW/mMJO/tree/4ecf1561aee2c3bd55c94c4ce9b134f1830ab395) are summarized in the [review](REVIEW.md).

Please let me know if you use this toolbox.
