# The November 2011 MJO during DYNAMO

Can a pair of EOFs estimated from ten years of daily tropical fields recover the timing, phase and amplitude of an MJO episode in a later year? We reconstruct 2011, compare every day with the published BoM series and examine November during the [DYNAMO field campaign](https://www.eol.ucar.edu/field_projects/dynamo). The October and November events were observed independently during the campaign ([Gottschalck et al., 2013](https://doi.org/10.1175/MWR-D-13-00022.1)). This example uses satellite and reanalysis fields. It does not use campaign observations as inputs.

## Data and reproducibility

The bundled [case_data.mat](case_data.mat) covers 1 January 2001 through 31 December 2011, including leap days. It contains 4,017 daily samples, 36 longitudes from 0°E through 350°E every 10°, and seven latitudes from 15°N through 15°S every 5°. The fields are direct samples of the original 2.5° grids.

| Variable | Source and processing |
|---|---|
| Daily OLR | [NOAA interpolated OLR](https://psl.noaa.gov/data/gridded/data.interp_OLR.html), positive outgoing flux in W m⁻² |
| Daily U850 and U200 | [NCEP/NCAR Reanalysis 1](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html), daily mean eastward wind in m s⁻¹, selected by pressure coordinates |
| Daily ENSO predictor | [NOAA PSL Niño 3.4 SST anomaly](https://psl.noaa.gov/data/timeseries/month/DS/NINO34/), ERSSTv6 with a 1981–2010 climatology in the downloaded release. Each day takes the anomaly of its calendar month |
| Daily RMM reference | [Australian Bureau of Meteorology](https://www.bom.gov.au/climate/mjo/index.shtml), obtained from a [versioned historical copy](https://github.com/khalilv/mjo-predict/blob/f70e426394ddfb88f76d0b09c3e6400e17453627/data/observed/bom_rmm.74toRealtime.txt). The original phase and amplitude columns are retained |

Run `case_dynamo_2011` from MATLAB after adding the toolbox and examples folders. No download is needed. To rebuild the data file, run `python3 examples/download_case.py` from the toolbox folder with NumPy, SciPy and curl installed. The script verifies every date, latitude, longitude and pressure coordinate and rejects missing or inconsistent values. NOAA may revise historical inputs. The bundled MAT file used here has SHA-256 `101d61faf32c1f0286455837263e0f038cc6fb2bcead92bb0baf0f9e96abd946`.

## Training and evaluation

1. Use 2001–2010 to estimate the mean and first three annual harmonics and the seasonally varying ENSO regression at each grid cell. For each day subtract the mean anomaly over its previous 120 days. The first 120 days have insufficient history.
2. Average the resulting fields between 15°S and 15°N with cosine latitude weights. For each variable divide by the square root of the longitude-mean temporal variance over complete training days. The three fitted scales are 15.109 W m⁻² (OLR), 1.753 m s⁻¹ (U850) and 4.771 m s⁻¹ (U200).
3. Fit the combined EOFs on 3,532 complete training days. EOF1 and EOF2 explain 13.20% and 12.24% of training variance. Rotate or reflect the two unit-variance PCs with one orthogonal transformation fitted to the BoM components over those same days. This sets the reference axes while preserving the daily amplitude. No amplitude rescaling is fitted to BoM.
4. Project the 365 days of 2011 using the training-period quantities. Observed fields from late 2010 supply the background for early 2011. Withhold the entire 2011 BoM series from fitting and axis calibration. The evaluation measures agreement between analyses of observed weather. It does not measure forecast skill.

## What happened in November?

Both series put 20 November in phase 1 and 25 November in phase 2. By 26 November both had reached phase 3, consistent with the Indian Ocean stage of the event. The reconstructed amplitude peaked at **2.48 on 27 November**. BoM reached **2.30 on 28 November**. Agreement was weaker near the unit circle. On 10 November both assigned phase 7, but mMJO gave amplitude 0.76 and BoM gave 1.12, putting that day on opposite sides of the active threshold.

![November phase trajectory and October to December RMM components](results/dynamo_2011.png)

Numbers next to the blue track mark the 1st, 10th, 20th and 30th of November. Gray sector labels give WH04 phases. The circle marks amplitude 1.

## Independent comparison for all of 2011

| Measure | RMM1 | RMM2 |
|---|---:|---:|
| Pearson correlation | 0.9804 | 0.9049 |
| Root-mean-square error | 0.1910 | 0.3969 |

The uncentered bivariate correlation was **0.9445** and the bivariate RMSE was **0.4405**. These use the dot product of all daily vectors divided by the product of their norms, and the square root of the average daily squared vector distance, respectively. Both series had amplitude ≥ 1 on 173 days. They agreed on the exact phase on 139 of those days (**80.3%**).

The [daily CSV](results/rmm_2011.csv) contains both pairs of components, phases and amplitudes. The [MATLAB summary](results/validation.mat) includes the field scales, explained fractions, alignment matrix and verification statistics.

## Interpretation

The reconstruction captures the late-November Indian Ocean episode, including its peak to within one day. RMM2 departs more from the reference than RMM1 over the full year. Several choices differ from the original [Wheeler and Hendon calculation](https://www.atmos.albany.edu/daes/atmclasses/atm421/Reference_Material_files/WheelerHendon_2004.pdf), including grid spacing, EOF training period and Niño 3.4 in place of SST1. This comparison does not isolate the contribution of any one difference. The contemporaneous monthly ENSO predictor can use information from later in the same month, so the example is retrospective. For the published operational index, use the BoM series directly.
