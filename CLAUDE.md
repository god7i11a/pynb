# CLAUDE.md — climate_reanalysis project

## What this is
Personal weekly-use Python tooling that downloads global daily T2 (ERA5 surface
air temperature) and SST (OISST v2.1) from climatereanalyzer.org and
visualizes/analyzes them. Main script: `climate_reanalysis.py` (the user's
merge of the rewritten `climate_reanalysis_v2.py` into their own version; it is
the source of truth, including run-time options defined in its argparse block).

Goal: detect and characterize recent warming acceleration defensibly, and
replace the old fixed-baseline sigma framing with methods that hold up under
a non-stationary climate.

## About the user
Physicist (PhD astrophysics, planetary ring dynamics, math minor), strong
applied math, NEW to statistics/data-science tooling. Wants to understand the
methods, not use them as black boxes: explain mechanics (cost functions,
pairwise counting, nulls) briefly when introducing something new. Interested
in causation/models (forcing, aerosols, ENSO) but currently building detection
tools first. Light humor is fine. Prefers merging + git history over `_v2`
files once something is validated.

## Files
- `climate_reanalysis.py` — main script and CLI (user's merged version).
- `percentile_rank_v2.py` — `display_percentile_ranks_v2(ds, ...)`: log(100-pctile)
  inverted y-axis, categorical palette for highlighted years, gray background.
- `record_analysis.py` — `record_margin`, `record_fraction_by_year`,
  `plot_record_analysis`, `print_record_summary`: ceiling-free measures
  (margin over previous record in deg C; fraction of days at record vs 1/n).
- `detrend_comparison.py` — linear / polynomial / LOESS detrending comparison.
- `thermal_inertia_fix.py` — T2-vs-SST cross-correlation (see parked threads).
- `skills/robust-timeseries-analysis/SKILL.md` — parameter-robustness discipline.

## Data structures
- `Dataset` object per series (T2, SST). `ds.data`: DataFrame, rows = day-of-year,
  columns = year STRINGS. `ds.yearL`, `ds.hl_yearsL` (highlighted years),
  `ds.name`, `ds.percentile_ranks` (same shape as `ds.data`), `ds.changepoints`.
- Current partial year has trailing NaNs. Never pass NaNs to `np.interp`
  (it silently interpolates through them); mask first.
- Script sets `plt.rcParams["text.usetex"] = True`; labels like `r'day \#'` assume that.

## Methods and decisions (settled)
- method rationale and literature notes: docs/analysis_notes.md
- **Changepoints:** PELT via `ruptures`. Always sweep the penalty (log-spaced,
  ~1-20) and cluster detected years within ~5 years; report robust / moderate /
  provisional tiers. PELT finds MEAN steps, not slope changes; if the signal is
  smooth acceleration, penalties will disagree, and that disagreement is a finding.
  Earlier manual sweep: single T2 break moved from 1979 (low pen) to 1987
  (pen=10); T2 2015 and SST 2023 breaks appeared only at pen=3. Treat as provisional.
- **Trend:** Mann-Kendall + Sen's slope (`pymannkendall`). Report underflowed p as
  "p < 1e-16", never "p = 0". Earlier results: SST 0.0187 C/yr, T2 0.0135 C/yr.
- **Anomaly scoring:** percentile rank, not fixed-baseline sigma (mean AND variance
  drift, so a 1981-2010 sigma is a stale yardstick).
- **Percentile rank details:** `scipy.stats.percentileofscore(..., kind='rank')`
  with the point included in its own sample. Record day = exactly 100; minimum =
  100/N (about 2.2 for N=45), never 0. Resolution is ~100/N per rank step (~2.3
  points), so flat plateaus are real rank ties-in-time, and values between ~97.7
  and 100 do not exist for one day. Plots use a 14-day centered rolling mean
  (`min_periods=7`), which pulls curves off 100 unless every day in the window is
  a record. The 99.9th reference line in `percentile_rank_v2.py` cannot
  discriminate at this N; consider dropping it.
- **Percentile saturates:** it cannot tell +0.1 C over the record from +1.5 C.
  Use `record_analysis.py` for ceiling-free statements.
- **Margin over previous record** hovers near 0 in a steadily warming record
  (the previous record is itself recent); read it together with the record-fraction
  panel.
- **Detrending:** run linear, polynomial (deg 2-3), and LOESS (sweep `frac`);
  linear understates recent anomalies under acceleration.
- **Lag/correlation pitfalls:** demeaning is not detrending; box-smoothing does not
  remove the seasonal cycle (collapse to annual means); check peak sharpness.

## Parked threads (do NOT revisit unless the user raises them)
- T2-vs-SST lag via detrended cross-correlation. Real data gave lag=0 with a
  trend-dominated triangle; fix (LOESS-detrend both first) was never implemented;
  the user deprioritized it in favor of the trend/acceleration question.

## Planned next steps (in rough order)
1. Wire `record_analysis.py` and `percentile_rank_v2.py` into the CLI
   (e.g. `--records`, `--pctile-v2`); run on real T2/SST; share plots.
   (`record_analysis.py` and `percentile_rank_v2.py` were smoke-tested on
   SYNTHETIC data only.)
2. AR(1) surrogate-ensemble null (as in Terhaar et al., Ummenhofer et al.):
   fit trend leaving the current year out, generate synthetic years, compute a
   return period for the observed record streak. Days are autocorrelated, so no
   naive (1/N)^k.
3. Jerk (third derivative) analysis; correlation with forcing (CO2 growth, ENSO,
   aerosols) for causation questions. compare T2/SST jerk against CO2 growth-rate
   jerk (NOAA/Scripps annual increment data)
4. SST highlights 12 years: use `recent_palette='tab20'` or a shorter list.
5. Sub-period Mann-Kendall using robust changepoints as boundaries
6. Enting spline as 4th detrending method (per Terhaar et al. 2025 Nature)
7. Lag-1 autocorrelation of detrended residuals (persistence test)

## Working conventions
- Test every new statistical or plotting function on synthetic data before
  real data, then look at the output image.
- Sweep any free parameter; never report a single run (see the skill).
- Don't overwrite the user's merged `climate_reanalysis.py` with a rewrite;
  read it first and make targeted edits. Commit with git rather than `_v2` copies.
- Keep terminal output plain text (no LaTeX rendering in the terminal).
- Throwaway test PNGs (`TEST-*.png`, `SYNTH-*.png`) stay out of the repo.
- Cite sources in plain links when comparing against literature (Rahmstorf/Foster,
  Hansen, Terhaar et al., Jeong et al., Ummenhofer et al.).

## Findings so far
- PELT penalty sweep (pen=3,5,8,10): only ONE robust changepoint
  per series survives all penalties — T2 ~1979-1987, SST ~2001.
  The 2015/2023 breaks are penalty-dependent, report as provisional.
- By-eye jump picks (1976-83, 1996-99) validated against PELT — kept
  in code as `jump_years_by_eye` for comparison, deliberately not deleted.
- Mann-Kendall: both series p < machine precision. Report as
  "p < 1e-16", not "p=0".
- T2/SST cross-correlation lag: NOT resolvable at global-average
  annual resolution (~45 pts). Trend dominance swamps it. Parked.
