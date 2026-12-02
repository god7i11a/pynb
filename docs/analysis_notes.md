# Analysis notes: method rationale, literature, dead ends

Reference file for the climate_reanalysis project. Read on demand; the facts and
decisions Claude Code needs every session live in CLAUDE.md.

## 1. Changepoint detection (PELT)

**Problem.** Split a series into segments so that each is roughly homogeneous.
Minimize  sum over segments of C(segment) + beta * (number of changepoints).
C is a per-segment cost (here `rbf` via `ruptures`; a Gaussian mean-shift cost is
the textbook choice). beta is the penalty.

**Penalty beta** decides the answer. It is the cost reduction a new breakpoint must
buy to be kept. Low beta gives many breaks, high beta gives few. It is a modeling
choice, not a tuning detail, so sweep it (log-spaced, about 1 to 20).

**Pruning constant K** only affects speed. The pruning rule discards candidate last
changepoints that can never become optimal, which keeps PELT exact while making it
roughly linear time when changepoints grow with N. Source: Killick, Fearnhead,
Eckley, JASA 2012 (arXiv listings show a later revision date; the original
submission was Oct 2012).

**Exact vs approximate.** "Exact" means PELT returns the globally minimal penalized
cost, same as optimal partitioning. Binary segmentation is fast but greedy and can
miss the optimum.

**Limits.** PELT detects steps in the mean, not slope changes. A smoothly
accelerating series gets carved into artificial steps at low penalty, or absorbed
into one segment at high penalty. When penalties disagree, the disagreement is the
finding (see the skill). Breaks in the last few years are provisional: the
algorithm needs data on both sides.

**Sweep procedure.** Run across penalties, cluster detected years within about 5
years (the same real break lands on slightly different years), then tier:
robust (>= 80% of the sweep), moderate (majority), provisional (permissive
settings only).

## 2. Trend significance

- **Mann-Kendall:** counts, over all pairs i<j, whether x_j > x_i. S = (#up) - (#down).
  Non-parametric, no normality assumption, insensitive to single extreme values.
- **Sen's slope:** median of all pairwise slopes; robust to outlier years where OLS is not.
- **p underflow:** values like 2.2e-15 or 0 are floating-point limits. Report
  "p < 1e-16". No real quantity has probability exactly zero.
- **Caveat:** classic Mann-Kendall assumes independent observations. Annual means
  are autocorrelated, which inflates significance. Variants with prewhitening or
  block bootstrap exist and are worth using before quoting a strong p.
- Run it on sub-periods bounded by robust changepoints; a slope that increases
  across sub-periods is independent evidence of acceleration.

## 3. Sigma vs percentile rank vs record statistics

**Why fixed-baseline sigma fails.** "5 sigma" borrows particle physics: could chance
alone produce this against a stationary background? Here the background mean is
moving (real, known warming), and the variance drifts too, so a 1981-2010 sigma is
a stale yardstick. The number is large but does not carry its usual probabilistic
meaning.

**Percentile rank** (within all years for that day-of-year): assumption-free and
readable. Details: `kind='rank'`, point counted in its own sample, so record = 100
exactly and minimum = 100/N. Resolution = 100/N per rank step (~2.3 at N=43).
Plots are 14-day smoothed, which pulls curves off 100 unless every day in the
window is a record.

**It saturates.** +0.1 C over the old record and +1.5 C both score 100.

**Ceiling-free measures** (`record_analysis.py`):
- Margin over previous record, in C, per day. In a steadily warming record the
  previous record is itself recent, so margins look small; read with the fraction panel.
- Fraction of days at record per year vs the exchangeable-years expectation 1/n.
  Record-statistics literature (Wergen and Krug; Coumou, Robinson, Rahmstorf) uses
  this idea. Cited from memory: verify before quoting.
- The 1/n null assumes no trend and independent days. Days are strongly
  autocorrelated, so this is descriptive, not a p-value.

**Proper null (planned):** AR(1) surrogate ensemble. Fit the trend with the
current year left out, simulate synthetic years with matching autocorrelation,
and ask how often a synthetic year sits this far above trend for this long. A
160-day streak is not 160 independent events; never compute (1/N)^k.

## 4. Detrending

Compare linear, polynomial (deg 2-3), LOESS (sweep `frac`). Linear understates
recent anomalies if warming accelerates (the line undershoots the curve at the end);
polynomials misbehave at the edges (Runge), exactly where the recent years are;
LOESS has a bandwidth to justify. A conclusion is defensible only if it survives all.
A stiff fit leaves trend in the residuals and makes recent years look less
anomalous; a flexible one absorbs it.

## 5. Literature map

| Source | Claim relevant here | Link to this project |
|---|---|---|
| Rahmstorf/Foster (GRL, 2025, doi 10.1029/2025GL118804) | Warming acceleration detected at ~98% confidence | Independent check on PELT/Mann-Kendall results; user corresponded with Rahmstorf years ago |
| Hansen (Substack, "Beware media hype: it's not the El Nino") | Acceleration not explained by El Nino; aerosol reduction "unmasks" GHG warming via cloud brightening (Twomey effect) | Motivates forcing correlation later; framed as power gains/losses; indirect effect saturates nonlinearly |
| Terhaar et al. | AR(1) synthetic ensembles to estimate return periods | Template for the surrogate null |
| Ummenhofer et al. (Nat. Comms) | Superposed epoch analysis, CPS reconstruction, 80-yr sliding-window correlation, AR(1) nulls | New techniques; same robustness discipline |
| Jeong et al. | Localized change across Europe/Asia (Science Advances adr7320); supplement has no explicit PELT | User planned to gauge their statistics |

Details above are from earlier discussion, not re-verified; open the papers
before citing specifics.

## 6. Dead ends and what they taught

**Lag via cross-correlation (parked).** Three separate bugs, all instructive:
1. Correlating a series' own 1-year rolling mean with its own 4-year rolling mean:
   aligned by construction, so lag = 0 always. Fix: correlate T2 against SST.
2. Box-smoothing (365-day) does not remove the seasonal cycle; shared seasonal phase
   pins the peak at lag 0. Fix: collapse to annual means.
3. `np.interp` silently interpolates through NaNs from the partial current year,
   corrupting the end of the series. Fix: mask NaNs first, recompute overlap range.
Remaining issue: shared long-term trend still dominates (demeaned is not detrended),
giving a broad triangle at lag 0. The fix (LOESS-detrend both series) was never
implemented. Also physically hard: global-mean T is coarse, heat transfer is
regional (El Nino), and lag estimates on ~45 annual points are barely resolvable.
Parked by the user in favor of the trend question.

**Jump plots.** The by-eye "jump that doesn't settle back" approach was the user's
intuition and is what PELT formalizes. Retired in favor of PELT plots.

## 7. Open questions

- Does the record-fraction panel on real T2/SST show the synthetic pattern?
- How sensitive is the SST 2026 percentile plateau to smoothing window and `kind=`?
- Jerk (third derivative) of T2/SST vs the CO2 growth-rate acceleration.
- Forcing correlation: CO2 growth, ENSO, aerosols (Hansen's mechanism).
