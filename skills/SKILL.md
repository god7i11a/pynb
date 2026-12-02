---
name: robust-timeseries-analysis
description: "Use when analyzing climate or other long time series for trends, regime shifts, or anomalies — specifically when applying changepoint detection (PELT/ruptures), detrending, anomaly scoring, or trend significance testing. Enforces parameter-robustness discipline: any result that depends on a tunable parameter must be swept across a range and reported by what survives, not by a single run. Trigger whenever a method requires choosing a penalty, bandwidth, polynomial degree, window size, or baseline period."
---

# Robust Time Series Analysis

## Core principle

**A result that depends heavily on which reasonable parameter value you picked
is not a result — it is a hypothesis.** A result that survives multiple
reasonable choices is something you can defend.

Every method below has at least one free parameter. Never report output from
a single parameter value. Sweep, then report what survives.

## Workflow for any parameterized method

1. Identify every free parameter (penalty, bandwidth, degree, window, baseline).
2. Choose a defensible range — log-spaced when the parameter acts as a
   threshold (penalties), linear when it acts as a width (windows).
3. Run across the range.
4. Cluster near-identical results (see tolerance guidance below).
5. Report three tiers: **robust** (survives ≥80% of the sweep),
   **moderate** (survives a majority), **provisional** (survives only at
   permissive settings).
6. State the tier explicitly in any writeup. "Confirmed" and "provisional"
   are different claims.

## Changepoint detection (ruptures PELT)

- Penalty controls how much cost reduction a breakpoint must buy to be kept.
  Low penalty = more breakpoints. Sweep log-spaced, typically 1 to 20.
- **Cluster detected years within a ~5-year tolerance before counting
  survival.** The same real break lands on different years at different
  penalties; counting them separately undercounts robustness.
- PELT finds step changes in the MEAN, not changes in SLOPE. If a series is
  smoothly accelerating rather than stepping, PELT will either carve it into
  artificial steps (low penalty) or absorb it into one long segment (high
  penalty). Neither is wrong; both are answering the wrong question.
  When penalties disagree this way, fit a smooth accelerating curve and
  compare — the disagreement itself is the finding.
- A breakpoint in the last few years of a record is inherently hard to
  confirm — the algorithm needs data on both sides. Report recent breaks as
  provisional pending more data, not as confirmed.

## Detrending

Run **all** of: linear, low-order polynomial (deg 2-3), LOESS, and where
appropriate an Enting spline (smoothing spline from the CO2 literature,
designed to preserve genuine nonlinearity while filtering noise).

- Linear fits UNDERSTATE recent anomalies when the true trend is
  accelerating — the straight line undershoots the curve, inflating
  residuals at the end of the record.
- Polynomials misbehave at the edges of the data range (Runge's phenomenon),
  which is exactly where the most recent, most important years sit.
- LOESS assumes no global functional form but has a bandwidth (frac)
  parameter that must itself be swept.

The choice of method partly determines the answer: a stiff fit leaves more
trend in the residuals (inflating residual sigma, making recent years look
less anomalous); a flexible fit absorbs more trend (making the same years
look more anomalous). Report whether the conclusion holds under all methods.

## Anomaly scoring — prefer percentile rank over sigma

Fixed-baseline sigma assumes the variance structure is stationary. In a
warming climate it is not: both the mean and the variance drift, so the
baseline becomes a stale yardstick and "+5 sigma" stops carrying its usual
probabilistic meaning.

- For analysis: score anomalies as residuals against a properly detrended
  fit, using sigma computed on the residuals.
- For communication: percentile rank within the full record ("hotter than
  100% of the historical record for this day") makes no distributional
  assumption and needs no statistical literacy from the reader.
- Sigma borrowed from particle physics answers "could chance alone produce
  this against a stationary background?" That framing does not transfer to
  a system with a known, real, moving mean.

## Trend significance

- Mann-Kendall tests whether a monotonic trend exists without assuming
  normality; it counts pairwise comparisons across the whole record rather
  than weighting extreme values.
- Report Sen's slope (median of pairwise slopes) alongside — robust to
  outlier years in a way OLS is not.
- Very small p-values hit floating-point underflow. Report
  "p < 1e-16 (machine precision)" rather than "p = 0"; no real-world
  quantity has exactly zero probability.
- Run on sub-periods bounded by robust changepoints, not only on the full
  record. If the slope is itself increasing across sub-periods, that is
  independent evidence of acceleration.

## Cross-correlation and lag estimation

- Demeaning is not detrending. Two series that both trend upward will
  cross-correlate into a broad triangle peaking at lag 0 regardless of any
  true lag. **Detrend both series before correlating.**
- Box-smoothing does not fully remove a seasonal cycle. If both series share
  a seasonal phase, residual seasonality will pin the peak at lag 0.
  Collapse to annual means instead.
- np.interp silently interpolates through NaNs. Drop them first.
- Check peak sharpness. A broad, flat correlation curve means the lag is not
  resolved — report that honestly rather than quoting the argmax as if it
  were precise.

## Reporting language

- "Robust across penalties 1-20" — a defensible claim.
- "Detected at penalty 3" — a provisional observation, say so.
- Preserve by-eye or intuitive results alongside algorithmic ones for
  comparison. Where they agree, that is validation worth reporting. Where
  they disagree, the disagreement is itself a finding, not an error to hide.
