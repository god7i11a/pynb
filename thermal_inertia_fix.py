"""
thermal_inertia_fix.py

Fix for Dataset.thermal_inertia_lag() — the original version cross-correlated
a series' own 1-year rolling mean against its own 4-year rolling mean, which
are already index-aligned by construction (no real time shift exists between
them), so scipy.signal.correlate trivially reported lag=0 for both T2 and SST.

This version (Option A) cross-correlates T2 against SST directly — testing
whether SST's trajectory looks like a time-delayed copy of T2's trajectory,
which is the actual physical question: does the atmosphere lead the ocean?

Drop-in replacement: call as a module-level function taking both Dataset
objects, rather than a method on a single Dataset, since the question is
inherently about the relationship between two series.
"""

import numpy as np
from scipy.signal import correlate
from matplotlib import pyplot as plt


def t2_sst_lag(t2_ds, sst_ds, smoothing_window=365, max_lag_years=5):
    """
    Cross-correlate T2's annual-mean-smoothed continuous series against
    SST's, over their overlapping date range, and find the lag (in years)
    at which they correlate most strongly.

    A positive lag means SST lags T2 by that many years (T2 leads) --
    consistent with the atmosphere-responds-first, ocean-catches-up story.

    Parameters
    ----------
    t2_ds, sst_ds : Dataset
        Must have .onedf and .first_year populated (i.e. get_data() already run).
    smoothing_window : int
        Smoothing window in days applied to both series before correlating.
        365 = roughly annual smoothing, removes seasonal cycle and daily noise.
    max_lag_years : float
        Only search lags within +/- this many years. Keeps the result
        physically interpretable (and avoids spurious long-lag matches
        from the underlying trend dominating the correlation).

    Returns
    -------
    dict with:
        'lag_years'   -- best-fit lag (SST relative to T2), positive = SST lags
        'lag_days'    -- same, in days
        'corr_curve'  -- (lags_in_years, correlation) for plotting/inspection
        'peak_corr'   -- correlation value at the best lag
    """
    # Build aligned absolute-time series (years since a common epoch)
    t2_t = np.array(t2_ds.onedf.index.to_list()) / 365.0 + int(t2_ds.first_year)
    sst_t = np.array(sst_ds.onedf.index.to_list()) / 365.0 + int(sst_ds.first_year)

    t2_vals = t2_ds.onedf[0].values
    sst_vals = sst_ds.onedf[0].values

    # Restrict to the overlapping time range (SST starts later than T2)
    t_min = max(t2_t.min(), sst_t.min())
    t_max = min(t2_t.max(), sst_t.max())

    t2_mask = (t2_t >= t_min) & (t2_t <= t_max)
    sst_mask = (sst_t >= t_min) & (sst_t <= t_max)

    # Drop NaNs BEFORE interpolating -- np.interp silently produces wrong
    # values when NaNs are present (interpolates through them rather than
    # skipping), which corrupts the annual means near the end of the record
    # where the current partial year has unfilled daily values.
    t2_valid = ~np.isnan(t2_vals[t2_mask])
    sst_valid = ~np.isnan(sst_vals[sst_mask])

    t2_t_clean = t2_t[t2_mask][t2_valid]
    t2_v_clean = t2_vals[t2_mask][t2_valid]
    sst_t_clean = sst_t[sst_mask][sst_valid]
    sst_v_clean = sst_vals[sst_mask][sst_valid]

    # Use the valid data range only (both series must have real data)
    t_min = max(t2_t_clean.min(), sst_t_clean.min())
    t_max = min(t2_t_clean.max(), sst_t_clean.max())

    # Resample both onto a common daily grid
    common_t = np.arange(t_min, t_max, 1.0 / 365.0)

    t2_interp = np.interp(common_t, t2_t_clean, t2_v_clean)
    sst_interp = np.interp(common_t, sst_t_clean, sst_v_clean)

    print(f"  Overlap: {t_min:.1f} to {t_max:.1f} "
          f"({len(common_t)} daily points, "
          f"~{len(common_t)//365} years)")

    fig, ax = plt.subplots()
    ax.plot(common_t, t2_interp, 'b', lw=0.5, label='T2 interp')
    ax.plot(common_t, sst_interp, 'orange', lw=0.5, label='SST interp')
    ax.legend()
    plt.savefig('check_interp.png')
    plt.show()

    # Collapse to ANNUAL MEANS rather than box-smoothing the daily series.
    # A box-smooth with a 365-day window does NOT fully remove the seasonal
    # cycle (it attenuates but doesn't zero it), and since both T2 and SST
    # peak in NH summer at the same calendar phase, that residual seasonal
    # signal dominates the cross-correlation and pins the peak at lag=0
    # regardless of any real trend-level lag underneath. True annual
    # averaging removes the cycle far more completely.
    n_years = int(t_max - t_min)
    year_edges = t_min + np.arange(n_years + 1)
    t2_annual = np.array([
        t2_interp[(common_t >= year_edges[i]) & (common_t < year_edges[i+1])].mean()
        for i in range(n_years)
    ])
    sst_annual = np.array([
        sst_interp[(common_t >= year_edges[i]) & (common_t < year_edges[i+1])].mean()
        for i in range(n_years)
    ])

    # Demean (correlate cares about the shape, not the absolute level)
    t2_smooth = t2_annual - t2_annual.mean()
    sst_smooth = sst_annual - sst_annual.mean()

    n = min(len(t2_smooth), len(sst_smooth))
    t2_smooth = t2_smooth[:n]
    sst_smooth = sst_smooth[:n]

    corr = correlate(sst_smooth, t2_smooth, mode='full')
    lags_samples = np.arange(-(n - 1), n)
    lags_years = lags_samples.astype(float)  # already annual-resolution, 1 sample = 1 year

    # Restrict search window to +/- max_lag_years, since the global max
    # of a long trending series' correlation can sit at a meaningless
    # extreme lag purely because both series are monotonically rising.
    in_range = np.abs(lags_years) <= max_lag_years
    corr_in_range = corr[in_range]
    lags_in_range = lags_years[in_range]

    best_idx = np.argmax(corr_in_range)
    best_lag_years = lags_in_range[best_idx]
    peak_corr = corr_in_range[best_idx]

    # How peaked is the correlation curve, really? If neighboring lags are
    # nearly as good as the "best" one, the reported lag is not well
    # resolved -- report that honestly rather than implying false precision.
    second_best = np.partition(corr_in_range, -2)[-2]
    sharpness = (peak_corr - second_best) / (abs(peak_corr) + 1e-9)

    print(f"T2 -> SST lag estimate: {best_lag_years:.2f} years "
          f"(positive = SST lags behind T2)")
    print(f"  Peak correlation: {peak_corr:.2f} "
          f"(search range: +/-{max_lag_years} years)")
    if sharpness < 0.05:
        print(f"  CAUTION: correlation curve is nearly flat near the peak "
              f"(sharpness={sharpness:.3f}). With this much noise and this "
              f"few annual points, a lag this small may not be resolvable -- "
              f"treat the specific year value with skepticism, not as a "
              f"precise estimate.")

    result = {
        'lag_years': best_lag_years,
        'lag_days': best_lag_years * 365,
        'corr_curve': (lags_in_range, corr_in_range),
        'peak_corr': peak_corr,
    }

    plot_lag_result(result)


def plot_lag_result(result, save_path='T2_SST_lag.png'):
    lags, corr = result['corr_curve']
    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    ax.plot(lags, corr, 'b-', lw=1.5)
    ax.axvline(result['lag_years'], color='red', linestyle='--',
               label=f"best lag = {result['lag_years']:.2f} yr")
    ax.axvline(0, color='gray', lw=0.8)
    ax.set_xlabel('Lag (years) — positive means SST lags T2')
    ax.set_ylabel('Cross-correlation')
    ax.set_title('T2 vs SST cross-correlation: does the ocean lag the atmosphere?')
    ax.legend()
    fig.savefig(save_path, dpi=150, bbox_inches='tight')
    print(f"Saved {save_path}")


def lag1_autocorrelation(annual_means_residuals):
    """
    Option B, done correctly: lag-1 autocorrelation of DETRENDED residuals,
    not raw rolling means. Answers "does a warm year predict the next
    warm year" (persistence) -- a genuinely different question from the
    T2-vs-SST lead/lag question above, and the right way to formalize
    your jump-vs-excursion intuition (a real regime shift should leave
    behind a few years of elevated autocorrelation; pure noise should not).
    """
    r = np.asarray(annual_means_residuals)
    r = r - r.mean()
    ac1 = np.corrcoef(r[:-1], r[1:])[0, 1]
    print(f"Lag-1 autocorrelation of residuals: {ac1:.3f}")
    return ac1
