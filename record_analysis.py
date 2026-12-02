"""
record_analysis.py

Ceiling-free, null-explicit measures of "how far above history is this year?"
to complement percentile rank (which saturates at 100).

  1. record_margin(ds, year)
       Per day-of-year: this year's value minus the MAXIMUM of all earlier
       years, in degrees C. Positive = record-setting day, and by how much.
       No distributional assumption and no ceiling.

  2. record_fraction_by_year(ds)
       For each year, the fraction of its days that beat every earlier year,
       next to the expected fraction if years were exchangeable (no trend):
       year n sets the record on a given day with probability 1/n.
       Observed >> expected is the record-statistics signature of a trend.

  3. plot_record_analysis(ds)
       Two panels: margin curves for highlighted years, and the
       observed-vs-expected record fraction by year.

Expects a Dataset-like object with:
    ds.data       DataFrame, rows = day-of-year, columns = years (str or int)
    ds.yearL      list of years
    ds.hl_yearsL  years to highlight
    ds.name       'T2' / 'SST'

CAVEAT on the 1/n null: it assumes exchangeable (trend-free) years and
independent days. Days within a year are strongly autocorrelated, so the
fraction-at-record is a descriptive measure, not a p-value. For a proper
significance statement use the AR(1) surrogate-ensemble null (separate step).
"""

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt


def _year_table(ds):
    """Return a float DataFrame (rows=day, cols=int year), sorted by year."""
    years = [int(y) for y in ds.yearL]
    cols = {}
    for y in years:
        key = str(y) if str(y) in ds.data.columns else y
        if key in ds.data.columns:
            cols[y] = pd.to_numeric(ds.data[key], errors='coerce')
    tbl = pd.DataFrame(cols).astype(float)
    return tbl.reindex(sorted(tbl.columns), axis=1)


def record_margin(ds, year, smoothing_window=1):
    """
    This year's value minus the max of all EARLIER years, per day (deg C).
    NaN where this year has no data or no earlier year has data that day.
    """
    tbl = _year_table(ds)
    year = int(year)
    earlier = tbl.loc[:, [c for c in tbl.columns if c < year]]
    prev_max = earlier.max(axis=1, skipna=True)
    margin = tbl[year] - prev_max
    if smoothing_window and smoothing_window > 1:
        margin = margin.rolling(smoothing_window, center=True,
                                min_periods=max(1, smoothing_window // 2)).mean()
    return margin


def record_fraction_by_year(ds):
    """
    DataFrame indexed by year with columns:
        n_days      days with data that year (and >=1 earlier year)
        frac_record observed fraction of days beating all earlier years
        frac_expect expected fraction if years were exchangeable (mean of 1/n,
                    n = number of years with data up to and including this one)
    The first year is excluded (trivially a record everywhere).
    """
    tbl = _year_table(ds)
    years = list(tbl.columns)
    rows = []
    for i, y in enumerate(years):
        if i == 0:
            continue
        earlier = tbl.iloc[:, :i]
        prev_max = earlier.max(axis=1, skipna=True)
        cur = tbl[y]
        valid = cur.notna() & prev_max.notna()
        if valid.sum() == 0:
            continue
        is_rec = (cur[valid] > prev_max[valid])
        # n per day = years with data up to and including this year
        n_per_day = tbl.iloc[:, :i + 1].notna().sum(axis=1)[valid]
        rows.append({
            'year': y,
            'n_days': int(valid.sum()),
            'frac_record': float(is_rec.mean()),
            'frac_expect': float((1.0 / n_per_day).mean()),
        })
    return pd.DataFrame(rows).set_index('year')


def plot_record_analysis(ds, recent_years=None, smoothing_window=7,
                         palette='tab10', save=True):
    """Two panels: record margin (deg C) and record fraction vs 1/n null."""
    if recent_years is None:
        recent_years = ds.hl_yearsL
    recent_years = sorted(int(y) for y in recent_years)

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(14, 10), gridspec_kw={'height_ratios': [3, 2]})

    # --- Panel 1: margin over previous record ---
    cmap = plt.get_cmap(palette)
    for i, y in enumerate(recent_years):
        m = record_margin(ds, y, smoothing_window=smoothing_window)
        ax1.plot(m.index, m.values, lw=2.0, color=cmap(i % cmap.N),
                 label=str(y))
    ax1.axhline(0, color='k', lw=1.0)
    ax1.set_ylabel('Value minus previous record for that day (deg C)\n'
                   '> 0 : record-setting day')
    ax1.set_xlabel('day of year')
    ax1.set_title(f'{ds.name}: margin over the previous record, '
                  f'{smoothing_window}-day smoothing')
    ax1.legend(ncols=3, fontsize=9, loc='lower left')

    # --- Panel 2: fraction of days at record vs exchangeable null ---
    rf = record_fraction_by_year(ds)
    ax2.bar(rf.index, rf['frac_record'], color='tab:red', alpha=0.75,
            label='observed fraction of days at record')
    ax2.plot(rf.index, rf['frac_expect'], 'k-', lw=2,
             label='expected if years exchangeable (1/n)')
    ax2.set_ylabel('fraction of days')
    ax2.set_xlabel('year')
    ax2.set_title('How often does a year beat every earlier year? '
                  '(trend-free expectation = 1/n)')
    ax2.legend(loc='upper left')

    fig.tight_layout()
    if save:
        fn = f'{ds.name}-record-analysis.png'
        fig.savefig(fn, dpi=150, bbox_inches='tight')
        print(f'Saved {fn}')
    return fig, (ax1, ax2)


def print_record_summary(ds, year, smoothing_window=1):
    """Plain-text summary for one year."""
    m = record_margin(ds, year, smoothing_window=smoothing_window).dropna()
    rf = record_fraction_by_year(ds)
    print(f'{ds.name} {year}: {len(m)} days with data')
    print(f'  days at record: {(m > 0).sum()} ({100 * (m > 0).mean():.1f}%)'
          + (f'   [exchangeable expectation {100 * rf.loc[int(year), "frac_expect"]:.1f}%]'
             if int(year) in rf.index else ''))
    print(f'  margin over previous record (deg C): '
          f'median {m.median():+.3f}, max {m.max():+.3f}, min {m.min():+.3f}')


if __name__ == '__main__':
    # Synthetic smoke test: seasonal cycle + warming trend that accelerates + noise
    np.random.seed(1)

    class FakeDS:
        pass

    ds = FakeDS()
    ds.name = 'SYNTH'
    ds.yearL = list(range(1982, 2027))
    ds.hl_yearsL = [2022, 2023, 2024, 2025, 2026]
    days = np.arange(1, 366)
    d = {}
    for y in ds.yearL:
        t = y - 1982
        seasonal = 20 + 1.5 * np.sin(2 * np.pi * days / 365)
        trend = 0.012 * t + 0.0006 * t ** 2
        # AR(1) daily noise
        e = np.zeros(365)
        for k in range(1, 365):
            e[k] = 0.95 * e[k - 1] + np.random.normal(0, 0.05)
        d[str(y)] = seasonal + trend + e
    ds.data = pd.DataFrame(d, index=days)
    ds.data.loc[326:, '2026'] = np.nan   # partial current year

    print_record_summary(ds, 2026)
    print(record_fraction_by_year(ds).tail())
    plot_record_analysis(ds)
