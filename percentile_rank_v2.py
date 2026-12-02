"""
percentile_rank_v2.py

Improved percentile-rank plotting:
  1. Log(100 - percentile) y-axis -- stretches the crowded top end
     (95th, 99th, 99.9th percentile all get real visual separation
     instead of being crushed into the top few pixels of a linear 0-100 axis).
  2. Distinct, non-continuous color palette for recent years -- avoids
     the problem where 2022-2026 all draw from a tiny, similar-looking
     slice of a colormap built to span the whole 85-year record.

Drop-in replacement for display_percentile_ranks() in climate_reanalysis_v2.py.
"""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter


def display_percentile_ranks_v2(ds, recent_years=None, recent_palette='tab10',
                                 smoothing_window=14, min_display=0.05):
    """
    Plot each year's daily percentile rank, using a log(100-percentile)
    y-axis to separate crowded recent years, and a distinct color palette
    for the years the person actually wants to tell apart.

    Parameters
    ----------
    ds : Dataset
        Must have compute_percentile_ranks() already run, or this will
        run it.
    recent_years : list of int, optional
        Years to render with the distinct palette and a bold line.
        Defaults to ds.hl_yearsL if not given.
    recent_palette : str
        A qualitative/categorical matplotlib colormap name -- 'tab10',
        'tab20', 'Set1', 'Dark2' all work well. These are built for
        visual distinctness between a handful of categories, unlike
        'jet' which is built for a smooth continuous gradient.
    smoothing_window : int
        Rolling window (days) for display smoothing.
    min_display : float
        Floor for (100 - percentile) before taking log, to avoid
        log(0) = -inf when a year hits the exact maximum on some day.
        0.05 means "no worse than roughly a 1-in-2000-day event" is
        the deepest the axis will show -- deep enough for this purpose.
    """
    if ds.percentile_ranks is None:
        print(f"Computing percentile ranks for {ds.name}...")
        ds.compute_percentile_ranks()

    pr = ds.percentile_ranks
    if recent_years is None:
        recent_years = ds.hl_yearsL

    fig, ax = plt.subplots(1, 1, figsize=(15, 8), clear=True)

    # --- Background years: muted, single neutral color, thin lines ---
    # These years aren't the point of the plot -- they're context showing
    # "here is the historical envelope" -- so they get de-emphasized
    # rather than fighting for attention with a full rainbow.
    background_years = [y for y in ds.yearL if y not in recent_years]

    for _year in background_years:
        yr_str = str(_year)
        if yr_str not in pr.columns:
            continue
        series = pr[yr_str].dropna().astype(float)
        smoothed = series.rolling(smoothing_window, center=True,
                                  min_periods=smoothing_window // 2).mean()
        exceedance = np.maximum(100 - smoothed.values, min_display)
        ax.plot(smoothed.index, exceedance,
                c='0.75', lw=0.5, alpha=0.5, zorder=1)

    # --- Recent/highlighted years: distinct categorical colors ---
    cmap = plt.get_cmap(recent_palette)
    n_recent = len(recent_years)

    for i, _year in enumerate(sorted(recent_years)):
        yr_str = str(_year)
        if yr_str not in pr.columns:
            continue
        series = pr[yr_str].dropna().astype(float)
        smoothed = series.rolling(smoothing_window, center=True,
                                  min_periods=smoothing_window // 2).mean()
        exceedance = np.maximum(100 - smoothed.values, min_display)
        color = cmap(i / max(n_recent - 1, 1))
        ax.plot(smoothed.index, exceedance,
                c=color, lw=2.2, label=f'{_year}', zorder=3)

    # --- Reference lines: 90th, 95th, 99th, 99.9th percentile ---
    for pctile, style in [(90, ':'), (95, '--'), (99, '-.'), (99.9, '-')]:
        exc = 100 - pctile
        ax.axhline(y=exc, color='black', lw=0.8, linestyle=style,
                  alpha=0.6, zorder=2)
        ax.text(ds.day_of_year + 3 if hasattr(ds, 'day_of_year') else 368,
               exc, f'{pctile}th', fontsize=8, va='center', color='black')

    # --- Log y-axis on (100 - percentile), inverted so "higher" visually
    #     still means "hotter/more extreme" ---
    ax.set_yscale('log')
    ax.invert_yaxis()
    ax.set_ylim(100, min_display)  # inverted: large exceedance at bottom

    # Custom tick labels showing the actual percentile, not the raw
    # (100 - percentile) exceedance value -- so the reader never has
    # to do the subtraction in their head.
    def pctile_formatter(exceedance_val, _pos):
        if exceedance_val <= 0:
            return ''
        pctile = 100 - exceedance_val
        return f'{pctile:g}'

    ax.yaxis.set_major_formatter(FuncFormatter(pctile_formatter))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, p: ''))

    ax.set_xlabel(r'day \#', fontsize='xx-large')
    ax.set_ylabel('Percentile rank (log-stretched near 100th)', fontsize='large')
    ax.set_title(f'{ds.name}: daily percentile rank within full historical '
                 f'distribution -- log scale near the extreme',
                 fontsize='large')
    ax.set_xlim(0, 365)
    ax.legend(ncols=3, loc='lower left', fontsize=9, title='Highlighted years')

    fig.savefig(f'{ds.name}-percentile-ranks-v2.png', dpi=150, bbox_inches='tight')
    print(f"Saved {ds.name}-percentile-ranks-v2.png")
    return fig, ax
