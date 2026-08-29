#!/usr/bin/env python
# coding: utf-8

# Resources:
#   https://climatereanalyzer.org/clim/sst_daily/
#   https://home.cern/resources/faqs/five-sigma  (why 5sigma?)
#
# TODOs:
#   [DONE] Replace fixed-baseline sigma with percentile rank approach
#   [DONE] Automated changepoint detection via ruptures PELT
#   [DONE] Kill globals, fix mutable class defaults, decouple opts from Dataset
#   [ ] Mann-Kendall trend significance
#   [ ] Cross-correlation lag estimate for thermal inertia quantification

import datetime
import gc

from numpy import array, linspace, arange, isnan
from pandas import DataFrame, concat, read_json, read_excel, notna
from matplotlib import pyplot as plt, colors
import ipywidgets as widgets
import ruptures as rpt
import pymannkendall as mk

from thermal_inertia_fix import t2_sst_lag   # , lag1_autocorrelation

# import warnings
# warnings.filterwarnings("error", message="constrained_layout not applied")

plt.rcParams.update({"text.usetex": True})

# ---------------------------------------------------------------------------
# Marker and dataset configuration
# ---------------------------------------------------------------------------

_MARKER_LIST = ['o', 'v', '^', '<', '>', '8', 's', 'p', '*', 'h',
                'H', 'D', 'd', 'P', 'X', '+', 'x',
                '1', '2', '3', '4', 4, 5, 6, 7, 8, 9, 10, 11]

_YEAR_SCATTER = [1976, 1977, 1978, 1979, 1980, 1981, 1982, 1983,
                 1996, 1997, 1998, 1999, 2009, 2010, 2011, 2012,
                 2013, 2014, 2015, 2016, 2022, 2023, 2024, 2025, 2026]

MARKER_FOR_YEAR = {y: m for y, m in zip(_YEAR_SCATTER, _MARKER_LIST)}

DATASETS_CONFIG = {
    'T2': {
        'URL':        'https://climatereanalyzer.org/clim/t2_daily/json',
        'end_offset': -4,
        'mean_base': -2,
        'fileN':      'era5_world_t2_day.json',
        'name':       'T2',
        'pos': {
            'loc': 'upper left', 'ncols': 3,
            'sigma_caption_voffset': .15,
            'caption_height': 11.1, 'ylim': [11, 18]
        },
        'pos_jump': {
            'loc': 'upper left', 'ncols': 4,
            'sigma_caption_voffset': .15,
            'caption_height': 11.15, 'ylim': [11, 18]
        },
        'jump_yearsL':  [1976, 1977, 1978, 1979, 1980, 1981, 1982, 1983,
                         2022, 2023, 2024, 2025],
        'jump_title':   'T2 jumps of 1976-1983 and 2022-2025',
        'hl_yearsL':    [2022, 2023, 2024, 2025, 2026],
        'fig_start_num': 0,
    },
    'SST': {
        'URL':        'https://climatereanalyzer.org/clim/sst_daily/json_2clim',
        'end_offset': -3,
        'mean_base': -2,
        'fileN':      'oisst2.1_world2_sst_day.json',
        'name':       'SST',
        'pos': {
            'loc': 'upper right', 'ncols': 4,
            'sigma_caption_voffset': .05,
            'caption_height': 19.54, 'ylim': [19.5, 21.5]
        },
        'pos_jump': {
            'loc': 'upper right', 'ncols': 3,
            'sigma_caption_voffset': .05,
            'caption_height': 19.54, 'ylim': [19.5, 21.5]
        },
        'jump_yearsL':  [1996, 1997, 1998, 1999, 2022, 2023, 2024, 2025],
        'jump_title':   'SST jumps of 1996-1999 and 2022-2025',
        'hl_yearsL':    [2009, 2010, 2011, 2012, 2013, 2014, 2015, 2016,
                         2023, 2024, 2025, 2026],
        'fig_start_num': 8,
    },
}


# ---------------------------------------------------------------------------
# Dataset class
# ---------------------------------------------------------------------------

class Dataset:
    """
    Encapsulates one climate variable (T2 or SST).

    Parameters passed via **kwD must include all keys from DATASETS_CONFIG
    plus an AppOpts instance as 'opts'.
    """

    def __init__(self, opts, **kwD):
        # Instance attributes only — no class-level mutables
        self.yearL = []
        self.data = DataFrame([])
        self.onedf = DataFrame([])
        self.URL = ''
        self.fileN = ''
        self.name = ''
        self.end_offset = -1
        self.mean_base = 0
        self.rolling_data = None
        self.changepoints = {}          # filled by find_changepoints()
        self.percentile_ranks = None    # filled by compute_percentile_ranks()

        self.opts = opts

        for kw, val in kwD.items():
            setattr(self, kw, val)

        if opts.update:
            self.update_data()

        self.get_data()
        self._build_onedf()

        self.tmin = int(self.first_year)
        self.tmax = int(self.last_year) + 1

    # ------------------------------------------------------------------
    # Data I/O
    # ------------------------------------------------------------------

    def update_data(self):
        print(f'Updating {self.name} ... ', end='', flush=True)
        path = f"{self.URL}/{self.fileN}"
        df = read_json(path_or_buf=path)
        df.set_index("name", inplace=True)
        df = DataFrame(df["data"].to_list(),
                       columns=list(range(1, 367)),
                       index=df.index)
        df.to_excel(f'{self.name}_raw_data.xlsx')
        print('done.')

    def get_data(self):
        df = read_excel(f'{self.name}_raw_data.xlsx')
        df.set_index('name', inplace=True, drop=True)
        df, self.last_year = self._handle_preliminary(df)
        self.first_year = df.index.to_list()[0]
        self.day_of_year = df.loc[self.last_year, :].dropna().index.to_list()[-1]
        self.last_date = (
            datetime.datetime(int(self.last_year), 1, 1)
            + datetime.timedelta(self.day_of_year - 1)
        ).strftime('%m/%d/%Y')
        self.yearL = range(int(self.first_year), int(self.last_year) + 1)
        self.end_data_period = df.index.to_list()[self.end_offset + 1:]
        self.mean_baseL = df.index.to_list()[self.mean_base].split('-')

        print(f'{self.name}: {self.day_of_year=}, latest={self.last_date}, '
              f'years {self.first_year}–{self.last_year}')

        cdf = df.T.loc[:, self.first_year:]
        b0, b1 = self.mean_baseL[0], self.mean_baseL[1]

        # Original sigma (fixed 1981-2010 or 1982-2010 baseline)
        cdf['mean'] = cdf.loc[:, b0:b1].mean(axis=1, skipna=True)
        cdf['std'] = cdf.loc[:, b0:b1].std(axis=1, skipna=True)
        cdf['mean+5std'] = cdf['mean'] + 5 * cdf['std']
        cdf['mean+2std'] = cdf['mean'] + 2 * cdf['std']
        cdf['mean-2std'] = cdf['mean'] - 2 * cdf['std']

        # "Final" sigma — 2011 to last complete year (your innovation)
        cdf['finalmean'] = cdf.loc[:, '2011':self.last_year].mean(axis=1, skipna=True)
        cdf['finalstd'] = cdf.loc[:, '2011':self.last_year].std(axis=1, skipna=True)
        cdf['mean+5finalstd'] = cdf['mean'] + 5 * cdf['finalstd']

        self.data = cdf

    def _handle_preliminary(self, df):
        """Strip or merge 'Preliminary' row."""
        last_year = df.index.to_list()[self.end_offset]
        if last_year == 'Preliminary':
            prelim_data = df.loc[last_year]
            df = df.drop(labels=last_year, axis=0, inplace=False)
            last_year = df.index.to_list()[self.end_offset]
            if self.opts.prelim:
                print('  merging preliminary data...')
                prelim_data = prelim_data[notna(prelim_data)]
                updates = prelim_data.index.to_list()
                df.loc[last_year, updates] = prelim_data.to_list()
        return df, last_year

    def _build_onedf(self):
        """Flatten all years into a single continuous time series DataFrame."""
        cdf = self.data
        first = str(self.yearL[0])
        onedf = DataFrame(cdf[first].to_list())
        for _year in list(self.yearL)[1:]:
            df1 = DataFrame(cdf[f'{_year}'].to_list())
            onedf = concat([onedf, df1]).reset_index(drop=True)

        self.onedf = onedf

    # ------------------------------------------------------------------
    # New analysis methods
    # ------------------------------------------------------------------

    def annual_means(self):
        """Return a Series of annual mean temperatures, index = year (int)."""
        years = [str(y) for y in self.yearL]
        means = {int(y): self.data[y].mean(skipna=True) for y in years}
        import pandas as pd
        return pd.Series(means)

    def find_changepoints(self, penalty=10, model="rbf"):
        """
        Detect regime shifts in the annual mean time series using
        ruptures PELT algorithm.

        Parameters
        ----------
        penalty : float
            PELT penalty parameter. Higher = fewer breakpoints.
            Tune by eye; 10 is a reasonable start for these datasets.
        model : str
            Cost model for ruptures: 'rbf', 'l2', 'l1', 'normal'.

        Returns
        -------
        dict with keys:
            'years'      — list of changepoint years (the year *after* the break)
            'indices'    — raw ruptures output (sample indices)
            'annual_means' — the Series used as input
        """

        am = self.annual_means()
        signal = am.values.reshape(-1, 1)

        algo = rpt.Pelt(model=model, min_size=3, jump=1).fit(signal)
        result = algo.predict(pen=penalty)

        # result is list of *end* indices (1-based, last element = len(signal))
        # Convert to years: index i means break between year[i-1] and year[i]
        year_list = am.index.to_list()
        cp_years = [year_list[i] for i in result[:-1]]  # drop sentinel

        self.changepoints = {
            'years':        cp_years,
            'indices':      result,
            'annual_means': am,
            'penalty':      penalty,
            'model':        model,
        }
        print(f"{self.name} changepoints (pen={penalty}): {cp_years}")
        return self.changepoints

    def compute_percentile_ranks(self):
        """
        For each day-of-year, express each year's temperature as a
        percentile rank within the full historical distribution for that day.

        Avoids the non-stationarity problem of fixed-baseline sigma.
        Result stored in self.percentile_ranks as a DataFrame
        (rows=day-of-year, columns=years).

        Returns the DataFrame.
        """
        from scipy.stats import percentileofscore

        cdf = self.data
        years = [str(y) for y in self.yearL]
        days = cdf.index.to_list()

        result = DataFrame(index=days, columns=years, dtype=float)

        for day in days:
            row = cdf.loc[day, years].dropna().astype(float)
            if len(row) < 2:
                continue
            all_vals = row.values
            for yr in row.index:
                result.loc[day, yr] = percentileofscore(
                    all_vals, row[yr], kind='rank'
                )

        self.percentile_ranks = result
        return result

    def mann_kendall(self):
        """
        Run Mann-Kendall trend test on annual means.
        Returns the mk result namedtuple (trend, p, slope, intercept, ...).
        """
        am = self.annual_means()
        result = mk.original_test(am.values)
        print(f"{self.name} Mann-Kendall: trend={result.trend}, "
              f"p={result.p:.4e}, slope={result.slope:.4f} °C/yr")
        return result

    def thermal_inertia_lag(self):
        """
        Estimate effective thermal inertia timescale by cross-correlating
        the 1-year and 4-year rolling means of the continuous time series.
        Returns lag in fractional years.
        """
        from scipy.signal import correlate

        onedf = self.onedf[0].dropna()
        t = array(onedf.index.to_list())

        r1 = onedf.rolling(window=365,      min_periods=360).mean().dropna()
        r4 = onedf.rolling(window=4 * 365,  min_periods=4 * 360).mean()
        r4 = r4.loc[r1.index].dropna()
        r1 = r1.loc[r4.index]

        corr = correlate(r4.values - r4.mean(),
                         r1.values - r1.mean(), mode='full')
        lag_samples = corr.argmax() - (len(r1) - 1)
        lag_years = lag_samples / 365.0

        print(f"{self.name} thermal inertia lag estimate: {lag_years:.2f} years")
        return lag_years


# ---------------------------------------------------------------------------
# Legend handler (unchanged from original — it works)
# ---------------------------------------------------------------------------

class LegendHandler:
    def __init__(self, fig, ax, legend, posD, textL):
        self.legend = legend
        self.ax = ax
        self.fig = fig
        self.posD = posD
        self.textL = textL
        self.drawn = 0
        fig.canvas.mpl_connect('draw_event', self.on_draw)
        fig.canvas.draw()

    def on_draw(self, event):
        self.drawn += 1
        if self.drawn == 1:
            bbox = self.legend.get_window_extent().transformed(
                self.ax.transData.inverted()
            )
            voff = self.posD['sigma_caption_voffset']
            for i, textStr in enumerate(self.textL):
                self.ax.text(bbox.x0, bbox.y0 - (i + 1) * voff,
                             textStr, fontsize='medium')


# ---------------------------------------------------------------------------
# Colormap helpers
# ---------------------------------------------------------------------------

def construct_colormap():
    cmaps = {
        'Cyclic':                   ['twilight', 'twilight_shifted', 'hsv'],
        'Perceptually Uniform Seq': ['viridis', 'plasma', 'inferno', 'magma', 'cividis'],
        'Seq': ['Greys', 'Purples', 'Blues', 'Greens', 'Oranges', 'Reds',
                'YlOrBr', 'YlOrRd', 'OrRd', 'PuRd', 'RdPu', 'BuPu',
                'GnBu', 'PuBu', 'YlGnBu', 'PuBuGn', 'BuGn', 'YlGn'],
        'Seq2': ['binary', 'gist_yarg', 'gist_gray', 'gray', 'bone', 'pink',
                 'spring', 'summer', 'autumn', 'winter', 'cool', 'Wistia',
                 'hot', 'afmhot', 'gist_heat', 'copper'],
        'Divergent': ['PiYG', 'PRGn', 'BrBG', 'PuOr', 'RdGy', 'RdBu',
                      'RdYlBu', 'RdYlGn', 'Spectral', 'coolwarm', 'bwr', 'seismic'],
        'Qualitative': ['Pastel1', 'Pastel2', 'Paired', 'Accent',
                        'Dark2', 'Set1', 'Set2', 'Set3',
                        'tab10', 'tab20', 'tab20b', 'tab20c'],
        'Misc': ['flag', 'prism', 'ocean', 'gist_earth', 'terrain', 'gist_stern',
                 'gnuplot', 'gnuplot2', 'CMRmap', 'cubehelix', 'brg',
                 'gist_rainbow', 'rainbow', 'jet', 'turbo', 'nipy_spectral',
                 'gist_ncar'],
    }
    cmap_names = [n for names in cmaps.values() for n in names]
    cmap = widgets.Dropdown(options=cmap_names, value='jet',
                            description='ColorMap Choice:')
    return cmap


# ---------------------------------------------------------------------------
# Plot functions
# ---------------------------------------------------------------------------

def _on_xlim_change(ax):
    # Workaround: constrained_layout fights interactive zoom; disable on change
    ax.get_figure().set_constrained_layout(False)


def display_latest_year_data(ds):
    cdf = ds.data
    _, ax = plt.subplots(1, 1, figsize=(10, 6), clear=True, num=1)
    ax.plot(array(cdf.index.to_list()), cdf[f'{ds.yearL[-1]}'], lw=1)
    plt.xlim([0, ds.day_of_year])
    plt.xlabel('day_of_year')
    plt.ylabel(r'$T\ \ (^{\circ} C)$', fontsize='xx-large')
    plt.title(f'{ds.name} latest year = {ds.last_year}')
    plt.savefig(f'{ds.name}_last_year.png')


def display_main_plot(ds, cmap, opts):
    SHOWSIG = not opts.nosigma
    ACCENTS = not opts.noaccents
    PICK = opts.pick
    CID = None

    def on_pick(event):
        x = event.mouseevent.xdata
        y = event.mouseevent.ydata
        ax.text(x, y, event.artist.get_label())
        plt.gcf().canvas.draw_idle()

    cmapStr = cmap.value
    cdf = ds.data

    if SHOWSIG:
        fig = plt.figure(figsize=(15, 11), clear=True, num=2, layout='constrained')
        ax, ax1 = fig.subplots(2, 1, sharex=True, height_ratios=[.8, .2])
    else:
        fig, ax = plt.subplots(1, 1, figsize=(16, 16), num=2, clear=True)

    if PICK:
        CID = fig.canvas.mpl_connect('pick_event', on_pick)

    b0, b1 = ds.mean_baseL
    ax.plot(cdf.index, cdf['mean'],      'b',  lw=4, label=f'{b0}-{b1} mean')
    ax.plot(cdf.index, cdf['mean+2std'], 'k',  lw=4, label=rf'{b0}-{b1} mean $\pm 2\sigma$')
    ax.plot(cdf.index, cdf['mean-2std'], 'k',  lw=4)
    ax.plot(cdf.index, cdf['mean+5std'], 'r',  lw=4, label=rf'{b0}-{b1} mean +$5\sigma$')

    num_colors = len(ds.yearL)
    _cmap = plt.get_cmap(cmapStr, num_colors)
    _skip, ms = 10, 5

    for i, _year in enumerate(ds.yearL):
        label = _year if PICK else None
        ax.plot(cdf.index, cdf.loc[:, f'{_year}'],
                c=_cmap(i), lw=1, label=label, picker=PICK, pickradius=5)
        if ACCENTS and _year in ds.hl_yearsL:
            day_num = cdf.index.to_list()[0::_skip]
            data = cdf[f'{_year}'].iloc[0::_skip]
            ax.plot(day_num, data,
                    marker=MARKER_FOR_YEAR[_year], linestyle='None',
                    c=_cmap(i), ms=ms, label=f'{_year}')

    # Overlay detected changepoints if available
    if ds.changepoints:
        for cp_year in ds.changepoints['years']:
            ax.axvline(x=0, color='purple', lw=0, alpha=0)  # invisible anchor
            # Changepoints are on the annual-mean axis; annotate at top of plot
            ylim = ax.get_ylim()
            ax.annotate(f'↑{cp_year}',
                        xy=(180, ylim[1] * 0.99),
                        fontsize=8, color='purple', alpha=0.7,
                        ha='center')

    norm = colors.Normalize(vmin=int(ds.first_year), vmax=ds.yearL[-1])
    sm = plt.cm.ScalarMappable(cmap=_cmap, norm=norm)
    cbar = plt.colorbar(sm, ax=ax,
                        ticks=linspace(int(ds.first_year), ds.yearL[-1], num_colors),
                        boundaries=arange(int(ds.first_year) - .5, ds.yearL[-1] + 1, 1))
    cbar.ax.tick_params(labelsize=6)

    posD = ds.pos
    ax.set_ylabel(r'$T\ \ (^{\circ} C)$', fontsize='xx-large')
    ax.set_title(f'{ds.first_year}-{ds.last_year} daily {ds.name}', fontsize='xx-large')
    ax.text(275, posD['caption_height'],
            f'\\it{{data current to {ds.last_date}}}', fontsize='xx-large')
    ax.set_xlim(0, 365)
    ax.set_ylim(*posD['ylim'])

    if not PICK:
        _legend = ax.legend(ncols=posD['ncols'], loc=posD['loc'])

    textStr = rf'$\sigma = \sigma({b0}-{b1})$'
    if SHOWSIG:
        ax1.plot(cdf.index, cdf['std'], 'b.', ms=4)
        ax1.set_ylabel(r'$\sigma\ \ (^{\circ} C)$', fontsize='xx-large')
        ax1.set_xlabel(r'day \#', fontsize='xx-large')
        ax1.set_title(r'daily $\sigma$', fontsize='xx-large')
    else:
        ax.set_xlabel(r'day \#', fontsize='xx-large')

    if not PICK:
        LegendHandler(fig, ax, _legend, posD, (textStr,))

    fig.savefig(f'{ds.name}-color.pdf', dpi=300, bbox_inches='tight')
    fig.savefig(f'{ds.name}-color.png', dpi=300, bbox_inches='tight')

    ax.callbacks.connect('xlim_changed', _on_xlim_change)
    ax.callbacks.connect('ylim_changed', _on_xlim_change)


def display_jumps(ds, cmap, opts):
    SHOWSIG = not opts.nosigma
    cdf = ds.data
    b0, b1 = ds.mean_baseL

    if SHOWSIG:
        fig = plt.figure(figsize=(15, 11), clear=True, num=3, layout='constrained')
        ax, ax1 = fig.subplots(2, 1, sharex=True, height_ratios=[.8, .2])
    else:
        fig, ax = plt.subplots(1, 1, figsize=(16, 16), num=3, clear=True)

    ax.plot(cdf.index, cdf['mean'],         'b', lw=4, label=f'{b0}-{b1} mean')
    ax.plot(cdf.index, cdf['mean+2std'],    'k', lw=4, label=rf'{b0}-{b1} mean $\pm 2\sigma$')
    ax.plot(cdf.index, cdf['mean-2std'],    'k', lw=4)
    ax.plot(cdf.index, cdf['mean+5std'],    'r', lw=4, label=rf'{b0}-{b1} mean +$5\sigma$')
    ax.plot(cdf.index, cdf['mean+5finalstd'], 'g', lw=4,
            label=f'{b0}-{b1}' r' mean +$5\sigma_{final}$')

    num_colors = len(ds.yearL)
    _cmap = plt.get_cmap(cmap.value, num_colors)
    _skip, ms = 10, 5

    for i, _year in enumerate(ds.yearL):
        if _year in ds.jump_yearsL:
            ax.plot(cdf.index, cdf.loc[:, f'{_year}'], c=_cmap(i), lw=1)
            day_num = cdf.index.to_list()[0::_skip]
            data = cdf[f'{_year}'].iloc[0::_skip]
            ax.plot(day_num, data,
                    marker=MARKER_FOR_YEAR[_year], linestyle='None',
                    c=_cmap(i), ms=ms, label=f'{_year}')

    posD = ds.pos_jump
    ax.set_ylabel(r'$T\ \ (^{\circ} C)$', fontsize='xx-large')
    ax.set_title(ds.jump_title, fontsize='xx-large')
    ax.text(275, posD['caption_height'],
            f'\\it{{data current to {ds.last_date}}}', fontsize='xx-large')
    ax.set_xlim(0, 365)
    ax.set_ylim(*posD['ylim'])
    _legend = ax.legend(ncols=posD['ncols'], loc=posD['loc'])

    textStr0 = rf'$\sigma = \sigma({b0}-{b1})$'
    textStr1 = r'$\sigma_{final} = \sigma(2011-2024)$'

    if SHOWSIG:
        ax1.plot(cdf.index, cdf['std'],      'r', ms=4)
        ax1.plot(cdf.index, cdf['finalstd'], 'g', ms=4)
        ax1.set_ylabel(r'$\sigma\ \ (^{\circ} C)$', fontsize='xx-large')
        ax1.set_xlabel(r'day \#', fontsize='xx-large')
        ax1.set_title(r'daily $\sigma$', fontsize='xx-large')
    else:
        ax.set_xlabel(r'day \#', fontsize='xx-large')

    LegendHandler(fig, ax, _legend, posD, (textStr0, textStr1))
    fig.savefig(f'{ds.name}-color-jumps.pdf', bbox_inches='tight')
    fig.savefig(f'{ds.name}-color-jumps.png', bbox_inches='tight')


def display_percentile_ranks(ds):
    """
    New plot: each year as a percentile rank curve (day-of-year vs percentile).
    Sidesteps non-stationarity of fixed-baseline sigma entirely.
    Recent years near 100th percentile is a cleaner story than '>5 sigma'.
    """
    print(f"Computing percentile ranks for {ds.name} (may take a moment)...")
    pr = ds.compute_percentile_ranks()

    fig, ax = plt.subplots(1, 1, figsize=(15, 8), clear=True, num=4)

    num_colors = len(ds.yearL)
    _cmap = plt.get_cmap('jet', num_colors)

    for i, _year in enumerate(ds.yearL):
        yr_str = str(_year)
        if yr_str not in pr.columns:
            continue
        series = pr[yr_str].dropna().astype(float)
        # Smooth with 14-day rolling for readability
        smoothed = series.rolling(14, center=True, min_periods=7).mean()
        ax.plot(smoothed.index, smoothed.values,
                c=_cmap(i), lw=0.8, alpha=0.7)

    # Highlight recent years with thicker lines
    for _year in ds.hl_yearsL:
        yr_str = str(_year)
        if yr_str not in pr.columns:
            continue
        series = pr[yr_str].dropna().astype(float)
        smoothed = series.rolling(14, center=True, min_periods=7).mean()
        ax.plot(smoothed.index, smoothed.values,
                lw=2.5, label=f'{_year}',
                c=_cmap(list(ds.yearL).index(_year)))

    ax.axhline(y=95, color='orange', lw=1.5, linestyle='--', label='95th pctile')
    ax.axhline(y=99, color='red',    lw=1.5, linestyle='--', label='99th pctile')
    ax.set_xlabel(r'day \#', fontsize='xx-large')
    ax.set_ylabel('Percentile rank (full record)', fontsize='large')
    ax.set_title(f'{ds.name}: daily percentile rank within full historical distribution',
                 fontsize='large')
    ax.set_xlim(0, 365)
    ax.set_ylim(0, 100)
    ax.legend(ncols=3, loc='lower left', fontsize=8)

    fig.savefig(f'{ds.name}-percentile-ranks.png', dpi=150, bbox_inches='tight')
    print(f"Saved {ds.name}-percentile-ranks.png")


def display_changepoints(ds):
    """
    Plot annual means with detected changepoints overlaid.
    Call after ds.find_changepoints().
    """

    penaltyL = (3, 5, 8, 10, 20)
    for idx, penalty in enumerate(penaltyL):
        ds.find_changepoints(penalty=penalty)

        am = ds.changepoints['annual_means']
        cp_years = ds.changepoints['years']
        pen = ds.changepoints['penalty']

        fig, ax = plt.subplots(1, 1, figsize=(14, 6), clear=True, num=5+idx)
        ax.plot(am.index, am.values, 'k-', lw=1.5, label='Annual mean')

        # Compute segment means between changepoints
        breakpoints = [am.index[0]] + cp_years + [am.index[-1] + 1]
        for i in range(len(breakpoints) - 1):
            seg = am[(am.index >= breakpoints[i]) & (am.index < breakpoints[i + 1])]
            if len(seg) == 0:
                continue
            ax.hlines(seg.mean(), seg.index[0], seg.index[-1],
                      colors='blue', lw=2.5, alpha=0.7,
                      label=f'Seg mean {breakpoints[i]}-{breakpoints[i+1]-1}: '
                      f'{seg.mean():.3f}°C')

        for cp in cp_years:
            ax.axvline(x=cp, color='red', lw=1.5, linestyle='--', alpha=0.8)
            ax.text(cp + 0.3, ax.get_ylim()[0] * 1.001, str(cp),
                    color='red', fontsize=9, rotation=90, va='bottom')

        ax.set_xlabel('Year', fontsize='large')
        ax.set_ylabel(r'$T\ \ (^{\circ} C)$', fontsize='large')
        ax.set_title(f'{ds.name}: annual means with PELT changepoints '
                     f'(pen={pen}, model={ds.changepoints["model"]})',
                     fontsize='large')
        ax.legend(fontsize=8, ncols=2)
        fig.savefig(f'{ds.name}-{penalty}-changepoints.png', dpi=150, bbox_inches='tight')
        print(f"Saved {ds.name}-{penalty}-changepoints.png")


def add_rolling_data(ds, ax, center=False, clip=True):
    onedf = ds.onedf
    ymin, ymax = 10000, -10000
    for num_years, _color in zip((1, 2, 3, 4), ('k', 'g', 'r', 'b')):
        window = num_years * 365
        min_periods = window - num_years
        t = array(onedf.index.to_list()) / 365. + int(ds.first_year)
        temp = onedf[0].rolling(window=window, center=center,
                                min_periods=min_periods).mean()
        if clip:
            ymin = min(ymin, temp.min())
            ymax = max(ymax, temp.max())
            ax.set_ylim(ymin, ymax)
        ax.plot(t, temp, color=_color, ms=1,
                label=f'rolling {num_years}-year average')


def combined_plots(ds_list, cmap):
    T2_ds = next(d for d in ds_list if d.name == 'T2')
    SST_ds = next(d for d in ds_list if d.name == 'SST')

    fig, (ax1, ax2) = plt.subplots(2, 1, layout='constrained', sharex=True, num=0, figsize=(12.8, 6.4))
    tmin = min(T2_ds.tmin, SST_ds.tmin)
    tmax = max(T2_ds.tmax, SST_ds.tmax)

    for ds, ax in zip((SST_ds, T2_ds), (ax1, ax2)):
        onedf = ds.onedf
        t = array(onedf.index.to_list()) / 365. + int(ds.first_year)
        temp = onedf[0]
        mask = ~isnan(temp)
        ax.scatter(t[mask], temp[mask], s=.25, marker='o',
                   c=t[mask], cmap=cmap.value, vmin=tmin, vmax=tmax,
                   lw=1, label=f'daily {ds.name} data', ec=None)
        ax.set_ylabel(r'$T\ \ (^{\circ} C)$', fontsize='xx-large')
        add_rolling_data(ds, ax, center=False)
        h, l = ax.get_legend_handles_labels()
        ax.legend(h, l, scatterpoints=5, ncol=2)

    fig.suptitle(r'$T_2 | \mathrm{SST}$ right-aligned rolling window')
    plt.savefig('combined_one_curve.png')


# ---------------------------------------------------------------------------
# Top-level orchestration
# ---------------------------------------------------------------------------

def make_all_plots(ds_list, opts, comb_only=True):
    cmap = construct_colormap()

    t2_sst_lag(T2, SST, max_lag_years=5)

    combined_plots(ds_list, cmap)
    if comb_only:
        plt.show()
        return

    for ds in ds_list:
        # Standard plots (unchanged behaviour)
        display_latest_year_data(ds)
        display_main_plot(ds, cmap, opts)
        display_jumps(ds, cmap, opts)

        # New: changepoint detection
        display_changepoints(ds)

        # New: percentile rank plot
        display_percentile_ranks(ds)

        # New: Mann-Kendall
        ds.mann_kendall()

        # New: thermal inertia lag estimate
        ds.thermal_inertia_lag()

        plt.show(block=False)
        input('Continue with any key: \n')
        for num in plt.get_fignums():
            if num == 20:
                continue
            plt.figure(num).clear()
            plt.close(num)
            gc.collect()
            plt.pause(0.5)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
if __name__ == '__main__':
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument('--colorchart',  action='store_true', default=False,
                        help='show color chart')
    parser.add_argument('--update',      action='store_true', default=False,
                        help='fetch fresh data from climatereanalyzer.org')
    parser.add_argument('--nosigma',     action='store_true', default=False,
                        help='omit sigma subplot')
    parser.add_argument('--pick',        action='store_true', default=False,
                        help='interactive year picking on graph')
    parser.add_argument('--noaccents',   action='store_true', default=False,
                        help='suppress year accent markers')
    parser.add_argument('--prelim',      action='store_true', default=False,
                        help='merge preliminary data into current year')
    parser.add_argument('--combonly',    action='store_true', default=False,
                        help='generate combined rolling-average plot only')

    opts = parser.parse_args()

    T2 = Dataset(opts=opts, **DATASETS_CONFIG['T2'])
    SST = Dataset(opts=opts, **DATASETS_CONFIG['SST'])
    ds_list = [SST, T2]

    make_all_plots(ds_list, opts, comb_only=opts.combonly)
