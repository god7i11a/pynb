"""
detrend_comparison.py

Compare three detrending approaches on annual mean climate data,
and check whether "recent years are anomalous" survives all three.

This is the core discipline: a result that depends on which reasonable
method you picked is a hypothesis, not a result. A result that survives
linear, polynomial, AND LOESS detrending is something you can defend.

Usage (once integrated into climate_reanalysis_v2.py):
    from detrend_comparison import compare_detrending_methods
    results = compare_detrending_methods(ds.annual_means())
"""

import numpy as np
from matplotlib import pyplot as plt


def detrend_linear(years, values):
    """
    Simplest case: one straight line through the whole record.
    Returns (fitted_trend, residuals, slope_per_year).

    Caution: if warming is accelerating (which your plots suggest),
    a single linear fit UNDERESTIMATES recent anomalies because the
    slope is an average over a curve, dragged down by the flatter
    early decades.
    """
    coeffs = np.polyfit(years, values, deg=1)
    fitted = np.polyval(coeffs, years)
    residuals = values - fitted
    slope = coeffs[0]
    return fitted, residuals, slope


def detrend_polynomial(years, values, degree=2):
    """
    Quadratic (degree=2) or cubic (degree=3) fit.
    A quadratic's leading coefficient is directly related to your
    'jerk' question — it's the constant acceleration term.

    Caution: polynomials misbehave at the edges of the data range
    (Runge's phenomenon) — exactly where your most recent, most
    important years live. Inspect the fit visually before trusting it.
    """
    coeffs = np.polyfit(years, values, deg=degree)
    fitted = np.polyval(coeffs, years)
    residuals = values - fitted
    # acceleration term, if quadratic: d2(fit)/dt2 = 2 * coeffs[0]
    accel = 2 * coeffs[0] if degree >= 2 else None
    return fitted, residuals, accel


def detrend_loess(years, values, frac=0.3):
    """
    Locally weighted smoothing — no global functional form assumed.
    frac controls the smoothing window as a fraction of total points;
    smaller = follows local wiggles more, larger = smoother/more rigid.

    This is the most assumption-free of the three, but the frac
    parameter is a real tuning choice you should report and justify
    (or show robustness across a couple of values).
    """
    try:
        from statsmodels.nonparametric.smoothers_lowess import lowess
    except ImportError:
        raise ImportError("pip install statsmodels --break-system-packages")

    smoothed = lowess(values, years, frac=frac, return_sorted=False)
    residuals = values - smoothed
    return smoothed, residuals, frac


def compare_detrending_methods(annual_means_series, loess_frac=0.3,
                                poly_degree=2, recent_n=5):
    """
    Run all three detrending methods on an annual means Series
    (index=year, values=temperature), and report:
      - residual std for each method
      - whether the last `recent_n` years' residuals are unusual
        (in residual-sigma units) under EACH method

    This is the actual test you care about: does "recent years are
    anomalous" survive regardless of which reasonable method you used?

    Returns a dict with full results for plotting/inspection.
    """
    years  = annual_means_series.index.values.astype(float)
    values = annual_means_series.values.astype(float)

    results = {}

    # --- Linear ---
    fit_lin, resid_lin, slope = detrend_linear(years, values)
    sigma_lin = resid_lin.std(ddof=1)
    results['linear'] = {
        'fitted': fit_lin, 'residuals': resid_lin, 'sigma': sigma_lin,
        'slope_per_decade': slope * 10,
    }

    # --- Polynomial ---
    fit_poly, resid_poly, accel = detrend_polynomial(years, values, degree=poly_degree)
    sigma_poly = resid_poly.std(ddof=1)
    results['polynomial'] = {
        'fitted': fit_poly, 'residuals': resid_poly, 'sigma': sigma_poly,
        'acceleration_per_year2': accel, 'degree': poly_degree,
    }

    # --- LOESS ---
    try:
        fit_loess, resid_loess, frac_used = detrend_loess(years, values, frac=loess_frac)
        sigma_loess = resid_loess.std(ddof=1)
        results['loess'] = {
            'fitted': fit_loess, 'residuals': resid_loess, 'sigma': sigma_loess,
            'frac': frac_used,
        }
    except ImportError as e:
        print(f"Skipping LOESS: {e}")
        results['loess'] = None

    # --- The actual question: do recent years survive all three? ---
    print(f"\n{'='*60}")
    print(f"Recent {recent_n} years — residual anomaly in sigma units, "
          f"by method:")
    print(f"{'='*60}")
    print(f"{'Year':<8}", end='')
    for method in ('linear', 'polynomial', 'loess'):
        if results.get(method):
            print(f"{method:>14}", end='')
    print()

    for i in range(len(years) - recent_n, len(years)):
        print(f"{int(years[i]):<8}", end='')
        for method in ('linear', 'polynomial', 'loess'):
            r = results.get(method)
            if r:
                z = r['residuals'][i] / r['sigma']
                print(f"{z:>13.2f}σ", end='')
        print()

    print(f"\nResidual sigma by method (smaller = trend explains more "
          f"of the variability):")
    for method in ('linear', 'polynomial', 'loess'):
        r = results.get(method)
        if r:
            print(f"  {method:<12}: sigma = {r['sigma']:.4f} C")

    results['years']  = years
    results['values'] = values
    return results


def plot_comparison(results, ds_name='T2', recent_n=5):
    """
    Two-panel plot: top = data + all three fits overlaid,
    bottom = residuals for all three methods, recent years highlighted.
    """
    years  = results['years']
    values = results['values']

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 9), sharex=True)

    ax1.plot(years, values, 'k.', ms=4, alpha=0.5, label='annual mean')
    ax1.plot(years, results['linear']['fitted'], 'b-', lw=2,
             label=f"linear ({results['linear']['slope_per_decade']:.3f} °C/decade)")
    ax1.plot(years, results['polynomial']['fitted'], 'g-', lw=2,
             label=f"polynomial deg={results['polynomial']['degree']}")
    if results.get('loess'):
        ax1.plot(years, results['loess']['fitted'], 'r-', lw=2,
                 label=f"LOESS (frac={results['loess']['frac']})")
    ax1.set_ylabel('T (°C)')
    ax1.set_title(f'{ds_name}: three detrending methods compared')
    ax1.legend()

    ax2.axhline(0, color='gray', lw=0.8)
    ax2.plot(years, results['linear']['residuals'], 'b-', lw=1, alpha=0.7, label='linear residual')
    ax2.plot(years, results['polynomial']['residuals'], 'g-', lw=1, alpha=0.7, label='poly residual')
    if results.get('loess'):
        ax2.plot(years, results['loess']['residuals'], 'r-', lw=1, alpha=0.7, label='LOESS residual')

    # Highlight recent years
    ax2.axvspan(years[-recent_n], years[-1], color='yellow', alpha=0.2,
               label=f'last {recent_n} years')

    ax2.set_ylabel('Residual (°C)')
    ax2.set_xlabel('Year')
    ax2.set_title('Residuals — do recent years stand out under ALL methods?')
    ax2.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(f'{ds_name}_detrend_comparison.png', dpi=150, bbox_inches='tight')
    print(f"\nSaved {ds_name}_detrend_comparison.png")
    return fig


if __name__ == '__main__':
    # Standalone smoke test with synthetic data resembling your T2 record:
    # flat-ish early decades, accelerating warming at the end.
    np.random.seed(42)
    years = np.arange(1940, 2027)
    true_trend = 0.00003 * (years - 1940)**2.2  # mild acceleration
    noise = np.random.normal(0, 0.08, len(years))
    values = 13.7 + true_trend + noise

    import pandas as pd
    series = pd.Series(values, index=years)

    results = compare_detrending_methods(series, recent_n=5)
    plot_comparison(results, ds_name='SYNTHETIC_TEST', recent_n=5)
