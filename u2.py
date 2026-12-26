"""Figures of the runs u2, radial resolution, see analysis.py."""
from analysis import R_ISCO, dark_start, draw_history, figure

R_MAX = 20.0                 # the waves fade further out


@figure('waves', lambda n: (2.0 + 4.0 * n, 6.5))
def plot_waves(runs, fig):
    """Surface density over its mean at the same radius, the waves are bright rings that move outwards."""
    def get(run):
        sigma = run.raw('sigma').astype(float)
        return sigma / sigma.mean(axis=0)
    draw_history(runs, fig, get, r'$\Sigma\ /\ \langle\Sigma\rangle$', R_ISCO, R_MAX,
                 vmin=0.0, vmax=3.0, cmap=dark_start('YlGnBu_r', dim=0.7))
