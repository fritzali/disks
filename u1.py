"""Figures of the runs u1, thermal collapse, see analysis.py."""
import numpy as np

from analysis import R_ISCO, draw_history, figure


@figure('height', lambda n: (2.0 + 4.0 * n, 5.0))
def plot_height(runs, fig):
    """Disk height over radius and time, a collapsed disk is dark."""
    top = max(np.percentile(run.raw('hr')[:, run.r >= R_ISCO], 99) for run in runs)
    draw_history(runs, fig, lambda run: run.raw('hr'), r'$H/R$', R_ISCO, max(run.re[-1] for run in runs),
                 vmin=0.0, vmax=top, cmap='viridis')
