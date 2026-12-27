"""
Origin of the disk waves, used by the main analysis.py in place of its own entries, see there.

The motion of the disk is integrated over its height. A gas ring that is pushed out of its orbit swings back
and forth with the epicyclic period, and the energy of this motion is S (u^2 + f v^2) / 2 with the deviations
u and v of the radial and orbital velocity from their means, f = 4 Omega^2 / kappa^2. Every force adds to it or
takes from it, given in percent of this energy per epicyclic period.
"""
from functools import lru_cache

import numpy as np

from analysis import (COLORS, REDUCERS, Missing, Run, data_rows, diagnostic, figure, limits, panel, reduce_disk,
                      reduce_mass, reduce_radiation, reducer, setup_rows, steady_rows)

R_RINGS = (8.0, 10.0, 12.0, 15.0)
R_ZONES = ((8.0, 9.5), (9.5, 12.0), (12.0, 16.0), (16.0, 20.0))
R_PLOT = (6.0, 20.0)
R_POWER = np.geomspace(7.0, 20.0, 19)   # rings of the energy supply, factor f is too large further in
WIDTH = 0.06                 # half width of the rings, relative to their radius
SPAN, STEP = 400.0, 100.0    # sliding windows for the growth, in t_g
T_GROWTH = 3e3               # end of the growth
SWING_MIN = 1.0              # smallest swing with a period, in percent
GROWTH = (3.0, 0.01)         # growth is measured from 3 times the lowest to a hundredth of the highest energy
OTHERS = (('v1.5', 4e4), ('v1.6', 4e4), ('v1.7', 4e4), ('u5.2', 5e3), ('u2.2', 2.5e3))   # start of their late part

# part of the orbital friction that follows the density, the rest of it, radial friction, pressure, missing part
SOURCES = (('density friction', 'drive'), ('other orbital friction', 'shear'), ('radial friction', 'damp'),
           ('pressure', 'press'), ('unexplained', 'rest'))

epicyclic = lambda r: 2.0 * np.pi * np.sqrt(r * (r - 2.0)**3 / np.maximum(r - 6.0, 1e-3))
orbital = lambda r: 2.0 * np.pi * np.sqrt(r) * (r - 2.0)

for func in (reduce_mass, reduce_radiation, reduce_disk):
    reducer(func)
for title, func in (('Setup', setup_rows), ('Data', data_rows), ('Steady State', steady_rows)):
    diagnostic(title)(func)


@reducer
def reduce_motion(F, run):
    """Mass, velocities, forces and friction of the disk gas, integrated over the height."""
    r, th, d = run.r[:, None], run.th, lambda x: np.gradient(x, run.r, axis=0)
    q, h = np.clip(F['tr1'], 0.0, 1.0), run.hemi * r * run.dth
    add = lambda x: np.sum(x * h, axis=1)
    rho, vr, vt, vp, mu = F['rho'] * q, F['vx1'], F['vx2'], F['vx3'], F['nu']
    P = F['prs'] + F['enr'] / 3.0
    S = np.maximum(add(rho), 1e-30)
    U, V = add(rho * vr) / S, add(rho * vp) / S

    div = d(vr * r**2) / r**2 + np.gradient(vt * np.sin(th), th, axis=1) / (r * np.sin(th))
    strain = d(vr), (np.gradient(vt, th, axis=1) + vr) / r, (vr + vt * run.cot) / r
    rr, tt, pp = (2.0 * mu * (x - div / 3.0) for x in strain)
    extra = lambda a, b, A, B: add(rho * a * b) - S * A * B
    return dict(S=S, U=U, V=V, P=add(P * q), push=add(-d(P) * q), drag=add(d(r**2 * rr) / r**2 - (tt + pp) / r),
                torque=add(mu * (d(vp) - vp / r)), mu=add(mu), extra_r=extra(vr, vr, U, U), extra_p=extra(vr, vp, U, V),
                pull=add(rho * ((vp**2 + vt**2) / r - 1.0 / (r - 2.0)**2)))


# ------------------------------------------------------------------ energy of the waves

@lru_cache(maxsize=None)
def motion(run):
    """Forces on the disk gas over time, and what is missing to explain its acceleration."""
    names = 'S', 'U', 'V', 'P', 'push', 'drag', 'torque', 'mu', 'extra_r', 'extra_p', 'pull'
    X = {k: run.raw(k).astype(float) for k in names}
    r, d = run.r, lambda x: np.gradient(x, run.r, axis=-1)
    change = lambda x: np.gradient(x, run.t, axis=0)
    S, U, V = X['S'], X['U'], X['V']
    X['rest_r'] = S * (change(U) + U * d(U)) + d(r * X['extra_r']) / r - X['pull'] - X['push'] - X['drag']
    X['rest_p'] = S * (change(V) + U * d(r * V) / r) + d(r**2 * X['extra_p']) / r**2 - d(r**2 * X['torque']) / r**2
    return X


def balance(run, t0, t1):
    """Wave energy per area, the power of every source and the outward energy flux at all radii."""
    k, r, X = (run.t >= t0) & (run.t <= t1), run.r, motion(run)
    if k.sum() < 16:
        raise Missing('too few outputs')
    x = {key: val[k] for key, val in X.items()}
    mean, torque = lambda a: a.mean(axis=0), lambda a: np.gradient(r**2 * a, r, axis=-1) / r**2
    S = np.maximum(mean(x['S']), 1e-30)
    u, v = x['U'] - mean(x['S'] * x['U']) / S, x['V'] - mean(x['S'] * x['V']) / S
    f = 4.0 * (r - 2.0) / np.maximum(r - 6.0, 1e-3)
    mu = np.maximum(mean(x['mu']), 1e-30)
    shear = mean(x['torque']) / mu
    dense = (x['mu'] - mu) * shear
    return dict(energy=0.5 * mean(x['S'] * (u**2 + f * v**2)), drive=mean(f * v * torque(dense)),
                shear=mean(f * v * torque(x['torque'] - dense)), damp=mean(u * x['drag']), press=mean(u * x['push']),
                rest=mean(u * x['rest_r'] + f * v * x['rest_p']), flux=mean(u * (x['P'] - mean(x['P']))))


def rate(run, B, key, lo, hi):
    """Power of one source in a ring, in percent of the wave energy per epicyclic period."""
    k = (run.r >= lo) & (run.r < hi)
    w = run.r[k] * np.diff(run.re)[k]
    return 100.0 * epicyclic(run.r[k]).mean() * np.sum(B[key][k] * w) / np.sum(B['energy'][k] * w)


def supply(run, start, key):
    """Power of one source against radius after a start time, without rings where the waves are too weak."""
    B, P, pairs = balance(run, start, run.t[-1]), periods(run, start)[0], list(zip(R_POWER, R_POWER[1:]))
    seen = [np.isfinite(P[(run.r >= lo) & (run.r < hi)]).any() for lo, hi in pairs]
    return (np.sqrt(R_POWER[1:] * R_POWER[:-1]),
            np.array([rate(run, B, key, *pair) if ok else np.nan for pair, ok in zip(pairs, seen)]))


@lru_cache(maxsize=None)
def growth(run, r0):
    """Wave energy in a ring over time, its growth and what the forces supply, both per epicyclic period."""
    lo, hi = r0 * (1.0 - WIDTH), r0 * (1.0 + WIDTH)
    k = (run.r >= lo) & (run.r < hi)
    w, start = run.r[k] * np.diff(run.re)[k], np.arange(run.t[0], min(run.t[-1], 5e3) - SPAN + 1e-6, STEP)
    E, power = [], []
    for t0 in start:
        B = balance(run, t0, t0 + SPAN)
        E.append(np.sum(B['energy'][k] * w) / w.sum())
        power.append(sum(rate(run, B, key, lo, hi) for _, key in SOURCES[:-1]))
    E = np.array(E)
    return start + 0.5 * SPAN, E, 100.0 * epicyclic(r0) * np.gradient(np.log(E), STEP), np.array(power)


def growing(run, r0):
    """Part of the growth where the waves are above the first disturbance and still weak."""
    E = growth(run, r0)[1]
    first = int(np.argmin(E[:max(int(np.argmax(E)), 1)]))
    k = (np.arange(E.size) > first) & (E > GROWTH[0] * E[first]) & (np.maximum.accumulate(E) < GROWTH[1] * E.max())
    if k.sum() < 2:
        raise Missing('no growth of weak waves')
    return k


# ------------------------------------------------------------------ periods and direction

@lru_cache(maxsize=None)
def periods(run, start):
    """Strongest period at every radius, and the outward speed of the waves except where the period jumps."""
    k = run.t >= start
    s, dt = run.raw('sigma')[k].astype(float), np.median(np.diff(run.t[k]))
    d, n = s / np.maximum(s.mean(axis=0), 1e-30) - 1.0, k.sum()
    if n < 64:
        raise Missing('too few outputs')
    x = np.arange(n) - 0.5 * (n - 1)
    d = d - x[:, None] * (x @ d) / (x @ x) - d.mean(axis=0)
    Z, f = np.fft.rfft(d * np.hanning(n)[:, None], 8 * n, axis=0), np.fft.rfftfreq(8 * n, dt)
    band = (f > 1.0 / 900.0) & (f < 1.0 / 60.0)
    top = np.nonzero(band)[0][np.argmax(np.abs(Z[band])**2, axis=0)]
    speed, near = np.full(run.r.size, np.nan), max(int(0.5 / (dt * n * (f[1] - f[0]))), 1)
    for i in range(1, run.r.size - 1):
        part = slice(max(top[i] - near, 1), top[i] + near + 1)
        turn = np.angle(np.sum(np.conj(Z[part, i + 1]) * Z[part, i - 1]))
        if turn != 0.0:
            speed[i] = 2.0 * np.pi * f[top[i]] * (run.r[i + 1] - run.r[i - 1]) / turn
    P, weak = 1.0 / f[top], 100.0 * d.std(axis=0) < SWING_MIN
    jump = np.abs(np.diff(np.log(P), prepend=np.nan, append=np.nan)) > 0.2
    return np.where(weak, np.nan, P), np.where(weak | jump[1:] | jump[:-1], np.nan, speed)


@lru_cache(maxsize=None)
def other(run, name, start):
    """Late part of a run next to this one, its series are kept in the directory of this one."""
    kept = REDUCERS[:]
    REDUCERS[:] = [reduce_mass, reduce_motion]
    try:
        late = Run(run.path.resolve().parent / name, cache=run.path.resolve() / f'analysis_series_{name}.npz')
        k = late.t >= start
        late.outs, late.stamp, late.t = late.outs[k], late.stamp[k], late.t[k]
        late.raw('S')
    except SystemExit as err:
        raise Missing(str(err))
    finally:
        REDUCERS[:] = kept
    return late


def together(run):
    """This run and the others that are there, with the start of their late part and a fixed color."""
    rows = [(run, run.window[0], COLORS[0])]
    for (name, start), color in zip(OTHERS, (*COLORS[1:5], 'teal')):
        try:
            rows.append((other(run, name, start), start, color))
        except Missing:
            pass
    return rows


@diagnostic('Waves')
def wave_rows(run):
    P, speed = periods(run, run.window[0])
    for r0 in R_RINGS:
        yield f'period at {r0:g}', P[run.at_radius(r0)], None, 't_g'
    for r0 in R_RINGS:
        yield f'period / epicyclic period at {r0:g}', P[run.at_radius(r0)] / epicyclic(r0), None, ''
    for lo, hi in R_ZONES:
        yield f'speed, {lo:g} to {hi:g}', np.nanmedian(speed[(run.r >= lo) & (run.r < hi)]), None, 'c'


@diagnostic('Growth')
def growth_rows(run):
    """Growth of the wave energy against the power of friction and pressure at the same time."""
    for r0 in R_RINGS:
        t, _, measured, power = growth(run, r0)
        try:
            k = growing(run, r0)
        except Missing as err:
            yield f'time of growth at {r0:g}', err, None, ''
            continue
        yield f'time of growth at {r0:g}', f'{t[k][0]:.0f} to {t[k][-1]:.0f}', None, 't_g'
        yield f'measured at {r0:g}', measured[k].mean(), None, 'percent per period'
        yield f'supplied by the forces at {r0:g}', power[k].mean(), None, 'percent per period'


@diagnostic('Energy Supply')
def supply_rows(run):
    B = balance(run, run.window[0], run.t[-1])
    for lo, hi in R_ZONES:
        for name, key in SOURCES:
            yield f'{name}, {lo:g} to {hi:g}', rate(run, B, key, lo, hi), None, 'percent per period'


@diagnostic('Density Friction in Other Runs')
def other_rows(run):
    for one, start, _ in together(run)[1:]:
        B = balance(one, start, one.t[-1])
        for lo, hi in R_ZONES:
            yield f'{one.label}, {lo:g} to {hi:g}', rate(one, B, 'drive', lo, hi), None, 'percent per period'


# ------------------------------------------------------------------ plots

def radii(axs):
    for ax in axs:
        ax.set_xlim(*R_PLOT)
        ax.set_xlabel(r'$r\ /\ r_g$')


def zero(ax):
    ax.axhline(0.0, color='k', lw=0.8, alpha=0.4, zorder=0)


def legend(fig, *axs, **kw):
    """One legend above all panels, every entry once."""
    entries = {name: line for ax in axs for line, name in zip(*ax.get_legend_handles_labels())}
    fig.legend(entries.values(), entries.keys(), loc='outside upper center', **kw)


@figure('periods', lambda n: (10.0, 5.0))
def plot_periods(runs, fig):
    """Period of the waves against the epicyclic and the orbital period, here and in other runs."""
    axs, r = fig.subplots(1, 2, sharey=True), np.linspace(6.01, R_PLOT[1], 1400)
    for ax, title in zip(axs, ('Wave Period', 'Wave Period in Other Runs')):
        ax.plot(r, epicyclic(r), color='k', label='epicyclic')
        ax.plot(r, orbital(r), color='0.65', label='orbital')
        ax.set_title(title, loc='left')
        ax.set_ylim(0.0, 620.0)
    for i, (run, start, color) in enumerate(together(runs[0])):
        axs[min(i, 1)].plot(run.r, periods(run, start)[0], '.', ms=4, color=color, label=run.label)
    axs[0].set_ylabel(r'$P\ /\ t_g$')
    radii(axs)
    legend(fig, *axs, ncol=4)


@figure('growth', lambda n: (11.0, 5.5))
def plot_growth(runs, fig):
    """Wave energy over time, and its growth against the power of friction and pressure."""
    axs, (run,) = fig.subplots(2, len(R_RINGS), sharex=True, sharey='row'), runs
    shown = []
    for (a, b), r0 in zip(axs.T, R_RINGS):
        t, E, measured, power = (x[growth(run, r0)[0] <= T_GROWTH] for x in growth(run, r0))
        a.plot(t, E, color=COLORS[0])
        a.set_title(f'Wave Energy at {r0:g} $r_g$', loc='left')
        b.plot(t, measured, color=COLORS[0], label='measured')
        b.plot(t, power, color=COLORS[1], label='supplied by the forces')
        b.set_title(f'Growth at {r0:g} $r_g$', loc='left')
        zero(b)
        b.set_xlabel(r'$t\ /\ t_g$')
        b.set_xlim(run.t[0], T_GROWTH)
        b.set_xticks(np.arange(run.t[0], T_GROWTH + 1.0, 1000.0))
        shown.append((E, measured, power))
    E, *rates = zip(*shown)
    limits(axs[0, 0], E, log=True)
    low, high = np.min(rates), np.max(rates)
    axs[1, 0].set_ylim(low - 0.08 * (high - low), high + 0.08 * (high - low))
    axs[0, 0].set_ylabel(r'$E\ /\ \rho_0 c^2 r_g$')
    axs[1, 0].set_ylabel('percent per period')
    legend(fig, axs[1, 0], ncol=2)


@figure('energy', lambda n: (10.0, 7.5))
def plot_energy(runs, fig):
    """What feeds the waves and what takes energy from them, and where their energy goes."""
    (run,), grid = runs, fig.add_gridspec(2, 2, height_ratios=[1.4, 1.0])
    top, low = fig.add_subplot(grid[0, :]), [fig.add_subplot(grid[1, k]) for k in (0, 1)]
    start, curves = run.window[0], []
    for (name, key), color in zip(SOURCES, COLORS):
        x, y = supply(run, start, key)
        top.plot(x, y, color=color, label=name)
        curves.append(y)
    top.plot(x, np.sum(curves, axis=0), color='k', label='sum')
    zero(top)
    limits(top, curves, zero=True)
    top.set_title('Energy Supply', loc='left')
    top.set_ylabel('percent per period')

    k = (run.r >= R_POWER[0]) & (run.r <= R_POWER[-1])
    flux, speed = 1e6 * 2.0 * np.pi * run.r * balance(run, start, run.t[-1])['flux'], 1e3 * periods(run, start)[1]
    panel(low[0], runs, lambda run: (run.r[k], flux[k]), 'Outward Energy Flux', r'$10^{-6}\ \rho_0 c^3 r_g^2$', zero=True)
    panel(low[1], runs, lambda run: (run.r[k], speed[k]), 'Wave Speed', r'$10^{-3}\ c$', zero=True)
    radii([top, *low])
    legend(fig, top, ncol=3)


@figure('friction', lambda n: (8.0, 5.0))
def plot_friction(runs, fig):
    """Friction that follows the density, the main source of energy, here and in other runs."""
    ax, curves = fig.subplots(), []
    for run, start, color in together(runs[0]):
        x, y = supply(run, start, 'drive')
        ax.plot(x, y, color=color, label=run.label)
        curves.append(y)
    zero(ax)
    limits(ax, curves, zero=True)
    ax.set_title('Energy Supply by Density Friction', loc='left')
    ax.set_ylabel('percent per period')
    radii([ax])
    legend(fig, ax, ncol=6)
