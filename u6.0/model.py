"""
Layered model of the disk waves, compared with the runs. Start in the main directory:

    python u6.0/model.py

The disk is cut into rings. Every ring has a surface density and a height, and LAYERS layers of equal mass with
their own radial velocity, orbital velocity and radiation energy. It is heated by friction, cools by radiation and
is fed by the gas source. The model only uses the inputs of a run (viscosity, height for the viscosity, gas source,
opacity), nothing from its outputs and no fitted numbers.

CARRIED is the share of the radiation that moves with the gas and is compressed by it. It has to be 1 in a disk that
radiation cannot leave quickly. In the runs it is 0, as PLUTO 4.4 Patch 4 never adds these terms (AddRelTerms in
rad_rhs.c), radiation is only heated by friction and diffuses there.
"""
import ctypes
import importlib.util
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import analysis as main   # noqa: E402

CELLS, LAYERS, R_IN, R_OUT = 300, 5, 5.0, 60.0    # cells along the radius, over the height, and edges
CARRIED, FLOOR = 0.0, 0.02                      # share of the radiation that moves with the gas, extra signal speed squared
T_LATE, T_END, DT = 4e3, 8e3, 5.0               # start and end of the comparison, time between outputs
SHOWN = ('v1.6', 'u6.0', 'u5.2')
ALPHA = {'v1.5': 0.5, 'v1.6': 0.1, 'v1.7': 0.5, 'u6.0': 0.5, 'u5.2': 0.1, 'u2.2': 0.5}
THICK = ('v1.5', 'v1.6')                        # viscosity for the height 0.1 r, not for the actual one
MDOTS, TIN, TOUT, HFAC, RING1, RING2 = 1.27e-2, 0.131, 1.15, 0.55, 33.0, 45.0   # as in pluto.ini
KAPPA = 0.34 * 5.8e-10 * 1.4766e13              # electron scattering

omega = lambda r: 1.0 / (np.sqrt(r) * (r - 2.0))
shear = lambda r: omega(r) * (0.5 / r + 1.0 / (r - 2.0))


def library():
    out = Path(tempfile.mkdtemp()) / 'model.so'
    subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', out, HERE / 'model.c', '-lm'], check=True)
    return ctypes.CDLL(str(out))


def load():
    """The run and the others from the analysis of u6.0."""
    spec = importlib.util.spec_from_file_location('own', HERE / 'analysis.py')
    own = importlib.util.module_from_spec(spec)
    for part in (main.REDUCERS, main.DIAGNOSTICS, main.FIGURES):
        part.clear()
    spec.loader.exec_module(own)
    run = main.Run(HERE, cache=main.CACHE_OWN)
    return own, own.together(run)


def ring(r):
    """Profile of the gas source, as RingWeight in init.c."""
    step = lambda x: (lambda y: y**3 * (10.0 - 15.0 * y + 6.0 * y * y))(np.clip(x, 0.0, 1.0))
    edge = 0.25 * (RING2 - RING1)
    return step((r - RING1) / edge) * step((RING2 - r) / edge)


def steady(alpha, thick, supply=1.0):
    """Radius, surface density, outflow, height and viscosity of the steady disk, as DiskTable in init.c."""
    r = np.exp(np.linspace(np.log(6.0), np.log(1.2 * R_OUT), 4000))
    l, s, tin, mdot = r**1.5 / (r - 2.0), np.cumsum(ring(r) * r * np.diff(r, prepend=r[0])), TIN, MDOTS * supply
    s, dl, edge = s / s[-1], np.diff(l, prepend=l[0]), np.searchsorted(r, R_OUT) - 1
    b = mdot * np.sum((s * dl)[:edge + 1])
    for first in (True, False):
        inner = (TOUT * mdot + b) / (tin + l[edge] - l[0] + TOUT)
        flow = inner - mdot * s
        g = np.maximum(tin * inner + np.cumsum(flow * dl), 1e-30)
        if first:
            h = HFAC * KAPPA * g * shear(r) / (4.0 * np.pi * r * omega(r)**2)
            last = np.nonzero(flow > 0.0)[0][-1]
            h[last + 1:] = h[last] / r[last] * r[last + 1:]
            nu = 2.0 / 3.0 * alpha * (0.01 * np.sqrt(r) if thick else h**2 * omega(r))
            tin = r[0]**2 * nu[0] * shear(r[0]) / (h[0] * omega(r[0]))
    return r, g / (2.0 * np.pi * r**3 * nu * shear(r)), -flow, h, inner


class Model:
    def __init__(self, lib, alpha, thick=False, supply=1.0, cells=CELLS, layers=LAYERS):
        ratio = (R_OUT / R_IN)**(1.0 / cells)
        self.re, self.lib, self.t, self.shape = R_IN * ratio**np.arange(-2.0, cells + 3.0), lib, 0.0, (cells, layers)
        self.r = r = 0.5 * (self.re[1:] + self.re[:-1])
        table, near = steady(alpha, thick, supply), np.maximum(r, 6.0)
        S, flow, h = (np.interp(near, table[0], x) for x in table[1:4])
        h = h * r / near
        self.nu = 2.0 / 3.0 * alpha * (0.01 * np.sqrt(r) if thick else h**2 * omega(r))
        cs, fall = h * omega(r), 1.0 / (r - 2.0) - 0.25 - 0.5 * 13.5 * (1.0 / r**2 - 1.0 / 36.0)
        U = np.where(r < 6.0, -np.sqrt(np.maximum(2.0 * fall, 0.0) + cs**2), flow / (2.0 * np.pi * r * S))
        S = np.where(r < 6.0, table[4] / (2.0 * np.pi * r * np.abs(U)), S)
        V = np.sqrt(np.maximum(r / (r - 2.0)**2 + r * np.gradient(S * cs**2, r) / S, 0.1 * r / (r - 2.0)**2))
        V = np.where(r < 6.0, 13.5**0.5 / r, V)
        self.src = ring(r) * MDOTS * supply / (2.0 * np.pi * np.sum(ring(r) * r * np.diff(self.re)))
        half, z = np.sqrt(3.0) * h, (np.arange(layers)[:, None] + 0.5) / layers
        E = 0.75 * S * half * omega(r)**2 * (1.0 - z**2)      # holds up a layer of even density
        self.S0, self.w = S.copy(), np.vstack([S, half, 0.0 * r, *[U] * layers, *[V] * layers, E]).copy()

    def run(self, T, dt=DT, carried=CARRIED, X=1.0):
        """Surface density, velocities, height, pressure every dt, X is the share of the friction following the density."""
        (cells, layers), steps = self.shape, int(round(T / dt))
        d, p = ctypes.c_double, lambda a: a.ctypes.data_as(ctypes.c_void_p)
        out, opt = np.empty((steps, 5, cells)), np.array([KAPPA, carried, FLOOR * (1.0 - carried), X])
        if self.lib.evolve(cells, layers, p(self.re), p(self.r), p(self.w), p(self.nu), p(self.S0), p(self.src), p(opt),
                           d(self.t), d(dt), steps, p(out)):
            raise SystemExit('the model failed')
        self.t += T
        return out


def strongest(s, dt):
    """Strongest period and swing at every radius, as in the analysis of u6.0."""
    d, n = s / s.mean(axis=0) - 1.0, len(s)
    x = np.arange(n) - 0.5 * (n - 1)
    d -= x[:, None] * (x @ d) / (x @ x)
    Z, f = np.abs(np.fft.rfft(d * np.hanning(n)[:, None], 8 * n, axis=0)), np.fft.rfftfreq(8 * n, dt)
    band = (f > 1.0 / 900.0) & (f < 1.0 / 60.0)
    return 1.0 / f[band][np.argmax(Z[band], axis=0)], 100.0 * d.std(axis=0)


if __name__ == '__main__':
    own, rows = load()
    lib = library()
    ends = {run.label: min(run.t[-1], T_END) for run, _, _ in rows}

    def predict(name, carried):
        model = Model(lib, ALPHA[name], name in THICK)
        out = model.run(ends[name], carried=carried)[:, 0]
        return strongest(out[int((T_LATE if ends[name] == T_END else start[name]) / DT):], DT)

    start = {run.label: begin for run, begin, _ in rows}
    jobs = [(run.label, carried) for run, _, _ in rows for carried in (CARRIED, 1.0)]
    with ThreadPoolExecutor(3) as pool:
        result = dict(zip(jobs, pool.map(lambda j: predict(*j), jobs)))
    r, at, seen = Model(lib, 0.5).r[2:-2], (8, 10, 12, 14, 16, 18), {}
    print('period in t_g at r =        ' + ''.join(f'{x:6d}' for x in at) + '   swing in percent')
    line = lambda name, x, y, where: print(f'{name:28s}' + ''.join('%6.0f' % x[i] for i in where) + '   '
                                           + ''.join('%5.0f' % y[i] for i in where))
    near = [int(np.argmin(np.abs(r - x))) for x in at]
    for run, begin, _ in rows:
        s = run.raw('S')[run.t >= begin].astype(float)
        seen[run.label] = own.periods(run, begin)[0], 100.0 * s.std(axis=0) / s.mean(axis=0)
        line(run.label, *seen[run.label], [run.at_radius(x) for x in at])
        line('  model', *result[run.label, CARRIED], near)
        line('  model, radiation carried', *result[run.label, 1.0], near)

    main.style()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(11.0, 6.0), layout='constrained')
    axs, radius = fig.subplots(2, len(SHOWN), sharex=True, sharey='row'), np.linspace(6.01, own.R_PLOT[1], 1400)
    for (top, low), name in zip(axs.T, SHOWN):
        run = next(run for run, _, _ in rows if run.label == name)
        top.plot(radius, own.epicyclic(radius), color='k', label='epicyclic')
        for carried, color, label in ((CARRIED, main.COLORS[1], 'model as in the runs'),
                                      (1.0, main.COLORS[2], 'model with moving radiation')):
            period, swing = result[name, carried]
            top.plot(r, np.where(swing < own.SWING_MIN, np.nan, period), color=color, label=label)   # as for the runs
            low.plot(r, swing, color=color)
        for ax, y in zip((top, low), seen[name]):
            ax.plot(run.r, y, '.', ms=4, color=main.COLORS[0], label='simulation')
        top.set_title(f'Wave Period in {name}', loc='left')
        low.set_title(f'Surface Density Swing in {name}', loc='left')
    axs[0, 0].set_ylim(0.0, 620.0)
    axs[1, 0].set_ylim(0.0, 180.0)
    axs[0, 0].set_ylabel(r'$P\ /\ t_g$')
    axs[1, 0].set_ylabel('percent')
    own.radii(axs[1])
    main.round_ticks(fig)
    own.legend(fig, axs[0, 0], ncol=4)
    fig.savefig(HERE / 'plots' / 'model.png', bbox_inches='tight', pad_inches=0.08)
