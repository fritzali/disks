"""
Height averaged model of the disk waves, compared with the runs. Start in the main directory:

    python u6.0/model.py

Every ring of the disk has a surface density, radial and orbital velocity, height, vertical velocity and
radiation energy. It is heated by friction, cools by radiation and is fed by the gas source. The model only
uses the inputs of a run (viscosity, height for the viscosity, gas source, opacity), nothing from its outputs.
The cooling 2 sqrt(3) c P / (kappa S H) is that of an evenly heated layer held up by radiation. Pressure acts
less on rings that are narrower than the height, (1 - H^2 d^2/dr^2) P' = P, which is an estimate.

Random kicks to the radial velocity inside of R_KICK stand for motions that the average leaves out. Their
strength KICK is not predicted, the unexplained forces in the runs give 0.02 to 0.05 at r = 8 to 12.

Weak waves with frequency w and wave number k follow w^2 = kappa^2 + c^2 k^2. Their energy grows with the rate
nu k^2 (2 q Omega^2 / w^2 - 4/3 - kappa^2 / w^2), q = 1/2 + r / (r - 2), so only between w = kappa and
w = Omega (1.5 (r + 2) / (r - 2))^(1/2).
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

N, R_IN, R_OUT = 220, 4.5, 60.0                 # cells and edges
KICK, R_KICK, KNOTS, T_KICK = 0.03, 13.0, 100, 10.0   # kicks in sound speeds, random values over ln(r), time between them
T_START, T_MEAN, T_END = 3e3, 4e3, 8e3          # start of the kicks, start and end of the comparison
SEEDS = (1, 2, 3)
SHOWN = ('v1.6', 'u6.0', 'u5.2')
ALPHA = {'v1.5': 0.5, 'v1.6': 0.1, 'v1.7': 0.5, 'u6.0': 0.5, 'u5.2': 0.1, 'u2.2': 0.5}
THICK = ('v1.5', 'v1.6')                        # viscosity for the height 0.1 r, not for the actual one
MDOTS, TIN, TOUT, HFAC, RING1, RING2 = 1.27e-2, 0.131, 1.15, 0.55, 33.0, 45.0   # as in pluto.ini
KAPPA = 0.34 * 5.8e-10 * 1.4766e13              # electron scattering

omega = lambda r: 1.0 / (np.sqrt(r) * (r - 2.0))
shear = lambda r: omega(r) * (0.5 / r + 1.0 / (r - 2.0))


def library():
    out = Path(tempfile.mkdtemp()) / 'model.so'
    subprocess.run(['gcc', '-O3', '-shared', '-fPIC', '-o', out, HERE / 'model.c', '-lm'], check=True)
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
    def __init__(self, lib, alpha, thick=False, supply=1.0):
        ratio = (R_OUT / R_IN)**(1.0 / N)
        self.re, self.lib, self.t = R_IN * ratio**np.arange(-2.0, N + 3.0), lib, 0.0
        self.r = r = 0.5 * (self.re[1:] + self.re[:-1])
        table, near = steady(alpha, thick, supply), np.maximum(r, 6.0)
        S, flow, h = (np.interp(near, table[0], x) for x in table[1:4])
        self.h = h = h * r / near
        self.nu = 2.0 / 3.0 * alpha * (0.01 * np.sqrt(r) if thick else h**2 * omega(r))
        cs, fall = h * omega(r), 1.0 / (r - 2.0) - 0.25 - 0.5 * 13.5 * (1.0 / r**2 - 1.0 / 36.0)
        U = np.where(r < 6.0, -np.sqrt(np.maximum(2.0 * fall, 0.0) + cs**2), flow / (2.0 * np.pi * r * S))
        S = np.where(r < 6.0, table[4] / (2.0 * np.pi * r * np.abs(U)), S)
        V = np.sqrt(np.maximum(r / (r - 2.0)**2 + r * np.gradient(S * cs**2, r) / S, 0.1 * r / (r - 2.0)**2))
        V = np.where(r < 6.0, 13.5**0.5 / r, V)
        self.src = ring(r) * MDOTS * supply / (2.0 * np.pi * np.sum(ring(r) * r * np.diff(self.re)))
        self.S0, self.w = S.copy(), np.stack([S, U, V, h, 0.0 * r, 3.0 * S * cs**2], 1).copy()

    def run(self, T, dt, X=1.0):
        """Surface density every dt for a time T, X is the share of the friction that follows the density."""
        n, d, p = int(round(T / dt)), ctypes.c_double, lambda a: a.ctypes.data_as(ctypes.c_void_p)
        out, opt = np.empty((n, 4, N)), np.array([KAPPA, 1.0, 1.0, X, 1.0, 0.0, 1.0])
        if self.lib.evolve(N, p(self.re), p(self.r), p(self.w), p(self.nu), p(self.S0), p(self.src), p(self.h), p(opt),
                           d(self.t), d(dt), n, p(out)):
            raise SystemExit('the model failed')
        self.t += T
        return out[:, 0]

    def kicked(self, seed, kick):
        self.run(T_START, T_START)
        rng, x, out = np.random.default_rng(seed), np.log(self.r), []
        where = (self.r > 7.0) / (1.0 + np.exp((self.r - R_KICK) / 0.4))
        for _ in range(int((T_END - T_START) / T_KICK)):
            sound = np.sqrt(self.w[:, 5] / (3.0 * self.w[:, 0]))
            self.w[:, 1] += kick * sound * where * np.interp(x, np.linspace(x[0], x[-1], KNOTS), rng.standard_normal(KNOTS))
            out.append(self.run(T_KICK, T_KICK)[-1])
        return np.array(out)[int((T_MEAN - T_START) / T_KICK):]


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
    jobs = [(run.label, seed, kick) for run, _, _ in rows for seed, kick in [(0, 0.0)] + [(s, KICK) for s in SEEDS]]
    with ThreadPoolExecutor(3) as pool:
        done = list(pool.map(lambda j: Model(lib, ALPHA[j[0]], j[0] in THICK).kicked(*j[1:]), jobs))
    r, at = Model(lib, 0.5).r[2:-2], (8, 10, 12, 14, 16, 18)
    result = {j[:2]: strongest(s, T_KICK) for j, s in zip(jobs, done)}
    print('period in t_g at r =        ' + ''.join(f'{x:6d}' for x in at) + '   swing in percent')
    line = lambda name, x, y: print(f'{name:28s}' + ''.join('%6.0f' % x[i] for i in y[0]) + '   '
                                    + ''.join('%5.0f' % y[1][i] for i in y[0]))
    near = [int(np.argmin(np.abs(r - x))) for x in at]
    seen = {}
    for run, start, _ in rows:
        s = run.raw('S')[run.t >= start].astype(float)
        seen[run.label] = own.periods(run, start)[0], 100.0 * s.std(axis=0) / s.mean(axis=0)
        line(run.label, seen[run.label][0], ([run.at_radius(x) for x in at], seen[run.label][1]))
        for seed in (0,) + SEEDS:
            P, w = result[run.label, seed]
            line('  model, ' + (f'random kicks {seed}' if seed else 'no kicks'), P, (near, w))

    main.style()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(11.0, 6.0), layout='constrained')
    axs, radius = fig.subplots(2, len(SHOWN), sharex=True, sharey='row'), np.linspace(6.01, 20.0, 1400)
    for (top, low), name in zip(axs.T, SHOWN):
        run = next(run for run, _, _ in rows if run.label == name)
        top.plot(radius, own.epicyclic(radius), color='0.65', label='epicyclic')
        for ax, i in ((top, 0), (low, 1)):
            for seed in SEEDS:
                ax.plot(r, result[name, seed][i], '.', ms=2.5, color=main.COLORS[1], label='model with random kicks')
            ax.plot(r, result[name, 0][i], color=main.COLORS[3], label='model')
            ax.plot(run.r, seen[name][i], '.', ms=5, color=main.COLORS[0], label='simulation')
        top.set_title(f'Wave Period, {name}', loc='left')
        low.set_title(f'Swing of the Surface Density, {name}', loc='left')
        low.set_xlabel(r'$r\ /\ r_g$')
        low.set_xlim(6.0, 20.0)
    axs[0, 0].set_ylim(0.0, 620.0)
    axs[1, 0].set_ylim(0.0, 160.0)
    axs[0, 0].set_ylabel(r'$P\ /\ t_g$')
    axs[1, 0].set_ylabel('percent')
    own.legend(fig, axs[0, 0], ncol=4)
    fig.savefig(HERE / 'plots' / 'model.png', bbox_inches='tight', pad_inches=0.08)
