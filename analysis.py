#!/usr/bin/env python3
"""
Analysis of one or several PLUTO disk runs, see README.md.

    python analysis.py RUN               summary.txt and plots/ in the run directory
    python analysis.py RUN_A RUN_B       side by side, in comparison/RUN_A_RUN_B next to the runs
    python analysis.py RUN --print       only print, nothing is written
    python analysis.py --all             every run next to this file on its own
    python analysis.py --pairs           every combination of two runs of a family side by side
    python analysis.py --steps           every run side by side with the next one of its family

A family are all runs with the same name before the dot, such as v1 or u2, and its name stands for all of
them. --all, --pairs and --steps can be combined, and runs or families after them restrict them to these.
Runs of different families are only compared if they are given without these options.

To extend it, add one function with a decorator:

    @reducer       frame -> dict of scalars or radial profiles, stored as time series
    @diagnostic    run -> rows (name, value, error, unit) of the summary
    @figure        runs -> one image, drawn with the helpers below

Data that a run does not have raises Missing, which only affects that entry. Figures that only make sense
for some runs have a condition, such as both hemispheres or marked rings, and are drawn if at least one of
the runs meets it.

Flat runs cover the full circle and only hold sums over the height of the disk. They are known by their polar
grid and have own reducers, marked with flat=True. Only figures with flat=True are drawn if one of them is there.

A run directory with its own analysis.py is analysed by that file instead when the run is given alone. It uses
the same decorators and can import everything from this file. Comparisons always use this file.
"""
import argparse
import hashlib
import importlib.util
import inspect
import os
import re
import sys
import textwrap
from contextlib import contextmanager
from functools import cached_property
from itertools import combinations
from pathlib import Path

import numpy as np

# ------------------------------------------------------------------ settings

DT_UNIFORM = 50.0            # bins of the uniform time series, in t_g
W_WINDOW = 2500.0            # sliding window of the relaxation test
BLOCK = 1000.0               # blocks for standard errors
REF_FRAC = 0.2               # reference interval at the end of the run
Z_CRIT = 2.0
TOL_RELAX = 0.02             # used where the strict test fails on noise
TOL_EQ = 0.2                 # tolerance of the inflow equilibrium
DISK_MIN = 0.5               # tracer above which gas counts as disk
R_TABLE = (10.0, 15.0, 20.0)
R_ANGLE = (5.0, 10.0, 20.0)   # radii of the angular profiles
R_WAVE = (4.0, 25.0)
R_LUM = 30.0                 # outer edge of the first versions, luminosity of larger domains is also taken here
R_PHASE = (7.0, 15.0)
R_RINGS = (8.0, 10.0, 15.0)   # radii for the evolution of the waves
R_HALVES = ((6.5, 8.0), (8.0, 10.0), (12.0, 16.0))   # rings for the comparison of the hemispheres
R_MIX = (12.0, 16.0)         # ring for the mixing of the hemispheres over time, a change needs --rebuild
R_FLOW = ((12.0, 16.0), (16.0, 20.0), (20.0, 25.0))   # rings for the overturning, waves hide it further in
T_FLOW = 400.0               # time span of its means, about two periods of the waves
R_PROFILE = 5.0              # inner edge of the radial profiles, there is only falling gas further in
W_PROFILE = 0.1              # width of their running mean relative to the radius
R_FIELD = (6.5, 40.0)        # part of the disk in the map of the growing field
T_FIELD = 200.0              # time span of its means, about one period of the waves
BEFORE = 500.0               # time shown before the field is there
FIELD_MIN = 1e-2             # magnetic over total pressure below which the maps of the field are linear
N_LINES = 16                 # field lines through the plane within R_FIELD
T_RINGS = 1e4                # longest time in the map of the rings
RING_MIN = 0.2               # lowest rise of a ring above its surroundings, relative to the mean density
WELCH_TSEG = 2500.0
WELCH_SEG = 6
PEAK_MIN = 5.0               # peak over background for a period to count
N_MAPS = 50                  # frames in the mean maps
N_LAYERS = 200               # cells over the height in the maps of flat runs, finer towards the plane
R_EDGE = (6.0, 7.5)          # ring whose mass gives the heaviest and lightest side of a flat run
W_SIDE = 30.0                # width of these sides in degrees
R_SIDES = 12.0               # outer edge of their figure
R_ABOVE = 15.0               # outer edge of the view from above
N_JUMP = 3                   # cells next to the passive zone with a wrong temperature, see continued()
ARMS = 20                    # most arms around the circle that are followed, a change needs --rebuild
R_ARMS = ((6.5, 8.0), (8.0, 10.0), (10.0, 14.0))   # rings for their growth over time
T_ARMS = 200.0               # time span of its means, about one period of the waves
R_ISCO = 6.0
GAMMA = 5.0 / 3.0
CACHE = 'analysis_series.npz'
CACHE_OWN = 'analysis_series_own.npz'   # for runs with their own analysis.py

G, C, AMU, KB = 6.6726e-8, 2.99792458e10, 1.66053886e-24, 1.3806505e-16
SIGMA, MSUN, YEAR, DAY = 5.67051e-5, 1.989e33, 3.15576e7, 86400.0

BUDGET = ('M_in', 'M_out', 'R_in', 'R_out', 'M_dfloor', 'E_dfloor', 'E_tfloor', 'Q_visc', 'Q_rad', 'T_in', 'M_src')
BUDGET_MIN = 9               # terms of the first versions, without T_in
BUDGET_FLAT = ('M_in', 'M_out', 'M_dfloor', 'M_src', 'E_tfloor', 'R_out', 'L_out')   # R_out from both surfaces

REDUCERS, DIAGNOSTICS, FIGURES = [], [], []


class Missing(Exception):
    """Data or conditions for a result are not there, the text gives the reason."""


def reducer(func=None, flat=False):
    def add(func):
        func.flat = flat
        REDUCERS.append(func)
        return func
    return add(func) if func else add


def diagnostic(title):
    def add(func):
        DIAGNOSTICS.append((title, func))
        return func
    return add


def figure(name, size, only=lambda run: True, legend=True, flat=False):
    def add(func):
        FIGURES.append((name, size, only, legend, flat, func))
        return func
    return add


@contextmanager
def entries(script):
    """Reducers, diagnostics and figures of another file in place of the ones here, none keeps these."""
    lists = REDUCERS, DIAGNOSTICS, FIGURES
    kept = [entry[:] for entry in lists]
    try:
        if script:
            for entry in lists:
                entry.clear()
            sys.modules.setdefault('analysis', sys.modules[__name__])
            spec = importlib.util.spec_from_file_location('own_analysis', script)
            spec.loader.exec_module(importlib.util.module_from_spec(spec))
        yield
    finally:
        for entry, old in zip(lists, kept):
            entry[:] = old


# ------------------------------------------------------------------ run

class Frame:
    """Variables of one output, read by name on first use, as [r, theta], or [r, phi] in flat runs."""

    def __init__(self, run, n):
        self.run, self.names, self.order = run, run.names[n], run.order[n]
        self.moving = run.moving and run.time[n] <= run.par.get('TMOVE', np.inf)
        self.file, self.data = run.path / f'data.{n:04d}.dbl', {}

    def __getitem__(self, name):
        if name not in self.data:
            if name not in self.names:
                raise Missing(f'no variable {name} in the output')
            nr, nth = self.run.shape
            nr, nth = nr + (name == 'Bx1s'), nth + (name == 'Bx2s')
            skip = sum(self.run.size(v) for v in self.names[:self.names.index(name)])
            a = np.fromfile(self.file, dtype=self.order + 'f8', count=nr * nth, offset=8 * skip)
            self.data[name] = a.reshape(nth, nr).T.astype(float)
            if name == 'enr' and self.moving:    # as seen by the gas, the outputs have the energy seen from outside
                v2 = np.minimum(self['vx1']**2 + self['vx2']**2 + self['vx3']**2, 1.0)
                self.data[name] *= 3.0 * (1.0 - v2) / (3.0 + v2)
        return self.data[name]


class Run:
    def __init__(self, path, tmax=None, steady=None, rebuild=False, save=True, cache=CACHE):
        self.cache = cache
        self.path, self.tmax, self.steady_set = Path(path), tmax, steady
        self.rebuild, self.save = rebuild, save
        self.label = self.path.resolve().name
        self.exact = False
        for name in ('pluto.ini', 'definitions.h', 'grid.out', 'dbl.out'):
            if not (self.path / name).exists():
                sys.exit(f'{path}: {name} not found, this is not a PLUTO run directory')
        self.read_setup()
        self.read_grid()
        self.read_outputs()

    def read_setup(self):
        self.ini, section = {}, ''
        for line in (self.path / 'pluto.ini').read_text().splitlines():
            s = line.split()
            if line.strip().startswith('['):
                section = line.strip().strip('[]')
            elif len(s) > 1 and not s[0].startswith('#'):
                self.ini[section, s[0]] = ' '.join(s[1:])
        self.par = {k: float(v.split()[0]) for (sec, k), v in self.ini.items() if sec == 'Parameters'}

        text = (self.path / 'definitions.h').read_text()
        self.defs = dict(re.findall(r'^#define\s+(\w+)[ \t]+(.+?)[ \t]*$', text, re.M))
        self.flat = self.defs.get('GEOMETRY') == 'POLAR'
        init = self.path / 'init.c'
        init = init.read_text(errors='replace') if init.exists() else ''

        def number(name, source, default):
            m = re.search(rf'^\s*#define\s+{name}\s+\(?\s*([0-9.eE+-]+)(?:\s*\*\s*([0-9.eE+-]+))?', source, re.M)
            return float(m[1]) * float(m[2] or 1.0) if m else default

        own = self.path / 'modifications.h'
        own = own.read_text(errors='replace') if own.exists() else ''
        self.carried = {name: f'tr{int(k or 0) + 1}' for name, k in
                        re.findall(r'^#define\s+(\w+)\s+\(?TRC\b(?:\s*\+\s*(\d+))?', own, re.M)}
        self.r_passive = number('R_PASSIVE', own, 0.0)

        self.rho0 = number('UNIT_DENSITY', text, 5.8e-10)
        self.mbh = number('BH_MASS', text, 1.0e8 * MSUN)
        X, Z = number('X_MASSFRAC', init, 0.70), number('Z_MASSFRAC', init, 0.02)
        mu = 1.0 / (2.0 * X + 0.75 * (1.0 - X - Z) + 0.5 * Z)

        self.rg = G * self.mbh / C**2
        self.tg = self.rg / C
        self.kappa_es = 0.2 * (1.0 + X)
        self.K_T = mu * AMU * C**2 / KB
        self.a_rad = 4.0 * SIGMA / C / (self.rho0 * C**2)
        ledd = 4.0 * np.pi * G * self.mbh * C / self.kappa_es
        self.to_ledd = self.rho0 * C**3 * self.rg**2 / ledd
        self.to_medd = self.to_ledd / 16.0
        self.to_msun_yr = self.rho0 * C * self.rg**2 * YEAR / MSUN

    @cached_property
    def moving(self):
        """Whether radiation moves with the gas, which needs the corrected rad_step.c. It stops at TMOVE if given."""
        file = self.path / 'rad_step.c'
        return file.exists() and 'MovingFlux' in file.read_text(errors='replace')

    def parameter(self, name):
        if name not in self.par:
            raise Missing(f'no parameter {name} in pluto.ini')
        return self.par[name]

    def variable(self, name):
        """Output name of a variable that is carried with the gas, from its name in modifications.h."""
        if name not in self.carried:
            raise Missing(f'no variable {name} in modifications.h')
        return self.carried[name]

    def read_grid(self):
        lines = [l.split() for l in (self.path / 'grid.out').read_text().splitlines()
                 if l.strip() and not l.startswith('#')]
        edges, k = [], 0
        while k < len(lines):
            n = int(lines[k][0])
            block = np.array([[float(v) for v in l[1:3]] for l in lines[k + 1:k + 1 + n]])
            edges.append(np.append(block[:, 0], block[-1, 1]))
            k += n + 1
        if len(edges) > 2 and edges[2].size > 2:
            sys.exit(f'{self.path}: three dimensional runs are not supported')

        self.re, self.the = edges[:2]
        self.r, self.th = 0.5 * (self.re[1:] + self.re[:-1]), 0.5 * (self.the[1:] + self.the[:-1])
        self.shape = (self.r.size, self.th.size)
        self.dth = np.diff(self.the)
        self.hemi = 2.0 if abs(self.the[-1] - 0.5 * np.pi) < 1e-3 else 1.0
        self.dom = self.hemi * 2.0 * np.pi * (np.cos(self.the[:-1]) - np.cos(self.the[1:]))
        self.dv = np.diff(self.re**3)[:, None] / 3.0 * self.dom
        self.cot = np.cos(self.th) / np.sin(self.th)
        if self.flat:                      # the second angle runs around the circle, both sides of the plane are alike
            self.hemi, self.dom, self.cot = 2.0, None, None
            self.dv = np.diff(self.re**2)[:, None] / 2.0 * self.dth
        if 'DFRAC' in self.par:
            self.floor = self.par['DFRAC'] * bondi_density(self.r, self.par['MDOTC'], self.par['EC'])
        else:
            self.floor = self.par.get('DFLOOR', 0.0) * (self.r / self.re[0])**self.par.get('DFSLOPE', 0.0)
        self.mid = int(np.argmin(np.abs(self.th - 0.5 * np.pi) - 1e-9 * self.th))

    def size(self, name):
        """Number of values of a variable in an output, the field on the cell faces has one more along its direction."""
        nr, nth = self.shape
        return (nr + (name.lower() == 'bx1s')) * (nth + (name.lower() == 'bx2s')) * (1 + (name.lower() == 'bx3s'))

    def read_outputs(self):
        self.names, self.order, time = {}, {}, {}
        for line in (self.path / 'dbl.out').read_text().splitlines():
            s = line.split()
            if len(s) > 6:
                n = int(s[0])
                if s[4] != 'single_file':
                    sys.exit(f'{self.path}: only single_file output is supported')
                time[n], self.names[n], self.order[n] = float(s[1]), s[6:], '<' if s[5] == 'little' else '>'

        outs, stamp, self.dropped = [], [], 0
        for n in sorted(time):
            if self.tmax is not None and time[n] > self.tmax * (1.0 + 1e-9) + 0.1:
                continue
            file = self.path / f'data.{n:04d}.dbl'
            stat = file.stat() if file.exists() else None
            if stat is None or stat.st_size < 8 * sum(self.size(v) for v in self.names[n]):
                self.dropped += 1
                continue
            if outs and time[n] <= time[outs[-1]]:
                continue
            outs.append(n)
            stamp.append(stat.st_mtime)
        if len(outs) < 2:
            sys.exit(f'{self.path}: fewer than two complete dbl files')
        self.outs, self.stamp, self.time = np.array(outs), np.array(stamp), time
        self.t = np.array([time[n] for n in outs])

    def frame(self, n):
        return Frame(self, int(n))

    def at_radius(self, r0):
        if not self.r[0] <= r0 <= self.r[-1]:
            raise Missing(f'r = {r0:g} outside of the grid')
        return int(np.argmin(np.abs(self.r - r0)))

    @cached_property
    def marker(self):
        """
        Variable that separates disk and corona. A tracer that is not advected keeps rho q in every
        cell or leaves the range from 0 to 1, which is checked in a sample of the outputs.
        """
        if self.flat:
            return None
        first, last = self.frame(self.outs[0]), self.frame(self.outs[-1])
        sample = self.outs[np.linspace(0, self.outs.size - 1, min(20, self.outs.size)).astype(int)]
        inside = lambda q: bool(np.all((q > -1e-3) & (q < 1.0 + 1e-3)))
        if 'tr1' in first.names and all(inside(self.frame(n)['tr1']) for n in sample):
            a, b = first['rho'] * first['tr1'], last['rho'] * last['tr1']
            disk = first['tr1'] > 0.5
            if disk.any() and np.median(np.abs(b[disk] / a[disk] - 1.0)) > 1e-9:
                return 'tr1'
        if 'diskfrac' in first.names:
            return 'diskfrac'
        return None

    def disk(self, F):
        if self.marker is None:
            raise Missing('no advected tracer and no classifier in the output')
        return F[self.marker] > DISK_MIN

    # -------------------------------------------------------------- series

    @cached_property
    def series(self):
        """Time series of all reducers, only new outputs or changed reducers are computed."""
        file, old = self.path / self.cache, {}
        if file.exists() and not self.rebuild:
            with np.load(file) as Z:
                old = {k: Z[k] for k in Z.files}
        known = {(int(n), float(t), float(s)): k for k, (n, t, s) in
                 enumerate(zip(old['outs'], old['t'], old['stamp']))} if old else {}
        rows = np.array([known.get(key, -1) for key in zip(self.outs.tolist(), self.t.tolist(), self.stamp.tolist())])

        out, self.reasons, todo = {}, {}, []
        for func in REDUCERS:
            if func.flat != self.flat:
                continue
            tag = hashlib.md5((inspect.getsource(func) + str(self.marker) + str(DISK_MIN)).encode()).hexdigest()
            keys = [k for k in old if k.startswith(f'{tag}:')]
            try:
                probe = func(self.frame(self.outs[-1]), self)
            except Missing as err:
                self.reasons[func.__name__] = str(err)
                continue
            for key, val in probe.items():
                kind = float if np.ndim(val) == 0 else np.float32
                out[key] = np.empty((self.outs.size,) + np.shape(val), dtype=kind)
                if keys:
                    out[key][rows >= 0] = old[f'{tag}:{key}'][rows[rows >= 0]]
            todo.append((func, tag, list(probe), np.nonzero(rows < 0)[0] if keys else np.arange(self.outs.size)))

        need = sorted(set().union(*[set(idx.tolist()) for *_, idx in todo]))
        wanted = [(func, set(idx.tolist())) for func, _, _, idx in todo]
        for count, i in enumerate(need, 1):
            F = self.frame(self.outs[i])
            for func, idx in wanted:
                if i in idx:
                    for key, val in func(F, self).items():
                        out[key][i] = val
            if count % 1000 == 0:
                print(f'{self.label}: reduced {count} of {len(need)} outputs', file=sys.stderr)

        if self.save and need and self.tmax is None:
            np.savez(file, outs=self.outs, t=self.t, stamp=self.stamp,
                     **{f'{tag}:{key}': out[key] for _, tag, keys, _ in todo for key in keys})
        return out

    def raw(self, key):
        if key not in self.series:
            raise Missing('; '.join(sorted(set(self.reasons.values()))) or f'no series {key}')
        return self.series[key]

    @cached_property
    def edges(self):
        span = self.t[-1] - self.t[0]
        dt = max(np.diff(self.t).max(), min(DT_UNIFORM, span / 100.0))
        return np.linspace(self.t[0], self.t[-1], max(int(span / dt * (1.0 + 1e-6)), 2) + 1)

    @property
    def dt(self):
        return self.edges[1] - self.edges[0]

    @property
    def tu(self):
        return 0.5 * (self.edges[1:] + self.edges[:-1])

    def binned(self, t, cumulative):
        """Mean rates between the edges from a cumulative integral, exact for any cadence."""
        k = np.clip(np.searchsorted(t, self.edges, side='right') - 1, 0, t.size - 2)
        w = np.clip((self.edges - t[k]) / (t[k + 1] - t[k]), 0.0, 1.0)
        w = w.reshape((-1,) + (1,) * (cumulative.ndim - 1))
        return np.diff(cumulative[k] * (1.0 - w) + cumulative[k + 1] * w, axis=0) / self.dt

    def uniform(self, key):
        """Time means in the bins, gaps in a series only affect the bins they fill by more than half."""
        x = np.asarray(self.raw(key), dtype=float)
        h = np.diff(self.t).reshape((-1,) + (1,) * (x.ndim - 1))
        total = lambda y: self.binned(self.t, np.concatenate([np.zeros_like(x[:1]), np.cumsum(h * y, axis=0)]))
        y = 0.5 * (x[1:] + x[:-1])
        valid = np.isfinite(y)
        if valid.all():
            return total(y)
        share = total(valid.astype(float))
        return np.where(share > 0.5, total(np.where(valid, y, 0.0)) / np.maximum(share, 0.5), np.nan)

    # -------------------------------------------------------------- budget

    @cached_property
    def budget(self):
        """Cumulative terms of budget.out for the full sphere or circle, on their own times."""
        terms = BUDGET_FLAT if self.flat else BUDGET
        least, whole = (len(terms), 1.0) if self.flat else (BUDGET_MIN, self.hemi * 2.0 * np.pi)
        file = self.path / 'budget.out'
        if not file.exists():
            raise Missing('no budget.out')
        keep, width = [], None
        for line in file.read_text().splitlines():
            try:
                row = [float(v) for v in line.split()]
            except ValueError:
                continue
            width = width or len(row)
            if len(row) != width or not least <= width - 2 <= len(terms):
                continue
            while keep and keep[-1][1] > row[0] * (1.0 + 1e-9) + 1e-9:
                keep.pop()
            keep.append(row)
        keep = np.array([row for row in keep if row[1] > row[0]])
        if keep.size == 0 or keep[0, 0] > self.t[0] + 1e-6 or keep[-1, 1] < self.t[-1] * (1.0 - 1e-6) \
                or np.any(np.abs(keep[1:, 0] - keep[:-1, 1]) > 1e-6 * keep[1:, 0]):
            raise Missing('budget.out does not cover the whole run')
        total = np.vstack([np.zeros(width - 2), np.cumsum(keep[:, 2:], axis=0)]) * whole
        return np.append(keep[0, 0], keep[:, 1]), dict(zip(terms, total.T))

    @property
    def has_budget(self):
        try:
            return self.budget is not None
        except Missing:
            return False

    def budget_rate(self, key):
        t, terms = self.budget
        if key not in terms:
            raise Missing(f'no {key} in budget.out')
        return self.binned(t, terms[key])

    def budget_sum(self, key, t0, t1):
        t, terms = self.budget
        return np.interp(t1, t, terms[key]) - np.interp(t0, t, terms[key])

    @cached_property
    def mdot(self):
        return self.budget_rate('M_in') if self.exact else -self.uniform('mdot')[:, 0]

    @cached_property
    def lum(self):
        return self.budget_rate('R_out') if self.exact else self.uniform('lum')[:, -1]

    # -------------------------------------------------------------- steady state

    def globals(self):
        out = {}
        for name, get in (('disk mass', lambda: self.uniform('M_d')), ('radiation energy', lambda: self.uniform('E_rad')),
                          ('accretion rate', lambda: self.mdot), ('luminosity', lambda: self.lum)):
            try:
                out[name] = get()
            except Missing:
                pass
        return out

    @cached_property
    def relaxation(self):
        """Relaxation time of every global quantity, nan if it is not shown, None if the run is too short."""
        return {name: relaxation_time(self.tu, X, self.dt) for name, X in self.globals().items()}

    @cached_property
    def window(self):
        """Start of the averages, whether it is a steady state, and why."""
        if self.steady_set is not None:
            if self.steady_set >= self.t[-1] - 4 * self.dt:
                sys.exit(f'{self.label}: --steady {self.steady_set:g} leaves no data, the run ends at {self.t[-1]:g}')
            return self.steady_set, None, 'start set by hand'
        last = self.tu[-max(int(round(REF_FRAC * self.tu.size)), min(4, self.tu.size))] - 0.5 * self.dt
        times = list(self.relaxation.values())
        if not times or any(v is None for v in times):
            return last, False, 'run too short to judge'
        if not np.all(np.isfinite(times)):
            late = ', '.join(k for k, v in self.relaxation.items() if not np.isfinite(v))
            return last, False, f'not relaxed: {late}'
        return max(times), True, 'all quantities relaxed'

    @property
    def waves_from(self):
        """Start of the wave analysis, the same as for the averages, but all of a restarted run."""
        return self.t[0] if self.t[0] > 0.0 else self.window[0]

    @property
    def sel(self):
        return self.tu >= self.window[0]

    def mean(self, X):
        return mean_se(np.asarray(X)[self.sel], self.dt)

    @cached_property
    def dense(self):
        """Evenly spaced outputs for the wave analysis, the fine end of them or all at the coarsest cadence."""
        idx = np.nonzero(self.t >= self.waves_from)[0]
        h = np.diff(self.t[idx])
        if h.size < 63:
            raise Missing('fewer than 64 outputs in the averaging window')
        uneven = np.nonzero(np.abs(h / np.median(h[-50:]) - 1.0) > 0.1)[0]
        fine = idx[uneven[-1] + 1:] if uneven.size else idx
        if self.t[fine[-1]] - self.t[fine[0]] < 2.0 * WELCH_TSEG and uneven.size:
            t, step = self.t[idx], h.max()
            grid = np.arange(t[-1], t[0] - 0.05 * step, -step)[::-1]
            near = np.abs(t[:, None] - grid).argmin(axis=0)
            if np.all(np.abs(t[near] - grid) < 0.05 * step):
                fine = idx[near]
        idx = fine
        if idx.size < 64:
            raise Missing('fewer than 64 evenly spaced outputs in the averaging window')
        return idx, (self.t[idx[-1]] - self.t[idx[0]]) / (idx.size - 1)

    @cached_property
    def wave(self):
        return wave_analysis(self)

    @cached_property
    def maps(self):
        """Mean density and gas temperature over the averaging window, in flat runs also around the circle."""
        outs = self.outs[self.t >= self.window[0]]
        outs = outs[np.unique(np.linspace(0, outs.size - 1, N_MAPS).astype(int))]
        if self.flat:
            z = heights(max(self.frame(n)[self.variable('THICK')].max() for n in outs))
            rho, temp = both_sides(sum(even_layer(self, self.frame(n), z) for n in outs) / outs.size)
            self.mesh = self.re[:, None], np.append(-z[:0:-1], z)
            return rho, temp
        rho = temp = 0.0
        for n in outs:
            F = self.frame(n)
            rho, temp = rho + F['rho'] / outs.size, temp + self.K_T * F['prs'] / F['rho'] / outs.size
        return rho, temp

    @cached_property
    def mesh(self):
        """Corners of the cells in the R-z plane."""
        return self.re[:, None] * np.sin(self.the), self.re[:, None] * np.cos(self.the)


# ------------------------------------------------------------------ height of flat runs

def heights(top):
    """Edges of the cells over the height, finer towards the plane."""
    return top * np.linspace(0.0, 1.0, N_LAYERS + 1)**2


def temperatures(run, F):
    """
    Temperatures of radiation and gas in the plane. The energy density of the radiation falls to zero at the
    surface, so that its pressure holds up the layer. Gas is as hot unless the run follows its pressure, then
    their ratio is taken as the same at all heights.
    """
    S, h, energy = F['rho'], F[run.variable('THICK')], 3.0 * F['prs']
    gas = run.carried.get('GASP')
    if gas:
        energy = np.maximum(energy - 1.5 * S * F[gas], 0.0)
    mean = (0.5 * energy / h / run.a_rad)**0.25
    plane = 1.5**0.25 * mean
    return plane, plane * run.K_T * F[gas] / np.maximum(mean, 1e-30) if gas else plane


def even_layer(run, F, z, cells=None):
    """
    Vertical structure that the equations of a flat run assume, even density up to a sharp surface. Mean
    density and its product with the gas temperature between the heights z, over all or some cells around
    the circle.
    """
    cells = np.arange(run.th.size) if cells is None else cells
    z, h = 0.5 * (z[1:] + z[:-1]).astype(np.float32), F[run.variable('THICK')]
    rho, temp, out = 0.5 * F['rho'] / h, temperatures(run, F)[1], 0.0
    for part in np.array_split(cells, max(cells.size // 32, 1)):
        d, T, x = (a[:, part, None].astype(np.float32) for a in (rho, temp, h))
        q = 1.0 - (z / x)**2
        d = d * (q > 0.0)
        out = out + np.array([d.sum(axis=1), (d * T * np.sqrt(np.sqrt(np.maximum(q, 0.0)))).sum(axis=1)], dtype=float)
    return out / cells.size


def filled(layer):
    """Density and temperature from even_layer, without values above the disk."""
    rho, energy = layer
    gas = rho > 0.0
    return np.where(gas, rho, np.nan), np.where(gas, energy / np.where(gas, rho, 1.0), np.nan)


def both_sides(layer):
    """The same, mirrored to the other side of the plane."""
    return [np.hstack([field[:, ::-1], field]) for field in filled(layer)]


def continued(run, F):
    """
    The same output with the gas in the passive zone of a flat run turned along its orbits. This zone is not
    simulated, the run fills it with gas in free fall that stays at its angle. Speeds and mass flow of the filling
    are kept, only the angle is added here, without the short time of the fall. It has no effect on the rest of the
    disk, as gas falls in much faster than sound. Outputs on disk stay as they are.

    The first N_JUMP cells outside have a pressure that does not fit to their neighbors, and the filling starts from
    it. Temperatures there and in the zone follow from the next cell instead, without heating or cooling on the way.
    """
    first = int(np.argmax(run.r >= run.r_passive))
    if first == 0 or np.any(F['vx1'][:first + 1] >= 0.0):
        return F
    rate, turn = -F['vx2'] / F['vx1'] / run.r[:, None], 0.0    # change of the angle with radius
    names = ['prs', *(run.carried[name] for name in ('THICK', 'GASP') if name in run.carried)]
    for i in range(first - 1, -1, -1):
        turn = turn + 0.5 * (rate[i] + rate[i + 1]) * (run.r[i + 1] - run.r[i])
        edges = run.the[:-1] + 0.5 * (turn + np.roll(turn, 1))
        edges = np.concatenate([edges + 2.0 * np.pi * k for k in range(-2, 2)])
        if np.any(np.diff(edges) <= 0.0):    # orbits that cross are left as they are
            break

        def moved(x):
            """Sums over the cells after the turn, which keeps the mass between two orbits."""
            total = np.append(0.0, np.cumsum(np.tile(x * run.dth, 4)))[:-1]
            return np.diff(np.interp(run.the, edges, total)) / run.dth
        rho = F['rho'][i].copy()
        F['rho'][i] = moved(rho)
        for name in names:
            weight = 1.0 if name == 'prs' else rho
            F[name][i] = moved(weight * F[name][i]) / (1.0 if name == 'prs' else F['rho'][i])
    clean, h = first + N_JUMP, F[run.variable('THICK')]
    if np.any(F['vx1'][first:clean + 1] >= 0.0):
        return F
    turn, wide = 0.0, np.concatenate([run.th + 2.0 * np.pi * k for k in range(-2, 2)])
    squeeze = {'prs': lambda i: F['rho'][i]**(4.0 / 3.0) * h[i]**(-1.0 / 3.0)}    # change of the pressures in the fall
    if 'GASP' in run.carried:
        squeeze[run.carried['GASP']] = lambda i: (F['rho'][i] / h[i])**(2.0 / 3.0)
    start = {name: np.log(F[name][clean] / change(clean)) for name, change in squeeze.items()}
    for i in range(clean - 1, -1, -1):
        turn = turn + 0.5 * (rate[i] + rate[i + 1]) * (run.r[i + 1] - run.r[i])
        angle = wide + np.tile(turn, 4)
        if np.any(np.diff(angle) <= 0.0):
            break
        for name, change in squeeze.items():
            F[name][i] = np.exp(np.interp(run.th, angle, np.tile(start[name], 4))) * change(i)
    return F


def sides(run, F):
    """Cells around the circle on the sides with the most and the least mass at the inner edge."""
    ring = (run.r > R_EDGE[0]) & (run.r < R_EDGE[1])
    if not ring.any():
        raise Missing('grid does not cover the inner edge')
    mass, n = np.sum((F['rho'] * run.dv)[ring], axis=0), run.th.size
    half = int(0.5 * W_SIDE / np.degrees(run.dth[0]))
    near = np.arange(-half, half + 1)
    mass = sum(np.roll(mass, k) for k in near)
    return [(k + near) % n for k in (mass.argmax(), mass.argmin())]


# ------------------------------------------------------------------ statistics

def bondi_density(r, mdot, energy):
    """Transonic inflow in the Paczynski and Wiita potential, the same solution as BondiCorona() in init.c."""
    rs = 2.0 + np.sqrt(2.0 / energy)
    c2 = 0.5 * rs / (rs - 2.0)**2
    q = c2 * (rs**2 * np.sqrt(c2) / r**2)**(2.0 / 3.0)
    a = q**0.375
    b = np.where(r < rs, np.sqrt(2.0 * (energy + 1.0 / (r - 2.0))), 1e-6 * a)
    for _ in range(200):
        v = 0.5 * (a + b)
        low = 0.5 * v**2 + 1.5 * q * v**(-2.0 / 3.0) - 1.0 / (r - 2.0) - energy < 0.0
        a, b = np.where(low, v, a), np.where(low, b, v)
    return mdot / (4.0 * np.pi * r**2 * v)


def mean_se(X, dt):
    """Mean and standard error from blocks longer than the correlation time."""
    X = np.asarray(X, dtype=float)
    size = min(max(int(round(BLOCK / dt)), 1), max(X.shape[0] // 4, 1))
    nb = X.shape[0] // size
    if nb < 2:
        return X.mean(axis=0), np.full(X.shape[1:], np.nan)[()]
    blocks = X[:nb * size].reshape((nb, size) + X.shape[1:]).mean(axis=1)
    return X.mean(axis=0), blocks.std(axis=0, ddof=1) / np.sqrt(nb)


def window_means(t, X, n):
    cs = np.cumsum(np.concatenate([np.zeros((1,) + X.shape[1:]), X]), axis=0)
    return 0.5 * (t[n - 1:] + t[:t.size - n + 1]), (cs[n:] - cs[:-n]) / n


def relaxation_time(t, X, dt):
    """Earliest window centre after which all window means agree with the end of the run."""
    n_ref, n = int(round(REF_FRAC * t.size)), int(round(W_WINDOW / dt))
    if n < 2 or n_ref < 8 or t.size < n_ref + 2 * n:
        return None
    tc, m = window_means(t, X, n)
    ref, se = mean_se(X[-n_ref:], dt)
    judged = tc + 0.5 * W_WINDOW <= t[-n_ref]
    tc, dist = tc[judged], np.abs(m[judged] - ref)
    for limit in (Z_CRIT * se * np.sqrt(1.0 + n_ref / n), TOL_RELAX * abs(ref)):
        bad = np.nonzero(dist >= limit)[0]
        if bad.size == 0:
            return tc[0]
        if bad[-1] < tc.size - 1:
            return tc[bad[-1] + 1]
    return np.nan


def drift(t, X):
    """Relative slope per 1e4 t_g of block means, with its error."""
    dt = t[1] - t[0]
    size = max(int(round(BLOCK / dt)), 1)
    nb = X.size // size
    x = t[:nb * size].reshape(nb, size).mean(axis=1) / 1e4
    y = X[:nb * size].reshape(nb, size).mean(axis=1) / X.mean()
    x = x - x.mean()
    b = np.sum(x * y) / np.sum(x * x)
    return b, np.sqrt(np.sum((y - y.mean() - b * x)**2) / (nb - 2) / np.sum(x * x))


def wave_analysis(run):
    """Spectrum of the surface density waves and their phase speed."""
    from scipy import signal
    idx, dt = run.dense
    sig = np.asarray(run.raw('sigma')[idx], dtype=float)
    d, r, n = sig / sig.mean(axis=0) - 1.0, run.r, idx.size
    w = (r >= R_WAVE[0]) & (r <= R_WAVE[1])
    if w.sum() < 4:
        raise Missing('grid does not cover the wave region')

    nper = min(max(min(int(2 * n / (WELCH_SEG + 1)), int(round(WELCH_TSEG / dt))), 16), n)
    kw = dict(fs=1.0 / dt, nperseg=nper, noverlap=nper // 2, detrend='linear', axis=0)
    f, P = signal.welch(d, **kw)
    spec = (P[1:, w] / P[1:, w].sum(axis=0)).mean(axis=1)
    f = f[1:]
    out = dict(t=run.t[idx], delta=d, rms=np.sqrt(np.mean(d**2, axis=0)), f=f, spec=spec, dt=dt,
               segments=n // nper, period=None, speed=None)

    k = int(np.argmax(spec))
    near = (f >= f[k] / 3.0) & (f <= 3.0 * f[k])
    if k < 2 or k > f.size - 2:
        out['why'] = 'spectrum has no peak inside the resolved range'
        return out
    if spec[k] < PEAK_MIN * np.median(spec[near]):
        out['why'] = 'no clear peak in the spectrum'
        return out
    y = np.log(spec[k - 1:k + 2])
    den = y[0] - 2.0 * y[1] + y[2]
    f0 = f[k] + (np.clip(0.5 * (y[0] - y[2]) / den, -0.5, 0.5) if den != 0 else 0.0) * f[0]
    out.update(period=1.0 / f0, period_err=0.5 * f[0] / f0**2)

    if out['segments'] < 2 or not r[0] <= R_PHASE[0] <= r[-1]:
        out['why_speed'] = 'fewer than two independent segments'
        return out
    i0 = run.at_radius(R_PHASE[0])
    _, cross = signal.csd(d[:, [i0]], d, **kw)
    _, coh = signal.coherence(d[:, [i0]], d, **kw)
    lag, coh = -np.angle(cross[k + 1]), np.clip(coh[k + 1], 1e-9, 1.0)
    phase = np.concatenate([np.unwrap(lag[:i0 + 1][::-1])[::-1][:-1], np.unwrap(lag[i0:])]) - lag[i0]
    good = w & (coh >= 1.0 - 0.05**(1.0 / (out['segments'] - 1))) & (P[k + 1] >= 0.3 * P[1:].max(axis=0))
    bad = np.nonzero(~good)[0]
    lo, hi = bad[bad < i0].max(initial=-1) + 1, bad[bad >= i0].min(initial=r.size)
    good[:] = False
    good[lo:hi] = True
    out.update(delay=np.where(good, phase / (2.0 * np.pi * f0), np.nan))

    m = good & (r >= R_PHASE[0]) & (r <= R_PHASE[1])
    if m.sum() < 4:
        out['why_speed'] = 'waves not coherent over enough radii'
        return out
    x = r[m] - r[m].mean()
    s = np.sqrt((1.0 - coh[m]) / (2.0 * out['segments'] * coh[m]))
    b = np.sum(x * phase[m]) / np.sum(x * x)
    res = phase[m] - phase[m].mean() - b * x
    eb = max(np.sqrt(np.sum(res**2) / (m.sum() - 2) / np.sum(x * x)), np.sqrt(1.0 / np.sum(x**2 / np.maximum(s, 1e-6)**2)))
    out.update(speed=2.0 * np.pi * f0 / b, speed_err=2.0 * np.pi * f0 / b**2 * eb)
    return out


# ------------------------------------------------------------------ reducers

@reducer
def reduce_mass(F, run):
    rho, flux = F['rho'], F['rho'] * F['vx1'] * run.r[:, None]**2 * run.dom
    floor = rho <= 1.001 * run.floor[:, None]
    return dict(M=np.sum(rho * run.dv), mdot=flux.sum(axis=1), floor_cells=floor.mean(),
                sigma=run.hemi * np.sum(rho * run.dth, axis=1) * run.r, rho_mid=rho[:, run.mid], vr_mid=F['vx1'][:, run.mid])


@reducer
def reduce_energy(F, run):
    v2 = F['vx1']**2 + F['vx2']**2 + F['vx3']**2
    return dict(E_th=np.sum(F['prs'] * run.dv) / (GAMMA - 1.0), E_kin=np.sum(0.5 * F['rho'] * v2 * run.dv),
                Tg_mid=run.K_T * F['prs'][:, run.mid] / F['rho'][:, run.mid])


@reducer
def reduce_radiation(F, run):
    return dict(E_rad=np.sum(F['enr'] * run.dv), lum=run.r**2 * np.sum(F['fr1'] * run.dom, axis=1),
                Tr_mid=(np.clip(F['enr'][:, run.mid], 0.0, None) / run.a_rad)**0.25)


@reducer
def reduce_heating(F, run):
    j, r = run.mid, run.r
    heat = F['nu'][:, j] * (r * np.gradient(F['vx3'][:, j] / r, r))**2
    Tg = run.K_T * F['prs'][:, j] / F['rho'][:, j]
    return dict(heat_mid=heat, cool_mid=F['rho'][:, j] * F['kappa_abs'][:, j] * (run.a_rad * Tg**4 - F['enr'][:, j]))


@reducer
def reduce_disk(F, run):
    disk = run.disk(F)
    w = F['rho'] * run.dth * disk
    total = w.sum(axis=1)
    hr = np.sqrt(np.sum(w * run.cot**2, axis=1) / np.where(total > 0, total, np.nan))
    return dict(M_d=np.sum(F['rho'] * run.dv * disk), hr=hr)


@reducer
def reduce_angles(F, run):
    k = [int(np.argmin(np.abs(run.r - r0))) for r0 in R_ANGLE]
    rho = F['rho'][k]
    return dict(a_rho=rho, a_flux=rho * F['vx1'][k], a_temp=run.K_T * F['prs'][k] / rho)


@reducer
def reduce_tracer(F, run):
    if run.marker != 'tr1':
        raise Missing('no advected tracer in the output')
    q, m = F['tr1'], F['rho'] * run.dv
    disk = run.disk(F)
    mean = lambda w: np.sum(q * m * w) / np.sum(m * w) if w.any() else np.nan
    return dict(q_mid=q[:, run.mid], q_disk=mean(disk), q_corona=mean(~disk), q_min=q.min(), q_max=q.max())


@reducer
def reduce_bending(F, run):
    """Vertical oscillation of the disk as a whole relative to its height, from its position and velocity."""
    if run.hemi == 2:
        raise Missing('only one hemisphere')
    w = F['rho'] * np.clip(F['tr1'], 0.0, 1.0) * run.dth
    z, total = run.r[:, None] * (0.5 * np.pi - run.th), np.maximum(w.sum(axis=1), 1e-30)
    mean = lambda x: np.sum(w * x, axis=1) / total
    omega = 1.0 / (np.sqrt(run.r) * np.maximum(run.r - 2.0, 1e-3))
    return dict(bend=np.sqrt(((mean(F['vx2']) / omega)**2 + mean(z)**2) / np.maximum(mean(z**2), 1e-30)))


@reducer
def reduce_crossing(F, run):
    """Disk mass per cell in radius and the part of it that comes from the other hemisphere."""
    if run.hemi == 2:
        raise Missing('only one hemisphere')
    m, up = F['rho'] * run.dv, run.th < 0.5 * np.pi
    marked = m * F['tr2']
    other = np.sum((m * F['tr1'] - marked) * up, axis=1) + np.sum(marked * ~up, axis=1)
    return dict(m_disk=np.sum(m * F['tr1'], axis=1), m_other=other if marked.any() else np.full(run.r.size, np.nan))


@reducer
def reduce_overturning(F, run):
    """Mean vertical velocity away from the plane in both halves, over the sound speed, within two disk heights."""
    if run.hemi == 2:
        raise Missing('only one hemisphere')
    w, angle = F['rho'] * np.clip(F['tr1'], 0.0, 1.0) * run.dth, 0.5 * np.pi - run.th
    height = np.sqrt(np.sum(w * angle**2, axis=1) / np.maximum(w.sum(axis=1), 1e-30))[:, None]
    w = w * (np.abs(angle) < 2.0 * height)
    omega = 1.0 / (np.sqrt(run.r) * np.maximum(run.r - 2.0, 1e-3))
    mean = lambda half: -np.sum((w * F['vx2'])[:, half], axis=1) / np.maximum(w[:, half].sum(axis=1), 1e-30)
    return dict(lift=0.5 * (mean(angle > 0) - mean(angle < 0)) / np.maximum(omega * run.r * height[:, 0], 1e-30))


@reducer
def reduce_mixing(F, run):
    """Percentage of the disk gas in one ring that was marked above the plane, over the angle, and the disk height."""
    if run.hemi == 2:
        raise Missing('only one hemisphere')
    k = (run.r >= R_MIX[0]) & (run.r < R_MIX[1])
    m = np.sum((F['rho'] * np.clip(F['tr1'], 0.0, 1.0) * run.dv)[k], axis=0)
    marked = np.sum((F['rho'] * F['tr2'] * run.dv)[k], axis=0)
    share = 100.0 * np.clip(marked / np.maximum(m, 1e-30), 0.0, 1.0)
    height = np.sqrt(np.sum(m * (0.5 * np.pi - run.th)**2) / max(m.sum(), 1e-30))
    return dict(mix=share if marked.any() else np.full(m.size, np.nan), mix_h=height)


@reducer
def reduce_rings(F, run):
    """Mass of the two marked rings per cell in radius and their share of the disk gas."""
    if 'tr3' not in F.names:
        raise Missing('no marked rings')
    m = F['rho'] * run.dv
    inner, outer = (np.sum(m * F[key], axis=1) for key in ('tr2', 'tr3'))
    disk = np.maximum(np.sum(m * F['tr1'], axis=1), 1e-30)
    return dict(m_inner=inner, m_outer=outer, q_inner=inner / disk, q_outer=outer / disk)


@reducer
def reduce_field(F, run):
    """Magnetic over total pressure of the disk, from their sums over the height, without a field there is none."""
    if 'Bx3' not in F.names:
        raise Missing('no magnetic field')
    w = np.clip(F['tr1'], 0.0, 1.0) * run.dth
    magnetic = np.sum(w * (F['Bx1']**2 + F['Bx2']**2 + F['Bx3']**2), axis=1) / 2.0
    total = np.sum(w * (F['prs'] + F['enr'] / 3.0), axis=1)
    return dict(field=np.where(magnetic > 0.0, magnetic / np.maximum(total, 1e-30), np.nan))


@reducer(flat=True)
def reduce_circle(F, run):
    """Totals and means around the circle of a flat run, mass and energy outside of the passive zone."""
    S, h, area = F['rho'], F[run.variable('THICK')], run.dv * (run.r > run.r_passive)[:, None]
    radiation, gas = temperatures(run, F)
    mean = lambda x: np.sum(S * x, axis=1) / np.sum(S, axis=1)
    mass = np.sum(S * area)
    return dict(M=mass, M_d=mass, mdot=np.sum(S * F['vx1'] * run.dth, axis=1) * run.r, sigma=S.mean(axis=1),
                E_rad=np.sum(2.0 / 1.5 * h * run.a_rad * radiation**4 * area), hr=np.sqrt(mean(h**2) / 3.0) / run.r,
                lum=np.cumsum(np.sum(F['cool'] * area, axis=1)), Tr_mid=mean(radiation), Tg_mid=mean(gas))


@reducer(flat=True)
def reduce_arms(F, run):
    """Rms of the density around the circle relative to the mean there, for each number of arms and for all."""
    if run.th.size <= 2 * ARMS:
        raise Missing('too few cells around the circle')
    S = F['rho']
    waves = np.abs(np.fft.rfft(S, axis=1)[:, :ARMS + 1])
    return dict(arms=np.sqrt(2.0) * waves[:, 1:] / waves[:, :1], uneven=S.std(axis=1) / S.mean(axis=1))


@reducer(flat=True)
def reduce_marks(F, run):
    """Mass of the gas from two marked rings per cell in radius and its share of all gas."""
    m = F['rho'] * run.dv
    inner, outer = (np.sum(m * F[run.variable(name)], axis=1) for name in ('TRC_IN', 'TRC_OUT'))
    disk = np.sum(m, axis=1)
    return dict(m_inner=inner, m_outer=outer, q_inner=inner / disk, q_outer=outer / disk)


# ------------------------------------------------------------------ diagnostics

@diagnostic('Setup')
def setup_rows(run):
    yield 'grid', f'{run.shape[0]} x {run.shape[1]}', None, ''
    yield 'radial range', f'{tidy(run.re[0])} to {tidy(run.re[-1])}', None, 'r_g'
    around = f'{tidy(np.degrees(run.the[0]))} to {tidy(np.degrees(run.the[-1]))}'
    yield 'azimuthal range' if run.flat else 'polar range', around, None, 'deg'
    for name in ('RECONSTRUCTION', 'TIME_STEPPING', 'LIMITER'):
        if name in run.defs:
            yield name.lower().replace('_', ' '), run.defs[name].split()[0], None, ''
    for key in (('Time', 'CFL'), ('Solver', 'Solver'), ('Solver', 'RadSolver')):
        if key in run.ini:
            yield key[1], run.ini[key].split()[0], None, ''
    for name, value in run.par.items():
        yield name, f'{value:g}', None, ''


@diagnostic('Data')
def data_rows(run):
    h = np.diff(run.t)
    yield 'outputs', f'{run.t.size}' + (f', {run.dropped} incomplete' if run.dropped else ''), None, ''
    yield 'time range', f'{run.t[0]:.0f} to {run.t[-1]:.0f}', None, 't_g'
    lo, hi = np.percentile(h, [5, 95])
    yield 'output cadence', f'{lo:.3g} to {hi:.3g}' if hi > 1.1 * lo else f'{h.mean():.3g}', None, 't_g'
    marker = {'tr1': 'tracer', 'diskfrac': 'classifier', None: 'nothing'}[run.marker]
    yield 'disk defined by', 'half thickness' if run.flat else marker, None, ''
    yield 'rates taken from', 'face fluxes' if run.exact else 'cell centers', None, ''


@diagnostic('Steady State')
def steady_rows(run):
    start, steady, why = run.window
    yield 'steady', {True: 'yes', False: 'NO', None: 'not judged'}[steady], None, ''
    yield 'reason', why, None, ''
    yield 'averages start at', start, None, 't_g'
    for name, value in run.relaxation.items():
        if value is not None:
            yield f'relaxation, {name}', value if np.isfinite(value) else 'not shown', None, 't_g' if np.isfinite(value) else ''
    if run.sel.sum() * run.dt < 5.0 * BLOCK:
        yield 'drift', Missing('averaging window too short'), None, ''
        return
    for name, X in run.globals().items():
        yield (f'drift per 1e4 t_g, {name}', *(100.0 * v for v in drift(run.tu[run.sel], X[run.sel])), 'percent')


@diagnostic('Accretion')
def accretion_rows(run):
    m, em = run.mean(run.mdot)
    yield 'accretion rate', m * run.to_medd, em * run.to_medd, 'Mdot_Edd'
    yield 'accretion rate, physical', m * run.to_msun_yr, em * run.to_msun_yr, 'Msun/yr'
    try:
        L, eL = run.mean(run.lum)
        yield 'luminosity', L * run.to_ledd, eL * run.to_ledd, 'L_Edd'
        if m > 0:
            yield 'efficiency', L / m, abs(L / m) * np.hypot(eL / L, em / m), ''
        else:
            yield 'efficiency', Missing('no net accretion'), None, ''
    except Missing as err:
        yield 'luminosity', err, None, ''
    if run.re[-1] > 1.1 * R_LUM:
        L, eL = run.mean(run.uniform('lum')[:, run.at_radius(R_LUM)])
        yield f'luminosity through {R_LUM:g}', L * run.to_ledd, eL * run.to_ledd, 'L_Edd'
        if m > 0:
            yield f'efficiency within {R_LUM:g}', L / m, abs(L / m) * np.hypot(eL / L, em / m), ''
    lo, med, hi = equilibrium(run)
    yield 'inflow equilibrium radius', med, 0.5 * (hi - lo), 'r_g'
    yield 'viscous radius', viscous_radius(run), None, 'r_g'
    ratio, err = effective_alpha(run)
    for r0 in R_TABLE:
        yield f'alpha_eff / alpha at {r0:g}', *pick(run, r0, ratio, err), ''


@diagnostic('Energy')
def energy_rows(run):
    for name, key in (('viscous heating', 'Q_visc'), ('gas energy to radiation', 'Q_rad'),
                      ('radiation into the hole', 'R_in'), ('heating by density floor', 'E_dfloor'),
                      ('heating by temperature floor', 'E_tfloor')):
        X, e = run.mean(run.budget_rate(key))
        yield name, X * run.to_ledd, e * run.to_ledd, 'L_Edd'


@diagnostic('Mass Budget')
def mass_rows(run):
    """Change of the total mass against the fluxes, in percent of the accreted mass."""
    M, span = run.raw('M'), run.t[-1] - run.t[0]
    step = 1e4 if span >= 1e4 else span
    if not run.exact:
        f = run.raw('mdot')[:, [0, -1]].astype(float)
        cum = np.vstack([np.zeros(2), np.cumsum(0.5 * np.diff(run.t)[:, None] * (f[1:] + f[:-1]), axis=0)])
    for t0 in run.t[0] + step * np.arange(int(span / step * (1.0 + 1e-6))):
        a, b = (int(np.argmin(np.abs(run.t - x))) for x in (t0, t0 + step))
        dM, span_name = M[b] - M[a], f'{t0:.0f} to {t0 + step:.0f}'
        if run.exact:
            acc, out, fl = (run.budget_sum(k, run.t[a], run.t[b]) for k in ('M_in', 'M_out', 'M_dfloor'))
            src = run.budget_sum('M_src', run.t[a], run.t[b]) if 'M_src' in run.budget[1] else 0.0
            yield f'density floor, {span_name}', 100.0 * fl / abs(acc), None, 'percent'
            if 'M_src' in run.budget[1]:
                yield f'source, {span_name}', 100.0 * src / abs(acc), None, 'percent'
            yield f'unexplained, {span_name}', 100.0 * (dM + acc + out - fl - src) / abs(acc), None, 'percent'
        else:
            inner, outer = cum[b] - cum[a]
            yield f'floor and flux error, {span_name}', 100.0 * (dM - inner + outer) / abs(inner), None, 'percent'


@diagnostic('Structure')
def structure_rows(run):
    yield 'total mass', *run.mean(run.uniform('M')), 'code'
    for name, key, unit in (('surface density', 'sigma', 'code'), ('H/R', 'hr', ''), ('gas temperature', 'Tg_mid', 'K'),
                            ('radiation temperature', 'Tr_mid', 'K')):
        for r0 in R_TABLE:
            try:
                yield f'{name} at {r0:g}', *pick(run, r0, *run.mean(run.uniform(key))), unit
                if key == 'hr' and not run.flat:
                    yield f'cells per H at {r0:g}', pick(run, r0, run.mean(run.uniform(key))[0])[0] / run.dth[run.mid], None, ''
            except Missing as err:
                yield f'{name} at {r0:g}', err, None, unit
    for r0 in R_TABLE:
        yield f'heating / cooling at {r0:g}', heating_ratio(run)[run.at_radius(r0)], None, ''


@diagnostic('Tracer')
def tracer_rows(run):
    yield 'mean in disk', *run.mean(run.uniform('q_disk')), ''
    yield 'mean in corona', *run.mean(run.uniform('q_corona')), ''
    yield 'lowest in the midplane', float(run.raw('q_mid')[run.t >= run.window[0]].min()) + 0.0, None, ''
    if run.exact and 'T_in' in run.budget[1]:
        X, e = run.mean(run.budget_rate('T_in') / run.mdot)
        yield 'disk share of the accretion', 100.0 * X, 100.0 * e, 'percent'
    lo, hi = run.raw('q_min').min(), run.raw('q_max').max()
    ok = lo > -1e-6 and hi < 1.0 + 1e-6
    yield 'range over the run', 'within 0 and 1' if ok else f'OUTSIDE 0 and 1: {lo:.3g} to {hi:.3g}', None, ''


@diagnostic('Oscillation')
def wave_rows(run):
    W = run.wave
    if W['period'] is None:
        yield 'period', Missing(W['why']), None, ''
        return
    yield 'period', W['period'], W['period_err'], 't_g'
    yield 'period, physical', W['period'] * run.tg / DAY, W['period_err'] * run.tg / DAY, 'days'
    if W['speed'] is None:
        yield 'phase speed', Missing(W['why_speed']), None, ''
    else:
        yield 'phase speed', W['speed'], W['speed_err'], 'c'
    yield 'rms amplitude at 10', W['rms'][run.at_radius(10.0)], None, ''


def pick(run, r0, *arrays):
    run.at_radius(r0)
    out = [float(np.interp(r0, run.r, a)) for a in arrays]
    if not np.isfinite(out[0]):
        raise Missing(f'no disk at r = {r0:g}')
    return out


def equilibrium(run):
    """Largest radius with a constant mean accretion rate, as 16, 50 and 84 percentile."""
    r, n = run.r, int(round(W_WINDOW / run.dt))
    X = -run.uniform('mdot')[run.sel]
    if n < 1 or X.shape[0] < n + 1:
        return (np.nan,) * 3
    _, m = window_means(run.tu[run.sel], X, n)
    kernel = np.ones(5) / 5.0
    inner = (r > r[0]) & (r < R_ISCO)
    pad = np.pad(m, ((0, 0), (2, 2)), mode='edge')
    smooth = np.apply_along_axis(np.convolve, 1, pad, kernel, mode='valid')
    ok = np.abs(smooth / m[:, inner].mean(axis=1)[:, None] - 1.0) < TOL_EQ
    ok[:, r < R_ISCO] = ok[:, -2:] = True
    last = np.logical_and.accumulate(ok, axis=1).sum(axis=1) - 1
    return tuple(np.percentile(r[last], [16, 50, 84]))


def viscosity(run):
    """
    Kinematic viscosity of the disk in the midplane. Fixed sound speed of the initial disk, or with
    HFAC the height of a steady thin disk, which is then read from the first output. With VPOW
    it follows the disk, so it is the mean of up to 40 outputs in the averaging window.
    """
    if 'HFAC' not in run.par:
        return 2.0 / 3.0 * run.parameter('BETAV') * run.parameter('EPS')**2 * np.sqrt(run.r)
    outs = run.outs[:1]
    if 'VPOW' in run.par:
        outs = run.outs[run.t >= run.window[0]]
        outs = outs[::max(len(outs) // 40, 1)]
    nu = []
    for out in outs:
        F = run.frame(out)
        rho = F['rho'][:, run.mid] * (1.0 if run.flat else np.clip(F['tr1'][:, run.mid], 0.0, 1.0))
        nu.append(np.where(F['nu'][:, run.mid] > 0, F['nu'][:, run.mid] / np.maximum(rho, 1e-300), np.nan))
    seen = np.isfinite(nu).any(axis=0)
    mean = np.full(run.r.size, np.nan)
    mean[seen] = np.nanmean(np.array(nu)[:, seen], axis=0)
    return mean


def viscous_radius(run):
    """Largest radius with r^2 / nu below the run time, nan if there is none."""
    if 'HFAC' not in run.par:
        return (2.0 * run.parameter('BETAV') * run.parameter('EPS')**2 * run.t[-1] / 3.0)**(2.0 / 3.0)
    near = (run.r > R_ISCO) & (run.r**2 < viscosity(run) * run.t[-1])
    return run.r[near].max() if near.any() else np.nan


def effective_alpha(run):
    m, em = run.mean(run.mdot)
    s, es = run.mean(run.uniform('sigma'))
    if m <= 0:
        raise Missing('no net accretion')
    w = np.where(run.r > R_ISCO + 0.5, 1.0 - np.sqrt(R_ISCO / np.maximum(run.r, R_ISCO)), np.nan)
    nu = viscosity(run)
    ratio = m * w / (3.0 * np.pi * s * nu)
    return ratio, ratio * np.hypot(em / m, es / s)


def heating_ratio(run):
    s = run.t >= run.window[0]
    heat, cool = run.raw('heat_mid')[s], run.raw('cool_mid')[s]
    ratio = np.where((heat > 0) & (cool > 0), heat / np.where(cool > 0, cool, 1.0), np.nan)
    enough = np.mean(np.isfinite(ratio), axis=0) > 0.5
    out = np.full(run.r.size, np.nan)
    out[enough] = np.nanmedian(ratio[:, enough], axis=0)
    return out


# ------------------------------------------------------------------ summary

def tidy(x):
    """Short text without rounding errors such as 1.8e-13 instead of 0."""
    return f'{round(float(x), 4) + 0.0:g}'


def number(x, digits=4):
    if x == round(x) and abs(x) < 1e6:
        return f'{x + 0.0:.0f}'
    if 1e-3 <= abs(x) < 1e6:
        return f'{x:#.{digits}g}' if abs(x) < 10**(digits - 1) else f'{x:.0f}'
    return f'{x:.{digits - 1}e}'


def cell(value, err, unit):
    if value is None:
        return '-'
    if isinstance(value, Missing):
        return f'not available: {value}'
    if isinstance(value, str):
        return f'{value} {unit}'.strip()
    if not np.isfinite(value):
        return 'not available'
    text = number(value)
    if err is not None and np.isfinite(err):
        if 1e-3 <= abs(value) < 1e4 and err > 1e-7 * abs(value):
            places = min(max(1 - int(np.floor(np.log10(err))), 0), 8)
            text = f'{value:.{places}f} +- {err:.{places}f}'
        else:
            text = f'{value:.3e} +- {err:.1e}'
    return f'{text} {unit}'.strip()


def collect(run):
    out = []
    for title, func in DIAGNOSTICS:
        rows = {}
        try:
            for name, value, err, unit in func(run):
                rows[name] = cell(value, err, unit)
        except Missing as err:
            rows['not available' if not rows else 'rest not available'] = str(err)
        except Exception as err:
            rows['FAILED'] = f'{type(err).__name__}: {err}'
        out.append((title, rows))
    return out


def summary(runs):
    tables = [collect(run) for run in runs]
    names = [name for table in tables for _, rows in table for name in rows]
    w = max(map(len, names)) + 3
    cols = [max(len(run.label), *(len(v) for _, rows in table for v in rows.values())) + 3 for run, table in zip(runs, tables)]
    marked = False
    lines = [' ' * (w + 2) + ''.join(f'{run.label:<{c}}' for run, c in zip(runs, cols)).rstrip()]
    for section in zip(*tables):
        rows = list(dict.fromkeys(name for _, r in section for name in r))
        lines += ['', section[0][0]]
        for name in rows:
            values = [r.get(name, '-') for _, r in section]
            differ = section[0][0] == 'Setup' and len(set(values)) > 1
            marked |= differ
            lines.append(('* ' if differ else '  ') + f'{name:<{w}}' + ''.join(f'{v:<{c}}' for v, c in zip(values, cols)).rstrip())
    if marked:
        lines += ['', '* setup differs between the runs']
    return '\n'.join(lines) + '\n'


# ------------------------------------------------------------------ plots

FAINT = (dict(lw=0.9, alpha=0.6), dict(lw=0.9, alpha=0.3))    # companion curves
EMPTY = '0.8'                # where a map has no data, such as the missing half of a quarter plane
COLORS = ('steelblue', 'firebrick', 'olivedrab', 'goldenrod', 'rebeccapurple', 'dimgray')


def style():
    import matplotlib as mpl
    mpl.use('Agg')
    mpl.rcParams.update({
        'font.size': 10, 'axes.labelsize': 10, 'axes.titlesize': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9,
        'legend.fontsize': 9, 'legend.frameon': False, 'lines.linewidth': 1.2, 'savefig.dpi': 200,
        'xtick.minor.visible': True, 'ytick.minor.visible': True, 'axes.formatter.limits': (-4, 6),
        'axes.formatter.use_mathtext': True, 'axes.formatter.useoffset': False})


def plain(v, pos=None):
    return f'{v:.10g}'


def log_axis(axis, lo, hi):
    """Decimal ticks on short log axes, powers of ten on long ones."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
    decades = np.log10(hi / lo)
    small = lo >= 1e-3 and hi < 1e5
    for steps in ((1, 2, 3, 4, 6), (1, 2, 5), (1, 3), (1,)) if small or decades < 1.2 else ((1,),):
        ticks = [m * 10.0**k for k in range(int(np.floor(np.log10(lo))), int(np.ceil(np.log10(hi))) + 1) for m in steps]
        ticks = [v for v in ticks if lo * 0.999 <= v <= hi * 1.001]
        if len(ticks) <= 7:
            break
    if len(steps) == 1:
        ticks = ticks[::int(np.ceil(len(ticks) / 7))]
    if len(ticks) < 2 and decades < 1:
        ticks = [float(f'{v:.2g}') for v in np.linspace(lo, hi, 4)[1:3]]
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(plain if small else lambda v, p: scientific(v)))
    axis.set_minor_formatter(NullFormatter())


def scientific(v):
    e = int(np.floor(np.log10(v) + 1e-9))
    m = v / 10.0**e
    return rf'$10^{{{e}}}$' if abs(m - 1) < 1e-6 else rf'${m:.2g}\times 10^{{{e}}}$'


def round_ticks(fig):
    """Steps of 1, 2 or 5 on all linear axes, without 2.5 and 7.5."""
    from matplotlib.ticker import AutoLocator, MaxNLocator
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if type(axis.get_major_locator()) is AutoLocator:
                axis.set_major_locator(MaxNLocator('auto', steps=[1, 2, 5, 10]))


def limits(ax, curves, log=False, zero=False, whole=False):
    """Axis limits, on linear axes from the central 98 percent of all curves against spikes, or from the whole."""
    y = np.concatenate([np.ravel(c)[np.isfinite(np.ravel(c))] for c in curves]) if curves else np.array([])
    y = y[y > 0] if log else y
    if y.size == 0:
        return
    lo, hi = (y.min(), y.max()) if log or whole else np.percentile(y, [1, 99])
    if log:
        lo, hi = lo / 1.4, hi * 1.4
        ax.set_yscale('log')
        ax.set_ylim(lo, hi)
        log_axis(ax.yaxis, lo, hi)
        return
    if zero:
        lo, hi = min(lo, 0.0), max(hi, 0.0)
        hi = 1.0 if lo == hi else hi
    pad = 0.1 * (hi - lo) if hi - lo > 1e-9 * abs(hi) else max(0.1 * abs(hi), 1e-12)
    ax.set_ylim(lo - pad * (not zero or lo < 0), hi + pad * (not zero or hi > 0))


def panel(ax, runs, get, title, unit='', log=False, zero=False, extra=(), name=None, ref=None, steady=False,
          whole=False):
    """
    One quantity for all runs, get(run) gives x and y, extra adds thin and fainter companions. With
    steady, the axis fits the averaging window with room above it, and the start may leave the panel.
    With whole, it includes every spike.
    """
    ax.set_title(title, loc='left')
    ax.set_ylabel(unit)
    curves, reasons = [], []
    for run, color in zip(runs, COLORS):
        try:
            x, y = get(run)
            ax.plot(x, y, color=color, alpha=0.8 if len(runs) > 1 else 1.0)
            late = y[(x >= run.window[0]) & np.isfinite(y)] if steady else y[:0]
            curves.append(np.append(late, 1.3 * late.max()) if late.size else y)
            for (_, func), faint in zip(extra, FAINT):
                x, y = func(run)
                ax.plot(x, y, color=color, **faint)
                curves.append(y)
        except Missing as err:
            reasons.append(str(err))
    if curves and ref is not None:
        ax.axhline(ref, color='k', lw=0.8, alpha=0.4, zorder=0)
        curves.append(np.full(max(map(len, curves)), ref))
    if curves:
        limits(ax, curves, log, zero, whole)
        if extra:
            for label, faint in [(name, {})] + [(label, faint) for (label, _), faint in zip(extra, FAINT)]:
                ax.plot([], [], color='k', label=label, **faint)
            ax.legend(loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=3, borderpad=0.1, borderaxespad=0.1,
                      handlelength=1.6, columnspacing=1.0)
    else:
        unavailable(ax, reasons[0])
    return bool(curves)


def unavailable(ax, reason):
    """Reason in the middle of an empty panel, broken into even lines that fit its width."""
    width = max(int(0.15 * 72.0 * ax.get_position().width * ax.figure.get_figwidth()), 12)
    wrapped = [textwrap.wrap(str(reason), w) for w in range(12, width + 1)]
    text = '\n'.join(min(wrapped, key=len))
    ax.text(0.5, 0.5, f'not available\n\n{text}', transform=ax.transAxes, ha='center', va='center', color='gray')
    ax.set_yticks([])


def time_axes(axs, runs, label=True):
    """Shared time axis, a thin line marks the start of the averages."""
    for ax in axs:
        ax.set_xlim(min(r.t[0] for r in runs), max(r.t[-1] for r in runs))
        for run, color in zip(runs, COLORS):
            ax.axvline(run.window[0], color=color, lw=0.8, alpha=0.5, zorder=0)
        ax.ticklabel_format(axis='x', style='plain')
        if label:
            ax.set_xlabel(r'$t\ /\ t_g$')


def radius_axes(axs, runs, rmin=None, rmax=None):
    lo, hi = rmin or min(r.re[0] for r in runs), rmax or max(r.re[-1] for r in runs)
    for ax in axs:
        ax.set_xscale('log')
        ax.set_xlim(lo, hi)
        log_axis(ax.xaxis, lo, hi)
        ax.set_xlabel(r'$r\ /\ r_g$')


def run_legend(fig, runs):
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=c, label=r.label) for r, c in zip(runs, COLORS)],
               loc='outside upper center', ncol=min(len(runs), 3))


def smooth(run, X, span=1000.0):
    n = max(int(round(span / run.dt)), 1)
    return window_means(run.tu, np.asarray(X), n) if X.size > 2 * n else (run.tu, X)


@figure('accretion', lambda n: (8.0, 7.5), flat=True)
def plot_accretion(runs, fig):
    axs = fig.subplots(3, 1, sharex=True)
    panel(axs[0], runs, lambda r: (r.tu, r.mdot * r.to_medd), 'Accretion Rate', r'$\dot M\ /\ \dot M_\mathrm{Edd}$', zero=True, steady=True)
    panel(axs[1], runs, lambda r: (r.tu, r.lum * r.to_ledd), 'Luminosity', r'$L\ /\ L_\mathrm{Edd}$', zero=True, steady=True)

    def efficiency(run):
        t, m = smooth(run, run.mdot)
        L = smooth(run, run.lum)[1]
        return t, np.where(m > 0.05 * np.median(np.abs(m)), L / np.where(m > 0, m, 1.0), np.nan)
    panel(axs[2], runs, efficiency, 'Efficiency, Running Mean', r'$L\ /\ \dot M c^2$', zero=True, ref=1.0 / 16.0, steady=True)
    time_axes(axs, runs, label=False)
    axs[2].set_xlabel(r'$t\ /\ t_g$')


@figure('budget', lambda n: (10.0, 8.5))
def plot_budget(runs, fig):
    axs = fig.subplots(3, 2, sharex=True)
    mass = r'$M\ /\ \rho_0 r_g^3$'
    panel(axs[0, 0], runs, lambda r: (r.tu, r.uniform('M')), 'Total Mass', mass, log=True)
    panel(axs[0, 1], runs, lambda r: (r.tu, r.uniform('M_d')), 'Disk Mass', mass, log=True)

    def total(key, sign=1.0):
        return lambda r: (r.budget[0], sign * r.budget[1][key])
    panel(axs[1, 0], runs, lambda r: (r.edges, np.append(0.0, np.cumsum(r.mdot)) * r.dt), 'Accreted Mass', mass, zero=True)
    supply = lambda r: (r.budget[0], r.budget[1].get('M_src', 0.0) - r.budget[1]['M_out'])
    panel(axs[1, 1], runs, supply, 'Net Mass Supplied by Outer Edge and Source', mass, zero=True)
    panel(axs[2, 0], runs, total('M_dfloor'), 'Mass Added by the Floor', mass, zero=True)
    panel(axs[2, 1], runs, lambda r: (r.tu, 100.0 * r.uniform('floor_cells')), 'Cells at the Floor', 'percent', zero=True)
    time_axes(axs.flat, runs, label=False)
    for ax in axs[-1]:
        ax.set_xlabel(r'$t\ /\ t_g$')


def outer_profile(run):
    """Outer end of the radial profiles, so that their running mean does not reach over the edge of the domain."""
    return run.re[-1] / (1.0 + W_PROFILE)


@figure('profiles', lambda n: (10.0, 9.0), flat=True)
def plot_profiles(runs, fig):
    """
    Means over time and over W_PROFILE in radius. The height of a thin disk is only a few cells, which leaves a
    steady pattern of the grid on all profiles, strongest in the accretion rate from the cell centers.
    """
    axs = fig.subplots(3, 2, sharex=True)

    def even(get):
        def func(run):
            r, y = get(run)
            x = np.minimum(np.abs(np.log(r[:, None] / r)) / np.log1p(W_PROFILE), 1.0)
            near, seen = np.cos(0.5 * np.pi * x)**2, np.isfinite(y)
            mean = near @ np.where(seen, y, 0.0) / np.maximum(near @ seen, 1e-9)
            return r, np.where(seen & (r > R_PROFILE) & (r < outer_profile(run)), mean, np.nan)
        return func

    def steady_sigma(run):
        m = run.mean(run.mdot)[0]
        nu = viscosity(run)
        out = np.where(run.r > R_ISCO + 0.3, 1.0 - np.sqrt(R_ISCO / np.maximum(run.r, R_ISCO)), np.nan)
        return run.r, m * out / (3.0 * np.pi * nu)

    def profile(key, scale=1.0):
        return even(lambda run: (run.r, scale * run.mean(run.uniform(key))[0]))

    panel(axs[0, 0], runs, profile('sigma'), 'Surface Density', r'$\Sigma\ /\ \rho_0 r_g$', log=True,
          name='run', extra=[('viscous disk', even(steady_sigma))])
    panel(axs[0, 1], runs, even(lambda r: (r.r, -r.mean(r.uniform('mdot'))[0] * r.to_medd)), 'Accretion Rate',
          r'$\dot M\ /\ \dot M_\mathrm{Edd}$', zero=True, whole=True)
    panel(axs[1, 0], runs, profile('hr'), 'Disk Thickness', r'$H/R$', zero=True, whole=True)
    panel(axs[1, 1], runs, even(lambda r: (r.r, effective_alpha(r)[0])), 'Effective Viscosity',
          r'$\alpha_\mathrm{eff}\ /\ \alpha$', log=True, ref=1.0)
    panel(axs[2, 0], runs, profile('Tg_mid'), 'Midplane Temperature', r'$T\ /\ \mathrm{K}$', log=True,
          name='gas', extra=[('radiation', profile('Tr_mid'))])
    if all(run.flat for run in runs):    # they have no heating in the plane, but differences around the circle
        def uneven(run):
            y = 100.0 * np.sqrt(np.mean(run.raw('uneven')[run.t >= run.window[0]].astype(float)**2, axis=0))
            return run.r, np.where(y > 1e-4, y, np.nan)
        panel(axs[2, 1], runs, even(uneven), 'Unevenness Around the Circle', 'percent', log=True)
    else:
        panel(axs[2, 1], runs, even(lambda r: (r.r, heating_ratio(r))), 'Midplane Heating over Cooling',
              r'$q^+\ /\ \Lambda$', log=True, ref=1.0)
    radius_axes(axs.flat, runs, R_PROFILE, max(outer_profile(run) for run in runs))
    for ax in axs[:-1].flat:
        ax.set_xlabel('')


def symlog_axis(ax, curves, linear):
    """Logarithmic in both directions with a linear part around zero, ticks at powers of ten."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    y = np.concatenate([c[np.isfinite(c)] for c in curves])
    top, low = max(1.5 * y.max(), 2.0 * linear), min(1.5 * y.min(), -2.0 * linear)
    ax.set_yscale('symlog', linthresh=linear, linscale=0.5)
    ax.set_ylim(low, top)
    powers = [linear * 10.0**k for k in range(int(np.log10(max(top, -low) / linear) + 1e-9) + 1)]
    ticks = [v for v in [-v for v in powers[::-1]] + [0.0] + powers if low <= v <= top]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: plain(v).replace('-', '\N{MINUS SIGN}')))


@figure('angles', lambda n: (11.0, 10.5))
def plot_angles(runs, fig):
    """Mean profiles over the angle above the midplane, one dot per cell, on an axis stretched at the disk."""
    axs = fig.subplots(4, len(R_ANGLE), sharex=True, sharey='row')

    def profile(key, k, scale=lambda run: 1.0):
        def get(run):
            run.at_radius(R_ANGLE[k])
            y = scale(run) * run.mean(run.uniform(key)[:, k])[0]
            return np.abs(90.0 - np.degrees(run.th)), y
        return get

    def speed(k):
        def get(run):
            x, flux = profile('a_flux', k)(run)
            return x, flux / profile('a_rho', k)(run)[1]
        return get

    inflow = lambda k: profile('a_flux', k, lambda run: -4.0 * np.pi * run.r[run.at_radius(R_ANGLE[k])]**2 * run.to_medd)
    rows = (('Density', r'$\rho\ /\ \rho_0$', lambda k: profile('a_rho', k), dict(log=True)),
            ('Mass Inflow', r'$-4\pi r^2 \rho v_r\ /\ \dot M_\mathrm{Edd}$', inflow, {}),
            ('Radial Velocity', r'$v_r\ /\ c$', speed, dict(ref=0.0)),
            ('Gas Temperature', r'$T\ /\ \mathrm{K}$', lambda k: profile('a_temp', k), dict(log=True)))
    for row, (title, unit, get, kw) in zip(axs, rows):
        shown = [ax for k, ax in enumerate(row)
                 if panel(ax, runs, get(k), f'{title} at r = {R_ANGLE[k]:g}', unit if k == 0 else '', **kw)]
        lines = [line for ax in shown for line in ax.lines if len(line.get_ydata()) > 2]
        for line in lines:
            line.set(marker='.', ms=3.0)
        curves = [np.asarray(line.get_ydata()) for line in lines]
        if curves and title == 'Mass Inflow':
            symlog_axis(row[0], curves, 0.001)
        elif curves:
            limits(row[0], curves, kw.get('log', False))
    for ax in axs.flat:
        ax.set_xscale('function', functions=(lambda x: np.sqrt(np.maximum(x, 0.0)), np.square))
        ax.set_xlim(0.0, 90.0)
        ax.set_xticks([0, 1, 5, 15, 30, 60, 90])
        ax.set_xticks([2, 3, 4, 10, 20, 45, 75], minor=True)
    for ax in axs[-1]:
        ax.set_xlabel('angle above the midplane / deg')


def image_axes(ax, run, runs):
    if len(runs) > 1:
        ax.set_title(run.label, loc='left', color=COLORS[runs.index(run)])


def dark_start(name, skip=0.0, dim=1.0):
    """
    Color map with a dark but not black lower end, so that black is left for the hole. It skips the
    lowest part of the map, or dims the lowest quarter of a map that starts too bright.
    """
    from matplotlib import colormaps
    from matplotlib.colors import ListedColormap
    x = np.linspace(0.0, 1.0, 256)
    colors = colormaps[name](skip + (1.0 - skip) * x)
    colors[:, :3] *= np.minimum(dim + (1.0 - dim) * 4.0 * x, 1.0)[:, None]
    return ListedColormap(colors)


def draw_maps(runs, fig, get, norms, cmaps, labels, size, lines=None, extend='neither'):
    """
    One row of maps in the R-z plane per run, get returns the fields of a run in the order of the labels.
    They are twice as wide as high, with one or both hemispheres. With lines, the contours of a quantity at
    the corners of the cells are added at the given values, lines(run) returns both.
    """
    from matplotlib.patches import Circle
    axs = fig.subplots(len(runs), len(labels), squeeze=False, sharex=True, sharey=True)
    images = [None] * len(labels)
    for row, run in zip(axs, runs):
        fields = get(run)
        for k, (ax, field) in enumerate(zip(row, fields)):
            images[k] = ax.pcolormesh(*np.broadcast_arrays(*run.mesh), field, norm=norms[k], cmap=cmaps[k], rasterized=True)
            ax.set_facecolor(EMPTY)
            if lines is not None:
                values, levels = lines(run)
                ax.contour(*run.mesh, values, levels=levels, colors='0.25', linewidths=0.8, linestyles='solid', zorder=1)
            ax.add_patch(Circle((0.0, 0.0), run.re[0], color='k', lw=0))
            ax.set_aspect('equal')
            ax.set_xlim(0.0, size)
            ax.set_ylim(*((-0.25 * size, 0.25 * size) if two_halves(runs) else (0.0, 0.5 * size)))
            image_axes(ax, run, runs)
        row[0].set_ylabel(r'$z\ /\ r_g$')
    for ax in axs[-1]:
        ax.set_xlabel(r'$R\ /\ r_g$')
    return [fig.colorbar(images[k], ax=axs[:, k], location='bottom', label=label, aspect=35, pad=0.03, extend=extend)
            for k, label in enumerate(labels)]


def draw_history(runs, fig, get, label, lo, hi, axs=None, span=None, extend='max', **kw):
    """
    One map over radius and time per run, side by side, get returns the field of a run at the given
    outputs as [t, r]. It starts with the first output, with span only the end of the time all runs share is shown.
    """
    axs = fig.subplots(1, len(runs), squeeze=False, sharex=True, sharey=True)[0] if axs is None else axs
    end = max(run.t[-1] for run in runs) if span is None else min(run.t[-1] for run in runs)
    start = min(run.t[0] for run in runs)
    start = start if span is None else max(end - span, start)
    for ax, run in zip(axs, runs):
        k = (run.t >= start) & (run.t <= end * (1.0 + 1e-3))
        t = run.t[k]
        edges = np.append(t[0], np.append(0.5 * (t[1:] + t[:-1]), t[-1]))
        ax.set_facecolor(EMPTY)
        im = ax.pcolormesh(run.re, edges, get(run, k), rasterized=True, **kw)
        image_axes(ax, run, runs)
    radius_axes(axs, runs)
    for ax in axs:
        ax.set_xlim(lo, hi)
        log_axis(ax.xaxis, lo, hi)
    axs[0].set_ylim(start, end)
    axs[0].set_ylabel(r'$t\ /\ t_g$')
    fig.colorbar(im, ax=axs, label=label, pad=0.02, aspect=30, extend=extend)


def two_halves(runs):
    return any(run.hemi == 1 for run in runs)


def map_size(runs):
    return min(40.0 if two_halves(runs) else 20.0, max(r.re[-1] for r in runs))


@figure('initial', lambda n: (13.0, 0.9 + 2.6 * n))
def plot_initial(runs, fig):
    """State of the first output."""
    from matplotlib.colors import LogNorm, Normalize, SymLogNorm
    from matplotlib.ticker import FixedLocator, NullLocator
    size = max(r.re[-1] for r in runs)
    size = size if size > 1.1 * R_LUM else map_size(runs)
    fields = {}
    for run in runs:
        if run.t[0] > 0.0:
            raise Missing(f'{run.label}: no output at t = 0')
        F = run.frame(run.outs[0])
        fields[run] = F['rho'], F['vx1'], F['vx3']
    shown = [[f[k][run.r <= size] for run, f in fields.items()] for k in range(3)]
    rho = min(f.min() for f in shown[0]), max(f.max() for f in shown[0])
    vr = max(1e-2, max(np.abs(f).max() for f in shown[1]))
    vphi = max(f.max() for f in shown[2])
    norms = LogNorm(*rho), SymLogNorm(1e-3, vmin=-vr, vmax=vr), Normalize(0.0, vphi)
    cmaps = dark_start('YlGnBu_r', dim=0.7), 'RdBu_r', 'viridis'
    bars = draw_maps(runs, fig, fields.get, norms, cmaps, (
        r'Initial Density $\rho\ /\ \rho_0$', r'Initial Radial Velocity $v_r\ /\ c$',
        r'Initial Orbital Velocity $v_\varphi\ /\ c$'), size)
    powers = [10.0**k for k in range(-3, int(np.floor(np.log10(vr))) + 1)]
    bars[1].ax.xaxis.set_major_locator(FixedLocator([-v for v in powers[::-1]] + [0.0] + powers))
    bars[1].ax.xaxis.set_minor_locator(NullLocator())


def from_above(run, field):
    """Corners of the cells in the plane and their values, with wide cells split so that they look round."""
    field = field.reshape(run.r.size, -1)
    angles = run.the if run.flat else np.array([0.0, 2.0 * np.pi])
    parts = int(np.ceil(360.0 / field.shape[1]))
    phi = np.interp(np.arange(field.shape[1] * parts + 1) / parts, np.arange(angles.size), angles)
    return run.re[:, None] * np.cos(phi), run.re[:, None] * np.sin(phi), np.repeat(field, parts, axis=1)


@figure('push', lambda n: (0.4 + 5.2 * n, 5.9), only=lambda run: run.par.get('PUSH', 0.0) > 0.0, legend=False, flat=True)
def plot_push(runs, fig):
    """
    Vertical velocity of the disk in the first output after the push, seen from above over the full circle.
    In flat runs it is the radial velocity without its mean around the circle, which belongs to the rings.
    All runs share the colors, which are logarithmic if the pushes differ in strength.
    """
    from matplotlib.colors import Normalize, SymLogNorm
    from matplotlib.patches import Circle
    from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, MultipleLocator, NullLocator
    named, runs = len(runs) > 1, [run for run in runs if run.par.get('PUSH', 0.0) > 0.0]
    fig.set_figwidth(0.4 + 5.2 * len(runs))
    axs = fig.subplots(1, len(runs), squeeze=False, sharex=True, sharey=True)[0]
    size = 32.0    # the push acts from r = 6 to 30
    weak, peak = (300.0 * f(run.par['PUSH'] for run in runs) for f in (min, max))
    logarithmic = peak > 1.5 * weak
    norm = SymLogNorm(0.1 * weak, vmin=-peak, vmax=peak, base=10) if logarithmic else Normalize(-peak, peak)
    for ax, run in zip(axs, runs):
        after = np.nonzero(run.t > run.par['TPUSH'] + 0.5)[0]    # an output at TPUSH is written before the push
        if not after.size:
            raise Missing(f'{run.label}: no output after the push')
        F = run.frame(run.outs[after[0]])
        w = F['rho'] * (1.0 if run.flat else np.clip(F['tr1'], 0.0, 1.0)) * run.dth
        total = np.maximum(w.sum(axis=1), 1e-30)
        mean = lambda x: np.sum(w * x, axis=1) / total
        square = mean(F[run.variable('THICK')]**2) / 3.0 / run.r**2 if run.flat else mean((0.5 * np.pi - run.th)**2)
        height = np.sqrt(square)
        sound = run.r * height / (np.sqrt(run.r) * np.maximum(run.r - 2.0, 1e-3))
        v = (F['vx1'].T - mean(F['vx1'])).T if run.flat else -mean(F['vx2'])[:, None]
        v = 100.0 * v / np.maximum(sound, 1e-30)[:, None]
        ax.set_facecolor(EMPTY)
        im = ax.pcolormesh(*from_above(run, v), norm=norm, cmap=soft_colors(), rasterized=True)
        ax.add_patch(Circle((0.0, 0.0), run.re[0], color='k', lw=0))
        kind = 'Radial' if run.flat else 'Vertical'
        ax.set_title(f'{kind} Push, t = {run.t[after[0]]:.0f}' + (f', {run.label}' if named else ''), loc='left')
        ax.set_xlabel(r'$x\ /\ r_g$')
        ax.set_aspect('equal')
    several = len(runs) > 1
    ways = ' or '.join(sorted({'outwards' if run.flat else 'upwards' for run in runs}, reverse=True))
    bar = fig.colorbar(im, ax=axs, location='bottom', label=f'percent of the sound speed, {ways} is red', extend='both',
                       aspect=55 if several else 32, shrink=0.75 if several else 0.88, pad=0.03, ticks=MaxNLocator(6))
    if logarithmic:
        powers = 10.0**np.arange(np.ceil(np.log10(0.1 * weak)), np.floor(np.log10(peak)) + 1.0)
        bar.ax.xaxis.set_major_locator(FixedLocator([*-powers[::-1], 0.0, *powers]))
        bar.ax.xaxis.set_minor_locator(NullLocator())
        bar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:g}'.replace('-', '\N{MINUS SIGN}')))
    axs[0].set_xlim(-size, size)
    axs[0].set_ylim(-size, size)
    axs[0].xaxis.set_major_locator(MultipleLocator(10.0))
    axs[0].yaxis.set_major_locator(MultipleLocator(10.0))
    axs[0].set_ylabel(r'$y\ /\ r_g$')


@figure('maps', lambda n: (10.0, 0.9 + 2.9 * n), flat=True)
def plot_maps(runs, fig):
    from matplotlib.colors import LogNorm
    size = map_size(runs)
    norms = LogNorm(min(r.floor[r.r <= size].min() or 1e-7 for r in runs), 0.2), LogNorm(1e4, 1e12)
    cmaps = dark_start('YlGnBu_r', dim=0.7), dark_start('inferno', skip=0.1)
    draw_maps(runs, fig, lambda run: run.maps, norms, cmaps,
              (r'Mean Density $\rho\ /\ \rho_0$', r'Mean Gas Temperature $T\ /\ \mathrm{K}$'), size)


@figure('sides', lambda n: (10.0, 1.2 + 4.0 * n), only=lambda run: run.flat, legend=False, flat=True)
def plot_sides(runs, fig):
    """
    Inner disk of a flat run in the last output with a stretched height, on the sides with the most and the least
    mass at the inner edge. The lower half is this other side and not the other side of the plane.
    """
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator, NullLocator
    named, runs = len(runs) > 1, [run for run in runs if run.flat]
    fig.set_figheight(1.2 + 4.0 * len(runs))
    fig.get_layout_engine().set(h_pad=0.02, hspace=0.015)
    axs = fig.subplots(2 * len(runs), 2, sharex=True)
    norms = LogNorm(1e-3, 2.0), LogNorm(5e4, 4e5)
    cmaps = dark_start('YlGnBu_r', dim=0.7), dark_start('inferno', skip=0.1)
    frames = [continued(run, run.frame(run.outs[-1])) for run in runs]
    top = 1.07 * max(F[run.variable('THICK')][run.r < R_SIDES].max() for run, F in zip(runs, frames))
    for run, F, pair in zip(runs, frames, zip(axs[::2], axs[1::2])):
        z = heights(top)
        for row, cells, name, ylim in zip(pair, sides(run, F), ('heaviest side', 'lightest side'), ((0.0, top), (top, 0.0))):
            for ax, field, norm, cmap in zip(row, filled(even_layer(run, F, z, cells)), norms, cmaps):
                ax.set_facecolor(EMPTY)
                ax.pcolormesh(run.re, z, field.T, norm=norm, cmap=cmap, rasterized=True)
                ax.axvspan(0.0, run.re[0], color='k', lw=0)
                ax.text(0.5 * run.re[0], 0.5 * top, name, color=EMPTY, rotation=90, ha='center', va='center')
                ax.set_ylim(*ylim)
                ax.yaxis.set_major_locator(MultipleLocator(0.1))
            row[1].set_yticklabels([])
        pair[0][0].set_ylabel(r'$z\ /\ r_g$', y=-0.045)    # in the middle of both
        pair[0][0].set_title(f'Inner Edge, t = {run.t[-1]:.0f}' + (f', {run.label}' if named else ''), loc='left')
    axs[0, 0].set_xlim(0.0, R_SIDES)
    axs[0, 0].xaxis.set_major_locator(MultipleLocator(2.0))
    labels = r'Density $\rho\ /\ \rho_0$', r'Gas Temperature $T\ /\ 10^5\,\mathrm{K}$'
    for column, norm, cmap, label in zip(axs.T, norms, cmaps, labels):
        column[-1].set_xlabel(r'$R\ /\ r_g$')
        bar = fig.colorbar(ScalarMappable(norm, cmap), ax=column, location='bottom', label=label, extend='both',
                           aspect=35, pad=0.03)
    bar.ax.xaxis.set_major_locator(FixedLocator([5e4, 1e5, 2e5, 4e5]))
    bar.ax.xaxis.set_minor_locator(NullLocator())
    bar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x / 1e5:g}'))


@figure('above', lambda n: (13.0, 1.0 + 4.0 * n), only=lambda run: run.flat, legend=False, flat=True)
def plot_above(runs, fig):
    """
    Inner disk of a flat run in the last output, seen from above. The middle shows what differs around the circle.
    Gas in the passive zone is calculated afterwards, see continued().
    """
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.patches import Circle
    from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator, NullLocator
    named, runs = len(runs) > 1, [run for run in runs if run.flat]
    fig.set_figheight(1.0 + 4.0 * len(runs))
    axs = fig.subplots(len(runs), 3, squeeze=False, sharex=True, sharey=True)
    norms = LogNorm(1e-3, 2.0), Normalize(-1.0, 1.0), LogNorm(5e4, 4e5)
    cmaps = dark_start('YlGnBu_r', dim=0.7), soft_colors(), dark_start('inferno', skip=0.1)
    images = [None] * 3
    for row, run in zip(axs, runs):
        F = continued(run, run.frame(run.outs[-1]))
        S = F['rho']
        for k, field in enumerate((S, S / S.mean(axis=1, keepdims=True) - 1.0, temperatures(run, F)[1])):
            images[k] = row[k].pcolormesh(*from_above(run, field), norm=norms[k], cmap=cmaps[k], rasterized=True)
            row[k].set_facecolor(EMPTY)
            row[k].add_patch(Circle((0.0, 0.0), 1.01 * run.re[0], color='k', lw=0))
            row[k].set_aspect('equal')
        row[0].set_title(f'Disk from Above, t = {run.t[-1]:.0f}' + (f', {run.label}' if named else ''), loc='left')
        row[0].set_ylabel(r'$y\ /\ r_g$')
    axs[0, 0].set_xlim(-R_ABOVE, R_ABOVE)
    axs[0, 0].set_ylim(-R_ABOVE, R_ABOVE)
    axs[0, 0].xaxis.set_major_locator(MultipleLocator(5.0))
    axs[0, 0].yaxis.set_major_locator(MultipleLocator(5.0))
    labels = (r'Surface Density $\Sigma\ /\ \rho_0 r_g$', r'Unevenness $\Sigma/\langle\Sigma\rangle_\varphi - 1$',
              r'Gas Temperature $T\ /\ 10^5\,\mathrm{K}$')
    for column, im, label, extend in zip(axs.T, images, labels, ('both', 'max', 'both')):
        column[-1].set_xlabel(r'$x\ /\ r_g$')
        bar = fig.colorbar(im, ax=column, location='bottom', label=label, extend=extend, aspect=30, pad=0.03)
    bar.ax.xaxis.set_major_locator(FixedLocator([5e4, 1e5, 2e5, 4e5]))
    bar.ax.xaxis.set_minor_locator(NullLocator())
    bar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x / 1e5:g}'))


def has_arms(run):
    """Whether the cells around the circle are enough to follow arms."""
    return run.flat and run.th.size > 2 * ARMS


@figure('arms', lambda n: (max(13.0, 2.0 + 4.0 * n), 7.5), only=has_arms, flat=True)
def plot_arms(runs, fig):
    """Strength of the density patterns with different numbers of arms, and their growth after the push."""
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FixedLocator, NullLocator
    shown = [run for run in runs if has_arms(run)]
    grid = fig.add_gridspec(2, 1, height_ratios=[1.3, 1.0])
    top = grid[0].subgridspec(1, len(shown)).subplots(squeeze=False, sharex=True, sharey=True)[0]
    number = np.arange(ARMS + 1) + 0.5
    for ax, run in zip(top, shown):
        strength = 100.0 * np.sqrt(np.mean(run.raw('arms')[run.t >= run.window[0]].astype(float)**2, axis=0))
        im = ax.pcolormesh(run.re, number, strength.T, norm=LogNorm(1e-3, 1e2), cmap=dark_start('YlGnBu_r', dim=0.7),
                           rasterized=True)
        ax.set_title('Mean Strength of the Arms' + (f', {run.label}' if len(runs) > 1 else ''), loc='left')
        ax.yaxis.set_major_locator(FixedLocator([1, *range(5, ARMS + 1, 5)]))
        ax.yaxis.set_minor_locator(NullLocator())
    radius_axes(top, shown)
    for ax in top:
        ax.set_xlim(R_ISCO, R_WAVE[1])
        log_axis(ax.xaxis, R_ISCO, R_WAVE[1])
    top[0].set_ylabel('number of arms')
    fig.colorbar(im, ax=top, label='percent', pad=0.02, aspect=30, extend='both')

    def growth(ring, get):
        def inner(run):
            y, ok = get(run).astype(float), (run.r >= ring[0]) & (run.r < ring[1])
            late = run.t > run.par.get('TPUSH', 0.0) + 0.5
            n = max(int(round(T_ARMS / np.median(np.diff(run.t)))), 1)
            if late.sum() < 2 * n:
                raise Missing('run too short')
            t, y = window_means(run.t[late], np.mean(y[late][:, ok]**2, axis=1), n)
            return t, 100.0 * np.sqrt(y)
        return inner
    axs = grid[1].subgridspec(1, len(R_ARMS)).subplots(sharex=True)
    for ax, ring in zip(axs, R_ARMS):
        panel(ax, runs, growth(ring, lambda run: run.raw('uneven')), f'Unevenness, {ring[0]:g} to {ring[1]:g} $r_g$',
              'percent', log=True, name='all', extra=[('one arm', growth(ring, lambda run: run.raw('arms')[:, :, 0]))])
    time_axes(axs, runs)


@figure('tracer', lambda n: (9.0, 2.6 + 2.6 * n))
def plot_tracer(runs, fig):
    axs = fig.subplots(len(runs) + 1, 1, sharex=True)
    panel(axs[0], runs, lambda r: (r.tu, r.uniform('q_disk')), 'Mass Weighted Mean Tracer', r'$\langle q\rangle$',
          name='disk', extra=[('corona', lambda r: (r.tu, r.uniform('q_corona')))])
    axs[0].set_ylim(-0.03, 1.05)
    im = None
    for ax, run in zip(axs[1:], runs):
        try:
            q = run.uniform('q_mid')
            im = ax.pcolormesh(run.edges, run.re, q.T, vmin=0.0, vmax=1.0, cmap='viridis', rasterized=True)
            ax.set_yscale('log')
            ax.set_ylim(run.re[0], run.re[-1])
            log_axis(ax.yaxis, run.re[0], run.re[-1])
            ax.set_ylabel(r'$r\ /\ r_g$')
        except Missing as err:
            unavailable(ax, err)
        ax.set_title('Midplane Tracer' + (f', {run.label}' if len(runs) > 1 else ''), loc='left')
    time_axes(axs, runs, label=False)
    axs[-1].set_xlabel(r'$t\ /\ t_g$')
    if im is not None:
        fig.colorbar(im, ax=axs[1:], label=r'$q$', pad=0.01, aspect=30)


@figure('oscillation', lambda n: (10.0, 3.2 + 2.6 * n), flat=True)
def plot_oscillation(runs, fig):
    from matplotlib.colors import TwoSlopeNorm
    grid = fig.add_gridspec(len(runs) + 1, 3, height_ratios=[1.0] * (len(runs) + 1))
    axs = [fig.add_subplot(grid[0, k]) for k in range(3)]

    def get(x, y, shift=lambda W: slice(None)):
        def inner(run):
            W = run.wave
            if y not in W:
                raise Missing(W.get('why', W.get('why_speed', 'no phases')))
            return (W['f'] * 1e3 if x == 'f' else run.r), W[y]
        return inner
    if panel(axs[0], runs, get('f', 'spec'), 'Surface Density Spectrum', 'power', zero=True):
        axs[0].set_ylim(0.0, 1.08 * max(ln.get_ydata().max() for ln in axs[0].lines))
        axs[0].set_xlim(0.0, 12.0)
        axs[0].set_xticks(range(0, 13, 2))
    axs[0].set_xlabel(r'$f\ /\ 10^{-3}\,t_g^{-1}$')
    panel(axs[1], runs, get('r', 'rms'), 'Wave Amplitude', 'rms', zero=True)
    panel(axs[2], runs, get('r', 'delay'), 'Arrival Time', r'$\Delta t\ /\ t_g$')
    radius_axes(axs[1:], runs)

    maps, spread = [], []
    for k, run in enumerate(runs):
        ax = fig.add_subplot(grid[k + 1, :])
        try:
            W = run.wave
            last = W['t'] >= W['t'][-1] - 3000.0
            w = (run.r >= R_ISCO - 2.0) & (run.r <= R_WAVE[1])
            spread.append(np.percentile(np.abs(W['delta'][last][:, w]), 98))
            maps.append((ax, W['t'][last], run.r, W['delta'][last]))
        except Missing as err:
            unavailable(ax, err)
            ax.set_xticks([])
        ax.set_title('Surface Density Waves' + (f', {run.label}' if len(runs) > 1 else ''), loc='left')
    for ax, t, r, d in maps:
        ax.set_facecolor(EMPTY)
        im = ax.pcolormesh(t, r, d.T, norm=TwoSlopeNorm(0.0, -max(spread), max(spread)), cmap='RdBu_r',
                           shading='nearest', rasterized=True)
        ax.set_yscale('log')
        ax.set_ylim(r[0], r[-1])
        log_axis(ax.yaxis, r[0], r[-1])
        ax.set_ylabel(r'$r\ /\ r_g$')
        ax.set_xlabel(r'$t\ /\ t_g$')
        ax.ticklabel_format(axis='x', style='plain', useOffset=False)
        fig.colorbar(im, ax=ax, label=r'$\Sigma/\langle\Sigma\rangle - 1$', pad=0.01, extend='both')


def ring_width(run):
    """Median width of the rings at half of their height in cells, against radius."""
    from scipy.signal import find_peaks, peak_widths
    sigma = run.raw('sigma')[run.t >= run.waves_from]
    sigma = sigma / np.maximum(sigma.mean(axis=0), 1e-30)
    at, width = [], []
    for row in sigma[::max(len(sigma) // 1000, 1)]:
        peaks = find_peaks(row, prominence=RING_MIN)[0]
        at.append(run.r[peaks])
        width.append(peak_widths(row, peaks, rel_height=0.5)[0])
    return in_rings(run, np.concatenate(at), np.concatenate(width),
                    lambda w: np.median(w) if w.size >= 20 else np.nan)


def unevenness(run):
    """Part of the mean surface density that alternates from cell to cell, in percent, against radius."""
    s = run.raw('sigma')[run.t >= run.waves_from].astype(float).mean(axis=0)
    rough = 1.0 - 0.25 * (s[:-2] + 2.0 * s[1:-1] + s[2:]) / s[1:-1]
    return in_rings(run, run.r[1:-1], rough, lambda x: 100.0 * np.sqrt(np.mean(x**2)) if x.size else np.nan)


def in_rings(run, r, x, func):
    """A statistic of x in 14 logarithmic rings between the inner edge of the disk and the end of the wave region."""
    edges = np.geomspace(R_ISCO, min(R_WAVE[1], run.re[-1]), 15)
    return np.sqrt(edges[1:] * edges[:-1]), np.array([func(x[(r >= a) & (r < b)]) for a, b in zip(edges, edges[1:])])


def sliding(run, r0, span, func):
    """A statistic of the surface density at one radius in windows of the given length, four per length."""
    x, dt = run.raw('sigma')[:, run.at_radius(r0)].astype(float), np.median(np.diff(run.t))
    n = int(round(span / dt))
    if n < 16 or x.size < n:
        raise Missing('run too short')
    first = np.arange(0, x.size - n + 1, max(n // 4, 1))
    values = np.array([func(x[i:i + n] / x[i:i + n].mean(), dt) for i in first])
    if np.isfinite(values).sum() < 2:
        raise Missing('no regular waves')
    return 0.5 * (run.t[first] + run.t[first + n - 1]), values


def recurrence(x, dt):
    """Time after which the density repeats, from the first high peak of its autocorrelation."""
    from scipy.signal import detrend
    x = detrend(x)
    n = x.size
    c = np.fft.irfft(np.abs(np.fft.rfft(x, 2 * n))**2)[:n // 3] / (np.arange(n, n - n // 3, -1) / n)
    below = np.nonzero(c < 0)[0]
    if x.std() < 0.01 or below.size == 0:
        return np.nan
    late = np.arange(below[0] + 1, c.size - 1)
    peaks = late[(c[late] >= c[late - 1]) & (c[late] > c[late + 1]) & (c[late] > 0.3 * c[0])]
    if peaks.size == 0:
        return np.nan
    k = peaks[c[peaks] >= 0.6 * c[peaks].max()][0]
    return dt * (k + 0.5 * (c[k - 1] - c[k + 1]) / (c[k - 1] - 2.0 * c[k] + c[k + 1]))


@figure('waves', lambda n: (max(10.0, 2.0 + 4.0 * n), 10.0), flat=True)
def plot_waves(runs, fig):
    """Rings of the surface density over radius and time, and how well the grid resolves them."""
    grid = fig.add_gridspec(2, 1, height_ratios=[2.2, 1.0])
    top = grid[0].subgridspec(1, len(runs)).subplots(squeeze=False, sharex=True, sharey=True)[0]

    def get(run, k):
        sigma = run.raw('sigma')[k].astype(float)
        return sigma / sigma.mean(axis=0)
    draw_history(runs, fig, get, r'$\Sigma\ /\ \langle\Sigma\rangle$', R_ISCO, R_WAVE[1], top, T_RINGS,
                 vmin=0.0, vmax=3.0, cmap=dark_start('YlGnBu_r', dim=0.7))
    axs = grid[1].subgridspec(1, 2).subplots()
    panel(axs[0], runs, ring_width, 'Ring Width', 'cells', zero=True)
    panel(axs[1], runs, unevenness, 'Unevenness from Cell to Cell', 'percent', log=True)
    radius_axes(axs, runs)
    for ax in axs:
        ax.set_xlim(R_ISCO, R_WAVE[1])
        log_axis(ax.xaxis, R_ISCO, R_WAVE[1])


@figure('evolution', lambda n: (11.0, 5.5), flat=True)
def plot_evolution(runs, fig):
    """Strength and period of the waves over time."""
    axs = fig.subplots(2, len(R_RINGS), sharex=True)
    for (a, b), r0 in zip(axs.T, R_RINGS):
        panel(a, runs, lambda run: sliding(run, r0, 1000.0, lambda x, dt: 100.0 * x.std()), f'Swing at {r0:g} $r_g$',
              'percent', zero=True)
        panel(b, runs, lambda run: sliding(run, r0, 2000.0, recurrence), f'Period at {r0:g} $r_g$', r'$P\ /\ t_g$')
    time_axes(axs.flat, runs, label=False)
    for ax in axs[-1]:
        ax.set_xlabel(r'$t\ /\ t_g$')


@figure('height', lambda n: (2.0 + 4.0 * n, 5.0), only=lambda run: 'VPOW' in run.par)
def plot_height(runs, fig):
    """Disk height over radius and time where the viscosity follows it, a collapsed disk is dark."""
    top = max(np.nanpercentile(run.raw('hr')[:, run.r >= R_ISCO], 99) for run in runs)
    draw_history(runs, fig, lambda run, k: run.raw('hr')[k], r'$H/R$', R_ISCO, max(run.re[-1] for run in runs),
                 vmin=0.0, vmax=top, cmap='viridis')


def marked(run):
    """Whether the gas of two rings is followed with own tracers."""
    return 'TRC_IN' in run.carried if run.flat else 'tr3' in run.names[run.outs[0]]


@figure('rings', lambda n: (max(10.0, 2.0 + 4.0 * n), 10.0), only=marked, flat=True)
def plot_rings(runs, fig):
    """Share of the gas from two marked rings over radius and time, and how the rings move and spread."""
    from matplotlib.colors import LogNorm
    shown = [run for run in runs if marked(run)]
    grid = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 0.9])
    for row, (key, name, label) in enumerate((('q_inner', 'Inner Ring', r'$q_\mathrm{in}$'),
                                              ('q_outer', 'Outer Ring', r'$q_\mathrm{out}$'))):
        axs = grid[row].subgridspec(1, len(shown)).subplots(squeeze=False, sharex=True, sharey=True)[0]
        draw_history(shown, fig, lambda run, k: np.maximum(run.raw(key)[k].astype(float), 1e-6), label, R_ISCO, 20.0, axs,
                     extend='min', norm=LogNorm(1e-2, 1.0), cmap='viridis')
        for ax, run in zip(axs, shown):
            ax.set_title(name + (f', {run.label}' if len(runs) > 1 else ''), loc='left',
                         color=COLORS[runs.index(run)] if len(runs) > 1 else 'k')

    def moment(run, key, width):
        m = run.raw(key).astype(float)
        total = m.sum(axis=1)
        total = np.where(total > 0.0, total, np.nan)    # no gas is marked at first
        center = m @ run.r / total
        return run.t, np.sqrt(m @ run.r**2 / total - center**2) if width else center
    axs = grid[2].subgridspec(1, 2).subplots()
    for ax, width, title in zip(axs, (True, False), ('Width of the Rings', 'Center of the Rings')):
        panel(ax, runs, lambda run: moment(run, 'm_inner', width), title, r'$r\ /\ r_g$', name='inner', zero=width,
              extra=[('outer', lambda run: moment(run, 'm_outer', width))])
    time_axes(axs, runs)


@figure('hemispheres', lambda n: (11.0, 5.5), only=lambda run: run.hemi == 1)
def plot_hemispheres(runs, fig):
    """Bending of the disk and gas that crossed the equatorial plane, over time."""
    axs = fig.subplots(2, len(R_HALVES), sharex=True)

    def bending(run, k):
        w = run.raw('sigma')[:, k] * run.r[k]
        return run.t, 100.0 * np.sqrt(np.sum(w * run.raw('bend')[:, k].astype(float)**2, axis=1) / w.sum(axis=1))

    def crossed(run, k):
        return run.t, 100.0 * run.raw('m_other')[:, k].sum(axis=1) / run.raw('m_disk')[:, k].sum(axis=1)
    for (a, b), (lo, hi) in zip(axs.T, R_HALVES):
        for ax, func, title, log in ((a, bending, 'Bending over Height', True), (b, crossed, 'Gas from the Other Side', False)):
            panel(ax, runs, lambda run: func(run, (run.r >= lo) & (run.r < hi)), f'{title}, {lo:g} to {hi:g} $r_g$',
                  'percent', log=log, zero=not log)
    time_axes(axs.flat, runs, label=False)
    for ax in axs[-1]:
        ax.set_xlabel(r'$t\ /\ t_g$')


def disk_surface(run, q, k):
    """Angles of the upper and lower disk surface at one radius, where the tracer falls to one half."""
    inside, n = q[k] > DISK_MIN, run.th.size
    if not inside[run.mid]:
        return 0.5 * np.pi, 0.5 * np.pi
    out = []
    for step in (-1, 1):
        j = run.mid
        while 0 <= j + step < n and inside[j + step]:
            j += step
        i = min(max(j + step, 0), n - 1)
        w = (q[k, j] - DISK_MIN) / (q[k, j] - q[k, i]) if i != j else 0.0
        out.append(run.th[j] + w * (run.th[i] - run.th[j]))
    return out


def soft_colors():
    """Blue to red with a warm and light middle that differs from the white background."""
    from matplotlib.colors import LinearSegmentedColormap
    colors = '#2b5f8c', '#5b93bf', '#b3cbdc', '#f3eee3', '#e3b3a0', '#cc6055', '#a32a2a'
    return LinearSegmentedColormap.from_list('soft', colors, N=512)


def disk_section(ax, run, q, field, lo, hi, fill=False, **look):
    """
    Map of a field inside the disk surface from the tracer q, returns the image and the height it needs.
    With fill, cells cut by the surface look like the last ones inside.
    """
    from matplotlib.patches import Polygon
    k = np.nonzero((run.re[1:] > lo) & (run.re[:-1] < hi))[0]
    k = np.arange(max(k[0] - 1, 0), min(k[-1] + 2, run.r.size))
    surface = np.array([disk_surface(run, q, n) for n in k])
    for n, (up, low) in zip(k, surface):
        inside = np.nonzero((run.th >= up) & (run.th <= low))[0]
        if fill and inside.size:
            field[n, :inside[0]], field[n, inside[-1]:] = field[n, inside[0]], field[n, inside[-1]]
    x, z = run.r[k, None] * np.sin(surface), run.r[k, None] * np.cos(surface)
    edges = run.re[k[0]:k[-1] + 2, None]
    im = ax.pcolormesh(edges * np.sin(run.the), edges * np.cos(run.the), field[k], rasterized=True, **look)
    outline = np.concatenate([np.c_[x[:, 0], z[:, 0]], np.c_[x[::-1, 1], z[::-1, 1]]])
    im.set_clip_path(ax.add_patch(Polygon(outline, fc='none', ec='none')))
    ax.plot(x, z, color='0.25', lw=0.8)
    ax.set_ylabel(r'$z\ /\ r_g$')
    return im, 1.07 * np.abs(z[(run.r[k] >= lo) & (run.r[k] <= hi)]).max()


@figure('mixing', lambda n: (12.0, 1.1 + 2.1 * n), only=lambda run: run.hemi == 1, legend=False)
def plot_mixing(runs, fig):
    """
    Disk gas from above the plane in the last output, and its mean in one ring over height and time. Runs
    with one hemisphere are left out. The titles name the runs, as their colors have another meaning here.
    """
    from matplotlib.ticker import MaxNLocator, MultipleLocator
    named, runs = len(runs) > 1, [run for run in runs if run.hemi == 1]
    fig.set_figheight(1.1 + 2.1 * len(runs))
    look = dict(vmin=0.0, vmax=100.0, cmap=soft_colors())
    lo, hi = R_ISCO, R_WAVE[1]
    axs = fig.subplots(len(runs), 2, squeeze=False, sharex='col', width_ratios=(1.75, 1.0))
    im, top, start = None, 0.0, []
    for (a, b), run in zip(axs, runs):
        name = f', {run.label}' if named else ''
        a.set_title(f'Gas from above the Plane at t = {run.t[-1]:.0f}{name}', loc='left')
        b.set_title(f'Mean from {R_MIX[0]:g} to {R_MIX[1]:g} $r_g${name}', loc='left')
        try:
            mix = run.raw('mix')
            marked = np.isfinite(mix[:, 0])
            if marked.sum() < 2:
                raise Missing('gas is not marked yet')
        except Missing as err:
            unavailable(a, err)
            unavailable(b, err)
            continue

        F = run.frame(run.outs[-1])
        q = np.clip(F['tr1'], 0.0, 1.0)
        share = 100.0 * np.clip(F['tr2'] / np.maximum(q, 1e-30), 0.0, 1.0)
        im, height = disk_section(a, run, q, share, lo, hi, True, **look)
        top = max(top, height)
        for v in R_MIX:
            a.axvline(v, 0.0, 0.06, color='0.25', lw=1.2)

        t = run.t[marked]
        edges = np.concatenate([t[:1], 0.5 * (t[1:] + t[:-1]), t[-1:]])
        height = run.raw('mix_h')[marked].mean()
        b.set_facecolor(EMPTY)
        b.pcolormesh(edges, (0.5 * np.pi - run.the) / height, mix[marked].T, **look)
        b.set_ylim(-2.0, 2.0)
        b.set_ylabel(r'$z\ /\ H$')
        start.append(t[0])
    axs[-1, 0].set_xlabel(r'$R\ /\ r_g$')
    axs[-1, 1].set_xlabel(r'$t\ /\ t_g$')
    axs[-1, 0].set_xlim(lo, hi)
    axs[-1, 0].xaxis.set_major_locator(MultipleLocator(2.0))
    axs[-1, 1].set_xlim(min(start or [run.t[0] for run in runs]), max(run.t[-1] for run in runs))
    axs[-1, 1].xaxis.set_major_locator(MaxNLocator(5, steps=[1, 2, 5, 10]))
    if im is not None:
        for a in axs[:, 0]:
            if a.collections:
                a.set_ylim(-top, top)
        bar = fig.colorbar(im, ax=axs, location='bottom', label='percent', aspect=55, shrink=0.6, pad=0.02)
        bar.set_ticks(range(0, 101, 25))
        bar.ax.minorticks_off()


def columns(run, key, relative=False):
    """
    Narrow and steady part of a radial profile over time, means over T_FLOW without the smooth part,
    which is a parabola fitted over 12 disk heights around each radius.
    """
    if run.tu[-1] - run.tu[0] < 1.5 * T_FLOW:
        raise Missing('run too short')
    t, X = smooth(run, run.uniform(key), T_FLOW)
    width = np.maximum(6.0 * run.r * run.raw('hr').mean(axis=0), 0.8)
    S = np.zeros((run.r.size, run.r.size))
    for i, (r, w) in enumerate(zip(run.r, width)):
        if r < 0.8 * R_FLOW[0][0]:
            continue
        k = np.nonzero(np.abs(run.r - r) < w)[0]
        S[i, k] = np.linalg.pinv(np.vander((run.r[k] - r) / w, 3))[2]
    smoothed = X @ S.T
    return t, (X - smoothed) / (np.maximum(smoothed, 1e-30) if relative else 1.0)


@figure('overturning', lambda n: (11.0, 5.5), only=lambda run: run.hemi == 1)
def plot_overturning(runs, fig):
    """Gas that steadily rises and sinks in narrow columns, alike in both halves, and the density stripes it leaves."""
    axs = fig.subplots(2, len(R_FLOW), sharex=True)
    kept = {}

    def strength(run, key, lo, hi):
        if run.hemi == 2:
            raise Missing('only one hemisphere')
        if (run, key) not in kept:
            kept[run, key] = columns(run, key, relative=key == 'sigma')
        t, X = kept[run, key]
        return t, 100.0 * np.sqrt(np.mean(X[:, (run.r >= lo) & (run.r < hi)]**2, axis=1))
    for pair, (lo, hi) in zip(axs.T, R_FLOW):
        for ax, key, title, unit in ((pair[0], 'lift', 'Overturning', 'percent of the sound speed'),
                                     (pair[1], 'sigma', 'Density Stripes', 'percent')):
            panel(ax, runs, lambda run: strength(run, key, lo, hi), f'{title}, {lo:g} to {hi:g} $r_g$', unit, log=True)
    time_axes(axs.flat, runs, label=False)
    for ax in axs[-1]:
        ax.set_xlabel(r'$t\ /\ t_g$')


@figure('flow', lambda n: (12.0, 1.1 + 2.1 * n), only=lambda run: run.hemi == 1, legend=False)
def plot_flow(runs, fig):
    """Mean vertical flow in the disk at the end of the runs, laid out like the mixing."""
    from matplotlib.ticker import MultipleLocator
    named, runs = len(runs) > 1, [run for run in runs if run.hemi == 1]
    fig.set_figheight(1.1 + 2.1 * len(runs))
    lo, hi = R_FLOW[0][0] - 2.0, R_FLOW[-1][1]
    fields, peak = [], 0.0
    for run in runs:
        outs = run.outs[run.t > run.t[-1] - T_FLOW]
        outs = outs[np.unique(np.linspace(0, outs.size - 1, N_MAPS).astype(int))]
        mass = flux = tracer = 0.0
        for n in outs:
            F = run.frame(n)
            m = F['rho'] * np.clip(F['tr1'], 0.0, 1.0)
            mass, flux, tracer = mass + m, flux - m * F['vx2'], tracer + F['tr1'] / outs.size
        angle = 0.5 * np.pi - run.th
        height = np.sqrt(np.sum(mass * run.dth * angle**2, axis=1) / np.maximum(np.sum(mass * run.dth, axis=1), 1e-30))
        sound = run.r * height / (np.sqrt(run.r) * np.maximum(run.r - 2.0, 1e-3))
        v = 100.0 * flux / np.maximum(mass, 1e-30) / np.maximum(sound, 1e-30)[:, None]
        inside = (np.abs(angle) < height[:, None]) & ((run.r > lo) & (run.r < hi))[:, None]
        peak = max(peak, np.percentile(np.abs(v[inside]), 98))
        fields.append((np.clip(tracer, 0.0, 1.0), v, outs))
    step = 10.0**np.floor(np.log10(max(peak, 0.1)))
    peak = step * min((m for m in (1.0, 2.0, 5.0, 10.0) if m * step >= peak), default=10.0)
    axs, top = fig.subplots(len(runs), 1, squeeze=False, sharex=True, sharey=True)[:, 0], 0.0
    for ax, run, (q, v, outs) in zip(axs, runs, fields):
        im, height = disk_section(ax, run, q, v, lo, hi, vmin=-peak, vmax=peak, cmap=soft_colors())
        top = max(top, height)
        span = f'{run.time[outs[0]]:.0f} to {run.t[-1]:.0f}'
        ax.set_title(f'Mean Vertical Flow, t = {span}' + (f', {run.label}' if named else ''), loc='left')
    axs[-1].set_xlabel(r'$R\ /\ r_g$')
    axs[-1].set_xlim(lo, hi)
    axs[-1].set_ylim(-top, top)
    axs[-1].xaxis.set_major_locator(MultipleLocator(2.0))
    fig.colorbar(im, ax=axs, location='bottom', label='percent of the sound speed, upwards is red', extend='both',
                 aspect=55, shrink=0.6, pad=0.02)


def magnetic(run):
    return 'Bx3' in run.names[run.outs[-1]]


@figure('buildup', lambda n: (11.0, 3.2 + 2.6 * n), only=magnetic)
def plot_buildup(runs, fig):
    """
    Growth of the magnetic field in the disk, over radius and time and at three radii, from shortly before it is
    there. Runs without a field have no map.
    """
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import FixedLocator
    shown = [run for run in runs if magnetic(run)]
    fig.set_figheight(3.2 + 2.6 * len(shown))
    grid = fig.add_gridspec(len(shown) + 1, 1)
    axs = grid[:-1].subgridspec(len(shown), 1).subplots(squeeze=False, sharex=True)[:, 0]
    unit = r'$B^2\ /\ 2p$'
    for ax, run in zip(axs, shown):
        ax.set_facecolor(EMPTY)
        edges = np.concatenate([run.t[:1], 0.5 * (run.t[1:] + run.t[:-1]), run.t[-1:]])
        im = ax.pcolormesh(edges, run.re, run.raw('field').T, norm=LogNorm(1e-3, 10.0), cmap=dark_start('inferno', skip=0.1),
                           rasterized=True)
        ax.set_title('Magnetic over Total Pressure' + (f', {run.label}' if len(runs) > 1 else ''), loc='left',
                     color=COLORS[runs.index(run)] if len(runs) > 1 else 'k')
        ax.set_yscale('log')
        ax.set_ylim(*R_FIELD)
        log_axis(ax.yaxis, *R_FIELD)
        ax.yaxis.set_major_locator(FixedLocator([7.0, 10.0, 15.0, 20.0, 30.0, 40.0]))
        ax.set_ylabel(r'$r\ /\ r_g$')
    begin = min(run.t[np.isfinite(run.raw('field')).any(axis=1)].min(initial=run.t[-1]) for run in shown)
    span = max(begin - BEFORE, min(run.t[0] for run in shown)), max(run.t[-1] for run in shown)
    axs[-1].set_xlim(*span)
    axs[-1].set_xlabel(r'$t\ /\ t_g$')
    fig.colorbar(im, ax=axs, label=unit, pad=0.01, aspect=18 * len(shown), extend='both')

    def strength(run, r0, span=None):
        y = run.raw('field')[:, run.at_radius(r0)].astype(float)
        if span is None:
            return run.t, y
        there = np.nonzero(np.isfinite(y))[0]
        if there.size < 2:
            raise Missing('no field yet')
        t, y = run.t[there], y[there]
        near = np.abs(run.t[:, None] - t) <= 0.5 * span * (1.0 + 1e-6)
        whole = (run.t >= t[0] + 0.5 * span) & (run.t <= t[-1] - 0.5 * span)
        return run.t, np.where(whole, near @ y / np.maximum(near.sum(axis=1), 1), np.nan)
    axs = grid[-1].subgridspec(1, len(R_RINGS)).subplots(sharex=True)
    for ax, r0 in zip(axs, R_RINGS):
        panel(ax, runs, lambda run: strength(run, r0, T_FIELD), f'Ratio at {r0:g} $r_g$', unit, log=True,
              extra=[('outputs', lambda run: strength(run, r0))], name='mean', ref=1.0)
    lo, hi = min(ax.get_ylim()[0] for ax in axs), max(ax.get_ylim()[1] for ax in axs)
    time_axes(axs, runs)
    for ax in axs:
        ax.set_xlim(*span)
        ax.set_ylim(lo, hi)
        log_axis(ax.yaxis, lo, hi)


@figure('fields', lambda n: (10.0, 0.9 + 2.9 * n), only=magnetic)
def plot_fields(runs, fig):
    """
    Mean polar and azimuthal field over the averaging window, as their pressure over the total one with the sign of
    the field. The lines follow the field in the R-z plane, with the same flux between two of them in all runs.
    """
    from matplotlib.colors import SymLogNorm
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    shown, kept = [run for run in runs if magnetic(run)], {}
    fig.set_figheight(0.9 + 2.9 * len(shown))
    for run in shown:
        outs = run.outs[run.t >= run.window[0]]
        outs = outs[np.unique(np.linspace(0, outs.size - 1, N_MAPS).astype(int))]
        polar = around = pressure = flux = 0.0
        for n in outs:
            F = run.frame(n)
            polar, around = polar + F['Bx2'] * np.abs(F['Bx2']) / 2.0, around + F['Bx3'] * np.abs(F['Bx3']) / 2.0
            pressure = pressure + F['prs'] + F['enr'] / 3.0
            flux = flux + F['Bx1s'] * run.re[:, None]**2 * -np.diff(np.cos(run.the)) / outs.size
        if not np.any(polar):
            raise Missing(f'{run.label}: no field yet')
        kept[run] = (polar / pressure, around / pressure), np.pad(np.cumsum(flux, axis=1), ((0, 0), (1, 0)))
    half = {run: np.argmin(np.abs(run.the - 0.5 * np.pi)) for run in shown}
    step = max(abs(np.interp(R_FIELD[1], run.re, kept[run][1][:, half[run]])) for run in shown) / N_LINES

    def lines(run):
        flux = kept[run][1]
        return flux, step * (np.arange(np.floor(flux.min() / step), np.ceil(flux.max() / step)) + 0.5)
    norm = SymLogNorm(FIELD_MIN, vmin=-10.0, vmax=10.0, base=10)
    bars = draw_maps(shown, fig, lambda run: kept[run][0], (norm, norm), (soft_colors(), soft_colors()),
                     (r'Mean Polar Field $\pm B_\theta^2\ /\ 2p$', r'Mean Azimuthal Field $\pm B_\varphi^2\ /\ 2p$'),
                     map_size(shown), lines, 'both')
    for ax, run in zip(fig.axes, np.repeat(shown, 2)):
        image_axes(ax, run, runs)
    for bar in bars:
        powers = 10.0**np.arange(np.log10(FIELD_MIN), 1.5)
        bar.ax.xaxis.set_major_locator(FixedLocator([*-powers[::-1], 0.0, *powers]))
        bar.ax.xaxis.set_minor_locator(NullLocator())
        bar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:g}'.replace('-', '\N{MINUS SIGN}')))


def draw(runs, folder):
    style()
    import matplotlib.pyplot as plt
    folder.mkdir(parents=True, exist_ok=True)
    for name, size, only, legend, flat, func in FIGURES:
        if not any(map(only, runs)) or any(run.flat for run in runs) and not flat:
            continue
        fig = plt.figure(figsize=size(len(runs)), layout='constrained')
        fig.get_layout_engine().set(h_pad=0.06, w_pad=0.06)
        try:
            func(runs, fig)
            if len(runs) > 1 and legend:
                run_legend(fig, runs)
            round_ticks(fig)
            fig.savefig(folder / f'{name}.png', bbox_inches='tight', pad_inches=0.08)
        except Exception as err:
            print(f'figure {name} failed: {type(err).__name__}: {err}', file=sys.stderr)
        plt.close(fig)


# ------------------------------------------------------------------ main

def by_name(path):
    """Sort key, alphabetical with numbers by value, so that v1.9 comes before v1.10."""
    parts = re.split(r'(\d+)', path.name.lower())
    return [int(v) if k % 2 else v for k, v in enumerate(parts)], str(path)


def family(path):
    """Name before the dot, v1 for v1.0 and u2 for u2.1, empty for all other names."""
    return path.name.partition('.')[0] if re.fullmatch(r'[a-z]\d+(\.\d+)+', path.name) else ''


def versions(name=None):
    """All directories v1.0, v1.1, u1.0, ... next to this file that contain outputs, or only those of one family."""
    paths = [p for p in Path(__file__).resolve().parent.iterdir() if p.is_dir() and family(p) and name in (None, family(p))]
    found = [p for p in paths if (p / 'dbl.out').exists() and any(p.glob('data.*.dbl'))]
    for p in sorted(set(paths) - set(found), key=by_name):
        print(f'{p.name}: no outputs, skipped', file=sys.stderr)
    return found


def select(names):
    """Run directories from the arguments, a family stands for all of its runs and other files are left out."""
    paths = []
    for name in names:
        path = Path(name)
        if path.is_file():
            print(f'{name}: no directory, skipped', file=sys.stderr)
        elif not path.exists() and re.fullmatch(r'[a-z]\d+', name):
            paths += versions(name)
        else:
            paths.append(path)
    return paths


def report(paths, a, quiet, fresh, cache):
    """Summary and plots of one group of runs, those in fresh are not reduced again by --rebuild."""
    if len(paths) > len(COLORS):
        sys.exit(f'at most {len(COLORS)} runs at once')
    parent = Path(os.path.commonpath([path.parent for path in paths]))
    runs = [Run(path, a.tmax, a.steady, a.rebuild and path not in fresh, not a.dry, cache) for path in paths]
    if len({run.label for run in runs}) < len(runs):
        for run in runs:
            run.label = str(run.path.relative_to(parent))
    exact = all(run.has_budget for run in runs)
    for run in runs:
        run.exact = exact

    text = summary(runs)
    if a.dry or not quiet:
        print(text, end='')
    if a.dry:
        return
    name = '_'.join(run.label.replace(os.sep, '-') for run in runs)
    out = a.out or (paths[0] if len(runs) == 1 else parent / 'comparison' / name)
    out.mkdir(parents=True, exist_ok=True)
    (out / 'summary.txt').write_text(text)
    draw(runs, out / 'plots')
    print(f'{"" if quiet else chr(10)}written to {os.path.relpath(out)}/', flush=True)


def analyse(paths, a, quiet=False, fresh=()):
    """One run on its own, with its own analysis.py if there is one, or several runs side by side."""
    own = len(paths) == 1 and (paths[0] / 'analysis.py').is_file()
    with entries(paths[0] / 'analysis.py' if own else None):
        report(paths, a, quiet, fresh, CACHE_OWN if own else CACHE)
    return own


def main():
    p = argparse.ArgumentParser(description='Summary and plots of one or several PLUTO disk runs.')
    p.add_argument('runs', nargs='*', help='run directories or families, with --all, --pairs or --steps every run if none are given')
    p.add_argument('--all', action='store_true', help='analyse every run on its own')
    p.add_argument('--pairs', action='store_true', help='compare every combination of two runs of a family')
    p.add_argument('--steps', action='store_true', help='compare every run with the next one of its family')
    p.add_argument('--print', dest='dry', action='store_true', help='only print the summary, write nothing')
    p.add_argument('--tmax', type=float, help='ignore outputs after this time')
    p.add_argument('--steady', type=float, help='start of the averages instead of the relaxation test')
    p.add_argument('--out', type=Path, help='output directory')
    p.add_argument('--rebuild', action='store_true', help='reduce all outputs again')
    a = p.parse_args()

    batch = a.all or a.pairs or a.steps
    if not batch and not a.runs:
        p.error('give at least one run directory, --all, --pairs or --steps')
    if batch and a.out:
        p.error('--out only works for a single analysis')
    paths = sorted({Path(path).resolve() for path in (select(a.runs) if a.runs else versions())}, key=by_name)
    if not batch:
        if not paths:
            sys.exit('no runs found')
        analyse(paths, a)
        return

    jobs = [[path] for path in paths] if a.all else []
    for name in dict.fromkeys(map(family, paths)):
        group = [path for path in paths if family(path) == name]
        if a.pairs:
            jobs += [list(pair) for pair in combinations(group, 2)]
        elif a.steps:
            jobs += [list(pair) for pair in zip(group, group[1:])]
    if not jobs:
        sys.exit('nothing to do, comparisons need two runs of the same family')
    failed, fresh = [], set()
    for job in jobs:
        try:
            own = analyse(job, a, quiet=True, fresh=fresh)
            if not own and not a.dry and a.tmax is None:
                fresh.update(job)
        except (Exception, SystemExit) as err:
            failed.append(' '.join(path.name for path in job))
            print(f'{failed[-1]} failed: {err}', file=sys.stderr)
    if failed:
        sys.exit(f'{len(failed)} of {len(jobs)} failed: ' + ', '.join(failed))


if __name__ == '__main__':
    main()

