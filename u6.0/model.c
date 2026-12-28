/* Disk of rings in the PW potential, used by model.py. Every ring has a surface density S, a half thickness h and its
   speed W, and M layers of equal mass with a radial velocity u, an orbital velocity v and a radiation energy E each.
   The density is even over the height. Mass, u and r v by MUSCL and HLL with RK2, exchange between the layers
   implicit. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define ML 16
#define CD(q, i) (((q)[(i) + 1] - (q)[(i) - 1]) / (r[(i) + 1] - r[(i) - 1]))
#define SQ(x) ((x) * (x))

typedef struct {
  double *S, *h, *W, *u[ML], *v[ML], *E[ML];
} State;

static _Thread_local int n, M, m;
static _Thread_local const double *re, *r, *nu, *S0, *src;
static _Thread_local double kappa, adv, floor_cs, X, step;

static double lim(double a, double b) { return a * b > 0 ? 2 * a * b / (a + b) : 0; }
static double slope(const double *q, int i) {
  return lim((q[i] - q[i - 1]) / (r[i] - r[i - 1]), (q[i + 1] - q[i]) / (r[i + 1] - r[i]));
}

/* share of the usual friction per mass: 1 if it follows the density, for X = 0 as with the density S0 from r = 8 to
 * 25 */
static double share(int i, double S) {
  double x = r[i], k = x < 7 || x > 30 ? 0 : x < 8 ? x - 7 : x > 25 ? (30 - x) / 5 : 1;
  return 1 + (1 - X) * k * (fmin(S0[i] / S, 10) - 1);
}

/* derivative along r, taken from the side the flow a comes from */
static double upwind(const double *q, int i, double a) {
  double d = re[i + 1] - re[i];
  if (a > 0)
    return (q[i] + slope(q, i) * (re[i + 1] - r[i]) - q[i - 1] - (i > 1 ? slope(q, i - 1) : 0) * (re[i] - r[i - 1])) /
           d;
  return (q[i + 1] - (i < m - 2 ? slope(q, i + 1) : 0) * (r[i + 1] - re[i + 1]) - q[i] +
          slope(q, i) * (r[i] - re[i])) /
         d;
}

/* radiation energy of ring i at height z, linear in z^2 between the layers and zero at the surface */
static double at_height(const State *s, int i, double z) {
  double q = z * z, h = s->h[i], a = 0, b = 0, ea = 0, eb = 0;
  int j;
  for (j = 0; j < M; j++) {
    a = b;
    ea = eb;
    b = SQ(h * (j + .5) / M);
    eb = s->E[j][i];
    if (q < b) break;
  }
  if (j == M) return q >= h * h ? 0 : eb * (h * h - q) / (h * h - b);
  if (j > 0) return ea + (eb - ea) * (q - a) / (b - a);
  return fmin(2 * eb, eb + (eb - (M > 1 ? s->E[1][i] : 0)) * (b - q) / (SQ(1.5 * h / M) - b + 1e-30));
}

static double pressure(const State *s, int i) {
  double P = 0;
  for (int j = 0; j < M; j++) P += s->E[j][i];
  return 2 * s->h[i] * P / (3 * M);
}

/* free outflow at both edges */
static void ghosts(State *s) {
  for (int e = 0; e < 4; e++) {
    int g = e < 2 ? e : n + e, k = e < 2 ? 2 : n + 1;
    double x = r[g] / r[k];
    s->S[g] = s->S[k];
    s->h[g] = s->h[k] * x;
    s->W[g] = s->W[k];
    for (int j = 0; j < M; j++) {
      s->u[j][g] = e < 2 ? fmin(s->u[j][k], 0) : fmax(s->u[j][k], 0);
      s->v[j][g] = s->v[j][k] * (e < 2 ? 1 / x : 1 / sqrt(x));
      s->E[j][g] = s->E[j][k];
    }
  }
}

static void rhs(State *s, State *d) {
  static _Thread_local double *cs, *mu, *D[ML], *fm[ML], *fu[ML], *fl[ML], *om[ML], *Pr[ML], *dF[ML], *A[ML];
  static _Thread_local int size;
  if (size != m * M) {
    size = m * M;
    cs = calloc(m, 8);
    mu = calloc(m, 8);
    for (int j = 0; j < M; j++) {
      D[j] = calloc(m, 8);
      fm[j] = calloc(m, 8);
      fu[j] = calloc(m, 8);
      fl[j] = calloc(m, 8);
      om[j] = calloc(m, 8);
      Pr[j] = calloc(m, 8);
      dF[j] = calloc(m, 8);
      A[j] = calloc(m, 8);
    }
  }
  const double *S = s->S, *h = s->h, *W = s->W;
  ghosts(s);
  for (int i = 0; i < m; i++) {
    cs[i] = 1.1 * sqrt((4. / 3 * adv + floor_cs) * pressure(s, i) / S[i]);
    mu[i] = nu[i] * S[i] * share(i, S[i]);
  }

  /* fluxes of mass, radial and orbital motion with friction along r */
  for (int j = 0; j < M; j++) {
    const double *u = s->u[j], *v = s->v[j];
    for (int i = 1; i < m - 1; i++) D[j][i] = CD(u, i) + u[i] / r[i] + W[i] / h[i];
    D[j][0] = D[j][1];
    D[j][m - 1] = D[j][m - 2];
    for (int i = 2; i <= n + 2; i++) {
      double a = re[i] - r[i - 1], b = re[i] - r[i], p = i > 1 ? 1 : 0, q = i < n + 3 ? 1 : 0;
      double SL = S[i - 1] + p * slope(S, i - 1) * a, uL = u[i - 1] + p * slope(u, i - 1) * a,
             vL = v[i - 1] + p * slope(v, i - 1) * a;
      double SR = S[i] + q * slope(S, i) * b, uR = u[i] + q * slope(u, i) * b, vR = v[i] + q * slope(v, i) * b;
      double l = fmin(0, fmin(uL - cs[i - 1], uR - cs[i])), k = fmax(0, fmax(uL + cs[i - 1], uR + cs[i])),
             g = 1 / (k - l + 1e-30);
      double dr = r[i] - r[i - 1], m2 = .5 * (mu[i] + mu[i - 1]);
      fm[j][i] = (k * SL * uL - l * SR * uR + l * k * (SR - SL)) * g;
      fu[j][i] = (k * SL * uL * uL - l * SR * uR * uR + l * k * (SR * uR - SL * uL)) * g -
                 2 * m2 * ((u[i] - u[i - 1]) / dr - (D[j][i] + D[j][i - 1]) / 6);
      fl[j][i] = re[i] * (k * SL * uL * vL - l * SR * uR * vR + l * k * (SR * vR - SL * vL)) * g -
                 m2 * re[i] * re[i] * (v[i] / r[i] - v[i - 1] / r[i - 1]) / dr;
    }
  }
  for (int i = 2; i < n + 2; i++) {
    double q = 1 / (r[i] * (re[i + 1] - re[i])), rho = S[i] / (2 * h[i]), a = r[i] - r[i - 1], b = r[i + 1] - r[i],
           mean = 0, o = 0;
    /* mass exchange om that keeps the same mass in every layer */
    for (int j = 0; j < M; j++) {
      A[j][i] = (re[i + 1] * fm[j][i + 1] - re[i] * fm[j][i]) * q;
      mean += A[j][i] / M;
    }
    for (int j = 0; j < M; j++) {
      o += (mean - A[j][i]) / M;
      om[j][i] = j < M - 1 ? o : 0;
    }
    d->S[i] = src[i] - mean;
    /* pressure gradient and flux limited diffusion of radiation at fixed height */
    for (int j = 0; j < M; j++) {
      double z = h[i] * (j + .5) / M, e = s->E[j][i], el = at_height(s, i - 1, z), er = at_height(s, i + 1, z),
             gl = (e - el) / a, gr = (er - e) / b;
      double rl = .5 * (rho + (z < h[i - 1] ? S[i - 1] / (2 * h[i - 1]) : 0)),
             rr = .5 * (rho + (z < h[i + 1] ? S[i + 1] / (2 * h[i + 1]) : 0));
      double ll = fmin(1 / (3 * kappa * rl + 1 / h[i] + 2 * fabs(gl) / (e + el)), .2 * a * a / step),
             lr = fmin(1 / (3 * kappa * rr + 1 / h[i] + 2 * fabs(gr) / (e + er)), .2 * b * b / step);
      Pr[j][i] = (er - el) / 3 / (a + b);
      dF[j][i] = -(re[i + 1] * lr * gr - re[i] * ll * gl) * q;
    }
  }
  for (int i = 2; i < n + 2; i++) {
    double x = r[i], q = 1 / (x * (re[i + 1] - re[i])), N = mu[i] / S[i], a = h[i] / M, rho = S[i] / (2 * h[i]),
           Wr = CD(W, i), hr = CD(h, i), Um = 0, Dm = 0, shear = 0;
    /* height: pressure against gravity, friction of the breathing motion */
    for (int j = 0; j < M; j++) {
      Um += s->u[j][i] / M;
      Dm += D[j][i] / M;
    }
    for (int j = 0; j < M - 1; j++)
      shear += 3. * (j + 1) / M *
               ((s->u[j + 1][i + 1] - s->u[j][i + 1]) / h[i + 1] * mu[i + 1] -
                (s->u[j + 1][i - 1] - s->u[j][i - 1]) / h[i - 1] * mu[i - 1]) /
               (r[i + 1] - r[i - 1]) / S[i];
    double side = (re[i + 1] * (W[i + 1] - W[i]) / (r[i + 1] - r[i]) * .5 * (mu[i] + mu[i + 1]) -
                   re[i] * (W[i] - W[i - 1]) / (r[i] - r[i - 1]) * .5 * (mu[i] + mu[i - 1])) *
                  q / S[i];
    d->h[i] = W[i] - Um * upwind(h, i, Um);
    d->W[i] = -Um * upwind(W, i, Um) + 3 * pressure(s, i) / (S[i] * h[i]) - h[i] / (x * SQ(x - 2)) +
              2 * N * (Dm - W[i] / h[i]) / h[i] + side + shear;
    for (int j = 0; j < M; j++) {
      const double *u = s->u[j], *v = s->v[j], *E = s->E[j];
      int top = j == M - 1;
      double o1 = om[j][i], o0 = j ? om[j - 1][i] : 0, zt = fmax(-1, fmin(1, hr * (j + 1) / M)),
             zb = j ? fmax(-1, fmin(1, hr * j / M)) : 0;
      double ut = top ? 0 : (o1 > 0 ? u : s->u[j + 1])[i], ub = j ? (o0 > 0 ? s->u[j - 1] : u)[i] : 0;
      double vt = top ? 0 : (o1 > 0 ? v : s->v[j + 1])[i], vb = j ? (o0 > 0 ? s->v[j - 1] : v)[i] : 0;
      d->u[j][i] = -(re[i + 1] * fu[j][i + 1] - re[i] * fu[j][i]) * q - M * (o1 * ut - o0 * ub) -
                   S[i] * Pr[j][i] / rho + S[i] * (v[i] * v[i] / x - 1 / SQ(x - 2)) -
                   2 * N * S[i] * (u[i] / x - D[j][i] / 3) / x + src[i] * u[i] +
                   2 * M * rho * N * Wr * ((top ? 0 : j + 1) - j) / M;
      d->v[j][i] =
          -(re[i + 1] * fl[j][i + 1] - re[i] * fl[j][i]) * q - M * x * (o1 * vt - o0 * vb) + src[i] * x * v[i];
      /* radiation energy: motion with the share adv carried by the gas, heating by friction, diffusion */
      double Ez = ((top ? 0 : s->E[j + 1][i]) - (j ? s->E[j - 1][i] : E[i])) / (top ? 1.5 * a : 2 * a);
      double w = W[i] * (j + .5) / M + (u[i] - Um) * .5 * (zt + zb) - .25 * (o1 + o0) / rho;
      double uz = 0, vz = 0;
      if (!top) {
        uz += .5 * (s->u[j + 1][i] - u[i]) / a;
        vz += .5 * (s->v[j + 1][i] - v[i]) / a;
      }
      if (j) {
        uz += .5 * (u[i] - s->u[j - 1][i]) / a;
        vz += .5 * (v[i] - s->v[j - 1][i]) / a;
      }
      if (top) {
        uz = j ? .5 * (u[i] - s->u[j - 1][i]) / a : 0;
        vz = j ? .5 * (v[i] - s->v[j - 1][i]) / a : 0;
      }
      double heat = N * rho *
                    (SQ(CD(v, i) - v[i] / x) + vz * vz + SQ(uz + Wr * (j + .5) / M) +
                     2 * (SQ(CD(u, i)) + SQ(u[i] / x) + SQ(W[i] / h[i]) - SQ(D[j][i]) / 3));
      d->E[j][i] = (1 - 4 * adv) / 3 * (3 * u[i] * Pr[j][i] + w * Ez) + d->h[i] * (j + .5) / M * Ez -
                   4. / 3 * adv * E[i] * D[j][i] + heat - dF[j][i];
    }
  }
}

static void solve(int k, double *a, double *b, double *c, double *x) {
  for (int j = 1; j < k; j++) {
    double q = a[j] / b[j - 1];
    b[j] -= q * c[j - 1];
    x[j] -= q * x[j - 1];
  }
  x[k - 1] /= b[k - 1];
  for (int j = k - 2; j >= 0; j--) x[j] = (x[j] - c[j] * x[j + 1]) / b[j];
}

/* diffusion of radiation, motion and rotation over the height, radiation leaves at the surface */
static void vertical(State *s, double dt) {
  for (int i = 2; i < n + 2; i++) {
    double a[ML], b[ML], c[ML], x[ML], S = s->S[i], h = s->h[i], d = h / M, tau = kappa * S / (2 * M),
                                       N = nu[i] * share(i, S);
    for (int q = 0; q < 3; q++) {
      double **f = q == 0 ? s->E : q == 1 ? s->u : s->v, g = q == 0 ? dt / (3 * tau + 1. / M) / d : dt * N / (d * d);
      for (int j = 0; j < M; j++) {
        a[j] = j ? -g : 0;
        c[j] = j < M - 1 ? -g : 0;
        b[j] = 1 - a[j] - c[j];
        x[j] = f[j][i];
      }
      if (q == 0) b[M - 1] += dt / (1.5 * tau + 2) / d;
      solve(M, a, b, c, x);
      for (int j = 0; j < M; j++) f[j][i] = x[j];
    }
    s->W[i] /= 1 + 4 * N * dt / (h * h);
  }
}

static void limits(State *s) {
  for (int i = 2; i < n + 2; i++) {
    double lo = 2e-3 * r[i], hi = 1.2 * r[i];
    s->S[i] = fmax(s->S[i], 1e-7);
    if (!(s->h[i] > lo)) {
      s->h[i] = lo;
      s->W[i] = fmax(s->W[i], 0);
    }
    if (s->h[i] > hi) {
      s->h[i] = hi;
      s->W[i] = fmin(s->W[i], 0);
    }
    for (int j = 0; j < M; j++) s->E[j][i] = fmax(s->E[j][i], 3e-7 * s->S[i] / (2 * s->h[i]));
  }
}

static double timestep(State *s, double dt) {
  for (int i = 2; i < n + 2; i++) {
    double d = re[i + 1] - re[i], um = 0, c2 = pressure(s, i) / s->S[i];
    for (int j = 0; j < M; j++) um = fmax(um, fabs(s->u[j][i]));
    dt = fmin(dt, .4 * d / (um + 1.1 * sqrt((4. / 3 * adv + floor_cs) * c2)));
    dt = fmin(dt, .25 * d * d / (4. / 3 * nu[i] * share(i, s->S[i])));
    dt = fmin(dt, .3 * s->h[i] / (sqrt(3 * c2) + fabs(s->W[i])));
  }
  return dt;
}

/* w holds S, h, W, u, v, E one after the other, out gets S, mean u and v, height (root mean square) and pressure of
 * every ring */
int evolve(int n_, int M_, const double *re_, const double *r_, double *w, const double *nu_, const double *S0_,
           const double *src_, const double *opt, double t, double dtout, int nout, double *out) {
  n = n_;
  M = M_;
  m = n + 4;
  re = re_;
  r = r_;
  nu = nu_;
  S0 = S0_;
  src = src_;
  kappa = opt[0];
  adv = opt[1];
  floor_cs = opt[2];
  X = opt[3];
  size_t len = (size_t)m * (3 + 3 * M);
  double *mem = calloc(3 * len, 8);
  State s[3];
  int bad = 0;
  for (int k = 0; k < 3; k++) {
    double *p = mem + k * len;
    s[k].S = p;
    s[k].h = p + m;
    s[k].W = p + 2 * m;
    for (int j = 0; j < M; j++) {
      s[k].u[j] = p + (3 + j) * m;
      s[k].v[j] = p + (3 + M + j) * m;
      s[k].E[j] = p + (3 + 2 * M + j) * m;
    }
  }
  State a = s[0], b = s[1], d = s[2];
  memcpy(a.S, w, len * 8);
  for (int k = 0; k < nout && !bad; k++) {
    double end = t + dtout;
    while (t < end - 1e-9 && !bad) {
      double dt = step = timestep(&a, end - t);
      if (dt < 3e-4 && dt < end - t - 1e-12) {
        bad = k + 1;
        break;
      }
      memcpy(b.S, a.S, len * 8);
      for (int st = 0; st < 2 && !bad; st++) {
        rhs(&a, &d);
        double f = st ? .5 : 1, g = 1 - f;
        for (int i = 2; i < n + 2; i++) {
          double So = a.S[i], Sn = fmax(So + dt * d.S[i], 1e-7), Sf = f * Sn + g * b.S[i];
          a.S[i] = Sf;
          a.h[i] = f * (a.h[i] + dt * d.h[i]) + g * b.h[i];
          a.W[i] = f * (a.W[i] + dt * d.W[i]) + g * b.W[i];
          for (int j = 0; j < M; j++) {
            a.u[j][i] = (f * (So * a.u[j][i] + dt * d.u[j][i]) + g * b.S[i] * b.u[j][i]) / Sf;
            a.E[j][i] = f * (a.E[j][i] + dt * d.E[j][i]) + g * b.E[j][i];
            a.v[j][i] = (f * (So * r[i] * a.v[j][i] + dt * d.v[j][i]) + g * b.S[i] * r[i] * b.v[j][i]) / (Sf * r[i]);
            if (a.u[j][i] != a.u[j][i]) bad = k + 1;
          }
        }
        limits(&a);
      }
      vertical(&a, dt);
      limits(&a);
      t += dt;
    }
    for (int i = 0; i < n; i++) {
      double *o = out + (size_t)k * 5 * n + i, U = 0, V = 0;
      for (int j = 0; j < M; j++) {
        U += a.u[j][i + 2] / M;
        V += a.v[j][i + 2] / M;
      }
      o[0] = a.S[i + 2];
      o[n] = U;
      o[2 * n] = V;
      o[3 * n] = a.h[i + 2] / sqrt(3);
      o[4 * n] = pressure(&a, i + 2);
    }
  }
  memcpy(w, a.S, len * 8);
  free(mem);
  return bad;
}
