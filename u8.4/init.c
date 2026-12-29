/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Contains basic functions for problem initialization.

  The init.c file collects most of the user-supplied functions useful
  for problem configuration.
  It is automatically searched for by the makefile.

  \author A. Mignone (mignone@ph.unito.it)
  \date   Sep 10, 2012

 \modified by F. A. Agildere (fritz.agildere@udo.edu)
 \date December 2026
 Disc around a black hole seen from above, in polar coordinates over the
 full circle and summed over the height. PLUTO moves the surface density,
 the velocities and the thermal energy, mostly radiation that moves with
 the gas. DiskPhysics() adds what needs the vertical direction: breathing of
 the height, cooling through both surfaces, diffusion of radiation in the
 plane, and the pressure of the gas with its own temperature.
 Paczynski-Wiita potential, viscosity, gas source and the initial disc are
 those of v2.1, and so is the free fall inside of R_PASSIVE.
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#include "modifications.h"

#ifdef PARALLEL
 #include <mpi.h>
#endif

#define X_MASSFRAC 0.70    // hydrogen
#define Z_MASSFRAC 0.02    // metals
#define Y_MASSFRAC (1.0 - X_MASSFRAC - Z_MASSFRAC)

/* cfa--K per gas pressure over density (fully ionized gas), radiation constant and opacities in code units */
#define K_GAS  (CONST_amu * UNIT_VELOCITY * UNIT_VELOCITY / CONST_kB / (2.0*X_MASSFRAC + 0.75*Y_MASSFRAC + 0.5*Z_MASSFRAC))
#define A_RAD  (4.0 * CONST_sigma / CONST_c / (UNIT_DENSITY * UNIT_VELOCITY * UNIT_VELOCITY))
#define K_UNIT (UNIT_DENSITY * UNIT_LENGTH)
#define T_COMPTON_MAX 1.0e9   // K, Compton rate fixed above this

#define SIG_MIN    1.0e-7  // floor of the surface density
#define CS2_MIN    1.0e-7  // floor of pressure over surface density
#define H_MIN      2.0e-3  // limits of h/r
#define H_MAX      1.2

/* cfa--budget accumulators, local to each rank and reduced only when
   an output is written */
static double g_budget[NBUDGET];
static double g_budgetTbeg = -1.0;

void BudgetAdd (int n, double val)
{
  g_budget[n] += val;
}

/* ************************************************************** */
void BudgetWrite (void)
/* cfa--called from ComputeUserVar(), once per output. One line per
   output with the interval and the terms of modifications.h, new
   file at step 0 and appended after a restart. */
{
  static double t_last = -1.0;
  double glob[NBUDGET];
  char   fname[512];
  FILE  *fp;
  int    n;

  if (g_time == t_last) return;
  t_last = g_time;

#ifdef PARALLEL
  MPI_Allreduce(g_budget, glob, NBUDGET, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#else
  for (n = 0; n < NBUDGET; n++) glob[n] = g_budget[n];
#endif

  if (prank == 0) {
    snprintf(fname, sizeof(fname), "%s/budget.out", RuntimeGet()->output_dir);
    fp = fopen(fname, g_stepNumber == 0 ? "w" : "a");
    if (fp == NULL) {
      print ("! BudgetWrite(): cannot open %s\n", fname);
    } else {
      fprintf(fp, "%.10e %.10e", MAX(g_budgetTbeg, 0.0), g_time);
      for (n = 0; n < NBUDGET; n++) fprintf(fp, " % .10e", glob[n]);
      fprintf(fp, "\n");
      fclose(fp);
    }
  }

  for (n = 0; n < NBUDGET; n++) g_budget[n] = 0.0;
  g_budgetTbeg = g_time;
}

/* ************************************************************** */
static double SmoothStep (double x, double *dx)
/* cfa--0 to 1 for x from 0 to 1, first and second derivative vanish at both ends */
{
  x = MIN(MAX(x, 0.0), 1.0);
  if (dx != NULL) *dx = 30.0 * x*x * (1.0 - x) * (1.0 - x);
  return x*x*x * (10.0 - 15.0*x + 6.0*x*x);
}

/* ************************************************************** */
static double RingWeight (double r)
/* cfa--profile of the gas source, 0 outside of RING1 to RING2 */
{
  double edge = 0.25 * (g_inputParam[RING2] - g_inputParam[RING1]);

  return SmoothStep((r - g_inputParam[RING1]) / edge, NULL)
       * SmoothStep((g_inputParam[RING2] - r) / edge, NULL);
}

/* ************************************************************** */
static const double K_ES = 0.2 * (1.0 + X_MASSFRAC);

#define NDISK  4000
typedef struct {double lnsig, vr, h, B;} DiskRow;   // B is the depth 3 h^2 Omega^2

static double DiskTable (double r, DiskRow *v, DiskRow *slope)
/* cfa--steady thin disc fed by the ring source, interpolated at r >= 6.
   The viscous torque g follows dg/dl = inflow with g = tin * inflow at
   r = 6 and g = TOUT * outflow at the outer edge, l = r^1.5/(r-2). This
   fixes the share of MDOTS that is accreted. Two passes:
   1. Height and viscosity, tin = TIN. The heating g |dOmega/dr| escapes
      as radiation, which holds up the height, HFAC from v1.6,
      h = HFAC kappa_es g |dOmega/dr| / (4 pi r Omega^2).
      Further out than the source it is weak, h/r stays constant.
   2. Density g / (2 pi r^3 nu |dOmega/dr|) with nu = 2/3 BETAV h^2 Omega.
      Gas leaves with the sound speed h Omega at r = 6, which gives
      tin = r^2 nu |dOmega/dr| / (h Omega), the inner disc is drained.
   Returns the radius that was used. */
{
  static double lr0, dlr, rt[NDISK];
  static DiskRow t[NDISK];
  static int first = 1;
  static double src[NDISK], l[NDISK], om[NDISK], dom[NDISK], nu[NDISK];   // static, slow on the stack
  double re = g_domEnd[IDIR];
  double sum = 0.0, b = 0.0, tin, min, g = 0.0, x, dr, hr = 0.0;
  int    n, pass, ne = 0;

  if (first) {
    lr0 = log(6.0);
    dlr = log(1.2 * re / 6.0) / (NDISK - 1);
    for (n = 0; n < NDISK; n++) {
      rt[n]  = exp(lr0 + n * dlr);
      l[n]   = pow(rt[n], 1.5) / (rt[n] - 2.0);
      om[n]  = 1.0 / (sqrt(rt[n]) * (rt[n] - 2.0));
      dom[n] = om[n] * (0.5 / rt[n] + 1.0 / (rt[n] - 2.0));
      if (n > 0) sum += RingWeight(rt[n]) * rt[n] * (rt[n] - rt[n-1]);
      src[n] = sum;
      if (rt[n] <= re) ne = n;
    }
    for (n = 1; n <= ne; n++) b += g_inputParam[MDOTS] * src[n] / sum * (l[n] - l[n-1]);

    tin = g_inputParam[TIN];
    for (pass = 1; pass <= 2; pass++) {
      /* g(edge) = min (tin + l_e - l_6) - b = TOUT (MDOTS - min) */
      min = (g_inputParam[TOUT] * g_inputParam[MDOTS] + b)
            / (tin + l[ne] - l[0] + g_inputParam[TOUT]);

      for (n = 0; n < NDISK; n++) {
        x = min - g_inputParam[MDOTS] * src[n] / sum;   // inflow
        g = (n == 0) ? tin * min : g + x * (l[n] - l[n-1]);
        g = MAX(g, 1.e-30);
        if (pass == 1) {
          t[n].h = g_inputParam[HFAC] * K_ES * K_UNIT
                   * g * dom[n] / (4.0 * CONST_PI * rt[n] * om[n] * om[n]);
          if (x > 0.0) hr = t[n].h / rt[n];
          else         t[n].h = hr * rt[n];
          t[n].B = 3.0 * t[n].h * t[n].h * om[n] * om[n];
          nu[n]  = 2.0 / 3.0 * g_inputParam[BETAV] * t[n].h * t[n].h * om[n];
        } else {
          t[n].lnsig = log(g / (2.0 * CONST_PI * rt[n] * rt[n] * rt[n] * nu[n] * dom[n]));
          t[n].vr    = -x / (2.0 * CONST_PI * rt[n] * exp(t[n].lnsig));
        }
      }
      tin = rt[0] * rt[0] * nu[0] * dom[0] / (t[0].h * om[0]);
    }
    first = 0;
  }

  r  = MIN(MAX(r, 6.0), rt[NDISK-1]);
  x  = (log(r) - lr0) / dlr;
  n  = MIN((int)x, NDISK - 2);
  dr = rt[n+1] - rt[n];
  x  = (r - rt[n]) / dr;
#define DISK_SLOPE(q) slope->q = (t[n+1].q - t[n].q) / dr; v->q = t[n].q + x * (t[n+1].q - t[n].q);
  DISK_SLOPE(lnsig) DISK_SLOPE(vr) DISK_SLOPE(h) DISK_SLOPE(B)
#undef DISK_SLOPE
  return r;
}

/* ************************************************************** */
double DiskHeight (double r)
/* cfa--height H (rms) of the steady disc, h/r constant inside of r = 6 */
{
  DiskRow v, slope;
  double  x = DiskTable(r, &v, &slope);

  return v.h * r / x;
}

/* ************************************************************** */
double Cooling (double sig, double h)
/* cfa--rate at which both surfaces radiate the energy of the radiation. A layer
   of even density that is heated evenly loses E/tau per surface with the mean
   energy density E and tau = kappa sig/2, which is as much as holds up
   its surface. The 2 stands for a transparent layer. */
{
  double tau = 0.5 * K_ES * K_UNIT * sig;

  return 1.0 / (h * (tau + 2.0));
}

/* ************************************************************** */
static double HeatExchange (double E, double rho, double tg, double *tr)
/* cfa--rate at which the gas with the pressure over density tg takes on the
   value tr of the radiation with the energy density E, by Compton scattering
   and absorption (Kramers), as in v2.1 */
{
  double Tg = tg * K_GAS, Tr = pow(MAX(E, 0.0) / A_RAD, 0.25), T = MAX(Tg, 1.0e4), kf, c;

  *tr = Tr / K_GAS;
  kf  = (4.34e24 * Z_MASSFRAC + 3.68e22 * (1.0 - Z_MASSFRAC)) * (1.0 + X_MASSFRAC) * rho * UNIT_DENSITY * pow(T, -3.5);
  c   = K_ES * E * 4.0 * CONST_kB / (CONST_me * CONST_c * CONST_c) * MIN(T_COMPTON_MAX / T, 1.0);
  return 2.0 / 3.0 * K_GAS * K_UNIT * (c + kf * A_RAD * (Tg + Tr) * (Tg * Tg + Tr * Tr));
}

/* ************************************************************** */
static void DiskState (double r, double *sig, double *prs, double *vr, double *vphi)
/* cfa--steady disc of DiskTable in balance with the PW potential. Inside of
   r = RD the gas falls freely with the angular momentum and the mass flow it
   has there. */
{
  DiskRow v, slope;
  double  rd = g_inputParam[RD], x = MAX(r, rd), cs2, dlnp, l, u;

  DiskTable(x, &v, &slope);
  cs2  = v.B / 3.0;                                    // H^2 Omega^2
  dlnp = slope.lnsig + slope.B / v.B;
  l    = x * sqrt(MAX(x * (1.0 / ((x - 2.0) * (x - 2.0)) + cs2 * dlnp), 0.0));
  *sig = exp(v.lnsig);
  *vr  = v.vr;
  if (r < rd) {
    u    = 2.0 / (r - 2.0) - 2.0 / (rd - 2.0) - l * l * (1.0 / (r * r) - 1.0 / (rd * rd));
    u    = -sqrt(MAX(u, 0.0) + cs2);
    *sig = rd * exp(v.lnsig) * v.vr / (r * u);
    *vr  = u;
  }
  *prs  = *sig * cs2;   // total pressure
  *vphi = l / r;
}

/* ************************************************************** */
static void PassiveZone (const Data *d, Grid *grid)
/* cfa--cells inside of R_PASSIVE and the inner ghost zones are not evolved and
   do not limit the time step, as in v2.1. They continue the state of the first
   active cell inwards in free fall: angular momentum and energy in the PW
   potential are kept, r sig v keeps the mass flow constant, h/r is constant
   and the pressure is adiabatic. Nothing moves outwards. */
{
  int    i, j, k, nv;
  double *r = grid->x[IDIR], s, w, u, vt, dphi;
  RBox   box;

  if (r[IEND] < R_PASSIVE) {
    print ("! PassiveZone(): too many processes along r\n");
    QUIT_PLUTO(1);
  }
  for (i = IEND; i >= 0; i--) {
    if (r[i] >= R_PASSIVE && i >= IBEG) continue;
    s    = r[i+1] / r[i];
    dphi = 1.0 / (MAX(r[i], 2.05) - 2.0) - 1.0 / (MAX(r[i+1], 2.05) - 2.0);
    KTOT_LOOP(k) JTOT_LOOP(j) {
      NVAR_LOOP(nv) d->Vc[nv][k][j][i] = d->Vc[nv][k][j][i+1];
      w  = MIN(d->Vc[VX1][k][j][i], 0.0);
      vt = d->Vc[VX2][k][j][i];
      u  = -sqrt(MAX(w*w + 2.0 * dphi - (s*s - 1.0) * vt*vt, w*w));
      if (w < 0.0) {
        w = s * w / u;   // ratio of the surface densities
        d->Vc[RHO][k][j][i] *= w;
        d->Vc[PRS][k][j][i] *= pow(w, g_gamma) * pow(s, 1.0 / 3.0);
        d->Vc[GASP][k][j][i] *= pow(w * s, 2.0 / 3.0);
        d->Vc[VX1][k][j][i]  = u;
      } else d->Vc[VX1][k][j][i] = 0.0;
      d->Vc[VX2][k][j][i]   *= s;
      d->Vc[THICK][k][j][i] /= s;
      d->Vc[SPEED][k][j][i]  = d->Vc[VX1][k][j][i] * d->Vc[THICK][k][j][i] / r[i];
      d->flag[k][j][i] |= FLAG_INTERNAL_BOUNDARY;
    }
    RBoxDefine(i, i, 0, NX2_TOT-1, 0, NX3_TOT-1, CENTER, &box);
    PrimToCons3D(d->Vc, d->Uc, &box, grid);
  }
}

/* ************************************************************** */
static double Random (unsigned long long *s)
/* cfa--next even random number from 0 to 1 (xorshift), same on every machine */
{
  *s ^= *s << 13;
  *s ^= *s >> 7;
  *s ^= *s << 17;
  return (double)(*s >> 11) / 9007199254740992.0;
}

/* ************************************************************** */
#define NARMS  32    // largest number of arms in the push
#define NWAVES 21    // waves in ln(r)

static void DiskPush (const Data *d, Grid *grid)
/* cfa--one radial push at the time TPUSH, since nothing else breaks the
   symmetry around the axis. It is a sum of patterns with 1 to NARMS arms and
   waves in ln(r) between r = 6 and 30, all with the same mean strength and
   random phases from a fixed seed, so it is the same for any number of
   processes. Its rms is PUSH times the sound speed H Omega of the steady
   disc, 0 switches it off. At the same time the gas within 1 of MARK1 and
   MARK2 is marked, which has no effect on the gas. TPUSH = 0 does both in the
   first step. A restart after TPUSH does not repeat either of them. */
{
  static int armed = 0;
  static double amp[NARMS][NWAVES], pha[NARMS][NWAVES], pham[NARMS][NWAVES];
  unsigned long long seed = 20261229ULL;
  int    i, j, k, m, n;
  double *r = grid->x[IDIR], *phi = grid->x[JDIR], x, w, a, b, cs, sum = 0.0;

  if (g_time < g_inputParam[TPUSH]) {
    armed = 1;
    return;
  }
  if (g_stepNumber == 0) armed = 1;   // push at the start
  if (!armed) return;
  armed = 0;

  TOT_LOOP(k, j, i) {
    d->Vc[TRC_IN][k][j][i]  = (fabs(r[i] - g_inputParam[MARK1]) < 1.0) ? 1.0 : 0.0;
    d->Vc[TRC_OUT][k][j][i] = (fabs(r[i] - g_inputParam[MARK2]) < 1.0) ? 1.0 : 0.0;
  }
  print ("> Two rings marked at t = %f\n", g_time);

  if (g_inputParam[PUSH] == 0.0) return;
  print ("> Push of the disc at t = %f\n", g_time);

  for (m = 0; m < NARMS; m++) for (n = 0; n < NWAVES; n++) {
    amp[m][n]  = 2.0 * Random(&seed) - 1.0;
    pha[m][n]  = 2.0 * CONST_PI * Random(&seed);
    pham[m][n] = 2.0 * CONST_PI * Random(&seed);
    sum += 0.25 * amp[m][n] * amp[m][n];
  }

  ITOT_LOOP(i) {
    if (r[i] <= 6.0 || r[i] >= 30.0) continue;
    x  = log(r[i] / 6.0) / log(5.0);
    cs = DiskHeight(r[i]) / (sqrt(r[i]) * (r[i] - 2.0));
    cs *= g_inputParam[PUSH] / sqrt(sum) * MIN((r[i] - 6.0) / 0.5, 1.0) * MIN((30.0 - r[i]) / 3.0, 1.0);
    for (m = 0; m < NARMS; m++) {
      for (n = 0, a = 0.0, b = 0.0; n < NWAVES; n++) {
        w  = amp[m][n] * cos(2.0 * CONST_PI * n * x + pha[m][n]);
        a += w * cos(pham[m][n]);
        b += w * sin(pham[m][n]);
      }
      KTOT_LOOP(k) JTOT_LOOP(j)
        d->Vc[VX1][k][j][i] += cs * (a * cos((m + 1) * phi[j]) + b * sin((m + 1) * phi[j]));
    }
  }
}

/* ************************************************************** */
static void DiskPhysics (const Data *d, Grid *grid)
/* cfa--what the equations in the plane leave out, once per step before the
   state is saved as U0. The ghost zones have to be up to date.
   1. Gas source, MDOTS in the ring RING1 to RING2 in proportion to the local
      density and with the local velocity, brings no radiation.
   2. Height of a layer with even density,
      d2h/dt2 = 3 prs/(sig h) - Omega^2 h + friction,
      with friction on the breathing and between neighbours. The pressure does
      work on the height, prs ~ h^(-1/3) for radiation, and the friction heats.
   3. Diffusion of radiation in the plane, flux limited, and cooling through
      both surfaces. This radiation also takes its share of the momentum
      along, which slows down the orbit.
   4. Gas pressure. The friction heats the gas, which passes the heat on to the
      radiation. It only gets much hotter where a wave leaves little radiation.
      The energy is part of prs, so just half of its pressure is added. */
{
  static double t_last = -1.0, ***de, ***dw, ***heat, ***div, ***shear, ***du, ***dv;
  int    i, j, k, s;
  double *r = grid->x[IDIR], *rr = grid->xr[IDIR], *rl = grid->xl[IDIR], *dr = grid->dx[IDIR];
  double dphi = grid->dx[JDIR][JBEG], k0 = K_ES * K_UNIT;
  double ***S = d->Vc[RHO], ***P = d->Vc[PRS], ***u = d->Vc[VX1], ***v = d->Vc[VX2];
  double ***h = d->Vc[THICK], ***W = d->Vc[SPEED], ***tg = d->Vc[GASP];
  double om, nu, nuf, x, sc, hc, ec, D, Df, g, dl, A, dV, hn, wn, q, e, lost, fac, ring = 0.0;
  double err, epp, erp, er, pg, tr;
#define ERAD(k,j,i) MAX(3.0 * P[k][j][i] - 1.5 * S[k][j][i] * tg[k][j][i], 0.0)   // energy of the radiation


  if (g_time <= t_last) return;
  t_last = g_time;

  if (de == NULL) {
    de   = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    dw   = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    heat = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    div  = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    shear = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    du   = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
    dv   = ARRAY_3D(NX3_TOT, NX2_TOT, NX1_TOT, double);
  }

/* -- terms with neighbours, from the state at the start of the step -- */

  DOM_LOOP(k, j, i) {
    if (r[i] < R_PASSIVE) continue;
    dV = r[i] * dr[i] * dphi;
    de[k][j][i] = dw[k][j][i] = heat[k][j][i] = 0.0;

    for (s = 0; s < 4; s++) {   // inner, outer, both sides along the orbit
      int ii = i + (s == 1) - (s == 0), jj = j + (s == 3) - (s == 2);
      double rf = (s == 0) ? rl[i] : (s == 1) ? rr[i] : r[i];

      dl  = (s < 2) ? fabs(r[ii] - r[i]) : r[i] * dphi;
      A   = (s < 2) ? rf * dphi : dr[i];
      sc  = 0.5 * (S[k][j][i] + S[k][jj][ii]);
      hc  = 0.5 * (h[k][j][i] + h[k][jj][ii]);
      ec  = 0.5 * (ERAD(k,j,i) + ERAD(k,jj,ii)) + 1.e-30;
      g   = (ERAD(k,jj,ii) - ERAD(k,j,i)) / dl;
      D   = 1.0 / (1.5 * k0 * sc / hc + 1.0 / hc + 2.0 * fabs(g) / ec);
      D   = MIN(D, 0.1 * dl * dl / g_dt);
      de[k][j][i] += D * g * A / dV;

      nuf = 2.0 / 3.0 * g_inputParam[BETAV] * DiskHeight(rf) * DiskHeight(rf) / (sqrt(rf) * (rf - 2.0));
      Df  = 2.0 * S[k][j][i] * S[k][jj][ii] / (S[k][j][i] + S[k][jj][ii]) * nuf;
      g   = (W[k][jj][ii] - W[k][j][i]) / dl;
      dw[k][j][i]   += Df * g * A / dV;
      heat[k][j][i] += Df * g * g / 6.0;
    }
    div[k][j][i] = (rr[i] * (u[k][j][i+1] + u[k][j][i]) - rl[i] * (u[k][j][i] + u[k][j][i-1])) / (2.0 * r[i] * dr[i])
                 + (v[k][j+1][i] - v[k][j-1][i]) / (2.0 * r[i] * dphi);

    epp = (v[k][j+1][i] - v[k][j-1][i]) / (2.0 * r[i] * dphi) + u[k][j][i] / r[i];
    err = div[k][j][i] - epp;
    erp = 0.5 * (r[i] * (v[k][j][i+1] / r[i+1] - v[k][j][i-1] / r[i-1]) / (r[i+1] - r[i-1])
                 + (u[k][j+1][i] - u[k][j-1][i]) / (2.0 * r[i] * dphi));
    shear[k][j][i] = 2.0 * (err * err + epp * epp + 2.0 * erp * erp);

    du[k][j][i] = -0.5 * (S[k][j][i+1] * tg[k][j][i+1] - S[k][j][i-1] * tg[k][j][i-1]) / (r[i+1] - r[i-1]);
    dv[k][j][i] = -0.5 * (S[k][j+1][i] * tg[k][j+1][i] - S[k][j-1][i] * tg[k][j-1][i]) / (2.0 * r[i] * dphi);

    ring += S[k][j][i] * RingWeight(r[i]) * dV;
  }

/* -- gas source -- */

#ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE, &ring, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  fac = (ring > 0.0) ? MIN(g_inputParam[MDOTS] * g_dt / ring, 0.01) : 0.0;   // at most 1 percent per step

/* -- update of every cell -- */

  DOM_LOOP(k, j, i) {
    if (r[i] < R_PASSIVE) continue;
    dV = r[i] * dr[i] * dphi;
    om = 1.0 / (sqrt(r[i]) * (r[i] - 2.0));
    x  = DiskHeight(r[i]);
    nu = 2.0 / 3.0 * g_inputParam[BETAV] * x * x * om;
    hc = h[k][j][i];
    sc = S[k][j][i];

    pg = 0.5 * sc * tg[k][j][i];   // missing in prs

    wn  = W[k][j][i] + g_dt * (3.0 * (P[k][j][i] + pg) / (sc * hc) - om * om * hc
                               + 2.0 * nu * div[k][j][i] / hc + dw[k][j][i] / sc);
    wn /= 1.0 + 4.0 * nu * g_dt / (hc * hc);
    hn  = hc + g_dt * wn;
    if (hn < H_MIN * r[i]) {hn = H_MIN * r[i]; wn = MAX(wn, 0.0);}
    if (hn > H_MAX * r[i]) {hn = H_MAX * r[i]; wn = MIN(wn, 0.0);}
    q  = wn / hn;

    e  = 3.0 * P[k][j][i] * pow(hc / hn, (1.0 + pg / P[k][j][i]) / 3.0) - g_dt * pg * div[k][j][i];
    e += g_dt * (de[k][j][i] + heat[k][j][i] + 2.0 / 3.0 * nu * sc * q * (2.0 * q - div[k][j][i]));
    e  = MAX(e, 3.0 * CS2_MIN * sc);

    x   = div[k][j][i] + q;
    er  = MAX(e - 1.5 * sc * tg[k][j][i], 0.0);
    D   = g_dt * HeatExchange(0.5 * er / hn, 0.5 * sc / hn, tg[k][j][i], &tr);
    x   = tg[k][j][i] * MAX(1.0 - 2.0 / 3.0 * g_dt * x, 0.1)
        + 2.0 / 3.0 * g_dt * (nu * (shear[k][j][i] + 2.0 * q * q - 2.0 / 3.0 * x * x) + heat[k][j][i] / sc);
    x   = MIN((x + D * tr) / (1.0 + D), 0.6 * e / sc);
    er  = e - 1.5 * sc * x;

    D    = g_dt * Cooling(sc, hn);   // the gas follows the radiation
    lost = er * D / (1.0 + D * 4.0 * er / (4.0 * er + 1.5 * sc * tr));
    e   -= lost;
    tg[k][j][i] = MIN(x, 0.6 * e / sc);

    BudgetAdd(BUD_E_RAD, lost * dV);
    BudgetAdd(BUD_L_RAD, lost * r[i] * v[k][j][i] * dV);
    u[k][j][i] = (u[k][j][i] + g_dt * du[k][j][i] / sc) / (1.0 + lost / sc);
    v[k][j][i] = (v[k][j][i] + g_dt * dv[k][j][i] / sc) / (1.0 + lost / sc);

    P[k][j][i] = e / 3.0;
    h[k][j][i] = hn;
    W[k][j][i] = wn;
    x = sc * RingWeight(r[i]) * fac;
    S[k][j][i] += x;
    BudgetAdd(BUD_M_SRC, x * dV);
  }
#undef ERAD
}

/* ************************************************************** */
void Init (double *v, double x1, double x2, double x3)
/*
 *
 **************************************************************** */
{
  g_gamma = 4.0 / 3.0;   // radiation

  DiskState(x1, v + RHO, v + PRS, v + VX1, v + VX2);
  v[VX3]     = 0.0;
  v[THICK]   = sqrt(3.0) * DiskHeight(x1);
  v[SPEED]   = 0.0;
  v[GASP]    = pow(1.5 * v[PRS] / (v[THICK] * A_RAD), 0.25) / K_GAS;   // at the temperature of the radiation
  v[PRS]    -= 0.5 * v[RHO] * v[GASP];
  v[TRC_IN]  = 0.0;    // set later in DiskPush
  v[TRC_OUT] = 0.0;
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*!
 * Assign initial condition by looping over the computational domain.
 *
 *********************************************************************** */
{
}

/* **************************************************************** */
void Analysis (const Data *d, Grid *grid)
/*
 *
 **************************************************************** */
{
}

/* ************************************************************** */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid)
/*
 *
 * PURPOSE
 *
 *   Define user-defined boundary conditions.
 *
 **************************************************************** */
{
  static int step = 0, filling = 0;
  int    i, j, k, nv;
  double *r = grid->x[IDIR], q, w;
  RBox   cell;

//cfa--start of the budget, also after a restart, where the step number jumps
  if (g_budgetTbeg < 0.0 || g_stepNumber > step + 1) {
    for (i = 0; i < NBUDGET; i++) g_budget[i] = 0.0;
    g_budgetTbeg = g_time;
  }
  step = g_stepNumber;

  if (side == 0) {
    if (filling) return;

//cfa--floors, weight 1 before the state is saved as U0 (stage 1) and the RK2 weight in the later stage
    w = (g_intStage == 1) ? 1.0 : BUDGET_W;
    DOM_LOOP(k, j, i) {
      int changed = 0;

      if (r[i] < R_PASSIVE) continue;

      if (d->Vc[RHO][k][j][i] < SIG_MIN) {
        BudgetAdd(BUD_M_FLOOR, w * (SIG_MIN - d->Vc[RHO][k][j][i]) * grid->dV[k][j][i]);
        d->Vc[RHO][k][j][i] = SIG_MIN;
        changed = 1;
      }
      q = CS2_MIN * d->Vc[RHO][k][j][i];
      if (d->Vc[PRS][k][j][i] < q) {
        BudgetAdd(BUD_E_FLOOR, w * 3.0 * (q - d->Vc[PRS][k][j][i]) * grid->dV[k][j][i]);
        d->Vc[PRS][k][j][i] = q;
        changed = 1;
      }
      q = MIN(MAX(d->Vc[THICK][k][j][i], H_MIN * r[i]), H_MAX * r[i]);
      if (q != d->Vc[THICK][k][j][i]) {
        d->Vc[THICK][k][j][i] = q;
        changed = 1;
      }
      if (changed) {
        RBoxDefine(i, i, j, j, k, k, CENTER, &cell);
        PrimToCons3D(d->Vc, d->Uc, &cell, grid);
      }
    }

//cfa--DiskPhysics needs its neighbours, so the ghost zones are filled once before
    if (g_intStage == 1) {
      filling = 1;
      Boundary(d, 0, grid);
      filling = 0;
      DiskPhysics(d, grid);
      DiskPush(d, grid);
      RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &cell);
      PrimToCons3D(d->Vc, d->Uc, &cell, grid);
    }
  }

  if (side == X1_BEG && box->vpos == CENTER) PassiveZone(d, grid);   //cfa--gas only falls in

  if (side == X1_END && box->vpos == CENTER) {   //cfa--gas only leaves
    BOX_LOOP(box, k, j, i) {
      q = r[i] / r[IEND];
      NVAR_LOOP(nv) d->Vc[nv][k][j][i] = d->Vc[nv][k][j][IEND];
      d->Vc[VX1][k][j][i]    = MAX(d->Vc[VX1][k][j][IEND], 0.0);
      d->Vc[VX2][k][j][i]   /= sqrt(q);
      d->Vc[THICK][k][j][i] *= q;
    }
  }
}

#if BODY_FORCE != NO
/* ************************************************************************ */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*
 *
 *************************************************************************** */
{
  g[IDIR] = g[JDIR] = g[KDIR] = 0.0;
}

/* ************************************************************************ */
double BodyForcePotential(double x1, double x2, double x3)
/*
 *
 *************************************************************************** */
{
  return -1.0 / (x1 - 2.0);   //cfa--Paczynski-Wiita
}
#endif
