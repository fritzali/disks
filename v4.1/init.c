/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief Contains basic functions for problem initialization.

  The init.c file collects most of the user-supplied functions useful
  for problem configuration.
  It is automatically searched for by the makefile.

  \author A. Mignone (mignone@ph.unito.it)
  \date   Sep 10, 2012

 \modified by M. Cemeljic (miki@camk.edu.pl)
 \date August 2025
 Setup for pluto 4.4.3 by Miki, plus Sukalpa Kundu's cooling. Based
 on the setup described in Appendix of "Atlas" paper, Cemeljic, 2019,
 A&A, 624, A31.

 \modified by F. A. Agildere (fritz.agildere@udo.edu)
 \date January 2027
 Black hole version: absorbing (diode) inner boundary, Paczynski-Wiita
 potential, units set by BH_MASS. Radiation (M1, nonrel.) with Kramers,
 Thomson and Compton as effective absorption. Viscosity and opacities
 follow the passive tracer, which is advected with the scalar fix in
 rhs.c and update_stage.c and set to 0 in gas from outside. Budget terms
 are written to budget.out, see modifications.h. Initial disc in PW
 equilibrium, corona starts as thin Bondi inflow
 and the density floor is a fixed fraction of it. The initial disc fades
 out inside the domain and is fed by a mass source in a ring, the outer
 boundary is open and only lets coronal gas in. A vertical magnetic field
 is added once at the time TFIELD, the viscosity stays as it is and the
 field diffuses equally fast, see res_eta.c.
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#include "modifications.h"

#ifdef PARALLEL
 #include <mpi.h>
#endif

/* cfa--code units from definitions.h: UNIT_LENGTH=R_g, UNIT_VELOCITY=c,
   so GM=1 as in the corona and KK disc below. Constants of the radiation
   module are set in SetPhysicalUnits(), afterwards GetTemperature()
   gives T in K and Blackbody() a_R T^4 in code units. */
#define X_MASSFRAC 0.70    // hydrogen
#define Z_MASSFRAC 0.02    // metals
#define Y_MASSFRAC (1.0 - X_MASSFRAC - Z_MASSFRAC)

#define T_OPAC_MIN 1.0e4   // K, lower limit for Kramers
#define T_GAS_MIN  1.0e4   // K, gas temperature floor

#define BETA_DECOUPLE 0.9  // v/c where matter and radiation decouple
#define BETA_WIDTH    0.03

#define T_COMPTON_MAX 1.0e9   // K, Compton rate fixed above this T_g
#define F_OPAC_MIN    0.05    // no absorption/Compton below this tracer value

#define V_ALFVEN 0.7       // v/c, fastest magnetic waves, limited by the density floor

/* ************************************************************** */
static double MeanMolWeight (void)
/* fully ionized gas */
{
  return 1.0 / (2.0*X_MASSFRAC + 0.75*Y_MASSFRAC + 0.5*Z_MASSFRAC);
}

/* ************************************************************** */
static void SetPhysicalUnits (void)
/* cfa--radiation constants in code units, called from Init() so it
   is also set on restart */
{
#if RADIATION
  g_radiationConst = 4.0 * CONST_sigma / CONST_c
                     / (UNIT_DENSITY * UNIT_VELOCITY * UNIT_VELOCITY);
  g_idealGasConst  = MeanMolWeight() * CONST_amu / CONST_kB
                     * UNIT_VELOCITY * UNIT_VELOCITY;
  g_radC           = CONST_c / UNIT_VELOCITY;    // =1 here
  g_reducedC       = g_inputParam[REDUCED_C] * g_radC;
#endif
}

#if RADIATION
/* ************************************************************** */
static double LTETemperature (double rho, double ptot)
/* cfa--T where gas + radiation pressure in LTE give ptot,
   rho T/g_idealGasConst + a_R T^4/3 = ptot. Newton from the smaller
   of the pure gas and pure radiation guess, converges from above. */
{
  double T, Tg, Tr, f, df;
  int    n;

  Tg = g_idealGasConst * ptot / rho;
  Tr = pow(3.0 * ptot / g_radiationConst, 0.25);
  T  = MIN(Tg, Tr);

  for (n = 0; n < 100; n++) {
    f  = rho * T / g_idealGasConst + g_radiationConst * T*T*T*T / 3.0 - ptot;
    df = rho / g_idealGasConst + 4.0 / 3.0 * g_radiationConst * T*T*T;
    T -= f / df;
    if (fabs(f) < 1.e-12 * ptot) break;
  }

  return T;
}
#endif

/* cfa--choice of inner boundary: star surface or BH diode */
#define BOUNDARY_STAR 1
#define BOUNDARY_BH   2

#ifndef INNER_BOUNDARY
 #define INNER_BOUNDARY BOUNDARY_BH
#endif

/* cfa--radial index of the cell in the implicit radiation step, set in
   rad_step.c, so the opacities know the position (x1,x2) */
int          g_i_rad   = 0;
static Grid *g_radGrid = NULL;

/* cfa--budget accumulators, local to each rank and reduced only when
   an output is written */
static double g_budget[NBUDGET];
static double g_budgetTbeg = -1.0;

void BudgetAdd (int n, double val)
{
  g_budget[n] += val;
}

Grid *BudgetGrid (void)
{
  return g_radGrid;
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
double DiskCoeff (double r, double rcyl)
/* cfa--rho^(2/3) of the KK disc in the PW potential, 0 outside of it.
   1/(rcyl-2) changes sign at rcyl = 2, so the axis region is cut out.
   Only sets the region with viscosity, its strength follows DiskHeight. */
{
  double eps2 = g_inputParam[EPS] * g_inputParam[EPS];

  if (rcyl <= 2.0 || r <= 2.0) return 0.0;
  return MAX(0.4 / eps2 * (1.0 / (r - 2.0) - (1.0 - 2.5 * eps2) / (rcyl - 2.0)), 0.0);
}

/* ************************************************************** */
static void BondiCorona (double r, double *rho, double *prs, double *vr)
/* cfa--transonic inflow in the PW potential without rotation, gamma = 5/3,
   v^2/2 + 3/2 cs^2 - 1/(r-2) = EC and 4 pi r^2 rho v = MDOTC, with
   cs^2 ~ (r^2 v)^(-2/3). Bisection on the supersonic branch inside the
   sonic point and on the subsonic one outside. */
{
  double E  = g_inputParam[EC];
  double rs = 2.0 + sqrt(2.0 / E);
  double c2s = 0.5 * rs / ((rs - 2.0) * (rs - 2.0));
  double q, vm, va, vb, v, f;
  int    n;

  r  = MAX(r, 2.01);   // ghost cells
  q  = c2s * pow(rs * rs * sqrt(c2s) / (r * r), 2.0 / 3.0);   // cs^2 = q v^(-2/3)
  vm = pow(q, 0.375);                                         // v = cs
  va = vm;                                                    // f < 0
  vb = (r < rs) ? sqrt(2.0 * (E + 1.0 / (r - 2.0))) : 1.e-6 * vm;   // f > 0

  for (n = 0; n < 200; n++) {
    v = 0.5 * (va + vb);
    f = 0.5 * v * v + 1.5 * q * pow(v, -2.0 / 3.0) - 1.0 / (r - 2.0) - E;
    if (f < 0.0) va = v;
    else         vb = v;
  }

  *rho = g_inputParam[MDOTC] / (4.0 * CONST_PI * r * r * v);
  *prs = *rho * q * pow(v, -2.0 / 3.0) / g_gamma;
  *vr  = -v;
}

/* ************************************************************** */
static void CoronaTable (Grid *grid, double **rho, double **prs)
/* cfa--density and pressure of the Bondi corona, solved once per radius */
{
  static double *rhoc = NULL, *prsc;
  double vr;
  int    i;

  if (rhoc == NULL) {
    rhoc = ARRAY_1D(NX1_TOT, double);
    prsc = ARRAY_1D(NX1_TOT, double);
    ITOT_LOOP(i) BondiCorona(grid->xgc[IDIR][i], rhoc + i, prsc + i, &vr);
  }

  *rho = rhoc;
  *prs = prsc;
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
  static double src[NDISK], l[NDISK], om[NDISK], dom[NDISK], nu[NDISK];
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
          t[n].h = g_inputParam[HFAC] * K_ES * UNIT_DENSITY * UNIT_LENGTH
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
double DiskHeight (double rcyl)
/* cfa--height of the steady disc, h/r constant inside of r = 6 */
{
  DiskRow v, slope;
  double  r = DiskTable(rcyl, &v, &slope);

  return v.h * rcyl / r;
}

/* ************************************************************** */
static void DiskState (double r, double rcyl, double *rho, double *prs, double *vphi, double *vr)
/* cfa--disc in PW equilibrium with the KK profile in z, but height and
   surface density of DiskTable. With q = 0.4 (1/(r-2) - 1/(rcyl-2) + B)
   and rho = f q^1.5, p = f q^2.5 the vertical balance is exact for any
   f(rcyl) and B(rcyl), the rotation takes up dB/drcyl + q dln(f)/drcyl. */
{
  DiskRow v, slope;
  double  q, h, f, dlnf;

  *rho = *prs = *vphi = *vr = 0.0;
  if (rcyl <= g_inputParam[RD] || r <= 2.0) return;

  DiskTable(rcyl, &v, &slope);
  q = 0.4 * (1.0 / (r - 2.0) - 1.0 / (rcyl - 2.0) + v.B);
  if (q <= 0.0) return;

  h    = sqrt(2.0 * v.B * rcyl) * (rcyl - 2.0);   // surface
  f    = exp(v.lnsig) / (0.375 * CONST_PI * h * pow(0.4 * v.B, 1.5));
  dlnf = slope.lnsig - 2.0 * slope.B / v.B - 0.5 / rcyl - 1.0 / (rcyl - 2.0);

  *rho  = f * pow(q, 1.5);
  *prs  = f * pow(q, 2.5);
  *vphi = sqrt(MAX(rcyl * (1.0 / ((rcyl - 2.0) * (rcyl - 2.0)) + slope.B + q * dlnf), 0.0));
  *vr   = v.vr;
}

/* ************************************************************** */
static void PassiveZone (const Data *d, Grid *grid)
/* cfa--cells inside of R_PASSIVE are not evolved and do not limit the time
   step. They continue the state of the first active cell inwards in free
   fall: angular momentum and energy in the PW potential are kept, r^2 rho v
   keeps the mass flow constant, the pressure is adiabatic. Nothing moves
   outwards, radiation goes with 1/r^2. The field along r and theta is the
   mean of the faces, which are evolved here as well (update_stage.c), and
   the azimuthal one follows from constant r v B. */
{
  int    i, j, k, nv;
  double *x1 = grid->x[IDIR], q, s, w, vr, vt2, dphi, bx1, bx2, b2, v1;
  RBox   box;

  for (i = NX1_TOT - 2; i >= 0; i--) {
    if (x1[i] >= R_PASSIVE) continue;
    s = x1[i+1] / x1[i];
    q = s * s;
    dphi = 1.0 / (MAX(x1[i], 2.05) - 2.0) - 1.0 / (MAX(x1[i+1], 2.05) - 2.0);
    KTOT_LOOP(k) JTOT_LOOP(j) {
      bx1 = d->Vc[BX1][k][j][i];
      bx2 = d->Vc[BX2][k][j][i];
      v1  = d->Vc[VX1][k][j][i+1];
      NVAR_LOOP(nv) d->Vc[nv][k][j][i] = d->Vc[nv][k][j][i+1];
      d->Vc[BX1][k][j][i] = bx1;
      d->Vc[BX2][k][j][i] = bx2;
      w   = MIN(d->Vc[VX1][k][j][i], 0.0);
      vt2 = d->Vc[VX2][k][j][i] * d->Vc[VX2][k][j][i] + d->Vc[VX3][k][j][i] * d->Vc[VX3][k][j][i];
      vr  = -sqrt(MAX(w*w + 2.0 * dphi - (q - 1.0) * vt2, w*w));
      if (w < 0.0) {
        w = q * w / vr;   // density ratio
        d->Vc[RHO][k][j][i] *= w;
        d->Vc[PRS][k][j][i] *= pow(w, g_gamma);
        d->Vc[VX1][k][j][i]  = vr;
      } else d->Vc[VX1][k][j][i] = 0.0;
      d->Vc[VX2][k][j][i] *= s;
      d->Vc[VX3][k][j][i] *= s;
      if (v1 < 0.0) d->Vc[BX3][k][j][i] *= s * v1 / d->Vc[VX1][k][j][i];
      b2 = bx1*bx1 + bx2*bx2 + d->Vc[BX3][k][j][i] * d->Vc[BX3][k][j][i];
      d->Vc[RHO][k][j][i] = MAX(d->Vc[RHO][k][j][i], b2 / (V_ALFVEN * V_ALFVEN));
#if RADIATION
      d->Vc[ENR][k][j][i] *= q;
      d->Vc[FR1][k][j][i]  = q * MIN(d->Vc[FR1][k][j][i], 0.0);
      d->Vc[FR2][k][j][i] *= q;
      d->Vc[FR3][k][j][i] *= q;
#endif
      d->flag[k][j][i] |= FLAG_INTERNAL_BOUNDARY;
    }
    RBoxDefine(i, i, 0, NX2_TOT-1, 0, NX3_TOT-1, CENTER, &box);
    PrimToCons3D(d->Vc, d->Uc, &box, grid);
  }
}

/* ************************************************************** */
static void DiskSource (const Data *d, Grid *grid)
/* cfa--adds MDOTS * dt to the disc in the ring RING1 to RING2, once per
   step before the state is saved as U0. The mass goes in proportion to
   the local tracer mass, with the local velocity and temperature, and
   the ring mass sets the factor, so the sum is exact. MDOTS counts the
   full sphere, 0 switches the source off. */
{
  static double t_last = 0.0;
  int    i, j, k;
  double *r = grid->x[IDIR], w, q, dm, fac, ring = 0.0;
  double sphere = (g_domEnd[JDIR] < 0.75 * CONST_PI) ? 4.0 * CONST_PI : 2.0 * CONST_PI;
  RBox   box;

  if (g_time <= t_last) return;
  t_last = g_time;
  if (g_inputParam[MDOTS] <= 0.0) return;

  DOM_LOOP(k, j, i) {
    q = MIN(MAX(d->Vc[TRC][k][j][i], 0.0), 1.0);
    ring += d->Vc[RHO][k][j][i] * q * RingWeight(r[i]) * grid->dV[k][j][i];
  }
#ifdef PARALLEL
  MPI_Allreduce(MPI_IN_PLACE, &ring, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (ring <= 0.0) return;
  fac = MIN(g_inputParam[MDOTS] / sphere * g_dt / ring, 0.01);   // at most 1 percent per step

  TOT_LOOP(k, j, i) {
    w = RingWeight(r[i]) * MIN(MAX(d->Vc[TRC][k][j][i], 0.0), 1.0);
    if (w <= 0.0) continue;
    dm = d->Vc[RHO][k][j][i] * w * fac;
    d->Vc[RHO][k][j][i] += dm;
    d->Vc[PRS][k][j][i] *= 1.0 + w * fac;
    if (i >= IBEG && i <= IEND && j >= JBEG && j <= JEND && k >= KBEG && k <= KEND)
      BudgetAdd(BUD_M_SRC, dm * grid->dV[k][j][i]);
    RBoxDefine(i, i, j, j, k, k, CENTER, &box);
    PrimToCons3D(d->Vc, d->Uc, &box, grid);
  }
}

/* ************************************************************** */
#define TRC_UP (TRC + 1)   // second tracer, disc gas that was above the plane at TPUSH

static void DiskPush (const Data *d, Grid *grid)
/* cfa--one vertical push of the disc at the time TPUSH, since nothing else
   breaks the symmetry of the two halves. Each ring moves up or down as a
   whole, with a sum of waves in ln(r) between r = 6 and 30. Amplitudes and
   phases are fixed numbers, so the push is the same for any number of
   processes. Its rms is PUSH times the sound speed h Omega of the steady
   disc, 0 switches it off. At the same time the disc gas above the plane is
   marked with TRC_UP, which has no effect on the gas. A restart after TPUSH
   does not repeat either of them. */
{
  static int armed = 0;
  static const double amp[21] = {0.105, 0.100, 0.274, -0.163, 0.110, 0.009, -0.223,
    -0.146, 0.012, -0.237, 0.002, 0.392, -0.821, -0.053, 0.065, -0.037, -0.337,
    0.619, 0.201, -0.499, 0.033};
  static const double pha[21] = {5.972, 5.960, 2.660, 2.571, 0.173, 3.381, 4.954,
    2.849, 2.533, 1.648, 1.762, 6.162, 4.554, 1.740, 6.094, 0.728, 4.880, 5.763,
    3.321, 0.392, 5.357};
  int    i, j, k, n;
  double *r = grid->x[IDIR], *th = grid->x[JDIR], x, w, q, rcyl, cs;
  RBox   box;

  if (g_time < g_inputParam[TPUSH]) {
    armed = 1;
    return;
  }
  if (!armed) return;
  armed = 0;

  TOT_LOOP(k, j, i) {
    d->Vc[TRC_UP][k][j][i] = (th[j] < 0.5 * CONST_PI) ? d->Vc[TRC][k][j][i] : 0.0;
    d->Uc[k][j][i][TRC_UP] = d->Vc[RHO][k][j][i] * d->Vc[TRC_UP][k][j][i];
  }
  print ("> Disc gas above the plane marked at t = %f\n", g_time);

  if (g_inputParam[PUSH] == 0.0) return;
  print ("> Vertical push of the disc at t = %f\n", g_time);

  TOT_LOOP(k, j, i) {
    if (r[i] <= 6.0 || r[i] >= 30.0) continue;
    q = MIN(MAX(d->Vc[TRC][k][j][i], 0.0), 1.0);
    rcyl = r[i] * sin(th[j]);
    if (q <= 0.0 || rcyl <= 6.0) continue;

    x = log(r[i] / 6.0) / log(5.0);
    for (n = 0, w = 0.0; n < 21; n++) w += amp[n] * cos(2.0 * CONST_PI * n * x + pha[n]);
    w *= MIN((r[i] - 6.0) / 0.5, 1.0) * MIN((30.0 - r[i]) / 3.0, 1.0);
    cs = DiskHeight(rcyl) / (sqrt(rcyl) * (rcyl - 2.0));
    d->Vc[VX2][k][j][i] += g_inputParam[PUSH] * cs * w * q;
    RBoxDefine(i, i, j, j, k, k, CENTER, &box);
    PrimToCons3D(d->Vc, d->Uc, &box, grid);
  }
}

/* ************************************************************** */
#define NFIELD 4000

static double FieldFlux (double rcyl)
/* cfa--integral of Bz rcyl drcyl for a vertical field whose pressure is
   1/BETA0 of the total pressure of the initial disc in the plane, constant
   inside of 7 and outside of 55. Cubic between the points of the table */
{
  static double r[NFIELD], b[NFIELD], f[NFIELD], dl;
  static int first = 1;
  double rho, prs, vphi, vr, x, t, s;
  int    n;

  if (first) {
    first = 0;
    dl = log(1.1 * g_domEnd[IDIR]) / (NFIELD - 1);
    for (n = 0; n < NFIELD; n++) {
      r[n] = exp(n * dl);
      x    = MIN(MAX(r[n], 7.0), 55.0);
      DiskState(x, x, &rho, &prs, &vphi, &vr);
      b[n] = sqrt(2.0 * prs / g_inputParam[BETA0]);
      f[n] = n ? f[n-1] + 0.5 * dl * (b[n] * r[n] * r[n] + b[n-1] * r[n-1] * r[n-1]) : 0.5 * b[0];
    }
  }
  rcyl = fabs(rcyl);
  if (rcyl <= 1.0) return 0.5 * b[0] * rcyl * rcyl;
  x = log(rcyl) / dl;
  n = MIN((int)x, NFIELD - 2);
  t = x - n;
  s = 1.0 - t;
  return f[n] * (1.0 + 2.0*t) * s*s + f[n+1] * t*t * (3.0 - 2.0*t)
       + dl * (b[n] * r[n]*r[n] * t * s*s - b[n+1] * r[n+1]*r[n+1] * t*t * s);
}

/* ************************************************************** */
static void DiskField (const Data *d, Grid *grid)
/* cfa--adds the vertical field once at the time TFIELD, when the disc has
   relaxed without it. The faces get differences of the flux, so div B is
   zero, gas and its pressure stay as they are. A restart after TFIELD
   does not repeat it, BETA0 = 0 leaves the field out. */
{
  static int armed = 0;
  int    i, j, k;
  double *rp = grid->xr[IDIR], *rm = grid->xl[IDIR], *tp = grid->xr[JDIR], *tm = grid->xl[JDIR];
  double b1p, b1m, b2p, b2m;

  #define FLUX(r, th)  FieldFlux((r) * sin(th))
  #define FACE1(r)     ((FLUX(r, tp[j]) - FLUX(r, tm[j])) / ((r)*(r) * (cos(tm[j]) - cos(tp[j]))))
  #define FACE2(th)    (fabs(sin(th)) < 1.e-8 ? 0.0 : \
                        (FLUX(rm[i], th) - FLUX(rp[i], th)) / (0.5 * (rp[i]*rp[i] - rm[i]*rm[i]) * fabs(sin(th))))

  if (g_time < g_inputParam[TFIELD]) {
    armed = 1;
    return;
  }
  if (!armed) return;
  armed = 0;
  if (g_inputParam[BETA0] <= 0.0) return;
  print ("> Vertical field added at t = %f\n", g_time);

  TOT_LOOP(k, j, i) {
    b1p = FACE1(rp[i]);  b1m = FACE1(rm[i]);
    b2p = FACE2(tp[j]);  b2m = FACE2(tm[j]);
    d->Vs[BX1s][k][j][i] += b1p;
    d->Vs[BX2s][k][j][i] += b2p;
    if (i == 0) d->Vs[BX1s][k][j][-1] += b1m;
    if (j == 0) d->Vs[BX2s][k][-1][i] += b2m;
    d->Vc[BX1][k][j][i] += 0.5 * (b1m + b1p);
    d->Vc[BX2][k][j][i] += 0.5 * (b2m + b2p);
  }
}

/* ************************************************************** */
static void ViscousHeating (const Data *d, Grid *grid)
/* cfa--volume integral of Phi = 2 nu1 (e:e - (div v)^2/3) over one
   step, e the strain rate in spherical coordinates (axisymmetric),
   central differences inside the local box and one sided at its
   edges, since the ghost zones are not current between steps */
{
  int    i, j, k, ip, im, jp, jm, nv;
  double *r = grid->x[IDIR], *th = grid->x[JDIR], *x3 = grid->x[KDIR];
  double vi[NVAR], nu1, nu2, sum = 0.0;
  double vr, vt, vp, s, ct, drr, dth;
  double err, ett, epp, ert, erp, etp, div;
  double ***Vr = d->Vc[VX1], ***Vt = d->Vc[VX2], ***Vp = d->Vc[VX3];

  DOM_LOOP(k, j, i) {
    NVAR_LOOP(nv) vi[nv] = d->Vc[nv][k][j][i];
    Visc_nu(vi, r[i], th[j], x3[k], &nu1, &nu2);
    if (nu1 <= 0.0) continue;

    ip = (i < IEND) ? i + 1 : i;  im = (i > IBEG) ? i - 1 : i;
    jp = (j < JEND) ? j + 1 : j;  jm = (j > JBEG) ? j - 1 : j;
    drr = r[ip] - r[im];
    dth = th[jp] - th[jm];

    vr = vi[VX1]; vt = vi[VX2]; vp = vi[VX3];
    s  = sin(th[j]); ct = cos(th[j]);

    err = (Vr[k][j][ip] - Vr[k][j][im]) / drr;
    ett = (Vt[k][jp][i] - Vt[k][jm][i]) / (dth * r[i]) + vr / r[i];
    epp = (vr + vt * ct / s) / r[i];
    ert = 0.5 * (r[i] * (Vt[k][j][ip] / r[ip] - Vt[k][j][im] / r[im]) / drr
               + (Vr[k][jp][i] - Vr[k][jm][i]) / (dth * r[i]));
    erp = 0.5 * r[i] * (Vp[k][j][ip] / r[ip] - Vp[k][j][im] / r[im]) / drr;
    etp = 0.5 * s / r[i] * (Vp[k][jp][i] / sin(th[jp]) - Vp[k][jm][i] / sin(th[jm])) / dth;
    div = err + ett + epp;

    sum += 2.0 * nu1 * (err*err + ett*ett + epp*epp
                        + 2.0 * (ert*ert + erp*erp + etp*etp) - div*div / 3.0)
           * grid->dV[k][j][i];
  }

  BudgetAdd(BUD_Q_VISC, sum * g_dt);
}

/* ************************************************************** */
void Init (double *v, double x1, double x2, double x3)
/*
 *
 **************************************************************** */
{
  double rcyl, rhoc, pc, vc, rhod, pd, vd, vrd;

  SetPhysicalUnits();

  rcyl = x1 * sin(x2);
  DiskState(x1, rcyl, &rhod, &pd, &vd, &vrd);

/* cfa--initial corona, non-rotating Bondi inflow */
  BondiCorona(x1, &rhoc, &pc, &vc);
  v[RHO] = rhoc;
  v[VX1] = vc;
  v[VX2] = 0.0;
  v[VX3] = 0.0;

/* Keplerian adiabatic disk in vertical pressure equilibrium with the
   adiabatic corona, as given by Kluzniak & Kita (2000).
   cfa--in exact PW equilibrium, with the steady surface density */
  if (pd >= pc && rcyl > g_inputParam[RD]) {
    v[RHO] = rhod;
    v[PRS] = pd;
    v[VX1] = vrd;
    v[VX3] = vd;
    v[TRC] = 1.0;     /* Track the disc material */
  } else {
    v[PRS] = pc;
    v[TRC] = 0.0;     /* Track the corona */
  }
  v[TRC_UP] = 0.0;    // set later in DiskPush

  v[BX1] = v[BX2] = v[BX3] = 0.0;   //cfa--added later in DiskField

  #if RADIATION
//cfa--the KK disc pressure is the total one, shared by gas and radiation
// at a common T (LTE), so the disc starts radiation pressure dominated.
// Corona starts without radiation (transparent, opacities gated off).
  if (v[TRC] > 0.5) {
    double T = LTETemperature(v[RHO], v[PRS]);
    v[PRS] = v[RHO] * T / g_idealGasConst;
    v[ENR] = Blackbody(T);
  } else {
    v[ENR] = RADIATION_MIN_ERAD;
  }
  v[FR1] = 0.;
  v[FR2] = 0.;
  v[FR3] = 0.;
  #endif
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*!
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
  g_radGrid = grid;   //cfa--grid for the opacities and the budget, also set on restart
}

/* **************************************************************** */
void Analysis (const Data *d, Grid *grid)
/*
 *
 * PURPOSE
 *
 *   Perform some pre-processing data
 *
 * ARGUMENTS
 *
 *   d:      the PLUTO Data structure.
 *   grid:   pointer to array of GRID structures
 *
 **************************************************************** */
{
  ViscousHeating(d, grid);   //cfa--every step, see pluto.ini
}

#if PHYSICS == MHD
/* ************************************************************** */
void BackgroundField (double x1, double x2, double x3, double *B0)
/*
 *
 * PURPOSE
 *
 *   Define the component of a static, curl-free background
 *   magnetic field.
 *
 **************************************************************** */
{
/* power law field for BH (Mishra: mm=-1.25, Zhu & Stone: -2.25)
  double mu   = g_inputParam[MU];
  double rmin = 1.0 * g_inputParam[RD];
  double mm   = -1.25;

  if (x1 <= rmin) {
    B0[0] = mu * cos(x2) * pow(rmin, mm) * (1.0 + sin(x2));
    B0[1] = -mu * sin(x2) * pow(rmin, mm);
  } else {
    B0[0] = mu * pow(x1 * sin(x2), mm) * cos(x2) * (1.0 + sin(x2));
    B0[1] = -mu * pow(x1 * sin(x2), mm) * sin(x2);
  }
  B0[2] = 0.0;
*/

/* dipole */
  B0[0] = 2.0 * g_inputParam[MU] * cos(x2) / (x1 * x1 * x1);
  B0[1] = g_inputParam[MU] * sin(x2) / (x1 * x1 * x1);
  B0[2] = 0.0;

/* quadrupole
  B0[0] = 1.5 * g_inputParam[MU] * (3.0 * cos(x2) * cos(x2) - 1.0) / (x1 * x1 * x1 * x1);
  B0[1] = 3.0 * g_inputParam[MU] * cos(x2) * sin(x2) / (x1 * x1 * x1 * x1);
  B0[2] = 0.0;
*/

/* octupole
  B0[0] = 2.0 * g_inputParam[MU] * (5.0 * cos(x2) * cos(x2) * cos(x2) - 3.0 * cos(x2)) / (x1 * x1 * x1 * x1 * x1);
  B0[1] = 0.5 * g_inputParam[MU] * (15.0 * cos(x2) * cos(x2) * sin(x2) - 3.0 * sin(x2)) / (x1 * x1 * x1 * x1 * x1);
  B0[2] = 0.0;
*/
}
#endif

/* ************************************************************** */
static double GasEnergy (const Data *d, int k, int j, int i)
/* cfa--internal plus kinetic energy density of one cell */
{
  double v2 = d->Vc[VX1][k][j][i]*d->Vc[VX1][k][j][i]
            + d->Vc[VX2][k][j][i]*d->Vc[VX2][k][j][i]
            + d->Vc[VX3][k][j][i]*d->Vc[VX3][k][j][i];

  return d->Vc[PRS][k][j][i] / (g_gamma - 1.0) + 0.5 * d->Vc[RHO][k][j][i] * v2;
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
  int i, j, k;
  double *x1, *x2;
  double cs2, dden, dfact, dmag;

  RBox dom_box;

  double *rhoc, *prsc;

  CoronaTable(grid, &rhoc, &prsc);

//cfa--start of the budget, also after a restart, where the step number jumps
  static int step = 0;
  if (g_budgetTbeg < 0.0 || g_stepNumber > step + 1) {
    for (i = 0; i < NBUDGET; i++) g_budget[i] = 0.0;
    g_budgetTbeg = g_time;
  }
  step = g_stepNumber;

  if (side == 0) {
/* -- Impose conditions for the solution inside domain -- */
/*MC130421: changing a primitive variable in an active zone requires
recomputing the conservative variables in that zone as well, by the call
to PrimToCons3D() --see bottom of page 51 Userguide */
    x1 = grid->xgc[IDIR];
    x2 = grid->xgc[JDIR];

/* cfa--floors only count in the domain, weight 1 before the state is
   saved as U0 (stage 1) and the RK2 weight in the later stage */
    double wfl = (g_intStage == 1) ? 1.0 : BUDGET_W;
    double e0;

    if (g_intStage == 1) DiskField(d, grid);

    TOT_LOOP(k, j, i) {
      int convert_to_cons = 0;
      int in_dom = (x1[i] >= R_PASSIVE && i >= IBEG && i <= IEND && j >= JBEG && j <= JEND && k >= KBEG && k <= KEND);
      double dVc = grid->dV[k][j][i];

//ccm--density floor, keep cs and momentum. cfa--whole domain, not only near the star
      double dfl = g_inputParam[DFRAC] * rhoc[i];
      dmag = (d->Vc[BX1][k][j][i]*d->Vc[BX1][k][j][i] + d->Vc[BX2][k][j][i]*d->Vc[BX2][k][j][i]
            + d->Vc[BX3][k][j][i]*d->Vc[BX3][k][j][i]) / (V_ALFVEN * V_ALFVEN);
      dfl  = MAX(dfl, dmag);
      if (d->Vc[RHO][k][j][i] < dfl) {
        dden = d->Vc[RHO][k][j][i];
        e0   = GasEnergy(d, k, j, i);
        cs2  = g_gamma * d->Vc[PRS][k][j][i] / d->Vc[RHO][k][j][i];

        d->Vc[RHO][k][j][i] = dfl;
        dfact = dden / d->Vc[RHO][k][j][i];

//cfa--gas added because of the field is cold and turns along, else it would heat and brake
        if (dfl > dmag) {
          d->Vc[PRS][k][j][i] = cs2 * d->Vc[RHO][k][j][i] / g_gamma;
          d->Vc[VX3][k][j][i] *= dfact;
        }
        d->Vc[VX1][k][j][i] *= dfact;
        d->Vc[VX2][k][j][i] *= dfact;

//ccm--ensure that TRC=0.0 in corona
        if (x2[j] < 0.5 * CONST_PI - atan(3.0 * g_inputParam[EPS]) ||
            x2[j] > 0.5 * CONST_PI + atan(3.0 * g_inputParam[EPS])) {
          d->Vc[TRC][k][j][i] = 0.0;
          d->Vc[TRC_UP][k][j][i] = 0.0;
        }

        if (in_dom) {
          BudgetAdd(BUD_M_DFLOOR, wfl * (d->Vc[RHO][k][j][i] - dden) * dVc);
          BudgetAdd(BUD_E_DFLOOR, wfl * (GasEnergy(d, k, j, i) - e0) * dVc);
        }
        convert_to_cons = 1;
      }

#if RADIATION
//cfa--gas temperature floor, no recombination/molecules in the model.
// Without it the surface layers cooled to ~1e3 K and collapsed.
      if (GetTemperature(d->Vc[RHO][k][j][i], d->Vc[PRS][k][j][i]) < T_GAS_MIN) {
        e0 = d->Vc[PRS][k][j][i];
        d->Vc[PRS][k][j][i] = d->Vc[RHO][k][j][i] * T_GAS_MIN / g_idealGasConst;
        if (in_dom) BudgetAdd(BUD_E_TFLOOR, wfl * (d->Vc[PRS][k][j][i] - e0) / (g_gamma - 1.0) * dVc);
        convert_to_cons = 1;
      }
#endif

      if (convert_to_cons) {
        RBoxDefine(i, i, j, j, k, k, CENTER, &dom_box);
        PrimToCons3D(d->Vc, d->Uc, &dom_box, grid);
      }
    }

    if (g_intStage == 1) DiskSource(d, grid);
    if (g_intStage == 1) DiskPush(d, grid);
    PassiveZone(d, grid);
  }

//cfa--field along the radial edges has no gradient, the one through them follows from div B = 0
  if ((side == X1_BEG || side == X1_END) && box->vpos == X2FACE) {
    int in = (side == X1_BEG) ? IBEG : IEND;
    BOX_LOOP(box, k, j, i) d->Vs[BX2s][k][j][i] = d->Vs[BX2s][k][j][in];
  }

  if (side == X1_BEG) {  /* -- X1_BEG boundary -- */
    if (box->vpos == CENTER) {

#if INNER_BOUNDARY == BOUNDARY_BH
/*############# BH: absorbing diode, cfa #####################*/
      X1_BEG_LOOP(k, j, i) {
        d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][IBEG];
        d->Vc[PRS][k][j][i] = d->Vc[PRS][k][j][IBEG];
        d->Vc[VX1][k][j][i] = d->Vc[VX1][k][j][IBEG];
        d->Vc[VX2][k][j][i] = d->Vc[VX2][k][j][IBEG];
        d->Vc[VX3][k][j][i] = d->Vc[VX3][k][j][IBEG];
        d->Vc[TRC][k][j][i] = d->Vc[TRC][k][j][IBEG];
        d->Vc[TRC_UP][k][j][i] = d->Vc[TRC_UP][k][j][IBEG];

#if PHYSICS == MHD
        d->Vc[BX1][k][j][i] = d->Vc[BX1][k][j][IBEG];
        d->Vc[BX2][k][j][i] = d->Vc[BX2][k][j][IBEG];
        d->Vc[BX3][k][j][i] = d->Vc[BX3][k][j][IBEG];
#endif

//cfa--only inflow into the hole
        if (d->Vc[VX1][k][j][i] > 0.0) {
          d->Vc[VX1][k][j][i] = 0.0;
        }

        d->Vc[RHO][k][j][i] = MAX(d->Vc[RHO][k][j][i], g_inputParam[DFRAC] * rhoc[i]);
        if (d->Vc[PRS][k][j][i] < g_inputParam[DFRAC] * rhoc[i] * 1.0e-3) {
          d->Vc[PRS][k][j][i] = g_inputParam[DFRAC] * rhoc[i] * 1.0e-3;
        }

#if RADIATION
//cfa--radiation also only streams in
        d->Vc[ENR][k][j][i] = d->Vc[ENR][k][j][IBEG];
        d->Vc[FR1][k][j][i] = MIN(d->Vc[FR1][k][j][IBEG], 0.0);
        d->Vc[FR2][k][j][i] = d->Vc[FR2][k][j][IBEG];
        d->Vc[FR3][k][j][i] = d->Vc[FR3][k][j][IBEG];
#endif
      }

#elif INNER_BOUNDARY == BOUNDARY_STAR
/*############# rotating stellar surface #####################*/
      x2 = grid->x[JDIR];

      X1_BEG_LOOP(k, j, i) {
        d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][IBEG];
        d->Vc[PRS][k][j][i] = d->Vc[PRS][k][j][IBEG];
        d->Vc[TRC][k][j][i] = 0.0;
        d->Vc[TRC_UP][k][j][i] = 0.0;

        d->Vc[VX1][k][j][i] = 0.0;
        d->Vc[VX2][k][j][i] = 0.0;
        d->Vc[VX3][k][j][i] = g_inputParam[OMEGA_STAR] * grid->x[IDIR][IBEG] * sin(x2[j]);

#if PHYSICS == MHD
        d->Vc[BX1][k][j][i] = d->Vc[BX1][k][j][IBEG];
        d->Vc[BX2][k][j][i] = d->Vc[BX2][k][j][IBEG];
        d->Vc[BX3][k][j][i] = 0.0;
#endif

        if (d->Vc[RHO][k][j][i] < g_inputParam[DFRAC] * rhoc[i]) {
          d->Vc[RHO][k][j][i] = g_inputParam[DFRAC] * rhoc[i];
        }

#if RADIATION
        d->Vc[ENR][k][j][i] = d->Vc[ENR][k][j][IBEG];   //cfa--zero gradient
        d->Vc[FR1][k][j][i] = d->Vc[FR1][k][j][IBEG];
        d->Vc[FR2][k][j][i] = d->Vc[FR2][k][j][IBEG];
        d->Vc[FR3][k][j][i] = d->Vc[FR3][k][j][IBEG];
#endif
      }
#endif

    }
  }

  if (side == X1_END) {  /* -- X1_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box, k, j, i) {
//cfa--one rule for all angles: gas leaves freely, inflowing gas is Bondi corona
        int nv, inflow = d->Vc[VX1][k][j][IEND] < 0.0;

        NVAR_LOOP(nv) d->Vc[nv][k][j][i] = d->Vc[nv][k][j][IEND];
        d->Vc[BX3][k][j][i] *= grid->x[IDIR][IEND] / grid->x[IDIR][i];   //cfa--no force across the edge
        if (inflow) {
          d->Vc[RHO][k][j][i] = rhoc[i];
          d->Vc[PRS][k][j][i] = prsc[i];
          d->Vc[VX2][k][j][i] = 0.0;
          d->Vc[VX3][k][j][i] *= grid->x[IDIR][IEND] / grid->x[IDIR][i];   //cfa--keeps its angular momentum
          d->Vc[TRC][k][j][i] = 0.0;
          d->Vc[TRC_UP][k][j][i] = 0.0;
        }

#if RADIATION
//cfa--radiation leaves freely, nothing streams back in
        d->Vc[FR1][k][j][i] = MAX(d->Vc[FR1][k][j][IEND], 0.0);
#endif
      }
    }
  }
}

#if BODY_FORCE != NO
/* ************************************************************************ */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*
 *
 *
 *
 *************************************************************************** */
{
  g[IDIR] = -1.0 / (x1 * x1);
  g[JDIR] = 0.0;
  g[KDIR] = 0.0;
}

/* ************************************************************************ */
double BodyForcePotential(double x1, double x2, double x3)
/*
 *
 *
 *
 *************************************************************************** */
{
//  return -1.0 / x1;   /* Newtonian */

  return -1.0 / (x1 - 2.0);   //ccm--Paczynski-Wiita

//  return -(1.0 / 6.0) * (exp(6.0 / x1) - 1.0);   //csk/ccm--Kluzniak-Lee

//  double q = 1.25;   /* Kluzniak-Nordstrom */
//  return -1.0 / x1 + 0.5 * (q * q / (x1 * x1));
}
#endif

#if RADIATION_VAR_OPACITIES
/* cfa--Kramers ff+bf and Thomson in cm^2/g,
     kappa_ff = C_FF g_ff (1-Z)(1+X) rho T^-3.5
     kappa_bf = C_BF g_bf Z(1+X)/t   rho T^-3.5
     kappa_es = 0.2 (1+X)                        */
#define G_BF     1.0
#define G_FF     1.0
#define T_FACTOR 1.0e1     // guillotine factor

#define C_BF 4.34e25
#define C_FF 3.68e22

static const double K_BF = C_BF * G_BF * Z_MASSFRAC * (1.0 + X_MASSFRAC) / T_FACTOR;
static const double K_FF = C_FF * G_FF * (1.0 - Z_MASSFRAC) * (1.0 + X_MASSFRAC);

/* ************************************************************** */
static double ComptonOpacity (double *v, double kappa_es)
/* cfa--Compton heating/cooling as an effective absorption opacity.
   Scattering is coherent in PLUTO, so it never exchanges energy.
   With
     kappa_c = kappa_es 4kT_r^4 / (m_e c^2 (T_g+T_r)(T_g^2+T_r^2))
   the absorption term rho kappa_c c (a_R T_g^4 - E_r) is exactly the
   nonrel. rate rho kappa_es c E_r 4k(T_g-T_r)/(m_e c^2). Needs ENR to
   be current in the implicit step, see rad_step.c.
   Above T_COMPTON_MAX the rate is held at its value there (corona is
   at ~1e11 K, far outside the validity), capping T_g inside the first
   form would let it grow as T_g^4 instead. */
{
  double Tg, Tr, Tr4, mc2, kappa_c;

  Tg  = GetTemperature(v[RHO], v[PRS]);
  Tr  = sqrt(sqrt(MAX(v[ENR], 0.0) / g_radiationConst));
  Tr4 = Tr*Tr*Tr*Tr;
  mc2 = CONST_me * CONST_c * CONST_c;

  if (Tg + Tr <= 0.0) return 0.0;

  if (Tg <= T_COMPTON_MAX) {
    kappa_c = kappa_es * 4.0 * CONST_kB * Tr4 / (mc2 * (Tg + Tr) * (Tg*Tg + Tr*Tr));
  } else if (Tr < T_COMPTON_MAX) {
    kappa_c = kappa_es * 4.0 * CONST_kB * Tr4 * (T_COMPTON_MAX - Tr)
              / (mc2 * (Tg*Tg*Tg*Tg - Tr4));
  } else {
    kappa_c = 0.0;
  }

  return MIN(kappa_c, kappa_es);   // scattering stays >= 0
}

/* ************************************************************** */
void UserDefOpacitiesAt(double *v, double x1, double x2, double *abs, double *scat)
/* cfa--opacities per unit mass in code units, with the position given
   explicitly. Also used for the kappa output in userdef_output.c. */
{
  double rho_cgs, T, kappa_ffbf, kappa_es, kappa_c, fd, gv, beta;

  rho_cgs = v[RHO] * UNIT_DENSITY;
  T       = MAX(GetTemperature(v[RHO], v[PRS]), T_OPAC_MIN);

  kappa_ffbf = (K_BF + K_FF) * rho_cgs / (T*T*T*sqrt(T));
  kappa_es   = K_ES;
  kappa_c    = ComptonOpacity(v, kappa_es);

/* decouple matter and radiation above ~0.9c. Plunging gas moves at
   several c in the PW potential, and the v^2/c^2 terms of the nonrel.
   module then blow up. Orbital speed is already 0.61c at R=6, so the
   threshold has to stay well above that. */
  beta = sqrt(v[VX1]*v[VX1] + v[VX2]*v[VX2] + v[VX3]*v[VX3]) / g_radC;
  gv   = 1.0 / (1.0 + exp(MIN((beta - BETA_DECOUPLE) / BETA_WIDTH, 50.0)));

/* energy exchange only in the disc, off below F_OPAC_MIN of the
   tracer (the corona was Compton cooled away otherwise) */
  fd = MIN(MAX(v[TRC], 0.0), 1.0);
  fd = (fd > F_OPAC_MIN) ? (fd - F_OPAC_MIN) / (1.0 - F_OPAC_MIN) : 0.0;

/* Compton moved from scattering to absorption, total stays Thomson.
   Thomson itself acts on all gas (gating it gave a dense RT-like
   sheet at the disc surface). */
  *abs  = gv * fd * (kappa_ffbf + kappa_c)      * UNIT_DENSITY * UNIT_LENGTH;
  *scat = gv * (kappa_es - fd * kappa_c)        * UNIT_DENSITY * UNIT_LENGTH;
}

/* ************************************************************** */
double TotalOpacity (double *v)
/* cfa--sum of both opacities of UserDefOpacitiesAt(), where the Compton part cancels */
{
  double T, k = 0.0, fd, gv, beta;

  beta = sqrt(v[VX1]*v[VX1] + v[VX2]*v[VX2] + v[VX3]*v[VX3]) / g_radC;
  gv   = 1.0 / (1.0 + exp(MIN((beta - BETA_DECOUPLE) / BETA_WIDTH, 50.0)));
  fd   = MIN(MAX(v[TRC], 0.0), 1.0);
  if (fd > F_OPAC_MIN) {
    T = MAX(GetTemperature(v[RHO], v[PRS]), T_OPAC_MIN);
    k = (fd - F_OPAC_MIN) / (1.0 - F_OPAC_MIN) * (K_BF + K_FF) * v[RHO] * UNIT_DENSITY / (T*T*T*sqrt(T));
  }
  return gv * (k + K_ES) * UNIT_DENSITY * UNIT_LENGTH;
}

/* ************************************************************** */
void UserDefOpacities(double *v, double *abs, double *scat)
/* called by the radiation module, (x1,x2) from g_i_rad and g_j */
{
    double x1 = g_radGrid->x[IDIR][g_i_rad];
    double x2 = g_radGrid->x[JDIR][g_j];

    UserDefOpacitiesAt(v, x1, x2, abs, scat);
}
#endif 

