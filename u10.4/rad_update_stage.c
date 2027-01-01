/* ///////////////////////////////////////////////////////////////////// */
/*!
  \file
  \brief   Single stage explicit integration for the radiation fields.

  \authors J. D. Melon Fuksman (fuksman@mpia.de)
  
  \date    Jan 7, 2020
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
static void RadStates (const Sweep *sweep, int beg, int end, Grid *grid)
/* cfa--States() of plm_states.c for the variables that the radiation uses */
{
  static const int list[] = {RHO, VX1, VX2, VX3, PRS, TRC, ENR, FR1, FR2, FR3};
  const int nl = sizeof(list) / sizeof(int);
  int    i, l, nv;
  double **v = sweep->stateC.v, **vp = sweep->stateL.v, **vm = sweep->stateR.v - 1;
  double **up = sweep->stateL.u, **um = sweep->stateR.u - 1, dvp, dvm, lim, cp, cm, wp, wm, dp, dm;
  PLM_Coeffs plm_coeffs;

  PLM_CoefficientsGet (&plm_coeffs, g_dir);
  for (i = beg; i <= end; i++) {
    cp = plm_coeffs.cp[i]; cm = plm_coeffs.cm[i];
    wp = plm_coeffs.wp[i]; wm = plm_coeffs.wm[i];
    dp = plm_coeffs.dp[i]; dm = plm_coeffs.dm[i];
    if (sweep->flag[i] & FLAG_FLAT) {
      for (l = 0; l < nl; l++) { nv = list[l]; vp[i][nv] = vm[i][nv] = v[i][nv]; }
    } else {
      for (l = 0; l < nl; l++) {
        nv  = list[l];
        dvp = (v[i+1][nv] - v[i][nv]) * wp;
        dvm = (v[i][nv] - v[i-1][nv]) * wm;
        if (sweep->flag[i] & FLAG_MINMOD) { SET_MM_LIMITER(lim, dvp, dvm, cp, cm); }
        else                              { SET_LIMITER(lim, dvp, dvm, cp, cm); }
        vp[i][nv] = v[i][nv] + lim*dp;
        vm[i][nv] = v[i][nv] - lim*dm;
      }
      RadFluxLimFlatten (v[i], vp[i], vm[i]);
    }
    for (nv = ENR; nv <= FR3; nv++) { up[i][nv] = vp[i][nv]; um[i][nv] = vm[i][nv]; }
  }
}

//#if TRAPEZOIDAL_RULE == NO
#if RADIATION_NR
/* ********************************************************************* */
void UpdateRadStage(Data *d, Data_Arr Uc, Data_Arr Us, double **aflux,
                 double dt, timeStep *Dts_rad, Grid *grid)
/*!
 * 
 * \param [in,out]  d        pointer to PLUTO Data structure
 * \param [in,out]  Uc       zone-centered data array containing conservative variables
 *                           at the previous time step to be updated
 * \param [out]     aflux    interface fluxes needed for refluxing operations 
 *                           (only with AMR)
 * \param [in]      dt       the time step for the current update step
 * \param [in,out]  Dts_rad  pointer to time step structure
 * \param [in]      grid     pointer to Grid structure
 *********************************************************************** */
{
  int  i, j, k;
  int  nv, dir, beg_dir, end_dir;
  int ntot, nbeg, nend;
  int  *ip;

  static Sweep sweep;
  State *stateC = &(sweep.stateC);
  State *stateL = &(sweep.stateL);

  double *inv_dl, dl2;
  static double ***C_dt;
  RBox  sweepBox;

  beg_dir = 0;
  end_dir = DIMENSIONS-1;

/* --------------------------------------------------------
   0. Allocate memory & reset arrays.
      C_dt is an array used to store the inverse time
      step for the hyperbolic solve.
   -------------------------------------------------------- */

  if (stateC->v == NULL){
    MakeState (&sweep);    
    #if DIMENSIONS > 1
    C_dt = ARRAY_3D(NX3_MAX, NX2_MAX, NX1_MAX, double);
    #endif 
  }

#if DIMENSIONS > 1
  if (g_intStage == 1){
    KTOT_LOOP(k) JTOT_LOOP(j){
      memset ((void *)C_dt[k][j],'\0', NX1_TOT*sizeof(double));
    }
  }
#endif 

/* --------------------------------------------------------
   1. Update conservative solution array with hyperbolic 
      terms only.
   -------------------------------------------------------- */

  for (dir = beg_dir; dir <= end_dir; dir++){

    g_dir = dir;  

    #if !INCLUDE_JDIR
    if (g_dir == JDIR) continue;
    #endif

  /* -- 2b. Set integration box for current update -- */

    RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &sweepBox);
    RBoxSetDirections (&sweepBox, g_dir);
    SetVectorIndices (g_dir);

//cfa--the enlarged box is only needed for the electric field, not here
    ResetState(d, &sweep, grid);

    ntot = grid->np_tot[g_dir];
    nbeg = *sweepBox.nbeg;
    nend = *sweepBox.nend;
    BOX_TRANSVERSE_LOOP(&sweepBox, k,j,i){
      ip  = sweepBox.n;
      g_i = i;  g_j = j;  g_k = k;
      for ((*ip) = 0; (*ip) < ntot; (*ip)++) {
        NVAR_LOOP(nv) stateC->v[*ip][nv] = d->Vc[nv][k][j][i];
        sweep.flag[*ip] = d->flag[k][j][i];
      }
      
      CheckNaN (stateC->v, 0, ntot-1,0);
      RadStates (&sweep, nbeg - 1, nend + 1, grid);
      d->radiationRiemannSolver (&sweep, nbeg - 1, nend, Dts_rad->cmax, grid);
    
      RadRightHandSide (&sweep, Dts_rad, nbeg, nend, dt, grid);
    
    /* -- Update:  U = U + dt*R -- */

      for ((*ip) = nbeg; (*ip) <= nend; (*ip)++) { 
        NRAD_LOOP(nv) Uc[k][j][i][nv] += sweep.rhs[*ip][nv];
      }
      // #ifdef CHOMBO // To be replaced with new AMR
      // for ((*ip) = nbeg-1; (*ip) <= nend; (*ip)++) { 
      //   NMHD_LOOP(nv) sweep.flux[*ip][nv] = 0.0;
      // }
      // StoreAMRFlux (sweep.flux, aflux, 0, 0, NVAR-1, nbeg-1, nend, grid);
      // #endif

    /* -- Compute inverse hyperbolic time step - */

      #if DIMENSIONS > 1
      if (g_intStage == 1){
        double q = 1.0;
        inv_dl = GetInverse_dl(grid);
        #if (RING_AVERAGE > 1) && (GEOMETRY == POLAR)
        if (g_dir == JDIR) q = 1.0/grid->ring_av_csize[g_i];
        #elif (RING_AVERAGE > 1) && (GEOMETRY == SPHERICAL)
        if (g_dir == KDIR) q = 1.0/grid->ring_av_csize[g_j];
        #endif
        
        for ((*ip) = nbeg; (*ip) <= nend; (*ip)++) {
          C_dt[k][j][i] += 0.5*(Dts_rad->cmax[(*ip)-1] + Dts_rad->cmax[*ip])*inv_dl[*ip]*q;
        }
      }
      #else
      inv_dl = GetInverse_dl(grid);
      for ((*ip) = nbeg-1; (*ip) <= nend; (*ip)++) { 
        Dts_rad->invDt_hyp = MAX(Dts_rad->invDt_hyp, Dts_rad->cmax[*ip]*inv_dl[*ip]);
      }
      #endif

    }

  }

/* -------------------------------------------------------------------
   2. Reduce dt for dimensionally unsplit schemes.
   ------------------------------------------------------------------- */

#if DIMENSIONS > 1
  if (g_intStage == 1){
    DOM_LOOP(k,j,i) Dts_rad->invDt_hyp = MAX(Dts_rad->invDt_hyp, C_dt[k][j][i]);
    Dts_rad->invDt_hyp /= (double)(INCLUDE_IDIR + INCLUDE_JDIR + INCLUDE_KDIR);
  }
#endif
}
#endif
//#endif /* TRAPEZOIDAL_RULE == NO */
