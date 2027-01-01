/* ///////////////////////////////////////////////////////////////////// */
/*! 
 \file
 \brief Compute the flux for the (M1) radiation transport equations.

  Compute the flux of the conservative radiation transport equations
  in the direction given by ::g_dir.
  This function defines the component of the hyperbolic flux tensor 
  of the standard RHD equations.\n
  In what follows:
  - \c FRn is the flux component in the direction 
    given by ::g_dir (normal, \c "n")
  - \c FRt and \c FRb are the transverse components
    (tangent \c "t" and bi-tangent \c "b").

  \authors J. D. Melon Fuksman (fuksman@mpia.de)
  \date    Dec 03, 2021

*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void RadFlux (const State *state, int beg, int end)
/*
 * \param [in,out]  state   Pointer to a state structure
 * \param [in]      beg     initial index of computation 
 * \param [in]      end     final   index of computation
 *
 *********************************************************************** */
{
  int    nv, i;
  double *u, *fx ;

  for (i = beg ; i <= end; i++) {
    u  = state->u[i];
    fx = state->flux[i];
    
    fx[ENR] = u[FRn] ;
//cfa--EddTensor() for the three components, common factors once
    {
      double F = u[FR1]*u[FR1] + u[FR2]*u[FR2] + u[FR3]*u[FR3], n, m, f2, chi, a, b, t;
      if (F < 1e-150 || u[ENR] < 1e-150) {
        for (nv = FR1; nv <= FR3; nv++) fx[nv] = (nv == FRn ? 0.33333333333333 : 0.0) * u[ENR];
      } else {
        F = sqrt(F);
        n = u[FRn]/F;
        if (F > u[ENR]) { a = 1.0; b = 0.0; }
        else {
          f2  = F/u[ENR]; f2 = f2*f2;
          chi = (1.5 + 2.0*f2)/(5.0 + 2.0*sqrt(4.0 - 3.0*f2));
          a   = 3.0*chi - 0.5; b = 0.5 - chi;
        }
        for (nv = FR1; nv <= FR3; nv++) {
          m = u[nv]/F;
          t = a*m*n;
          if (nv == FRn) t += b;
          fx[nv] = t*u[ENR];
        }
      }
    }
    
    #if RADIATION_NR
     NRAD_LOOP(nv) fx[nv] *= g_reducedC ;
    #endif
  }
}
