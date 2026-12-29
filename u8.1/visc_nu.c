/* /////////////////////////////////////////////////////////////////// */
/*! \file  
 *  \brief Specification of explicit first and second viscosity coefficients*/
/* /////////////////////////////////////////////////////////////////// */
#include "pluto.h"
#include "modifications.h"
/* ************************************************************************** */
void Visc_nu(double *v, double x1, double x2, double x3,
             double *nu1, double *nu2)
/*! 
 *
 *  \param [in]      v  pointer to data array containing cell-centered quantities
 *  \param [in]      x1 real, coordinate value 
 *  \param [in]      x2 real, coordinate value 
 *  \param [in]      x3 real, coordinate value 
 *  \param [in, out] nu1  pointer to first viscous coefficient
 *  \param [in, out] nu2  pointer to second viscous coefficient
 *
 *  \return This function has no return value.
 * ************************************************************************** */
{
//cfa--nu = 2/3 alpha H^2 Omega, height of the steady disc, fixed in time
  double h  = DiskHeight(x1);
  double om = 1.0/(sqrt(x1)*(x1 - 2.0));

  *nu1 = *nu2 = 0.0;
  if (x1 < R_PASSIVE) return;               //cfa--would limit the time step
  *nu1 = v[RHO]*2./3.*g_inputParam[BETAV]*h*h*om;
}
