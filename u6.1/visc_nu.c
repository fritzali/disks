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
  double h, om, nu, beta, Bg[3], Bpol2, rcyl;

  rcyl = x1*sin(x2);
  *nu1 = *nu2 = 0.0;
  if (DiskCoeff(x1, rcyl) <= 0.0) return;   //cfa--0 around the axis, R <= 2
  if (x1 < R_PASSIVE) return;               //cfa--would limit the time step

//cfa--nu = 2/3 alpha h^2 Omega, height of the steady disc, fixed in time.
// FrictionFactor is 1 for DFRIC = 1, otherwise it takes out changes of the density
  h  = DiskHeight(rcyl);
  om = 1.0/(sqrt(rcyl)*(rcyl - 2.0));
  nu = 2./3.*g_inputParam[BETAV]*h*h*om*FrictionFactor(x1);

#if PHYSICS == MHD
  #if (BACKGROUND_FIELD == YES)
    BackgroundField(x1, x2, x3, Bg);
    Bpol2 = (v[BX1]+Bg[0])*(v[BX1]+Bg[0]) + (v[BX2]+Bg[1])*(v[BX2]+Bg[1]);
  #else
    Bpol2 = (v[BX1])*(v[BX1]) + (v[BX2])*(v[BX2]);
  #endif
  beta = 2.*v[PRS]/Bpol2;
  if (beta > 0.5) {
//cfa--viscous only in disc material, tracer clipped to [0,1]
    *nu1 = v[RHO]*nu*MIN(MAX(v[TRC], 0.0), 1.0);
  } else {
    *nu1 = 0.0;
  }
#else
//cfa--viscous only in disc material, tracer clipped to [0,1]
  *nu1 = v[RHO]*nu*MIN(MAX(v[TRC], 0.0), 1.0);
#endif
} 

