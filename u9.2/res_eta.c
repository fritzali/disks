#include "pluto.h"
#include "modifications.h"

/* ************************************************************** */
void Resistive_eta (double *v, double x1, double x2, double x3, double *J, double *eta)
/* cfa--the viscosity stands in for turbulence, which mixes the field as well.
   So the field diffuses with the viscosity over PRM, only in disc material */
{
  double nu1, nu2;

  Visc_nu(v, x1, x2, x3, &nu1, &nu2);
  eta[IDIR] = eta[JDIR] = eta[KDIR] = nu1 / (v[RHO] * g_inputParam[PRM]);
}
