#include "pluto.h"
#include "modifications.h"

/* *************************************************************** */
void ComputeUserVar (const Data *d, Grid *grid)
/*
 *
 *  PURPOSE
 *
 *    Define user-defined output variables
 *
 ***************************************************************** */
{
  int i, j, k, nv;
  double vi[NVAR], nu1, nu2;
  double ***nu   = GetUserVar("nu");
  double ***cool = GetUserVar("cool");

//cfa--budget terms since the last output (init.c)
  BudgetWrite();

  DOM_LOOP(k, j, i) {
    NVAR_LOOP(nv) vi[nv] = d->Vc[nv][k][j][i];
    Visc_nu(vi, grid->x[IDIR][i], grid->x[JDIR][j], grid->x[KDIR][k], &nu1, &nu2);
    nu[k][j][i]   = nu1;
    if (grid->x[IDIR][i] < R_PASSIVE) {
      cool[k][j][i] = 0.0;
      continue;
    }
    cool[k][j][i] = (3.0 * vi[PRS] - 1.5 * vi[RHO] * vi[GASP]) * Cooling(vi[RHO], vi[THICK]);   // both surfaces
  }
}
/* ************************************************************* */
void ChangeOutputVar ()
/* 
 *
 * 
 *************************************************************** */
{
  SetOutputVar("nu",   DBL_OUTPUT, YES);
  SetOutputVar("cool", DBL_OUTPUT, YES);
}
