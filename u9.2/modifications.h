#ifndef MODIFICATIONS_H
#define MODIFICATIONS_H

/* cfa--budget terms, summed over the steps between two outputs and
   written to budget.out with every output, see init.c */

#define BUD_M_IN      0   // mass through the face at R_PASSIVE, positive inward
#define BUD_M_OUT     1   // mass through the outer face, positive outward
#define BUD_R_IN      2   // radiation energy through the face at R_PASSIVE, positive inward
#define BUD_R_OUT     3   // radiation energy through the outer face, positive outward
#define BUD_M_DFLOOR  4   // mass added by the density floor
#define BUD_E_DFLOOR  5   // gas energy added by the density floor
#define BUD_E_TFLOOR  6   // gas energy added by the temperature floor
#define BUD_Q_VISC    7   // viscous heating
#define BUD_Q_RAD     8   // gas energy given to the radiation in the implicit step
#define BUD_T_IN      9   // disc mass (tracer) through the face at R_PASSIVE, positive inward
#define BUD_M_SRC     10  // mass added by the source in the outer disc
#define NBUDGET       11

/* weight of one stage in the final RK2 update, U = U0 + dt (L0 + L1)/2 */
#if TIME_STEPPING == RK2
 #define BUDGET_W  0.5
#else
 #define BUDGET_W  1.0
#endif

void BudgetAdd  (int n, double val);
void BudgetWrite (void);
Grid *BudgetGrid (void);

/* cfa--cells inside of this radius are passive, see init.c */
#define R_PASSIVE  3.0

/* cfa--region and disc height for the viscosity, see init.c */
double DiskCoeff (double r, double rcyl);
double DiskHeight (double rcyl);

#if RADIATION_VAR_OPACITIES
double TotalOpacity (double *v);
void UserDefOpacitiesAt(double *v, double x1, double x2, double *abs, double *scat);
#endif

/* cfa--largest stable step of the radiation, see rad_substepping.c and main.c */
extern double g_dtRad;

#endif

