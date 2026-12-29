#ifndef MODIFICATIONS_H
#define MODIFICATIONS_H

/* cfa--variables of the flat disc. RHO is the surface density, PRS the
   a third of the thermal energy, both summed over the height. This is the
   pressure if only radiation counts. The gas has its own temperature and
   adds pressure sig GASP, but only half of it is missing in PRS. Half
   thickness, its speed and GASP are carried with the gas, see DiskPhysics()
   in init.c */
#define THICK    TRC          // half thickness h of a layer with even density
#define SPEED    (TRC + 1)    // dh/dt
#define GASP     (TRC + 2)    // gas pressure over density
#define TRC_IN   (TRC + 3)    // gas that was at MARK1 at TPUSH
#define TRC_OUT  (TRC + 4)    // gas that was at MARK2 at TPUSH

/* cfa--budget terms, summed over the steps between two outputs and
   written to budget.out with every output, see init.c */
#define BUD_M_IN      0   // mass into the passive zone at R_PASSIVE, positive inward
#define BUD_M_OUT     1   // mass through the outer face, positive outward
#define BUD_M_FLOOR   2   // mass added by the density floor
#define BUD_M_SRC     3   // mass added by the source in the outer disc
#define BUD_E_FLOOR   4   // energy added by the pressure floor
#define BUD_E_RAD     5   // energy radiated by both surfaces
#define BUD_L_RAD     6   // angular momentum taken away by this radiation
#define NBUDGET       7

/* weight of one stage in the final RK2 update, U = U0 + dt (L0 + L1)/2 */
#if TIME_STEPPING == RK2
 #define BUDGET_W  0.5
#else
 #define BUDGET_W  1.0
#endif

void BudgetAdd  (int n, double val);
void BudgetWrite (void);

/* cfa--cells inside of this radius are passive, see init.c */
#define R_PASSIVE  3.0

/* cfa--steady disc and cooling, see init.c */
double DiskHeight (double r);
double Cooling (double sig, double h);

#endif
