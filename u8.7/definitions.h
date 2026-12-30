#define  PHYSICS                        HD
#define  DIMENSIONS                     2
#define  GEOMETRY                       POLAR
#define  BODY_FORCE                     POTENTIAL
#define  COOLING                        NO
#define  RECONSTRUCTION                 LINEAR
#define  TIME_STEPPING                  RK2
#define  NTRACER                        4
#define  PARTICLES                      NO
#define  USER_DEF_PARAMETERS            12

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  INCLUDE_LES                    NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      EXPLICIT
#define  RADIATION                      NO
#define  ROTATING_FRAME                 NO

/* -- user-defined parameters (labels) -- */

#define  RD                             0
#define  BETAV                          1
#define  HFAC                           2
#define  TIN                            3
#define  TOUT                           4
#define  MDOTS                          5
#define  RING1                          6
#define  RING2                          7
#define  PUSH                           8
#define  TPUSH                          9
#define  MARK1                          10
#define  MARK2                          11

/* [Beg] user-defined constants (do not change this line) */

#define  BH_MASS                        (1.0e8*1.989e33)
#define  UNIT_DENSITY                   5.8e-10
#define  UNIT_LENGTH                    (CONST_G*BH_MASS/(CONST_c*CONST_c))
#define  UNIT_VELOCITY                  (sqrt(CONST_G*BH_MASS/UNIT_LENGTH))
#define  WARNING_MESSAGES               NO
#define  INTERNAL_BOUNDARY              YES
#define  INTERNAL_BOUNDARY_CFL          NO
#define  SHOCK_FLATTENING               NO
#define  LIMITER                        VANLEER_LIM
#define  CHAR_LIMITING                  NO
#define  USE_CMA                        NO

/* [End] user-defined constants (do not change this line) */ 
