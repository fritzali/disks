#define  PHYSICS                        MHD
#define  DIMENSIONS                     2
#define  GEOMETRY                       SPHERICAL
#define  BODY_FORCE                     POTENTIAL
#define  COOLING                        NO
#define  RECONSTRUCTION                 LINEAR
#define  TIME_STEPPING                  RK2
#define  NTRACER                        2
#define  PARTICLES                      NO
#define  USER_DEF_PARAMETERS            22

/* -- physics dependent declarations -- */

#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  DIVB_CONTROL                   CONSTRAINED_TRANSPORT
#define  BACKGROUND_FIELD               NO
#define  AMBIPOLAR_DIFFUSION            NO
#define  RESISTIVITY                    EXPLICIT
#define  HALL_MHD                       NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      EXPLICIT
#define  RADIATION                      YES
#define  ROTATING_FRAME                 NO

/* -- user-defined parameters (labels) -- */

#define  BETAM                          0
#define  MU                             1
#define  TEMPF                          2
#define  MDOTC                          3
#define  RD                             4
#define  EPS                            5
#define  OMG                            6
#define  BETAV                          7
#define  DFRAC                          8
#define  REDUCED_C                      9
#define  EC                             10
#define  HFAC                           11
#define  TIN                            12
#define  TOUT                           13
#define  MDOTS                          14
#define  RING1                          15
#define  RING2                          16
#define  PUSH                           17
#define  TPUSH                          18
#define  BETA0                          19
#define  TFIELD                         20
#define  PRM                            21

/* [Beg] user-defined constants (do not change this line) */

#define  BH_MASS                        (1.0e8*1.989e33)
#define  UNIT_DENSITY                   5.8e-10
#define  UNIT_LENGTH                    (CONST_G*BH_MASS/(CONST_c*CONST_c))
#define  UNIT_VELOCITY                  (sqrt(CONST_G*BH_MASS/UNIT_LENGTH))
#define  WARNING_MESSAGES               NO
#define  INTERNAL_BOUNDARY              YES
#define  INTERNAL_BOUNDARY_CFL          NO
#define  SHOCK_FLATTENING               MULTID
#define  CT_EN_CORRECTION               YES
#define  VTK_VECTOR_DUMP                YES
#define  CT_EMF_AVERAGE                 UCT_HLL
#define  LIMITER                        VANLEER_LIM
#define  CHAR_LIMITING                  NO
#define  RADIATION_VAR_OPACITIES        YES
#define  RADIATION_IMPL                 RADIATION_NEWTON_NR_RAD
#define  USE_CMA                        NO
#define  RADIATION_DIFF_LIMITING        YES

/* [End] user-defined constants (do not change this line) */ 

