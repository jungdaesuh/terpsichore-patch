! Copyright 2025 SPC-EPFL
! Modified 2026 in terpsichore-patch; changes listed in README_tags.
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!----------------------------------------------------------------------

C--------0---------0---------0---------0---------0---------0---------0-C
C /19.05.89/ UHS        LAST MODIFIED /15.07.04/ UHS:  TPRM    DATA    D
C--------0---------0---------0---------0---------0---------0---------0-C
C
C               TERPSICHORE FREE BOUNDARY VERSION (ANISOTROPIC PRESSURE)
C
C                 VACUUM REGION TREATED AS A PRESSURELESS, SHEARLESS
C                 PSEUDOPLASMA USING FOURIER DECOMPOSITION IN THE ANGLE
C                 VARIABLES AND FINITE HYBRID ELEMENTS IN THE RADIAL
C                 VARIABLE. GEOMETRY IS GUARANTEED TO BE CONTINOUS
C                 ACROSS THE PLASMA-VACUUM INTERFACE AND A CONDUCTING
C                 WALL CAN BE PRESCRIBED.
C
C                 FOURIER AMPLITUDES OF XI FOR m=1 MULTIPIED BY S**QN
C                 BOUNDARY CONDITION ON AXIS:  XI        = 0  FOR m.ne.1
C                                              XI*S**QN  = 0  FOR m =  1
C                 PARFAC = 0   MAKES XI/ETA BEHAVE LIKE sin/cos
C                 PARFAC = 0.5 MAKES XI/ETA BEHAVE LIKE cos/sin
C
C                       MASTER VERSION FOR CSCS/NEC-SX5...
C-----------------------------------------------------------------------
C /11.01.89/ UHS        LAST MODIFIED /15.07.04/ UHS:  MATERP1 DATA    D
C-----------------------------------------------------------------------
C
      program MATERP
C
      USE tpr_param, ONLY: iunit_16, lscreen_trp, lrun_error,
     &                    tpr_close_standalone_outputs
C.. Implicits ..
      implicit none
C
C     MAIN PROGRAM FOR TERPSICHORE
C
C     BY
C
C     D. V. ANDERSON, W. A. COOPER, R. GRUBER AND U. SCHWENN
C
C
C     LINEAR STABILITY ANALYSIS OF 3D EQUILIBRIA
C
C     EQUILIBRIA ARE GIVEN BY A FOURIER REPRESENTATION OF THE GEOMETRY
C     AND THE INVARIANT FUNCTIONS FT(TOROIDAL FLUX), IOTA=FP'/FT',
C     AND THE PRESSURE (USED TO CHECK THE ACCURACY OF THE RECONSTRUCTED
C     EQUILIBRIUM QUANTITIES LIKE P', I', J' AND EQUI (LIKE IN FIT/VMEC)
C
C-----------------------------------------------------------------------
C
C      PARAMETERS FOR GRIDPOINTS, NUMBER OF POINTS ETC.
C
C      THE $$ PARTPR DATA D STATEMENT OR THE EQUIVALENT UPDATE
C      MUST REFER TO A LOWERLEVEL $$ ... OR UPDATE, CONTAINING
C      THE PARAMETERS FOR A SPECIFIC CONFIGURATION
C
C      I.E. $$ PARSOL DATA D ETC. FOR THE SOLOV'EV TESTCASE
C
C
C      NI     : NUMBER OF RADIAL INTERVALS, NI = NRHO+1 IN VMEC
C      NJ     :   "    "  POLOIDAL INTEGRATION POINTS, NJ >= 3*MAX(M)
C      NK     :   "    "  TOROIDAL      "         "     K          N
C
C      MLMNV  : NUMBER OF R/Z MODES IN THE EQUIL. INPUT, >= LMNV(INPUT)
C      MLMNB  :   "    "        "   FOR THE MAPPING, >= LMNB(COMPUTED
C                                                       FROM THE TABLE)
C      MLMNS  :   "    "        "   FOR THE STABILITY = NUMBER OF MODES
C                                                       IN THE TABLE)C
C      ATTENTION: THE COMMON BLOCK /VMCRSP/ IS USED FOR THE
C                 MATRIX AMAT IN CHECK.
C                 IF (NA*NA) > ( 15*NJK*(NI+1)) CALL CHECK MUST BE
C                 COMMENTED AND THE INITIAL SHIFT AV0 HAS TO BE
C                 PROVIDED BY OTHER MEANS, NEV = 1!
C
C      VACUUM PARAMETERS AND DATA:
C      IVAC   : NUMBER OF PSEUDO-FLUX SURFACES IN THE VACUUM REGION
C      LMESHV : RADIAL MESH ACCUMULATION IN THE VACUUM REGION;
C               lmeshv=1 : equidistant
C               lmeshv=2,3,4,... : quadratic, cubic, quartic towards pvi
C               lmeshv=0 : exponential (not recommended).
C      DSVAC  : VALUE OF THE RADIAL COORDINATE s AT CONDUCTING WALL
C               MINUS 1.
C      NOWALL : PRESCRIBED CONDUCTING WALL--DROZDOV FORMULA(nowall=1).
C               CONDUCTING WALL SCALED FROM SHAPE OF PVI (nowall=-1)
C               CONDUCTING WALL EXTRAPOLATED FROM PVI (nowall=0).
C      NPWALL : NUMBER OF TOROIDAL FIELD PERIODS OF CONDUCTING WALL.
C      AWALL  : "MINOR" RADIUS OF CONDUCTING WALL.
C      EWALL  : ELLIPTICITY OF CONDUCTING WALL.
C      DWALL  : QUADRANGULARITY OF CONDUCTING WALL.
C      DRWAL  : HORIZONTAL TOROIDAL MODULATION OF CONDUCTING WALL
C      DZWAL  : AXISYMMETRIC ELONGATION OF CONDUCTING WALL
C      GWALL  : "MAJOR" RADIUS OF CONDUCTING WALL
C      WCT    : MODULATION PARAMETER TO APPROXIMATE CONFORMAL WALL
C      PVAC   : EXPONENT GOVERNING TRANSITION AWAY FROM PVI TO THE
C               CONDUCTING WALL (MUST BE > 1).
C      QVAC   : EXPONENT GOVERNING TRANSITION TOWARDS THE CONDUCTING
C               WALL FROM THE PVI (MUST BE > 1).
C
C-----------------------------------------------------------------------
C
      integer :: i
      real :: tim(20)
C.. External Calls ..
      external EQINVM, MTASKA, STABIN, mtaskb, second, veqrec,
     &         MTASKS_AP, TPRALLOC, TPRDEALLOC
C
      do i=1,20
         tim(i) = 0.0
      end do
C
C-----------------------------------------------------------------------
C
C
C-----------------------------------------------------------------------
C
C     EQINVM: READS R/Z FOURIERCOEFFICIENTS ON INTEGER GRID,
C             READS INVARIANTS AND ALL INFORMATION OF THE EQUILIBRIUM.
C             READS INDEX TABLE FOR FOURIERCOEFFICIENTS USED TO
C                   RECOMPUTE LAMBDA WITH THE SET USED IN BOOZER'S
C                   COORDINATES (BC).
C
C-----------------------------------------------------------------------
C
C
C    TPRALLOC:   PER-RUN RESET.  IT CLEARS lrun_error AND ARMS THE
C                RESULT GLOBALS WITH THEIR SENTINEL.  THE ARRAY
C                ALLOCATORS RUN LATER, INSIDE EQINVM, MTASKA AND
C                MTASKS_AP, BECAUSE THEIR EXTENTS COME FROM THE DECK.
C
      call TPRALLOC
C
      call EQINVM
      IF (lrun_error) THEN
         write (iunit_16,*) 'TERPSICHORE ERROR: equilibrium input ',
     &      'rejected'
         IF (lscreen_trp) write (6,*)
     &      'TERPSICHORE ERROR: equilibrium input rejected'
         error stop 'TERPSICHORE equilibrium input rejected'
      END IF
      call second(tim(1))
C-----------------------------------------------------------------------
C
C     VEQREC: Vmec EQuilibrium REConstruction.
C
C-----------------------------------------------------------------------
C
C    THE MAPPING AND VACUUM WORKSPACE (FORMERLY TPRALLOC_B HERE) IS NOW
C    ALLOCATED AT THE TAIL OF EQINVM, WHERE LMNB AND LMNL EXIST.
C
C-----------------------------------------------------------------------
      call veqrec
      if (lrun_error) error stop
     &   'TERPSICHORE equilibrium reconstruction failed'
      call second(tim(4))
C-----------------------------------------------------------------------
C
C     MTASKB: PERFORMS THE MAPPING FRM VMEC TO BOOZER COORDINATES.
C             CALL ROUTINES VMTOBO, EXTINT AND METRIC.
C
C     VMTOBO: COMPUTES AC'S Q AND THE MAPPING FUNCTIONS ALFA/GAMMA,
C             PERFORMES THE DIRECT FOURIER INTEGRALS TO OBTAIN THE
C             BOOZER COEFFICIENTS FOR R, Z AND PHI.
C             COMPUTES R, Z AND PHI OM THE HALF GRID
C
C     EXTINT: INTERPOLATES BOOZER FOURIER AMPLITUDES OF R/Z/PHI ONTO
C             INTEGER GRID. CALCULATES THESE VARIABLES IN REAL SPACE.
C
C     METRIC: COMPUTES UPPER AND LOWER METRIC ELEMENTS IN BC,
C             USING HALF GRID VALUES AND INTEGER GRID VALUES
C             OBTAINED BY INTERPOLATION.
C             COMPUTES S-DERIVATIVES OF BJAC, AT THE BOUNDARY AGAIN
C             BY INTERPOLATION.
C
C     PLAVAC: CALCULATES R, Z, PHI AND THEIR DERIVATIVES AT THE
C             PLASMA-VACUUM INTERFACE (PVI).
C
C     CONWAL: CALCULATES R, Z, PHI AND THEIR DERIVATIVES WITH RESPECT
C             TO THE BOOZER ANGLES AT A PRECRIBED CONDUCTING WALL.
C
C     VACMET: CONSTRUCTS THE JACOBIAN AND ALL THE LOWER METRIC ELEMENTS
C             ON A HALF-GRID RADIAL MESH IN THE VACUUM REGION.
C
C     BOPHYS: COMPUTES EQUILIBRIUM QUANTITIES IN BC AND ALL RADIAL
C             FUNCTIONS IN PLASMA DOMAIN NEEDED FOR STABILITY.
C
C-----------------------------------------------------------------------
      call mtaskb
      IF (lrun_error) THEN
         write (iunit_16,*) 'TERPSICHORE ERROR: vacuum stage failed'
         IF (lscreen_trp) write (6,*)
     &      'TERPSICHORE ERROR: vacuum stage failed'
         error stop 'TERPSICHORE vacuum stage failed'
      END IF
      call second(tim(5))
C-----------------------------------------------------------------------
Cplot      IF (LPRESS.EQ.1)
Cplot     $CALL SFBCPL
C-----------------------------------------------------------------------
C
C     STABIN: READS COEFFICIENT TABLE FOR THE STABILITY COMPUTATION,
C             COMPUTES SIN/COS FUNCTIONS FOR THOSE.
C
C-----------------------------------------------------------------------
      call STABIN
      IF (lrun_error) THEN
         write (iunit_16,*) 'TERPSICHORE ERROR: stability input ',
     &      'rejected'
         IF (lscreen_trp) write (6,*)
     &      'TERPSICHORE ERROR: stability input rejected'
         error stop 'TERPSICHORE stability input rejected'
      END IF
C-----------------------------------------------------------------------
C
C    THE STABILITY MATRICES (FORMERLY TPRALLOC_A HERE) ARE NOW ALLOCATED
C    AT THE HEAD OF MTASKA, WHERE LMNS EXISTS.
C
C-----------------------------------------------------------------------
C
C     MTASKA: PROVIDES MULTITASKED CALCULATION OF THE FOURIER
C             INTEGRALS C0...C9 IN FOURIN
C             COMPUTES THE LHS AND THE RHS MATRICES(lhsmat and rhsmat)
C
C-----------------------------------------------------------------------
      call MTASKA
      call second(tim(6))
C-----------------------------------------------------------------------
C
C     LHSMAT: COMPUTES  LHS MATRIX
C
C-----------------------------------------------------------------------
Cpara      CALL LHSMAT
C-----------------------------------------------------------------------
C
C     RHSMAT: COMPUTES  RHS MATRIX
C
C-----------------------------------------------------------------------
Cpara      CALL RHSMAT
C-----------------------------------------------------------------------
C
C     MTASKS: CONTAINS
C
C     FILTER: SWITCHES SIGNS OF LHS, STORES LHS FOR PAMERA
C
C     CHECK : SOLVES SAME PROBLEM WITH EISPACK
C
C     PAMERA: SOLVES NEV EV PROBLEM BY INVERSE VECTOR ITERATION
C
C     ENERGY: RECONSTRUCTS POTENTIAL AND KINETIC ENERGY CONTRIBUTIONS
C             AND THE RAYLEIGH QOUTIENT WK/WP
C             RESTORES ALL MATRICES
C
C     PARVEC: COMPUTES FOURIER AMPLITUDES OF THE COMPONENT OF THE
C             DISPLACEMENT VECTOR PARALLEL TO B
CC
C     RESTOR: RESTORE STABILITY MATRIX FOR NEW EIGENVALUE COMPUTATION
C
C-----------------------------------------------------------------------
        call MTASKS_AP
        IF (lrun_error) THEN
           write (iunit_16,*) 'TERPSICHORE ERROR: eigenvalue solve ',
     &        'failed'
           IF (lscreen_trp) write (6,*)
     &        'TERPSICHORE ERROR: eigenvalue solve failed'
           error stop 'TERPSICHORE eigenvalue solve failed'
        END IF
        call second(tim(7))
C-----------------------------------------------------------------------
C
C
 1020 format (' Timing in subroutine eqinvm =',1p1e15.6,' seconds')
C
      IF (lscreen_trp) write (6,1020) tim(1)
C--sh-000831 1021   format (" Timing in subroutine lgikvm =",1p1e15.6, " seconds")
C--sh-000831 1022   format (" Timing in subroutine mtaskl =",1p1e15.6, " seconds")
C 1023   format (" Timing in subroutine vforce =",1p1e15.6, " seconds")
 1023 format (' Timing in subroutine veqrec =',1p1e15.6,' seconds')
C        write (6,1021) tim(2)-tim(1)
C         write (6,1022) tim(3)-tim(2)
C         write (6,1023) tim(4)-tim(3)
      IF (lscreen_trp) write (6,1023) tim(4)-tim(1)
 1024 format (' Timing in subroutine mtaskb =',1p1e15.6,' seconds')
      IF (lscreen_trp) write (6,1024) tim(5)-tim(4)
C--sh-000831 1025   format (" Timing in subroutine bophys =",1p1e15.6, " seconds")
 1026 format (' Timing in subroutine mtaska =',1p1e15.6,' seconds')
C        write (6,1025) tim(6)-tim(5)
      IF (lscreen_trp) write (6,1026) tim(6)-tim(5)
 1027 format (' Timing in solver subroutines=',1p1e15.6,' seconds')
      IF (lscreen_trp) write (6,1027) tim(7)-tim(6)
 1028 format (' Timing in subroutine parvec =',1p1e15.6,' seconds')
C      write (6,1028) tim(8)-tim(7)
 1029 format (' Timing in subroutine recper =',1p1e15.6,' seconds')
C      write (6,1029) tim(9)-tim(8)
 1030 format (' Total running time          =',1p1e15.6,' seconds')
C       write (6,1029)tim(10)-tim(9)
C       write (6,1030) tim(10)
        call second(tim(9))
      IF (lscreen_trp) write (6,1030) tim(9)
C-----------------------------------------------------------------------
C
C     TPRDEALLOC: RELEASES EVERY MODULE-SCOPE ALLOCATABLE THAT
C             TPRALLOC_B/TPRALLOC_A/TPRALLOC_S, EQINVM AND STABIN
C             CREATED.  THE STANDALONE DRIVER STOPS ON THE NEXT LINE,
C             SO THIS IS THE CONTRACT, NOT THE MEMORY, THAT MATTERS:
C             THE NORMAL EXIT IS SYMMETRIC WITH THE ALLOCATORS AND AN
C             EMBEDDING HOST CAN RUN THE SAME SEQUENCE AGAIN.
C             THE TWO ERROR TERMINATORS ABOVE DO NOT CALL IT ON
C             PURPOSE: THEY ERROR STOP AT ONCE, SO THE IMAGE IS TORN
C             DOWN ANYWAY, AND A HOST THAT WANTS TO RETRY AFTER A
C             REJECTED DECK CALLS TPRDEALLOC ITSELF INSTEAD OF
C             TERMINATING.
C
C-----------------------------------------------------------------------
      call TPRDEALLOC
      call tpr_close_standalone_outputs
      stop
      end program materp
