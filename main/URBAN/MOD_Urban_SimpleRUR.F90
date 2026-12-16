#include <define.h>

MODULE MOD_Urban_SimpleRUR
! -----------------------------------------------------------------------
! !DESCRIPTION:
!  Two-layer simplified RUR aerodynamic parameter B.
!
! -----------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_Vars_Global

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: SimpleRUR_B

CONTAINS

   SUBROUTINE SimpleRUR_B(hroof, hroof_std, froof, hlr, RUR_B)
! -----------------------------------------------------------------------
! !DESCRIPTION:
!  Calculate B from the full equal-area, two-height distribution.
! -----------------------------------------------------------------------
      IMPLICIT NONE

      real(r8), parameter   :: vonkar = 0.4

!-------------------------- Dummy Arguments ----------------------------
      real(r8), intent(in)  :: hroof     ! building mean height [m]
      real(r8), intent(in)  :: hroof_std ! building height STD  [m]
      real(r8), intent(in)  :: hlr       ! average building height to their side length [-]
      real(r8), intent(in)  :: froof     ! building cover [-]

      real(r8), intent(out) :: RUR_B    ! dimensionless simplified RUR B

!-------------------------- Local Variables ----------------------------
      real(r8) :: fai
      real(r8) :: cv, hroof_, edges(3), delta(2), weight(2)
      real(r8) :: rp(2), rp_eff, alpha
      real(r8) :: layer_alpha, ctmp, layer_fai
      real(r8) :: AA
      integer  :: i

!-----------------------------------------------------------------------
      RUR_B = 0. 

      cv     = hroof_std / hroof
      hroof_ = hroof + hroof_std
      fai    = 4/PI*hlr*froof

      edges  = (/0.     , hroof-hroof_std, hroof_/)
      weight = (/1. - cv, cv                     /)
      rp     = (/1.     , 0.5                    /)

      delta  = edges(2:3) - edges(1:2)
      rp_eff = 1. - cv/2.
      alpha  = 9.6 * fai

      AA   = 0.81**2 * (1.2*2.*alpha)/(4.*vonkar**2) * exp(-2.*alpha)
      ctmp = 0.

      DO i = 1, 2

         IF (delta(i) <= 0.) CYCLE
         layer_fai   = fai * weight(i)
         layer_alpha = alpha * (rp(i)/rp_eff)**(-0.05)

         RUR_B = RUR_B + AA * layer_fai*hroof_/layer_alpha/delta(i) &
               * exp(ctmp) &
               * (exp(2.*layer_alpha*delta(i)/hroof_) - 1.)
         ctmp  = ctmp + 2.*layer_alpha*delta(i)/hroof_
      ENDDO

   END SUBROUTINE SimpleRUR_B

END MODULE MOD_Urban_SimpleRUR
! ---------- EOP ------------
