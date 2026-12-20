!
! Copyright (C) 2001-2027 Quantum ESPRESSO Foundation
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!--------------------------------------------------------------------
subroutine sph_bes (msh, r, q, l, jl)
  !$acc routine vector
  !--------------------------------------------------------------------
  !! Compute spherical Bessel functions jl(x) for 0 <= l <=6
  !! Not-so-smart algorithm using series expansion for small x,
  !! analytic expressions otherwise
  !! OpenACC vector routine, calls to upf_error are not possible
  !
  USE upf_kinds, only: DP
  USE upf_const, only: eps14
  !
  implicit none
  !
  integer, intent(in) :: msh
  !! number of grid points points
  integer, intent(in) :: l
  !! angular momentum (-1 <= l <= 6)
  real(DP), intent(in) :: r (msh)
  !! radial grid
  real(DP), intent(in) :: q
  !! q
  real(DP), intent(out) :: jl (msh)
  !! Output: Spherical Bessel function \(j_l(q*r(i))\)
  !
  ! xseries = convergence radius of the series for small x of j_l(x)
  real(DP) :: x, xl, xseries = 0.05_dp
  integer :: i, ir, ir0
  integer :: semifact
  !
  if (l < 0 .or. l > 6) stop ! call upf_error ('sph_bes', 'bad value of l', 1)

  !  case q=0

  if (abs (q) < eps14) then
     if (l == 0) then
        x = 1.0_dp
     else
        x = 0.0_dp
     end if
     !$acc loop vector
     do ir = 1, msh
        jl(ir) = x
     enddo
     return
  end if 

  ! series expansion for small values of the argument: at small x=q*r
  ! the analytical expressions are numerically unstable
  ! ir0 is the first grid point for which q*r(ir0) > xseries*(l+1)
  ! Note: radius increases with l because instability becomes more serius
  !       at higher l

  ir0 = msh+1
  !$acc loop vector
  do ir = 1, msh
     if ( abs (q * r (ir) ) > xseries*(l+1) ) then
        ir0 = ir
        exit
     end if
  end do
  !$acc loop vector
  do ir = 1, ir0 - 1
     x = q * r (ir)
     if ( l == 0 ) then
        xl = 1.0_dp
     else
        xl = x**l
     end if
     !--
     semifact = 1
     !$acc loop seq reduction(*:semifact)
     do i = 2*l+1, 1, -2
       semifact = i*semifact
     enddo
     !---
     jl (ir) = xl/DBLE(semifact) * &
                ( 1.0_dp - x**2/1.0_dp/2.0_dp/DBLE(2*l+3) * &
                ( 1.0_dp - x**2/2.0_dp/2.0_dp/DBLE(2*l+5) * &
                ( 1.0_dp - x**2/3.0_dp/2.0_dp/DBLE(2*l+7) * &
                ( 1.0_dp - x**2/4.0_dp/2.0_dp/DBLE(2*l+9) ) ) ) )
  end do

  ! points with ir > ir0 are treated analytically

  if (l == 0) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = sin (q * r (ir) ) / (q * r (ir) )
     enddo

  elseif (l == 1) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = (sin (q * r (ir) ) / (q * r (ir) ) - &
                  cos (q * r (ir) ) ) / (q * r (ir) )
     enddo

  elseif (l == 2) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = ( (3.d0 / (q*r(ir)) - (q*r(ir)) ) * sin (q*r(ir)) - &
                    3.d0 * cos (q*r(ir)) ) / (q*r(ir))**2
     enddo

  elseif (l == 3) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = (sin (q*r(ir)) * &
                 (15.d0 / (q*r(ir)) - 6.d0 * (q*r(ir)) ) + &
                 cos (q*r(ir)) * ( (q*r(ir))**2 - 15.d0) ) / &
                 (q*r(ir)) **3
     enddo

  elseif (l == 4) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = (sin (q*r(ir)) * &
                 (105.d0 - 45.d0 * (q*r(ir))**2 + (q*r(ir))**4) + &
                 cos (q*r(ir)) * &
                 (10.d0 * (q*r(ir))**3 - 105.d0 * (q*r(ir))) ) / &
                    (q*r(ir))**5
     enddo

  elseif (l == 5) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = (-cos(q*r(ir)) - &
                  (945.d0*cos(q*r(ir))) / (q*r(ir)) ** 4 + &
                  (105.d0*cos(q*r(ir))) / (q*r(ir)) ** 2 + &
                  (945.d0*sin(q*r(ir))) / (q*r(ir)) ** 5 - &
                  (420.d0*sin(q*r(ir))) / (q*r(ir)) ** 3 + &
                  ( 15.d0*sin(q*r(ir))) / (q*r(ir)) ) / (q*r(ir))
     enddo

  elseif (l == 6) then

     !$acc loop vector
     do ir = ir0, msh
       jl (ir) = ((-10395.d0*cos(q*r(ir))) / (q*r(ir))**5 + &
                  (  1260.d0*cos(q*r(ir))) / (q*r(ir))**3 - &
                  (    21.d0*cos(q*r(ir))) / (q*r(ir))    - &
                             sin(q*r(ir))                   + &
                  ( 10395.d0*sin(q*r(ir))) / (q*r(ir))**6 - &
                  (  4725.d0*sin(q*r(ir))) / (q*r(ir))**4 + &
                  (   210.d0*sin(q*r(ir))) / (q*r(ir))**2 ) / (q*r(ir))
        !x = q*r(ir)
        ! next formula might be more stable for small values of x
        ! it might be less stable for large values of x, tough
        !jl (ir) =( 10395.d0*(sin(x)-x*cos(x)) + &
        !          ( 1260.d0*x*cos(x)-4725.d0*sin(x) ) * x**2 - &
        !              21.d0*cos(x) * x**5 - sin(x)*x**6 + &
        !             210.d0*sin(x) * x**4 ) / x**7
     enddo

  endif

  return

end subroutine sph_bes
!
SUBROUTINE sph_dbes ( nr, r, xg, l, jl, djl )
  !
  !! Calculates \(x*dj_l(x)/dx\) using the recursion formula:
  !! $$ dj_l(x)/dx = l/x j_l(x) - j_{l+1}(x) $$
  !! for \(l=0\), and for \(l>0\):
  !! $$ dj_l(x)/dx = j_{l-1}(x) - (l+1)/x j_l(x) $$
  !! Requires \(j_l(r)\) in input.
  !! Used only in CP. Note that upflib uses numerical differentiation.
  !
  USE upf_kinds, only: DP
  USE upf_const, ONLY : eps8
  !
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: l, nr
  REAL (DP), INTENT(IN) :: xg, jl(nr), r(nr)
  REAL (DP), INTENT(OUT):: djl(nr)
  !
  if ( xg < eps8 ) then
     !
     ! special case q=0
     ! note that x*dj_l(x)/dx = 0 for x = 0
     !
     djl(:) = 0.0d0
  else
     !
     if ( l > 0 ) then
        call sph_bes ( nr, r, xg, l-1, djl )
        djl(:) = djl(:) * (xg * r(:) ) - (l+1) * jl(:)
     else if ( l == 0 ) then
        call sph_bes ( nr, r, xg, l+1, djl )
        djl(:) = - djl(:) * (xg * r(:) )
     else
        call upf_error('sph_dbes','l < 0 not implemented', abs(l) )
     end if
  end if
  !
end SUBROUTINE sph_dbes
