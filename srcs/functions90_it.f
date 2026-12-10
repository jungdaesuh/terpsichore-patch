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

!   MODULE FUNCTIONS
!      CONTAINS
      function isamax (n,sx,incx)
c  ******************************************************************
c
c 1. function
c  isamax returns the index of element absolute mumimum value
c 2.  description
c  n     ; in   : Number of elements to process in the vector
c                  (n=vector length if incx=1;n=vector length/2 if
c                    incx=2; and so on).
c                 if n<=0,isamax returns 0 .
c  sx    ; in   : Real vector to be searched
c  incx  ; in   : Increment between elements of sx
c  ******************************************************************
c
      real :: sx(*), vmax
      integer :: n, incx, ind, j, i, isamax
      intrinsic abs
c
      isamax = 0
      if (n .le. 0) return
      if (incx .eq. 1) then
         ind = 1
         vmax = abs(sx(1))
         do i = 2, n
            if (vmax .lt. abs(sx(i))) then
               vmax = abs(sx(i))
               ind = i
            end if
         end do
      else
         if (incx .ge. 0) then
            j = 1
         else
            j = 1-incx*(n-1)
         end if
         vmax = abs(sx(j))
         ind = 1
         do i = 2, n
            j = j+incx
            if (vmax .lt. abs(sx(j))) then
               vmax = abs(sx(j))
               ind = i
            end if
         end do
      end if
      isamax = ind
      return
      end function isamax
!
!
      real function ssum (dim,ary,dummy)
C...Translated by  fopp     4.02E36 17:59:18  12/14/93
C...Switches: -eadejlpuvx18 -dchimr07 -e1 -gi
      implicit none
      integer   k,dummy,dim
      real, dimension(*) ::  ary
c     ssum = sum(ary,dim)
      ssum=0.
      if (dim .le. 0) return
      if (dummy .le. 0) return
      if (dummy .eq. 1) then
         do k=1,dim
            ssum=ssum+ary(k)
         end do
      else
         do k=1,dim,dummy
            ssum=ssum+ary(k)
         end do
      end if
      return
      end function ssum

      real function sdot (dim,v1,d1,v2,d2)
C...Translated by  fopp     4.02E36 17:59:18  12/14/93
C...Switches: -eadejlpuvx18 -dchimr07 -e1 -gi
      implicit none
      integer j, dim, i1, i2, d1, d2
      real :: v1(*), v2(*), d3
      sdot = 0.
      if (dim .le. 0) return
      d3 = 0.
      if (d1 .eq. 1 .and. d2 .eq. 1) then
         do j = 1, dim
            d3 = d3 + v1(j)*v2(j)
         end do
      else
         i1 = 1
         if (d1 .lt. 0) i1 = 1-(dim-1)*d1
         i2 = 1
         if (d2 .lt. 0) i2 = 1-(dim-1)*d2
         do j = 1, dim
            d3 = d3 + v1(i1)*v2(i2)
            i1 = i1 + d1
            i2 = i2 + d2
         end do
      end if
      sdot = d3
      return
      end function sdot

      subroutine scopy(nn,x,incx,y,incy)
      implicit none
      integer nn, incx, incy, i, ix, iy
      real :: x(*), y(*)
      if (nn .le. 0) return
      if (incx .eq. 1 .and. incy .eq. 1) then
         do i = 1, nn
            y(i) = x(i)
         end do
      else
         ix = 1
         iy = 1
         if (incx .lt. 0) ix = 1-(nn-1)*incx
         if (incy .lt. 0) iy = 1-(nn-1)*incy
         do i = 1, nn
            y(iy) = x(ix)
            ix = ix + incx
            iy = iy + incy
         end do
      end if
      return
      end subroutine scopy

      SUBROUTINE SAXPY(n,sa,sx,incx,sy,incy)
C
C     CONSTANT TIMES A VECTOR PLUS A VECTOR.
C     JACK DONGARRA, LINPACK, 3/11/78.
C
      implicit none
      REAL, INTENT(IN)    :: SX(*)
      REAL, INTENT(INOUT) :: SY(*)
      REAL :: sa
      INTEGER :: I,incx,incy,IX,IY,n
C
      IF(n.LE.0)RETURN
      IF (sa .EQ. 0.0) RETURN
      IF (incx .EQ. 1 .AND. incy .EQ. 1) THEN
C
C        CODE FOR BOTH INCREMENTS EQUAL TO 1
C
      DO I = 1,n
        sy(I) = sy(I) + sa*sx(I)
      END DO
      RETURN
      END IF
C
C        CODE FOR UNEQUAL INCREMENTS OR EQUAL INCREMENTS
C          NOT EQUAL TO 1
C
      IX = 1
      IY = 1
      IF(incx.LT.0)IX = (-N+1)*incx + 1
      IF(incy.LT.0)IY = (-N+1)*incy + 1
      DO I = 1,n
        sy(IY) = sy(IY) + sa*sx(IX)
        IX = IX + incx
        IY = IY + incy
      END DO
      RETURN
      END SUBROUTINE SAXPY

      SUBROUTINE SSCAL(n,sa,sx,incx)
C
C     SCALES A VECTOR BY A CONSTANT.
C     JACK DONGARRA, LINPACK, 3/11/78.
C
      implicit none
      real :: sa
      real, intent(inout) :: SX(*)
      integer :: I,incx,IX,n
C
      IF(N.LE.0)return
      IF(incx.EQ.0)return
      IF(incx.EQ.1)then
C
C        CODE FOR INCREMENT EQUAL TO 1
C
      DO I = 1,n
        sx(I) = sa*sx(I)
      END DO
      RETURN
      end if
C
C        CODE FOR INCREMENT NOT EQUAL TO 1
C
      IX = 1
      IF (incx .LT. 0) IX = 1-(n-1)*incx
      DO I = 1,n
        sx(IX) = sa*sx(IX)
        IX = IX + incx
      END DO
      RETURN
      END SUBROUTINE SSCAL

      SUBROUTINE SSWAP (n,sx,incx,sy,incy)
C
C     INTERCHANGES TWO VECTORS.
C     JACK DONGARRA, LINPACK, 3/11/78.
C
      implicit none
      real :: sx(*),sy(*),STEMP
      integer :: I,incx,incy,IX,IY,n
C
      IF(n.LE.0)return
      IF(incx.EQ.1.AND.incy.EQ.1)then
C
C       CODE FOR BOTH INCREMENTS EQUAL TO 1
C
      DO I = 1,n
        STEMP = sx(I)
        sx(I) = sy(I)
        sy(I) = STEMP
      END DO
      RETURN
      end if
C
C       CODE FOR UNEQUAL INCREMENTS OR EQUAL INCREMENTS NOT EQUAL
C         TO 1
C
      IX = 1
      IY = 1
      IF(incx.LT.0)IX = (-N+1)*incx + 1
      IF(incy.LT.0)IY = (-N+1)*incy + 1
      DO I = 1,n
        STEMP = sx(IX)
        sx(IX) = sy(IY)
        sy(IY) = STEMP
        IX = IX + incx
        IY = IY + incy
      END DO
      RETURN
      END SUBROUTINE SSWAP

      real function cvmgp (TR,FR,MR)
      implicit none
      real :: TR, FR, MR
      cvmgp = merge(TR,FR,MR>=0.0)
      return
      end function cvmgp

      real function cvmgz (TR,FR,MR)
      implicit none
      real :: TR, FR, MR
      cvmgz = merge(TR,FR,MR==0.0)
      return
      end function cvmgz
C**********************************************************************A
      subroutine second(tt)
C
C.. Implicits ..
      implicit none
C
C.. Formal Arguments ..
C.. In/Out Status: Not Read, Overwritten ..
      real tt
C
C ... Executable Statements ...
C
      call cpu_time(tt)
      end subroutine second
C**********************************************************************A
      subroutine fdate(t)
C
C.. Implicits ..
      implicit none
C
C.. External Functions..
      external date
      character t*24
c$$$      call date(t)
      end subroutine fdate
C**********************************************************************A
ccc---------------------------------------------------------------------
      subroutine spline (n, x, y, b, c, d)
      implicit none
      integer n
      real x(*), y(*), b(*), c(*), d(*)
c
c  the coefficients b(i), c(i), and d(i), i=1,2,...,n are computed
c  for a cubic interpolating spline
c
c    s(x) = y(i) + b(i)*(x-x(i)) + c(i)*(x-x(i))**2 + d(i)*(x-x(i))**3
c
c    for  x(i) .le. x .le. x(i+1)
c
c  input..
c
c    n = the number of data points or knots (n.ge.2)
c    x = the abscissas of the knots in strictly increasing order
c    y = the ordinates of the knots
c
c  output..
c
c    b, c, d  = arrays of spline coefficients as defined above.
c
c  using  p  to denote differentiation,
c
c    y(i) = s(x(i))
c    b(i) = sp(x(i))
c    c(i) = spp(x(i))/2
c    d(i) = sppp(x(i))/6  (derivative from the right)
c
c  the accompanying function subprogram  seval  can be used
c  to evaluate the spline.
c
      integer nm1, ib, i
      real t
c
      nm1 = n-1
      if ( n .lt. 2 ) return
      if ( n .lt. 3 ) go to 50
c
c  set up tridiagonal system
c
c  b = diagonal, d = offdiagonal, c = right hand side.
c
      d(1) = x(2) - x(1)
      c(2) = (y(2) - y(1))/d(1)
      do 10 i = 2, nm1
         d(i) = x(i+1) - x(i)
         b(i) = 2.*(d(i-1) + d(i))
         c(i+1) = (y(i+1) - y(i))/d(i)
         c(i) = c(i+1) - c(i)
   10 continue
c
c  end conditions.  third derivatives at  x(1)  and  x(n)
c  obtained from divided differences
c
      b(1) = -d(1)
      b(n) = -d(n-1)
      c(1) = 0.
      c(n) = 0.
      if ( n .eq. 3 ) go to 15
      c(1) = c(3)/(x(4)-x(2)) - c(2)/(x(3)-x(1))
      c(n) = c(n-1)/(x(n)-x(n-2)) - c(n-2)/(x(n-1)-x(n-3))
      c(1) = c(1)*d(1)**2/(x(4)-x(1))
      c(n) = -c(n)*d(n-1)**2/(x(n)-x(n-3))
c
c  forward elimination
c
   15 do 20 i = 2, n
         t = d(i-1)/b(i-1)
         b(i) = b(i) - t*d(i-1)
         c(i) = c(i) - t*c(i-1)
   20 continue
c
c  back substitution
c
      c(n) = c(n)/b(n)
      do 30 ib = 1, nm1
         i = n-ib
         c(i) = (c(i) - d(i)*c(i+1))/b(i)
   30 continue
c
c  c(i) is now the sigma(i) of the text
c
c  compute polynomial coefficients
c
      b(n) = (y(n) - y(nm1))/d(nm1) + d(nm1)*(c(nm1) + 2.*c(n))
      do 40 i = 1, nm1
         b(i) = (y(i+1) - y(i))/d(i) - d(i)*(c(i+1) + 2.*c(i))
         d(i) = (c(i+1) - c(i))/d(i)
         c(i) = 3.*c(i)
   40 continue
      c(n) = 3.*c(n)
      d(n) = d(n-1)
      return
c
   50 b(1) = (y(2)-y(1))/(x(2)-x(1))
      c(1) = 0.
      d(1) = 0.
      b(2) = b(1)
      c(2) = 0.
      d(2) = 0.
      return
      end
      real function seval(n, u, x, y, b, c, d)
      implicit none
      integer n
      real  u, x(*), y(*), b(*), c(*), d(*)
c
c  this subroutine evaluates the cubic spline function
c
c    seval = y(i) + b(i)*(u-x(i)) + c(i)*(u-x(i))**2 + d(i)*(u-x(i))**3
c
c    where  x(i) .lt. u .lt. x(i+1), using horner's rule
c
c  if  u .lt. x(1) then  i = 1  is used.
c  if  u .ge. x(n) then  i = n  is used.
c
c  input..
c
c    n = the number of data points
c    u = the abscissa at which the spline is to be evaluated
c    x,y = the arrays of data abscissas and ordinates
c    b,c,d = arrays of spline coefficients computed by spline
c
c  if  u  is not in the same interval as the previous call, then a
c  binary search is performed to determine the proper interval.
c
      integer i, j, k
      real dx
      data i/1/
      seval = 0.
      if ( n .le. 0 ) return
      if ( n .eq. 1 ) then
         seval = y(1)
         return
      end if
      if ( i .ge. n ) i = 1
      if ( i .lt. 1 ) i = 1
      if ( u .lt. x(i) ) go to 10
      if ( u .le. x(i+1) ) go to 30
c
c  binary search
c
   10 i = 1
      j = n+1
   20 k = (i+j)/2
      if ( u .lt. x(k) ) j = k
      if ( u .ge. x(k) ) i = k
      if ( j .gt. i+1 ) go to 20
c
c  evaluate spline
c
   30 dx = u - x(i)
      seval = y(i) + dx*(b(i) + dx*(c(i) + dx*d(i)))
      return
      end
ccc---------------------------------------------------------------------
!
!      END MODULE FUNCTIONS
