C=======================================================================
C External BLAS/LAPACK linear algebra backend for TERPSICHORE.
C Delegates to standard F77 BLAS/LAPACK (DGEMM, DGEMV, DSYRK,
C DPOTRF, DPOTRS, DSYTRF, DSYTRS) with overflow-safe Sylvester inertia.
C All REAL declarations use default REAL (-fdefault-real-8 -> FP64).
C=======================================================================
      subroutine tpr_dgemm(transa, transb, m, n, k, alpha, a, lda,
     &                     b, ldb, beta, c, ldc)
      implicit none
      character*1 transa, transb
      integer m, n, k, lda, ldb, ldc
      real alpha, beta
      real a(lda, *), b(ldb, *), c(ldc, *)
      external dgemm

      if (m .le. 0 .or. n .le. 0) return
      call dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb,
     &           beta, c, ldc)
      return
      end subroutine tpr_dgemm
C-----------------------------------------------------------------------
      subroutine tpr_dgemv(trans, m, n, alpha, a, lda, x, incx,
     &                     beta, y, incy)
      implicit none
      character*1 trans
      integer m, n, lda, incx, incy
      real alpha, beta
      real a(lda, *), x(*), y(*)
      external dgemv

      if (m .le. 0 .or. n .le. 0) return
      call dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
      return
      end subroutine tpr_dgemv
C-----------------------------------------------------------------------
      subroutine tpr_dsyrk(uplo, trans, n, k, alpha, a, lda,
     &                     beta, c, ldc)
      implicit none
      character*1 uplo, trans
      integer n, k, lda, ldc
      real alpha, beta
      real a(lda, *), c(ldc, *)
      external dsyrk

      if (n .le. 0) return
      call dsyrk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
      return
      end subroutine tpr_dsyrk
C-----------------------------------------------------------------------
      subroutine tpr_dpotrf(uplo, n, a, lda, info)
      implicit none
      character*1 uplo
      integer n, lda, info
      real a(lda, *)
      logical upper
      external dpotrf

      info = 0
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      if (.not. upper .and.
     &    .not. (uplo .eq. 'L' .or. uplo .eq. 'l')) then
        info = -1
        return
      end if
      if (n .lt. 0) then
        info = -2
        return
      end if
      if (lda .lt. max(1, n)) then
        info = -4
        return
      end if
      if (n .eq. 0) return
      call dpotrf(uplo, n, a, lda, info)
      return
      end subroutine tpr_dpotrf
C-----------------------------------------------------------------------
      subroutine tpr_dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
      implicit none
      character*1 uplo
      integer n, nrhs, lda, ldb, info
      real a(lda, *), b(ldb, *)
      logical upper
      external dpotrs

      info = 0
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      if (.not. upper .and.
     &    .not. (uplo .eq. 'L' .or. uplo .eq. 'l')) then
        info = -1
        return
      end if
      if (n .lt. 0) then
        info = -2
        return
      end if
      if (nrhs .lt. 0) then
        info = -3
        return
      end if
      if (lda .lt. max(1, n)) then
        info = -5
        return
      end if
      if (ldb .lt. max(1, n)) then
        info = -7
        return
      end if
      if (n .eq. 0 .or. nrhs .eq. 0) return
      call dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
      return
      end subroutine tpr_dpotrs
C-----------------------------------------------------------------------
      subroutine tpr_blas_inert2(d11, d12, d22, nneg, nzero)
      implicit none
      real d11, d12, d22
      integer nneg, nzero
      real s, sd11, sd12, sd22, sdet, str

      s = max(abs(d11), abs(d12), abs(d22))
      if (.not. (s .gt. 0.0)) then
        if (s .eq. 0.0) nzero = nzero + 2
        return
      end if
      sd11 = d11 / s
      sd12 = d12 / s
      sd22 = d22 / s
      sdet = sd11 * sd22 - sd12 * sd12
      if (sdet .lt. 0.0) then
        nneg = nneg + 1
      else if (sdet .gt. 0.0) then
        str = sd11 + sd22
        if (str .lt. 0.0) nneg = nneg + 2
      else
        str = sd11 + sd22
        if (str .eq. 0.0) then
          nzero = nzero + 2
        else if (str .lt. 0.0) then
          nneg = nneg + 1
          nzero = nzero + 1
        else
          nzero = nzero + 1
        end if
      end if
      return
      end subroutine tpr_blas_inert2
C-----------------------------------------------------------------------
      subroutine tpr_blas_inert_scan(uplo, n, a, lda, ipiv,
     &                               nneg, nzero, info)
      implicit none
      character*1 uplo
      integer n, lda, nneg, nzero, info
      real a(lda, *)
      integer ipiv(*)
      logical upper
      integer k
      real d11, d12, d22
      external tpr_blas_inert2

      nneg = 0
      nzero = 0
      if (n .le. 0) return
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')

      if (upper) then
        k = n
        do while (k .ge. 1)
          if (ipiv(k) .gt. 0) then
            d11 = a(k, k)
            if (d11 .eq. 0.0) then
              nzero = nzero + 1
            else if (d11 .lt. 0.0) then
              nneg = nneg + 1
            end if
            k = k - 1
          else
            if (k .lt. 2) then
              info = -5
              return
            end if
            d11 = a(k - 1, k - 1)
            d12 = a(k - 1, k)
            d22 = a(k, k)
            call tpr_blas_inert2(d11, d12, d22, nneg, nzero)
            k = k - 2
          end if
        end do
      else
        k = 1
        do while (k .le. n)
          if (ipiv(k) .gt. 0) then
            d11 = a(k, k)
            if (d11 .eq. 0.0) then
              nzero = nzero + 1
            else if (d11 .lt. 0.0) then
              nneg = nneg + 1
            end if
            k = k + 1
          else
            if (k .ge. n) then
              info = -5
              return
            end if
            d11 = a(k, k)
            d12 = a(k + 1, k)
            d22 = a(k + 1, k + 1)
            call tpr_blas_inert2(d11, d12, d22, nneg, nzero)
            k = k + 2
          end if
        end do
      end if
      return
      end subroutine tpr_blas_inert_scan
C-----------------------------------------------------------------------
      subroutine tpr_dsytrf_inertia(uplo, n, a, lda, ipiv, work, lwork,
     &                              nneg, nzero, info)
      implicit none
      character*1 uplo
      integer n, lda, lwork, nneg, nzero, info
      real a(lda, *), work(*)
      integer ipiv(*)
      logical upper, lquery
      integer iinfo
      external dsytrf, tpr_blas_inert_scan

      info = 0
      nneg = 0
      nzero = 0
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      lquery = (lwork .eq. -1)

      if (.not. upper .and.
     &    .not. (uplo .eq. 'L' .or. uplo .eq. 'l')) then
        info = -1
        return
      end if
      if (n .lt. 0) then
        info = -2
        return
      end if
      if (lda .lt. max(1, n)) then
        info = -4
        return
      end if
      if (lwork .lt. 1 .and. .not. lquery) then
        info = -7
        return
      end if

      if (lquery) then
        call dsytrf(uplo, n, a, lda, ipiv, work, -1, info)
        return
      end if
      if (n .eq. 0) return

      call dsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
      if (info .lt. 0) return
      if (info .gt. 0) then
        if (ipiv(info) .gt. 0) a(info, info) = 0.0
      end if

      iinfo = 0
      call tpr_blas_inert_scan(uplo, n, a, lda, ipiv,
     &                         nneg, nzero, iinfo)
      if (iinfo .lt. 0) info = iinfo
      return
      end subroutine tpr_dsytrf_inertia
C-----------------------------------------------------------------------
      subroutine tpr_dsytrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
      implicit none
      character*1 uplo
      integer n, nrhs, lda, ldb, info
      real a(lda, *), b(ldb, *)
      integer ipiv(*)
      logical upper
      external dsytrs

      info = 0
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      if (.not. upper .and.
     &    .not. (uplo .eq. 'L' .or. uplo .eq. 'l')) then
        info = -1
        return
      end if
      if (n .lt. 0) then
        info = -2
        return
      end if
      if (nrhs .lt. 0) then
        info = -3
        return
      end if
      if (lda .lt. max(1, n)) then
        info = -5
        return
      end if
      if (ldb .lt. max(1, n)) then
        info = -8
        return
      end if
      if (n .eq. 0 .or. nrhs .eq. 0) return
      call dsytrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
      return
      end subroutine tpr_dsytrs
