C=======================================================================
C Pure Fortran 77/90 cache-blocked native linear algebra backend
C for TERPSICHORE (no external BLAS/LAPACK dependency).
C All REAL declarations use default REAL (-fdefault-real-8 -> FP64).
C=======================================================================
      subroutine tpr_dgemm(transa, transb, m, n, k, alpha, a, lda,
     &                     b, ldb, beta, c, ldc)
      implicit none
      character*1 transa, transb
      integer m, n, k, lda, ldb, ldc
      real alpha, beta
      real a(lda, *), b(ldb, *), c(ldc, *)
      integer bm, bn, bk
      parameter (bm = 64, bn = 64, bk = 64)
      real abuf(64, 64), bbuf(64, 64)
      logical nota, notb
      integer i, j, i0, j0, k0, im, jn, kl, incb, inca
      external tpr_dgemv, tpr_dgemm_pack_a, tpr_dgemm_pack_b
      external tpr_dgemm_kernel

      if (m .le. 0 .or. n .le. 0) return

      nota = (transa .eq. 'N' .or. transa .eq. 'n')
      notb = (transb .eq. 'N' .or. transb .eq. 'n')

      if (alpha .eq. 0.0 .or. k .le. 0) then
        if (beta .eq. 0.0) then
          do j = 1, n
            do i = 1, m
              c(i, j) = 0.0
            end do
          end do
        else if (beta .ne. 1.0) then
          do j = 1, n
            do i = 1, m
              c(i, j) = beta * c(i, j)
            end do
          end do
        end if
        return
      end if

      if (n .eq. 1) then
        if (notb) then
          incb = 1
        else
          incb = ldb
        end if
        if (nota) then
          call tpr_dgemv('N', m, k, alpha, a, lda, b, incb, beta, c, 1)
        else
          call tpr_dgemv('T', k, m, alpha, a, lda, b, incb, beta, c, 1)
        end if
        return
      end if

      if (m .eq. 1) then
        if (nota) then
          inca = lda
        else
          inca = 1
        end if
        if (notb) then
          call tpr_dgemv('T', k, n, alpha, b, ldb, a, inca,
     &                   beta, c, ldc)
        else
          call tpr_dgemv('N', n, k, alpha, b, ldb, a, inca,
     &                   beta, c, ldc)
        end if
        return
      end if

      do j0 = 1, n, bn
        jn = min(bn, n - j0 + 1)
        do k0 = 1, k, bk
          kl = min(bk, k - k0 + 1)
          call tpr_dgemm_pack_b(notb, jn, kl, alpha, b, ldb, k0, j0,
     &                          bbuf)
          do i0 = 1, m, bm
            im = min(bm, m - i0 + 1)
            if (k0 .eq. 1) then
              if (beta .eq. 0.0) then
                do j = j0, j0 + jn - 1
                  do i = i0, i0 + im - 1
                    c(i, j) = 0.0
                  end do
                end do
              else if (beta .ne. 1.0) then
                do j = j0, j0 + jn - 1
                  do i = i0, i0 + im - 1
                    c(i, j) = beta * c(i, j)
                  end do
                end do
              end if
            end if
            call tpr_dgemm_pack_a(nota, im, kl, a, lda, i0, k0, abuf)
            call tpr_dgemm_kernel(im, jn, kl, abuf, bbuf, c, ldc,
     &                            i0, j0)
          end do
        end do
      end do
      return
      end subroutine tpr_dgemm
C-----------------------------------------------------------------------
      subroutine tpr_dgemm_pack_a(nota, im, kl, a, lda, i0, k0, apack)
      implicit none
      logical nota
      integer im, kl, lda, i0, k0
      real a(lda, *), apack(64, 64)
      integer i, p

      if (nota) then
        do p = 1, kl
          do i = 1, im
            apack(i, p) = a(i0 + i - 1, k0 + p - 1)
          end do
        end do
      else
        do p = 1, kl
          do i = 1, im
            apack(i, p) = a(k0 + p - 1, i0 + i - 1)
          end do
        end do
      end if
      return
      end subroutine tpr_dgemm_pack_a
C-----------------------------------------------------------------------
      subroutine tpr_dgemm_pack_b(notb, jn, kl, alpha, b, ldb,
     &                            k0, j0, bpack)
      implicit none
      logical notb
      integer jn, kl, ldb, k0, j0
      real alpha
      real b(ldb, *), bpack(64, 64)
      integer j, p

      if (alpha .eq. 1.0) then
        if (notb) then
          do p = 1, kl
            do j = 1, jn
              bpack(j, p) = b(k0 + p - 1, j0 + j - 1)
            end do
          end do
        else
          do p = 1, kl
            do j = 1, jn
              bpack(j, p) = b(j0 + j - 1, k0 + p - 1)
            end do
          end do
        end if
      else
        if (notb) then
          do p = 1, kl
            do j = 1, jn
              bpack(j, p) = alpha * b(k0 + p - 1, j0 + j - 1)
            end do
          end do
        else
          do p = 1, kl
            do j = 1, jn
              bpack(j, p) = alpha * b(j0 + j - 1, k0 + p - 1)
            end do
          end do
        end if
      end if
      return
      end subroutine tpr_dgemm_pack_b
C-----------------------------------------------------------------------
      subroutine tpr_dgemm_kernel(im, jn, kl, apack, bpack, c, ldc,
     &                            i0, j0)
      implicit none
      integer im, jn, kl, ldc, i0, j0
      real apack(64, 64), bpack(64, 64), c(ldc, *)
      integer i, j, p, im4, jn4, ci, cj
      real t00, t10, t20, t30, t01, t11, t21, t31
      real t02, t12, t22, t32, t03, t13, t23, t33
      real a0, a1, a2, a3, b0, b1, b2, b3

      im4 = im - mod(im, 4)
      jn4 = jn - mod(jn, 4)

      do j = 1, jn4, 4
        cj = j0 + j - 1
        do i = 1, im4, 4
          ci = i0 + i - 1
          t00 = 0.0
          t10 = 0.0
          t20 = 0.0
          t30 = 0.0
          t01 = 0.0
          t11 = 0.0
          t21 = 0.0
          t31 = 0.0
          t02 = 0.0
          t12 = 0.0
          t22 = 0.0
          t32 = 0.0
          t03 = 0.0
          t13 = 0.0
          t23 = 0.0
          t33 = 0.0
          do p = 1, kl
            a0 = apack(i, p)
            a1 = apack(i + 1, p)
            a2 = apack(i + 2, p)
            a3 = apack(i + 3, p)
            b0 = bpack(j, p)
            b1 = bpack(j + 1, p)
            b2 = bpack(j + 2, p)
            b3 = bpack(j + 3, p)
            t00 = t00 + a0 * b0
            t10 = t10 + a1 * b0
            t20 = t20 + a2 * b0
            t30 = t30 + a3 * b0
            t01 = t01 + a0 * b1
            t11 = t11 + a1 * b1
            t21 = t21 + a2 * b1
            t31 = t31 + a3 * b1
            t02 = t02 + a0 * b2
            t12 = t12 + a1 * b2
            t22 = t22 + a2 * b2
            t32 = t32 + a3 * b2
            t03 = t03 + a0 * b3
            t13 = t13 + a1 * b3
            t23 = t23 + a2 * b3
            t33 = t33 + a3 * b3
          end do
          c(ci, cj)         = c(ci, cj)         + t00
          c(ci + 1, cj)     = c(ci + 1, cj)     + t10
          c(ci + 2, cj)     = c(ci + 2, cj)     + t20
          c(ci + 3, cj)     = c(ci + 3, cj)     + t30
          c(ci, cj + 1)     = c(ci, cj + 1)     + t01
          c(ci + 1, cj + 1) = c(ci + 1, cj + 1) + t11
          c(ci + 2, cj + 1) = c(ci + 2, cj + 1) + t21
          c(ci + 3, cj + 1) = c(ci + 3, cj + 1) + t31
          c(ci, cj + 2)     = c(ci, cj + 2)     + t02
          c(ci + 1, cj + 2) = c(ci + 1, cj + 2) + t12
          c(ci + 2, cj + 2) = c(ci + 2, cj + 2) + t22
          c(ci + 3, cj + 2) = c(ci + 3, cj + 2) + t32
          c(ci, cj + 3)     = c(ci, cj + 3)     + t03
          c(ci + 1, cj + 3) = c(ci + 1, cj + 3) + t13
          c(ci + 2, cj + 3) = c(ci + 2, cj + 3) + t23
          c(ci + 3, cj + 3) = c(ci + 3, cj + 3) + t33
        end do
        do i = im4 + 1, im
          ci = i0 + i - 1
          t00 = 0.0
          t01 = 0.0
          t02 = 0.0
          t03 = 0.0
          do p = 1, kl
            a0 = apack(i, p)
            t00 = t00 + a0 * bpack(j, p)
            t01 = t01 + a0 * bpack(j + 1, p)
            t02 = t02 + a0 * bpack(j + 2, p)
            t03 = t03 + a0 * bpack(j + 3, p)
          end do
          c(ci, cj)     = c(ci, cj)     + t00
          c(ci, cj + 1) = c(ci, cj + 1) + t01
          c(ci, cj + 2) = c(ci, cj + 2) + t02
          c(ci, cj + 3) = c(ci, cj + 3) + t03
        end do
      end do

      do j = jn4 + 1, jn
        cj = j0 + j - 1
        do p = 1, kl
          b0 = bpack(j, p)
          if (b0 .ne. 0.0) then
            do i = 1, im
              c(i0 + i - 1, cj) = c(i0 + i - 1, cj) + b0 * apack(i, p)
            end do
          end if
        end do
      end do
      return
      end subroutine tpr_dgemm_kernel
C-----------------------------------------------------------------------
      subroutine tpr_dgemv(trans, m, n, alpha, a, lda, x, incx,
     &                     beta, y, incy)
      implicit none
      character*1 trans
      integer m, n, lda, incx, incy
      real alpha, beta
      real a(lda, *), x(*), y(*)
      logical nota
      integer lenx, leny, kx, ky, ix, iy, jx, jy, i, j, m0, mb
      real comp(256), s0, c0, term, tnew, xj

      if (m .le. 0 .or. n .le. 0) return
      if (incx .eq. 0 .or. incy .eq. 0) return
      if (alpha .eq. 0.0 .and. beta .eq. 1.0) return

      nota = (trans .eq. 'N' .or. trans .eq. 'n')
      if (nota) then
        lenx = n
        leny = m
      else
        lenx = m
        leny = n
      end if

      if (incx .gt. 0) then
        kx = 1
      else
        kx = 1 - (lenx - 1) * incx
      end if
      if (incy .gt. 0) then
        ky = 1
      else
        ky = 1 - (leny - 1) * incy
      end if

      if (beta .eq. 0.0) then
        if (incy .eq. 1) then
          do i = 1, leny
            y(i) = 0.0
          end do
        else
          iy = ky
          do i = 1, leny
            y(iy) = 0.0
            iy = iy + incy
          end do
        end if
      else if (beta .ne. 1.0) then
        if (incy .eq. 1) then
          do i = 1, leny
            y(i) = beta * y(i)
          end do
        else
          iy = ky
          do i = 1, leny
            y(iy) = beta * y(iy)
            iy = iy + incy
          end do
        end if
      end if

      if (alpha .eq. 0.0) return

C     Use overflow-safe Neumaier compensated summation so heavy
C     cancellation (e.g., WP energy sums) preserves full FP64 accuracy.
      if (nota) then
        if (incx .eq. 1 .and. incy .eq. 1) then
          do m0 = 1, m, 256
            mb = min(256, m - m0 + 1)
            do i = 1, mb
              comp(i) = 0.0
            end do
            do j = 1, n
              xj = alpha * x(j)
              if (xj .ne. 0.0) then
                do i = 1, mb
                  s0 = y(m0 + i - 1)
                  term = xj * a(m0 + i - 1, j)
                  tnew = s0 + term
                  if (abs(s0) .ge. abs(term)) then
                    comp(i) = comp(i) + ((s0 - tnew) + term)
                  else
                    comp(i) = comp(i) + ((term - tnew) + s0)
                  end if
                  y(m0 + i - 1) = tnew
                end do
              end if
            end do
            do i = 1, mb
              y(m0 + i - 1) = y(m0 + i - 1) + comp(i)
            end do
          end do
        else
          do m0 = 1, m, 256
            mb = min(256, m - m0 + 1)
            do i = 1, mb
              comp(i) = 0.0
            end do
            jx = kx
            do j = 1, n
              xj = alpha * x(jx)
              if (xj .ne. 0.0) then
                iy = ky + (m0 - 1) * incy
                do i = 1, mb
                  s0 = y(iy)
                  term = xj * a(m0 + i - 1, j)
                  tnew = s0 + term
                  if (abs(s0) .ge. abs(term)) then
                    comp(i) = comp(i) + ((s0 - tnew) + term)
                  else
                    comp(i) = comp(i) + ((term - tnew) + s0)
                  end if
                  y(iy) = tnew
                  iy = iy + incy
                end do
              end if
              jx = jx + incx
            end do
            iy = ky + (m0 - 1) * incy
            do i = 1, mb
              y(iy) = y(iy) + comp(i)
              iy = iy + incy
            end do
          end do
        end if
      else
        jy = ky
        if (incx .eq. 1) then
          do j = 1, n
            s0 = 0.0
            c0 = 0.0
            do i = 1, m
              term = a(i, j) * x(i)
              tnew = s0 + term
              if (abs(s0) .ge. abs(term)) then
                c0 = c0 + ((s0 - tnew) + term)
              else
                c0 = c0 + ((term - tnew) + s0)
              end if
              s0 = tnew
            end do
            y(jy) = y(jy) + alpha * (s0 + c0)
            jy = jy + incy
          end do
        else
          do j = 1, n
            s0 = 0.0
            c0 = 0.0
            ix = kx
            do i = 1, m
              term = a(i, j) * x(ix)
              tnew = s0 + term
              if (abs(s0) .ge. abs(term)) then
                c0 = c0 + ((s0 - tnew) + term)
              else
                c0 = c0 + ((term - tnew) + s0)
              end if
              s0 = tnew
              ix = ix + incx
            end do
            y(jy) = y(jy) + alpha * (s0 + c0)
            jy = jy + incy
          end do
        end if
      end if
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
      integer nb, bk
      parameter (nb = 64, bk = 64)
      logical upper, notrans
      integer i, j, j0, k0, jn, kl, p, jb
      real temp
      external tpr_dgemm

      if (n .le. 0) return
      if ((alpha .eq. 0.0 .or. k .le. 0) .and. beta .eq. 1.0) return

      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      notrans = (trans .eq. 'N' .or. trans .eq. 'n')

      if (alpha .eq. 0.0 .or. k .le. 0) then
        if (upper) then
          if (beta .eq. 0.0) then
            do j = 1, n
              do i = 1, j
                c(i, j) = 0.0
              end do
            end do
          else if (beta .ne. 1.0) then
            do j = 1, n
              do i = 1, j
                c(i, j) = beta * c(i, j)
              end do
            end do
          end if
        else
          if (beta .eq. 0.0) then
            do j = 1, n
              do i = j, n
                c(i, j) = 0.0
              end do
            end do
          else if (beta .ne. 1.0) then
            do j = 1, n
              do i = j, n
                c(i, j) = beta * c(i, j)
              end do
            end do
          end if
        end if
        return
      end if

      if (upper) then
        do j0 = 1, n, nb
          jn = min(nb, n - j0 + 1)
          if (j0 .gt. 1) then
            if (notrans) then
              call tpr_dgemm('N', 'T', j0 - 1, jn, k, alpha,
     &                       a, lda, a(j0, 1), lda, beta,
     &                       c(1, j0), ldc)
            else
              call tpr_dgemm('T', 'N', j0 - 1, jn, k, alpha,
     &                       a, lda, a(1, j0), lda, beta,
     &                       c(1, j0), ldc)
            end if
          end if
          jb = j0 + jn - 1
          if (beta .eq. 0.0) then
            do j = j0, jb
              do i = j0, j
                c(i, j) = 0.0
              end do
            end do
          else if (beta .ne. 1.0) then
            do j = j0, jb
              do i = j0, j
                c(i, j) = beta * c(i, j)
              end do
            end do
          end if
          if (notrans) then
            do k0 = 1, k, bk
              kl = min(bk, k - k0 + 1)
              do p = k0, k0 + kl - 1
                do j = j0, jb
                  temp = alpha * a(j, p)
                  if (temp .ne. 0.0) then
                    do i = j0, j
                      c(i, j) = c(i, j) + temp * a(i, p)
                    end do
                  end if
                end do
              end do
            end do
          else
            do j = j0, jb
              do i = j0, j
                temp = 0.0
                do p = 1, k
                  temp = temp + a(p, i) * a(p, j)
                end do
                c(i, j) = c(i, j) + alpha * temp
              end do
            end do
          end if
        end do
      else
        do j0 = 1, n, nb
          jn = min(nb, n - j0 + 1)
          jb = j0 + jn - 1
          if (beta .eq. 0.0) then
            do j = j0, jb
              do i = j, jb
                c(i, j) = 0.0
              end do
            end do
          else if (beta .ne. 1.0) then
            do j = j0, jb
              do i = j, jb
                c(i, j) = beta * c(i, j)
              end do
            end do
          end if
          if (notrans) then
            do k0 = 1, k, bk
              kl = min(bk, k - k0 + 1)
              do p = k0, k0 + kl - 1
                do j = j0, jb
                  temp = alpha * a(j, p)
                  if (temp .ne. 0.0) then
                    do i = j, jb
                      c(i, j) = c(i, j) + temp * a(i, p)
                    end do
                  end if
                end do
              end do
            end do
          else
            do j = j0, jb
              do i = j, jb
                temp = 0.0
                do p = 1, k
                  temp = temp + a(p, i) * a(p, j)
                end do
                c(i, j) = c(i, j) + alpha * temp
              end do
            end do
          end if
          if (j0 + jn .le. n) then
            if (notrans) then
              call tpr_dgemm('N', 'T', n - j0 - jn + 1, jn, k, alpha,
     &                       a(j0 + jn, 1), lda, a(j0, 1), lda, beta,
     &                       c(j0 + jn, j0), ldc)
            else
              call tpr_dgemm('T', 'N', n - j0 - jn + 1, jn, k, alpha,
     &                       a(1, j0 + jn), lda, a(1, j0), lda, beta,
     &                       c(j0 + jn, j0), ldc)
            end if
          end if
        end do
      end if
      return
      end subroutine tpr_dsyrk
C-----------------------------------------------------------------------
      subroutine tpr_dpotrf(uplo, n, a, lda, info)
      implicit none
      character*1 uplo
      integer n, lda, info
      real a(lda, *)
      integer nb
      parameter (nb = 64)
      logical upper
      integer j, jb, iinfo
      external tpr_dpotf2, tpr_dtrsm_l, tpr_dtrsm_rt, tpr_dsyrk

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

      if (n .le. nb) then
        call tpr_dpotf2(uplo, n, a, lda, info)
        return
      end if

      if (upper) then
        do j = 1, n, nb
          jb = min(nb, n - j + 1)
          call tpr_dpotf2('U', jb, a(j, j), lda, iinfo)
          if (iinfo .ne. 0) then
            info = j + iinfo - 1
            return
          end if
          if (j + jb .le. n) then
            call tpr_dtrsm_l('U', 'T', 'N', jb, n - j - jb + 1, 1.0,
     &                       a(j, j), lda, a(j, j + jb), lda)
            call tpr_dsyrk('U', 'T', n - j - jb + 1, jb, -1.0,
     &                     a(j, j + jb), lda, 1.0,
     &                     a(j + jb, j + jb), lda)
          end if
        end do
      else
        do j = 1, n, nb
          jb = min(nb, n - j + 1)
          call tpr_dpotf2('L', jb, a(j, j), lda, iinfo)
          if (iinfo .ne. 0) then
            info = j + iinfo - 1
            return
          end if
          if (j + jb .le. n) then
            call tpr_dtrsm_rt(n - j - jb + 1, jb, a(j, j), lda,
     &                        a(j + jb, j), lda)
            call tpr_dsyrk('L', 'N', n - j - jb + 1, jb, -1.0,
     &                     a(j + jb, j), lda, 1.0,
     &                     a(j + jb, j + jb), lda)
          end if
        end do
      end if
      return
      end subroutine tpr_dpotrf
C-----------------------------------------------------------------------
      subroutine tpr_dpotf2(uplo, n, a, lda, info)
      implicit none
      character*1 uplo
      integer n, lda, info
      real a(lda, *)
      logical upper
      integer i, j, k, p
      real diag, s, invd
      external tpr_dgemv

      info = 0
      if (n .le. 0) return
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')

      if (upper) then
        do j = 1, n
          s = 0.0
          do p = 1, j - 1
            s = s + a(p, j) * a(p, j)
          end do
          diag = a(j, j) - s
          if (.not. (diag .gt. 0.0)) then
            a(j, j) = diag
            info = j
            return
          end if
          diag = sqrt(diag)
          a(j, j) = diag
          if (j .lt. n) then
            invd = 1.0 / diag
            do k = j + 1, n
              s = 0.0
              do p = 1, j - 1
                s = s + a(p, j) * a(p, k)
              end do
              a(j, k) = (a(j, k) - s) * invd
            end do
          end if
        end do
      else
        do j = 1, n
          s = 0.0
          do p = 1, j - 1
            s = s + a(j, p) * a(j, p)
          end do
          diag = a(j, j) - s
          if (.not. (diag .gt. 0.0)) then
            a(j, j) = diag
            info = j
            return
          end if
          diag = sqrt(diag)
          a(j, j) = diag
          if (j .lt. n) then
            if (j .gt. 1) then
              call tpr_dgemv('N', n - j, j - 1, -1.0, a(j + 1, 1), lda,
     &                       a(j, 1), lda, 1.0, a(j + 1, j), 1)
            end if
            invd = 1.0 / diag
            do i = j + 1, n
              a(i, j) = a(i, j) * invd
            end do
          end if
        end do
      end if
      return
      end subroutine tpr_dpotf2
C-----------------------------------------------------------------------
      subroutine tpr_dtrsm_rt(m, n, a, lda, b, ldb)
      implicit none
      integer m, n, lda, ldb
      real a(lda, *), b(ldb, *)
      integer i, j, k
      real invd, aik

      if (m .le. 0 .or. n .le. 0) return
      do k = 1, n
        invd = 1.0 / a(k, k)
        do i = 1, m
          b(i, k) = b(i, k) * invd
        end do
        do j = k + 1, n
          aik = a(j, k)
          if (aik .ne. 0.0) then
            do i = 1, m
              b(i, j) = b(i, j) - aik * b(i, k)
            end do
          end if
        end do
      end do
      return
      end subroutine tpr_dtrsm_rt
C-----------------------------------------------------------------------
      subroutine tpr_dtrsm_l2(uplo, trans, diag, m, n, alpha,
     &                        a, lda, b, ldb)
      implicit none
      character*1 uplo, trans, diag
      integer m, n, lda, ldb
      real alpha
      real a(lda, *), b(ldb, *)
      logical upper, notrans, nounit
      integer i, j, k
      real temp, invd

      if (m .le. 0 .or. n .le. 0) return
      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      notrans = (trans .eq. 'N' .or. trans .eq. 'n')
      nounit = (diag .eq. 'N' .or. diag .eq. 'n')

      if (alpha .eq. 0.0) then
        do j = 1, n
          do i = 1, m
            b(i, j) = 0.0
          end do
        end do
        return
      end if

      if (notrans) then
        if (upper) then
          do j = 1, n
            if (alpha .ne. 1.0) then
              do i = 1, m
                b(i, j) = alpha * b(i, j)
              end do
            end if
            do k = m, 1, -1
              if (b(k, j) .ne. 0.0) then
                if (nounit) b(k, j) = b(k, j) / a(k, k)
                temp = b(k, j)
                do i = 1, k - 1
                  b(i, j) = b(i, j) - temp * a(i, k)
                end do
              end if
            end do
          end do
        else
          do j = 1, n
            if (alpha .ne. 1.0) then
              do i = 1, m
                b(i, j) = alpha * b(i, j)
              end do
            end if
            do k = 1, m
              if (b(k, j) .ne. 0.0) then
                if (nounit) b(k, j) = b(k, j) / a(k, k)
                temp = b(k, j)
                do i = k + 1, m
                  b(i, j) = b(i, j) - temp * a(i, k)
                end do
              end if
            end do
          end do
        end if
      else
        if (upper) then
          do j = 1, n
            do i = 1, m
              temp = alpha * b(i, j)
              do k = 1, i - 1
                temp = temp - a(k, i) * b(k, j)
              end do
              if (nounit) temp = temp / a(i, i)
              b(i, j) = temp
            end do
          end do
        else
          do j = 1, n
            do i = m, 1, -1
              temp = alpha * b(i, j)
              do k = i + 1, m
                temp = temp - a(k, i) * b(k, j)
              end do
              if (nounit) then
                invd = 1.0 / a(i, i)
                temp = temp * invd
              end if
              b(i, j) = temp
            end do
          end do
        end if
      end if
      return
      end subroutine tpr_dtrsm_l2
C-----------------------------------------------------------------------
      subroutine tpr_dtrsm_l(uplo, trans, diag, m, n, alpha,
     &                       a, lda, b, ldb)
      implicit none
      character*1 uplo, trans, diag
      integer m, n, lda, ldb
      real alpha
      real a(lda, *), b(ldb, *)
      integer nb
      parameter (nb = 64)
      logical upper, notrans
      integer i, j, ib, im
      external tpr_dtrsm_l2, tpr_dgemm

      if (m .le. 0 .or. n .le. 0) return
      if (m .le. nb .or. n .eq. 1) then
        call tpr_dtrsm_l2(uplo, trans, diag, m, n, alpha,
     &                    a, lda, b, ldb)
        return
      end if

      upper = (uplo .eq. 'U' .or. uplo .eq. 'u')
      notrans = (trans .eq. 'N' .or. trans .eq. 'n')

      if (alpha .eq. 0.0) then
        do j = 1, n
          do i = 1, m
            b(i, j) = 0.0
          end do
        end do
        return
      end if

      if (alpha .ne. 1.0) then
        do j = 1, n
          do i = 1, m
            b(i, j) = alpha * b(i, j)
          end do
        end do
      end if

      if (notrans) then
        if (upper) then
          do i = ((m - 1) / nb) * nb + 1, 1, -nb
            ib = min(nb, m - i + 1)
            call tpr_dtrsm_l2('U', 'N', diag, ib, n, 1.0,
     &                        a(i, i), lda, b(i, 1), ldb)
            if (i .gt. 1) then
              call tpr_dgemm('N', 'N', i - 1, n, ib, -1.0,
     &                       a(1, i), lda, b(i, 1), ldb, 1.0,
     &                       b(1, 1), ldb)
            end if
          end do
        else
          do i = 1, m, nb
            ib = min(nb, m - i + 1)
            call tpr_dtrsm_l2('L', 'N', diag, ib, n, 1.0,
     &                        a(i, i), lda, b(i, 1), ldb)
            if (i + ib .le. m) then
              call tpr_dgemm('N', 'N', m - i - ib + 1, n, ib, -1.0,
     &                       a(i + ib, i), lda, b(i, 1), ldb, 1.0,
     &                       b(i + ib, 1), ldb)
            end if
          end do
        end if
      else
        if (upper) then
          do i = 1, m, nb
            ib = min(nb, m - i + 1)
            if (i .gt. 1) then
              call tpr_dgemm('T', 'N', ib, n, i - 1, -1.0,
     &                       a(1, i), lda, b(1, 1), ldb, 1.0,
     &                       b(i, 1), ldb)
            end if
            call tpr_dtrsm_l2('U', 'T', diag, ib, n, 1.0,
     &                        a(i, i), lda, b(i, 1), ldb)
          end do
        else
          do i = ((m - 1) / nb) * nb + 1, 1, -nb
            ib = min(nb, m - i + 1)
            if (i + ib .le. m) then
              im = m - i - ib + 1
              call tpr_dgemm('T', 'N', ib, n, im, -1.0,
     &                       a(i + ib, i), lda, b(i + ib, 1), ldb,
     &                       1.0, b(i, 1), ldb)
            end if
            call tpr_dtrsm_l2('L', 'T', diag, ib, n, 1.0,
     &                        a(i, i), lda, b(i, 1), ldb)
          end do
        end if
      end if
      return
      end subroutine tpr_dtrsm_l
C-----------------------------------------------------------------------
      subroutine tpr_dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
      implicit none
      character*1 uplo
      integer n, nrhs, lda, ldb, info
      real a(lda, *), b(ldb, *)
      logical upper
      external tpr_dtrsm_l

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

      if (upper) then
        call tpr_dtrsm_l('U', 'T', 'N', n, nrhs, 1.0, a, lda, b, ldb)
        call tpr_dtrsm_l('U', 'N', 'N', n, nrhs, 1.0, a, lda, b, ldb)
      else
        call tpr_dtrsm_l('L', 'N', 'N', n, nrhs, 1.0, a, lda, b, ldb)
        call tpr_dtrsm_l('L', 'T', 'N', n, nrhs, 1.0, a, lda, b, ldb)
      end if
      return
      end subroutine tpr_dpotrs
C-----------------------------------------------------------------------
      integer function tpr_idamax_s(n, x, incx)
      implicit none
      integer n, incx
      real x(*)
      integer i, ix
      real smax, val

      tpr_idamax_s = 0
      if (n .lt. 1 .or. incx .le. 0) return
      tpr_idamax_s = 1
      if (n .eq. 1) return
      smax = abs(x(1))
      if (incx .eq. 1) then
        do i = 2, n
          val = abs(x(i))
          if (val .gt. smax) then
            smax = val
            tpr_idamax_s = i
          end if
        end do
      else
        ix = 1 + incx
        do i = 2, n
          val = abs(x(ix))
          if (val .gt. smax) then
            smax = val
            tpr_idamax_s = i
          end if
          ix = ix + incx
        end do
      end if
      return
      end function tpr_idamax_s
C-----------------------------------------------------------------------
      subroutine tpr_dswap_s(n, x, incx, y, incy)
      implicit none
      integer n, incx, incy
      real x(*), y(*)
      integer i, ix, iy
      real temp

      if (n .le. 0) return
      if (incx .eq. 1 .and. incy .eq. 1) then
        do i = 1, n
          temp = x(i)
          x(i) = y(i)
          y(i) = temp
        end do
      else
        ix = 1
        iy = 1
        do i = 1, n
          temp = x(ix)
          x(ix) = y(iy)
          y(iy) = temp
          ix = ix + incx
          iy = iy + incy
        end do
      end if
      return
      end subroutine tpr_dswap_s
C-----------------------------------------------------------------------
      subroutine tpr_swap_sym_u(a, lda, kp, kk)
      implicit none
      integer lda, kp, kk
      real a(lda, *)
      real t
      external tpr_dswap_s

      if (kp .ge. kk) return
      if (kp .gt. 1) then
        call tpr_dswap_s(kp - 1, a(1, kk), 1, a(1, kp), 1)
      end if
      if (kk - kp .gt. 1) then
        call tpr_dswap_s(kk - kp - 1, a(kp + 1, kk), 1,
     &                   a(kp, kp + 1), lda)
      end if
      t = a(kk, kk)
      a(kk, kk) = a(kp, kp)
      a(kp, kp) = t
      return
      end subroutine tpr_swap_sym_u
C-----------------------------------------------------------------------
      subroutine tpr_swap_sym_l(n, a, lda, kk, kp)
      implicit none
      integer n, lda, kk, kp
      real a(lda, *)
      real t
      external tpr_dswap_s

      if (kp .le. kk) return
      if (kp .lt. n) then
        call tpr_dswap_s(n - kp, a(kp + 1, kk), 1, a(kp + 1, kp), 1)
      end if
      if (kp - kk .gt. 1) then
        call tpr_dswap_s(kp - kk - 1, a(kk + 1, kk), 1,
     &                   a(kp, kk + 1), lda)
      end if
      t = a(kk, kk)
      a(kk, kk) = a(kp, kp)
      a(kp, kp) = t
      return
      end subroutine tpr_swap_sym_l
C-----------------------------------------------------------------------
      subroutine tpr_solve2(d11, d12, d22, b1, b2, x1, x2)
      implicit none
      real d11, d12, d22, b1, b2, x1, x2
      real s, bs, sd11, sd12, sd22, sb1, sb2, sdet, t1, t2

      bs = max(abs(b1), abs(b2))
      if (bs .eq. 0.0) then
        x1 = 0.0
        x2 = 0.0
        return
      end if
      s = max(abs(d11), abs(d12), abs(d22))
      if (.not. (s .gt. 0.0)) then
        x1 = 0.0
        x2 = 0.0
        return
      end if
      sd11 = d11 / s
      sd12 = d12 / s
      sd22 = d22 / s
      sdet = sd11 * sd22 - sd12 * sd12
      if (sdet .eq. 0.0) then
        x1 = 0.0
        x2 = 0.0
        return
      end if
      sb1 = b1 / bs
      sb2 = b2 / bs
      t1 = (sd22 * sb1 - sd12 * sb2) / sdet
      t2 = (sd11 * sb2 - sd12 * sb1) / sdet
      if (bs .ge. s) then
        x1 = t1 * (bs / s)
        x2 = t2 * (bs / s)
      else
        x1 = (t1 * bs) / s
        x2 = (t2 * bs) / s
      end if
      return
      end subroutine tpr_solve2
C-----------------------------------------------------------------------
      subroutine tpr_inert2(d11, d12, d22, nneg, nzero)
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
      end subroutine tpr_inert2
C-----------------------------------------------------------------------
      subroutine tpr_inert_scan(uplo, n, a, lda, ipiv,
     &                          nneg, nzero, info)
      implicit none
      character*1 uplo
      integer n, lda, nneg, nzero, info
      real a(lda, *)
      integer ipiv(*)
      logical upper
      integer k
      real d11, d12, d22
      external tpr_inert2

      nneg = 0
      nzero = 0
      info = 0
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
            call tpr_inert2(d11, d12, d22, nneg, nzero)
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
            call tpr_inert2(d11, d12, d22, nneg, nzero)
            k = k + 2
          end if
        end do
      end if
      return
      end subroutine tpr_inert_scan
C-----------------------------------------------------------------------
      subroutine tpr_dsytf2_u(n, a, lda, ipiv, info)
      implicit none
      integer n, lda, info
      real a(lda, *)
      integer ipiv(*)
      integer i, j, k, kk, kp, imax, jmax, kstep
      real alpha, absakk, colmax, rowmax, r1, t
      real d11, d12, d22, wk, wkm1
      integer tpr_idamax_s
      external tpr_idamax_s, tpr_swap_sym_u, tpr_solve2

      info = 0
      if (n .le. 0) return
      alpha = (1.0 + sqrt(17.0)) / 8.0

      k = n
      do while (k .ge. 1)
        kstep = 1
        absakk = abs(a(k, k))
        if (k .gt. 1) then
          imax = tpr_idamax_s(k - 1, a(1, k), 1)
          colmax = abs(a(imax, k))
        else
          imax = 1
          colmax = 0.0
        end if

        if (max(absakk, colmax) .eq. 0.0) then
          if (info .eq. 0) info = k
          kp = k
        else
          if (absakk .ge. alpha * colmax) then
            kp = k
          else
            rowmax = 0.0
            jmax = imax + tpr_idamax_s(k - imax, a(imax, imax + 1), lda)
            rowmax = abs(a(imax, jmax))
            if (imax .gt. 1) then
              jmax = tpr_idamax_s(imax - 1, a(1, imax), 1)
              rowmax = max(rowmax, abs(a(jmax, imax)))
            end if
            if (absakk .ge. (alpha * colmax) * (colmax / rowmax)) then
              kp = k
            else if (abs(a(imax, imax)) .ge. alpha * rowmax) then
              kp = imax
            else
              kp = imax
              kstep = 2
            end if
          end if

          kk = k - kstep + 1
          if (kp .ne. kk) then
            call tpr_swap_sym_u(a, lda, kp, kk)
            if (kstep .eq. 2) then
              t = a(k - 1, k)
              a(k - 1, k) = a(kp, k)
              a(kp, k) = t
            end if
          end if

          if (kstep .eq. 1) then
            if (k .gt. 1) then
              r1 = 1.0 / a(k, k)
              do j = k - 1, 1, -1
                t = r1 * a(j, k)
                do i = 1, j
                  a(i, j) = a(i, j) - t * a(i, k)
                end do
                a(j, k) = t
              end do
            end if
          else
            if (k .gt. 2) then
              d11 = a(k - 1, k - 1)
              d12 = a(k - 1, k)
              d22 = a(k, k)
              do j = k - 2, 1, -1
                call tpr_solve2(d11, d12, d22, a(j, k - 1), a(j, k),
     &                          wkm1, wk)
                do i = 1, j
                  a(i, j) = a(i, j) - a(i, k - 1) * wkm1
     &                              - a(i, k) * wk
                end do
                a(j, k - 1) = wkm1
                a(j, k) = wk
              end do
            end if
          end if
        end if

        if (kstep .eq. 1) then
          ipiv(k) = kp
        else
          ipiv(k) = -kp
          ipiv(k - 1) = -kp
        end if
        k = k - kstep
      end do
      return
      end subroutine tpr_dsytf2_u
C-----------------------------------------------------------------------
      subroutine tpr_dsytf2_l(n, a, lda, ipiv, info)
      implicit none
      integer n, lda, info
      real a(lda, *)
      integer ipiv(*)
      integer i, j, k, kk, kp, imax, jmax, kstep
      real alpha, absakk, colmax, rowmax, r1, t
      real d11, d12, d22, wk, wkp1
      integer tpr_idamax_s
      external tpr_idamax_s, tpr_swap_sym_l, tpr_solve2

      info = 0
      if (n .le. 0) return
      alpha = (1.0 + sqrt(17.0)) / 8.0

      k = 1
      do while (k .le. n)
        kstep = 1
        absakk = abs(a(k, k))
        if (k .lt. n) then
          imax = k + tpr_idamax_s(n - k, a(k + 1, k), 1)
          colmax = abs(a(imax, k))
        else
          imax = n
          colmax = 0.0
        end if

        if (max(absakk, colmax) .eq. 0.0) then
          if (info .eq. 0) info = k
          kp = k
        else
          if (absakk .ge. alpha * colmax) then
            kp = k
          else
            rowmax = 0.0
            jmax = k - 1 + tpr_idamax_s(imax - k, a(imax, k), lda)
            rowmax = abs(a(imax, jmax))
            if (imax .lt. n) then
              jmax = imax + tpr_idamax_s(n - imax, a(imax + 1, imax), 1)
              rowmax = max(rowmax, abs(a(jmax, imax)))
            end if
            if (absakk .ge. (alpha * colmax) * (colmax / rowmax)) then
              kp = k
            else if (abs(a(imax, imax)) .ge. alpha * rowmax) then
              kp = imax
            else
              kp = imax
              kstep = 2
            end if
          end if

          kk = k + kstep - 1
          if (kp .ne. kk) then
            call tpr_swap_sym_l(n, a, lda, kk, kp)
            if (kstep .eq. 2) then
              t = a(k + 1, k)
              a(k + 1, k) = a(kp, k)
              a(kp, k) = t
            end if
          end if

          if (kstep .eq. 1) then
            if (k .lt. n) then
              r1 = 1.0 / a(k, k)
              do j = k + 1, n
                t = r1 * a(j, k)
                do i = j, n
                  a(i, j) = a(i, j) - a(i, k) * t
                end do
                a(j, k) = t
              end do
            end if
          else
            if (k .lt. n - 1) then
              d11 = a(k, k)
              d12 = a(k + 1, k)
              d22 = a(k + 1, k + 1)
              do j = k + 2, n
                call tpr_solve2(d11, d12, d22, a(j, k), a(j, k + 1),
     &                          wk, wkp1)
                do i = j, n
                  a(i, j) = a(i, j) - a(i, k) * wk
     &                              - a(i, k + 1) * wkp1
                end do
                a(j, k) = wk
                a(j, k + 1) = wkp1
              end do
            end if
          end if
        end if

        if (kstep .eq. 1) then
          ipiv(k) = kp
        else
          ipiv(k) = -kp
          ipiv(k + 1) = -kp
        end if
        k = k + kstep
      end do
      return
      end subroutine tpr_dsytf2_l
C-----------------------------------------------------------------------
      subroutine tpr_dlasyf_u(n, nb, kb, a, lda, ipiv, w, ldw, info)
      implicit none
      integer n, nb, kb, lda, ldw, info
      real a(lda, *), w(ldw, *)
      integer ipiv(*)
      integer blksz
      parameter (blksz = 64)
      integer i, j, jj, k, kk, kp, kw, jp, imax, jmax, kstep, jb
      real alpha, absakk, colmax, rowmax, r1, t
      real d11, d12, d22, x1, x2
      integer tpr_idamax_s
      external tpr_idamax_s, tpr_dgemv, tpr_dgemm, tpr_dswap_s
      external tpr_swap_sym_u, tpr_solve2

      info = 0
      alpha = (1.0 + sqrt(17.0)) / 8.0
      k = n

      do while (k .ge. 1)
        kw = nb + k - n
        if ((k .le. n - nb + 1 .and. nb .lt. n) .or. k .lt. 1) exit

        do i = 1, k
          w(i, kw) = a(i, k)
        end do
        if (k .lt. n) then
          call tpr_dgemv('N', k, n - k, -1.0, w(1, kw + 1), ldw,
     &                   a(k, k + 1), lda, 1.0, w(1, kw), 1)
        end if

        kstep = 1
        absakk = abs(w(k, kw))
        if (k .gt. 1) then
          imax = tpr_idamax_s(k - 1, w(1, kw), 1)
          colmax = abs(w(imax, kw))
        else
          imax = 1
          colmax = 0.0
        end if

        if (max(absakk, colmax) .eq. 0.0) then
          if (info .eq. 0) info = k
          kp = k
          do i = 1, k
            a(i, k) = 0.0
          end do
        else
          if (absakk .ge. alpha * colmax) then
            kp = k
          else
            do i = 1, imax
              w(i, kw - 1) = a(i, imax)
            end do
            do i = imax + 1, k
              w(i, kw - 1) = a(imax, i)
            end do
            if (k .lt. n) then
              call tpr_dgemv('N', k, n - k, -1.0, w(1, kw + 1), ldw,
     &                       a(imax, k + 1), lda, 1.0,
     &                       w(1, kw - 1), 1)
            end if
            jmax = imax + tpr_idamax_s(k - imax, w(imax + 1, kw - 1), 1)
            rowmax = abs(w(jmax, kw - 1))
            if (imax .gt. 1) then
              jmax = tpr_idamax_s(imax - 1, w(1, kw - 1), 1)
              rowmax = max(rowmax, abs(w(jmax, kw - 1)))
            end if
            if (absakk .ge. (alpha * colmax) * (colmax / rowmax)) then
              kp = k
            else if (abs(w(imax, kw - 1)) .ge. alpha * rowmax) then
              kp = imax
              do i = 1, k
                w(i, kw) = w(i, kw - 1)
              end do
            else
              kp = imax
              kstep = 2
            end if
          end if

          kk = k - kstep + 1
          if (kstep .eq. 2 .and. kw .eq. 1) exit

          if (kp .ne. kk) then
            call tpr_swap_sym_u(a, lda, kp, kk)
            if (kstep .eq. 2) then
              t = a(k - 1, k)
              a(k - 1, k) = a(kp, k)
              a(kp, k) = t
            end if
            if (k .lt. n) then
              call tpr_dswap_s(n - k, a(kk, k + 1), lda,
     &                         a(kp, k + 1), lda)
              call tpr_dswap_s(n - k, w(kk, kw + 1), ldw,
     &                         w(kp, kw + 1), ldw)
            end if
            t = w(kk, kw)
            w(kk, kw) = w(kp, kw)
            w(kp, kw) = t
            if (kstep .eq. 2) then
              t = w(kk, kw - 1)
              w(kk, kw - 1) = w(kp, kw - 1)
              w(kp, kw - 1) = t
            end if
          end if

          if (kstep .eq. 1) then
            a(k, k) = w(k, kw)
            if (k .gt. 1) then
              r1 = 1.0 / w(k, kw)
              do i = 1, k - 1
                a(i, k) = r1 * w(i, kw)
              end do
            end if
          else
            d11 = w(k - 1, kw - 1)
            d12 = w(k - 1, kw)
            d22 = w(k, kw)
            a(k - 1, k - 1) = d11
            a(k - 1, k) = d12
            a(k, k) = d22
            if (k .gt. 2) then
              do i = 1, k - 2
                call tpr_solve2(d11, d12, d22, w(i, kw - 1), w(i, kw),
     &                          x1, x2)
                a(i, k - 1) = x1
                a(i, k) = x2
              end do
            end if
          end if
        end if

        if (kstep .eq. 1) then
          ipiv(k) = kp
        else
          ipiv(k) = -kp
          ipiv(k - 1) = -kp
        end if
        k = k - kstep
      end do

      kb = n - k
      if (kb .le. 0) return

      kw = nb - kb + 1
      do j = 1, k, blksz
        jb = min(blksz, k - j + 1)
        if (j .gt. 1) then
          call tpr_dgemm('N', 'T', j - 1, jb, kb, -1.0,
     &                   a(1, k + 1), lda, w(j, kw), ldw, 1.0,
     &                   a(1, j), lda)
        end if
        do jj = j, j + jb - 1
          call tpr_dgemv('N', jj - j + 1, kb, -1.0, a(j, k + 1), lda,
     &                   w(jj, kw), ldw, 1.0, a(j, jj), 1)
        end do
      end do

      j = k + 1
      do while (j .le. n)
        if (ipiv(j) .gt. 0) then
          jp = ipiv(j)
          if (jp .ne. j .and. j .lt. n) then
            call tpr_dswap_s(n - j, a(j, j + 1), lda,
     &                       a(jp, j + 1), lda)
          end if
          j = j + 1
        else
          jp = -ipiv(j)
          if (jp .ne. j .and. j + 1 .lt. n) then
            call tpr_dswap_s(n - j - 1, a(j, j + 2), lda,
     &                       a(jp, j + 2), lda)
          end if
          j = j + 2
        end if
      end do
      return
      end subroutine tpr_dlasyf_u
C-----------------------------------------------------------------------
      subroutine tpr_dlasyf_l(n, nb, kb, a, lda, ipiv, w, ldw, info)
      implicit none
      integer n, nb, kb, lda, ldw, info
      real a(lda, *), w(ldw, *)
      integer ipiv(*)
      integer blksz
      parameter (blksz = 64)
      integer i, j, jj, k, kk, kp, jp, imax, jmax, kstep, jb
      real alpha, absakk, colmax, rowmax, r1, t
      real d11, d12, d22, x1, x2
      integer tpr_idamax_s
      external tpr_idamax_s, tpr_dgemv, tpr_dgemm, tpr_dswap_s
      external tpr_swap_sym_l, tpr_solve2

      info = 0
      alpha = (1.0 + sqrt(17.0)) / 8.0
      k = 1

      do while (k .le. n)
        if ((k .ge. nb .and. nb .lt. n) .or. k .gt. n) exit

        do i = k, n
          w(i, k) = a(i, k)
        end do
        if (k .gt. 1) then
          call tpr_dgemv('N', n - k + 1, k - 1, -1.0, a(k, 1), lda,
     &                   w(k, 1), ldw, 1.0, w(k, k), 1)
        end if

        kstep = 1
        absakk = abs(w(k, k))
        if (k .lt. n) then
          imax = k + tpr_idamax_s(n - k, w(k + 1, k), 1)
          colmax = abs(w(imax, k))
        else
          imax = n
          colmax = 0.0
        end if

        if (max(absakk, colmax) .eq. 0.0) then
          if (info .eq. 0) info = k
          kp = k
          do i = k, n
            a(i, k) = 0.0
          end do
        else
          if (absakk .ge. alpha * colmax) then
            kp = k
          else
            do i = k, imax - 1
              w(i, k + 1) = a(imax, i)
            end do
            do i = imax, n
              w(i, k + 1) = a(i, imax)
            end do
            if (k .gt. 1) then
              call tpr_dgemv('N', n - k + 1, k - 1, -1.0, a(k, 1), lda,
     &                       w(imax, 1), ldw, 1.0, w(k, k + 1), 1)
            end if
            jmax = k - 1 + tpr_idamax_s(imax - k, w(k, k + 1), 1)
            rowmax = abs(w(jmax, k + 1))
            if (imax .lt. n) then
              jmax = imax + tpr_idamax_s(n - imax, w(imax + 1, k + 1),
     &                                   1)
              rowmax = max(rowmax, abs(w(jmax, k + 1)))
            end if
            if (absakk .ge. (alpha * colmax) * (colmax / rowmax)) then
              kp = k
            else if (abs(w(imax, k + 1)) .ge. alpha * rowmax) then
              kp = imax
              do i = k, n
                w(i, k) = w(i, k + 1)
              end do
            else
              kp = imax
              kstep = 2
            end if
          end if

          kk = k + kstep - 1
          if (kstep .eq. 2 .and. k .eq. nb) exit

          if (kp .ne. kk) then
            call tpr_swap_sym_l(n, a, lda, kk, kp)
            if (kstep .eq. 2) then
              t = a(k + 1, k)
              a(k + 1, k) = a(kp, k)
              a(kp, k) = t
            end if
            if (k .gt. 1) then
              call tpr_dswap_s(k - 1, a(kk, 1), lda, a(kp, 1), lda)
              call tpr_dswap_s(k - 1, w(kk, 1), ldw, w(kp, 1), ldw)
            end if
            t = w(kk, k)
            w(kk, k) = w(kp, k)
            w(kp, k) = t
            if (kstep .eq. 2) then
              t = w(kk, k + 1)
              w(kk, k + 1) = w(kp, k + 1)
              w(kp, k + 1) = t
            end if
          end if

          if (kstep .eq. 1) then
            a(k, k) = w(k, k)
            if (k .lt. n) then
              r1 = 1.0 / w(k, k)
              do i = k + 1, n
                a(i, k) = r1 * w(i, k)
              end do
            end if
          else
            d11 = w(k, k)
            d12 = w(k + 1, k)
            d22 = w(k + 1, k + 1)
            a(k, k) = d11
            a(k + 1, k) = d12
            a(k + 1, k + 1) = d22
            if (k .lt. n - 1) then
              do i = k + 2, n
                call tpr_solve2(d11, d12, d22, w(i, k), w(i, k + 1),
     &                          x1, x2)
                a(i, k) = x1
                a(i, k + 1) = x2
              end do
            end if
          end if
        end if

        if (kstep .eq. 1) then
          ipiv(k) = kp
        else
          ipiv(k) = -kp
          ipiv(k + 1) = -kp
        end if
        k = k + kstep
      end do

      kb = k - 1
      if (kb .le. 0) return

      do j = k, n, blksz
        jb = min(blksz, n - j + 1)
        do jj = j, j + jb - 1
          call tpr_dgemv('N', j + jb - jj, kb, -1.0, a(jj, 1), lda,
     &                   w(jj, 1), ldw, 1.0, a(jj, jj), 1)
        end do
        if (j + jb .le. n) then
          call tpr_dgemm('N', 'T', n - j - jb + 1, jb, kb, -1.0,
     &                   a(j + jb, 1), lda, w(j, 1), ldw, 1.0,
     &                   a(j + jb, j), lda)
        end if
      end do

      j = kb
      do while (j .ge. 1)
        if (ipiv(j) .gt. 0) then
          jp = ipiv(j)
          if (jp .ne. j .and. j .gt. 1) then
            call tpr_dswap_s(j - 1, a(j, 1), lda, a(jp, 1), lda)
          end if
          j = j - 1
        else
          jp = -ipiv(j)
          if (jp .ne. j .and. j .gt. 2) then
            call tpr_dswap_s(j - 2, a(j, 1), lda, a(jp, 1), lda)
          end if
          j = j - 2
        end if
      end do
      return
      end subroutine tpr_dlasyf_l
C-----------------------------------------------------------------------
      subroutine tpr_dsytrf_inertia(uplo, n, a, lda, ipiv, work, lwork,
     &                              nneg, nzero, info)
      implicit none
      character*1 uplo
      integer n, lda, lwork, nneg, nzero, info
      real a(lda, *), work(*)
      integer ipiv(*)
      integer nbmax
      parameter (nbmax = 64)
      logical upper, lquery
      integer j, k, kb, nb, nrem, iinfo
      external tpr_dsytf2_u, tpr_dsytf2_l, tpr_dlasyf_u, tpr_dlasyf_l
      external tpr_inert_scan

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
        work(1) = real(max(1, n * nbmax))
        return
      end if
      if (n .eq. 0) return

      nb = 1
      if (n .gt. nbmax .and. lwork .ge. 2 * n) then
        nb = min(nbmax, lwork / n)
      end if

      if (nb .le. 1 .or. n .le. nbmax) then
        if (upper) then
          call tpr_dsytf2_u(n, a, lda, ipiv, info)
        else
          call tpr_dsytf2_l(n, a, lda, ipiv, info)
        end if
      else if (upper) then
        k = n
        do while (k .ge. 1)
          if (k .gt. nb) then
            call tpr_dlasyf_u(k, nb, kb, a, lda, ipiv, work, k, iinfo)
            if (info .eq. 0 .and. iinfo .gt. 0) info = iinfo
            k = k - kb
          else
            call tpr_dsytf2_u(k, a, lda, ipiv, iinfo)
            if (info .eq. 0 .and. iinfo .gt. 0) info = iinfo
            k = 0
          end if
        end do
      else
        k = 1
        do while (k .le. n)
          nrem = n - k + 1
          if (nrem .gt. nb) then
            call tpr_dlasyf_l(nrem, nb, kb, a(k, k), lda, ipiv(k),
     &                        work, nrem, iinfo)
            if (info .eq. 0 .and. iinfo .gt. 0) info = iinfo + k - 1
            if (k .gt. 1) then
              do j = k, k + kb - 1
                if (ipiv(j) .gt. 0) then
                  ipiv(j) = ipiv(j) + k - 1
                else
                  ipiv(j) = ipiv(j) - (k - 1)
                end if
              end do
            end if
            k = k + kb
          else
            call tpr_dsytf2_l(nrem, a(k, k), lda, ipiv(k), iinfo)
            if (info .eq. 0 .and. iinfo .gt. 0) info = iinfo + k - 1
            if (k .gt. 1) then
              do j = k, n
                if (ipiv(j) .gt. 0) then
                  ipiv(j) = ipiv(j) + k - 1
                else
                  ipiv(j) = ipiv(j) - (k - 1)
                end if
              end do
            end if
            k = n + 1
          end if
        end do
      end if

      if (info .ge. 0) then
        iinfo = 0
        call tpr_inert_scan(uplo, n, a, lda, ipiv, nneg, nzero, iinfo)
        if (iinfo .lt. 0) info = iinfo
      end if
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
      integer i, j, k, kp
      real invd, b1, b2, d11, d12, d22, x1, x2, s1, s2, temp
      external tpr_dswap_s, tpr_solve2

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

      if (upper) then
        k = n
        do while (k .ge. 1)
          if (ipiv(k) .gt. 0) then
            kp = ipiv(k)
            if (kp .ne. k) then
              call tpr_dswap_s(nrhs, b(k, 1), ldb, b(kp, 1), ldb)
            end if
            if (k .gt. 1) then
              do j = 1, nrhs
                temp = b(k, j)
                if (temp .ne. 0.0) then
                  do i = 1, k - 1
                    b(i, j) = b(i, j) - a(i, k) * temp
                  end do
                end if
              end do
            end if
            if (a(k, k) .ne. 0.0) then
              invd = 1.0 / a(k, k)
              do j = 1, nrhs
                b(k, j) = b(k, j) * invd
              end do
            else
              do j = 1, nrhs
                b(k, j) = 0.0
              end do
            end if
            k = k - 1
          else
            if (k .lt. 2) then
              info = -6
              return
            end if
            kp = -ipiv(k)
            if (kp .ne. k - 1) then
              call tpr_dswap_s(nrhs, b(k - 1, 1), ldb, b(kp, 1), ldb)
            end if
            if (k .gt. 2) then
              do j = 1, nrhs
                b1 = b(k - 1, j)
                b2 = b(k, j)
                if (b1 .ne. 0.0 .or. b2 .ne. 0.0) then
                  do i = 1, k - 2
                    b(i, j) = b(i, j) - a(i, k - 1) * b1
     &                                - a(i, k) * b2
                  end do
                end if
              end do
            end if
            d11 = a(k - 1, k - 1)
            d12 = a(k - 1, k)
            d22 = a(k, k)
            do j = 1, nrhs
              call tpr_solve2(d11, d12, d22, b(k - 1, j), b(k, j),
     &                        x1, x2)
              b(k - 1, j) = x1
              b(k, j) = x2
            end do
            k = k - 2
          end if
        end do

        k = 1
        do while (k .le. n)
          if (ipiv(k) .gt. 0) then
            if (k .gt. 1) then
              do j = 1, nrhs
                s1 = 0.0
                do i = 1, k - 1
                  s1 = s1 + a(i, k) * b(i, j)
                end do
                b(k, j) = b(k, j) - s1
              end do
            end if
            kp = ipiv(k)
            if (kp .ne. k) then
              call tpr_dswap_s(nrhs, b(k, 1), ldb, b(kp, 1), ldb)
            end if
            k = k + 1
          else
            if (k .ge. n) then
              info = -6
              return
            end if
            if (k .gt. 1) then
              do j = 1, nrhs
                s1 = 0.0
                s2 = 0.0
                do i = 1, k - 1
                  s1 = s1 + a(i, k) * b(i, j)
                  s2 = s2 + a(i, k + 1) * b(i, j)
                end do
                b(k, j) = b(k, j) - s1
                b(k + 1, j) = b(k + 1, j) - s2
              end do
            end if
            kp = -ipiv(k)
            if (kp .ne. k) then
              call tpr_dswap_s(nrhs, b(k, 1), ldb, b(kp, 1), ldb)
            end if
            k = k + 2
          end if
        end do
      else
        k = 1
        do while (k .le. n)
          if (ipiv(k) .gt. 0) then
            kp = ipiv(k)
            if (kp .ne. k) then
              call tpr_dswap_s(nrhs, b(k, 1), ldb, b(kp, 1), ldb)
            end if
            if (k .lt. n) then
              do j = 1, nrhs
                temp = b(k, j)
                if (temp .ne. 0.0) then
                  do i = k + 1, n
                    b(i, j) = b(i, j) - a(i, k) * temp
                  end do
                end if
              end do
            end if
            if (a(k, k) .ne. 0.0) then
              invd = 1.0 / a(k, k)
              do j = 1, nrhs
                b(k, j) = b(k, j) * invd
              end do
            else
              do j = 1, nrhs
                b(k, j) = 0.0
              end do
            end if
            k = k + 1
          else
            if (k .ge. n) then
              info = -6
              return
            end if
            kp = -ipiv(k)
            if (kp .ne. k + 1) then
              call tpr_dswap_s(nrhs, b(k + 1, 1), ldb, b(kp, 1), ldb)
            end if
            if (k .lt. n - 1) then
              do j = 1, nrhs
                b1 = b(k, j)
                b2 = b(k + 1, j)
                if (b1 .ne. 0.0 .or. b2 .ne. 0.0) then
                  do i = k + 2, n
                    b(i, j) = b(i, j) - a(i, k) * b1
     &                                - a(i, k + 1) * b2
                  end do
                end if
              end do
            end if
            d11 = a(k, k)
            d12 = a(k + 1, k)
            d22 = a(k + 1, k + 1)
            do j = 1, nrhs
              call tpr_solve2(d11, d12, d22, b(k, j), b(k + 1, j),
     &                        x1, x2)
              b(k, j) = x1
              b(k + 1, j) = x2
            end do
            k = k + 2
          end if
        end do

        k = n
        do while (k .ge. 1)
          if (ipiv(k) .gt. 0) then
            if (k .lt. n) then
              do j = 1, nrhs
                s1 = 0.0
                do i = k + 1, n
                  s1 = s1 + a(i, k) * b(i, j)
                end do
                b(k, j) = b(k, j) - s1
              end do
            end if
            kp = ipiv(k)
            if (kp .ne. k) then
              call tpr_dswap_s(nrhs, b(k, 1), ldb, b(kp, 1), ldb)
            end if
            k = k - 1
          else
            if (k .lt. 2) then
              info = -6
              return
            end if
            if (k .lt. n) then
              do j = 1, nrhs
                s1 = 0.0
                s2 = 0.0
                do i = k + 1, n
                  s1 = s1 + a(i, k) * b(i, j)
                  s2 = s2 + a(i, k - 1) * b(i, j)
                end do
                b(k, j) = b(k, j) - s1
                b(k - 1, j) = b(k - 1, j) - s2
              end do
            end if
            kp = -ipiv(k)
            if (kp .ne. k) then
              call tpr_dswap_s(nrhs, b(k, 1), ldb, b(kp, 1), ldb)
            end if
            k = k - 2
          end if
        end do
      end if
      return
      end subroutine tpr_dsytrs
C-----------------------------------------------------------------------
      subroutine tpr_set_blas_threads(nthreads)
      implicit none
      integer nthreads
      if (nthreads .lt. -1) return
      return
      end subroutine tpr_set_blas_threads
