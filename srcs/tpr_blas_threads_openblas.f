C=======================================================================
C OpenBLAS runtime thread control for TERPSICHORE.
C Calls C symbol openblas_set_num_threads(int) statically via ISO_C_BINDING.
C=======================================================================
      subroutine tpr_set_blas_threads(nthreads)
      use, intrinsic :: iso_c_binding, only: c_int
      implicit none
      integer nthreads
      interface
        subroutine openblas_set_num_threads(num_threads)
     &      bind(C, name='openblas_set_num_threads')
          import :: c_int
          integer(c_int), value :: num_threads
        end subroutine openblas_set_num_threads
      end interface
      if (nthreads .ge. 1) then
        call openblas_set_num_threads(int(nthreads, c_int))
      end if
      return
      end subroutine tpr_set_blas_threads
