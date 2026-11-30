C=======================================================================
C Fallback BLAS thread-control stub when linking a non-OpenBLAS library.
C=======================================================================
      subroutine tpr_set_blas_threads(nthreads)
      implicit none
      integer nthreads
      if (nthreads .lt. -1) return
      return
      end subroutine tpr_set_blas_threads
