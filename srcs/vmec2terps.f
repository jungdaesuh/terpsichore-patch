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

      PROGRAM VMEC2TERPS
      use iso_c_binding, only: c_int, c_int64_t
      implicit none
C
!..  INTERPOLATES OUTPUT FROM VMEC UNIT=8 TO DIFFERENT RADIAL MESH SIZE
!..  USING A SPLINE FIT AND PREPARES TERPSICHORE INPUT IN UNIT=18
!..  VERSION ADAPTED FOR 'ANIMEC'
!
!      integer, parameter :: rprec = SELECTED_REAL_KIND(12,100)
!      integer, parameter :: dp = rprec
      integer, parameter ::  NRHO=999, MNMAX=501    !399
      INTEGER, PARAMETER :: IBASPL=73
      integer :: output_status
C
C.. Local Scalars ..
!      character(30) :: vmver
      character(60) :: mgrid_file
      integer :: nfp, ns, mpol, ntor, mpnt, mpntf, kpres
     &          ,it1, it2, it3, it4, it5
     &          ,imse, itse, nbsets, nobd, nextcur, nstore
     &          ,ixm(MNMAX),ixn(MNMAX)
     &          ,J  , MN , i, iasym,   js,  MN0
      real ::    wb, wp, gamma, ofp, helsym, xm, xn, rmu0, fourpi
     &          ,xrc(MNMAX,NRHO) , xzc(MNMAX,NRHO) , xjc(MNMAX,NRHO)
     &          ,pbc(MNMAX,NRHO) , ppc(MNMAX,NRHO) , dnc(MNMAX,NRHO)
     &          ,pbpc(MNMAX,NRHO), pppc(MNMAX,NRHO), sigc(MNMAX,NRHO)
     &          ,tauc(MNMAX,NRHO), bcc(MNMAX,NRHO)   , VP(NRHO)
     &          ,aiota(NRHO), amass(NRHO), pres(NRHO), PHIP(NRHO)
     &          ,pt1, pt2, pt3, pt4
C
C.. Intrinsic Functions ..
      intrinsic  ATAN
!
!        VOLI=0.
        fourpi = 16 * ATAN(1.0)
        rmu0 = fourpi * 1.0e-7
        GAMMA =0
        OFP=0
        MPNT=0
!        NRHO=0
        MPOL=0
        NTOR=0
!        NTOR0=0
!        MN0=0
!        NIT=0
!        IFSQ=0
        helsym = 0
        kpres = 0
        ns = NRHO
        MN0 = 1
        REWIND 8
CPKM------------------------------------------------------------------
!        read (8,*) vmver, vmvern
        read (8,*)
!       VMEC 8.52 stores all seven values on this record as REALs.
        read (8,*) wb, wp, gamma, pt1, pt2, pt3, pt4
        read (8,*) nfp, ns, mpol, ntor, mpnt, mpntf, it2, it3, iasym,
     1              it4, it5
!       Validate dimensions before deriving OFP or writing EQINVM data.
        if (nfp .lt. 1) then
          write (6,*) 'VMEC2TERPS requires NFP >= 1 in wout header',nfp
          stop 1
        endif
        if (ns .lt. 4) then
          write (6,*) 'VMEC2TERPS requires NS >= 4 in wout header',ns
          stop 1
        endif
        if (mpnt .lt. 1) then
          write (6,*)
     &      'VMEC2TERPS requires MPNT >= 1 in wout header',mpnt
          stop 1
        endif
        if (iasym .ne. 0) then
          write (6,*) 'VMEC2TERPS does not support LASYM=T', iasym
          stop 1
        endif
!       This legacy reader has one mode-count loop for both VMEC blocks.
!       Refuse unequal coarse/fine spectra before consuming either block.
        if (mpntf .ne. mpnt) then
          write (6,*) 'VMEC2TERPS does not support unequal MPNT/MPNTF',
     &                 mpnt, mpntf
          stop 1
        endif
!       VMEC 8.52 writes this record as
!       IMSE, ITSE, NBSETS, NOBD, NEXTCUR, NSTORE_SEQ and follows
!       it with one NBFLD record whenever NBSETS > 0, before the
!       MGRID file name (wrout.f; LIBSTELL read_wout_mod.f90 skips
!       the same record).  NEXTCUR only adds records after the
!       Mercier block, past everything this converter reads.
        read (8,*) imse, itse, nbsets, nobd, nextcur, nstore
        if (nbsets .gt. 0) read (8,*)
	        read (8,'(a)') mgrid_file
        if (ns .gt. NRHO) then
        print *, '  DIMENSIONS ARE INCORRECT'
        print *, '  INCREASE NRHO TO: ',ns
        stop 1
        endif
        if (mpnt .gt. MNMAX) then
        print *, '  DIMENSIONS ARE INCORRECT'
        print *, '  INCREASE MNMAX TO: ',mpnt
        stop 1
        endif
!        READ (8)     GAM,NFP,NRHO,MPOL,NTOR,MPNT,IA,IB
        ofp  = 1./REAL(NFP)
!        NPERIODS = NFP
CPKME-----------------------------------------------------------------
!       EQINVM header: field 5 is output MPNT; field 9 is source MPNT.
        WRITE(18,840,IOSTAT=output_status)
     & WB,GAMMA,ofp,helsym,mpnt,NS,MPOL,
     &                   NTOR,mpnt,1,nstore,itse,kpres
       call check_output(output_status)
 840        FORMAT(1x,1pe22.12,1x,1p3e12.5,8i4,i1)
c
  720 format(2i12)
  730 format(3d24.15)
      DO 30 J=1,ns
!.. READ IN GEOMETRY FROM VMEC
           DO 15 MN=1,MPNT
             if (j .eq. 1) then
             READ(8,*)  ixm(mn), ixn(mn)
               if(ixm(mn)==0 .and. ixn(mn)==0)MN0=mn   !DETERMINE INDEX FOR m=0,n=0
             end if
             READ(8,*) XRC(mn,j), XZC(mn,j), PT1
  15       END DO
           DO 16 MN=1,MPNT
	   IF (j .eq. 1) THEN
	     READ(8,*)  ixm(mn), ixn(mn)
           END IF
             READ(8,*) BCC(mn,j), XJC(mn,j), PT2, PT3, PT1, PT2, PT3
!     &	        ,PBC(mn,j), PPC(mn,j), DNC(mn,j), PBPC(mn,j), PPPC(mn,j),
!     &          SIGC(mn,j), TAUC(mn,j)
!             WRITE(18,850)XM(mn), XN(mn) , XRC, XZC, XJC
 16       END DO
 30    END DO
CPKM--------------------------------------------------------------------
        READ(8,*)(PT1, PT2, PT3, PT1, PT2, PT3, j=1,ns)
	READ(8,*)(aiota(j), amass(j), pres(j), PT1, phip(j), PT2, PT3,
     1            vp(j), PT1, PT2, j=2,ns)
        aiota(1) = 0.
        pres(1)  = 0.
       amass(1)  = 0.
       phip(1)   = 0.
       vp(1)     = 0.
!.. PRINT GEOMETRY TO UNIT 18
       WRITE(IBASPL,711,IOSTAT=output_status) NFP, MPNT, NS
       call check_output(output_status)
        do 83 i=1,ns
         do 82 mn=1,mpnt
            xm=real(ixm(mn))
            xn=real(ixn(mn))
            DNC(mn,i)=0.0
            PBC(mn,i)=0.0
            PPC(mn,i)=0.0
            PBPC(mn,i)=0.0
            PPPC(mn,i)=0.0
            SIGC(mn,i)=0.0
            TAUC(mn,i)=0.0
            if (xm==0.0 .and. xn==0.0) then
             DNC(mn,i)=aiota(i)
             PPC(mn,i)=rmu0*pres(i)
             PBC(mn,i)=-PHIP(i)
             SIGC(mn,i)=1.0
             TAUC(mn,i)=1.0
            end if
            WRITE(18,850,IOSTAT=output_status)
     & XM, XN, XRC(mn,i), XZC(mn,i), XJC(mn,i)
       call check_output(output_status)
            WRITE(18,850,IOSTAT=output_status)
     &  SIGC(mn,i) ,TAUC(mn,i), PBPC(mn,i), PPPC(mn,i)
       call check_output(output_status)
           WRITE(IBASPL,850,IOSTAT=output_status)
     & XM, XN, XRC(mn,i), XZC(mn,i), BCC(mn,i)
       call check_output(output_status)
           WRITE(IBASPL,850,IOSTAT=output_status)
     & PBC(mn,i),PPC(mn,i),DNC(mn,i)
       call check_output(output_status)
!           WRITE(73,710)XM, XN, XRC(mn,i), XZC(mn,i), XJC(mn,i),shd,shd
 82     end do
 83   end do
!.. PRINT FLUX SURFACE QUANTITIES  (in ANIMEC pres is divided by mu0 when
!.. written to wout file; the hot particle pressures and gradients are not)
       WRITE(18,850,IOSTAT=output_status)
     & (AIOTA(js),AMASS(js),PRES(js)*rmu0,-PHIP(js),VP(js),
     >               js=1,NS)
       call check_output(output_status)
  850            FORMAT(1x,1p5e22.14)
!
  710            FORMAT(1x,1p7e14.6)
  711            format(3i6)
CPKME-------------------------------------------------------------------
!        RETURN
C     Expected bytes follow the unchanged fixed-width formats, including
C     one newline per record.  Verify delivery independently of IOSTAT.
        call close_output(18,94_c_int64_t+int(NS,c_int64_t)*
     &    (202_c_int64_t*mpnt+112_c_int64_t))
        call close_output(IBASPL,19_c_int64_t+
     &    180_c_int64_t*NS*mpnt)
        STOP
        contains
C     Check records immediately: FLUSH/CLOSE can succeed after a failed
C     WRITE. Internal helpers preserve the single-source build entry point.
        subroutine check_output(io_status)
        integer, intent(in) :: io_status
        if (io_status.ne.0) then
          write (6,*) 'VMEC converter output writeback failed'
          error stop 'VMEC converter output writeback failed'
        endif
        end subroutine check_output
C
        subroutine close_output(output_unit,expected_bytes)
        integer, intent(in) :: output_unit
        integer(c_int64_t), intent(in) :: expected_bytes
        integer(c_int64_t) :: actual_bytes
        character(len=4096) :: output_name
        integer :: flush_status,close_status,inquiry_status
        integer(c_int) :: sync_status
        interface
          function output_fsync(fd) bind(C,name='fsync') result(status)
            import c_int
            integer(c_int), value :: fd
            integer(c_int) :: status
          end function output_fsync
        end interface
        inquire(unit=output_unit,name=output_name,iostat=inquiry_status)
        call check_output(inquiry_status)
        flush (output_unit,iostat=flush_status)
        sync_status = output_fsync(fnum(output_unit))
        close (output_unit,iostat=close_status)
        call check_output(flush_status)
        call check_output(int(sync_status))
        call check_output(close_status)
        inquire(file=trim(output_name),size=actual_bytes,
     &    iostat=inquiry_status)
        call check_output(inquiry_status)
        if (actual_bytes.ne.expected_bytes) call check_output(1)
        end subroutine close_output
        END PROGRAM VMEC2TERPS
!********0*********0*********0*********0*********0*********0*********0*>
