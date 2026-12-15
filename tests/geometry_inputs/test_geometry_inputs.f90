! Regression of the source-coordinate interface, before Boozer truncation.
program test_geometry_inputs
   use tpr_param
   use physeq
   use triggs
   use vmcfou
   use vmcrsp
   use radfct
   use boorsp
   use mappin
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   character(len=128) :: deck, selector_text
   integer :: lmap, selector, i, j, l, m, n, mode, nr, np, dummy(7), k
   real :: header(4), xm_in, xn_in, coefficients(3), force(4)
   real :: angle, radial, f, want_r, want_z, got_r, got_z, got_jac
   real :: jacmean, fluxmean, fac, h, volref, max_r, max_z, max_jac
   real, allocatable :: source(:,:,:)
   call get_command_argument(1,deck)
   call get_command_argument(2,selector_text)
   read(selector_text,*) selector
   lscreen_trp=.false.
   open(iunit_in,file=trim(deck),status='old')
   open(iunit_eq,file='fort.18',status='old')
   open(iunit_16,file='geometry.log',status='replace')
   open(iunit_17,file='geometry.plot',status='replace')
   call TPRALLOC
   call EQINVM
   if (selector < 0) then
      if (.not. lrun_error) error stop 'invalid analytic input accepted'
      write(*,*) 'INVALID ANALYTIC INPUT REJECTED'
      stop
   end if
   if (lrun_error) error stop 'EQINVM rejected valid geometry'
   if (selector == 0) then
      if (any(fvli(1:lmnl,:) /= 0.)) error stop 'unexpected VMEC input lambda'
      if (index(deck,'wide_mapping') /= 0) then
         do n=-31,31
            if (abs(n)<30) cycle
            if (count(ml==1 .and. nl==n*nper)/=1) error stop 'missing wide mapping mode'
         end do
      end if
      ! Read the actual serialized source independently of mapping bounds.
      rewind(iunit_eq)
      read(iunit_eq,'(1x,1pe22.12,1x,1p3e12.5,8i4,i1)') &
         header,np,nr,dummy
      if(np /= lmnv .or. nr /= ni+1) error stop 'wrong source extent'
      allocate(source(7,lmnv,0:ni))
      do j=0,ni
         do mode=1,lmnv
            read(iunit_eq,'(1x,1p5e22.14)') xm_in,xn_in,coefficients
            read(iunit_eq,'(1x,1p4e22.14)') force
            if(nint(xm_in) /= mx(mode) .or. nint(xn_in) /= nx(mode)) &
               error stop 'source mode index was changed'
            source(:,mode,j)=[coefficients,force]
         end do
      end do
      ! The bundled converter has positive Z orientation.
      do j=0,ni
         do l=1,lmnv
            if (j==0 .and. mx(l)>0) source(1:2,l,j)=0.
            call near(frv(l,j),source(1,l,j),1e-14,'source R lost')
            call near(fzv(l,j),source(2,l,j),1e-14,'source Z lost')
            call near(fvjac(l,j),source(3,l,j),1e-14,'source Jacobian lost')
            call near(fsigmv(l,j),source(4,l,j),1e-14,'source sigma lost')
            call near(ftauv(l,j),source(5,l,j),1e-14,'source tau lost')
            call near(fparpv(l,j),source(6,l,j),1e-14,'parallel source lost')
            call near(fperpv(l,j),source(7,l,j),1e-14,'perpendicular source lost')
         end do
      end do
      ! Exercise COSPOL and LGIKVM, which consume the complete source basis.
      call cospol(nper,nj,njk,lmnv,lss,lmap,tpi,dth,dph,mx,nx,msx, &
         nsx,tor,pol,tsin,tcos,tsc)
      call LGIKVM(ni,nj,njk,lmnv,nper,tpi,dph,mx,nx,tcos,tsin,frv, &
         fzv,fvjac,fsigmv,ftauv,fparpv,fperpv,r,z,ri,zi,phvi,vjac,rv, &
         zv,rvt,zvt,rvp,zvp,rvq,rvqt,sigmav,tauv,parpv,perpv,gttv,gtpv,gppv,lmnb)
      do k=1,njk
         want_r=0.;want_z=0.
         do l=1,lmnv
            angle=mx(l)*pol(k)-nx(l)*tor(k)
            want_r=want_r+source(1,l,ni)*cos(angle)
            want_z=want_z+source(2,l,ni)*sin(angle)
         end do
         call near(rv(k,ni),want_r,1e-13,'reconstructed source R lost')
         call near(zv(k,ni),want_z,1e-13,'reconstructed source Z lost')
      end do
      write(*,*) 'ALL SERIALIZED SOURCE MODES PRESERVED',lmnv
   else
      if(lmnv /= 11 .or. size(mx) /= 11) error stop 'analytic source extent'
      if(any(nx /= 0)) error stop 'analytic source is not axisymmetric'
      ! Independent closed-form Solovev geometry, Eq. (25) of Liu et al.,
      ! https://publications.lib.chalmers.se/records/fulltext/172090/local_172090.pdf
      ! R0=3, a=1, kappa=1; r/a=s (selector 1), sqrt(s) (selector 2).
      max_r=0.;max_z=0.;max_jac=0.;volref=0.
      do j=1,ni
         radial=real(j)/ni
         if(selector==2) radial=sqrt(radial)
         do k=0,126
            angle=tpi*k/127
            f=sqrt(1.+2.*radial*cos(angle)/3.)
            want_r=3.*f;want_z=radial*sin(angle)/f
            got_r=sum(frv(:,j)*cos(real(mx)*angle))
            got_z=sum(fzv(:,j)*sin(real(mx)*angle))
            max_r=max(max_r,abs(got_r-want_r))
            max_z=max(max_z,abs(got_z-want_z))
         end do
         h=(real(j)-.5)/ni
         radial=h;fac=h
         if(selector==2) then
            radial=sqrt(h);fac=.5
         end if
         jacmean=0.;fluxmean=0.
         do k=0,3999
            angle=tpi*k/4000
            f=sqrt(1.+2.*radial*cos(angle)/3.)
            jacmean=jacmean+1./f/4000
            fluxmean=fluxmean+1./f**3/4000
         end do
         call near(fvjac(1,j),-3.*fac*jacmean,1e-12,'analytic Jacobian mean')
         call near(ftp(j),-fac*fluxmean,1e-12,'analytic toroidal flux')
         volref=volref+3.*fac*jacmean*tpi*tpi/ni
         do k=0,126
            angle=tpi*k/127
            f=sqrt(1.+2.*radial*cos(angle)/3.)
            got_jac=sum(fvjac(1:lmnv,j)*cos(real(mx)*angle))
            max_jac=max(max_jac,abs(got_jac+3.*fac/f))
         end do
      end do
      call near(walf,volref,1e-10,'analytic plasma volume')
      if(max_r>2e-6 .or. max_z>3e-5 .or. max_jac>2e-4) then
         write(*,*) 'Truncated geometry errors',max_r,max_z,max_jac
         error stop 'analytic geometry differs from closed form'
      end if
      if(any(fsigmv(1,:) /= 1.) .or. any(ftauv(1,:) /= 1.)) &
         error stop 'analytic isotropic factors missing'
      do l=1,lmnl
         if(nl(l)/=0 .and. any(fvli(l,:)/=0.)) &
            error stop 'toroidal lambda must be zero'
      end do
      write(*,*) 'CLOSED FORM ANALYTIC GEOMETRY PASSED',selector,max_r,max_z,max_jac,walf
      call VEQREC
      if(lrun_error) error stop 'analytic reconstruction failed'
      call MTASKB
      if(lrun_error) error stop 'analytic field construction failed'
      if(.not.ieee_is_finite(walf) .or. walf<=0.) error stop 'invalid analytic Alfven scale'
      call STABIN
      if(lrun_error) error stop 'analytic stability deck failed'
      call MTASKA
      call MTASKS_AP
      if(lrun_error) error stop 'analytic stability solve failed'
      if(.not.ieee_is_finite(omega_global)) error stop 'analytic eigenvalue not finite'
      if(omega_global==tpr_result_unset) error stop 'analytic solve published no result'
      write(*,*) 'ANALYTIC END TO END PASSED',selector,omega_global,growth_global
   end if
   call TPRDEALLOC
contains
   subroutine near(actual,expected,tolerance,label)
      real,intent(in)::actual,expected,tolerance
      character(len=*),intent(in)::label
      if(.not.ieee_is_finite(actual) .or. abs(actual-expected)>tolerance) then
         write(*,*) label,actual,expected,tolerance
         error stop 'geometry mismatch'
      end if
   end subroutine near
end program test_geometry_inputs
