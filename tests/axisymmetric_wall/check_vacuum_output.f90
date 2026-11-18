! Read the solver's own native unformatted output with the same compiler;
! no assumptions about record markers, endianness or byte sizes are needed.
program check_vacuum_output
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: ni,nj,nk,nsta,nper,lmns,nvi,ivac
  character(32) :: argument
  real, allocatable :: bjac(:,:),sigbs(:,:),gssl(:,:),gstl(:,:),gttl(:,:)
  real :: relative_spread
  call get_command_argument(1,argument)
  read(argument,*) ivac
  open(unit=23,file='fort.23',form='unformatted',status='old')
  read(23) ni,nj,nk,nsta,nper,lmns
  nvi=ni+ivac
  allocate(bjac(nj*nk,0:nvi),sigbs(nj*nk,0:ni),gssl(nj*nk,0:nvi), &
    gstl(nj*nk,0:nvi),gttl(nj*nk,0:nvi))
  read(23)
  read(23)
  read(23)
  read(23) bjac,sigbs,gssl,gstl,gttl
  close(23)
  relative_spread=0.
  call check_metric('Jacobian',bjac(:,ni+1:nvi))
  call check_metric('radial metric',gssl(:,ni+1:nvi))
  call check_metric('mixed metric',gstl(:,ni+1:nvi))
  call check_metric('poloidal metric',gttl(:,ni+1:nvi))
  print *, 'PASS saved vacuum metric axisymmetry: maximum relative toroidal spread = ',relative_spread
contains
  subroutine check_metric(label,values)
    character(*), intent(in) :: label
    real, intent(in) :: values(:,:)
    real :: spread,scale
    integer :: k,jk
    if(.not.all(ieee_is_finite(values))) then
      print *, 'FAIL nonfinite saved vacuum ',label
      stop 1
    end if
    spread=0.;scale=max(1.,maxval(abs(values)))
    do k=2,nk
      jk=(k-1)*nj
      spread=max(spread,maxval(abs(values(jk+1:jk+nj,:)-values(1:nj,:))))
    end do
    if(spread>1.e-10*scale) then
      print *, 'FAIL axisymmetric saved vacuum ',label,' varies with toroidal angle: ',spread,' scale ',scale
      stop 1
    end if
    relative_spread=max(relative_spread,spread/scale)
  end subroutine check_metric
end program check_vacuum_output
