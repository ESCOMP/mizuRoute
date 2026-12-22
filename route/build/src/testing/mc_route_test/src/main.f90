program test_mc_route

! Muskingum-Cunge routing of a flood pulse through a very flat, wide reach.
! On such a reach the X factor is negative unless it is clipped to X>=0, and part of the inflow volume
! stays in the reach instead of reaching the outlet.

USE nrtype
USE dataTypes,       only: RCHTOPO, RCHPRP, STRSTA, STRFLX
USE public_var,      only: dt, hw_drain_point, qmodOption, desireId, is_flux_wm
USE globalData,      only: idxMC
USE mc_route_module, only: mc_route_rch

implicit none

type(mc_route_rch)       :: mc
type(RCHTOPO),allocatable :: topo(:)
type(RCHPRP),allocatable  :: prp(:)
type(STRSTA)             :: sta(2)
type(STRFLX)             :: flx(2)
integer(i4b)             :: it,i
integer(i4b),parameter   :: nt=400        ! number of time steps
integer(i4b),parameter   :: np=24         ! pulse length [time steps]
real(dp),parameter       :: qbase=5._dp   ! base inflow [m3/s]
real(dp),parameter       :: qpeak=300._dp ! peak inflow [m3/s]
real(dp)                 :: qin,volIn,volOut
integer(i4b)             :: ierr
character(strLen)        :: cmessage

dt=3600._dp; hw_drain_point=2; qmodOption=0; desireId=-9999; is_flux_wm=.false.
idxMC=1

!-----------------------------------------
! Set up two reaches: 1 (upstream, given discharge) -> 2 (flat and wide)
!-----------------------------------------
allocate(topo(2), prp(2))
topo(1)%REACHID=1; allocate(topo(1)%goodBas(0), topo(1)%UREACHI(0))
topo(2)%REACHID=2; allocate(topo(2)%goodBas(1), topo(2)%UREACHI(1))
topo(2)%goodBas(1)=.true.; topo(2)%UREACHI(1)=1

prp(2)%R_SLOPE=1.e-5_dp; prp(2)%R_MAN_N=0.035_dp
prp(2)%R_WIDTH=100._dp;  prp(2)%R_DEPTH=5._dp
prp(2)%RLENGTH=1.e4_dp;  prp(2)%R_STORAGE=1.e12_dp
prp(2)%SIDE_SLOPE=1._dp; prp(2)%FLDP_SLOPE=100._dp

do i=1,2
  allocate(flx(i)%ROUTE(1), sta(i)%MC_ROUTE%molecule%Q(2))
  sta(i)%MC_ROUTE%molecule%Q=qbase
  flx(i)%BASIN_QR=0._dp
  flx(i)%REACH_WM_FLUX=0._dp
  flx(i)%ROUTE(idxMC)%REACH_Q=qbase
  flx(i)%ROUTE(idxMC)%REACH_VOL=0._dp
  flx(i)%ROUTE(idxMC)%FLOOD_VOL=0._dp
end do

!-----------------------------------------
! Route the pulse
!-----------------------------------------
volIn=0._dp; volOut=0._dp
do it=1,nt
  qin=qbase
  if (it<=np) qin=qbase+(qpeak-qbase)*sin(acos(-1._dp)*(it-1)/np)**2
  flx(1)%ROUTE(idxMC)%REACH_Q=qin
  call mc%route(2, 0._dp, dt, topo, prp, sta, flx, ierr, cmessage)
  if (ierr/=0) error stop trim(cmessage)
  volIn =volIn +qin*dt
  volOut=volOut+flx(2)%ROUTE(idxMC)%REACH_Q*dt
end do

write(*,'(A,ES12.4)') 'inflow volume  [m3]: ', volIn
write(*,'(A,ES12.4)') 'outflow volume [m3]: ', volOut

! after the pulse has passed, the inflow volume should have left the reach
if ((volIn-volOut)/volIn > 1.e-4_dp) error stop 'FAIL: inflow volume is not recovered at the outlet'
write(*,'(A)') 'PASSED'

stop

end program test_mc_route
