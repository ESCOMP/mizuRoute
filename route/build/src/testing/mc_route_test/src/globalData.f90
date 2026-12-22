! Lightweight globalData for isolating mc_route in a unit test
MODULE globalData
  USE nrtype
  USE dataTypes, ONLY: RCHTOPO, STRFLX
  implicit none
  integer(i4b)               :: idxMC                  ! index of MC method
  real(dp)                   :: high_depth=100000._dp  ! very high river bankful depth [m]
  logical(lgt)               :: masterproc             ! root processor flag
  integer(i4b)               :: nRch_mainstem          ! number of reaches in mainstems
  integer(i4b)               :: nRch_trib              ! number of reaches in tributaries
  integer(i4b), allocatable  :: nTribOutlet            ! number of tributary reaches flowing into mainstem
  type(RCHTOPO), allocatable :: NETOPO_trib(:)         ! network topology tributaries
  type(RCHTOPO), allocatable :: NETOPO_main(:)         ! network topology mainstems
  type(STRFLX),  allocatable :: RCHFLX_trib(:)         ! reach fluxes
END MODULE globalData
