module simulation_utils
  use parameters, only: dp, cpi, zero, peak => vco, box_height => ylength, box_mid => ymid
  implicit none
  private
  public :: velocityFCN, marker_velocity

contains

  function marker_velocity(point, t) result(v)
    real(dp), intent(in) :: point(2), t
    real(dp) :: v(2)
    call velocityFCN(v(1), point(1), point(2), t, 0, peak, box_height, box_mid)
    call velocityFCN(v(2), point(1), point(2), t, 1, peak, box_height, box_mid)
  end function marker_velocity

  subroutine velocityFCN(velout, x, y, t, info, vco, ylength, ymid)
    real(dp), intent(in) :: x, y, t
    real(dp), intent(out) :: velout
    integer, intent(in) :: info
    real(dp), intent(in) :: vco, ylength, ymid

    select case (info)
    case (0)
      velout = vco*(-y+cos(cpi*t)*cos(y)*sin(x))
    case (1)
      velout = vco*(x-cos(cpi*t)*sin(y)*cos(x))
    case default
      print *, 'velocityFCN: invalid component selector'
      velout = zero
    end select
  end subroutine velocityFCN

end module simulation_utils
