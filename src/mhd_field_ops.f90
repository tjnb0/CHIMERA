module mhd_field_ops
    use mhd_config

    !---------------------------------------------------------------------------
    ! Purpose: Field operations for MHD solver: discrete curl, divergence, and 
    !          cell-averaging of vector fields. Used to update B-fields
    !---------------------------------------------------------------------------

    implicit none
    private
    public compute_curl_2d, compute_divB, average_face_to_cell_B

contains

    subroutine compute_curl_2d(Az, dx, nx, ny, bx, by)
    !
    !   Compute the discrete backward-difference curl of Az:
    !       bx(i,j) =  (Az(i,j) - Az(i,j-1)) / dx   = dAz/dy
    !       by(i,j) = -(Az(i,j) - Az(i-1,j)) / dx   = -dAz/dx
    !
    !   For outflow boundaries: interior rows/columns are computed first so
    !   the boundary row/column can copy the nearest interior value (linear
    !   extrapolation of the update). Setting to 0.0 would freeze the
    !   face-centred B at boundary cells and create artificial discontinuities.
    !
        integer, intent(in)  :: nx, ny
        real(8), intent(in)  :: dx, Az(nx, ny)
        real(8), intent(out) :: bx(nx, ny), by(nx, ny)
        real(8) :: inv_dx

        inv_dx = 1.0d0 / dx

        ! --- bx = dAz/dy (backward diff in y) ---
        ! Interior first so j=2 is ready for the ylo boundary copy
        bx(:, 2:ny) = (Az(:, 2:ny) - Az(:, 1:ny-1)) * inv_dx

        ! ylo boundary (j=1)
        select case (bc_ylo)
            case (BC_PERIODIC)
                bx(:, 1) = (Az(:, 1) - Az(:, ny)) * inv_dx
            case default  ! outflow: copy nearest interior update (linear extrapolation)
                bx(:, 1) = bx(:, 2)
        end select

        ! --- by = -dAz/dx (backward diff in x) ---
        ! Interior first so i=2 is ready for the xlo boundary copy
        by(2:nx, :) = -(Az(2:nx, :) - Az(1:nx-1, :)) * inv_dx

        ! xlo boundary (i=1)
        select case (bc_xlo)
            case (BC_PERIODIC)
                by(1, :) = -(Az(1, :) - Az(nx, :)) * inv_dx
            case default  ! outflow: copy nearest interior update
                by(1, :) = by(2, :)
        end select

    end subroutine compute_curl_2d


    subroutine compute_divB(bx, by, dx, nx, ny, divB, bx_lo, by_lo)
    !
    !   Compute the discrete backward-difference divergence of B:
    !       divB(i,j) = (bx(i,j) - bx(i-1,j) + by(i,j) - by(i,j-1)) / dx
    !
    !   Boundary cells use BC flags from mhd_config.
    !   Open boundaries use the normal faces advanced by constrained transport.
    !   Note: divB is a diagnostic only; it does not feed back into the solver.
    !
        integer, intent(in)  :: nx, ny
        real(8), intent(in)  :: dx, bx(nx, ny), by(nx, ny)
        real(8), intent(out) :: divB(nx, ny)
        real(8), intent(in), optional :: bx_lo(ny), by_lo(nx)
        real(8) :: left(ny), bottom(nx)
        real(8) :: inv_dx

        inv_dx = 1.0d0 / dx

        ! Interior cells
        divB(2:nx, 2:ny) = (bx(2:nx,2:ny) - bx(1:nx-1,2:ny) + &
                            by(2:nx,2:ny) - by(2:nx,1:ny-1)) * inv_dx

        left = bx(nx,:)
        bottom = by(:,ny)
        if (bc_xlo /= BC_PERIODIC) then
            if (.not. present(bx_lo)) error stop "compute_divB: missing xlo normal field"
            left = bx_lo
        end if
        if (bc_ylo /= BC_PERIODIC) then
            if (.not. present(by_lo)) error stop "compute_divB: missing ylo normal field"
            bottom = by_lo
        end if
        divB(1,2:ny) = (bx(1,2:ny) - left(2:ny) + by(1,2:ny) - by(1,1:ny-1)) * inv_dx
        divB(2:nx,1) = (bx(2:nx,1) - bx(1:nx-1,1) + by(2:nx,1) - bottom(2:nx)) * inv_dx
        divB(1,1) = (bx(1,1) - left(1) + by(1,1) - bottom(1)) * inv_dx

    end subroutine compute_divB


    subroutine average_face_to_cell_B(b_x, b_y, nx, ny, Bx, By, bx_lo, by_lo)
    !
    !   Average face-centred B fields to cell centres.
    !   For cell i: Bx(i) = 0.5*(b_x(i) + b_x(i-1))
    !   For cell j: By(j) = 0.5*(b_y(j) + b_y(j-1))
    !
    !   Boundary cells use BC flags from mhd_config.
    !   For open edges the driver supplies the independently evolved low
    !   normal faces. Without them use the uniform initial field.
    !
        integer, intent(in)  :: nx, ny
        real(8), intent(in)  :: b_x(nx, ny), b_y(nx, ny)
        real(8), intent(out) :: Bx(nx, ny),  By(nx, ny)
        real(8), intent(in), optional :: bx_lo(ny), by_lo(nx)

        ! Interior x-averages
        Bx(2:nx, :) = 0.5d0 * (b_x(2:nx,:) + b_x(1:nx-1,:))

        ! xlo boundary (i=1)
        select case (bc_xlo)
            case (BC_PERIODIC)
                Bx(1,:) = 0.5d0 * (b_x(1,:) + b_x(nx,:))
            case default
                Bx(1,:) = b_x(1,:)
                if (present(bx_lo)) Bx(1,:) = 0.5d0 * (b_x(1,:) + bx_lo)
        end select

        ! Interior y-averages
        By(:, 2:ny) = 0.5d0 * (b_y(:,2:ny) + b_y(:,1:ny-1))

        ! ylo boundary (j=1)
        select case (bc_ylo)
            case (BC_PERIODIC)
                By(:,1) = 0.5d0 * (b_y(:,1) + b_y(:,ny))
            case default
                By(:,1) = b_y(:,1)
                if (present(by_lo)) By(:,1) = 0.5d0 * (b_y(:,1) + by_lo)
        end select

    end subroutine average_face_to_cell_B


end module mhd_field_ops