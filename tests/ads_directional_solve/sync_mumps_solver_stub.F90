module mumps_solver
   use sparse, only: sparse_matrix
   implicit none

   integer(kind=4) :: solve_calls = 0
   integer(kind=4) :: injected_solver_status = 0

contains

   subroutine configure_solver_failure(status)
      integer(kind=4), intent(in) :: status

      solve_calls = 0
      injected_solver_status = status
   end subroutine configure_solver_failure


   subroutine SolveOneDirection(RHS, eqnum, n, p, sprsmtrx, ierr, &
                                maximum_scaled_residual)
      real(kind=8), intent(inout) :: RHS(:, :)
      integer(kind=4), intent(in) :: eqnum, n, p
      type(sparse_matrix), pointer, intent(in) :: sprsmtrx
      integer(kind=4), intent(out) :: ierr
      real(kind=8), intent(out), optional :: maximum_scaled_residual

      solve_calls = solve_calls + 1
      if (present(maximum_scaled_residual)) maximum_scaled_residual = 0.d0
      ierr = injected_solver_status
      if (ierr == 0) then
         RHS = 2.d0*RHS
         if (present(maximum_scaled_residual)) &
            maximum_scaled_residual = 7.d-9
      end if
   end subroutine SolveOneDirection

end module mumps_solver
