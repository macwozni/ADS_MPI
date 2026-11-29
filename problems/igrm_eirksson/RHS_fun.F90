!------------------------------------------------------------------------------
!> @file RHS_fun.F90
!> @brief Time-dependent source callback and RHS-work instrumentation.
!------------------------------------------------------------------------------
module RHS_fun

   implicit none
   private

   logical, save :: instrumentation_enabled = .false.
   integer(kind=8), allocatable, save :: forcing_calls(:)

   public :: forcing
   public :: ConfigureForcingInstrumentation
   public :: ResetForcingInstrumentation
   public :: GetForcingInstrumentation

contains

!> Evaluate the manufactured source at the time selected by the driver.
function forcing(un, du, X) result(value)
   use input_data, only: exact_forcing_at, GetSourceTime
   use omp_lib, only: omp_get_thread_num
   implicit none

   real(kind=8), intent(in) :: un
   real(kind=8), intent(in) :: du(3)
   real(kind=8), intent(in) :: X(3)
   real(kind=8) :: value
   integer(kind=4) :: thread_index

   if (instrumentation_enabled) then
      thread_index = omp_get_thread_num() + 1
      if (thread_index >= 1 .and. thread_index <= size(forcing_calls)) then
!$omp atomic update
         forcing_calls(thread_index) = forcing_calls(thread_index) + 1_8
      end if
   end if

   value = exact_forcing_at(X, GetSourceTime())
   ! Keep the callback contract explicit: this prescribed source is not a
   ! nonlinear function of the reconstructed state.
   value = value + 0.d0*un + 0.d0*sum(du)

end function forcing

subroutine ConfigureForcingInstrumentation(enabled)
   use omp_lib, only: omp_get_max_threads
   implicit none

   logical, intent(in) :: enabled
   integer(kind=4) :: thread_count

   instrumentation_enabled = enabled
   if (allocated(forcing_calls)) deallocate (forcing_calls)
   if (enabled) then
      thread_count = max(1, omp_get_max_threads())
      allocate (forcing_calls(thread_count))
      forcing_calls = 0_8
   end if

end subroutine ConfigureForcingInstrumentation

subroutine ResetForcingInstrumentation
   implicit none

   if (allocated(forcing_calls)) forcing_calls = 0_8

end subroutine ResetForcingInstrumentation

subroutine GetForcingInstrumentation(active_threads, maximum_threads, calls)
   implicit none

   integer(kind=4), intent(out) :: active_threads, maximum_threads
   integer(kind=8), intent(out) :: calls

   if (.not. allocated(forcing_calls)) then
      active_threads = 0
      maximum_threads = 0
      calls = 0_8
      return
   end if

   active_threads = count(forcing_calls > 0_8)
   maximum_threads = size(forcing_calls)
   calls = sum(forcing_calls)

end subroutine GetForcingInstrumentation

end module RHS_fun
