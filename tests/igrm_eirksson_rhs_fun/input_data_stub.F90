module input_data
   implicit none

   integer(kind=4) :: exact_forcing_calls = 0
   real(kind=8) :: recorded_X(3) = 0.d0
   real(kind=8) :: recorded_time = 0.d0
   real(kind=8) :: stub_source_time = 0.d0

contains

   function exact_forcing_at(X, time) result(value)
      real(kind=8), intent(in) :: X(3), time
      real(kind=8) :: value

!$omp critical(igrm_eirksson_stub_recording)
      exact_forcing_calls = exact_forcing_calls + 1
      recorded_X = X
      recorded_time = time
!$omp end critical(igrm_eirksson_stub_recording)
      value = 17.d0 + X(1) + 2.d0*X(2) + 3.d0*X(3) + 5.d0*time
   end function exact_forcing_at


   function GetSourceTime() result(time)
      real(kind=8) :: time

      time = stub_source_time
   end function GetSourceTime


   subroutine SetStubSourceTime(time)
      real(kind=8), intent(in) :: time

      stub_source_time = time
   end subroutine SetStubSourceTime


   subroutine ResetStubSource()
      exact_forcing_calls = 0
      recorded_X = 0.d0
      recorded_time = 0.d0
      stub_source_time = 0.d0
   end subroutine ResetStubSource

end module input_data
