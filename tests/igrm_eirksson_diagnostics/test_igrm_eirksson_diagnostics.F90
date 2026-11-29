program test_igrm_eirksson_diagnostics

   use eriksson_diagnostics, only: EnvironmentFlag

   implicit none

   integer(kind=4) :: checks, failures

   checks = 0
   failures = 0

   call check('value 1 enables an opt-in flag', &
              EnvironmentFlag('ADS_ERIKSSON_TEST_TRUE', .false.))
   call check('value 0 disables a flag', &
              .not. EnvironmentFlag('ADS_ERIKSSON_TEST_FALSE', .true.))
   call check('missing flag preserves a false default', &
              .not. EnvironmentFlag('ADS_ERIKSSON_TEST_UNSET', .false.))
   call check('missing flag preserves a true default', &
              EnvironmentFlag('ADS_ERIKSSON_TEST_UNSET', .true.))
   call check('invalid flag preserves a false default', &
              .not. EnvironmentFlag('ADS_ERIKSSON_TEST_INVALID', .false.))
   call check('invalid flag preserves a true default', &
              EnvironmentFlag('ADS_ERIKSSON_TEST_INVALID', .true.))

   if (failures == 0) then
      write (*, '(A,I0,A)') 'PASS (', checks, &
         ' Eriksson diagnostics helper checks)'
   else
      write (*, '(A,I0,A,I0,A)') 'FAIL (', failures, ' of ', checks, &
         ' Eriksson diagnostics helper checks)'
      stop 1
   end if

contains

subroutine check(label, condition)
   character(*), intent(in) :: label
   logical, intent(in) :: condition

   checks = checks + 1
   if (condition) then
      write (*, '(A)') 'PASS '//trim(label)
   else
      write (*, '(A)') 'FAIL '//trim(label)
      failures = failures + 1
   end if

end subroutine check

end program test_igrm_eirksson_diagnostics
