program igrm_eirksson_input_probe
   use input_data, only: InitializeParameters, nelem, p_test, c_test, &
                         p_trial, c_trial, procx, procy, procz, steps, dt, &
                         selected_time_scheme, time_scheme
   implicit none

   character(len=24) :: dt_text

   call InitializeParameters
   write (dt_text, '(ES24.16E3)') dt
   write (*, '(19(I0,1X),A,1X,I0,1X,A)') nelem, p_test, c_test, &
      p_trial, c_trial, procx, procy, procz, steps, &
      trim(adjustl(dt_text)), selected_time_scheme, trim(time_scheme)

end program igrm_eirksson_input_probe
