program igrm_stokes_input_probe
   use input_data, only: InitializeParameters, nelem, p_test, p_trial, &
                         steps, dt, time_scheme, procx, procy, procz
   implicit none

   call InitializeParameters
   write(*, '(I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0,1X,I0)') &
      nelem, p_test, p_trial, steps, procx, procy, procz
   write(*, '(F8.4,1X,A)') dt, trim(time_scheme)

end program igrm_stokes_input_probe
