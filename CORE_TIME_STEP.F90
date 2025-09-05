!-----------------------------------------------------------------------------
   SUBROUTINE time_step_viscous()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE stat_arrays
    USE stat_vort_arrays
    USE fsi_module
    USE MPI_parameters
    USE  AZ_parameters
    USE GCM_arrays
    USE solver_arrays

    IMPLICIT NONE

!... Local variables 

    INTEGER              :: iBody,i,j,k,l,n,row,ii,jj,kk,np
    REAL(KIND=CGREAL)    :: sumd
    REAL(KIND=CGREAL)    :: starttime, endtime, poissonTime

    INTEGER              :: clock0, clock1, clock2, clock3, clock4, clock5, clock_rate


    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bc
    REAL(KIND=CGREAL) :: bmy,bpy,bcy
    REAL(KIND=CGREAL) :: bmz,bpz,bcz



    LOGICAL lGhost
  
!******************************************************************************

    ! Start time stepping loop
     DO ntime = ntime_start+1,ntime_start+no_tsteps        ! move solution from n --> n+1
        
      call MPI_BARRIER(flow_comm,ierr)
      IF(NRANK.EQ.PROC_M) call system_clock(clock0)  

      time = time + dt

      IF( MOD(ntime,nmonitor) == 0 ) THEN
        IF(NRANK.EQ.PROC_M) WRITE(*,*)'============================================================'
        IF(NRANK.EQ.PROC_M) WRITE(*,'(A,I6,A,F15.7,A,I6)') 'NTIME = ',ntime,',  Time = ',time,  &
                ',  NTIME TO GO = ',no_tsteps+ntime_start-ntime
        IF(NRANK.EQ.PROC_M) WRITE(4,*)'======================================================='
        IF(NRANK.EQ.PROC_M) WRITE(4,'(A,I6,A,F15.7,A,I6)') 'NTIME = ',ntime,',  Time = ',time,  &
                ',  NTIME TO GO = ',no_tsteps+ntime_start-ntime
      ENDIF

      iter_FSI      = 0
      is_fsi_cvg    = 0
      resMax_FSIdsp = 1.0E10_CGREAL

      CALL save_lastStep()

    DO WHILE(is_fsi_cvg .eq. 0)

      rk_step = 0   ! necessary to set this to zero even for non-RK schemes

      IF (elastic_present .eqv. .true. ) THEN
        if(nrank .eq. proc_m)  CALL interp_force_to_elastic()
      ENDIF
 
!------------------------------------------------------------------------------
!     Move Body Boundary and compute coefficients
!------------------------------------------------------------------------------

      IF ( ntime .eq. ntime_start+1) THEN
          CALL set_solve_ad()
      ENDIF

      IF ( boundary_motion == MOVING_BOUNDARY .AND. ntime >= 1) THEN
          IF(NRANK.EQ.PROC_M) PRINT*,'CALL move_boundary()'

          CALL move_boundary()   ! move boundary to (n+1)
!
          if(elastic_present.eq.1 .and. is_fsi_cvg.eq.1) goto 2000   ! FSI converged

          IF(NRANK.EQ.PROC_M) PRINT*,'setting boundary ... '
          CALL set_iblank_body_fast()
          CALL GCM_set_internal_boundary()
          CALL GCM_SetBodyInterceptValues() 
          CALL GCM_ghostcell_velocity(1, uOld, vOld, wOld)
          CALL face_vel(uOld,vOld,wOld)
          !CALL face_vel(u,v,w)
          CALL set_solve_ad()
      END IF ! boundary_motion

 500  CONTINUE       ! if RK scheme is used, the substep iteration starts here 

      ! update rk_step. Necessary for a non-RK scheme, since rk_step is used
      rk_step = rk_step + 1
!      if(advec_scheme == RUNGE_KUTTA3)  CALL INTERPOLATE_RK_BCs(rk_step)

!------------------------------------------------------------------------------
!     Compute advection-diffusion terms
!------------------------------------------------------------------------------


      call MPI_BARRIER(flow_comm,ierr)
      IF(NRANK.EQ.PROC_M) call system_clock(clock1)  

                                                       !            n         n
      if(nrank==proc_m) WRITE(*,*) ' SOLVE_AD ... '
      CALL rhs_advec_diff()                              ! compute NLU   and VIS  
      CALL solve_ad()

      call MPI_BARRIER(flow_comm,ierr)

      CALL face_vel(u,v,w)
 !  if(advec_scheme == RUNGE_KUTTA3 .and. rk_step<3) go to 500

   call MPI_BARRIER(flow_comm,ierr)
   IF(NRANK.EQ.PROC_M) then
      call system_clock(clock2, clock_rate)

      IF ( MOD(ntime,nmonitor) == 0 ) WRITE(*,*) ' Total time for solve_ad is:', &
                                                REAL(clock2-clock1)/REAL(clock_rate)
      WRITE(4,*) ' Total time for solve_ad is:', &
                                                REAL(clock2-clock1)/REAL(clock_rate)
   endif


!------------------------------------------------------------------------------
!     Create Aztec Poisson matrix
!------------------------------------------------------------------------------

    !
    !IF ( boundary_motion == MOVING_BOUNDARY .or. ntime == ntime_start+1 ) THEN
        call create_poisson_matrix_az()  !! even for fixed boundary, it's still
    !                                       necessary to reset maxtrix
    !                                       Note AD solver is using the same
    !                                       arrays in AZTEC solver.
    !endif
!------------------------------------------------------------------------------
!     Compute RHS for the Poisson Pressure Equation (PPE)
!------------------------------------------------------------------------------


      CALL rhs_poisson(sumd)

      IF(mix_GC_form == 1) THEN
      CALL correct_ghost_massflux(sumd)
      ENDIF

   IF(NRANK.EQ.PROC_M) THEN
      IF( MOD(ntime,nmonitor) == 0 ) THEN
         PRINT*, 'Sum Of Poisson RHS = ',sumd
      END IF
   ENDIF


!------------------------------------------------------------------------------
!    Solve the Poisson Pressure Equation (PPE)
!------------------------------------------------------------------------------


    IF(NRANK.EQ.PROC_M) WRITE(*,*) ' SOLVE_POISSON ... '

    CALL solve_poisson_AZ()
    
    call MPI_BARRIER(flow_comm,ierr)
    IF(NRANK.EQ.PROC_M) then
        call system_clock(clock3, clock_rate)
        IF ( MOD(ntime,nmonitor) == 0 ) & 
            WRITE(*,*) ' Total time for solve_poisson_AZ is:', &
                        REAL(clock3-clock2)/REAL(clock_rate) 
            WRITE(4,*) ' Total time for solve_poisson_AZ is:', &
                        REAL(clock3-clock2)/REAL(clock_rate)            
    ENDIF

!------------------------------------------------------------------------------
!    Correct velocity field and update pressure
!------------------------------------------------------------------------------

      np = (nx+2)*(ny+2)*(nz+2)  

      IF(NRANK.EQ.PROC_M) THEN
         CALL correct_vel()
         CALL correct_ghostcell_velocity(pPrime)  !! added.
         CALL face_vel(u,v,w)

         CALL enforce_global_mass_consv() ! Fangbao
         CALL set_outer_velocity_bc()     ! Fangbao
         CALL set_outer_ghost_velocity()  ! Fangbao

         CALL update_pressure()
         CALL Compute_marker_stress()
      endif

      call MPI_BARRIER(flow_comm,ierr)
      IF(NRANK.EQ.PROC_M) then
        call system_clock(clock4)
        WRITE(*,*) ' Total time to correct velocities is:', &
                        REAL(clock4-clock3)/REAL(clock_rate)

      endif

  
      call MPI_BCAST(p  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)  
      call MPI_BCAST(u  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)  
      call MPI_BCAST(v  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr) 
      call MPI_BCAST(w  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr) 
      call MPI_BCAST(face_u  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)  
      call MPI_BCAST(face_v  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr) 
      call MPI_BCAST(face_w  ,np,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr) 

!------------------------------------------------------------------------------
!    Monitor output
!------------------------------------------------------------------------------

      IF ( MOD(ntime,nmonitor) == 0 ) THEN
         IF(NRANK.EQ.PROC_M) CALL write_monitor()
      ENDIF


      if(elastic_present .ne. 1) is_fsi_cvg = 1

2000  continue
      if(nrank.eq.proc_m) CALL write_total_force()
      iter_FSI = iter_FSI + 1

      call MPI_BARRIER(flow_comm,ierr)
    
!---------------------------
      ENDDO   ! end FSI loop

!      IF ( nStat > STATS_NONE ) THEN
!        IF ( MOD(ntime,nstat) == 0 ) THEN
!         CALL calc_statistics(0)
!         CALL calc_statistics_vorticity(0)
!         statCtr = statCtr + 1
!         statCtrv = statCtrv + 1
!        ENDIF
!      END IF ! nStat

      IF ( MOD(ntime,nmonitor_probe_liftdrag) == 0 ) THEN
         if(Imonitor_probe  == 1 .and. nrank.eq.proc_m) CALL write_probe_files()
      ENDIF

      IF ( MOD(ntime,ndump) == 0 )    THEN
         IF(NRANK.EQ.PROC_M) CALL write_dump()
      ENDIF

      IF ( MOD(ntime,nrestart) == 0 .OR. ntime==ntime_start+no_tsteps) THEN
        IF(NRANK.EQ.PROC_M) CALL write_restart()
      ENDIF

      call MPI_BARRIER(flow_comm,ierr)
      IF(NRANK.EQ.PROC_M) then
        call system_clock(clock5, clock_rate)

        IF ( MOD(ntime,nmonitor) == 0 ) & 
            WRITE(*,*) ' Total time for timestep is:', &
                        REAL(clock5-clock0)/REAL(clock_rate)
            WRITE(4,*) ' Total time for timestep is:', &
                        REAL(clock5-clock0)/REAL(clock_rate)

        WRITE(3,121) NTIME,TIME,  REAL(clock2-clock1)/REAL(clock_rate), &
                                    REAL(clock3-clock2)/REAL(clock_rate), &
                                    REAL(clock5-clock0)/REAL(clock_rate)
 121 FORMAT(1X,I10,5(3x,1PE12.5))

       endif
 
    ENDDO ! ntime

    ntime = ntime_start+no_tsteps 
            
    IF(NRANK.EQ.PROC_M) CALL write_dump()                     
        
   END SUBROUTINE time_step_viscous



