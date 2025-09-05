!---------------------------------------------
! SUBROUTINE initialize_fsi()
! SUBROUTINE deallocate_fsi()
!
!---------------------
!
! Author: Haoxiang Luo
! September, 2009
!---------------------------------------------

 !-------------------------------------------------- 
!  SUBROUTINE PAR_Initialize

!    use MPI_parameters

!    IMPLICIT NONE
 
!................... Initialize the MPI environment ............
 

!    call MPI_INIT(ierr)
!    call MPI_COMM_SIZE(MPI_COMM_WORLD,nprocs,ierr)
!    call MPI_COMM_RANK(MPI_COMM_WORLD,nrank, ierr)

    ! get the world group
!    call MPI_COMM_GROUP(MPI_COMM_WORLD, world_group, ierr)

    !if(nprocs .ne. 2) then
    !   print*,'2 processes are needed to compute the FSI!'
    !   stop
    !endif

    ! assign processors for master and solid solver
    !
!    proc_m=0   ! processor id for flow solver
!    proc_s=1   ! processor id for solid solver


!  END SUBROUTINE PAR_Initialize
!-------------------------------------------------------------------------------------
   SUBROUTINE initialize_fsi()

    USE global_parameters
    USE flow_parameters
    USE boundary_arrays
    USE fsi_module
    USE MPI_parameters

!*******************************************************************
        
    IMPLICIT NONE

    INTEGER :: i,j,k,n,m, idfile, iBody,ie
    REAL(KIND=CGREAL)  :: dtemp, xShift, yShift, zShift
    REAL(KIND=CGREAL)  :: dmax,temp, temp_id

    allocate(bodyInFlowID(nBody))
 
    !IF (elastic_present .eq. 1) &
    !   write(*,*) "Elastic body is present: boundary_motion_type=",boundary_motion_type

    if (elastic_present .eq. 0) then
       print*, 'No elastic body is present.'
       goto 1000
    endif

    nElasticBody    = 0

    DO n = 1,nBody
       IF (boundary_motion_type(n) == ELASTIC_MOTION ) THEN
          !elastic_present = 1
          
          nElasticBody = nElasticBody + 1
          bodyInFlowID(nElasticBody) = n
       ENDIF
    ENDDO

    if(nElasticbody /= nElastic) then
    print*,' Inconsistant nElastic: '
    print*, 'nElasticBody = ',  nElasticBody, nElastic
    endif

    allocate(elasticMarkerID(nPtsMax,1))
    allocate(xf_elem        (nPtsMax,1))
    allocate(yf_elem        (nPtsMax,1))
    allocate(zf_elem        (nPtsMax,1))

    ifuElasId = 200
    !open(unit=ifuElasId, file='elastic_nodeID.dat')
    !rewind ifuElasId

!    DO n = 1, nElastic  
!       iBody = bodyInFlowID(n)      ! get the corresponding body id in flow
!       DO m=1, nPtsBodyMarker(iBody)
!          elasticMarkerID(m, n) = m  !set the corresponding node id in solid
!       ENDDO
!    ENDDO


   do ie = 1, nElastic
    !check if the parameters from two solvers are the same.
    call MPI_RECV(dt_s, 1, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)
 !    nsub = NINT(dt/dt_s)
     if(dt .ne. dt_s) then
 !      if(abs(dt/dt_s-NINT(dt/dt_s)).lt.1e-7) then
 !        print*, 'Nonstad substep: ', nsub
 !      else
        print*, "Error: step sizes in the two solvers do not match!"

!       print*, "Step sizes in fluid is forced to be the same with that in solid solver"
!       dt=dt_s 
        stop
!       endif
     endif

    call MPI_RECV(nread_s, 1, MPI_INTEGER, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)
    if(nread .ne. nread_s) then
       print*, "ERROR: nread in the two solvers do not match!"
       stop
    endif

    call MPI_RECV(nrestart_s, 1, MPI_INTEGER, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)
!    if(nrestart .ne. nrestart_s/nsub) then
     if(nrestart .ne. nrestart_s) then
       print*, "ERROR: nrestart in the two solvers do not match!"
       stop
    endif

    call MPI_RECV(nstep_s, 1, MPI_INTEGER, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)
!    if(no_tsteps .ne. (nstep_s-1)/nsub) then
     if(no_tsteps .ne. (nstep_s-1)) then
       print*, no_tsteps, nstep_s
       print*, "Stopped. Set structure steps to be ", 1+no_tsteps
       stop
    endif


    ! receive the initial marker point position and check 
    ! if matches the flow solver
    call MPI_RECV(nPtsMax_s, 1, MPI_INTEGER, proc_s(ie), 1, &
                  MPI_COMM_WORLD,istatus,ierr)

    print*, 'nPtsMax_s = ', nPtsMax_s
    if(ie.eq.1) then
    allocate(xdata_s(nPtsMax_s, 1))
    allocate(ydata_s(nPtsMax_s, 1))
    allocate(zdata_s(nPtsMax_s, 1))
    endif
    xdata_s(:, :) = 0.0_CGREAL
    ydata_s(:, :) = 0.0_CGREAL
    zdata_s(:, :) = 0.0_CGREAL

    ndata_s = nPtsMax_s * 1

    call MPI_RECV(xdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    call MPI_RECV(ydata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    call MPI_RECV(zdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    dmax = 0.0d0
       iBody = bodyInFlowID(ie)      ! get the corresponding body id in flow

       DO m=1, nPtsBodyMarker(iBody)
          dtemp = abs(xBodyMarker(m,iBody) - xdata_s(m,1)) &
                + abs(yBodyMarker(m,iBody) - ydata_s(m,1)) &
                + abs(zBodyMarker(m,iBody) - zdata_s(m,1))

          if(dtemp .gt. dmax) dmax=dtemp
    
       ENDDO ! m
 
          print*,'Marker difference from two solver: ', dmax
          if (dmax .ge. restol_FSIdsp) then
             print*, 'Initialize_fsi: markers in two solvers do not match!'
             print*, ibody, dmax
             print*, xBodyMarker(1:3,iBody)
             print*, xdata_s(1:3,1)
             stop
            ! write(*,'(4I6, 1PE12.5)') iBody, m, n, i, dtemp
            ! write(*,'(4F15.7)')xBodyMarker(m,iBody), xdata_s(i,n),  &
            !                    yBodyMarker(m,iBody), ydata_s(i,n),  &
            !                    zBodyMarker(m,iBody), zdata_s(i,n)
          endif           
                
!     call MPI_send(dt, 1, MPI_double_precision, proc_s(ie), 1, &
!                  MPI_COMM_WORLD,istatus,ierr)


    ENDDO    


 1000 CONTINUE

   END SUBROUTINE initialize_fsi
!-------------------------------------------------------------------------------------
   SUBROUTINE interp_force_to_elastic()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USE fsi_module
    USE MPI_parameters

    IMPLICIT NONE

    INTEGER           :: i,j,k,m,n,iBody,kk,ie
    INTEGER           :: node(3)
    INTEGER           :: itime_s

    REAL(KIND=CGREAL) :: fac, xfmax, yfmax, zfmax

    ! receive the time level from the solid solver and check
    ! if matches the flow solver
    do ie= 1, nElastic


    call MPI_RECV(itime_s, 1, MPI_INTEGER, proc_s(ie), 1, &
                  MPI_COMM_WORLD,istatus,ierr)

!    if(itime_s .ne. ntime-ntime_start) then
     if(itime_s .ne. ntime) then
       print*, proc_s(ie), 'WARNING: itime_s not equal to ntime.  Two solvers are at   &
       different time levels!'
       print*,'itime s = ', itime_s+1, 'ntime =', ntime
       stop
    endif

! compute the nodal force by multiplying the distributed force by 
! the effective area
!--------

   xdata_s(:, :) = 0.0_CGREAL
   ydata_s(:, :) = 0.0_CGREAL
   zdata_s(:, :) = 0.0_CGREAL

        fac = density_fluid

        if(time < FSI_delay) then
             fac=0.0d0
             print*,'FSI disabled because time < fsi_delay.' 
        endif
 
      iBody = bodyInFlowID(ie)      ! get the corresponding body id in flow

      ! integrate the force over all the elements
      DO m = 1, nPtsBodyMarker(iBody) 
        xdata_s(m, 1) = xMarkerForce(m,iBody)*fac
        ydata_s(m, 1) = yMarkerForce(m,iBody)*fac
        zdata_s(m, 1) = zMarkerForce(m,iBody)*fac
     ENDDO     ! end m 

   xfmax = maxval(abs(xdata_s(1:nPtsMax_s, 1)))
   yfmax = maxval(abs(ydata_s(1:nPtsMax_s, 1)))
   zfmax = maxval(abs(zdata_s(1:nPtsMax_s, 1)))

   ! send the marker point force to the solid solver
   print*, 'Flow sending force to elastic body #', ie
   write(*,'(a, 3E15.5)') ' Maximum force = :', xfmax, yfmax, zfmax

   call MPI_SEND(xdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                 MPI_COMM_WORLD,istatus,ierr)

   call MPI_SEND(ydata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                 MPI_COMM_WORLD,istatus,ierr)

   call MPI_SEND(zdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                 MPI_COMM_WORLD,istatus,ierr)

   !write(*,100) 'Interp_force:', xdata_s(1:10,1)
   !write(*,100) 'Interp_force:', ydata_s(1:10,1)
   !write(*,100) 'Interp_force:', zdata_s(1:10,1)
      call MPI_recv(resMax_FSIp, 1, MPI_double_precision,            &
                     proc_s(ie), 1, MPI_COMM_WORLD,istatus,ierr)

    enddo

 100  format(a20, 10f10.5)

   END SUBROUTINE interp_force_to_elastic
!-------------------------------------------------------------------------------------
   SUBROUTINE get_elastic_marker_pos_and_vel()

    USE global_parameters
    USE flow_parameters
    USE boundary_arrays
    USE fsi_module
    USE MPI_parameters

    IMPLICIT NONE

    INTEGER            :: i,j,k,m,n,iBody,ie
    REAL(KIND=CGREAL)  :: disp_max, dvel_max
    REAL(KIND=CGREAL)  :: resDispX, resDispY, resDispZ,  &
                          resVelX,  resVelY,  resVelZ
!****************************************************


    resMax_FSIdsp = 0.0_CGREAL  ! maximum residual
    resMax_FSIv   = 0.0_CGREAL

  do ie=1, nelastic
    ! Get the node position first
    print*, 'Flow receiving from elastic body #', ie

    xdata_s(:, :) = 0.0_CGREAL
    ydata_s(:, :) = 0.0_CGREAL
    zdata_s(:, :) = 0.0_CGREAL
    call MPI_RECV(xdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    call MPI_RECV(ydata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    call MPI_RECV(zdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    ! Update the node position with a relaxation factor
       iBody = bodyInFlowID(ie)      ! get the corresponding body id in flow

       DO m=1, nPtsBodyMarker(iBody)
          i = m 

          ! right now we deal with only one elastic body
          resDispX  = xdata_s(i,1) - xBodyMarker(m,iBody)
          resDispY  = ydata_s(i,1) - yBodyMarker(m,iBody)
          resDispZ  = zdata_s(i,1) - zBodyMarker(m,iBody)
          xBodyMarker(m,iBody) = xBodyMarker(m,iBody) + relax_FSIdsp*resDispX
          yBodyMarker(m,iBody) = yBodyMarker(m,iBody) + relax_FSIdsp*resDispY
          zBodyMarker(m,iBody) = zBodyMarker(m,iBody) + relax_FSIdsp*resDispZ

          resMax_FSIdsp= max(resMax_FSIdsp, abs(resDispX))
          resMax_FSIdsp= max(resMax_FSIdsp, abs(resDispY))
          resMax_FSIdsp= max(resMax_FSIdsp, abs(resDispZ))
       ENDDO ! m

    !write(*,100) 'Get_pos: ', xBodyMarker(1:10,1)
    !write(*,100) 'Get_pos: ', yBodyMarker(1:10,1)
    !write(*,100) 'Get_pos: ', zBodyMarker(1:10,1)

    ! Get the node velocity
    call MPI_RECV(xdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    call MPI_RECV(ydata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    call MPI_RECV(zdata_s, ndata_s, MPI_DOUBLE_PRECISION, proc_s(ie), 1,  &
                  MPI_COMM_WORLD,istatus,ierr)

    ! Update the node velocity with a relaxation factor
!       iBody = bodyInFlowID(ie)      ! get the corresponding body id in flow

       DO m=1, nPtsBodyMarker(iBody)
          i = m

          resVelX  = xdata_s(i,1) - uBodyMarker(m,iBody)
          resVelY  = ydata_s(i,1) - vBodyMarker(m,iBody)
          resVelZ  = zdata_s(i,1) - wBodyMarker(m,iBody)

!if(iter_FSI==0) then
          uBodyMarker(m,iBody) = uBodyMarker(m,iBody) + relax_FSIv*resVelX
          vBodyMarker(m,iBody) = vBodyMarker(m,iBody) + relax_FSIv*resVelY
          wBodyMarker(m,iBody) = wBodyMarker(m,iBody) + relax_FSIv*resVelZ
!endif

          resMax_FSIv  = max(resMax_FSIv,   abs(resVelX ))
          resMax_FSIv  = max(resMax_FSIv,   abs(resVelY ))
          resMax_FSIv  = max(resMax_FSIv,   abs(resVelZ ))

       ENDDO ! m

   enddo
    !write(*,100) 'Get_vel: ', uBodyMarker(1:10,1)
    !write(*,100) 'Get_vel: ', vBodyMarker(1:10,1)
    !write(*,100) 'Get_vel: ', wBodyMarker(1:10,1)

 100  format(a20, 10f10.5)

   if ( mod(ntime, nmonitor) == 0 ) then

      !DO m = 1,nPtsBodyMarker(iBody)
      !   write(*,'(4F12.5)')xBodyMarker(m,iBody), yBodyMarker(m,iBody)
      !ENDDO

      ! we can compute the maxmum elastic deformation here
      
      write(*,*) ' Maximum displacement, velocity, and residual of Body #', iBody
      write(*,'(a,2E15.5)') ' Min-Max of uBodyMarker:',minval(uBodyMarker(:,iBody)),maxval(uBodyMarker(:,iBody))
      write(*,'(a,2E15.5)') ' Min-Max of vBodyMarker:',minval(vBodyMarker(:,iBody)),maxval(vBodyMarker(:,iBody))
      write(*,'(a,2E15.5)') ' Min-Max of wBodyMarker:',minval(wBodyMarker(:,iBody)),maxval(wBodyMarker(:,iBody))
      !write(*,'(a,2F15.5)') 'Min-Max of uBodyMOld:  ',minval(uBodyMarkerOld(:,iBody)),maxval(uBodyMarkerOld(:,iBody))
      !write(*,'(a,2F15.5)') 'Min-Max of vBodyMOld:  ',minval(vBodyMarkerOld(:,iBody)),maxval(vBodyMarkerOld(:,iBody))
      !write(*,'(a,2F15.5)') 'Min-Max of wBodyMOld:  ',minval(wBodyMarkerOld(:,iBody)),maxval(wBodyMarkerOld(:,iBody))
      write(*,'(a, 2I6,8(E15.5,1X))')' FSI residual:', ntime,iter_FSI,resMax_FSIdsp,resMax_FSIv,resMax_FSIp
      if(nrank .eq. proc_m) print*,'---------F-------S-------I-------- '

   endif
       
   END SUBROUTINE get_elastic_marker_pos_and_vel

!-------------------------------------------------------------------------------------
   SUBROUTINE deallocate_fsi()
     USE flow_parameters
     USE boundary_arrays
     USE fsi_module

     IMPLICIT NONE

     deallocate(bodyInFlowID)
     deallocate(elasticMarkerID)
     deallocate(xf_elem, yf_elem, zf_elem)
     deallocate(xdata_s, ydata_s, zdata_s)

   END SUBROUTINE deallocate_fsi
