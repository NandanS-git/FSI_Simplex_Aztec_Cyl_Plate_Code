! Move body markers and centroids and set new velocity of marker points and centroid 

  SUBROUTINE move_boundary()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USE flow_arrays
    Use usr_module 
    USE fsi_module  
    use mpi_parameters
    IMPLICIT NONE

    INTEGER           :: ie,ndata,i,n,ifortCent,iBody,iFort,m,j

    ! Update body velocity
    ! Update body velocity

    if(nrank .eq. proc_m) then

       ! Update body velocity
       DO iBody=1,nBody
          SELECT CASE (boundary_motion_type(iBody))
          CASE (PRESCRIBED_RIGID)
             CALL forced_motion(iBody)
             CALL compute_marker_vel(iBody)
             CALL compute_marker_poisition(iBody)
          CASE (INDUCED_RIGID)
             CALL induced_rigid_motion(iBody)

          CASE (PRESCRIBED_ARBITRARY)
             CALL user_marker_vel(iBody)
             CALL compute_marker_poisition(iBody)

!         CASE (PRESCRIBED_RIGID_HEAVING)       ! Added by Fangbao
!            CALL forced_motion_heaving(iBody)
          END SELECT
       ENDDO

       if (elastic_present .eq. 1) then
        CALL get_elastic_marker_pos_and_vel()        
       endif

       !/////////// Added by Fangbao for the symmetric vocal folds
       DO i=1,nPtsBodyMarker(2)
          uBodyMarker(i,2) =  uBodyMarker(i,1)
          vBodyMarker(i,2) =  vBodyMarker(i,1)
          wBodyMarker(i,2) = -wBodyMarker(i,1)

          xBodyMarker(i,2) =  xBodyMarker(i,1)
          yBodyMarker(i,2) =  yBodyMarker(i,1)
          zBodyMarker(i,2) = -zBodyMarker(i,1)
       ENDDO
       !///////////


    if (elastic_present .eq. 1) then
       is_fsi_cvg    = 0   ! set to zero first

       if ((iter_FSI > 0 .and. resMax_FSIdsp <= restol_FSIdsp .and. resMax_FSIv <= restol_FSIv .and. resMax_FSIp <= restol_FSIp  )   &
           .or. iter_FSI >= itermax_FSI)  &
          is_fsi_cvg = 1

       !send the convergence info to the solid solver
       do ie=1,nElastic
       call MPI_SEND(is_fsi_cvg, 1, MPI_INTEGER,            &
                     proc_s(ie), 1, MPI_COMM_WORLD,istatus,ierr)
       enddo
    else

       is_fsi_cvg    = 1       ! for non-FSI, this is set to 1, so that the FSI
                               ! loop is executed only once.
    endif  ! end elastic_present

  endif  ! proc_m

    ! broadcast the boundary location and velocity
    ndata = nPtsMax*nBody

    call MPI_BCAST(xBodyMarker, ndata, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(yBodyMarker, ndata, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(zBodyMarker, ndata, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)

    call MPI_BCAST(uBodyMarker, ndata, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(vBodyMarker, ndata, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(wBodyMarker, ndata, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)

    ! Broadcast the residule.  This is important.  Otherwise the processes won't
    ! terminate the FSI loop simultaneously!  --Haoxiang
    call MPI_BCAST(resMax_FSIdsp, 1, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(resMax_FSIv  , 1, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(resMax_FSIp  , 1, MPI_DOUBLE_PRECISION,proc_m,flow_comm, ierr)
    call MPI_BCAST(is_fsi_cvg   , 1, MPI_INTEGER ,        proc_m,flow_comm, ierr)


    CALL calculate_arclength_norm_ds()

    if(ntime > 1) then
      ! dp/dn = -D u_n/Dt

      DO n=1,nBody
      DO i=1,nPtsBodyMarker(n)
        dpdnBodyMarker(i,n) = (uBodyMarker(i,n) - uBodyMarkerOld(i,n))/dt*xNormBodyMarker(i,n)  &
                            + (vBodyMarker(i,n) - vBodyMarkerOld(i,n))/dt*yNormBodyMarker(i,n)  &
                            + (wBodyMarker(i,n) - wBodyMarkerOld(i,n))/dt*zNormBodyMarker(i,n)

        dpdnBodyMarker(i,n) = -dpdnBodyMarker(i,n)
        !write(*,'(I6,3F12.5)')i, xNormBodyMarker(i,n), yNormBodyMarker(i,n), dpdnBodyMarker(i,n)
      ENDDO ! i
      ENDDO ! n
    else
      dpdnBodyMarker = 0.0_CGREAL
    endif

 !   if(elastic_present==1 .and. iter_FSI>0 .and. is_fsi_cvg==0 ) then  !reset the velocity 
 !      u = uOld
 !      v = vOld
 !      w = wOld
 !   endif

  END SUBROUTINE move_boundary
!
!---------------------------------------------------------------------------
!---------------------------------------------------------------                                                      
! integrate the marker point velocity to obtain the                                                                   
! marker point position                                                                                               

  SUBROUTINE compute_marker_poisition(iBody)

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays

    IMPLICIT NONE

!                                                                                                                     
!      n+1     n                                                                                                      
!    x    -  x                                                                                                        
!    - i     - i        n+1                                                                                           
!   ------------   =  v                                                                                               
!         dt          - i                                                                                             

!...Update location of boundary points                                                                                
!...Update centroid location                                                                                          

    INTEGER,INTENT (IN) :: iBody
    INTEGER             :: i,n

    n = iBody

    DO i=1,nPtsBodyMarker(n)
       xBodyMarker(i,n) = xBodyMarker(i,n) + dt*uBodyMarker(i,n)
       yBodyMarker(i,n) = yBodyMarker(i,n) + dt*vBodyMarker(i,n)
       zBodyMarker(i,n) = zBodyMarker(i,n) + dt*wBodyMarker(i,n)
    ENDDO ! i                                                                                                         

    xcent(n) = xcent(n) + dt*vxcent(n)
    ycent(n) = ycent(n) + dt*vycent(n)
    zcent(n) = zcent(n) + dt*vzcent(n)

  END SUBROUTINE compute_marker_poisition
!---------------------------------------------------------------------------                                          


  SUBROUTINE save_lastStep()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USE flow_arrays
    Use usr_module
    USE fsi_module
    use mpi_parameters
    IMPLICIT NONE

    angvx_old(1:nbody) = angvx(1:nbody)
    angvy_old(1:nbody) = angvy(1:nbody)
    angvz_old(1:nbody) = angvz(1:nbody)

    uBodyMarkerOld1 = uBodyMarkerOld  ! Fangbao Tian
    vBodyMarkerOld1 = vBodyMarkerOld  !
    wBodyMarkerOld1 = wBodyMarkerOld  !

    uBodyMarkerOld = uBodyMarker  !
    vBodyMarkerOld = vBodyMarker  !
    wBodyMarkerOld = wBodyMarker  !

    xMarkerForceOld1=xMarkerForceOld ! Fangbao Tian
    yMarkerForceOld1=yMarkerForceOld
    zMarkerForceOld1=zMarkerForceOld

    xMarkerForceOld=xMarkerForce ! Fangbao Tian
    yMarkerForceOld=yMarkerForce
    zMarkerForceOld=zMarkerForce

    uOld = u
    vOld = v
    wOld = w

  end




