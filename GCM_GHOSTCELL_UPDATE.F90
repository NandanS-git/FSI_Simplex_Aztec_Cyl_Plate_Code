!------------------------------------------------------------------------------
   SUBROUTINE GCM_GhostCell_Velocity(iOpt, u_vel,v_vel,w_vel) 
!
!  update u*, v* and w* values for ghost cell
!
!
!  Ghost cell velocity satisfies the following equations
!
!  Integral [ DEL.(u*) dv ] =- Uo.nDS  with coeff of "dead" faces = 0
!
! [                                                               ]
! [ U  +  (imagePointWeight) U   =   U  * (bodyInterceptWeight)   ] . tau
! [  gp                       ip      b                           ]   ---
!
! and
!        (          ) 
!   U  = (coeffGCMD ) U
!    ip  (         i)  i


    USE global_parameters
    USE flow_parameters
    USE boundary_arrays
    USE flow_arrays
    USE grid_arrays
    USE GCM_arrays
    USE multiuse_arrays
    use mpi_parameters
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: iOpt   ! iOpt = 1, update the dead cell only
                                  ! iOpt = 2, update both dead and hybrid cells
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(INOUT) :: u_vel
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(INOUT) :: v_vel
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(INOUT) :: w_vel

    INTEGER           :: iBody, iRow, n, iterGC
    INTEGER           :: i,j,k,ii,jj,kk
    REAL(KIND=CGREAL) :: resVel,resVelMax,uPrev,vPrev,wPrev
    REAL(KIND=CGREAL) :: uIP,vIP,wIP
    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bmy,bpy,bcy,bmz,bcz,bpz
    REAL(KIND=CGREAL) :: uG,vG,wG,flag,uTemp,vTemp,wTemp
    REAL(KIND=CGREAL) :: rhsu, rhsv, rhsw

! Iterate to correct interdependent ghost points

    ! Initialize values
    iterGC    = 0
    resVelMax = 1.0E10_CGREAL

    bodyInterceptWeight = probeLengthNormalizedD / (probeLengthNormalizedD-1.0_CGREAL)
    imagePointWeight    = 1.0_CGREAL/(probeLengthNormalizedD-1.0_CGREAL)

    DO WHILE ((iterGC .LT. itermax_gc) .AND. (resVelMax .GT. restol_gcv))

       resVelMax = 0.0_CGREAL

       !--------------------
       ! update the dead cells
       !--------------------
       DO n = 1, nDead

          i=iDead(n)
          j=jDead(n)
          k=kDead(n)

          uIP = 0.0_CGREAL
          vIP = 0.0_CGREAL
          wIP = 0.0_CGREAL

          DO iRow = 1, iRowMax

             ii = iDeadCellIndex(n) + incI(iRow)
             jj = jDeadCellIndex(n) + incJ(iRow)
             kk = kDeadCellIndex(n) + incK(iRow)


             IF ( ii /= i .OR. jj /= j .OR. kk /= k) THEN
                uIP = uIP + coeffGCMDeadD(iRow,n)* u_vel(ii,jj,kk)
                vIP = vIP + coeffGCMDeadD(iRow,n)* v_vel(ii,jj,kk)
                wIP = wIP + coeffGCMDeadD(iRow,n)* w_vel(ii,jj,kk)
             ELSE
                uIP = uIP + coeffGCMDeadD(iRow,n)* uBodyInterceptDead(n)
                vIP = vIP + coeffGCMDeadD(iRow,n)* vBodyInterceptDead(n)
                wIP = wIP + coeffGCMDeadD(iRow,n)* wBodyInterceptDead(n)
             ENDIF ! ii

          ENDDO ! iRow

          uPrev = u_vel(i,j,k)
          vPrev = v_vel(i,j,k)
          wPrev = w_vel(i,j,k)

          u_vel(i,j,k) =  uBodyInterceptDead(n)*bodyInterceptWeight - uIP*imagePointWeight
          v_vel(i,j,k) =  vBodyInterceptDead(n)*bodyInterceptWeight - vIP*imagePointWeight
          w_vel(i,j,k) =  wBodyInterceptDead(n)*bodyInterceptWeight - wIP*imagePointWeight

          ! Compute residual
          resVel = ABS( u_vel(i,j,k)-uPrev ) + ABS( v_vel(i,j,k)-vPrev )  &
                 + ABS( w_vel(i,j,k)-wPrev )

          IF (resVel > resVelMax ) resVelMax = resVel

       ENDDO ! n

       if(iOpt == 1) goto 100   ! skip the hybrid node update

       !--------------------
       ! update the ghost cells
       !--------------------
       DO n = 1, nGhost

          i=iGhost(n)
          j=jGhost(n)
          k=kGhost(n)

          uG = 0.0_CGREAL
          vG = 0.0_CGREAL
          wG = 0.0_CGREAL

          DO iRow = 1, iRowMax

             ii = iCellIndex(n) + incI(iRow)
             jj = jCellIndex(n) + incJ(iRow)
             kk = kCellIndex(n) + incK(iRow)

             IF ( ii /= i .OR. jj /= j .OR. kk /= k) THEN
                uG = uG + coeffGCMD(iRow,n)* u(ii,jj,kk)
                vG = vG + coeffGCMD(iRow,n)* v(ii,jj,kk)
                wG = wG + coeffGCMD(iRow,n)* w(ii,jj,kk)
             ELSE
                uG = uG + coeffGCMD(iRow,n)* uBodyIntercept(n)
                vG = vG + coeffGCMD(iRow,n)* vBodyIntercept(n)
                wG = wG + coeffGCMD(iRow,n)* wBodyIntercept(n)
             ENDIF ! ii

          ENDDO ! iRow

          uPrev = u(i,j,k)
          vPrev = v(i,j,k)
          wPrev = w(i,j,k)

          !-------------------
          ! Use a hybrid formulation to update ghost-node.
          ! This is done during time-stepping of the NS equation.
          !-------------------
          flag  = alphaGhost(n)

          if(mix_GC_form == 1) then    
             bcx = ghostNScoeff(1,n)
             bmx = ghostNScoeff(2,n)
             bpx = ghostNScoeff(3,n)
             bmy = ghostNScoeff(4,n)
             bpy = ghostNScoeff(5,n)
             bmz = ghostNScoeff(6,n)
             bpz = ghostNScoeff(7,n)

             rhsu= ghostNScoeff(8 ,n)
             rhsv= ghostNScoeff(9 ,n)
             rhsw= ghostNScoeff(10,n)

             uTemp = (rhsu - bmx*u(i-1,j,k) - bpx*u(i+1,j,k)  &
                           - bmy*u(i,j-1,k) - bpy*u(i,j+1,k)  &
                           - bmz*u(i,j,k-1) - bpz*u(i,j,k+1) ) / bcx

             vTemp = (rhsv - bmx*v(i-1,j,k) - bpx*v(i+1,j,k)    &
                           - bmy*v(i,j-1,k) - bpy*v(i,j+1,k)    & 
                           - bmz*v(i,j,k-1) - bpz*v(i,j,k+1) ) / bcx

             wTemp = (rhsw - bmx*w(i-1,j,k) - bpx*w(i+1,j,k)    &
                           - bmy*w(i,j-1,k) - bpy*w(i,j+1,k)    & 
                           - bmz*w(i,j,k-1) - bpz*w(i,j,k+1) ) / bcx

          else  ! mix_GC_form
             ! otherwise, use the interpolation value
             uTemp = uG
             vTemp = vG
             wTemp = wG
          endif ! mix_GC_form

          u(i,j,k) = (1.0_CGREAL-flag)*uG + flag*uTemp
          v(i,j,k) = (1.0_CGREAL-flag)*vG + flag*vTemp
          w(i,j,k) = (1.0_CGREAL-flag)*wG + flag*wTemp
          !write(*,'(I5,8F12.5)') n, uG, uTemp, u(i,j,k), flag

          ! Compute residual
          resVel = ABS( u(i,j,k)-uPrev ) + ABS( v(i,j,k)-vPrev )  &
                 + ABS( w(i,j,k)-wPrev )

          IF (resVel > resVelMax ) resVelMax = resVel

       ENDDO ! n

100    continue

       iterGC = iterGC + 1

       !IF ( MOD(ntime,nmonitor) == 0 ) &
       !     PRINT*,' Ghostcell Velocity Convergence: ',iterGC,resVelMax

    ENDDO ! iterGC

    IF ( iterGC .EQ. itermax_gc .AND. resVelMax .GT. restol_gcv ) THEN
       PRINT*,'GCM_vel_set_bc_internal for iBody :', iBody
       PRINT*,'   GhostCell u* did not converge in ',itermax_gc,' iterations'
       PRINT*,'   Final residual = ',resVelMax
      if(nrank==proc_m) then
       call write_dump()
       STOP
      endif
    ENDIF

   END SUBROUTINE  GCM_GhostCell_Velocity
!----------------------------------------------------------------------
  SUBROUTINE GCM_ghostcell_pressure2(pres,r)

!----------------------------------------------------------------------
! Compute Ghost point values at internal boundary for the velocity field
!----------------------------------------------------------------------
!
!     
!   P  =   P   
!    gp     ip 
!
!
! and
!        (          ) 
!   P  = (coeffGCMN ) P
!    ip  (         i)  i


    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE GCM_arrays
 
    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(INOUT) :: pres
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(IN   ) :: r

    INTEGER :: iBody,iRow,n
    INTEGER :: iG,ii,ind,jG,jj,kG,kk,iterGC
    
    REAL(KIND=CGREAL) :: pIP, resPres, resPresMax, pPrev, dpdn

    REAL(KIND=CGREAL) :: dpdxE, dpdxW, dpdyN, dpdyS, dpdzF, dpdzB
    REAL(KIND=CGREAL) :: coeffG, pG, pG2, flag
!*****************************************************************************************


! Loop over all immersed bodies

    iterGC    = 0
    resPresMax = 1.0E10_CGREAL

    ! Iterate to correct interdependent ghost points
    DO WHILE ((iterGC .LT. itermax_gc) .AND. (resPresMax .GT. restol_gcp))

       resPresMax = 0.0_CGREAL

       !--------------
       !Update dead cells
       !--------------
       DO n = 1,nDead

          iG = iDead(n)
          jG = jDead(n)
          kG = kDead(n)

          ! Save previous values
          pPrev = pres(iG,jG,kG)

          ! Initialize values
          pIP = 0.0_CGREAL

          if(is_PBC_homogeneous == 1) then
             dpdn = 0.0_CGREAL
          else
             dpdn = dpdnInterceptDead(n)
          endif

          ! Compute velocity field at Image points
          DO iRow = 1, iRowMax
             ii = iDeadCellIndex(n) + incI(iRow) 
             jj = jDeadCellIndex(n) + incJ(iRow)
             kk = kDeadCellIndex(n) + incK(iRow)

             IF ( ii == iG .AND. jj == jG .AND. kk == kG ) THEN
                pIP = pIP + coeffGCMDeadN(iRow,n)*dpdn
             ELSE
                pIP = pIP + coeffGCMDeadN(iRow,n)* pres(ii,jj,kk)
             ENDIF ! ii          
          ENDDO ! iRow

          pres(iG,jG,kG) = pIP + dpdn * probeLengthDead(n)

          ! Compute residual
          resPres = ABS( pres(iG,jG,kG) - pPrev )
          IF (resPres > resPresMax ) resPresMax = resPres
       ENDDO ! n 

       !------------------
       !update ghost cells
       !------------------
       DO n = 1,nGhost

          iG = iGhost(n)
          jG = jGhost(n)
          kG = kGhost(n)

          ! Save previous values
          pPrev = pres(iG,jG,kG)

          ! Initialize values
          pG = 0.0_CGREAL

          if(is_PBC_homogeneous == 1) then
             dpdn = 0.0_CGREAL
          else
             dpdn = dpdnBodyIntercept(n)
          endif

          ! Compute velocity field at Image points
          DO iRow = 1, iRowMax
             ii = iCellIndex(n) + incI(iRow) 
             jj = jCellIndex(n) + incJ(iRow)
             kk = kCellIndex(n) + incK(iRow)

             IF ( ii == iG .AND. jj == jG .AND. kk == kG ) THEN
                pG = pG + coeffGCMN(iRow,n)*dpdn
             ELSE
                pG = pG + coeffGCMN(iRow,n)* pres(ii,jj,kk)
             ENDIF ! ii          
          ENDDO ! iRow

          !-------------------
          ! Use a hybrid formulation to update ghost-node
          ! 1<= rk_step <=3 to make sure that this is done during
          ! time-stepping of the NS equation.
          !-------------------



             pres(iG,jG,kG) = pG          ! use the interpolation only
             res_laplacian(n) = 0.0_CGREAL


          ! Compute residual
          resPres = ABS( pres(iG,jG,kG) - pPrev )
          IF (resPres > resPresMax ) resPresMax = resPres
       ENDDO ! n    

       iterGC = iterGC + 1

       ! IF (MOD(ntime,nmonitor) == 0)  &
       !    PRINT*,'GhostCell pressure convergence : ',iterGC,resPresMax

    ENDDO ! iterGC

    IF ( iterGC .EQ. itermax_gc .AND. resPresMax .GT. restol_gcp ) THEN
       PRINT*,'GhostCell Pressure did not converge in ',itermax_gc,' iterations'
       PRINT*,'Final residual = ',resPresMax
    ENDIF
    
  END SUBROUTINE GCM_ghostcell_pressure2
!----------------------------------------------------------------------

  SUBROUTINE GCM_ghostcell_pressure(pres,r)

!----------------------------------------------------------------------
! Compute Ghost point values at internal boundary for the velocity field
!----------------------------------------------------------------------
!
!     
!   P  =   P   
!    gp     ip 
!
!
! and
!        (          ) 
!   P  = (coeffGCMN ) P
!    ip  (         i)  i


    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE GCM_arrays
 
    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(INOUT) :: pres
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(IN   ) :: r

    INTEGER :: iBody,iRow,n
    INTEGER :: iG,ii,ind,jG,jj,kG,kk,iterGC
    
    REAL(KIND=CGREAL) :: pIP, resPres, resPresMax, pPrev, dpdn

    REAL(KIND=CGREAL) :: dpdxE, dpdxW, dpdyN, dpdyS, dpdzF, dpdzB
    REAL(KIND=CGREAL) :: coeffG, pG, pG2, flag
!*****************************************************************************************


! Loop over all immersed bodies

    iterGC    = 0
    resPresMax = 1.0E10_CGREAL

    ! Iterate to correct interdependent ghost points
    DO WHILE ((iterGC .LT. itermax_gc) .AND. (resPresMax .GT. restol_gcp))

       resPresMax = 0.0_CGREAL

       !--------------
       !Update dead cells
       !--------------
       DO n = 1,nDead

          iG = iDead(n)
          jG = jDead(n)
          kG = kDead(n)

          ! Save previous values
          pPrev = pres(iG,jG,kG)

          ! Initialize values
          pIP = 0.0_CGREAL

          if(is_PBC_homogeneous == 1) then
             dpdn = 0.0_CGREAL
          else
             dpdn = dpdnInterceptDead(n)
          endif

          ! Compute velocity field at Image points
          DO iRow = 1, iRowMax
             ii = iDeadCellIndex(n) + incI(iRow) 
             jj = jDeadCellIndex(n) + incJ(iRow)
             kk = kDeadCellIndex(n) + incK(iRow)

             IF ( ii == iG .AND. jj == jG .AND. kk == kG ) THEN
                pIP = pIP + coeffGCMDeadN(iRow,n)*dpdn
             ELSE
                pIP = pIP + coeffGCMDeadN(iRow,n)* pres(ii,jj,kk)
             ENDIF ! ii          
          ENDDO ! iRow

          pres(iG,jG,kG) = pIP + dpdn * probeLengthDead(n)

          ! Compute residual
          resPres = ABS( pres(iG,jG,kG) - pPrev )
          IF (resPres > resPresMax ) resPresMax = resPres
       ENDDO ! n 

       !------------------
       !update ghost cells
       !------------------
       DO n = 1,nGhost

          iG = iGhost(n)
          jG = jGhost(n)
          kG = kGhost(n)

          ! Save previous values
          pPrev = pres(iG,jG,kG)

          ! Initialize values
          pG = 0.0_CGREAL

          if(is_PBC_homogeneous == 1) then
             dpdn = 0.0_CGREAL
          else
             dpdn = dpdnBodyIntercept(n)
          endif

          ! Compute velocity field at Image points
          DO iRow = 1, iRowMax
             ii = iCellIndex(n) + incI(iRow) 
             jj = jCellIndex(n) + incJ(iRow)
             kk = kCellIndex(n) + incK(iRow)

             IF ( ii == iG .AND. jj == jG .AND. kk == kG ) THEN
                pG = pG + coeffGCMN(iRow,n)*dpdn
             ELSE
                pG = pG + coeffGCMN(iRow,n)* pres(ii,jj,kk)
             ENDIF ! ii          
          ENDDO ! iRow

          !-------------------
          ! Use a hybrid formulation to update ghost-node.
          ! This is done during time-stepping of the NS equation.
          !-------------------

          if(mix_GC_form == 1) then  

            dpdxW = (pres(iG,jG,kG) - pres(iG-1,jG,kG)) * dxcinv(iG)
            dpdxE = (pres(iG+1,jG,kG) - pres(iG,jG,kG)) * dxcinv(iG+1)
            dpdyS = (pres(iG,jG,kG) - pres(iG,jG-1,kG)) * dycinv(jG)
            dpdyN = (pres(iG,jG+1,kG) - pres(iG,jG,kG)) * dycinv(jG+1) 

            dpdzB = (pres(iG,jG,kG) - pres(iG,jG,kG-1)) * dzcinv(kG)
            dpdzF = (pres(iG,jG,kG+1) - pres(iG,jG,kG)) * dzcinv(kG+1)

            flag  = alphaGhost(n)

            coeffG = -(dxcinv(iG) + dxcinv(iG+1)) * dxinv(iG)   &
                     -(dycinv(jG) + dycinv(jG+1)) * dyinv(jG)   &
                     -(dzcinv(kG) + dzcinv(kG+1)) * dzinv(kG)

            resPres =  (dpdxE - dpdxW) * dxinv(iG)     &
                    +  (dpdyN - dpdyS) * dyinv(jG)     &
                    +  (dpdzF - dpdzB) * dzinv(kG) - r(iG,jG,kG)

            pG2     = pres(iG,jG,kG) + resPres / (-coeffG)
             
            pres(iG,jG,kG) = (1.0_CGREAL - flag)*pG + flag*pG2

            ! residual of the Poisson equation at the ghost node
            res_laplacian(n) = (-coeffG)*(pG2 - pG)*(1.0_CGREAL  - flag)

          ELSE

             pres(iG,jG,kG) = pG          ! use the interpolation only
             res_laplacian(n) = 0.0_CGREAL
          ENDIF
          !write(*,'(I5,8F12.5)') n, pG, pG2, pres(iG,jG,kG), flag

          ! Compute residual
          resPres = ABS( pres(iG,jG,kG) - pPrev )
          IF (resPres > resPresMax ) resPresMax = resPres
       ENDDO ! n    

       iterGC = iterGC + 1

       ! IF (MOD(ntime,nmonitor) == 0)  &
       !    PRINT*,'GhostCell pressure convergence : ',iterGC,resPresMax

    ENDDO ! iterGC

    IF ( iterGC .EQ. itermax_gc .AND. resPresMax .GT. restol_gcp ) THEN
       PRINT*,'GhostCell Pressure did not converge in ',itermax_gc,' iterations'
       PRINT*,'Final residual = ',resPresMax
    ENDIF
    
  END SUBROUTINE GCM_ghostcell_pressure
!----------------------------------------------------------------------

  SUBROUTINE correct_ghost_massflux(massflux)

    USE global_parameters
    USE flow_parameters
    USE boundary_arrays
    USE flow_arrays
    USE grid_arrays
    USE GCM_arrays
    USE multiuse_arrays

    IMPLICIT NONE

    REAL(KIND=CGREAL), INTENT(INOUT) :: massflux

!... Local variables

    INTEGER           :: i,j,k, n
    REAL(KIND=CGREAL) :: flag
!****************************************************************

    DO n = 1, nGhost

       i=iGhost(n)
       j=jGhost(n)
       k=kGhost(n)

       flag  = alphaGhost(n)
       flag  = cos(PI/2.0d0*(1.0d0 - flag))

       massflux = massflux +  flag *                                  &
                  ( (-face_u(i,j,k) + face_u(i+1,j,k))*dy(j)*dz(k) +  &
                    (-face_v(i,j,k) + face_v(i,j+1,k))*dx(i)*dz(k) +  &
                    (-face_w(i,j,k) + face_w(i,j,k+1))*dx(i)*dy(j)    &
                  )

       div(i,j,k)    = (dtinv)*                                       &
                      ( ( face_u(i+1,j,k) - face_u(i,j,k) )*dxinv(i)  &
                       +( face_v(i,j+1,k) - face_v(i,j,k) )*dyinv(j)  &
                       +( face_w(i,j,k+1) - face_w(i,j,k) )*dzinv(k)  )

       div(i,j,k)    = div(i,j,k)*flag

    ENDDO

  END SUBROUTINE correct_ghost_massflux
!-------------------------------------------------------------------------------    
  SUBROUTINE correct_ghostcell_velocity(pVar)
!--------------------------------------------
! This subroutine uses the interpolated pressure gradient
! to correct the velocity at the ghost nodes.
!--------------------------------------------

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE GCM_arrays

    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1),  INTENT (IN) :: pVar

    INTEGER :: n,iBody
    INTEGER :: info
    INTEGER :: i,j,k

    REAL(KIND=CGREAL) :: dt_fac, flag

    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
!************************************************************

    if(advec_scheme==RUNGE_KUTTA3) then
       dt_fac = 2.0_CGREAL * rk_bet(rk_step) * dt
    else
       dt_fac = dt
    endif    

    !do n = 1,nDead
    !   iG = iDead(n)
    !   jG = jDead(n)
    !   write(*,'(I5,4F12.7)') n,pVar(iG,jG),u(iG,jG),v(iG,jG)
    !enddo

    DO n = 1, nGhost

       i = iGhost(n) 
       j = jGhost(n)
       k = kGhost(n)
       
       if(mix_GC_form == 1) then
          flag  = alphaGhost(n)
       else
          flag  = 0.0_CGREAL  ! do not update the hybrid "ghost" nodes
       endif
       !flag  = 1.0_CGREAL

       pe = ( fx(i+1)*pVar(i+1,j,k) + (1.0_CGREAL-fx(i+1))*pVar(i,j,k)   )
       pw = ( fx(i)  *pVar(i,j,k)   + (1.0_CGREAL-fx(i))  *pVar(i-1,j,k) ) 

       pn = ( fy(j+1)*pVar(i,j+1,k) + (1.0_CGREAL-fy(j+1))*pVar(i,j,k)   ) 
       ps = ( fy(j)  *pVar(i,j,k)   + (1.0_CGREAL-fy(j))  *pVar(i,j-1,k) )

       pf = ( fz(k+1)*pVar(i,j,k+1) + (1.0_CGREAL-fz(k+1))*pVar(i,j,k)   ) 
       pb = ( fz(k)  *pVar(i,j,k)   + (1.0_CGREAL-fz(k))  *pVar(i,j,k-1) ) 

       pgx= (pe-pw)*dxinv(i)
       pgy= (pn-ps)*dyinv(j)
       pgz= (pf-pb)*dzinv(k)

       u(i,j,k) = u(i,j,k) - dt_fac*pgx*flag
       v(i,j,k) = v(i,j,k) - dt_fac*pgy*flag
       w(i,j,k) = w(i,j,k) - dt_fac*pgz*flag

       !write(*,'(I5,8F12.5)')n,pvar(iG,jG),u(iG,jG),v(iG,jG),pgx,pgy

    ENDDO

    END SUBROUTINE correct_ghostcell_velocity

! compute mass flux at all boundaries and adjust outflow BC so as to satisfy
! global mass conservation.

   SUBROUTINE GCM_enforce_p_compatibility(pres)

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE GCM_arrays

    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(IN) :: pres

    INTEGER             :: i,j,k,n
    REAL(KIND=CGREAL)   :: pgradflux,correction_pgrad,flag
    REAL(KIND=CGREAL)   :: pgxw,pgxe,pgys,pgyn,pgzb,pgzf


    IF (pbcx1 == PBC_DIRICHLET .OR. pbcx2 == PBC_DIRICHLET .OR.  & 
        pbcy1 == PBC_DIRICHLET .OR. pbcy2 == PBC_DIRICHLET .OR.  & 
        pbcz1 == PBC_DIRICHLET .OR. pbcz2 == PBC_DIRICHLET ) THEN    
       ! If pressure Dirichlet condition present, then there is no need to
       ! enforce the compatibility condition.
       goto 1000                        ! Do nothing
    END IF

    pgradflux = 0.0_CGREAL

    ! add pressure gradient to face velocities
    DO j = 1,ny-1
    DO i = 1,nx-1
    DO k = 1,nz-1
      pgxw     = (pres(i,j,k)  -pres(i-1,j,k))*dxcinv(i)
      pgxe     = (pres(i+1,j,k)-pres(i,j,k)  )*dxcinv(i+1)

      pgys     = (pres(i,j,k)  -pres(i,j-1,k))*dycinv(j)
      pgyn     = (pres(i,j+1,k)-pres(i,j,k)  )*dycinv(j+1)

      pgzb     = (pres(i,j,k)  -pres(i,j,k-1))*dzcinv(k)
      pgzf     = (pres(i,j,k+1)-pres(i,j,k)  )*dzcinv(k+1)


      flag     = (1.0_CGREAL-REAL(iblank(i,j,k),       KIND=CGREAL))   &
               * (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

      !if(i==1)    pgxw = pgradx1(j,k)
      !if(i==nx-1) pgxe = pgradx2(j,k)
      !if(j==1)    pgys = pgrady1(i,k)
      !if(j==ny-1) pgyn = pgrady2(i,k)
      !if(k==1)    pgzb = pgradz1(i,j)
      !if(k==nz-1) pgzf = pgradz2(i,j)
      
      pgradflux= pgradflux +  flag *                                 &
                 ( (-pgxw + pgxe)*dy(j)*dz(k) + (-pgys + pgyn)*dx(i)*dz(k) + &
                   (-pgzb + pgzf)*dx(i)*dy(j)      ) 
    ENDDO
    ENDDO
    ENDDO

    IF(mix_GC_form == 1) then
      DO n = 1,nGhost

        i = iGhost(n)
        j = jGhost(n)
        k = kGhost(n)

        pgxw = (pres(i,j,k)  -pres(i-1,j,k))*dxcinv(i)
        pgxe = (pres(i+1,j,k)-pres(i,j,k)  )*dxcinv(i+1)
        
        pgys = (pres(i,j,k)  -pres(i,j-1,k))*dycinv(j)
        pgyn = (pres(i,j+1,k)-pres(i,j,k)  )*dycinv(j+1)

        pgzb = (pres(i,j,k)  -pres(i,j,k-1))*dzcinv(k)
        pgzf = (pres(i,j,k+1)-pres(i,j,k)  )*dzcinv(k+1)

        pgradflux= pgradflux +                                                 &
                   ( (-pgxw + pgxe)*dy(j)*dz(k) + (-pgys + pgyn)*dx(i)*dz(k) + &
                     (-pgzb + pgzf)*dx(i)*dy(j)                                &
                   ) - res_laplacian(n)*dx(i)*dy(j)*dz(k)
      ENDDO
    ENDIF

! adjust BC at outflow to satisfy global mass conservation
       correction_pgrad =-pgradflux/outflow_area  

!      IF ( MOD(ntime,nmonitor) == 0 ) THEN
!        PRINT*,' SET_BC:pgrad flux       = ',pgradflux
!        PRINT*,' SET_BC:outflow_area     = ',outflow_area
!        PRINT*,' SET_BC:correction_pgrad = ',correction_pgrad
!      END IF ! ntime
       Do k=0,nz
       DO j=0,ny
         IF (bcx1 == BC_TYPE_ZERO_GRADIENT) pgradx1(j,k) = pgradx1(j,k) - correction_pgrad
         IF (bcx2 == BC_TYPE_ZERO_GRADIENT) pgradx2(j,k) = pgradx2(j,k) + correction_pgrad
       ENDDO ! j
       ENDDO 
       DO i=0,nx
       DO k=0,nz
         IF (bcy1 == BC_TYPE_ZERO_GRADIENT) pgrady1(i,k) = pgrady1(i,k) - correction_pgrad 
         IF (bcy2 == BC_TYPE_ZERO_GRADIENT) pgrady2(i,k) = pgrady2(i,k) + correction_pgrad 
       ENDDO ! i
       ENDDO
       DO i=0,nx
       DO j=0,ny
         IF (bcz1 == BC_TYPE_ZERO_GRADIENT) pgradz1(i,j) = pgradz1(i,j) - correction_pgrad 
         IF (bcz2 == BC_TYPE_ZERO_GRADIENT) pgradz2(i,j) = pgradz2(i,j) + correction_pgrad 
       ENDDO ! i
       ENDDO

1000  continue 

   END SUBROUTINE GCM_enforce_p_compatibility
!-------------------------------------------------------------------------
