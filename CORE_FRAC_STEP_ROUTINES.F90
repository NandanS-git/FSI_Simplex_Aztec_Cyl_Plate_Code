!-------------------------------------------------
! Subroutines :  face_vel() ;  correct_vel()
!-------------------------------------------------

!-------------------------------------------------------------------------------
   SUBROUTINE face_vel(u_vel,v_vel,w_vel)

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE GCM_arrays
    USE multiuse_arrays
    USE solver_arrays

    IMPLICIT NONE

    INTEGER :: i,j,k,iBody,n
    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
    REAL(KIND=CGREAL)    :: pgxe,pgxw,pgyn,pgys,pgzf,pgzb
    REAL(KIND=CGREAL)    :: ghostY, ghostN
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(IN) :: u_vel
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(IN) :: v_vel
    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1), INTENT(IN) :: w_vel
! compute face velocities

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 2,nx-1  ! start from the 2nd grid point
       face_u(i,j,k)   = (              fx(i) *u_vel(i,j,k)           &
                          + (1.0_CGREAL-fx(i))*u_vel(i-1,j,k)   )
    ENDDO
    ENDDO
    ENDDO

    DO k = 1,nz-1
    DO j = 2,ny-1  ! start from the 2nd grid point
    DO i = 1,nx-1
       face_v(i,j,k)   = (              fy(j) *v_vel(i,j,k)           &
                          + (1.0_CGREAL-fy(j))*v_vel(i,j-1,k)   )
    ENDDO
    ENDDO
    ENDDO

    DO k = 2,nz-1  ! start from the 2nd grid point
    DO j = 1,ny-1
    DO i = 1,nx-1
       face_w(i,j,k)   = (              fz(k) *w_vel(i,j,k)           &
                          + (1.0_CGREAL-fz(k))*w_vel(i,j,k-1)   )
    ENDDO
    ENDDO
    ENDDO

    !Apply the outer boundary conditions
    DO k = 1,nz-1
    DO j = 1,ny-1
       face_u(1, j,k) = bcxu(0,j,k)  
       face_u(nx,j,k) = bcxu(1,j,k)
    ENDDO
    ENDDO

    DO k = 1,nz-1
    DO i = 1,nx-1
       face_v(i,1 ,k) = bcyv(i,0,k)
       face_v(i,ny,k) = bcyv(i,1,k)
    ENDDO
    ENDDO

    DO j = 1,ny-1
    DO i = 1,nx-1
       face_w(i,j,1 ) = bczw(i,j,0)
       face_w(i,j,nz) = bczw(i,j,1)
    ENDDO
    ENDDO

   END SUBROUTINE face_vel   
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
   SUBROUTINE correct_vel()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE solver_arrays

    IMPLICIT NONE
    
    INTEGER :: i,j,k,nmax
    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
    REAL(KIND=CGREAL)    :: pgxe,pgxw,pgyn,pgys,pgzf,pgzb
    REAL(KIND=CGREAL)    :: flag, dt_fac

! correct nodal velocities
! need to account for boundaries...

!    if(advec_scheme==RUNGE_KUTTA3) then
!       dt_fac = 2.0_CGREAL * rk_bet(rk_step) * dt
!    else
       dt_fac = dt
!    endif    

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1

      pe = ( fx(i+1)*pPrime(i+1,j,k) + (1.0_CGREAL-fx(i+1))*pPrime(i,j,k)   )

      pw = ( fx(i)  *pPrime(i,j,k)   + (1.0_CGREAL-fx(i))  *pPrime(i-1,j,k) ) 

      pn = ( fy(j+1)*pPrime(i,j+1,k) + (1.0_CGREAL-fy(j+1))*pPrime(i,j,k)   ) 

      ps = ( fy(j)  *pPrime(i,j,k)   + (1.0_CGREAL-fy(j))  *pPrime(i,j-1,k) )

      pf = ( fz(k+1)*pPrime(i,j,k+1) + (1.0_CGREAL-fz(k+1))*pPrime(i,j,k)   ) 

      pb = ( fz(k)  *pPrime(i,j,k)   + (1.0_CGREAL-fz(k))  *pPrime(i,j,k-1) ) 

      pgx= (pe-pw)*dxinv(i)
      pgy= (pn-ps)*dyinv(j)
      pgz= (pf-pb)*dzinv(k)

      ! exclude the solid cells, but also update the ghost cells
      flag   = (1.0_CGREAL-REAL(iblank       (i,j,k),KIND=CGREAL))  !&
             !* (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

      u(i,j,k) = u(i,j,k) - dt_fac*pgx*flag
      v(i,j,k) = v(i,j,k) - dt_fac*pgy*flag
      w(i,j,k) = w(i,j,k) - dt_fac*pgz*flag

    ENDDO
    ENDDO
    ENDDO


   END SUBROUTINE correct_vel
!-------------------------------------------------------------------------------
   SUBROUTINE update_pressure()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays

    IMPLICIT NONE

    p = pPrime

  END SUBROUTINE update_pressure
!-------------------------------------------------------------------------------
   SUBROUTINE calc_pres_grad()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE solver_arrays

    IMPLICIT NONE
    
    INTEGER :: i,j,k,nmax
    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
    REAL(KIND=CGREAL)    :: pgxe,pgxw,pgyn,pgys,pgzf,pgzb
    REAL(KIND=CGREAL)    :: flag, dt_fac

! calculate pressure gradient
! need to account for boundaries...   

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1

      pe = ( fx(i+1)*pPrime(i+1,j,k) + (1.0_CGREAL-fx(i+1))*pPrime(i,j,k)   )

      pw = ( fx(i)  *pPrime(i,j,k)   + (1.0_CGREAL-fx(i))  *pPrime(i-1,j,k) ) 

      pn = ( fy(j+1)*pPrime(i,j+1,k) + (1.0_CGREAL-fy(j+1))*pPrime(i,j,k)   ) 

      ps = ( fy(j)  *pPrime(i,j,k)   + (1.0_CGREAL-fy(j))  *pPrime(i,j-1,k) )

      pf = ( fz(k+1)*pPrime(i,j,k+1) + (1.0_CGREAL-fz(k+1))*pPrime(i,j,k)   ) 

      pb = ( fz(k)  *pPrime(i,j,k)   + (1.0_CGREAL-fz(k))  *pPrime(i,j,k-1) ) 

      ! exclude the solid cells, but also update the ghost cells
      flag   = (1.0_CGREAL-REAL(iblank       (i,j,k),KIND=CGREAL))  !&
             !* (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

!      dpdx(i,j,k) = (pe-pw)*dxinv(i)*flag
!      dpdy(i,j,k) = (pn-ps)*dyinv(j)*flag
!      dpdz(i,j,k) = (pf-pb)*dzinv(k)*flag

    ENDDO
    ENDDO
    ENDDO


   END SUBROUTINE calc_pres_grad
!-------------------------------------------------------------------------------
   SUBROUTINE calc_pres_gradx()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE solver_arrays

    IMPLICIT NONE
    
    INTEGER :: i,j,k,nmax
    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
    REAL(KIND=CGREAL)    :: pgxe,pgxw,pgyn,pgys,pgzf,pgzb
    REAL(KIND=CGREAL)    :: flag, dt_fac

! calculate pressure gradient
! need to account for boundaries...   

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1

      pe = ( fx(i+1)*pPrime(i+1,j,k) + (1.0_CGREAL-fx(i+1))*pPrime(i,j,k)   )

      pw = ( fx(i)  *pPrime(i,j,k)   + (1.0_CGREAL-fx(i))  *pPrime(i-1,j,k) ) 

      pn = ( fy(j+1)*pPrime(i,j+1,k) + (1.0_CGREAL-fy(j+1))*pPrime(i,j,k)   ) 

      ps = ( fy(j)  *pPrime(i,j,k)   + (1.0_CGREAL-fy(j))  *pPrime(i,j-1,k) )

      pf = ( fz(k+1)*pPrime(i,j,k+1) + (1.0_CGREAL-fz(k+1))*pPrime(i,j,k)   ) 

      pb = ( fz(k)  *pPrime(i,j,k)   + (1.0_CGREAL-fz(k))  *pPrime(i,j,k-1) ) 

      ! exclude the solid cells, but also update the ghost cells
      flag   = (1.0_CGREAL-REAL(iblank       (i,j,k),KIND=CGREAL))  !&
             !* (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

      dpdx(i,j,k) = (pe-pw)*dxinv(i)*flag
!      dpdy(i,j,k) = (pn-ps)*dyinv(j)*flag
!      dpdz(i,j,k) = (pf-pb)*dzinv(k)*flag

    ENDDO
    ENDDO
    ENDDO


   END SUBROUTINE calc_pres_gradx
!-------------------------------------------------------------------------------
   SUBROUTINE calc_pres_grady()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE solver_arrays

    IMPLICIT NONE
    
    INTEGER :: i,j,k,nmax
    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
    REAL(KIND=CGREAL)    :: pgxe,pgxw,pgyn,pgys,pgzf,pgzb
    REAL(KIND=CGREAL)    :: flag, dt_fac

! calculate pressure gradient
! need to account for boundaries...   

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1

      pe = ( fx(i+1)*pPrime(i+1,j,k) + (1.0_CGREAL-fx(i+1))*pPrime(i,j,k)   )

      pw = ( fx(i)  *pPrime(i,j,k)   + (1.0_CGREAL-fx(i))  *pPrime(i-1,j,k) ) 

      pn = ( fy(j+1)*pPrime(i,j+1,k) + (1.0_CGREAL-fy(j+1))*pPrime(i,j,k)   ) 

      ps = ( fy(j)  *pPrime(i,j,k)   + (1.0_CGREAL-fy(j))  *pPrime(i,j-1,k) )

      pf = ( fz(k+1)*pPrime(i,j,k+1) + (1.0_CGREAL-fz(k+1))*pPrime(i,j,k)   ) 

      pb = ( fz(k)  *pPrime(i,j,k)   + (1.0_CGREAL-fz(k))  *pPrime(i,j,k-1) ) 

      ! exclude the solid cells, but also update the ghost cells
      flag   = (1.0_CGREAL-REAL(iblank       (i,j,k),KIND=CGREAL))  !&
             !* (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

!      dpdx(i,j,k) = (pe-pw)*dxinv(i)*flag
      dpdy(i,j,k) = (pn-ps)*dyinv(j)*flag
!      dpdz(i,j,k) = (pf-pb)*dzinv(k)*flag

    ENDDO
    ENDDO
    ENDDO


   END SUBROUTINE calc_pres_grady
!-------------------------------------------------------------------------------
   SUBROUTINE calc_pres_gradz()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE solver_arrays

    IMPLICIT NONE
    
    INTEGER :: i,j,k,nmax
    REAL(KIND=CGREAL)    :: pe,pw,pn,ps,pf,pb
    REAL(KIND=CGREAL)    :: pgx,pgy,pgz
    REAL(KIND=CGREAL)    :: pgxe,pgxw,pgyn,pgys,pgzf,pgzb
    REAL(KIND=CGREAL)    :: flag, dt_fac

! calculate pressure gradient
! need to account for boundaries...   

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1

      pe = ( fx(i+1)*pPrime(i+1,j,k) + (1.0_CGREAL-fx(i+1))*pPrime(i,j,k)   )

      pw = ( fx(i)  *pPrime(i,j,k)   + (1.0_CGREAL-fx(i))  *pPrime(i-1,j,k) ) 

      pn = ( fy(j+1)*pPrime(i,j+1,k) + (1.0_CGREAL-fy(j+1))*pPrime(i,j,k)   ) 

      ps = ( fy(j)  *pPrime(i,j,k)   + (1.0_CGREAL-fy(j))  *pPrime(i,j-1,k) )

      pf = ( fz(k+1)*pPrime(i,j,k+1) + (1.0_CGREAL-fz(k+1))*pPrime(i,j,k)   ) 

      pb = ( fz(k)  *pPrime(i,j,k)   + (1.0_CGREAL-fz(k))  *pPrime(i,j,k-1) ) 

      ! exclude the solid cells, but also update the ghost cells
      flag   = (1.0_CGREAL-REAL(iblank       (i,j,k),KIND=CGREAL))  !&
             !* (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

!      dpdx(i,j,k) = (pe-pw)*dxinv(i)*flag
!      dpdy(i,j,k) = (pn-ps)*dyinv(j)*flag
      dpdz(i,j,k) = (pf-pb)*dzinv(k)*flag

    ENDDO
    ENDDO
    ENDDO


   END SUBROUTINE calc_pres_gradz
