!-------------------------------------------------
!  SUBROUTINE solve_ad()
!  SUBROUTINE itsolv_ad(var,r)
!  SUBROUTINE itsolv_ad_x(var,r)
!  SUBROUTINE itsolv_ad_y(var,r)
!  SUBROUTINE calc_residual_ad(var,r,resm)
!-------------------------------------------------

!-------------------------------------------------
!-------------------------------------------------
   SUBROUTINE solve_ad()

    USE global_parameters
    USE flow_parameters
    USE flow_parameters
    USE flow_arrays
    USE multiuse_arrays
    use boundary_arrays
    USE AZ_parameters
    USE MPI_parameters
    IMPLICIT NONE

!... Local Variables

    INTEGER           :: iter,i,j,k,loc(3),locu(3),locv(3),locw(3)
    REAL(KIND=CGREAL) :: res2u,res2v,res2w, res2

!******************************************************************************

    iter      = 0
    res2      = 1.E10_CGREAL 
    
    ALLOCATE( b(0:narray),xi(0:narray),u_x(0:narray) )
    ALLOCATE(RHS_V(NT),RHS_P(0:nprocessors-1,narray),init_guess(NT))

    DO WHILE ((iter .LT. itermax_ad) .AND. (res2 .GT. restol_ad))
       

       call create_ad_matrix_az

       CALL itsolv_ad_az(u,nlu)

       CALL itsolv_ad_az(v,nlv)

       CALL itsolv_ad_az(w,nlw)

       ! adjust the outer B.C. to enforce the global mass conservation
       CALL GCM_ghostcell_velocity(2,u,v,w)

       CALL face_vel(u, v, w)
       
       CALL enforce_global_mass_consv()
       CALL set_outer_velocity_bc()
       CALL set_outer_ghost_velocity()

       CALL calc_residual_ad(u,nlu,res2u,locu)
       CALL calc_residual_ad(v,nlv,res2v,locv)
       CALL calc_residual_ad(w,nlw,res2w,locw)

       iter = iter + 1
       
       res2   = res2u
       loc    = locu
       IF (ABS(res2v) > ABS(res2)) THEN
          res2   = res2v
          loc    = locv
       ENDIF
       IF (ABS(res2w) > ABS(res2)) THEN
          res2   = res2w
          loc    = locw
       ENDIF


!%print*,nrank, res2,  maxval(u)
       call mpi_barrier(flow_comm,ierr)
!! dai added 
       call MPI_BCAST(res2,1,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)

       IF(nrank==proc_m) THEN
        !IF ( iter .EQ. itermax_ad .AND. res2 .GT. restol_ad ) THEN
        !  write(6,'(a,I5,a)'),'Velocity did not converge in ',itermax_ad,' iterations'
        !  write(6,'(a,E15.5)'),'Final mean ||r||2 residual = ',res2
        !  write(6,'(a,3I5)'),'Location of MAX residual:',loc(1),loc(2),loc(3)
        !ELSE
          IF (MOD(ntime,nmonitor) == 0) THEN
             write(6,'(a,I5,E15.5)'),'velocity mean ||r||2 residual   ',iter,res2
             write(6,'(a,3I5)'),'Location of max residual:',loc(1),loc(2),loc(3)
          END IF ! ntime
        !ENDIF
       ENDIF
    ENDDO ! do while

!   print*,nrank,'out'

    DEALLOCATE( b,xi,u_x )
    DEALLOCATE(RHS_V,RHS_P,init_guess)

   END SUBROUTINE solve_ad

!----------------------------------------------------------
   SUBROUTINE calc_residual_ad(var,r,resm,loc)

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USE solver_arrays
    USE GCM_arrays
    USE flow_arrays
    USE multiuse_arrays

    IMPLICIT NONE

!... Parameters

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1),  INTENT (IN)  ::var,r
    REAL(KIND=CGREAL),                            INTENT (OUT) ::resm
    INTEGER           :: loc(3)

!... Loop Variables

    INTEGER            :: i,j,k

!... Local Variables
    
    INTEGER            :: IP,IM,JP,JM,KP,KM

    REAL(KIND=CGREAL)  :: res, res2
    REAL(KIND=CGREAL)  :: oned, twod, half, half_dt, tmp1, tmp2
    INTEGER            :: iLoc, jLoc,kLoc                    
!******************************************************************************
    oned     = 1.0_CGREAL
    twod     = 2.0_CGREAL
    half     = 0.5_CGREAL

    IF(advec_scheme == CRANK_NICOLSON2) THEN
       half_dt  = 0.5_CGREAL * dt
    ELSE
       half_dt  = 0.0_CGREAL
    ENDIF

    resm = 0.0_CGREAL
    res2 = 0.0_cgreal

    DO k=1,nz-1  
    DO j=1,ny-1
    DO i=1,nx-1

       IP   = i + 1 
       IM   = i - 1 
 
       JP   = j + 1 
       JM   = j - 1 
       kP   = k + 1 
       kM   = k - 1 
 
       amx(i) = amx_ad(i,j,k)
       apx(i) = apx_ad(i,j,k)
       acx(i) = - ( amx(i) + apx(i) )

       amy(j) = amy_ad(i,j,k)
       apy(j) = apy_ad(i,j,k)
       acy(j) = - ( amy(j) + apy(j) )
  
       amz(k) = amz_ad(i,j,k)
       apz(k) = apz_ad(i,j,k)
       acz(k) = - ( amz(k) + apz(k) )

       ! Note that this part only takes effect when the adection terms were
       ! treated with the CN scheme, since otherwise half_dt = 0.
       !-------------------------------------------------------
       tmp1   = oned - fx(i  );   tmp2 = fx(i+1)
       amx(i) = amx(i) - half_dt * face_u(i  ,j,k)* tmp1 *dxinv(i)
       apx(i) = apx(i) + half_dt * face_u(i+1,j,k)* tmp2 *dxinv(i)

       tmp1   =         fx(i  );  tmp2   = (oned - fx(i+1))
       acx(i) = acx(i) + half_dt * (face_u(i+1,j,k)*tmp2 - face_u(i  ,j,k)*tmp1)*dxinv(i)

       tmp1   = oned - fy(j  );   tmp2   =        fy(j+1)
       amy(j) = amy(j) - half_dt * face_v(i,j ,k )* tmp1 *dyinv(j)
       apy(j) = apy(j) + half_dt * face_v(i,j+1,k)* tmp2 *dyinv(j)

       tmp1   =         fy(j  ) ;  tmp2   = (oned - fy(j+1))
       acy(j) = acy(j) + half_dt * (face_v(i,j+1,k)*tmp2 - face_v(i,j ,k )*tmp1)*dyinv(j)

       tmp1   = oned - fz(k  );   tmp2   =        fz(k+1)
       amz(k) = amz(k) - half_dt * face_w(i,j ,k )* tmp1 *dzinv(k)
       apz(k) = apz(k) + half_dt * face_w(i,j,k+1)* tmp2 *dzinv(k)

       tmp1   =         fz(k  ) ;  tmp2   = (oned - fz(k+1))
       acz(k) = acz(k) + half_dt * (face_w(i,j,k+1)*tmp2 - face_w(i,j ,k )*tmp1)*dzinv(k)
       !-------------------------------------------------------


       res    = r(i,j,k)   - var(i,j,k) * (1.0_CGREAL + acx(i) + acy(j)+acz(k)  )          &
                         - var(IM,j,k)*amx(i)                                     &
                         - var(IP,j,k)*apx(i)                                     &
                         - var(i,JM,k)*amy(j)                                     &
                         - var(i,JP,k)*apy(j)                                     &
                         - var(i,J,km)*amz(k)                                     &
                         - var(i,J,kP)*apz(k)             
      
       !res    = res*(1.0_CGREAL-REAL(iblank(i,j),KIND=CGREAL))
       res    = res*(1.0_CGREAL-REAL(iblank(i,j,k),KIND=CGREAL))       &
                   *(1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

       IF (ABS(res) > resm ) THEN
          resm = ABS(res)
          loc(1) = i
          loc(2) = j
          loc(3) = k
       ENDIF
        res2 = res2+res**2        

    ENDDO
    ENDDO
    ENDDO
    resm = sqrt(res2)/dfloat(nx*ny*nz)
    !! resm now is mean ||r||2

  END SUBROUTINE calc_residual_ad  
!----------------------------------------------------------
   SUBROUTINE vel_adjust2D() 

    USE global_parameters
    USE flow_parameters
    USE flow_arrays

    IMPLICIT NONE

    INTEGER              :: i,j,k

! Set Velocity field for 2D calculations

! copy k=1 plane to other planes
   
    DO k = 2,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1
      u(i,j,k) = u(i,j,1)
      v(i,j,k) = v(i,j,1)
      face_u(i,j,k) = face_u(i,j,1)
      face_v(i,j,k) = face_v(i,j,1)
      face_u(i+1,j,k) = face_u(i+1,j,1)
      face_v(i,j+1,k) = face_v(i,j+1,1)
    ENDDO ! i
    ENDDO ! j
    ENDDO ! k
    
! zero w-component
   
    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1
      w(i,j,k) = 0.0_CGREAL
      face_w(i,j,k) = 0.0_CGREAL
      face_w(i,j,k+1) = 0.0_CGREAL
    ENDDO ! i
    ENDDO ! j
    ENDDO ! k

   END SUBROUTINE  vel_adjust2D
!-------------------------------------------------------------------------------
