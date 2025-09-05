!--------------------------------------------
!  SUBROUTINE rhs_poisson(sum) 
!  SUBROUTINE solve_poisson()
!  SUBROUTINE itsolv(var,r)
!  SUBROUTINE calc_residual(var,r,resm)
!--------------------------------------------

!-------------------------------------------------------------------------------
   SUBROUTINE rhs_poisson(sumd) 

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays

    IMPLICIT NONE
    
    REAL(KIND=CGREAL), INTENT(OUT)    :: sumd
    REAL(KIND=CGREAL) :: flag,dt_fac
    INTEGER :: i,j,k

!******************************************************************************

    ! rhs = [ d(U)/dx + d(V)/dy + d(W)/dz ] / dt
    CALL enforce_global_mass_consv()

    sumd          = 0.0_CGREAL
    resDiv        = 0.0_CGREAL
    div(0:,0:,0:) = 0.0_CGREAL

!    if(advec_scheme == RUNGE_KUTTA3 .and. rk_step >= 1 .and. rk_step <= 3) then
!       dt_fac = 1.0_CGREAL / (2.0_CGREAL * rk_bet(rk_step) * dt)
!    else
       dt_fac = dtinv
!    endif    

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1

      flag     = (1.0_CGREAL-REAL(iblank(i,j,k),       KIND=CGREAL))   &
               * (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))

      div(i,j,k)    = (dt_fac)*                                       &
                     ( ( face_u(i+1,j,k) - face_u(i,j,k) )*dxinv(i)  &
                      +( face_v(i,j+1,k) - face_v(i,j,k) )*dyinv(j)  &
                      +( face_w(i,j,k+1) - face_w(i,j,k) )*dzinv(k)  )
      div(i,j,k)    = div(i,j,k)*flag

      sumd = sumd + div(i,j,k)*dx(i)*dy(j)*dz(k)

!      resDiv = max(resDiv, abs(div(i,j,k)/dtinv) )

    ENDDO
    ENDDO
    ENDDO

    sumd = sumd / dtinv

!    IF ( MOD(ntime,nmonitor) == 0 )  then
!       print*,'RHS of Poisson equation: ', sumd
!       print*,'Max of div = ', resDiv
!    ENDIF

   END SUBROUTINE rhs_poisson
!-------------------------------------------------------------------------------
!-----------------------------------------------------------------------------
   SUBROUTINE create_poisson_matrix_az()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE MPI_parameters
    USE  AZ_parameters
    USE GCM_arrays

    IMPLICIT NONE

!... Local variables

    INTEGER              :: i,j,k,l,n,row,ii,jj,kk

    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bc
    REAL(KIND=CGREAL) :: bmy,bpy,bcy
    REAL(KIND=CGREAL) :: bmz,bpz,bcz



!        creating aztec poisson matrix
      bindx(0) = N_update+1
    do l = 0, N_update-1

        row= update(l)
        i  =  (mod(row,(NX-1))+1)
        j  =  (mod(row/(NX-1),(NY-1))+1)
        k  =  (mod(row/(NX-1)/(NY-1),(NZ-1))+1)


       ! if( (ghostCellMark(i,j,k).eq.1).or.(dead_cell(i,j,k).eq.1) ) then
        if( (ghostCellMark(i,j,k).eq.1).or.(iblank(i,j,k).eq.1) ) then
      !  if( (dead_cell(i,j,k).eq.1) ) then

!                 Ghost cells
            call create_matrix_row_hom(i,j,k,nx-1,ny-1,nz-1,row,l,bindx,val)
!                                 (nx,ny,nz,row,location,bindx,val)
        else

!           fluid cells

           bmx =   dxcinv(i)  *dxinv(i)
           bpx =   dxcinv(i+1)*dxinv(i)
           bcx = - ( bmx + bpx )
  
           bmy =   dycinv(j)  *dyinv(j)
           bpy =   dycinv(j+1)*dyinv(j)
           bcy = - ( bmy + bpy )

           bmz =   dzcinv(k)  *dzinv(k)
           bpz =   dzcinv(k+1)*dzinv(k)
           bcz = - ( bmz + bpz )

           bc  = (bcx+bcy+bcz)

           call create_matrix_row_7pt(i,j,k,nx-1,ny-1,nz-1,                    &
                                        bmx,bpx,bmy,bpy,bmz,bpz,bc, &
                                        row,l,bindx,val)
        endif

        ENDDO

    
!     convert matrix to a local distributed matrix
      call az_transform_(proc_config,external,bindx,val,update,&
                        update_index,extern_index,data_org,&
                        N_update,0,0,0,0,AZ_MSR_MATRIX)


!     initialize AZTEC options
      call az_defaults_(options, params)
        options(az_solver)=az_gmres ! az_bicgstab ! az_cg !
        options(az_precond)=az_sym_gs !az_jacobi !az_none !
!        options(az_scaling)=az_none
        options(az_keep_info)=1
        options(az_output)=az_none !az_last !az_warnings !
        options(az_max_iter)=150
        params(az_tol)=restol_pson*dfloat(nx)*dfloat(ny)*dfloat(nz)
        options(az_conv)=az_noscaled



    END SUBROUTINE create_poisson_matrix_az
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
   SUBROUTINE solve_poisson_AZ()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE MPI_parameters
    USE  AZ_parameters

    USE gcm_arrays

    IMPLICIT NONE

!... Local variables

    INTEGER              :: iter,i,j,loc(3),k,ii,jj,kk,n,l
    REAL(KIND=CGREAL)    :: res2
    REAL(KIND=CGREAL)    :: pTotal, volTotal, pAverage
    REAL(KIND=CGREAL)    :: flag,pG !pPrev(0:nx+1,0:ny+1,0:nz+1)

    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bc
    REAL(KIND=CGREAL) :: bmy,bpy,bcy
    REAL(KIND=CGREAL) :: bmz,bpz,bcz


    iter   = 0
    res2   = 1.0E10_CGREAL

    SELECT CASE(it_solver_type)

      CASE (IT_SOLVER_TYPE_AZ) 
            
        ALLOCATE( b(0:narray),xi(0:narray),u_x(0:narray) )
        ALLOCATE( RHS_V(NT),RHS_P(0:nprocessors-1,narray),init_guess(NT))

        iter = 0
        
        DO WHILE ( iter .LT. itermax_pson .and. res2 .GT. restol_pson )

            iter = iter + 1

                CALL GCM_enforce_p_compatibility(pPrime)
                CALL set_outer_pressure_bc(pPrime, nx-1,ny-1,nz-1)
!                CALL GCM_ghostcell_pressure2(pPrime,div)

                CALL set_outer_ghost_pressure_old(pPrime,nx-1,ny-1,nz-1)
!                CALL GCM_enforce_p_compatibility(pPrime)
                CALL GCM_ghostcell_pressure(pPrime,div)

              IF(NRANK.EQ.PROC_M) THEN

                L=0
                DO k = 1,nz-1
                DO j = 1,ny-1
                DO i = 1,nx-1

                    L=L+1        

                    !if( (dead_cell(i,j,k).eq.1) ) then
                    if( (iblank(i,j,k).eq.1 .or. ghostcellmark(i,j,k).eq.1  ) ) then

!                        Dead cells
                        RHS_V(L)=pPrime(i,j,k) !0.0d0
                        init_guess(L)=pPrime(i,j,k) !0.0d0 !

                    elseif( (ghostCellMark(i,j,k).eq.1) ) then

!                       Ghost cells

                        n = ghostCellIndex(i,j,k)
                        flag  = alphaGhost(n)

                       bmx =   dxcinv(i)  *dxinv(i)
                       bpx =   dxcinv(i+1)*dxinv(i)
                       bcx = - ( bmx + bpx )
  
                       bmy =   dycinv(j)  *dyinv(j)
                       bpy =   dycinv(j+1)*dyinv(j)
                       bcy = - ( bmy + bpy )

                       bmz =   dzcinv(k)  *dzinv(k)
                       bpz =   dzcinv(k+1)*dzinv(k)
                       bcz = - ( bmz + bpz )


                       bc  = (bcx+bcy+bcz)

                       pG    =          pPrime(i,j,k)*bc                 &
                                       + pPrime(i-1,j,k)*bmx                &
                                       + pPrime(i+1,j,k)*bpx                &
                                       + pPrime(i,j-1,k)*bmy                &
                                       + pPrime(i,j+1,k)*bpy                &
                                       + pPrime(i,j,k-1)*bmz                &
                                       + pPrime(i,j,k+1)*bpz                
           

                       RHS_V(L) = (1.0_CGREAL - flag)*pG + flag*div(i,j,k)
                       init_guess(L)=pPrime(i,j,k) !0.0d0 !

                    else

!                       fluid cells                                                                                                                                                                       
                            RHS_V(L)= div(i,j,k)
                            init_guess(L)=pPrime(i,j,k) !0.0d0 !

                                    IF(I.EQ.1) THEN
                            bmx =   dxcinv(i)  *dxinv(i)
                                            RHS_V(L)=RHS_V(L) - pPrime(i-1,j,k)*bmx   
                                    ENDIF        
                                    IF(I.EQ.NX-1) THEN        
                            bpx =   dxcinv(i+1)*dxinv(i)        
                                            RHS_V(L)=RHS_V(L) - pPrime(i+1,j,k)*bpx 
                                    ENDIF
                                    IF(J.EQ.1) THEN
                            bmy =   dycinv(j)  *dyinv(j)
                                            RHS_V(L)=RHS_V(L) - pPrime(i,j-1,k)*bmy 
                                    ENDIF        
                                    IF(J.EQ.NY-1) THEN        
                            bpy =   dycinv(j+1)*dyinv(j)                
                                            RHS_V(L)=RHS_V(L) - pPrime(i,j+1,k)*bpy 
                                    ENDIF
                                    IF(K.EQ.1) THEN
                            bmz =   dzcinv(k)  *dzinv(k)
                                            RHS_V(L)=RHS_V(L) - pPrime(i,j,k-1)*bmz 
                                    ENDIF        
                                    IF(K.EQ.NZ-1) THEN        
                            bpz =   dzcinv(k+1)*dzinv(k)                        
                                            RHS_V(L)=RHS_V(L) - pPrime(i,j,k+1)*bpz 
                                    ENDIF

                        endif    


                ENDDO
                ENDDO
                ENDDO

            ENDIF

            call MPI_BCAST(RHS_V,      NT, MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)

            call MPI_BCAST(init_guess, NT, MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)

            CALL az_solver_vic(pPrime) 
         
          !------- subtract average pressure ----------
            IF(pbcx1==PBC_NEUMANN .and. pbcx2==PBC_NEUMANN .and.  &
               pbcy1==PBC_NEUMANN .and. pbcy2==PBC_NEUMANN .and.  &
               pbcz1==PBC_NEUMANN .and. pbcz2==PBC_NEUMANN        ) THEN
               pAverage = pPrime(1,1,1)     ! use the lower left corner pressure as the reference.
               pPrime   = pPrime - pAverage    
            ENDIF
        

            call mpi_barrier(flow_comm,ierr)
!!dai
!!            CALL GCM_ghostcell_pressure(pPrime,div)

            if(nrank.eq.proc_m) CALL calc_residual_pson(pPrime,div,res2,loc) 
            call MPI_BCAST(res2, 1, MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)


            IF(NRANK.EQ.PROC_M) THEN

                 IF (MOD(ntime,nmonitor) == 0)      &
                 WRITE(STDOUT,'(a,I5,2E15.5)')    &
                 'AZ : ',INT(status(AZ_its)),status(AZ_r)/dfloat(nx*ny*nz),status(AZ_solve_time)
                 WRITE(4,'(a,I5,2E15.5)')    &
                 'AZ : ',INT(status(AZ_its)),status(AZ_r)/dfloat(nx*ny*nz),status(AZ_solve_time)

                 IF ( iter .EQ. itermax_pson .AND. res2 .GT. restol_pson ) THEN
!                      write(6,'(a,I5,a)'),'Pressure did not converge in ',itermax_pson,' iterations'
                      write(6,'(a,E15.5)'),'Final mean ||r||2 residual = ',res2
                      write(6,'(a,3I5)'),'Location of MAX residual:',loc(1),loc(2),loc(3)
                 ELSE
                     IF (MOD(ntime,nmonitor) == 0) THEN
                      write(6,'(a,I5,E15.5)'),'Pressure mean ||r||2 residual   ',iter,res2
                      write(6,'(a,3I5)'),'Location of max residual:',loc(1),loc(2),loc(3)
                     END IF ! ntime
                 ENDIF
            ENDIF

        ENDDO

        DEALLOCATE( b,xi,u_x )
        DEALLOCATE( RHS_V,RHS_P,init_guess)

    END SELECT

   END SUBROUTINE solve_poisson_AZ

!*********************************************************************
!*********************************************************************
   !-------------------------------------------------------------------------------
   SUBROUTINE calc_residual_pson(var,r,resm,loc)

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE solver_arrays
    USE GCM_arrays

    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1),  INTENT (IN)  ::var,r
    REAL(KIND=CGREAL),                            INTENT (OUT) ::resm
    INTEGER,           DIMENSION(3),              INTENT (OUT) ::loc

    INTEGER              :: i,j,k
    INTEGER              :: iG,jG,kG,iBody,iRow,n
    REAL(KIND=CGREAL)    :: res,res2, volCell,flag
    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bc
    REAL(KIND=CGREAL) :: bmy,bpy,bcy
    REAL(KIND=CGREAL) :: bmz,bpz,bcz

!******************************************************************************

    resm = 0.0_CGREAL
    res2 = 0.0_CGREAL      
    DO j=1,ny-1   
    DO i=1,nx-1
    DO k=1,nz-1

       bmx =   dxcinv(i)  *dxinv(i)
       bpx =   dxcinv(i+1)*dxinv(i)
       bcx = - ( bmx + bpx )
  
       bmy =   dycinv(j)  *dyinv(j)
       bpy =   dycinv(j+1)*dyinv(j)
       bcy = - ( bmy + bpy )

       bmz =   dzcinv(k)  *dzinv(k)
       bpz =   dzcinv(k+1)*dzinv(k)
       bcz = - ( bmz + bpz )


       ! Skip the blank-cells and ghost-cells
       flag     = (1.0_CGREAL-REAL(iblank(i,j,k),       KIND=CGREAL))   &
                * (1.0_CGREAL-REAL(ghostCellMark(i,j,k),KIND=CGREAL))   &
                * (1.0_CGREAL-REAL(dead_cell(i,j,k),    KIND=CGREAL))
     

       bc  = (bcx+bcy+bcz)

       res    = r(i,j,k) - var(i,j,k)*bc                 &
                       - var(i-1,j,k)*bmx                &
                       - var(i+1,j,k)*bpx                &
                       - var(i,j-1,k)*bmy                &
                       - var(i,j+1,k)*bpy                &
                       - var(i,j,k-1)*bmz                &
                       - var(i,j,k+1)*bpz                

       ! skip the residual check at ghost cells and solid cells
       res = res * flag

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

   END SUBROUTINE calc_residual_pson

   
   !-------------------------------------------------------------------------------
   SUBROUTINE calc_residual_gc(var,r,resm,loc)

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE solver_arrays
    USE GCM_arrays

    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(0:nx+1,0:ny+1,0:nz+1),  INTENT (IN)  ::var,r
    REAL(KIND=CGREAL),                            INTENT (OUT) ::resm
    INTEGER,           DIMENSION(3),              INTENT (OUT) ::loc

    INTEGER              :: i,j,k
    REAL(KIND=CGREAL)    :: res 

!******************************************************************************

    resm = 0.0_CGREAL

      
    DO j=1,ny-1   
    DO i=1,nx-1
    DO k=1,nz-1

!        if( (ghostCellMark(i,j,k).eq.1).or.(dead_cell(i,j,k).eq.1) ) then
        if (ghostCellMark(i,j,k).eq.1) then

            res=var(i,j,k)-r(i,j,k)

           IF (ABS(res) > resm ) THEN
             resm = ABS(res)
             loc(1) = i
             loc(2) = j
             loc(3) = k
       
           ENDIF 
        endif

    ENDDO
    ENDDO
    ENDDO

   END SUBROUTINE calc_residual_gc



