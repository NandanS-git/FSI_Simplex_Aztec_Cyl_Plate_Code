
!-------------------------------------------------------------------------------
!-----------------------------------------------------------------------------
   SUBROUTINE create_ad_matrix_az

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays
    USE multiuse_arrays
    USE MPI_parameters
    USE GCM_arrays
    USE AZ_parameters
    USE solver_arrays

    IMPLICIT NONE

!... Local variables

    INTEGER           :: i,j,k,l,n,row,ii,jj,kk
!    REAL(kind=cgreal) :: var(0:nx+1,0:ny+1,0:nz+1)
    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bc
    REAL(KIND=CGREAL) :: bmy,bpy,bcy
    REAL(KIND=CGREAL) :: bmz,bpz,bcz
    REAL(KIND=CGREAL) :: tmp1,tmp2 
    REAL(KIND=CGREAL) :: oned, twod, half, half_dt

    oned     = 1.0_CGREAL
    twod     = 2.0_CGREAL
    half     = 0.5_CGREAL

    IF(advec_scheme == CRANK_NICOLSON2)        THEN
       half_dt  = 0.5_CGREAL * dt
    ELSE
       half_dt  = 0.0_CGREAL
    ENDIF

!        creating aztec poisson matrix
    bindx(0) = N_update+1
    do l = 0, N_update-1

        row= update(l)
        i  =  (mod(row,(NX-1))+1)
        j  =  (mod(row/(NX-1),(NY-1))+1)
        k  =  (mod(row/(NX-1)/(NY-1),(NZ-1))+1)

        !if( (dead_cell(i,j,k).eq.1) ) then
        if( (iblank(i,j,k).eq.1) ) then

            call create_matrix_row_hom(i,j,k,nx-1,ny-1,nz-1,row,l,bindx,val)
!                                 (nx,ny,nz,row,location,bindx,val)
        else

!           fluid cells

           bmx = amx_ad(i,j,k)
           bpx = apx_ad(i,j,k)
           bcx =- ( bmx + bpx )

           bmy = amy_ad(i,j,k)
           bpy = apy_ad(i,j,k)
           bcy =- ( bmy + bpy )


           bmz = amz_ad(i,j,k)
           bpz = apz_ad(i,j,k)
           bcz =- ( bmz + bpz )

           tmp1   = oned - fx(i  );
           tmp2   = fx(i+1)
           bmx = bmx - half_dt * face_u(i  ,j,k)* tmp1 *dxinv(i)
           bpx = bpx + half_dt * face_u(i+1,j,k)* tmp2 *dxinv(i)

           tmp1   =         fx(i  ) ;
           tmp2   = (oned - fx(i+1))
           bcx = bcx + half_dt * (face_u(i+1,j,k)*tmp2 - face_u(i  ,j,k)*tmp1)*dxinv(i)

           tmp1   = oned - fy(j  );
           tmp2   =        fy(j+1)
           bmy = bmy - half_dt * face_v(i,j  ,k)* tmp1 *dyinv(j)
           bpy = bpy + half_dt * face_v(i,j+1,k)* tmp2 *dyinv(j)

           tmp1   =         fy(j  )
           tmp2   = (oned - fy(j+1))
           bcy = bcy + half_dt * (face_v(i,j+1,k)*tmp2 - face_v(i,j,k)*tmp1)*dyinv(j)

           tmp1   = oned - fz(k  );
           tmp2   =        fz(k+1)
           bmz = bmz - half_dt * face_w(i,j,k  )* tmp1 *dzinv(k)
           bpz = bpz + half_dt * face_w(i,j,k+1)* tmp2 *dzinv(k)

           tmp1   =         fz(k  )
           tmp2   = (oned - fz(k+1))
           bcz = bcz + half_dt * (face_w(i,j,k+1)*tmp2 - face_w(i,j,k)*tmp1)*dzinv(k)
           !--------------------------------------------------------------

           bc  =  ( bcx+bcy+bcz ) + 1.0_cgreal


           if(abs(ghostCellMark(i,j,k)) == 1 ) then
             n = ghostCellIndex(i,j,k)
             ghostNScoeff(1,n) = bc
             ghostNScoeff(2,n) = bmx
             ghostNScoeff(3,n) = bpx
             ghostNScoeff(4,n) = bmy
             ghostNScoeff(5,n) = bpy
             ghostNScoeff(6,n) = bmz
             ghostNScoeff(7,n) = bpz

              call create_matrix_row_hom(i,j,k,nx-1,ny-1,nz-1,row,l,bindx,val)
           else

              call create_matrix_row_7pt(i,j,k,nx-1,ny-1,nz-1,                    &
                                        bmx,bpx,bmy,bpy,bmz,bpz,bc, &
                                        row,l,bindx,val)

           endif


        endif


        ENDDO

    
!     convert matrix to a local distributed matrix
      call az_transform_(proc_config,external,bindx,val,update,&
                        update_index,extern_index,data_org,&
                        N_update,0,0,0,0,AZ_MSR_MATRIX)


!     initialize AZTEC options
        call az_defaults_(options, params)
        options(az_solver)= az_gmres !az_gmres ! az_bicgstab ! az_cg !az_cgs !
        options(az_precond)= az_sym_gs !az_jacobi !az_none !
!        options(az_scaling)=az_none
        options(az_keep_info)=1
        options(az_output)=az_none !az_last !az_warnings !
        options(az_max_iter)=150
        params(az_tol)=restol_ad*dfloat(nx*ny*nz)
        options(az_conv)=az_noscaled  !! r2



    END SUBROUTINE create_ad_matrix_az
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
   SUBROUTINE itsolv_AD_AZ(var,r)

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE MPI_parameters
    USE AZ_parameters
    USE solver_arrays

    USE gcm_arrays

    IMPLICIT NONE

!... Local variables

    INTEGER              :: iter,i,j,loc(3),k,ii,jj,kk,n,l
    REAL(KIND=CGREAL)    :: maxres1,maxres2,sum
    REAL(KIND=CGREAL)    :: pTotal, volTotal 
    REAL(KIND=CGREAL)    :: flag,varG

    REAL(kind=cgreal) :: var(0:nx+1,0:ny+1,0:nz+1)
    REAL(kind=cgreal) ::   r(0:nx+1,0:ny+1,0:nz+1)

    REAL(KIND=CGREAL) :: bmx,bpx,bcx,bc
    REAL(KIND=CGREAL) :: bmy,bpy,bcy
    REAL(KIND=CGREAL) :: bmz,bpz,bcz
    REAL(KIND=CGREAL) :: tmp1,tmp2
    REAL(KIND=CGREAL) :: oned, twod, half, half_dt

    oned     = 1.0_CGREAL
    twod     = 2.0_CGREAL
    half     = 0.5_CGREAL

    IF(advec_scheme == CRANK_NICOLSON2)        THEN
       half_dt  = 0.5_CGREAL * dt
    ELSE
       half_dt  = 0.0_CGREAL
    ENDIF
            
       
            IF(NRANK.EQ.PROC_M) THEN

                L=0
                DO k = 1,nz-1
                DO j = 1,ny-1
                DO i = 1,nx-1
                    L=L+1        
!                   
!                    IF( (dead_cell(i,j,k).eq.1.or.ghostcellmark(i,j,k).eq.1) ) THEN
                    IF( iblank(i,j,k).eq.1 .or. abs(ghostcellmark(i,j,k)).eq.1) THEN
                        RHS_V(L)     = var(i,j,k) !0.0d0
                        init_guess(L)= var(i,j,k) !0.0d0 !

                    ELSE

                       bmx = amx_ad(i,j,k)
                       bpx = apx_ad(i,j,k)
                       bcx =- ( bmx + bpx )

                       bmy = amy_ad(i,j,k)
                       bpy = apy_ad(i,j,k)
                       bcy =- ( bmy + bpy )


                       bmz = amz_ad(i,j,k)
                       bpz = apz_ad(i,j,k)
                       bcz =- ( bmz + bpz )

                       tmp1   = oned - fx(i  );
                       tmp2   = fx(i+1)
                       bmx = bmx - half_dt * face_u(i  ,j,k)* tmp1 *dxinv(i)
                       bpx = bpx + half_dt * face_u(i+1,j,k)* tmp2 *dxinv(i)

                       tmp1   =         fx(i  ) ;
                       tmp2   = (oned - fx(i+1))
                       bcx = bcx + half_dt * (face_u(i+1,j,k)*tmp2 - face_u(i  ,j,k)*tmp1)*dxinv(i)

                       tmp1   = oned - fy(j  );
                       tmp2   =        fy(j+1)
                       bmy = bmy - half_dt * face_v(i,j  ,k)* tmp1 *dyinv(j)
                       bpy = bpy + half_dt * face_v(i,j+1,k)* tmp2 *dyinv(j)

                       tmp1   =         fy(j  )
                       tmp2   = (oned - fy(j+1))
                       bcy = bcy + half_dt * (face_v(i,j+1,k)*tmp2 - face_v(i,j,k)*tmp1)*dyinv(j)

                       tmp1   = oned - fz(k  );
                       tmp2   =        fz(k+1)
                       bmz = bmz - half_dt * face_w(i,j,k  )* tmp1 *dzinv(k)
                       bpz = bpz + half_dt * face_w(i,j,k+1)* tmp2 *dzinv(k)

                       tmp1   =         fz(k  )
                       tmp2   = (oned - fz(k+1))
                       bcz = bcz + half_dt * (face_w(i,j,k+1)*tmp2 - face_w(i,j,k)*tmp1)*dzinv(k)
                       !--------------------------------------------------------------

                       bc  =  1.0_cgreal + ( bcx+bcy+bcz ) 

           !            if( (ghostCellMark(i,j,k).eq.1) ) then
           !                 varG    =       var(i,j,k)*bc                 &
           !                             + var(i-1,j,k)*bmx                &
           !                             + var(i+1,j,k)*bpx                &
           !                             + var(i,j-1,k)*bmy                &
           !                             + var(i,j+1,k)*bpy                &
           !                             + var(i,j,k-1)*bmz                &
           !                             + var(i,j,k+1)*bpz                
           !                 n     = ghostCellIndex(i,j,k)
           !                 flag  = alphaGhost(n)
           !                 RHS_V(L)      = (1.0_CGREAL - flag)*varG + flag*r(i,j,k)
           !                 init_guess(L) = var(i,j,k) !0.0d0 !
           !            else
                            RHS_V(L)      = r(i,j,k)
                            init_guess(L) = var(i,j,k) !0.0d0 !

                                    IF(I.EQ.1) THEN
                                            RHS_V(L)=RHS_V(L) - var(i-1,j,k)*bmx   
                                    ENDIF        
                                    IF(I.EQ.NX-1) THEN        
                                            RHS_V(L)=RHS_V(L) - var(i+1,j,k)*bpx 
                                    ENDIF
                                    IF(J.EQ.1) THEN
                                            RHS_V(L)=RHS_V(L) - var(i,j-1,k)*bmy 
                                    ENDIF        
                                    IF(J.EQ.NY-1) THEN        
                                            RHS_V(L)=RHS_V(L) - var(i,j+1,k)*bpy 
                                    ENDIF
                                    IF(K.EQ.1) THEN
                                            RHS_V(L)=RHS_V(L) - var(i,j,k-1)*bmz 
                                    ENDIF        
                                    IF(K.EQ.NZ-1) THEN        
                                            RHS_V(L)=RHS_V(L) - var(i,j,k+1)*bpz 
                                    ENDIF

            !            endif    

                     ENDIF
                ENDDO
                ENDDO
                ENDDO

            ENDIF


            call MPI_BCAST(RHS_V,     NT,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)

            call MPI_BCAST(init_guess,NT,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)

            CALL az_solver_vic(var) !(var,div) 

        
            IF(NRANK.EQ.PROC_M) THEN
               IF (MOD(ntime,nmonitor) == 0)                    &
                 WRITE(STDOUT,'(a,I5,E15.5,F15.5)')    &
                'AZ : ',INT(status(AZ_its)),status(AZ_r)/dfloat(nx*ny*nz),status(AZ_solve_time)
                 WRITE(4,'(a,I5,E15.5,F15.5)')    &
                'AZ : ',INT(status(AZ_its)),status(AZ_r)/dfloat(nx*ny*nz),status(AZ_solve_time)


            endif


   END SUBROUTINE itsolv_AD_AZ
!*********************************************************************
!*********************************************************************

