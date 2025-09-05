!
!

    SUBROUTINE az_solver_vic(var) !, rr)
    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE GCM_arrays
    USE MPI_parameters
    USE  AZ_parameters
    IMPLICIT NONE

 
!    REAL(KIND=CGREAL),DIMENSION(0:nx+1,0:ny+1,0:nz+1),INTENT (IN) :: rr
    REAL(KIND=CGREAL),DIMENSION(0:nx+1,0:ny+1,0:nz+1),INTENT (INOUT) :: var
!    REAL(KIND=CGREAL):: var_v(NT)

    INTEGER           :: i, j, k, ii, iim, jj, jjm,l
    INTEGER           :: N, IIT, iloop, nstart=1, ndest, icycle = 1
    REAL(KIND=CGREAL) :: ttemp, xxx, yyy
    INTEGER           :: clock1, clock2, clock_rate


 
    call system_clock(clock1)

!                                Set rhs and initialize guess

        do i = 0, N_update-1                
                xi(update_index(i))=init_guess(update(i)+1) 
                b (update_index(i)) =RHS_V(update(i)+1)                
        enddo

!                                solve the system of equations using b  as the right hand side

        call az_solve_(xi,b, options, params, 0,bindx,0,0,0,val, data_org, status, proc_config)
        options(az_pre_calc)=az_reuse


!                                vector xi in the user-given ordering
        call az_invorder_vec_(xi,data_org,update_index,0,u_x)



!                                send solution to processor 0

        IF (NRANK.EQ.PROC_M) THEN
            ipes=nrank
                N_updarray(ipes)=N_update
                        DO I=1,N_UPDATE
                                RHS_P(ipes,I)=U_X(I-1)
                        ENDDO

                        DO ipes=0,NPES-1                                                

                                IF (ipes.NE.PROC_M) THEN
                                        call MPI_RECV(N_update_rank,1,MPI_INTEGER,&
                                                                IPES,1,flow_comm,&
                                                                istatus,ierr)

                                        call MPI_RECV(u_x,N_update_rank,&
                                                                MPI_DOUBLE_PRECISION,IPES,1,&
                                                                flow_comm,istatus,ierr)

                                        N_updarray(ipes)=N_update_rank
                                        DO I=1,N_update_rank
                                                RHS_P(ipes,I)=U_X(I-1)
                                        ENDDO
                                ENDIF
                        ENDDO

        ELSE

                call MPI_SEND(N_update,1,MPI_INTEGER,PROC_M,1,flow_comm,ierr)

                call MPI_SEND(u_x,N_update,MPI_DOUBLE_PRECISION,PROC_M,1,flow_comm,ierr)
        
        ENDIF


!                                assemble solution vector
        IF (NRANK.EQ.PROC_M) THEN

                L=0
                do ipes=0,NPES-1
                        do i=1,N_updarray(ipes)
                                L=L+1
                                RHS_V(L)=RHS_P(ipes,i)
                        enddo
                enddo
    endif
                
!   Broadcast solution from PROC_M to all processors

    call MPI_BCAST(RHS_V,NT,MPI_DOUBLE_PRECISION,PROC_M,flow_comm, ierr)

!   Put solution on pPrime
    L=0
    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1
        L=L+1
        var(i,j,k)=RHS_V(L)
    ENDDO
    ENDDO
    ENDDO
   



    call system_clock(clock2, clock_rate)

    END SUBROUTINE az_solver_vic
    
!*********************************************************************
!*********************************************************************
!
       subroutine create_matrix_row_7pt_eq(i,j,k,nx,ny,nz,row,location,bindx,val)
!
       integer row,location,bindx(0:*)
       double precision val(0:*)
       INTEGER MATLOC
       integer   nx,ny,nz
!       common    /global/ n
!
! Add one row to an MSR matrix corresponding to a 7pt discrete
! approximation to the 3D Poisson operator on an n x n x n cube.
!
!        psousa, 11/6/2009
!
!
!  Parameters:
!     row          == global row number of the new row to be added.
!     location     == local row where diagonal of the new row will be stored.
!     val,bindx    == (see user's guide). On output, val[] and bindx[]
!                     are appended such that the new row has been added.
!
       integer i,j,k,l
!
!      check neighbors in each direction and add nonzero if neighbor exits
!
       l = bindx(location)
!             
!
                        IF(I.GT.1) THEN
                                bindx(L)=MATLOC(nx,ny,nz,I-1,J,K)
                                val(L)=1.0d0
                                L=L+1
                        ENDIF        
                        IF(I.LT.NX) THEN                
                                bindx(L)=MATLOC(nx,ny,nz,I+1,J,K)
                                val(L)=1.0d0
                                L=L+1
                        ENDIF
                        IF(J.GT.1) THEN
                                bindx(L)=MATLOC(nx,ny,nz,I,J-1,K)
                                val(L)=1.0d0
                                L=L+1        
                        ENDIF        
                        IF(J.LT.NY) THEN                        
                                bindx(L)=MATLOC(nx,ny,nz,I,J+1,K)
                                val(L)=1.0d0
                                L=L+1
                        ENDIF
                        IF(K.GT.1) THEN
                                bindx(L)=MATLOC(nx,ny,nz,I,J,K-1)
                                val(L)=1.0d0
                                L=L+1
                        ENDIF        
                        IF(K.LT.NZ) THEN                                
                                bindx(L)=MATLOC(nx,ny,nz,I,J,K+1)
                                val(L)=1.0d0
                                L=L+1
                        ENDIF
!
!

                        bindx(location+1) = l
                        val(location)   = -6.0d0
       return
       end
!
!*********************************************************************
!*********************************************************************
!
      subroutine create_matrix_row_hom(i,j,k,nx,ny,nz,row,location,bindx,val)
!
       integer row,location,bindx(0:*)
       double precision val(0:*)
         INTEGER MATLOC
       integer   nx,ny,nz
!       common    /global/ n
!
! Add one row to an MSR matrix corresponding to a 7pt discrete
! approximation to the 3D Poisson operator on an n x n x n cube.
!
!        psousa, 11/6/2009
!
!
!  Parameters:
!     row          == global row number of the new row to be added.
!     location     == local row where diagonal of the new row will be stored.
!     val,bindx    == (see user's guide). On output, val[] and bindx[]
!                     are appended such that the new row has been added.
!
       integer i,j,k,l
!
!
      l = bindx(location)
!             
        bindx(location+1) = l
        val(location)   = 1.0d0
       return

      END
!
!*********************************************************************
!*********************************************************************
!
       subroutine create_matrix_row_7pt(i,j,k,nx,ny,nz,                    &
                                        bmx,bpx,bmy,bpy,bmz,bpz,bc, &
                                        row,location,bindx,val)

        use global_parameters     
!
       integer row,location,bindx(0:*)
       double precision val(0:*)
       REAL(KIND=CGREAL) :: bmx,bpx,bc
       REAL(KIND=CGREAL) :: bmy,bpy
       REAL(KIND=CGREAL) :: bmz,bpz
       INTEGER MATLOC
       integer   nx,ny,nz
!       common    /global/ n
!
! Add one row to an MSR matrix corresponding to a 7pt discrete
! approximation to the 3D Poisson operator on an n x n x n cube.
!
!        psousa, 07/17/2009
!
!
!  Parameters:
!     row          == global row number of the new row to be added.
!     location     == local row where diagonal of the new row will be stored.
!     val,bindx    == (see user's guide). On output, val[] and bindx[]
!                     are appended such that the new row has been added.
!
       integer i,j,k,l
!
!      check neighbors in each direction and add nonzero if neighbor exits
!
       l = bindx(location)
!             
!        

                        IF(I.GT.1) THEN
                                bindx(L)=MATLOC(nx,ny,nz,I-1,J,K)
                                val(L)=bmx
                                L=L+1
                        ENDIF        
                        IF(I.LT.NX) THEN                
                                bindx(L)=MATLOC(nx,ny,nz,I+1,J,K)
                                val(L)=bpx
                                L=L+1
                        ENDIF
                        IF(J.GT.1) THEN
                                bindx(L)=MATLOC(nx,ny,nz,I,J-1,K)
                                val(L)=bmy
                                L=L+1        
                        ENDIF        
                        IF(J.LT.NY) THEN                        
                                bindx(L)=MATLOC(nx,ny,nz,I,J+1,K)
                                val(L)=bpy
                                L=L+1
                        ENDIF
                        IF(K.GT.1) THEN
                                bindx(L)=MATLOC(nx,ny,nz,I,J,K-1)
                                val(L)=bmz
                                L=L+1
                        ENDIF        
                        IF(K.LT.NZ) THEN                                
                                bindx(L)=MATLOC(nx,ny,nz,I,J,K+1)
                                val(L)=bpz
                                L=L+1
                        ENDIF
!
!
                        bindx(location+1) = l
                        val(location)   = bc
       return
       end
!
!*********************************************************************
!*********************************************************************
!
      FUNCTION MATLOC(NX,NY,NZ,I,J,K)
!
      implicit none

        INTEGER I,J,K,NX,NY,NZ,MATLOC
!
        MATLOC=(NX*NY)*(K-1) + NX*(J-1) + I - 1
        return
      END


!#####################################################################


