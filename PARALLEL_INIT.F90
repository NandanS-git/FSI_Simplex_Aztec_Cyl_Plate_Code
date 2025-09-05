 !-------------------------------------------------- 
  SUBROUTINE PAR_Initialize

    use MPI_parameters
    use  AZ_parameters

    IMPLICIT NONE
    integer:: i 

!................... Initialize the MPI environment ............
 

     call MPI_INIT(ierr)
     call MPI_COMM_SIZE(MPI_COMM_WORLD,nprocs,ierr)
     call MPI_COMM_RANK(MPI_COMM_WORLD,nnrank, ierr)
!        if(npes.ne.nprocessors) stop

     PROC_M=0

     open(111,file='nonstad.cpu')
     read(111,*) nElastic
     close(111)

     do i=1,nElastic
        proc_s(i) = i
     enddo

    call MPI_COMM_GROUP(MPI_COMM_WORLD, world_group, ierr)

    ! create a group and communicator for flow solver
    !call MPI_GROUP_EXCL(world_group, 1, proc_s, flow_group, ierr)
    call MPI_GROUP_EXCL(world_group, nElastic, proc_s, flow_group, ierr)
    call MPI_COMM_CREATE(MPI_COMM_WORLD, flow_group, flow_comm, ierr)
 
    !if (nnrank .ne. proc_s) then
    if (nnrank .le. 0 .or. nnrank .gt. nElastic) then
       call MPI_COMM_SIZE (flow_comm,  npes,  ierr)
       call MPI_GROUP_RANK(flow_group, nrank, ierr)

    endif
    print *, "Process ", nnrank, "of", nprocs, "IS GO!!"

  END SUBROUTINE PAR_Initialize

  SUBROUTINE AZTEC_Initialize

    use MPI_parameters
    use  AZ_parameters

    IMPLICIT NONE

    integer  ::  NProcAD

    NProcAD=npes/3

    PROC_AD_1_start=1
    PROC_AD_1_end=PROC_AD_1_start + NProcAD - 1
    PROC_AD_2_start=PROC_AD_1_end +1
    PROC_AD_2_end=PROC_AD_2_start + NProcAD - 1
    PROC_AD_3_start=PROC_AD_2_end +1
    PROC_AD_3_end=PROC_AD_3_start + NProcAD - 1

    CALL PAR_Allocate

    call az_set_proc_config_(proc_config, flow_comm)
    call az_read_update_(N_update,update,proc_config,NT,1,0)


  END SUBROUTINE AZTEC_Initialize
!--------------------------------------------------
   SUBROUTINE PAR_Allocate

    USE flow_parameters
    use MPI_parameters
    use  AZ_parameters

    NT=(NX-1)*(NY-1)*(NZ-1)
    narray=7*NT/npes
    nprocessors=npes


    ALLOCATE( proc_config(0:AZ_PROC_SIZE), options(0:AZ_OPTIONS_SIZE) )
    ALLOCATE( data_org(0:NT),update(0:NT), external(0:NT) )
    ALLOCATE( update_index(0:NT), extern_index(0:NT),bindx(0:narray) )
    ALLOCATE( N_updarray(0:nprocessors-1) )
    
    
    ALLOCATE( params(0:AZ_PARAMS_SIZE),status(0:AZ_STATUS_SIZE) )
    ALLOCATE( val(0:narray) )

    

    END SUBROUTINE PAR_Allocate

!---------------------------------------------------------------------

      SUBROUTINE PREPARE_SEND(NX,NY,NZ,U,USEND)

      IMPLICIT none
     
      INTEGER NX,NY,NZ 
      INTEGER I,J,K,L

      REAL*8 U(0:NX,0:NY,0:NZ),USEND((NX+2)*(NY+2)*(NZ+2))

      DO L=1,(NX+2)*(NY+2)*(NZ+2)
                i=mod(L,NX)
                j=mod(L/NX,NY)
                k=mod(L/NX/NY,NZ)
                USEND(L)=U(I,J,K)
      ENDDO

      END

!---------------------------------------------------------------------

      SUBROUTINE PREPARE_RECV(NX,NY,NZ,USEND,U)

      IMPLICIT none
     
        INTEGER NX,NY,NZ 
        INTEGER I,J,K,L

        REAL*8 U(0:NX,0:NY,0:NZ),USEND((NX+2)*(NY+2)*(NZ+2))

        DO L=1,(NX+2)*(NY+2)*(NZ+2)
                i=mod(L,NX)
                j=mod(L/NX,NY)
                k=mod(L/NX/NY,NZ)
                U(I,J,K)=USEND(L)
        ENDDO

        END

!        if(iter.gt.0) then

!        call MPI_BARRIER(MPI_COMM_WORLD,ierr) 
!
!
!        if(nrank.eq.proc_m) call PREPARE_SEND(NX+1,NY+1,NZ+1,u,usend)


!        call MPI_BCAST(usend,np,MPI_DOUBLE_PRECISION,PROC_M,MPI_COMM_WORLD, ierr)  


!        if(nrank.ne.proc_m) call PREPARE_RECV(NX+1,NY+1,NZ+1,usend,u)

!        print *,ierr,nrank

        
        

!    stop
