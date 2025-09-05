   MODULE MPI_parameters

   use global_parameters
   
    IMPLICIT NONE

    include "mpif.h"
 
    INTEGER  ::  nprocs, IERR,IPES,ierror,npes,nnrank,nrank
    INTEGER  ::  PROC_AD_1_start,PROC_AD_1_end
    INTEGER  ::  PROC_AD_2_start,PROC_AD_2_end
    INTEGER  ::  PROC_AD_3_start,PROC_AD_3_end
    integer  ::  istatus(MPI_STATUS_SIZE) 
    integer  ::  proc_m, proc_s(9),nElastic

    integer  ::  world_group, flow_group, flow_comm
 

   END MODULE MPI_parameters
!------------------------------------------------------

  MODULE AZ_parameters
   
    use global_parameters

    IMPLICIT NONE

    include "az_aztecf.h" 
    
!             See Aztec User's Guide for the variables that follow:

    integer  ::  NT,narray,nprocessors
    integer  ::  N_update,N_update_rank
    integer, DIMENSION(:), ALLOCATABLE :: proc_config, options,data_org,update
    integer, DIMENSION(:), ALLOCATABLE :: external,update_index,extern_index,bindx
    integer, DIMENSION(:), ALLOCATABLE :: N_updarray
    REAL(KIND=CGREAL), DIMENSION(:), ALLOCATABLE :: params,status,val
    REAL(KIND=CGREAL), DIMENSION(:), ALLOCATABLE :: b,xi,u_x
    REAL(KIND=CGREAL), DIMENSION(:), ALLOCATABLE :: RHS_V,init_guess
    REAL(KIND=CGREAL), DIMENSION(:,:), ALLOCATABLE :: RHS_P
    


   END MODULE AZ_parameters
!------------------------------------------------------



!   double precision b(0:narray),xi(0:narray),u_x(0:narray)
!    integer  ::   proc_config(0:AZ_PROC_SIZE), options(0:AZ_OPTIONS_SIZE)
!       double precision params(0:AZ_PARAMS_SIZE)
!       integer  ::   data_org(0:NT)
!       double precision status(0:AZ_STATUS_SIZE)
!       integer  ::   update(0:NT), external(0:NT)
!       integer  ::   update_index(0:NT), extern_index(0:NT)
!       integer  ::   bindx(0:narray)
!       double  precision val(0:narray)
!        integer N_update_rank,N_updarray(0:nprocessors-1)
