!---------------------------------------
!  SUBROUTINE open_probe_files()
!  SUBROUTINE read_probe_inputs()
!  SUBROUTINE write_probe_files()
!---------------------------------------
!
!---------------------------------------------

   SUBROUTINE open_probe_files()
    
    USE flow_parameters
    USE grid_arrays
    
    IMPLICIT NONE

    CHARACTER*9          :: probeFile
    CHARACTER*25         :: inProbeFile

    INTEGER :: m

!   Open files for Probe
    Print*, 'Open probe files ...'

    DO m = 1, nProbe
      probeFile = TRIM("probe_out")
      WRITE(inProbeFile,101) probeFile,m

      IF (nread==0) THEN
         OPEN(UNIT=ifuProbeOut+m-1,FILE=inProbeFile,FORM='formatted',ACTION="WRITE")

         !   Write Header
         WRITE(ifuProbeOut+m-1,1000) &
              iProbe(m),jProbe(m), kProbe(m), &
              xc(iProbe(m)),yc(jProbe(m)),zc(kProbe(m))
      ELSE
         OPEN(UNIT=ifuProbeOut+m-1,FILE=inProbeFile,FORM='formatted',POSITION='append',ACTION="WRITE")
      ENDIF
    END DO ! m

!   formats
101  FORMAT(a,'_',i3.3,'.dat')
1000 FORMAT('# probe data (time, u, v, w, p)',/, &
            '# icell ',I5,', jcell ',I5,', kcell ',I5,/, &
            '# x=',E13.5,', y=',E13.5,', z=',E13.5)

   END SUBROUTINE open_probe_files
!---------------------------------------------
   SUBROUTINE close_probe_files()
    
    USE flow_parameters
    USE grid_arrays

    IMPLICIT NONE

    INTEGER :: m

    DO m = 1, nProbe
      close(ifuProbeOut+m-1)
    END DO ! m

   END SUBROUTINE close_probe_files
!---------------------------------------------
   SUBROUTINE read_probe_inputs()

    USE flow_parameters

    IMPLICIT NONE

    INTEGER :: m

    OPEN(ifuProbeIn,FILE='probe_in.dat',STATUS='UNKNOWN')
    READ(ifuProbeIn,*)nProbe
!    PRINT*,'   nProbe = ',nProbe

    ALLOCATE(iProbe(nProbe))
    ALLOCATE(jProbe(nProbe))
    ALLOCATE(kProbe(nProbe))
    
!    PRINT*,'Reading probe_in.dat File'
    DO m= 1, nProbe
      READ(ifuProbeIn,*)iProbe(m),jProbe(m),kProbe(m)   
    ENDDO ! m

   END SUBROUTINE read_probe_inputs
!---------------------------------------------

!---------------------------------------------
   SUBROUTINE write_probe_files()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE boundary_arrays
    USE grid_arrays   
    USE usr_module    
    
    IMPLICIT NONE
    
    INTEGER :: i,j,k,m
    REAL(KIND=CGREAL) :: uProbe,vProbe,wProbe,pProbe
    REAL(KIND=CGREAL) :: uAverage, dAverage  ! H. Luo
    
    DO m= 1, nProbe
      i = iProbe(m)
      j = jProbe(m)
      k = kProbe(m)
      
      uProbe = u(i,j,k)
      vProbe = v(i,j,k) 
      wProbe = w(i,j,k)
      pProbe = p(i,j,k) !*density_fluid

      !WRITE(ifuProbeOut+m-1,1001) time,uProbe,vProbe,wProbe,pProbe

!-------
! H. Luo
!-------
      ! compute the volume flux rate through a yz plane
      xflux_rate = 0.0_CGREAL
      dAverage   = 0.0_CGREAL

      IF ( ndim == DIM_2D ) THEN 
        k = 1
        DO j =1, ny-1
          xflux_rate = xflux_rate + u(i,j,k)*dy(j)*(1-Iblank(i,j,k))
          dAverage   = dAverage   +          dy(j)*(1-Iblank(i,j,k))
        ENDDO
         
      ELSEIF ( ndim == DIM_3D ) THEN
        DO k =1, nz-1
        DO j =1, ny-1
          xflux_rate = xflux_rate + u(i,j,k)*dy(j)*dz(k)*(1-Iblank(i,j,k))
          dAverage   = dAverage   +          dy(j)*dz(k)*(1-Iblank(i,j,k))
        ENDDO
        ENDDO
      ENDIF

      uAverage   =  xflux_rate / dAverage
      WRITE(ifuProbeOut+m-1,1001) time,uProbe,vProbe,wProbe,pProbe, xflux_rate, uAverage
      !WRITE(*,              1001) time,uProbe,vProbe,wProbe,pProbe, xflux_rate
    ENDDO ! m  

1001 FORMAT(F16.5, 6E15.5)   ! H. Luo
!1001 FORMAT(1PE14.7, 5E18.7)

   END SUBROUTINE write_probe_files
!-------------------------------------------   
