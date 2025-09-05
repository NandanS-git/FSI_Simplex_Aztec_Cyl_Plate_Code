!------------------------------------------------------------------------------
   SUBROUTINE set_iblank_body_fast()
!------------------------------------------------------------------------------
    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USE GCM_arrays

    IMPLICIT NONE

    INTEGER, PARAMETER :: UNDECIDED_VALUE = 100000

    INTEGER           :: i,j,k,m,iBody,m_theta,m_phi,np,num_fresh,num_dead,inside
    INTEGER           :: cMarker,cElement,nBodySelect
    INTEGER           :: ii,jj,kk
    INTEGER           :: iMin,iMax,jMin,jMax,kMin,kMax
    INTEGER           :: iCellMin,iCellMax,jCellMin,jCellMax,kCellMin,kCellMax
    INTEGER           :: scanRange,sumIblank,tmpIblank
    INTEGER           :: iBeg,jBeg,kBeg
    INTEGER           :: iErr,nLevelRefine,nSubDiv
    INTEGER           :: iclock1,iclock2,iclock3,iclock4,iclock5,iclock6,clock_rate
    INTEGER           :: iVert,mVert1,mVert2,mVert3,nVertTot
    INTEGER           :: iTri,jTri,kTri
    INTEGER           :: cElement2,nBodySelect2,tmpIblank2
    INTEGER, ALLOCATABLE, DIMENSION(:,:,:) :: iblankUndecided, iblankTemp
    REAL(KIND=CGREAL) :: rad,theta,phi,x_prime,y_prime,z_prime
    REAL(KIND=CGREAL) :: distMarker,distElement,dMin,dotNorm,dMinUnstruc
    REAL(KIND=CGREAL) :: xBM,yBM,zBM, xP, yP, zP
    REAL(KIND=CGREAL) :: xTemp,yTemp,zTemp
    REAL(KIND=CGREAL) :: lenGridMin,lenElemMax,ratioElemGrid,checkDist
    REAL(KIND=CGREAL) :: rSubDivInv,uTri,vTri,wTri
    REAL(KIND=CGREAL) :: dMinUnstruc0,dMinUnstruc1,dMinUnstruc2,dMinUnstruc3
    REAL(KIND=CGREAL) :: dotNorm1,dotNorm2,dotNorm3
    REAL(KIND=CGREAL) :: xBoundMax,xBoundMin,yBoundMax,yBoundMin,&
                         zBoundMax,zBoundMin
    REAL(KIND=CGREAL) :: xElem,yElem,zElem
    REAL(KIND=CGREAL) :: distMin1,distMin2
    REAL(KIND=CGREAL) :: distxBoundMin,distxBoundMax
    REAL(KIND=CGREAL) :: distyBoundMin,distyBoundMax
    REAL(KIND=CGREAL) :: distzBoundMin,distzBoundMax
    REAL(KIND=CGREAL), DIMENSION(3) :: delta,lenElem,lenGrid 
    REAL(KIND=CGREAL), DIMENSION(3) :: xVert,yVert,zVert
 
! ============================================================================
!   Initialize values
! ============================================================================

    num_fresh  = 0
    num_dead   = 0
    bodyNum(:,:,:) = 0

    !fresh_cell = 0
 
! ============================================================================
!   Allocate local iblank array
! ============================================================================

    ALLOCATE(iblankUndecided(0:nx+1,0:ny+1,0:nz+1),STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) &
       'set_iblank_body_fast: Memory Allocation Error for iblankUndecided'
      STOP
    ENDIF ! ierr 
  
    ALLOCATE(iblankTemp(0:nx+1,0:ny+1,0:nz+1),STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) &
       'set_iblank_body_fast: Memory Allocation Error for iblankTemp'
      STOP
    ENDIF ! ierr 

    iblankUndecided = 0
    iblankTemp      = 0
    
! ============================================================================
!   Initialize iblank to undecided value over all bodies in domain
! ============================================================================

!    iblank = 0
! DEBUG
!   FMN: To test is all iblanks are being filled.
!     iblank = -20*UNDECIDED_VALUE
! END DEBUG

    SELECT CASE (nDim)
      CASE (DIM_2D)
        k=1
        DO j=0,ny
        DO i=0,nx
          iblankUndecided(i,j,k) = UNDECIDED_VALUE
        END DO ! i
        END DO ! j
      CASE (DIM_3D)
        DO k=0,nz
        DO j=0,ny
        DO i=0,nx
          iblankUndecided(i,j,k) = UNDECIDED_VALUE
        END DO ! i
        END DO ! j
        END DO ! k
    END SELECT ! nDim

! ============================================================================
!   Loop over all bodies in domain and body surface elements
!   Find the points outside the domain
!   by Fang-Bao Tian
! ============================================================================
    Flag_outside_Marker=0

    DO iBody=1,nBody
      DO m=1,totNumTriElem(iBody)
         mVert1    = triElemNeig(1,m,iBody)
         mVert2    = triElemNeig(2,m,iBody)
         mVert3    = triElemNeig(3,m,iBody)

         xElem     = triElemCentx(m,iBody)
         yElem     = triElemCenty(m,iBody)
         zElem     = triElemCentz(m,iBody)

         xVert(1)  = xBodyMarker(mVert1,iBody)
         yVert(1)  = yBodyMarker(mVert1,iBody)
         zVert(1)  = zBodyMarker(mVert1,iBody)

         xVert(2)  = xBodyMarker(mVert2,iBody)
         yVert(2)  = yBodyMarker(mVert2,iBody)
         zVert(2)  = zBodyMarker(mVert2,iBody)

         xVert(3)  = xBodyMarker(mVert3,iBody)
         yVert(3)  = yBodyMarker(mVert3,iBody)
         zVert(3)  = zBodyMarker(mVert3,iBody)        

         IF ( ( xVert(1) <= x(1 +0)  .or. xVert(2) <= x(1 +0)          &
                                     .or. xVert(3) <= x(1 +0)  ) .OR.  &
              ( xVert(1) >= x(nx-0)  .or. xVert(2) >= x(nx-0)         &
                                     .or. xVert(3) >= x(nx-0) ) .OR.  &
              ( yVert(1) <= y(1 +0)  .or. yVert(2) <= y(1 +0)          &
                                     .or. yVert(3) <= y(1 +0)  ) .OR.  &
              ( yVert(1) >= y(ny-0)  .or. yVert(2) >= y(ny-0)         &
                                     .or. yVert(3) >= y(ny-0) ) .OR.  &
              ( zVert(1) <= z(1 +0)  .or. zVert(2) <= z(1 +0)          &
                                     .or. zVert(3) <= z(1 +0)  ) .OR.  &
              ( zVert(1) >= z(nz-0)  .or. zVert(2) >= z(nz-0)         &
                                     .or. zVert(3) >= z(nz-0) )     ) then
            Flag_outside_Marker(mVert1,iBody)=1
            Flag_outside_Marker(mVert2,iBody)=1
            Flag_outside_Marker(mVert3,iBody)=1
         endif
      Enddo
    Enddo


! ============================================================================
!   Loop over all bodies in domain and body surface elements
! ============================================================================

    CALL system_clock(iclock1)
    DO iBody=nBody,1,-1
      ! skip the MEMBRANE-type bodies
      ! if(unstruc_surface_type(iBody) == MEMBRANE) cycle
      
      DO m=1,totNumTriElem(iBody)

! ******************************************************************************
!       Extract cell indices and vertices of triangular element
! ******************************************************************************

         mVert1    = triElemNeig(1,m,iBody)
         mVert2    = triElemNeig(2,m,iBody)
         mVert3    = triElemNeig(3,m,iBody)

         xElem     = triElemCentx(m,iBody)
         yElem     = triElemCenty(m,iBody)
         zElem     = triElemCentz(m,iBody)

         xVert(1)  = xBodyMarker(mVert1,iBody)
         yVert(1)  = yBodyMarker(mVert1,iBody)
         zVert(1)  = zBodyMarker(mVert1,iBody)

         xVert(2)  = xBodyMarker(mVert2,iBody)
         yVert(2)  = yBodyMarker(mVert2,iBody)
         zVert(2)  = zBodyMarker(mVert2,iBody)

         xVert(3)  = xBodyMarker(mVert3,iBody)
         yVert(3)  = yBodyMarker(mVert3,iBody)
         zVert(3)  = zBodyMarker(mVert3,iBody)

! ******************************************************************************
!        cycle if element is outside computational domain
! ******************************************************************************

!         IF ( ( xVert(1) <= x(1)  .AND. xVert(2) <= x(1)          &
!                                  .AND. xVert(3) <= x(1)  ) .OR.  &
!              ( xVert(1) >= x(nx) .AND. xVert(2) >= x(nx)         &
!                                  .AND. xVert(3) >= x(nx) ) .OR.  &
!              ( yVert(1) <= y(1)  .AND. yVert(2) <= y(1)          &
!                                  .AND. yVert(3) <= y(1)  ) .OR.  &
!              ( yVert(1) >= y(ny) .AND. yVert(2) >= y(ny)         &
!                                  .AND. yVert(3) >= y(ny) ) .OR.  &
!              ( zVert(1) <= z(1)  .AND. zVert(2) <= z(1)          &
!                                  .AND. zVert(3) <= z(1)  ) .OR.  &
!              ( zVert(1) >= z(nz) .AND. zVert(2) >= z(nz)         &
!                                  .AND. zVert(3) >= z(nz) )     ) CYCLE
! -- H. Luo. I think it's necessary to check the body surface elements at
!            the outer domain boundary.
!
!           IF (     Flag_outside_Marker(mVert1,iBody)==1 
!               .or. Flag_outside_Marker(mVert2,iBody)==1 
!               .or. Flag_outside_Marker(mVert3,iBody)==1)CYCLE      !by Fang-Bao



! ******************************************************************************
!        Find all cells within the bounding box of the vertices  
!        for each element
! ******************************************************************************

!DEBUG

!   IF (m == 1993) THEN

!write(455,*)  iBody,m
!write(455,*)  xVert(1), xVert(2) , xVert(3)
!write(455,*)  yVert(1), yVert(2) , yVert(3)
!write(455,*)  zVert(1), zVert(2) , zVert(3)

!   ENDIF
! END DEBUG


         xBoundMin = MINVAL(xVert(1:3))
         xBoundMax = MAXVAL(xVert(1:3))

         yBoundMin = MINVAL(yVert(1:3))
         yBoundMax = MAXVAL(yVert(1:3))

         zBoundMin = MINVAL(zVert(1:3))
         zBoundMax = MAXVAL(zVert(1:3))


         ! extend the search box for membrane-type structure
         if(unstruc_surface_type(iBody) == MEMBRANE) then
            xBoundMin = xBoundMin - membrane_tkns/2.0_CGREAL
            xBoundMax = xBoundMax + membrane_tkns/2.0_CGREAL
            yBoundMin = yBoundMin - membrane_tkns/2.0_CGREAL
            yBoundMax = yBoundMax + membrane_tkns/2.0_CGREAL
            zBoundMin = zBoundMin - membrane_tkns/2.0_CGREAL
            zBoundMax = zBoundMax + membrane_tkns/2.0_CGREAL
         endif

!DEBUG
 !        WRITE(*,*)'iBody,m = ',iBody,m
 !        WRITE(*,*)'xBoundMin-Max =',xBoundMin,xBoundMax
 !        WRITE(*,*)'yBoundMin-Max =',yBoundMin,yBoundMax
 !        WRITE(*,*)'zBoundMin-Max =',zBoundMin,zBoundMax
 !        WRITE(*,*)'xMin-Max     =',MINVAL(x(1:nx)),MAXVAL(x(1:nx))
 !        WRITE(*,*)'yMin-Max     =',MINVAL(y(1:ny)),MAXVAL(y(1:ny))
 !        WRITE(*,*)'zMin-Max     =',MINVAL(z(1:nz)),MAXVAL(z(1:nz))
!END DEBUG

         iCellMin = 0
         iCellMax = 0
         jCellMin = 0
         jCellMax = 0
         kCellMin = 0
         kCellMax = 0

! ******************************************************************************
!        i-direction 
! ******************************************************************************

         iMin = 0
         iMax = nx
         DO i = iMin, iMax-1
           IF ( (xc(i)-xBoundMin)*(xc(i+1)-xBoundMin) < 0.0_CGREAL ) &
              iCellMin = i
           IF ( (xc(i)-xBoundMax)*(xc(i+1)-xBoundMax) < 0.0_CGREAL ) &
              iCellMax = i+1
         ENDDO
         IF (iCellMin == 0 )                    iCellMin = 1
         IF (iCellMax == 0 .OR. iCellMax == nx) iCellMax = nx-1

! ******************************************************************************
!        j-direction 
! ******************************************************************************

         jMin = 0
         jMax = ny
         DO j = jMin, jMax-1
           IF ( (yc(j)-yBoundMin)*(yc(j+1)-yBoundMin) < 0.0_CGREAL ) &
              jCellMin = j
           IF ( (yc(j)-yBoundMax)*(yc(j+1)-yBoundMax) < 0.0_CGREAL ) &
              jCellMax = j+1
         ENDDO
!DEBUG
!  IF (m == 1993) THEN
!write(455,*)  iBody,m
!write(455,*)  jCellMin,jCellMax
!   ENDIF
! END DEBUG

         IF (jCellMin == 0 )                    jCellMin = 1
         IF (jCellMax == 0 .OR. jCellMax == ny) jCellMax = ny-1


! ******************************************************************************
!        k-direction 
! ******************************************************************************

         SELECT CASE (nDim)
           CASE (DIM_2D)
             kCellMin = 1
             kCellMax = nz-1

           CASE (DIM_3D)

            kMin = 0
            kMax = nz
            DO k = kMin, kMax-1
              IF ( (zc(k)-zBoundMin)*(zc(k+1)-zBoundMin) < 0.0_CGREAL ) &
              kCellMin = k
              IF ( (zc(k)-zBoundMax)*(zc(k+1)-zBoundMax) < 0.0_CGREAL ) &
              kCellMax = k+1
            ENDDO
            IF (kCellMin == 0 ) kCellMin = 1
            IF (kCellMax == 0 .OR. kCellMax == nz) kCellMax = nz-1

         END SELECT ! nDim

! DEBUG
!      WRITE(*,*) ' m   = ',m
!      WRITE(*,*) 'iCellMin-Max = ',iCellMin,iCellMax
!      WRITE(*,*) 'jCellMin-Max = ',jCellMin,jCellMax
!      WRITE(*,*) 'kCellMin-Max = ',kCellMin,kCellMax
!END DEBUG

! ******************************************************************************
!        set iblankUndecided to NEGATIVE undecided value for the ring 
!            of cells extracted. Also save bodyNum
! ******************************************************************************

         DO k = kCellMin, kCellMax
         DO j = jCellMin, jCellMax
         DO i = iCellMin, iCellMax
              iblankUndecided(i,j,k)  = -UNDECIDED_VALUE
         END DO ! i 
         END DO ! j 
         END DO ! k 

      END DO ! m
    END DO ! iBody
    CALL system_clock(iclock3)

! ============================================================================
!   Loop over cells whose iblank is -UNDECIDED_VALUE for unstructured surfaces
!    invoking dot normal algorithm 
! ============================================================================

    CALL system_clock(iclock4)
    SELECT CASE(nDim)
      CASE (DIM_2D)
        kMin=1
        kMax=1

      CASE (DIM_3D)
        kMin=1
        kMax=nz-1
    END SELECT ! nDim

    DO k=kMin,kMax
    DO j=1,ny-1
    DO i=1,nx-1

      tmpiblank    = 0
      xP = xc(i)
      yP = yc(j)
      zP = zc(k)

      IF ( iblankUndecided(i,j,k) == -UNDECIDED_VALUE ) THEN
! ******************************************************************************
!       Search for vertex closest to cells in band
!       Extract the elements that share that vertex
!       Drop the normal and find BI point
!       Check if normal intercept lies inside closest triangular element
!       Authors: Fady and Rajat Oct 18,2005
! ******************************************************************************
        DO iBody = nBody,1,-1

          ! set a finite thickness for the MEMBRANE-type bodies
          IF(unstruc_surface_type(iBody) == MEMBRANE) THEN

            CALL GCM_Calc_BodyIntercept_Unstruc(iBody, i, j, k, xP, yP, zP, xBM, yBM, zBM, &
                                                cElement)

            distElement = SQRT( (xP-xBM)**2 + (yP-yBM)**2 + (zP-zBM)**2)
            !write(*,'(I5,8F12.5)')n,xP,yP,zP,xBM,yBM,zBM,distElement

            IF (distElement < membrane_tkns/2.0_CGREAL) THEN
               iblankTemp(i,j,k)  = 1
               bodyNum(i,j,k)     = iBody
               !write(*,'(I5,8F12.5)')n,xP,yP,zP,xBM,yBM,zBM,distElement
               GOTO 888
            ENDIF
          ELSE  !if(unstruc_ ...
            ! for other solid bodies, check the dot product with the surface
            ! normal.
            CALL search_vertex_dotNorm(iBody,i,j,k,cElement,dotNorm)

            IF (dotNorm >= 0.0_CGREAL) THEN
              iblankTemp(i,j,k)  = 1
              bodyNum(i,j,k)     = iBody
              GOTO 888
            ENDIF
          ENDIF  !if(unstruc_ ...
        ENDDO

        iblankTemp(i,j,k)  = 0

888 CONTINUE

      END IF ! iblankUndecided

    ENDDO ! i
    ENDDO ! j
    ENDDO ! k
    CALL system_clock(iclock5)

!iblank = iblankundecided/UNDECIDED_VALUE
!print*,sum(iblank(25,25,20:40))
!call write_dump
!stop

!DEBUG
!    write(921,*)'VARIABLES="X","Y","Z","IBUNDEC","IBLANK", "BodyNum"'
!    write(921,*)'ZONE F=POINT, I=',nx-1,', J=',ny-1,' ,K=',nz-1
!    do k=1,nz-1
!    do j=1,ny-1
!    do i=1,nx-1
!      write(921,'(3(3X,1PE12.5),3(3X,I10))')xc(i),yc(j),zc(k),iblankUndecided(i,j,k),iblankTemp(i,j,k),bodyNum(i,j,k)
!       write(921,'(3(3X,  I10  ),3(3X,I10))')   i ,   j ,   k, iblankUndecided(i,j,k),iblankTemp(i,j,k),bodyNum(i,j,k)
!    enddo
!    enddo
!    enddo
!DEBUG

! ============================================================================
!   Set undecided iblank values outside the ring of cells for body
!    by searching horizontal, similar to a ray tracing routine. 
!    Set iblank value at grid cell by searching for first DECIDED VALUE
!    Move along i-direction, j-direction, then k-direction
! ============================================================================

! ******************************************************************************
!   i-direction 
! ******************************************************************************

    CALL system_clock(iclock6)
    iBeg = 0
    DO k=kMin,kMax
    DO j=1,ny-1
      initLoopI: DO ii=1,nx
          IF ( iblankUndecided(ii,j,k) == UNDECIDED_VALUE ) CYCLE
            iblankTemp(iBeg,j,k) = iblankTemp(ii,j,k)
               bodyNum(iBeg,j,k) =    bodyNum(ii,j,k)   
            EXIT initLoopI
      END DO  initLoopI
    END DO ! j
    END DO ! k

    DO i=1,nx
      DO k=kMin,kMax
      DO j=1,ny-1
        IF ( iblankUndecided(i,j,k) /= UNDECIDED_VALUE ) CYCLE
            iblankTemp(i,j,k)  = iblankTemp(i-1,j,k)
            IF (iblankTemp(i,j,k)==1) bodyNum(i,j,k)     = bodyNum(i-1,j,k)
      END DO ! j
      END DO ! k
    END DO ! i

!DEBUG
!    write(922,*)'VARIABLES="X","Y","Z","IBUNDEC","IBLANK", "BodyNum"'
!    write(922,*)'ZONE F=POINT, I=',nx-1,', J=',ny-1,' ,K=',nz-1
!    do k=1,nz-1
!    do j=1,ny-1
!    do i=1,nx-1
!       write(922,'(3(3X,  I10  ),3(3X,I10))')   i ,   j ,   k, iblankUndecided(i,j,k),iblankTemp(i,j,k),bodyNum(i,j,k)
!    enddo
!    enddo
!    enddo
!DEBUG

! ******************************************************************************
!   j-direction 
! ******************************************************************************

    jBeg = 0
    DO k=kMin,kMax
    DO i=1,nx-1
      initLoopJ: DO jj=1,ny
          IF ( iblankUndecided(i,jj,k) == UNDECIDED_VALUE ) CYCLE
          iblankTemp(i,jBeg,k) = iblankTemp(i,jj,k)
          bodyNum(i,jBeg,k)    = bodyNum(i,jj,k) 
          EXIT initLoopJ
      END DO  initLoopJ
    END DO ! i
    END DO ! k

    DO j=1,ny
      DO k=kMin,kMax
      DO i=1,nx-1
        IF ( iblankUndecided(i,j,k) /= UNDECIDED_VALUE ) CYCLE
        iblankTemp(i,j,k) = iblankTemp(i,j-1,k)
        IF (iblankTemp(i,j,k)==1) bodyNum(i,j,k)    = bodyNum(i,j-1,k)
      END DO ! i
      END DO ! k
    END DO ! j

! ******************************************************************************
!   k-direction 
! ******************************************************************************

    IF (nDim == DIM_3D) THEN
      kBeg = 0
      DO j=1,ny-1
      DO i=1,nx-1
        initLoopK: DO kk=kMin,kMax+1
          IF ( iblankUndecided(i,j,kk) == UNDECIDED_VALUE ) CYCLE
            iblankTemp(i,j,kBeg)  = iblankTemp(i,j,kk)
            bodyNum(i,j,kBeg)     = bodyNum(i,j,kk)
            EXIT initLoopK
        END DO  initLoopK
      END DO ! i
      END DO ! j

      DO k=kMin,kMax+1
        DO j=1,ny-1
        DO i=1,nx-1
          IF ( iblankUndecided(i,j,k) /= UNDECIDED_VALUE ) CYCLE
          iblankTemp(i,j,k)  = iblankTemp(i,j,k-1)
          IF (iblankTemp(i,j,k)==1) bodyNum(i,j,k)     = bodyNum(i,j,k-1)
        END DO ! i
        END DO ! j
      END DO   ! k

    ENDIF !nDim

!DEBUG
!    write(924,*)'VARIABLES="X","Y","Z","IBUNDEC","IBLANK", "BodyNum"'
!    write(924,*)'ZONE F=POINT, I=',nx-1,', J=',ny-1,' ,K=',nz-1
!    do k=1,nz-1
!    do j=1,ny-1
!    do i=1,nx-1
!       write(924,'(3(3X,  I10  ),3(3X,I10))')   i ,   j ,   k, iblankUndecided(i,j,k),iblankTemp(i,j,k),bodyNum(i,j,k)
!    enddo
!    enddo
!    enddo
!DEBUG

! ============================================================================
!   Extend iblank for 2D simulations 
! ============================================================================

    IF (nDim == DIM_2D) THEN
      DO k=kMin+1,nz
      DO j=1,ny-1
      DO i=1,nx-1
        iblankTemp(i,j,k)  = iblankTemp(i,j,1)
        IF ( iblankTemp(i,j,k) == 1 ) bodyNum(i,j,k) = bodyNum(i,j,1)
      END DO !i
      END DO !j
      END DO !k
    END IF ! nDim

    DO k=1,nz-1
    DO j=1,ny-1
    DO i=1,nx-1
          IF  ( iblankTemp(i,j,k) == 1 ) THEN
            IF ( iblank(i,j,k) == 0  .AND. ntime > ntime_start+1 ) THEN
               !WRITE(ifuFreshCellOut,*)ntime,i,j,k,'   --- dead cell'

               num_dead     = num_dead+1
            ENDIF
          ENDIF
          IF  ( iblankTemp(i,j,k) == 0 ) THEN
            IF ( iblank(i,j,k) == 1 .AND. ntime > 1 ) THEN
              !fresh_cell(i,j,k)=  1
              !bodyNum(i,j,k)   = bodyNum(i,j,k)  ! this is done to show that this array has correct value
              num_fresh        = num_fresh+1

              !WRITE(ifuFreshCellOut,*)ntime,i,j,k,'   --- fresh cell'
            ENDIF
          ENDIF
        iblank(i,j,k)  = iblankTemp(i,j,k)
    END DO ! i
    END DO ! j
    END DO   ! k

    nDead  = num_dead                                
    if(boundary_formulation == SSM_METHOD ) nFresh = num_fresh  !

!    IF (MOD(ntime,nmonitor)==0) THEN
!      PRINT*,'Number of Dead  Cells = ',num_dead
!      PRINT*,'Number of Fresh Cells = ',num_fresh
!    ENDIF ! ntime

    CALL system_clock(iclock2,clock_rate)
!    IF ( ntime==1           .OR. &
!         ntime==ntime_start .OR. &
!         MOD(ntime,nmonitor) == 0 )  THEN
!      WRITE(*,*) 'CPU Time for Fast Initial Iblank = ',&
!      REAL(iclock2-iclock1,KIND=CGREAL)/REAL(clock_rate,KIND=CGREAL)
!      WRITE(*,*) '    CPU Time for Initial Setup = ',&
!      REAL(iclock3-iclock1,KIND=CGREAL)/REAL(clock_rate,KIND=CGREAL)
!      WRITE(*,*) '    CPU Time for dotNorm = ',&
!      REAL(iclock5-iclock4,KIND=CGREAL)/REAL(clock_rate,KIND=CGREAL)
!      WRITE(*,*) '    CPU Time for Filling Iblank = ',&
!      REAL(iclock2-iclock6,KIND=CGREAL)/REAL(clock_rate,KIND=CGREAL)

       !WRITE(*,*) 'SUM of IBLANK = ', sum(IBLANK(1:nx-1,1:ny-1,1:nz-1))
!    END IF ! ntime

! ============================================================================
!   Deallocate local iblank array
! ============================================================================

    DEALLOCATE(iblankUndecided,STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) & 
       'set_iblank_body_fast: Memory Deallocation Error for iblankUndecided'
      STOP
    ENDIF ! iErr
    DEALLOCATE(iblankTemp,STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) & 
       'set_iblank_body_fast: Memory Deallocation Error for iblankTemp'
      STOP
    ENDIF ! iErr
    
   END SUBROUTINE set_iblank_body_fast

!------------------------------------------------------------------------------
   SUBROUTINE search_vertex_dotNorm(iBody,iCell,jCell,kCell,&
                                    closestElement,dotNorm)
!------------------------------------------------------------------------------

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE flow_arrays
    USE boundary_arrays
    USE GCM_arrays

    IMPLICIT NONE

!... parameters

    INTEGER, INTENT(IN)             :: iBody,iCell,jCell,kCell
    INTEGER, INTENT(OUT)            :: closestElement
    REAL(KIND=CGREAL) , INTENT(OUT) :: dotNorm

!... loop variables

    INTEGER :: m,n,nc
    
!... local variables
 
    INTEGER, PARAMETER       :: NSIZE = 1000
    INTEGER, PARAMETER       :: MSIZE = 20
    INTEGER,           DIMENSION(:),ALLOCATABLE   :: NeighElemInd
    REAL(KIND=CGREAL), DIMENSION(:),ALLOCATABLE   :: distMarkerS

    INTEGER                  :: iErr,nBodySelect,numNeighElement
    INTEGER                  :: elemInd,node1,node2,node3,nMarker
    INTEGER                  :: nCheck
    INTEGER,DIMENSION(1)     :: iDummy(1)
    INTEGER                  :: shortestProbe
    INTEGER,DIMENSION(1:MSIZE) :: cElement,closestVert


    REAL(KIND=CGREAL)        :: xCell,yCell,zCell
    REAL(KIND=CGREAL)        :: dMin,dsIntercept,xM,yM,zM
    REAL(KIND=CGREAL)        :: areaDiffMin
    REAL(KIND=CGREAL)        :: distBIElem, distBIElemMin
    REAL(KIND=CGREAL)        :: planeConst,distanceToPlane,distPointToPlane
    REAL(KIND=CGREAL)        :: side12,side23,side31,side14,side24,side34
    REAL(KIND=CGREAL)        :: area123,area124,area234,area314
    REAL(KIND=CGREAL)        :: semiPerimeter123,semiPerimeter124,semiPerimeter234,semiPerimeter314
    REAL(KIND=CGREAL)        :: epsiArea,areaDiff
    REAL(KIND=CGREAL)        :: xBI, yBI, zBI
    REAL(KIND=CGREAL)        :: xBITemp, yBITemp, zBITemp
    REAL(KIND=CGREAL),DIMENSION(3) :: xVert, yVert, zVert
    REAL(KIND=CGREAL),DIMENSION(1:MSIZE) :: xBIT,yBIT,zBIT,dist
    REAL(KIND=CGREAL)        :: xNorm,yNorm,zNorm,xCG,yCG,zCG    
!******************************************************************************

    xCell = xc(iCell)
    yCell = yc(jCell)
    zCell = zc(kCell)

    dotNorm = -1.0_CGREAL

    nMarker = nPtsBodyMarker(iBody)

! NCheck:  Number of closesest nodes to check
! and also CPU time for finding body intercept.

    nCheck = 1

    IF (nCheck > MSIZE) THEN
       PRINT*,'nCheck in GCM_calc_bodyIntercept_Unstruc is limited to', MSIZE
       PRINT*,'Increase array size'
       STOP
    ENDIF

! ============================================================================
!   Allocate local array 
! ============================================================================

    ALLOCATE(distMarkerS(nMarker),STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) &
       'search_vertex_dotNorm: Memory Allocation Error for distMarker'
      STOP
    ENDIF ! ierr

    ALLOCATE(NeighElemInd(NSIZE),STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) &
       'search_vertex_dotNorm: Memory Allocation Error for NeighElemInd'
      STOP
    ENDIF ! ierr 

! ============================================================================
!   Get closestMarker for cell 
! ============================================================================

    dMin = 1.0E+16_CGREAL

    DO m = 1, nMarker
      xM = xBodyMarker(m,iBody)
      yM = yBodyMarker(m,iBody)
      zM = zBodyMarker(m,iBody)
      distMarkerS(m) = (xM-xCell)**2 + (yM-yCell)**2 + (zM-zCell)**2

!     if(Flag_outside_Marker(m,iBody)==1)distMarkerS(m)=1.0E3_CGREAL  !by Fang-Bao Tian
    ENDDO ! m

    DO nc = 1,NCheck
        iDummy                        = MINLOC(distMarkerS(1:nMarker))
        closestVert(nc)               = iDummy(1)
        distMarkerS(closestVert(nc))   = 1.0E20_CGREAL
    ENDDO


! ============================================================================
!   Find elements that share closest node/marker
! ============================================================================

    DO nc = 1, NCheck

    numNeighElement = 0
    DO m=1,totNumTriElem(iBody)
       IF ( triElemNeig(1,m,iBody) == closestVert(nc) .OR. &
            triElemNeig(2,m,iBody) == closestVert(nc) .OR. &
            triElemNeig(3,m,iBody) == closestVert(nc)      ) THEN
          numNeighElement               = numNeighElement + 1
          NeighElemInd(numNeighElement) = m
       ENDIF
    ENDDO ! m

! ============================================================================
!   Trap error if array NeighElemenInd overflows 
! ============================================================================

    IF ( numNeighElement > NSIZE ) THEN
      WRITE(STDOUT,*) &
       'search_vertex_dotNorm: Memory Overflow Error for NeighElemInd'
      WRITE(STDOUT,*) ' Allocated size = ',NSIZE
      WRITE(STDOUT,*) ' Current size   = ',numNeighElement
      WRITE(STDOUT,*) ' Aborting Run'

      STOP
    ENDIF ! NeighElemInd

! ============================================================================
!   Check which element contains normal intercept
! ============================================================================

    distBIElemMin = 1.0E+16_CGREAL
    areaDiffMin   = 1.0E+16_CGREAL
    epsiArea      = 1.0E-3_CGREAL

    closestElement = 0

    DO n = 1,numNeighElement
     elemInd = NeighElemInd(n)

     node1   = triElemNeig(1,elemInd,iBody)
     node2   = triElemNeig(2,elemInd,iBody)
     node3   = triElemNeig(3,elemInd,iBody)

     xVert(1)  = xBodyMarker(node1,iBody)
     yVert(1)  = yBodyMarker(node1,iBody)
     zVert(1)  = zBodyMarker(node1,iBody)

     xVert(2)  = xBodyMarker(node2,iBody)
     yVert(2)  = yBodyMarker(node2,iBody)
     zVert(2)  = zBodyMarker(node2,iBody)

     xVert(3)  = xBodyMarker(node3,iBody)
     yVert(3)  = yBodyMarker(node3,iBody)
     zVert(3)  = zBodyMarker(node3,iBody)

     xNorm     = triElemNormx(elemInd,iBody)
     yNorm     = triElemNormy(elemInd,iBody)
     zNorm     = triElemNormz(elemInd,iBody)

! ******************************************************************************
! equation of plane (note our normals are unit normals)
!     
!  n  x + n  y + n  z + planeConst = 0
!   x         y      z
! ******************************************************************************

     planeConst=- xNorm*xVert(1) &
                - yNorm*yVert(1) &
                - zNorm*zVert(1)

! ******************************************************************************
! Compute coordinates of normal intercept
!      
! Consider point Po = (xo,yo,zo)  not on plane
!   and  point   P1 = (x1,y1,z1)  on the plane
!                                                               ^
! equation of line through Po normal to plane is  P(s) = Po + s n
!      
! normal distance from Po to Plane is given by
!            ^                               ^         ^ ^
!            n. ( P(s) - P1 ) = 0   => so = -n.(Po-P1)/n.n                     ^ ^
!                                         = -(n xo + n yo + n zo + planeConst)/n.n
!                                              x      y      z
!
!                                                 ^
!   subsequently normal intersection point = Po + so n  
!                   
! ******************************************************************************

     distanceToPlane = -(  xNorm*xCell  &
                         + yNorm*yCell  &
                         + zNorm*zCell  &
                         + planeConst )

     xBITemp = xCell + xNorm*distanceToPlane
     yBITemp = yCell + yNorm*distanceToPlane
     zBITemp = zCell + zNorm*distanceToPlane
                
! ******************************************************************************
!    Check if BI inside the triangle of the surface element
!     through area differences
! ******************************************************************************
    
     CALL check_BIInsideTriangle(xVert,yVert,zVert,xNorm,yNorm,zNorm,       &
                                 xBITemp,yBITemp,zBITemp,area123,areaDiff)

!!!!!!!!!!!!!!!!!!!!
!    IF (iCell == 1 .and. jCell == 1 .and. kCell == 1) then
!   IF (iCell == 42 .and. jCell == 47 .and. kCell == 91) then
!      WRITE(355,*)'ZONE'
!      WRITE(355,*)xBodyMarker(node1,iBody),yBodyMarker(node1,iBody),zBodyMarker(node1,iBody)
!      WRITE(355,*)xBodyMarker(node2,iBody),yBodyMarker(node2,iBody),zBodyMarker(node2,iBody)
!      WRITE(355,*)xBodyMarker(node3,iBody),yBodyMarker(node3,iBody),zBodyMarker(node3,iBody)
!      WRITE(355,*)xBodyMarker(node1,iBody),yBodyMarker(node1,iBody),zBodyMarker(node1,iBody)
!      WRITE(355,*)'ZONE'
!      WRITE(355,*)xCell,yCell,zCell
!      WRITE(355,*)xBItemp,yBItemp,zBItemp
!      WRITE(356,*) 'n,elemInd,areaDiff,area123 = ',n,elemInd,areadiff,area123
!   ENDIF
!!!!!!!!!!!!!!!!!!!!!

!--------------------------------------------------------------------------
!    Select closest Elem and BI coordinates:
!     If BI falls inside the element use that
!     Else Base the selection on the minimum distance 
!       between BI and either the norm to closest side or vertices of side
!--------------------------------------------------------------------------

     IF ( ABS(areaDiff) < epsiArea*area123) THEN
        xBI = xBITemp
        yBI = yBITemp
        zBI = zBITemp
        closestElement = elemInd
        dist(nc) = 0.0_CGREAL
        GOTO 999
     ELSE

        xCG       = triElemCentx(elemInd,iBody)
        yCG       = triElemCenty(elemInd,iBody)
        zCG       = triElemCentz(elemInd,iBody)
        
        CALL calc_BIOutsideTriangle(xVert,yVert,zVert,xCG,yCG,zCG,     &
                                    xBITemp,yBITemp,zBITemp,distBIElem)

!!!!!!!!!!!!!!!!!!!!
!    IF (iCell == 1 .and. jCell == 1 .and. kCell == 1) then
!   IF (iCell == 42 .and. jCell == 47 .and. kCell == 91) then
!       WRITE(356,*) 'n,distBIElem = ',n,distBIElem,distBIElemMin
!   ENDIF
!!!!!!!!!!!!!!!!!!!!!

        IF (distBIElem <= distBIElemMin) THEN
          distBIElemMin = distBIElem
          closestElement = elemInd
          xBI = xBITemp
          yBI = yBITemp
          zBI = zBITemp

!!!!!!!!!!!!!!!!!!!!
!    IF (iCell == 1 .and. jCell == 1 .and. kCell == 1) then
!   IF (iCell == 42 .and. jCell == 47 .and. kCell == 91) then
!       WRITE(356,*) 'n,closestElem-distBI = ',n,elemInd
!       WRITE(356,*) 'n,xyzBI-distBI = ',n,xBI,yBI,zBI
!   ENDIF
!!!!!!!!!!!!!!!!!!!!!

        ENDIF ! distBIElem

        dist(nc) = distBIElem

     ENDIF ! areaDiff

    ENDDO ! n

999  CONTINUE

    xBIT(nc) = xBI
    yBIT(nc) = yBI
    zBIT(nc) = zBI
    cElement(nc) = closestElement



!DEBUG!!!!!!!!!!!!!
!   IF (iCell == 73 .and. jCell == 40 .and. kCell == 18) then
!    node1   = triElemNeig(1,closestElement,iBody)
!    node2   = triElemNeig(2,closestElement,iBody)
!    node3   = triElemNeig(3,closestElement,iBody)

!      WRITE(359,*)'ZONE'
!      WRITE(359,*)xBodyMarker(node1,iBody),yBodyMarker(node1,iBody),zBodyMarker(node1,iBody)
!      WRITE(359,*)xBodyMarker(node2,iBody),yBodyMarker(node2,iBody),zBodyMarker(node2,iBody)
!      WRITE(359,*)xBodyMarker(node3,iBody),yBodyMarker(node3,iBody),zBodyMarker(node3,iBody)
!      WRITE(359,*)xBodyMarker(node1,iBody),yBodyMarker(node1,iBody),zBodyMarker(node1,iBody)
!      WRITE(359,*)'ZONE'
!      WRITE(359,*)xCell,yCell,zCell
!      WRITE(359,*)xBI,yBI,zBI
!   ENDIF
!!!!!!!!!!!!!!!!!!!!!

!DEBUG!!!!!!!!!!!!


  ENDDO  ! nc

    iDummy           = MINLOC(dist(1:nCheck))
    shortestProbe    = iDummy(1)
    closestElement   = cElement(shortestProbe)

!DEBUG!!!!!!!!!!!!!
!   IF (iCell == 73 .and. jCell == 40 .and. kCell == 18) then
!    node1   = triElemNeig(1,closestElement,iBody)
!    node2   = triElemNeig(2,closestElement,iBody)
!    node3   = triElemNeig(3,closestElement,iBody)

!      WRITE(359,*)'ZONE'
!      WRITE(359,*)xBodyMarker(node1,iBody),yBodyMarker(node1,iBody),zBodyMarker(node1,iBody)
!      WRITE(359,*)xBodyMarker(node2,iBody),yBodyMarker(node2,iBody),zBodyMarker(node2,iBody)
!      WRITE(359,*)xBodyMarker(node3,iBody),yBodyMarker(node3,iBody),zBodyMarker(node3,iBody)
!      WRITE(359,*)xBodyMarker(node1,iBody),yBodyMarker(node1,iBody),zBodyMarker(node1,iBody)
!      WRITE(359,*)'ZONE'
!      WRITE(359,*)xCell,yCell,zCell
!      WRITE(359,*)xBIT(shortestProbe),yBIT(shortestProbe),zBIT(shortestProbe)
!   ENDIF
!!!!!!!!!!!!!!!!!!!!!



! ============================================================================
!   Perform the dot product with element that has shortest distance or area.
! ============================================================================

    dotNorm = (xCell - triElemCentx(closestElement,iBody)) &
                      *triElemNormx(closestElement,iBody)  &
             +(yCell - triElemCenty(closestElement,iBody)) &
                      *triElemNormy(closestElement,iBody)  &
             +(zCell - triElemCentz(closestElement,iBody)) &
                      *triElemNormz(closestElement,iBody)

!!!!!!!!!!!!!!!!!!!!!
!    IF (iCell == 1 .and. jCell == 1 .and. kCell == 1) then
!   IF (iCell == 40 .and. jCell == 46 .and. kCell == 89) then
!WRITE(356,*) ' DotNorm = ' ,dotnorm
!       WRITE(356,*) ' xyzBI   = ' ,xBI,yBI,zBI
!WRITE(356,*) ' ClosestElement = ' ,ClosestElement
!WRITE(356,*) ' triElemNormxyz = ' ,triElemNormx(closestElement,iBody),&
!                                          triElemNormy(closestElement,iBody),&
!                                          triElemNormz(closestElement,iBody)
!       WRITE(355,*)'ZONE'
!       WRITE(355,*)xCell,yCell,zCell
!       WRITE(355,*)xBI,yBI,zBI
!   ENDIF
!!!!!!!!!!!!!!!!!!!!!

! ============================================================================
!   Deallocate local array 
! ============================================================================

    DEALLOCATE(NeighElemInd,STAT=iErr)
    DEALLOCATE(distMarkerS, STAT=iErr)
    IF ( iErr /= ERR_NONE ) THEN
      WRITE(STDOUT,*) &
       'search_vertex_dotNorm: Memory Deallocation Error for NeighElemInd'
      STOP
    ENDIF ! ierr 


   END SUBROUTINE search_vertex_dotNorm
!------------------------------------------------------------------------------
                            
!------------------------------------------------------------------------------
   SUBROUTINE check_BIInsideTriangle(xVert,yVert,zVert,xNorm,yNorm,zNorm,      &
                                     xBITemp,yBITemp,zBITemp,area123,areaDiff)
!------------------------------------------------------------------------------
           
    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE flow_arrays
    USE boundary_arrays
    USE GCM_arrays

    IMPLICIT NONE

!... parameters

    REAL(KIND=CGREAL), DIMENSION(3), INTENT(IN) :: xVert,yVert,zVert
    REAL(KIND=CGREAL), INTENT(IN)               :: xNorm,yNorm,zNorm
    REAL(KIND=CGREAL), INTENT(IN)               :: xBITemp,yBITemp,zBITemp
    REAL(KIND=CGREAL), INTENT(OUT)              :: area123,areaDiff

!... loop variables

    INTEGER :: iside

!... local variables

    REAL(KIND=CGREAL)        :: distanceToPlane,distPointToPlane
    REAL(KIND=CGREAL)        :: side12,side23,side31,side14,side24,side34
    REAL(KIND=CGREAL)        :: area124,area234,area314
    REAL(KIND=CGREAL)        :: semiPerimeter123,semiPerimeter124
    REAL(KIND=CGREAL)        :: semiPerimeter234,semiPerimeter314

! ******************************************************************************
! Check to see if normal intercept lies inside the closest trianglular element
!               3 
!               *  .
!              /  \   .
!             /    \    .
!            /      \    * 4=BI
!           /        \  .
!         1*__________*2
!         
! Basic Idea :  IF [ AREA(124) + AREA(234) + AREA(314) ] > AREA(123) THEN  POINT(4) is
! outside triangle (123)
!
! using Heron formula for area of triangle
! AREA(123) = SQRT[ S * ( S - S12) * (S - S23) * (S - S31) ]
! S = 0.5*(S12 + S23 + S31) 
! ******************************************************************************

     side12 =  SQRT( (xVert(2)-xVert(1))**2  &
                    +(yVert(2)-yVert(1))**2  &
                    +(zVert(2)-zVert(1))**2  )
     side23 =  SQRT( (xVert(3)-xVert(2))**2  &
                    +(yVert(3)-yVert(2))**2  &
                    +(zVert(3)-zVert(2))**2  )
     side31 =  SQRT( (xVert(1)-xVert(3))**2  &
                    +(yVert(1)-yVert(3))**2  &
                    +(zVert(1)-zVert(3))**2  )
     side14 =  SQRT( (xBITemp-xVert(1))**2  &
                    +(yBITemp-yVert(1))**2  &
                    +(zBITemp-zVert(1))**2  )
     side24 =  SQRT( (xBITemp-xVert(2))**2  &
                    +(yBITemp-yVert(2))**2  &
                    +(zBITemp-zVert(2))**2  )
     side34 =  SQRT( (xBITemp-xVert(3))**2  &
                    +(yBITemp-yVert(3))**2  &
                    +(zBITemp-zVert(3))**2  )

     semiPerimeter123 = 0.5_CGREAL*(side12 + side23 + side31)
     semiPerimeter124 = 0.5_CGREAL*(side12 + side24 + side14)
     semiPerimeter234 = 0.5_CGREAL*(side23 + side24 + side34)
     semiPerimeter314 = 0.5_CGREAL*(side31 + side34 + side14)

     area123       = SQRT( semiPerimeter123*abs(semiPerimeter123-side12) &
                                           *abs(semiPerimeter123-side23) &
                                           *abs(semiPerimeter123-side31)   )
   
     area124       = SQRT( semiPerimeter124*abs(semiPerimeter124-side12) &
                                           *abs(semiPerimeter124-side24) &
                                           *abs(semiPerimeter124-side14)   )
    
     area234       = SQRT( semiPerimeter234*abs(semiPerimeter234-side23) &
                                           *abs(semiPerimeter234-side24) &
                                           *abs(semiPerimeter234-side34)   )

     area314       = SQRT( semiPerimeter314*abs(semiPerimeter314-side31) &
                                           *abs(semiPerimeter314-side34) &
                                           *abs(semiPerimeter314-side14)   )

     areaDiff  = area124 + area234 + area314 - area123

   END SUBROUTINE check_BIInsideTriangle 
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE calc_BIOutsideTriangle(xVert,yVert,zVert,xCG,yCG,zCG,     &
                                    xBITemp,yBITemp,zBITemp,distBIElem)
!------------------------------------------------------------------------------

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE flow_arrays
    USE boundary_arrays
    USE GCM_arrays

    IMPLICIT NONE

!... parameters

    REAL(KIND=CGREAL), DIMENSION(3), INTENT(IN) :: xVert,yVert,zVert
    REAL(KIND=CGREAL), INTENT(IN)               :: xCG,yCG,zCG
    REAL(KIND=CGREAL), INTENT(IN)  :: xBITemp,yBITemp,zBITemp
    REAL(KIND=CGREAL), INTENT(OUT) :: distBIElem

!... loop variables

    INTEGER :: iside

!... local variables

    INTEGER :: isideSelect,mside
    INTEGER :: nodeSelect1,nodeSelect2
    !integer :: node1, node2, node3

    REAL(KIND=CGREAL) :: aCrossbVectMagn,dotVal
    REAL(KIND=CGREAL) :: distIntBI,distIntCG,distIntMin
    REAL(KIND=CGREAL) :: distNorm,distNode1BINorm,distNode2BINorm
    REAL(KIND=CGREAL) :: distVert1BI,distVert2BI
    REAL(KIND=CGREAL) :: magnitude12,magnitudeBICG,magnitude,projectedLength
    REAL(KIND=CGREAL) :: node12x,node12y,node12z
    REAL(KIND=CGREAL) :: vec01x,vec01y,vec01z
    REAL(KIND=CGREAL) :: vec12x,vec12y,vec12z
    REAL(KIND=CGREAL) :: xBINorm,yBINorm,zBINorm
    REAL(KIND=CGREAL), DIMENSION(3) :: aVect,bVect,cVect,aCrossbVect,cCrossbVect
    REAL(KIND=CGREAL), DIMENSION(3) :: xInt,yInt,zInt
    REAL(KIND=CGREAL), DIMENSION(3) :: vect1,vect2,vect3,vect4
    REAL(KIND=CGREAL), DIMENSION(3,3) :: vectInt
    REAL(kind=CGREAL) :: epstol
!******************************************************************************


! ============================================================================
!   Construct Intersection points between 
!     line linking BI and Centroid of Surface Element and the triangle sides
!     L1: BI-CG, L2:Sides of Vertices
!
!   use formula for intersection point between 2 co-planar lines from Mathworld
!   http://mathworld.wolfram.com/Line-LineIntersect.html
!
!             x4
!             *
!             |
!             |
!    x1       | Int      x2
!    *--------*----------*
!             |
!             |  
!             | 
!             * x3
!
! ============================================================================
   
    vect1(1:3) = (/xBITemp,yBITemp,zBITemp/)
    vect2(1:3) = (/xCG,yCG,zCG/)

    aVect(1:3) = vect2(1:3)-vect1(1:3)

    DO iside = 1,3
      mside = iside +1
      IF(iside == 3) mside = 1

      vect3(1:3) =(/xVert(iside),yVert(iside),zVert(iside)/)
      vect4(1:3) =(/xVert(mside),yVert(mside),zVert(mside)/)

      bVect(1:3)  = vect4(1:3) -vect3(1:3)
      cVect(1:3)  = vect3(1:3) -vect1(1:3)

      call calc_crossProduct(aVect,bVect,aCrossbVect)
      call calc_crossProduct(cVect,bVect,cCrossbVect)

      aCrossbVectMagn = aCrossbVect(1)**2 + aCrossbVect(2)**2 +aCrossbVect(3)**2
      dotVal = DOT_PRODUCT(cCrossbVect,aCrossbVect)

      vectInt(1:3,iside) = vect1(1:3) + aVect(1:3) *dotVal/aCrossbVectMagn
    END DO ! iside 
      
! ============================================================================
!   Choose closest intersection point lying between BI and CG
!     Normalsize value with L1
! ============================================================================

    magnitudeBICG = SQRT( (vect1(1)-vect2(1))**2 &
                        + (vect1(2)-vect2(2))**2 &
                        + (vect1(3)-vect2(3))**2 )

    distIntMin = 1.0E+16_CGREAL
    isideSelect = -1000
    epstol = 1.0E-6_cgreal

    DO iside = 1,3
      distIntBI = SQRT( (vect1(1)-vectInt(1,iside))**2 &
                      + (vect1(2)-vectInt(2,iside))**2 &
                      + (vect1(3)-vectInt(3,iside))**2 )/magnitudeBICG

      distIntCG = SQRT( (vect2(1)-vectInt(1,iside))**2 &
                      + (vect2(2)-vectInt(2,iside))**2 &
                      + (vect2(3)-vectInt(3,iside))**2 )/magnitudeBICG

      IF ( distIntBI <= 1.0_CGREAL+epstol .AND. distIntCG <= 1.0_CGREAL+epstol) THEN
        distIntMin  = DMIN1(distIntBI,distIntCG)
        isideSelect = iside

      END IF ! distIntBI
    END DO ! iside 

! ============================================================================
!   Trap error for isideSelect 
! ============================================================================
   
     IF ( isideSelect < 0 ) THEN
      WRITE(STDOUT,*) &
       'calc_BIdistMin: Incorrect selection of iside (Should be either 1, 2 or 3'
      WRITE(STDOUT,*) &
       '                default value selected = ',isideSelect
      !write(stdout,*) node1, node2, node3
      WRITE(STDOUT,*) xVert(1),yVert(1),zVert(1)
      WRITE(STDOUT,*) xVert(2),yVert(2),zVert(2)
      WRITE(STDOUT,*) xVert(3),yVert(3),zVert(3)
      WRITE(STDOUT,*) vect1(1:3)
      WRITE(STDOUT,*) vect2(1:3)
      call write_dump()

      STOP
     END IF ! isideSelect 

! ============================================================================
!   Select appropriate vertices from isideSelect 
! ============================================================================
   
     SELECT CASE(isideSelect)
       CASE(1)
         nodeSelect1 = 1
         nodeSelect2 = 2
       CASE(2)
         nodeSelect1 = 2
         nodeSelect2 = 3
       CASE(3)
         nodeSelect1 = 3
         nodeSelect2 = 1
     END SELECT ! isideSelect

! ============================================================================
!   Drop normals from BI to selected side 
!    and find coordinates of intersection point
!
!   unit vector from node 1 to node 2
!   use formula for distance between point and line from Mathworld
!   http://mathworld.wolfram.com/Point-LineDistance3-Dimensional.html
! 
!    x1                  x2
!    *-------------------*
!             |                              |(x2-x1) x (x1-x0)|
!             | d                       d =  --------------------
!             |                                   |x2-x1|
!             * x0
!   x0: BI
! ============================================================================

     vec12x = xVert(nodeSelect2) - xVert(nodeSelect1)
     vec12y = yVert(nodeSelect2) - yVert(nodeSelect1)
     vec12z = zVert(nodeSelect2) - zVert(nodeSelect1)

     magnitude12 = SQRT(vec12x**2 + vec12y**2 + vec12z**2)

     vec01x = xVert(nodeSelect1) - xBITemp
     vec01y = yVert(nodeSelect1) - yBITemp
     vec01z = zVert(nodeSelect1) - zBITemp
     
     distNorm = SQRT(  (vec12y*vec01z - vec12z*vec01y)**2  &
                     + (vec12z*vec01x - vec01z*vec12x)**2  &
                     + (vec12x*vec01y - vec01x*vec12y)**2  )/magnitude12

! ============================================================================
!    Project vector BI-node1 onto node12 to find body intercept point
! ============================================================================

     node12x = xVert(nodeSelect2) - xVert(nodeSelect1)
     node12y = yVert(nodeSelect2) - yVert(nodeSelect1)
     node12z = zVert(nodeSelect2) - zVert(nodeSelect1)

     magnitude = SQRT(node12x**2 + node12y**2 + node12z**2)

     node12x = node12x/magnitude
     node12y = node12y/magnitude
     node12z = node12z/magnitude

     projectedLength = (xBITemp - xVert(nodeSelect1))*node12x  &
                      +(yBITemp - yVert(nodeSelect1))*node12y  &
                      +(zBITemp - zVert(nodeSelect1))*node12z

     xBINorm = xVert(nodeSelect1) + projectedLength*node12x
     yBINorm = yVert(nodeSelect1) + projectedLength*node12y
     zBINorm = zVert(nodeSelect1) + projectedLength*node12z

! ============================================================================
!    Determine distance between BINorm and vertices of selected side.
!     If normal point lies inside the side, select that distance.
!     If it lies outside, find the minimum distance with vertices
!     Use normalized length
! ============================================================================

      distNode1BINorm = SQRT( (xVert(nodeSelect1)-xBINorm)**2 &
                            + (yVert(nodeSelect1)-yBINorm)**2 &
                            + (zVert(nodeSelect1)-zBINorm)**2 )/magnitude

! H. Luo changed distNode1BINorm to distNode2BINorm in the following line.

      distNode2BINorm = SQRT( (xVert(nodeSelect2)-xBINorm)**2 &
                            + (yVert(nodeSelect2)-yBINorm)**2 &
                            + (zVert(nodeSelect2)-zBINorm)**2 )/magnitude

      IF ( distNode1BINorm <= 1.0_CGREAL .AND. distNode2BINorm <= 1.0_CGREAL) THEN
        distBIElem  =  distNorm
      ELSE
        distVert1BI = SQRT( (xVert(nodeSelect1)-xBITemp)**2 &
                          + (yVert(nodeSelect1)-yBITemp)**2 &
                          + (zVert(nodeSelect1)-zBITemp)**2 )

        distVert2BI = SQRT( (xVert(nodeSelect2)-xBITemp)**2 &
                          + (yVert(nodeSelect2)-yBITemp)**2 &
                          + (zVert(nodeSelect2)-zBITemp)**2 )

        distBIElem = DMIN1(distVert1BI,distVert2BI)
      END IF ! distNode1BINorm

   END SUBROUTINE calc_BIOutsideTriangle 
!------------------------------------------------------------------------------

   SUBROUTINE calc_crossProduct(r,s,cross_product)
   
    USE global_parameters
    IMPLICIT NONE

    REAL(KIND=CGREAL), DIMENSION(3), INTENT(IN)  :: r,s
    REAL(KIND=CGREAL), DIMENSION(3), INTENT(OUT) :: cross_product 

    INTEGER :: component,i,j

    DO component = 1,3
      i = MODULO(component,3) + 1
      j = MODULO(i,3) + 1
      cross_product(component) = r(i)*s(j) - s(i)*r(j)
    END DO ! component 

   END SUBROUTINE calc_crossProduct
!------------------------------------------------------------------------------

