!******************************************************************************
!
! Purpose: generalized kernel to compute the coordinates of the intercept 
!          points for any generic point onto the unstructured surface mesh
!
! Description: none.
!
! Input: iGP, jGP, kGP = indices of Generic Point
!
! Output: xBI, yBI , zBI         = coordinates of Body Intercept,
!         closestElementGP       = closest Element for Generic point,
!         xBITang1GP, yBITang1GP = coordinates of tangent vector 1
!         xBITang2GP, yBITang2GP = coordinates of tangent vector 2
!         xBINormGP, yBINormGP   = coordinates of normal vector
!
! Notes: none.
!
!
!******************************************************************************

  SUBROUTINE GCM_calc_bodyIntercept_Unstruc(iBody,iGP,jGP,kGP,xGP,yGP,zGP,xBI,yBI,zBI, &
                                            closestElementGP)

    USE global_parameters
    USE flow_parameters
    USE boundary_arrays
    USE gcm_arrays
    USE grid_arrays

    IMPLICIT NONE

!... parameters
    INTEGER,           INTENT(IN)  :: iBody
    INTEGER,           INTENT(IN)  :: iGP, jGP, kGP
    REAL(KIND=CGREAL), INTENT(IN)  :: xGP, yGP, zGP
    INTEGER,           INTENT(OUT) :: closestElementGP
    REAL(KIND=CGREAL), INTENT(OUT) :: xBI, yBI, zBI
    
!... loop variables

    INTEGER :: iEdge,m,n,nc

!... local variables
 
    INTEGER, PARAMETER       :: NSIZE = 1000
    INTEGER, PARAMETER       :: MSIZE = 20
    INTEGER, DIMENSION(:),ALLOCATABLE   :: NeighElemInd

    REAL(KIND=CGREAL), DIMENSION(:),ALLOCATABLE   :: distMarker

    INTEGER                  :: nCheck
    INTEGER,DIMENSION(1)     :: iDummy(1)
    INTEGER                  :: numNeighElement
    INTEGER                  :: elemInd,node1,node2,node3,nMarker,iErr
    INTEGER                  :: nEdges,nodeCV,nodeA,nodeB
    INTEGER                  :: cElementGP(1:MSIZE),closestNodeGP(1:MSIZE)
    INTEGER                  :: shortestProbe

    REAL(KIND=CGREAL)        :: cNormal,dMin,dsIntercept,xM,yM,zM
    REAL(KIND=CGREAL)        :: area123,areaDiff,distBIElem,distBIElemMin
    REAL(KIND=CGREAL)        :: epsiArea,distGPEI,distGPEIMin
    REAL(KIND=CGREAL)        :: xBITemp, yBITemp, zBITemp
    REAL(KIND=CGREAL)        :: xCV, yCV, zCV
    REAL(KIND=CGREAL)        :: xEI, yEI, zEI
    REAL(KIND=CGREAL)        :: xEITemp, yEITemp, zEITemp
    REAL(KIND=CGREAL)        :: vec01x, vec01y, vec01z
    REAL(KIND=CGREAL)        :: vec12x, vec12y, vec12z
    REAL(KIND=CGREAL)        :: magnitude12,magnitude12Inv,projectedLength
    REAL(KIND=CGREAL)        :: xBIT(1:MSIZE),yBIT(1:MSIZE),zBIT(1:MSIZE),dist(1:MSIZE)
    REAL(KIND=CGREAL)        :: xNorm,yNorm,zNorm,xCG,yCG,zCG
    REAL(KIND=CGREAL)        :: planeConst,distanceToPlane
    REAL(KIND=CGREAL), DIMENSION(3) :: xVert,yVert,zVert

!******************************************************************************

    !iBody   = bodyNum(iGP,jGP,kGP)
    if(iBody==0) then
      print*, 'ERROR: iBody = 0!'
      write(*,*)'node index:', iGP, jGP, kGP
      write(*,*)'node position:', xGP, yGP, zGP
      CALL stop_program()
      stop
    endif
    nMarker = nPtsBodyMarker(iBody)


! NCheck:  Number of closesest nodes to check
! high values of this variable increases robustness of procedure 
! and also CPU time for finding body intercept.

    nCheck = 3 

    IF (nCheck > MSIZE) THEN
       PRINT*,'nCheck in GCM_calc_bodyIntercept_Unstruc is limited to', MSIZE
       PRINT*,'Increase array size'
       STOP
    ENDIF
           

! ============================================================================
!   Allocate local array
! ============================================================================

    ALLOCATE(distMarker(nMarker),STAT=iErr)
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
! Get closestMarker for generic point 
! ============================================================================

    dMin = 1.0E+5_CGREAL

    DO m = 1, nMarker
 
        xM = xBodyMarker(m,iBody)
        yM = yBodyMarker(m,iBody)
        zM = zBodyMarker(m,iBody)

        if((xM<=x(1) .or. xM>=x(nx)) .or.        & ! H. Luo 
           (yM<=y(1) .or. yM>=y(ny)) .or.        & ! do not consider a marker outside 
           (zM<=z(1) .or. zM>=z(nz))     ) then    ! of the computational domain.
           ! IF (Flag_outside_Marker(m,iBody)==1)then    ! Fang-Bao Tian 
           distMarker(m) = 1.0E+5_CGREAL
        else
           distMarker(m) = (xM-xGP)**2 + (yM-yGP)**2 + (zM-zGP)**2
        endif
    ENDDO ! m 

    DO nc = 1,NCheck
        iDummy                        = MINLOC(distmarker(1:nMarker))
        closestNodeGP(nc)             = iDummy(1)
        distmarker(closestNodeGP(nc)) = 1.0E20_CGREAL
    ENDDO 

 !print*,closestNodeGP

! ============================================================================
! Find elements that share closest node/marker
! ============================================================================

    DO nc = 1,nCheck


    numNeighElement = 0
    DO m=1,totNumTriElem(iBody)
       IF ( triElemNeig(1,m,iBody) == closestNodeGP(nc) .OR. &
            triElemNeig(2,m,iBody) == closestNodeGP(nc) .OR. &
            triElemNeig(3,m,iBody) == closestNodeGP(nc) ) THEN
          numNeighElement               = numNeighElement + 1
          NeighElemInd(numNeighElement) = m
       ENDIF
    ENDDO

! ============================================================================
!   Trap error if array NeighElemenInd overflows
! ============================================================================

    IF ( numNeighElement > NSIZE ) THEN
      WRITE(STDOUT,*) &
       'GCM_calc_bodyIntercept_Unstruc: Memory Overflow Error for NeighElemInd'
      WRITE(STDOUT,*) ' Allocated size = ',NSIZE
      WRITE(STDOUT,*) ' Current size   = ',numNeighElement
      WRITE(STDOUT,*) ' Aborting Run'

      STOP
    ENDIF ! NeighElemInd

! ============================================================================
!   Determine which element contains normal intercept
! ============================================================================

    closestElementGP = 0

    epsiArea = 1.0E-04_CGREAL
    distBIElemMin = 1.0E16_CGREAL

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! if (closestnodeGP == 4312) then
!print*,numNeighElement,(NeighElemInd(n),n=1,numNeighElement)
! endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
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

     distanceToPlane = -(  xNorm*xGP  &
                         + yNorm*yGP  &
                         + zNorm*zGP  &
                         + planeConst )

     xBITemp = xGP + xNorm*distanceToPlane
     yBITemp = yGP + yNorm*distanceToPlane
     zBITemp = zGP + zNorm*distanceToPlane
                
! ******************************************************************************
!    Check if BI inside the triangle of the surface element
!     through area differences
! ******************************************************************************

     CALL check_BIInsideTriangle(xVert,yVert,zVert,xNorm,yNorm,zNorm,       &
                                 xBITemp,yBITemp,zBITemp,area123,areaDiff)

!DEBUG
!     IF (iGP == 38 .and. jGP == 33 .and. kGP == 19) then
!        WRITE(*,*)elemInd
!        WRITE(*,'(6F12.5)')xGP,yGP,zGP
!        WRITE(*,'(6F12.5)')xVert(1),yVert(1),zVert(1)
!        WRITE(*,'(6F12.5)')xVert(2),yVert(2),zVert(2)
!        WRITE(*,'(6F12.5)')xVert(3),yVert(3),zVert(3)
!        WRITE(*,'(6F12.5)')xNorm,yNorm,zNorm,PlaneConst
!        WRITE(*,'(6F12.5)')xBITemp,yBITemp,zBITemp,areadiff
!        pause
!     ENDIF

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
        closestElementGP = elemInd
        GOTO 999
     ELSE 

        xCG       = triElemCentx(elemInd,iBody)
        yCG       = triElemCenty(elemInd,iBody)
        zCG       = triElemCentz(elemInd,iBody)
        
        CALL calc_BIOutsideTriangle(xVert,yVert,zVert,xCG,yCG,zCG,     &
                                    xBITemp,yBITemp,zBITemp,distBIElem)
       
        IF (distBIElem <= distBIElemMin) THEN
          distBIElemMin = distBIElem
          closestElementGP = elemInd
          xBI = xBITemp
          yBI = yBITemp
          zBI = zBITemp
        ENDIF ! distBIElem
     ENDIF ! areaDiff

!DEBUG
!    IF (iGP == 126 .and. jGP == 23 .and. kGP == 12) then
!       WRITE(*,*)elemInd
!       WRITE(*,'(6F12.5)')xVert(1),yVert(1),zVert(1)
!       WRITE(*,'(6F12.5)')xVert(2),yVert(2),zVert(2)
!       WRITE(*,'(6F12.5)')xVert(3),yVert(3),zVert(3)
!       WRITE(*,'(6F12.5)')xBItemp,yBItemp,zBItemp
!       WRITE(*,'(1F12.5,1I6)')areadiff,closestElementGP
!    ENDIF
!DEBUG

    ENDDO ! n

! ============================================================================
!   Compute coordinates of Body Intercept in a robust manner
!    for the case where the temporary BI is located outside 
!    all the surface elements
!    1. Load coordinates of closest vertex (CV)
! ============================================================================

    xCV = xBodyMarker(closestNodeGP(nc),iBody)
    yCV = yBodyMarker(closestNodeGP(nc),iBody)
    zCV = zBodyMarker(closestNodeGP(nc),iBody)

    distGPEIMin = 1.0E+16_CGREAL

! ============================================================================
!    2. Detemine the indices of the 2 vertices connected to CV
! ============================================================================

    node1   = triElemNeig(1,closestElementGP,iBody)
    node2   = triElemNeig(2,closestElementGP,iBody)
    node3   = triElemNeig(3,closestElementGP,iBody)

    IF ( node1 == closestNodeGP(nc) ) THEN
      nodeCV = node1
      nodeA  = node2
      nodeB  = node3
    ELSEIF ( node2 == closestNodeGP(nc) ) THEN
      nodeCV = node2
      nodeA  = node3
      nodeB  = node1
    ELSEIF ( node3 == closestNodeGP(nc) ) THEN
      nodeCV = node3
      nodeA  = node1
      nodeB  = node2
    END IF ! node1 

! ============================================================================
!   3. Compute edge01 (CV-->GP), edge12 (CV-->A), edge13 (CV-->B) vectors
!      Project vector GP-CV onto CV-A or CV-B to find temporary edge intercept
!      If the projectedLength is < 0 or > edgeLength, EI is outside
!      Else EI is inside then compute its Location and distance to GP
! ============================================================================

     vec01x = xGP - xCV
     vec01y = yGP - yCV
     vec01z = zGP - zCV

     nEdges = 2

     DO iEdge = 1, nEdges
      SELECT CASE(iEdge)
        CASE(1)
         node1 = nodeA
        CASE(2)
         node1 = nodeB
      END SELECT ! iEdge

      vec12x = xBodyMarker(node1,iBody) - xCV
      vec12y = yBodyMarker(node1,iBody) - yCV
      vec12z = zBodyMarker(node1,iBody) - zCV

      magnitude12 = SQRT(vec12x**2 + vec12y**2 + vec12z**2)

      magnitude12Inv = 1.0_CGREAL/magnitude12
     
      vec12x = vec12x*magnitude12Inv
      vec12y = vec12y*magnitude12Inv
      vec12z = vec12z*magnitude12Inv

      projectedLength = vec01x*vec12x +vec01y*vec12y +vec01z*vec12z 
 
!----------------------------------------------------------------------------
!     Edge-Intercept (EI) point is outside Edge if pL < 0 or pL>magnitude12
!      else EI is inside and compute coordinates and distance
!      No need to take SQRT for distGPEI to save computations
!      Load EI into temporary value
!----------------------------------------------------------------------------

      IF ( projectedLength < 0.0_CGREAL .OR. &
           projectedLength > magnitude12     ) THEN
        xEITemp = xCV
        yEITemp = yCV
        zEITemp = zCV
      ELSE
       xEITemp = xCV + projectedLength*vec12x
       yEITemp = yCV + projectedLength*vec12y
       zEITemp = zCV + projectedLength*vec12z
      END IF ! projectedLength

!----------------------------------------------------------------------------
!     Find mininum value of |GP-EI| and corresponding EI
!----------------------------------------------------------------------------

      distGPEI = (xEITemp-xGP)**2 &
               + (yEITemp-yGP)**2 &
               + (zEITemp-zGP)**2 
  
      IF ( distGPEI < distGPEIMin ) THEN
        distGPEIMin = distGPEI
        xEI = xEITemp
        yEI = yEITemp
        zEI = zEITemp
      END IF ! distGPEI
     END DO ! iEdge

     xBI = xEI 
     yBI = yEI
     zBI = zEI

!DEBUG
!    IF (iGP == 126 .and. jGP == 23 .and. kGP == 12) then
!       WRITE(355,*)'ZONE'
!       WRITE(355,*)xGP,yGP,zGP
!       WRITE(355,*)xBI,yBI,zBI
!    ENDIF
!DEBUG

! TEMPORARY
!    WRITE(365,*)xBI,yBI,zBI
! END TEMPORARY

999 CONTINUE 

  xBIT(nc) = xBI
  yBIT(nc) = yBI
  zBIT(nc) = zBI
  cElementGP(nc) = closestElementGP

  ENDDO  ! nc

  DO nc = 1,nCheck
     dist(nc) =  (xBIT(nc)-xGP)**2 &
               + (yBIT(nc)-yGP)**2 &
               + (zBIT(nc)-zGP)**2
  ENDDO

  iDummy           = MINLOC(dist(1:nCheck))
  shortestProbe    = iDummy(1)
  xBI              = xBIT(shortestProbe)
  yBI              = yBIT(shortestProbe)
  zBI              = zBIT(shortestProbe)
  closestElementGP = cElementGP(shortestProbe)

  DEALLOCATE(NeighElemInd)
  DEALLOCATE(distMarker)

  END SUBROUTINE GCM_calc_bodyIntercept_Unstruc
!------------------------------------------------------------------------------
