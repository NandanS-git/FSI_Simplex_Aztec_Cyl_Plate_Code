!------------------------------------------------------------
  SUBROUTINE GCM_set_internal_boundary()
!
! Give a set of marker points, this subroutine computes
!   1) normal intercepts and associated geometrical info. from ghost nodes to body
!   2) Image point location
!   3) Weights in stencil for computing values at the image points
!

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE gcm_arrays
!    use mpi_parameters
        
    IMPLICIT NONE

!... loop variables

    INTEGER :: i,iBody,iRow,j,k,m,n

!... local variables

    INTEGER :: iG, jG, kG, nbdr, iCIndx, jCIndx, kCIndx , iCIndxS, jCIndxS
    INTEGER :: iMin, iMax, jMin, jMax, kMin, kMax
    INTEGER :: iM, iP, jM, jP, kM, kP
    INTEGER :: iRange, jRange, kRange

    REAL(KIND=CGREAL) :: cosTheta,dsIntercept,sinTheta,               &
                         xBI,xBIN,xGC,xIP,xIPS,yBI,yBIN,yGC,yIP,yIPS,zBI,zBIN,zGC,zIP, &
                         slopeX, slopeY, slopeZ, maxDelta

!*****************************************************************************************

      ! Define ghostcells
      call GCM_define_ghostcells()

      ! count the number of ghostcells
      nbdr = 0
      DO k = 1, nz-1
      DO j = 1, ny-1
      DO i = 1, nx-1
        IF ( ghostCellMark(i,j,k) == 1 )   THEN
           nbdr = nbdr + 1
        ENDIF ! ghostCellMark    
      ENDDO ! i 
      ENDDO ! j
      ENDDO ! k
      
      nGhost = nbdr         ! total number of ghost points

!      IF ( MOD(ntime,nmonitor) == 0 .OR. ntime == 1) &
!        PRINT*,'GCM_set_internal_boundary: nGhost = ',nGhost 

      ! Deallocate arrays pertinent to Ghost Cells 
      IF ( ntime >= ntime_start+1 ) THEN
        CALL GCM_DeallocateGhostCellArrays()
      ENDIF ! ntime

      ! Allocate Arrays pertinent to Ghost Cells
      CALL GCM_AllocateGhostCellArrays()

      ! Set appropriate values for iGhost and jGhost by doing search
      nbdr = 0
      DO k = 1, nz-1
      DO j = 1, ny-1
      DO i = 1, nx-1
        IF ( ghostCellMark(i,j,k) == 1 )   THEN
           nbdr         = nbdr + 1
           iGhost(nbdr) = i
           jGhost(nbdr) = j
           kGhost(nbdr) = k

           ghostCellIndex(i,j,k) = nbdr
        ENDIF ! ghostCellMark
      ENDDO ! i 
      ENDDO ! j
      ENDDO ! k

!---------------------------------------------        
! project each ghostnode onto the boundary  
!---------------------------------------------

      DO n = 1, nGhost

        iG = iGhost(n) 
        jG = jGhost(n)
        kG = kGhost(n)
                
        iCellIndex(n) = -1
        jCellIndex(n) = -1
        kCellIndex(n) = -1

        iBody = bodyNum(iG,jG,kG)
 
        xGC = xc(iG)
        yGC = yc(jG)
        zGC = zc(kG)

        CALL GCM_Calc_BodyIntercept_Unstruc(iBody, iG, jG, kG, xGC, yGC, zGC, xBI, yBI, zBI, &
                                            closestElementGC(n) )

        IF( body_dim(iBody) == 2 )  zBI = zGC ! Enforce for 2D Body

        ! Extract coordinates of Body Intercept.
        ! Note that, for a membrane structure, the true BI point 
        ! is saved.
        xBodyIntercept(n) = xBI
        yBodyIntercept(n) = yBI
        zBodyIntercept(n) = zBI

        !-- Get length of normal
        dsIntercept = SQRT( (xGC-xBI)**2 + (yGC-yBI)**2 + (zGC-zBI)**2 )

        slopeX = (xGC - xBI)/dsIntercept
        slopeY = (yGC - yBI)/dsIntercept
        slopeZ = (zGC - zBI)/dsIntercept

        ! set up virtual intercept for membrane-type structure
        if((unstruc_surface_type(iBody)==MEMBRANE)) then
           xBI = xBI + membrane_tkns/2.0_CGREAL * slopeX
           yBI = yBI + membrane_tkns/2.0_CGREAL * slopeY
           zBI = zBI + membrane_tkns/2.0_CGREAL * slopeZ

           dsIntercept = SQRT( (xGC-xBI)**2 + (yGC-yBI)**2 + (zGC-zBI)**2 )
        endif

        ! intercept normal (pointing into the body)
        xBodyInterceptNorm(n) = -slopeX
        yBodyInterceptNorm(n) = -slopeY
        zBodyInterceptNorm(n) = -slopeZ

        !-- Now compute location of probe-tip (Image Point)
        !-- Equation of 3D line  (parametric form)
        !-- x = xo + slopeX . s
        !-- y = yo + slopeY . s
        !-- z = zo + slopeZ . s

         probeLength(n) = dsIntercept*probeLengthNormalized

         !xImagePoint(n) = xBI + slopeX*probeLength(n)
         !yImagePoint(n) = yBI + slopeY*probeLength(n)
         !zImagePoint(n) = zBI + slopeZ*probeLength(n)

         xImagePoint(n) = xBI - (xBI-xGC)*probeLengthNormalized
         yImagePoint(n) = yBI - (yBI-yGC)*probeLengthNormalized
         zImagePoint(n) = zBI - (zBI-zGC)*probeLengthNormalized

         xIP = xImagePoint(n)
         yIP = yImagePoint(n)
         zIP = zImagePoint(n)

         ! Find the lower left grid point to Image Point in Physical domai
         maxDelta = MAX(dx(iG),dy(jG),dz(kG))

         !if(dsIntercept > maxDelta)  &
         !write(113,'(I5,12F10.5)')n,xGC,yGC,zGC,xBI,yBI,zBI,xIP,yIP,zIP,dsIntercept

         iRange  = 2*NINT(maxDelta/dx(iG) + 0.5_CGREAL)
         jRange  = 2*NINT(maxDelta/dy(jG) + 0.5_CGREAL)
         kRange  = 2*NINT(maxDelta/dz(kG) + 0.5_CGREAL)

         iMin = iG-iRange
         iMax = iG+iRange
         iMin = MAX(iMin,0)    ! note image point is allowed to be between xc(0) and x(1)
         iMax = MIN(iMax,nx)   ! note image point is allowed to be between x(nx) and xc(nx)

         DO i = iMin,iMax 
           IF ( ( xc(i) <= xIP .AND. xc(i+1) > xIP ) ) THEN
             iCellIndex(n) = i
           ENDIF ! xc
         ENDDO ! i

         jMin = jG-jRange
         jMax = jG+jRange
         jMin = MAX(jMin,0)
         jMax = MIN(jMax,ny)

         DO j = jMin,jMax
           IF ( ( yc(j) <= yIP .AND. yc(j+1) > yIP ) ) THEN
             jCellIndex(n) = j
           ENDIF ! xc
         ENDDO ! j

         kMin = kG-kRange
         kMax = kG+kRange
         kMin = MAX(kMin,0)
         kMax = MIN(kMax,nz)

         DO k = kMin,kMax
           IF ( ( zc(k) <= zIP .AND. zc(k+1) > zIP ) ) THEN
             kCellIndex(n) = k
           ENDIF ! xc
         ENDDO ! k

         IF ( ( iCellIndex(n) ==-1 .OR. jCellIndex(n) ==-1 .OR. kCellIndex(n) ==-1) ) THEN
            PRINT*,'Failed to find the hosting box for an image point'
            PRINT*,n
            PRINT*,iG, jG, kG
            PRINT*,xgc,ygc,zgc
            PRINT*,xBI,yBI,zBI
            PRINT*,xIP,yIP,zIP
            PRINT*,'Aborting Run'
            CALL write_dump()
            STOP
         ENDIF

!!$         ! all 8 nodes should be fluid nodes
!!$         IF (sum(iblank(iCellIndex(n):iCellIndex(n)+1,  &
!!$                        jCellIndex(n):jCellIndex(n)+1,  &
!!$                        kCellIndex(n):kCellIndex(n)+1)) ) THEN
!!$            PRINT*,'The interpolation stencil for the image point includes solid cell!'
!!$            PRINT*,n
!!$            PRINT*,iG, jG, kG
!!$            PRINT*,xgc,ygc,zgc
!!$            PRINT*,xBI,yBI,zBI
!!$            PRINT*,xIP,yIP,zIP
!!$            PRINT*,'Aborting Run'
!!$            CALL write_dump()
!!$            STOP
!!$         ENDIF

        ! Perform bilinear interpolation
        iCIndx = iCellIndex(n)
        jCIndx = jCellIndex(n)
        kCIndx = kCellIndex(n)
 
        !xBIN = triElemNormx(closestElementGC(n),iBody)
        !yBIN = triElemNormy(closestElementGC(n),iBody)
        !zBIN = triElemNormz(closestElementGC(n),iBody)
        xBIN = xBodyInterceptNorm(n)
        yBIN = yBodyInterceptNorm(n)
        zBIN = zBodyInterceptNorm(n)

        CALL GCM_Calc_vanMatrixDN( iG, jG, kG, iCIndx, jCIndx, kCIndx,             &
                                   xGC, yGC, zGC, xBI, yBI, zBI, xBIN, yBIN, zBIN, &
                                   coeffGCMDirc, coeffGCMNeum      )

        ! For Van Kan to work for 2D bodies, I found that coeffGCMD(5:8,:) 
        ! and coeffGCMN(5:8,:) have to be exactly zeroed out.
        ! Also, coeffGCMD and coeffGCMN have to be exactly the same for z layers
        ! -- that is, the geometry is strictly 2D.
        !
        ! H. Luo, Aug. 16, 2006

        coeffGCMD(1:iRowMax,n) = coeffGCMDirc(1:iRowMax)
        coeffGCMN(1:iRowMax,n) = coeffGCMNeum(1:iRowMax)
        
      ENDDO ! n 

      ! Set up dead-cells
      ! print*,'Setting up dead cells ...'
      Call GCM_set_deadcells()

  END SUBROUTINE GCM_set_internal_boundary 
!----------------------------------------------------------------------

  SUBROUTINE GCM_Calc_VanMatrixDN( iG, jG, kG, iCIndex,jCIndex, kCIndex,      &
                                  xIP, yIP, zIP, xBI, yBI, zBI, xBIN, yBIN, zBIN, &
                                  coeffDirc, coeffNeum      )
    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE gcm_arrays

    IMPLICIT NONE

!... parameters variables

    INTEGER, INTENT(IN)           :: iG, jG, kG, iCIndex,jCIndex, kCIndex
    REAL(KIND=CGREAL), INTENT(IN) :: xIP, yIP, zIP, xBI, yBI, zBI, xBIN, yBIN, zBIN
    REAL(KIND=CGREAL), DIMENSION(iRowMax), INTENT(OUT) :: coeffDirc, &
                                                          coeffNeum

!... loop variables

    INTEGER :: i,j,k,iRow
    INTEGER :: info

!... local variables
    
    REAL(KIND=CGREAL) :: rCond, xC1,xC2,xC3, xN1,xN2,xN3

!*****************************************************************************************
  
!   |-------|-------|---/---|-------|--         N : Nth ghost point
!   |   ii  |  iii  |  *    |       |           * : markers
!   |   0...|...O   | / .   |   .   |           O : other nodes used in bilinear interpolation
!   |   .   |   .   |*      |       |           + : probe tip (Image Point) 
!   |---.---|--+.---/-------|-------|--
!   |   .   |   .  *|       |       |
!   |   0...|. .O / |   N   |   .   |
!   |   i   |  iv*  |       |       |
!   |-------| --/ --|-------|-------|--

! interpolant      U = a X X X  + b X X  + c X X  + d X X
!                         1 2 3      1 2      1 3      2 3
!
!                    + e X  + f X + g X  + h
!                         1      2     3
!
!
!         [  X X     X     X   1  ]  [   ]     [     ] 
!      i  [   1 2     1     2     ]  [ a ]     [ U   ]
!         [                       ]  [   ]     [  i  ]
!         [  X X     X     X   1  ]  [   ]     [     ]
!      ii [   1 2     1     2     ]  [ b ]     [ U   ]
!         [                       ]  [   ]  =  [  ii ]
!     iii [  X X     X     X   1  ]  [   ]     [     ]
!         [   1 2     1     2     ]  [ c ]     [ U   ]
!         [                       ]  [   ]     [  iii]
!     iv  [  X X     X     X   1  ]  [   ]     [     ]
!         [   1 2     1     2     ]  [ d ]     [ U   ]
!         [                       ]  [   ]     [  iv ]
!
!
!   Van Matrix For Dirichlet conditions at Intersection Point (N)
!
!         [  X X     X     X   1  ]  [   ]     [     ] 
!      i  [   1 2     1     2     ]  [ a ]     [ U   ]
!         [                       ]  [   ]     [  i  ]
!         [  X X     X     X   1  ]  [   ]     [     ]
!      ii [   1 2     1     2     ]  [ b ]     [ U   ]
!         [                       ]  [   ]  =  [  ii ]
!     iii [  X X     X     X   1  ]  [   ]     [     ]
!         [   1 2     1     2     ]  [ c ]     [ U   ]
!         [                       ]  [   ]     [  iii]
!      N  [  X X     X     X   1  ]  [   ]     [     ]
!         [   1 2     1     2     ]  [ d ]     [ U   ]
!         [                       ]  [   ]     [  N  ]
!
!   Van Matrix For Neumann conditions at Intersection point (N)
!    B1 = n_x, B2 = n_y (components of normal vectors)
!    F_m = value of normal derivative 
!
!         [  X X           X     X   1  ]  [   ]     [     ] 
!      i  [   1 2           1     2     ]  [ a ]     [ U   ]
!         [                             ]  [   ]     [  i  ]
!         [  X X           X     X   1  ]  [   ]     [     ]
!      ii [   1 2           1     2     ]  [ b ]     [ U   ]
!         [                             ]  [   ]  =  [  ii ]
!     iii [  X X           X     X   1  ]  [   ]     [     ]
!         [   1 2           1     2     ]  [ c ]     [ U   ]
!         [                             ]  [   ]     [  iii]
!      N  [  B X  + B X    B     B   0  ]  [   ]     [     ]
!         [   1 2    2  1   1     2     ]  [ d ]     [ F   ]
!         [                             ]  [   ]     [  N  ]
!

    DO iRow= 1, iRowMax
      i  = iCIndex + incI(iRow)
      j  = jCIndex + incJ(iRow)
      k  = kCIndex + incK(iRow)

      xC1 = xc(i)
      xC2 = yc(j)
      xC3 = zc(k)

!-- Construct Vandermonde Matrices

!--- Dirichlet conditions for velocity field

      vanMatrixD(iRow,1) = xC1*xC2*xC3
      vanMatrixD(iRow,2) = xC1*xC2
      vanMatrixD(iRow,3) = xC1*xC3
      vanMatrixD(iRow,4) = xC2*xC3
      vanMatrixD(iRow,5) = xC1
      vanMatrixD(iRow,6) = xC2
      vanMatrixD(iRow,7) = xC3
      vanMatrixD(iRow,8) = 1.0_CGREAL

!--- Neumann conditions for pressure field


      vanMatrixN(iRow,1) = xC1*xC2*xC3
      vanMatrixN(iRow,2) = xC1*xC2
      vanMatrixN(iRow,3) = xC1*xC3
      vanMatrixN(iRow,4) = xC2*xC3
      vanMatrixN(iRow,5) = xC1
      vanMatrixN(iRow,6) = xC2
      vanMatrixN(iRow,7) = xC3
      vanMatrixN(iRow,8) = 1.0_CGREAL

!-- Correct For Ghost node part of cell formation, switch to Body Intercept point

      IF ( i==iG .AND. j == jG  .AND. k== kG) THEN
         xC1 = xBI
         xC2 = yBI
         xC3 = zBI
         xN1 = xBIN
         xN2 = yBIN
         xN3 = zBIN

         vanMatrixD(iRow,1) = xC1*xC2*xC3
         vanMatrixD(iRow,2) = xC1*xC2
         vanMatrixD(iRow,3) = xC1*xC3
         vanMatrixD(iRow,4) = xC2*xC3
         vanMatrixD(iRow,5) = xC1
         vanMatrixD(iRow,6) = xC2
         vanMatrixD(iRow,7) = xC3
         vanMatrixD(iRow,8) = 1.0_CGREAL

         vanMatrixN(iRow,1) = xN1*xC2*XC3 + xN2*xC1*XC3 + xN3*XC1*XC2
         vanMatrixN(iRow,2) = xN1*xC2 + xN2*xC1
         vanMatrixN(iRow,3) = xN1*xC3 + xN3*xC1
         vanMatrixN(iRow,4) = xN2*xC3 + xN3*xC2
         vanMatrixN(iRow,5) = xN1
         vanMatrixN(iRow,6) = xN2
         vanMatrixN(iRow,7) = xN3
         vanMatrixN(iRow,8) = 0.0_CGREAL

      ENDIF ! i
    ENDDO ! iRow                

! Compute inverse of Vandermonde Matrices

    CALL DGETRF(8, 8, vanMatrixD,8,iPvt, info) 
    CALL DGETRI(8, vanMatrixD,8,iPvt,work, 8, info) 

    CALL DGETRF(8, 8, vanMatrixN,8,iPvt, info)
    CALL DGETRI(8, vanMatrixN,8,iPvt,work, 8, info)

! Load Coeff-Matrices

    DO iRow = 1, iRowMax
       coeffDirc(iRow) = vanMatrixD(1,iRow)*xIP*yIP*zIP  &
                       + vanMatrixD(2,iRow)*xIP*yIP      &
                       + vanMatrixD(3,iRow)*xIP*zIP      &
                       + vanMatrixD(4,iRow)*yIP*zIP      &
                       + vanMatrixD(5,iRow)*xIP          &
                       + vanMatrixD(6,iRow)*yIP          &
                       + vanMatrixD(7,iRow)*zIP          &
                       + vanMatrixD(8,iRow)

       coeffNeum(iRow) = vanMatrixN(1,iRow)*xIP*yIP*zIP  &
                       + vanMatrixN(2,iRow)*xIP*yIP      &
                       + vanMatrixN(3,iRow)*xIP*zIP      &
                       + vanMatrixN(4,iRow)*yIP*zIP      &
                       + vanMatrixN(5,iRow)*xIP          &
                       + vanMatrixN(6,iRow)*yIP          &
                       + vanMatrixN(7,iRow)*zIP          &
                       + vanMatrixN(8,iRow)
    ENDDO ! iRow 

  END SUBROUTINE GCM_Calc_VanMatrixDN
!----------------------------------------------------------------------
!--------------------------------------------------------------
  SUBROUTINE GCM_define_ghostcells()
!
! This subroutine finds the ghostcells around solid structures,
! 
    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE gcm_arrays
        
    IMPLICIT NONE

    INTEGER :: iBody,i,j,k,m,n, ii, jj, kk, i2,j2,k2

      ghostcellMark(:,:,:) = 0

      DO k = 1, nz
      DO j = 1, ny
      DO i = 1, nx

         IF (iblank(i,j,k) == 1) THEN
            DO kk = -1,1
            DO jj = -1,1
            DO ii = -1,1

               i2 = i + ii
               i2 = MAX(i2,1+1)   !+1 was added by Fangbao
               i2 = MIN(i2,nx-2)  !-1 was added by Fangbao

               j2 = j + jj
               j2 = MAX(j2,1+1)   !+1 was added by Fangbao
               j2 = MIN(j2,ny-2)  !-1 was added by Fangbao

               k2 = k + kk
               k2 = MAX(k2,1+1)   !+1 was added by Fangbao
               k2 = MIN(k2,nz-2)  !-1 was added by Fangbao

               if(abs(ii)+abs(jj)+abs(kk) /= 1) cycle  ! skip

               IF(iblank(i2, j2, k2) == 0) THEN
                  ! check if ghostcell is set
                  if (ghostCellMark(i2,j2,k2) == 0) then
                     ! set ghost cell
                     ghostCellMark(i2,j2,k2) = 1
                     bodyNum      (i2,j2,k2) = bodyNum(i,j,k)
                  endif
               ENDIF
            ENDDO     !ii
            ENDDO     !jj
            ENDDO     !kk
         ENDIF    !iblank(i,j,k)

      ENDDO ! i
      ENDDO ! j
      ENDDO ! k

    END SUBROUTINE GCM_define_ghostcells
!-----------------------------------------------------
!----------------------------------------------------------------------

  SUBROUTINE GCM_set_deadcells()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE gcm_arrays
    
    IMPLICIT NONE

    INTEGER :: i,j,k,iBody,iRow,m,n,nG

    INTEGER :: iG, jG, kG, nbdr, iCIndx, jCIndx, kCIndx
    INTEGER :: iMin, iMax, jMin, jMax, kMin, kMax
    INTEGER :: ii, jj, iM, iP, jM, jP, kM, kP
    INTEGER :: iRange, jRange, kRange, nMarker

    REAL(KIND=CGREAL) :: xBI,xBIN,xIP,yBI,yBIN,yIP,zBI,zBIN,zIP, &
                         slopeX, slopeY, slopeZ, maxDelta
    REAL(KIND=CGREAL) :: xDC, yDC, zDC, dsIntercept
    REAL(KIND=CGREAL) :: xM, yM, temp, xTang, yTang

!*****************************************************************************************

    dead_cell(:,:,:) = 0

    DO n = 1, nGhost

       i = iGhost(n) 
       j = jGhost(n)
       k = kGhost(n)

       iBody = bodyNum(i,j,k)

       ! -1 means that the dead-cell is associated with a ghost-cell
       ! on the negative side of the surface ('fluid' side for a solid body)
       ! .and. is added by Fang-Bao Tian
       if(iblank(i+1,j,k)==1 .and. i+1<nx-1)  dead_cell(i+1,j,k) = -1
       if(iblank(i-1,j,k)==1 .and. i-1> 1)    dead_cell(i-1,j,k) = -1
       if(iblank(i,j+1,k)==1 .and. j+1<ny-1)  dead_cell(i,j+1,k) = -1
       if(iblank(i,j-1,k)==1 .and. j-1> 1)    dead_cell(i,j-1,k) = -1
       if(iblank(i,j,k+1)==1 .and. k+1<nz-1)  dead_cell(i,j,k+1) = -1
       if(iblank(i,j,k-1)==1 .and. k-1> 1)    dead_cell(i,j,k-1) = -1
    ENDDO

    ! count the number of dead-cells
    nbdr = 0
    DO k = 1, nz-1
    DO j = 1, ny-1
    DO i = 1, nx-1
       IF ( abs(dead_cell(i,j,k)) == 1 )   THEN
          nbdr = nbdr + 1
       ENDIF
    ENDDO ! i 
    ENDDO ! j
    ENDDO ! k

    nDead = nbdr         ! total number of fresh points

!    IF ( MOD(ntime,nmonitor) == 0 .OR. ntime == 1) &
!        PRINT*,'GCM_set_internal_boundary: nDead = ',nDead

    !if(nDead > nDeadMax) then
    !   print*,'WARNING: More dead cells encountered. Needs to increase nDeadMax in input.dat!'
    !   stop 
    !endif

    ! Deallocate arrays pertinent to dead Cells 
    !IF (nread==0 .and. ntime >= ntime_start+1 ) THEN
    IF ( ntime >= ntime_start+1 ) THEN
       CALL GCM_DeallocateDeadCellArrays
    ENDIF ! ntime
    ! Allocate Arrays pertinent to Dead Cells
    CALL GCM_AllocateDeadCellArrays()

   ! Set appropriate values for iGhost and jGhost by doing search      
    nbdr = 0
    DO k = 1, nz-1
    DO j = 1, ny-1
    DO i = 1, nx-1
       IF ( abs(dead_cell(i,j,k)) == 1 )   THEN
          nbdr         = nbdr + 1
          iDead(nbdr) = i
          jDead(nbdr) = j
          kDead(nbdr) = k
       ENDIF 
    ENDDO ! i 
    ENDDO ! j
    ENDDO ! k

    alphaGhost(:) = 0.0_CGREAL

    ! project each fresh node onto the boundary       
    DO n = 1, nDead

       iG = iDead(n) 
       jG = jDead(n)
       kG = kDead(n)

       iBody = bodyNum(iG,jG,kG)

       if(iBody==0) then
          print*,'GCM_set_deadcells: iBody = 0!'
          print*,iG,jG,kG,xc(iG),yc(jG),zc(kG)
          call write_dump()
          stop
       endif

       iDeadCellIndex(n) = -1
       jDeadCellIndex(n) = -1
       kDeadCellIndex(n) = -1

       xDC = xc(iG)
       yDC = yc(jG)
       zDC = zc(kG)

       CALL GCM_Calc_BodyIntercept_Unstruc(iBody, iG, jG, kG, xDC, yDC, zDC, xBI, yBI, zBI, &
                                           closestElementDead(n) )

       IF( body_dim(iBody) == 2 )  zBI = zDC ! Enforce for 2D Body

       ! Extract coordinates of Body Intercept.
       ! Note that, for a membrane structure, the true BI point 
       ! is saved.
       xBodyInterceptDead(n) = xBI
       yBodyInterceptDead(n) = yBI
       zBodyInterceptDead(n) = zBI

       !-- Get length of normal
       dsIntercept = SQRT( (xDC-xBI)**2 + (yDC-yBI)**2 + (zDC-zBI)**2 )

       slopeX = (xBI - xDC)/dsIntercept
       slopeY = (yBI - yDC)/dsIntercept
       slopeZ = (zBI - zDC)/dsIntercept

       ! intercept normal (solid: pointing out of the body)
       ! intercept normal (membrane: pointing into the body)
       xNormInterceptDead(n) = -slopeX
       yNormInterceptDead(n) = -slopeY
       zNormInterceptDead(n) = -slopeZ

       ! set up virtual intercept for membrane-type structure
       ! by reversing the direction of the intercept
       if((unstruc_surface_type(iBody)==MEMBRANE)) then
          slopeX = - slopeX
          slopeY = - slopeY
          slopeZ = - slopeZ

          xBI = xBI + membrane_tkns/2.0_CGREAL * slopeX
          yBI = yBI + membrane_tkns/2.0_CGREAL * slopeY
          zBI = zBI + membrane_tkns/2.0_CGREAL * slopeZ

          dsIntercept = SQRT( (xDC-xBI)**2 + (yDC-yBI)**2 + (zDC-zBI)**2 )
       endif

        ! set up alphaGhost for associated ghost-cell
       if(abs(ghostcellMark(iG+1,jG,kG))==1) then
          temp = dsIntercept / dxc(iG+1)
          nG   = ghostCellIndex(iG+1,jG,kG)
          !alphaGhost(nG) = max(alphaGhost(nG), temp)
          alphaGhost(nG) = alphaGhost(nG) + temp**2
       endif
       if(abs(ghostcellMark(iG-1,jG,kG))==1) then 
          temp = dsIntercept / dxc(iG)
          nG   = ghostCellIndex(iG-1,jG,kG)
          !alphaGhost(nG) = max(alphaGhost(nG), temp)
          alphaGhost(nG) = alphaGhost(nG) + temp**2
       endif

       if(abs(ghostcellMark(iG,jG+1,kG))==1) then
          temp = dsIntercept / dyc(jG+1)
          nG   = ghostCellIndex(iG,jG+1,kG)
          !alphaGhost(nG) = max(alphaGhost(nG), temp)
          alphaGhost(nG) = alphaGhost(nG) + temp**2
       endif
       if(abs(ghostcellMark(iG,jG-1,kG))==1) then
          temp = dsIntercept / dyc(jG)
          nG   = ghostCellIndex(iG,jG-1,kG)
          !alphaGhost(nG) = max(alphaGhost(nG), temp)
          alphaGhost(nG) = alphaGhost(nG) + temp**2
       endif

       if(abs(ghostcellMark(iG,jG,kG+1))==1) then
          temp = dsIntercept / dzc(kG+1)
          nG   = ghostCellIndex(iG,jG,kG+1)
          !alphaGhost(nG) = max(alphaGhost(nG), temp)
          alphaGhost(nG) = alphaGhost(nG) + temp**2
       endif
       if(abs(ghostcellMark(iG,jG,kG-1))==1) then
          temp = dsIntercept / dzc(kG)
          nG   = ghostCellIndex(iG,jG,kG-1)
          !alphaGhost(nG) = max(alphaGhost(nG), temp)
          alphaGhost(nG) = alphaGhost(nG) + temp**2
       endif

        ! compute the image point
        !xIP = xDC + slopeX*dsIntercept*probeLengthNormalizedD
        !yIP = yDC + slopeY*dsIntercept*probeLengthNormalizedD
        !zIP = zDC + slopeZ*dsIntercept*probeLengthNormalizedD

        ! in case dsIntercept is 0, the following lines are better
        xIP = xDC + (xBI-xDC)*probeLengthNormalizedD
        yIP = yDC + (yBI-yDC)*probeLengthNormalizedD
        zIP = zDC + (zBI-zDC)*probeLengthNormalizedD

        probeLengthDead(n) = dsIntercept*probeLengthNormalizedD

        !write(113,'(I5,8F12.5,2I6)')n,xDC,yDC,xBI,yBI,xIP,yIP,dsIntercept
                
        ! Find the lower left grid point to Image Point in Physical domai
        maxDelta = MAX(dx(iG),dy(jG),dz(kG))
 
        iRange  = 2*NINT(maxDelta/dx(iG) + 0.5_CGREAL)
        jRange  = 2*NINT(maxDelta/dy(jG) + 0.5_CGREAL)
        kRange  = 2*NINT(maxDelta/dz(kG) + 0.5_CGREAL)

        iMin = iG-iRange
        iMax = iG+iRange
        iMin = MAX(iMin,0)    ! note image point is allowed to be between xc(0) and x(1)
        iMax = MIN(iMax,nx)   ! note image point is allowed to be between x(nx) and xc(nx)

        DO i = iMin,iMax 
           IF ( ( xc(i) <= xIP .AND. xc(i+1) > xIP ) ) THEN
              iDeadCellIndex(n) = i
           ENDIF ! xc
        ENDDO ! i

        jMin = jG-jRange
        jMax = jG+jRange
        jMin = MAX(jMin,0)
        jMax = MIN(jMax,ny)

        DO j = jMin,jMax
           IF ( ( yc(j) <= yIP .AND. yc(j+1) > yIP ) ) THEN
              jDeadCellIndex(n) = j
           ENDIF ! xc
        ENDDO ! j

        kMin = kG-kRange
        kMax = kG+kRange
        kMin = MAX(kMin,0)
        kMax = MIN(kMax,nz)

        DO k = kMin,kMax
           IF ( ( zc(k) <= zIP .AND. zc(k+1) > zIP ) ) THEN
              kDeadCellIndex(n) = k
           ENDIF ! xc
        ENDDO ! k

        IF ( iDeadCellIndex(n) == -1 .OR. jDeadCellIndex(n) ==-1  &
                                     .OR. kDeadCellIndex(n) ==-1) THEN
           PRINT*,'Failed to find the hosting box for the image point of a dead cell'
           PRINT*,n
           PRINT*,iG, jG, kG
           PRINT*,xdc,ydc,zdc
           PRINT*,xBI,yBI,zBI
           PRINT*,xIP,yIP,zIP
           PRINT*,'Aborting Run'
           CALL write_dump()
           STOP
        ENDIF

        ! Perform bilinear interpolation
        iCIndx = iDeadCellIndex(n)
        jCIndx = jDeadCellIndex(n)
        kCIndx = kDeadCellIndex(n)

        xBIN = xNormInterceptDead(n)
        yBIN = yNormInterceptDead(n)
        zBIN = zNormInterceptDead(n)

        CALL GCM_Calc_vanMatrixDN( iG, jG, kG, iCIndx, jCIndx, kCIndx,             &
                                   xIP, yIP, zIP, xBI, yBI, zBI, xBIN, yBIN, zBIN, &
                                   coeffGCMDirc, coeffGCMNeum      )

        coeffGCMDeadD(1:iRowMax,n) = coeffGCMDirc(1:iRowMax)
        coeffGCMDeadN(1:iRowMax,n) = coeffGCMNeum(1:iRowMax)
        
     ENDDO ! n 
     !pause

     ! set up alphaGhost for each ghost-cell
     DO n = 1, nGhost
        iG = iGhost(n) 
        jG = jGhost(n)
        kG = kGhost(n)

        !alphaGhost(n) = 1.0_CGREAL - alphaGhost(n)
        alphaGhost(n) = 1.0_CGREAL - sqrt(alphaGhost(n))

        !write(114,'(I5,6F12.5)')n,xc(iG),yc(jG),zc(iG),probeLength(n)/probeLengthNormalized,alphaGhost(n)

     ENDDO

  END SUBROUTINE GCM_set_deadcells
