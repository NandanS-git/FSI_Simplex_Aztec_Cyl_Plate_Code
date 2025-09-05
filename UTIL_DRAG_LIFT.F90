!---------------------------------------------

   SUBROUTINE open_drag_files()
    
    USE global_parameters
    USE flow_parameters
    
    IMPLICIT NONE
    INTEGER :: ibody
    
    CHARACTER*9          :: dragfile
    CHARACTER*25         :: indragfile
    
    !Open drag and lift file

    DO ibody = 1, nbody
      dragfile = TRIM("drag_lift")
      WRITE(indragfile,101) dragfile,ibody
101   FORMAT(a,'_body_',i3.3,'.dat')
      IF (nread==0) THEN
         OPEN(UNIT=ifuDragOut+ibody-1,FILE=indragfile,FORM='formatted',ACTION="write")
      ELSE  
         OPEN(UNIT=ifuDragOut+ibody-1,FILE=indragfile,FORM='formatted',POSITION='append',ACTION="write")
      ENDIF
    END DO ! ibody

   END SUBROUTINE open_drag_files
!-------------------------------------------------------------------------------
   SUBROUTINE compute_marker_stress()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE flow_arrays
    USE boundary_arrays

    IMPLICIT NONE

    INTEGER           :: i,j,k,m,iBody,nElems
    INTEGER           :: node(3),n

    REAL(KIND=CGREAL) :: xNorm, yNorm, zNorm, sign
    REAL(KIND=CGREAL) :: xEc, yEc, zEc
    REAL(KIND=CGREAL) :: dUtdn(3), dUtdn2(3), pEc, pEc2 
    REAL(KIND=CGREAL) :: fdotN
    REAL(KIND=CGREAL) :: xpf,ypf,zpf,xsf,ysf,zsf,elemArea
!*****************************************************

   ! total forces 
   cxt(1:nBody) = 0.0_CGREAL
   cyt(1:nBody) = 0.0_CGREAL
   czt(1:nBody) = 0.0_CGREAL

   cxs(1:nBody) = 0.0_CGREAL
   cys(1:nBody) = 0.0_CGREAL
   czs(1:nBody) = 0.0_CGREAL

   cmxt(1:nBody)= 0.0_CGREAL
   cmyt(1:nBody)= 0.0_CGREAL
   cmzt(1:nBody)= 0.0_CGREAL

   cmxs(1:nBody)= 0.0_CGREAL
   cmys(1:nBody)= 0.0_CGREAL
   cmzs(1:nBody)= 0.0_CGREAL

   ! marker forces
   xMarkerShear(:,:) = 0.0d0
   yMarkerShear(:,:) = 0.0d0
   zMarkerShear(:,:) = 0.0d0

   xMarkerForce(:,:) = 0.0d0
   yMarkerForce(:,:) = 0.0d0
   zMarkerForce(:,:) = 0.0d0

   DO iBody = 1, nBody   
     
     nElems = totNumTriElem(iBody)

     DO m = 1, nElems
        xEc = triElemCentX(m,iBody)
        yEc = triElemCentY(m,iBody)
        zEc = triElemCentZ(m,iBody)

        xNorm = triElemNormx(m,iBody)
        yNorm = triElemNormy(m,iBody)
        zNorm = triElemNormz(m,iBody)

        elemArea= triElemArea(m,iBody)

        node(1) = triElemNeig(1,m,iBody)
        node(2) = triElemNeig(2,m,iBody)
        node(3) = triElemNeig(3,m,iBody)

        sign = -1.0_CGREAL
        !print*, 'Entering marker_interpolation ... '

        IF (Flag_outside_Marker(node(1),iBody)*Flag_outside_Marker(node(2),iBody) &  !by Fang-Bao Tian
           *Flag_outside_Marker(node(3),iBody)==1)then
           dUtdn(1:3) = 0.0_CGREAL
           pEc        = 0.0_CGREAL
           dUtdn2(1:3) = 0.0_CGREAL
           pEc2        = 0.0_CGREAL
           goto 2010
        endif
        CALL marker_interpolation(iBody,xEc,yEc,zEc,xNorm,yNorm,zNorm,  &
                                  sign,dUtdn,pEc)
        
        if(unstruc_surface_type(iBody)==MEMBRANE) then
           ! compute the stresses on the other side
           sign = 1.0_CGREAL
           CALL marker_interpolation(iBody,xEc,yEc,zEc,xNorm,yNorm,zNorm,  &
                                     sign,dUtdn2,pEc2)

        else
           dUtdn2(1:3) = 0.0_CGREAL
           pEc2        = 0.0_CGREAL
        endif

2010 continue   !Fang-Bao Tian
        !write(*,'(I5,20F10.5)')m,pEc,pEc2,dUtdn(1:3),dUtdn2(1:3)

        ! compute difference between two sides of the surface
        dUtdn(1:3) = dUtdn(1:3) - dUtdn2(1:3)
        pEc        = pEc - pEc2
        

        ! Remove the normal component in the shear stress
        ! It doesn't matter whether the normal points to inside or outside of the body
        fdotN = dUtdn(1)*xnorm + dUtdn(2)*ynorm + dUtdn(3)*znorm
        dUtdn(1) = dUtdn(1) - fdotN * xnorm
        dUtdn(2) = dUtdn(2) - fdotN * ynorm
        dUtdn(3) = dUtdn(3) - fdotN * znorm

        xpf      = pEc * xnorm*elemArea
        ypf      = pEc * ynorm*elemArea
        zpf      = pEc * znorm*elemArea

        xsf      = dUtdn(1)*reinv*elemArea
        ysf      = dUtdn(2)*reinv*elemArea
        zsf      = dUtdn(3)*reinv*elemArea

        ! total forces
        cxt(iBody) = cxt(iBody) + xpf + xsf
        cyt(iBody) = cyt(iBody) + ypf + ysf
        czt(iBody) = czt(iBody) + zpf + zsf

        cmxt(iBody) = cmxt(iBody) + yEc*(zsf+zpf) - zEc*(ysf+ypf)
        cmyt(iBody) = cmyt(iBody) + zEc*(xsf+xpf) - xEc*(zsf+zpf)
        cmzt(iBody) = cmzt(iBody) + xEc*(ysf+ypf) - yEc*(xsf+xpf)

        ! total shear forces
        cxs(iBody) = cxs(iBody) + xsf
        cys(iBody) = cys(iBody) + ysf
        czs(iBody) = czs(iBody) + zsf
      
        ! shear and total forces at the marker point
        do i=1,3
           n = node(i)
           xMarkerShear(n,iBody) = xMarkerShear(n,iBody) + xsf/3.0_CGREAL
           yMarkerShear(n,iBody) = yMarkerShear(n,iBody) + ysf/3.0_CGREAL
           zMarkerShear(n,iBody) = zMarkerShear(n,iBody) + zsf/3.0_CGREAL

           xMarkerForce(n,iBody) = xMarkerForce(n,iBody) + (xpf+xsf)/3.0_CGREAL
           yMarkerForce(n,iBody) = yMarkerForce(n,iBody) + (ypf+ysf)/3.0_CGREAL
           zMarkerForce(n,iBody) = zMarkerForce(n,iBody) + (zpf+zsf)/3.0_CGREAL
        enddo

     ENDDO! end m  nElems
   ENDDO  ! end iBody    

!   IF ( MOD(ntime,nmonitor) == 0 ) THEN
!      DO iBody = 1, nBody
!         write(*,'(a)') ' Max local force and shear:'
!         write(*,'(I5,6F12.5)')iBody,maxval(abs(xMarkerForce(:,:))),maxval(abs(yMarkerForce(:,:))),&
!                                     maxval(abs(zMarkerForce(:,:))),maxval(abs(xMarkerShear(:,:))),&
!                                     maxval(abs(yMarkerShear(:,:))),maxval(abs(zMarkerShear(:,:)))

         !write(*,'(a)') 'Drag and lift:'
         !WRITE(*,121)time,cxt(iBody),cyt(iBody),czt(iBody), &
         !                 cxs(iBody),cys(iBody),czs(iBody)
!      ENDDO  ! end iBody    
!   ENDIF

121 FORMAT(20(3x,1PE12.5))

   END SUBROUTINE  Compute_marker_stress
!-------------------------------------------------------------------------------
   SUBROUTINE write_total_force()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE flow_arrays
    USE boundary_arrays
    use fsi_module

    IMPLICIT NONE

    INTEGER           :: iBody
!*****************************************************
   DO iBody = 1, nBody
     write(*,'(a)') ' Max local force and shear:'
     write(*,'(I5,6E15.5)')iBody,maxval(abs(xMarkerForce(:,:))),maxval(abs(yMarkerForce(:,:))),&
                                 maxval(abs(zMarkerForce(:,:))),maxval(abs(xMarkerShear(:,:))),&
                                 maxval(abs(yMarkerShear(:,:))),maxval(abs(zMarkerShear(:,:)))

!     write(*,'(a)') 'Drag and lift:'
!     WRITE(*,121)time,cxt(iBody),cyt(iBody),czt(iBody), &
!                      cxs(iBody),cys(iBody),czs(iBody)

     if(is_fsi_cvg .eq.1)WRITE(ifuDragOut+iBody-1,121)time,cxt(iBody),cyt(iBody),czt(iBody), &
                                       cxs(iBody),cys(iBody),czs(iBody),cmxt(ibody),cmyt(ibody),cmzt(ibody)
   ENDDO  ! end iBody    

121 FORMAT(20(3x,1PE12.5))

   END SUBROUTINE write_total_force
!-------------------------------------------------------------------------------
   SUBROUTINE marker_interpolation(iBody, xEc0,yEc0,zEc0,xNorm,yNorm,zNorm,  &
                                   sign,dUdn,pEc)

     USE global_parameters
     USE flow_parameters
     USE grid_arrays
     USE flow_arrays
     USE boundary_arrays
     USE GCM_arrays

     IMPLICIT NONE

     INTEGER          , INTENT (IN) :: iBody
     REAL(KIND=CGREAL), INTENT (IN) :: xEc0,yEc0,zEc0
     REAL(KIND=CGREAL), INTENT (IN) :: xNorm,yNorm,zNorm
     REAL(KIND=CGREAL), INTENT (IN) :: sign
     REAL(KIND=CGREAL), INTENT (OUT):: dUdn(3), pEc

     INTEGER :: i,j,k,ii,jj,kk,iRow, info
     INTEGER :: n, nG, iG, jG, kG

     REAL(KIND=CGREAL) :: xEc, yEc, zEc
     REAL(KIND=CGREAL) :: xIP, yIP, zIP, uIP, vIP, wIP
     REAL(KIND=CGREAL) :: alphaX,alphaY,alphaZ,minDelta
     REAL(KIND=CGREAL) :: dist, distMin, dist_int, p_inv_dist_int
     !**********************************************************

     ! for membrane-type structure, offset the marker point
     ! position by the virtual thickness
     if(unstruc_surface_type(iBody)==MEMBRANE) then
        xEc = xEc0 + sign*xNorm*membrane_tkns/2.0_CGREAL
        yEc = yEc0 + sign*yNorm*membrane_tkns/2.0_CGREAL
        zEc = zEc0 + sign*zNorm*membrane_tkns/2.0_CGREAL
     else
        xEc = xEc0
        yEc = yEc0 
        zEc = zEc0 
     endif
     !write(*,'(10F12.7)')xEc,yEc,zEc

     ! find closest dead cell
     distMin = 1.0E8_CGREAL
     DO n=1,nDead
        i = iDead(n)
        j = jDead(n)
        k = kDead(n)

        dist = (xc(i)-xEc)**2 + (yc(j)-yEc)**2  + (zc(k)-zEc)**2

        IF ( dist <= distMin ) THEN
           distMin = dist
           nG  = n
           iG  = i
           jG  = j
           kG  = k
        ENDIF
     ENDDO  ! end n

     ! search vicinity of closest ghost node to find nodes surrounding element
     DO i = iG-3, iG+3
        IF ( ( xc(i)-xEc)*(xc(i+1)-xEc ) <= 0.0_CGREAL ) ii = i
     ENDDO
     DO j = jG-3, jG+3
        IF ( ( yc(j)-yEc)*(yc(j+1)-yEc ) <= 0.0_CGREAL ) jj = j
     ENDDO
     DO k = kG-3, kG+3
        IF ( ( zc(k)-zEc)*(zc(k+1)-zEc ) <= 0.0_CGREAL ) kk = k
     ENDDO

! inverse distance sqr weighted interpolation
     p_inv_dist_int = 0.0_CGREAL
     dist_int       = 0.0_CGREAL

     DO k=0,1
     DO j=0,1
     DO i=0,1
        dist = (xc(ii+i)-xEc)**2 &
              +(yc(jj+j)-yEc)**2 &
              +(zc(kk+k)-zEc)**2

        IF ( iblank(ii+i,jj+j,kk+k) == 0 .OR. dead_cell(ii+i,jj+j,kk+k) == -1 ) THEN
           dist_int       = dist_int + (1.0_CGREAL/dist)
           p_inv_dist_int = p_inv_dist_int + (1.0_CGREAL/dist)*p(ii+i,jj+j,kk+k)
        ENDIF
      ENDDO
      ENDDO
      ENDDO

      DO k=0,1
      DO j=0,1
      DO i=0,1
         IF( iblank(ii+i,jj+j,kk+k) == 1 .AND. dead_cell(ii+i,jj+j,kk+k)== 0) THEN
            if (dist_int < 0.000001d0) then   ! no point is found for the interpolation
               !write(*,'(6F12.5)') xc(ii), yc(jj), zc(kk), dist_int
               pEc = 0.0_CGREAL
            else
               pEc = p_inv_dist_int/dist_int
               GOTO 567
            endif
         ENDIF
      ENDDO
      ENDDO
      ENDDO

      ! compute pressure at element centroid
      ! trilinear interpolation
      alphaX = (xEc-xc(ii))*dxcinv(ii+1)
      alphaY = (yEc-yc(jj))*dycinv(jj+1)
      alphaZ = (zEc-zc(kk))*dzcinv(kk+1)

      pEc  = p(ii,jj,kk)*(1.0_CGREAL - alphaX)*(1.0_CGREAL -alphaY)*(1.0_CGREAL - alphaZ) &
           + p(ii+1,jj,kk)*alphaX*(1.0_CGREAL - alphaY)*(1.0_CGREAL - alphaZ)             &
           + p(ii,jj+1,kk)*(1.0_CGREAL - alphaX)*alphaY*(1.0_CGREAL - alphaZ)             &
           + p(ii,jj,kk+1)*(1.0_CGREAL - alphaX)*(1.0_CGREAL - alphaY)*alphaZ             &
           + p(ii+1,jj+1,kk)*alphaX*alphaY*(1.0_CGREAL - alphaZ)             &
           + p(ii+1,jj,kk+1)*alphaX*(1.0_CGREAL - alphaY)*alphaZ             &
           + p(ii,jj+1,kk+1)*(1.0_CGREAL - alphaX)*alphaY*alphaZ             &
           + p(ii+1,jj+1,kk+1)*alphaX*alphaY*alphaZ

567   CONTINUE

      ! compute shear stress at element centroid
      ! find velocity at image point corresponding to ghost point

      uIP = 0.0_CGREAL
      vIP = 0.0_CGREAL
      wIP = 0.0_CGREAL

      DO iRow = 1,iRowMax

         ii = iDeadCellIndex(nG) + incI(iRow)
         jj = jDeadCellIndex(nG) + incJ(iRow)
         kk = kDeadCellIndex(nG) + incK(iRow)

         IF ( ii /= iG .OR. jj /= jG .OR. kk /= kG) THEN
            uIP = uIP + coeffGCMDeadD(iRow,nG)* u(ii,jj,kk)
            vIP = vIP + coeffGCMDeadD(iRow,nG)* v(ii,jj,kk)
            wIP = wIP + coeffGCMDeadD(iRow,nG)* w(ii,jj,kk)
         ELSE
            uIP = uIP + coeffGCMDeadD(iRow,nG)* uBodyInterceptDead(nG)
            vIP = vIP + coeffGCMDeadD(iRow,nG)* vBodyInterceptDead(nG)
            wIP = wIP + coeffGCMDeadD(iRow,nG)* wBodyInterceptDead(nG)
         ENDIF ! ii

      ENDDO ! iRow
     !---- dUdn -------
     dUdn(1)= (uIP - u(iG,jG,kG)) / probeLengthDead(nG) * (-sign)
     dUdn(2)= (vIP - v(iG,jG,kG)) / probeLengthDead(nG) * (-sign)
     dUdn(3)= (wIP - w(iG,jG,kG)) / probeLengthDead(nG) * (-sign)


     ! compute the tangential component, dU/dn = (1 - nn) dU/dn
     !dotNorm = dUdn(1)*xNorm + dUdn(2)*yNorm + dUdn(3)*zNorm

     !dUdn(1)= dUdn(1) - dotNorm * xNorm
     !dUdn(2)= dUdn(2) - dotNorm * yNorm
     !dUdn(3)= dUdn(3) - dotNorm * zNorm

     !write(*,'(I5,10F12.5)')m, coeffU(1:9)
     !write(*,'(9F12.5)') xM,yM,zM,uM,vM,wM,uIP,vIP,wIP
     !write(*,'(8F12.5)') dUdn(1:3), pM

   END SUBROUTINE marker_interpolation
!---------------------------------------------------------
  SUBROUTINE pseudo_inverse(A, M, N)

! this routine computes the left pseudo-inverse of A
! of dimension (M,N).
    USE global_parameters
    USE flow_parameters

    IMPLICIT NONE   
   
    INTEGER          ,INTENT(IN)     :: M, N
    REAL(KIND=CGREAL),INTENT(INOUT)  :: A (iRowMax+1, iRowMax)

    !...local variable
    INTEGER            :: i,j,k
    INTEGER            :: N2, LDA, LDU, LDVT, LWORK, INFO
    REAL(KIND=CGREAL)  :: S(N), U(M,M), VT(N,N)  !Note: dummy arguments can be
                                                 ! to define an automatic array.
    REAL(KIND=CGREAL), DIMENSION(:,:), ALLOCATABLE  :: WORK
!**********************************************************
     
    LDA   = iRowMax+1
    LDU   = M
    LDVT  = N

! according the LAPACK manual, the following line for LWORK 
! should be enough. But on some computers I found LWORK has to be
! much larger.
!   LWORK = MAX(3*MIN(M,N)+MAX(M,N), 5*MIN(M,N)-4) 

    LWORK = MAX(3*MIN(M,N)+MAX(M,N), 5*MIN(M,N)-4) * 2

    ALLOCATE(WORK(LWORK, LWORK))
    
!   print*, 'LWORK = ', LWORK

! call the LAPACK routine to compute the SVD decomposition
! A = U * S * V^T. Only first N columns of U are returned.
 
    CALL DGESVD('S', 'A', M, N, A, LDA, S, U, LDU, VT, LDVT, WORK, &
                LWORK, INFO )

    if (INFO < 0) then
       write(STDOUT,*)'pseudo_inverse: INFO < 0, the SVD argument had an illegal value.'
    elseif (INFO > 0) then   
       write(STDOUT,*)'pseudo_inverse: DBDSQR  did  not  converge!' 
    endif

    N2 = N
    DO j=1,N
       IF (S(j) < 1e-8*S(1) ) THEN
          N2 = j-1
          EXIT  ! discard the small singular values
       ENDIF
       DO i=1,M
          U(i,j) = U(i,j) / S(j)
       ENDDO
    ENDDO

    A = 0.0_CGREAL

    DO j=1,M
    DO i=1,N
      DO k=1,N2
        A(j,i) = A(j,i) + VT(k,i) * U(j,k)
      ENDDO  
    ENDDO
    ENDDO

    DEALLOCATE(WORK)       
  END SUBROUTINE pseudo_inverse
!---------------------------------------------------------
