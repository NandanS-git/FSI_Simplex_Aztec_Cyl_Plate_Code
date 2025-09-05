!------------------------------------------    
!  SUBROUTINE write_monitor() 
!  SUBROUTINE write_dump()
!  SUBROUTINE write_minmaxvals
!  SUBROUTINE vorticity()
!  SUBROUTINE divergence()
!------------------------------------------    

!------------------------------------------    
    SUBROUTINE write_monitor() 

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays

    IMPLICIT NONE
    INTEGER                 :: i,j,k
    INTEGER, DIMENSION(3)   :: maxcflloc,minddfloc
    REAL(KIND=CGREAL)       :: maxcfl,minddf,rnDim

! cfl = dt*{ |u|/dx  + |v|/dy + |w|/dz }
! diagonal dominance factor of advection diffusion equation
!  = (1 + rx + ry + rz)/(rx + ry + rz)

    nlv = 0.0_CGREAL
    nlw = 0.0_CGREAL

    rnDim = REAL((nDim-DIM_2D),KIND=CGREAL)

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1
      nlv(i,j,k) = dt*( abs(u(i,j,k))*dxinv(i)   &
                       +abs(v(i,j,k))*dyinv(j)   &
                       +abs(w(i,j,k))*dzinv(k) ) &
                 *( 1.0_CGREAL-(REAL(iblank(i,j,k),KIND=CGREAL)) )

      nlw(i,j,k) =  dt*reinv* ( dxinv(i)**2       &
                               +dyinv(j)**2       &
                               +rnDim*dzinv(k)**2 )
      nlw(i,j,k) = 1.0_CGREAL + 1.0_CGREAL/nlw(i,j,k)

    ENDDO
    ENDDO
    ENDDO

    maxcfl    = MAXVAL(nlv(1:nx-1,1:ny-1,1:nz-1))
    maxcflloc = MAXLOC(nlv(1:nx-1,1:ny-1,1:nz-1))

    WRITE(STDOUT,'(A,E15.7,A,3(2X,I4))')' Max CFL              = ',maxcfl,' at ',maxcflloc

    minddf    = MINVAL(nlw(1:nx-1,1:ny-1,1:nz-1))
    minddfloc = MINLOC(nlw(1:nx-1,1:ny-1,1:nz-1))

    WRITE(STDOUT,'(A,E15.7,A,3(2X,I4))')' Min Diagonal Dom. Fac AD = ',minddf,' at ',minddfloc
    WRITE(998,'(F15.6,1X,F12.5,3(2X,I4), F12.5)') time, maxcfl, maxcflloc, minddf

    CALL divergence()

    CALL write_minmaxvals()

    END SUBROUTINE write_monitor 
!------------------------------------------
!    
!------------------------------------------    
    SUBROUTINE write_minmaxvals() 

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE GCM_arrays

    IMPLICIT NONE
    INTEGER                 :: i,j,k

    !PRINT*, 'Min-Max of U = ',minval(u(1:nx-1,1:ny-1,1:nz-1)),maxval(u(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of V = ',minval(v(1:nx-1,1:ny-1,1:nz-1)),maxval(v(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of W = ',minval(w(1:nx-1,1:ny-1,1:nz-1)),maxval(w(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of P = ',minval(p(1:nx-1,1:ny-1,1:nz-1)),maxval(p(1:nx-1,1:ny-1,1:nz-1))

    !PRINT*, 'Min-Max of FACE_U = ',minval(face_u(1:nx-1,1:ny-1,1:nz-1)),maxval(face_u(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of FACE_V = ',minval(face_v(1:nx-1,1:ny-1,1:nz-1)),maxval(face_v(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of FACE_W = ',minval(face_w(1:nx-1,1:ny-1,1:nz-1)),maxval(face_w(1:nx-1,1:ny-1,1:nz-1))

    write(6,'(a,2E15.5)') , 'Min-Max of U(0: = ',minval(u(0:nx+1,0:ny+1,0:nz+1)),maxval(u(0:nx+1,0:ny+1,0:nz+1))
    write(6,'(a,2E15.5)') , 'Min-Max of V(0: = ',minval(v(0:nx+1,0:ny+1,0:nz+1)),maxval(v(0:nx+1,0:ny+1,0:nz+1))
    write(6,'(a,2E15.5)') , 'Min-Max of W(0: = ',minval(w(0:nx+1,0:ny+1,0:nz+1)),maxval(w(0:nx+1,0:ny+1,0:nz+1))
    write(6,'(a,2E15.5)') , 'Min-Max of P(0: = ',minval(p(0:nx+1,0:ny+1,0:nz+1)),maxval(p(0:nx+1,0:ny+1,0:nz+1))

    !PRINT*, 'Min-Max of DIV  = ',minval(div     (1:nx-1,1:ny-1,1:nz-1)),maxval(div   (1:nx-1,1:ny-1,1:nz-1))

    !PRINT*, 'Min-Max of FACE_U = ',minval(face_u(1:nx-1,1:ny-1,1:nz-1)),maxval(face_u(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of FACE_V = ',minval(face_v(1:nx-1,1:ny-1,1:nz-1)),maxval(face_v(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of FACE_W = ',minval(face_w(1:nx-1,1:ny-1,1:nz-1)),maxval(face_w(1:nx-1,1:ny-1,1:nz-1))

    !PRINT*, 'Min-Max of NLU = ',minval(nlu(1:nx-1,1:ny-1,1:nz-1)),maxval(nlu(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of NLV = ',minval(nlv(1:nx-1,1:ny-1,1:nz-1)),maxval(nlv(1:nx-1,1:ny-1,1:nz-1))
    !PRINT*, 'Min-Max of NLW = ',minval(nlw(1:nx-1,1:ny-1,1:nz-1)),maxval(nlw(1:nx-1,1:ny-1,1:nz-1))
    

    END SUBROUTINE write_minmaxvals 
!------------------------------------------
!
!------------------------------------------    
    SUBROUTINE write_dump() 

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays

    IMPLICIT NONE
   
    REAL                      :: fsmach,alp,density,xhat,yhat
    INTEGER                   :: i,j,k,iBody,n,m,nCylinder
    CHARACTER*13              :: fname1
    CHARACTER*20              :: fname2

    PRINT*,'Writing out dump file'
    IF ( ntime >= 0 .AND. ntime .le. 9  )            &
        write(fname1,341)ntime
    IF ( ntime >= 10 .AND. ntime .le.99 )            &
        write(fname1,342)ntime
    IF ( ntime >= 100 .AND. ntime .le. 999 )         &
        write(fname1,343)ntime
    IF ( ntime >= 1000 .AND. ntime .le. 9999 )       &
        write(fname1,344)ntime
    IF ( ntime >= 10000 .AND. ntime .le. 99999 )     &
        write(fname1,345)ntime
    IF ( ntime >= 100000 .AND. ntime .le. 999999 )   &
        write(fname1,346)ntime
    IF ( ntime >= 1000000 .AND. ntime .le. 9999999 ) &
        write(fname1,347)ntime

341     format('q.000000',i1)
342     format('q.00000',i2)
343     format('q.0000',i3)
344     format('q.000',i4)
345     format('q.00',i5)
346     format('q.0',i6)
347     format('q.',i7)

    OPEN(UNIT=70,FILE=fname1,STATUS='UNKNOWN')

    call vorticity()

    !-------------------------------
    IF (format_dump == TECPLOT  ) THEN
    !-------------------------------
    IF (nDim == DIM_2D) THEN
      write(70,*)'VARIABLES="X","Y","U","V","P","OZ","IBLANK","GHOST"'
      write(70,*)'ZONE F=POINT, I=',nx-1,', J=',ny-1
      k = 1
      do j=1,ny-1
      do i=1,nx-1
         write(70,122)xc(i),yc(j),u(i,j,k),v(i,j,k),p(i,j,k)       &
                     ,nlw(i,j,k), iblank(i,j,k),ghostcellmark(i,j,k)
      enddo
      enddo
    ELSE

      write(70,*)'VARIABLES="X","Y","Z","U","V","W","P","OX","OY","OZ","LMD","IBLANK","ghost"'
      write(70,*)'ZONE F=POINT, I=',nx-1,', J=',ny-1,' K=',nz-1
      do k=1,nz-1
      do j=1,ny-1
      do i=1,nx-1
         write(70,123)xc(i),yc(j),zc(k),u(i,j,k),v(i,j,k),w(i,j,k),p(i,j,k)   &
                     ,nlu(i,j,k),nlv(i,j,k),nlw(i,j,k),lmd(i,j,k)             &
                     ,iblank(i,j,k),ghostcellmark(i,j,k) 
      enddo
      enddo
      enddo

    ENDIF

127 FORMAT(7(2x,e14.7),2(2x,i4))
      
    !--------------
    ENDIF ! tecplot
    !--------------

    !   Marker points viz file
    IF ( boundary_motion == MOVING_BOUNDARY ) THEN
      IF ( ntime >= 0 .AND. ntime .le. 9  )            &
        write(fname2,441)ntime
      IF ( ntime >= 10 .AND. ntime .le.99 )            &
        write(fname2,442)ntime
      IF ( ntime >= 100 .AND. ntime .le. 999 )         &
        write(fname2,443)ntime
      IF ( ntime >= 1000 .AND. ntime .le. 9999 )       &
        write(fname2,444)ntime
      IF ( ntime >= 10000 .AND. ntime .le. 99999 )     &
        write(fname2,445)ntime
      IF ( ntime >= 100000 .AND. ntime .le. 999999 )   &
        write(fname2,446)ntime
      IF ( ntime >= 1000000 .AND. ntime .le. 9999999 ) &
        write(fname2,447)ntime
441     format('marker.000000',i1)
442     format('marker.00000',i2)
443     format('marker.0000',i3)
444     format('marker.000',i4)
445     format('marker.00',i5)
446     format('marker.0',i6)
447     format('marker.',i7)

      OPEN(UNIT=234,FILE=fname2,STATUS='UNKNOWN')

      WRITE(234,*)'TITLE="3D TRIANGULAR SURFACE DATA"'
      WRITE(234,*)'VARIABLES= "X","Y","Z","u","v","w"'
 
      DO iBody = 1, nBody
         WRITE(234,*)'ZONE T="unstruc"','N=',nPtsBodyMarker(iBody),  &
                     'E=',totNumTriElem(iBody),'F=FEPOINT  ET=TRIANGLE'
         DO i=1,nPtsBodyMarker(iBody)
            write(234,'(6F15.7)') xBodyMarker(i,iBody),yBodyMarker(i,iBody),zBodyMarker(i,iBody), &
                                  uBodyMarker(i,iBody),vBodyMarker(i,iBody),wBodyMarker(i,iBody)
         ENDDO ! i
 
         DO  j=1,totNumTriElem(iBody)
            WRITE(234,'(3I10)') triElemNeig(1,j,iBody),triElemNeig(2,j,iBody),triElemNeig(3,j,iBody)
         ENDDO
 
      ENDDO
      CLOSE(234)

    END IF ! boundary_motion
        

   !------------FIELDVIEW-----------------------------------
   IF (format_dump == FIELDVIEW) THEN
      fsmach = 0.0
      alp    = 0.0 
      density= 1.0
      WRITE(70,*)nx,ny,nz
      WRITE(70,*)fsmach,alp,re,time
      WRITE(70,*)(((density,i=1,nx),j=1,ny),k=1,nz ),   &
                 (((u(i,j,k),i=1,nx),j=1,ny),k=1,nz),   & 
                 (((v(i,j,k),i=1,nx),j=1,ny),k=1,nz),   & 
                 (((w(i,j,k),i=1,nx),j=1,ny),k=1,nz),   & 
                 (((p(i,j,k),i=1,nx),j=1,ny),k=1,nz) 
    ENDIF

    CLOSE(70)
    !------------FIELDVIEW-----------------------------------

!122 format(6(2x,e14.7),2x,i2)
122 format(6(2x,e14.7),2(2x,i2)) 
!123 format(11(2x,e14.7),3(2x,i2))
123 format(11(2x,e14.7),2(2x,i2))
124 format(6(2x,e14.7),2x,i2)
129 format(7(2x,e14.7),2(2x,i2))
130 format(3(2x,e15.7))

    END SUBROUTINE write_dump


!------------------------------------------------    
! three components of vorticity in nlu, nlv, nlw
!------------------------------------------------    
    SUBROUTINE vorticity()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays
    USE GCM_arrays

    IMPLICIT NONE
    
    INTEGER           :: i,j,k,ok
    REAL(KIND=CGREAL) :: un,us,uf,ub
    REAL(KIND=CGREAL) :: ve,vw,vf,vb
    REAL(KIND=CGREAL) :: wn,ws,we,ww
    REAL(KIND=CGREAL) :: flag,dmy,LMD_MAX
    REAL(KIND=CGREAL) :: dudx,dudy,dudz,dvdx,dvdy,dvdz,dwdx,dwdy,dwdz
    COMPLEX*16        :: gradV(3,3), eigV(3), DUMMY(1,1), WORK2(6)

    nlu(0:,0:,0:) = 0.0_CGREAL
    nlv(0:,0:,0:) = 0.0_CGREAL
    nlw(0:,0:,0:) = 0.0_CGREAL
    lmd(0:,0:,0:) = 0.0_CGREAL    

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1
      wn = ( fy(j+1)*w(i,j+1,k) + (1.0_CGREAL-fy(j+1))*w(i,j,k)   ) 

      ws = ( fy(j)  *w(i,j,k)   + (1.0_CGREAL-fy(j)  )*w(i,j-1,k) )

      vf = ( fz(k+1)*v(i,j,k+1) + (1.0_CGREAL-fz(k+1))*v(i,j,k)   )

      vb = ( fz(k)  *v(i,j,k)   + (1.0_CGREAL-fz(k)  )*v(i,j,k-1) )

      we = ( fx(i+1)*w(i+1,j,k) + (1.0_CGREAL-fx(i+1))*w(i,j,k)   )

      ww = ( fx(i)  *w(i,j,k)   + (1.0_CGREAL-fx(i)  )*w(i-1,j,k) )

      uf = ( fz(k+1)*u(i,j,k+1) + (1.0_CGREAL-fz(k+1))*u(i,j,k)   )

      ub = ( fz(k)  *u(i,j,k)   + (1.0_CGREAL-fz(k)  )*u(i,j,k-1) )

      ve = ( fx(i+1)*v(i+1,j,k) + (1.0_CGREAL-fx(i+1))*v(i,j,k)   )

      vw = ( fx(i)  *v(i,j,k)   + (1.0_CGREAL-fx(i)  )*v(i-1,j,k) )

      un = ( fy(j+1)*u(i,j+1,k) + (1.0_CGREAL-fy(j+1))*u(i,j,k)   )

      us = ( fy(j)  *u(i,j,k)   + (1.0_CGREAL-fy(j)  )*u(i,j-1,k) )

 

      flag = (1.0_CGREAL-iblank(i,j,k)) !*(1.0_CGREAL-ghostCellMark(i,j,k))

      dudx = (face_u(i+1,j,k)-face_u(i,j,k))*dxinv(i)
      dvdy = (face_v(i,j+1,k)-face_v(i,j,k))*dyinv(j)
      dwdz = (face_w(i,j,k+1)-face_w(i,j,k))*dzinv(k)

      dudy = ( un - us )*dyinv(j)
      dudz = ( uf - ub )*dzinv(k)
      dvdz = ( vf - vb )*dzinv(k) 
      dvdx = ( ve - vw )*dxinv(i)
      dwdy = ( wn - ws )*dyinv(j) 
      dwdx = ( we - ww )*dxinv(i)

      gradV(1,1) = dudx
      gradV(2,2) = dvdy
      gradV(3,3) = dwdz 

      gradV(1,2) = dudy
      gradV(1,3) = dudz

      gradV(2,1) = dvdx
      gradV(2,3) = dvdz

      gradV(3,1) = dwdx
      gradV(3,2) = dwdy


      !nlu(i,j,k) =(  ( wn - ws )*dyinv(j)       &
      !              -( vf - vb )*dzinv(k) )*flag
      nlu(i,j,k) =( dwdy - dvdz) *flag
      nlv(i,j,k) =( dudz - dwdx) *flag
      nlw(i,j,k) =( dvdx - dudy) *flag


      !nlv(i,j,k) =(  ( uf - ub )*dzinv(k)  &
      !              -( we - ww )*dxinv(i) )*flag


      !nlw(i,j,k) =(  ( ve - vw )*dxinv(i)  & 
      !              -( un - us )*dyinv(j) )*flag

      !...Find the solution using the LAPACK routine ZGEEV
      CALL ZGEEV('N', 'N', 3, gradV, 3, eigV, DUMMY, 1, DUMMY,      &
                  1, WORK2, 6, WORK2, ok)
       
      !... Output the Eigenvalues
      IF (ok .eq. 0) THEN
         LMD_MAX = MAX ( AIMAG(eigV(1)),AIMAG(eigV(2)),AIMAG(eigV(3)) )
      ELSE
         WRITE (*,*) "An error occured"
      ENDIF

      lmd(i,j,k) = LMD_MAX
    ENDDO
    ENDDO
    ENDDO


    END SUBROUTINE vorticity

!-------------------------------------------------------------------------------
   SUBROUTINE divergence()

    USE global_parameters
    USE flow_parameters
    USE flow_arrays
    USE grid_arrays
    USE boundary_arrays
    USE multiuse_arrays

    IMPLICIT NONE

    INTEGER              :: i,j,k
    REAL(KIND=CGREAL)    :: dsum,divmax,divmin,flag
    INTEGER , DIMENSION(1:3):: maxl,minl

! div = [ d(U)/dx + d(V)/dy + d(W)/dz ] 

    dsum          = 0.0_CGREAL
    div(0:,0:,0:) = 0.0_CGREAL

    DO k = 1,nz-1
    DO j = 1,ny-1
    DO i = 1,nx-1
      div(i,j,k)    = ( ( face_u(i+1,j,k) - face_u(i,j,k) )*dxinv(i)  &
                       +( face_v(i,j+1,k) - face_v(i,j,k) )*dyinv(j)  &
                       +( face_w(i,j,k+1) - face_w(i,j,k) )*dzinv(k) )

      flag = (1.0_CGREAL-iblank(i,j,k))*(1.0_CGREAL-ghostCellMark(i,j,k))

      div(i,j,k)    = div(i,j,k) * flag
      dsum = dsum + div(i,j,k)
    ENDDO
    ENDDO
    ENDDO

    divmax = MAXVAL(abs(div(1:nx-1,1:ny-1,1:nz-1)))
    maxl   = MAXLOC(div(1:nx-1,1:ny-1,1:nz-1))

    WRITE(STDOUT,'(A,E15.7,A,3(2X,I4))') 'Max Divergence       = ',divmax,' at ',maxl

   END SUBROUTINE divergence
!-------------------------------------------------------------------------------
