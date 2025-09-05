!------------------------------------------------------------------------------
   SUBROUTINE place_bodies_local()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USe usr_module      

    IMPLICIT NONE


!...Loop variables
    INTEGER           :: i,j,k,m,iBody
        REAL(KIND=CGREAL) :: ap,pp,tp
!------------------------------------------------ 
    
    ! Set pose bodies flag



!        assign body coordinates
        DO iBody = 1, nBody

                m=0
                xBodyMarker(m,iBody)=xcent(iBody)
        yBodyMarker(m,iBody)=ycent(iBody)
        zBodyMarker(m,iBody)=zcent(iBody)

        ENDDO

!        pose body
!        local coordinates
        DO iBody = 1, nBody

                DO m=0,nPtsBodyMarker(iBody)
                        xBodyMarker(m,iBody)=xBodyMarker(m,iBody) + xcentConstr(iBody)
                        yBodyMarker(m,iBody)=yBodyMarker(m,iBody) + ycentConstr(iBody)
                        zBodyMarker(m,iBody)=zBodyMarker(m,iBody) + zcentConstr(iBody) 
                ENDDO

                ap = angxinit(iBody)
                pp = angyinit(iBody)
                tp = angzinit(iBody) 

                call rotate_bodies_origin(iBody,ap,pp,tp)

                DO m=1,nPtsBodyMarker(iBody)
                        xBMPosition(m,iBody)=xBodyMarker(m,iBody)
            yBMPosition(m,iBody)=yBodyMarker(m,iBody)
            zBMPosition(m,iBody)=zBodyMarker(m,iBody)
                ENDDO
                
        ENDDO

        END SUBROUTINE place_bodies_local
!------------------------------------------------------------------------------
   SUBROUTINE place_bodies_whole()

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USe usr_module      

    IMPLICIT NONE


!...Loop variables
    INTEGER           :: i,j,k,iBody

!...Local variables
    INTEGER           :: m,n

    REAL(KIND=CGREAL) :: ap,pp,tp, xTemp, yTemp, zTemp
        REAL(KIND=CGREAL) :: m11,m12,m13,m21,m22,m23,m31,m32,m33
!------------------------------------------------ 
    
    ! Set pose bodies flag


!        whole body coordinates

!        place bodies in whole body coordinates
        DO iBody = 2, nBody

                DO m=0,nPtsBodyMarker(iBody)
                        xBMPosition(m,iBody)=xBMPosition(m,iBody) + xPivot(iBody) 
            yBMPosition(m,iBody)=yBMPosition(m,iBody) + yPivot(iBody)
            zBMPosition(m,iBody)=zBMPosition(m,iBody) + zPivot(iBody)
                ENDDO

!
!        Rotate wings
!        DO iBody = 2, nBody

!                initial angles                

                if (freqangz(iBody).eq.0.0d0) then
                        ap = angvyinit(iBody) + ampangy(iBody) * SIN( angyphase(iBody) ) - angvzinit(iBody)
                        pp = angvxinit(iBody) + ampangx(iBody) * SIN( angxphase(iBody) )
                        tp = 0.0D0  

!                        Put body on BodyMarker and rotate
        
                        call rotate_wing(iBody,ap,pp,tp)

!                        rotation to stroke plane

                        ap=angvzinit(iBody) !stroke plane angle

                        call rotate_wing_strokeplane(iBody,ap)

                ELSE
                        ap = angvyinit(iBody) + ampangy(iBody) * SIN( angyphase(iBody) )
                        pp = angvxinit(iBody) + ampangx(iBody) * SIN( angxphase(iBody) )
                        tp = angvzinit(iBody) + ampangz(iBody) * SIN( angzphase(iBody) )  

!                Put body on BodyMarker and rotate
        
                        call rotate_wing(iBody,ap,pp,tp)

                endif


                
        ENDDO !iBody

!        Put body=1 on BodyMarker

        iBody=1

        DO m=0,nPtsBodyMarker(iBody)

                xBodyMarker(m,iBody)=xBMPosition(m,iBody)
                yBodyMarker(m,iBody)=yBMPosition(m,iBody)
                zBodyMarker(m,iBody)=zBMPosition(m,iBody)

        ENDDO

!
!        Rotate whole body around origin

                ap=angvxinit(iBody) + ampangx(iBody)*SIN( angxphase(iBody) )
                pp=angvyinit(iBody) + ampangy(iBody)*SIN( angyphase(iBody) )                
                tp=angvzinit(iBody) + ampangz(iBody)*SIN( angzphase(iBody) )

!                Rotate bodies
                call rotate_body_origin(ap,pp,tp)

                DO n = 1, nBody

                        DO m=1,nPtsBodyMarker(n)
                                xBodyMarker(m,n)=xBodyMarker(m,n) + xPivot(1)
                                yBodyMarker(m,n)=yBodyMarker(m,n) + yPivot(1)
                                zBodyMarker(m,n)=zBodyMarker(m,n) + zPivot(1)
                        ENDDO        


                ENDDO
!                

        END SUBROUTINE place_bodies_whole
!------------------------------------------------------------------------------
   SUBROUTINE forced_motion_bodies
!!! Written by Paulo Ferreira de Sousa on 03/03/2009

    USE global_parameters
    USE flow_parameters
        USE boundary_arrays

    IMPLICIT NONE

    INTEGER                        ::iBody,m,n
        REAL(KIND=CGREAL) ::        ap,pp,tp
        REAL(KIND=CGREAL) ::        xBodyMarkerOld(nPtsMax,nBody), & 
                                                        yBodyMarkerOld(nPtsMax,nBody), & 
                                                        zBodyMarkerOld(nPtsMax,nBody)


        DO iBody = 1, nBody
                DO m=1,nPtsBodyMarker(iBody)
                        xBodyMarkerOld(m,iBody)=xBodyMarker(m,iBody)
            yBodyMarkerOld(m,iBody)=yBodyMarker(m,iBody)
            zBodyMarkerOld(m,iBody)=zBodyMarker(m,iBody)
                ENDDO
        ENDDO

!        Move wings

        DO iBody = 2, nBody


                !Rotate wings
                if (freqangz(iBody).eq.0.0d0) then

                        angvx(iBody) = angvxinit(iBody)   &
                                                        + ampangx(iBody)   &
                                                        * SIN(2.0_CGREAL*PI*freqangx(iBody)*time + angxphase(iBody) )
                        angvy(iBody) = angvyinit(iBody)   &
                                                        + ampangy(iBody)    &
                                                        * SIN(2.0_CGREAL*PI*freqangy(iBody)*time + angyphase(iBody) ) - angvzinit(iBody)
                        !                Put body on BodyMarker and rotate

                        call rotate_wing(iBody,angvy(iBody),angvx(iBody),0.0d0)

                        !                rotation to stroke plane


                        call rotate_wing_strokeplane(iBody,angvzinit(iBody))

                else
                        angvx(iBody) = angvxinit(iBody)   &
                                                                + ampangx(iBody)   &
                                                                * SIN(2.0_CGREAL*PI*freqangx(iBody)*time + angxphase(iBody) )
                        angvy(iBody) = angvyinit(iBody)   &
                                                                + ampangy(iBody)    &
                                                                * SIN(2.0_CGREAL*PI*freqangy(iBody)*time + angyphase(iBody) )
                        angvz(iBody) = angvzinit(iBody)   &
                                                                + ampangz(iBody)    &
                                                                * SIN(2.0_CGREAL*PI*freqangz(iBody)*time + angzphase(iBody) )  


!                        Put body on BodyMarker and rotate

                        call rotate_wing(iBody,angvy(iBody),angvx(iBody),angvz(iBody))

                endif






                vxcent(iBody) = vxcentTrans(iBody)  &
                        + ampx(iBody)*SIN(2.0_CGREAL*PI*freqx(iBody)*time)
                vycent(iBody) = vycentTrans(iBody)  &
                                                        + ampy(iBody)*SIN(2.0_CGREAL*PI*freqy(iBody)*time)
                vzcent(iBody) = vzcentTrans(iBody)  &
                                                        + ampz(iBody)*SIN(2.0_CGREAL*PI*freqz(iBody)*time)
                

                xPivot(iBody)=xPivot(iBody) + dt*vxcent(iBody)
                yPivot(iBody)=yPivot(iBody) + dt*vycent(iBody)
                zPivot(iBody)=zPivot(iBody) + dt*vzcent(iBody)

                xcent (iBody)=xBodyMarker(0,iBody)
                ycent (iBody)=yBodyMarker(0,iBody)
                zcent (iBody)=zBodyMarker(0,iBody)

        ENDDO !iBody

!        Move whole body

        iBody=1

!        Put body=1 on BodyMarker

                iBody=1

                DO m=0,nPtsBodyMarker(iBody)

                        xBodyMarker(m,iBody)=xBMPosition(m,iBody)
                        yBodyMarker(m,iBody)=yBMPosition(m,iBody)
                        zBodyMarker(m,iBody)=zBMPosition(m,iBody)

                ENDDO

                !Rotate whole body
                angvx(iBody) = angvxinit(iBody)   &
                                                        + ampangx(iBody)   &
                                                        * SIN(2.0_CGREAL*PI*freqangx(iBody)*time + angxphase(iBody) )
                angvy(iBody) = angvyinit(iBody)   &
                                                        + ampangy(iBody)    &
                                                        * SIN(2.0_CGREAL*PI*freqangy(iBody)*time + angyphase(iBody) )
                angvz(iBody) = angvzinit(iBody)   &
                                                        + ampangz(iBody)    &
                                                        * SIN(2.0_CGREAL*PI*freqangz(iBody)*time + angzphase(iBody) )  


                call rotate_body_origin(angvy(iBody),angvx(iBody),angvz(iBody))




                vxcent(iBody) = vxcentTrans(iBody)  &
                        + ampx(iBody)*SIN(2.0_CGREAL*PI*freqx(iBody)*time)
                vycent(iBody) = vycentTrans(iBody)  &
                                                        + ampy(iBody)*SIN(2.0_CGREAL*PI*freqy(iBody)*time)
                vzcent(iBody) = vzcentTrans(iBody)  &
                                                        + ampz(iBody)*SIN(2.0_CGREAL*PI*freqz(iBody)*time)

                xPivot(iBody)=xPivot(iBody) + dt*vxcent(iBody)
                yPivot(iBody)=yPivot(iBody) + dt*vycent(iBody)
                zPivot(iBody)=zPivot(iBody) + dt*vzcent(iBody)


                DO n = 1, nBody

                        DO m=1,nPtsBodyMarker(n)
                                xBodyMarker(m,n)=xBodyMarker(m,n) + xPivot(1)
                                yBodyMarker(m,n)=yBodyMarker(m,n) + yPivot(1)
                                zBodyMarker(m,n)=zBodyMarker(m,n) + zPivot(1)
                        ENDDO                        

                ENDDO
        
 1001        FORMAT(1X,I3,3(1X,E15.8))


!...Update location of boundary points
!...Update centroid location
!
!      n+1     n
!    x    -  x                
!    - i     - i        n+1
!   ------------   =  v   
!         dt          - i 

    DO n=1,nBody

          DO m=1,nPtsBodyMarker(n)
            uBodyMarker(m,n)= ( xBodyMarker(m,n) - xBodyMarkerOld(m,n) )/dt
            vBodyMarker(m,n)= ( yBodyMarker(m,n) - yBodyMarkerOld(m,n) )/dt
            wBodyMarker(m,n)= ( zBodyMarker(m,n) - zBodyMarkerOld(m,n) )/dt
          ENDDO ! m

    ENDDO ! n




   END SUBROUTINE forced_motion_bodies
!------------------------------------------------------------------------------
   SUBROUTINE rotate_wing(iBody,ap,pp,tp)

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USe usr_module      

    IMPLICIT NONE


!...Loop variables
    INTEGER           :: i,j,k,iBody

!...Local variables
    INTEGER           :: m

    REAL(KIND=CGREAL) :: ap,pp,tp, xTemp, yTemp, zTemp
        REAL(KIND=CGREAL) :: m11,m12,m13,m21,m22,m23,m31,m32,m33
!------------------------------------------------ 

                
                DO m=0,nPtsBodyMarker(iBody)

                                xBodyMarker(m,iBody)=xBMPosition(m,iBody)
                                yBodyMarker(m,iBody)=yBMPosition(m,iBody)
                                zBodyMarker(m,iBody)=zBMPosition(m,iBody)


                                xTemp=xBodyMarker(m,iBody) - xPivot(iBody)
                                yTemp=yBodyMarker(m,iBody) - yPivot(iBody)
                                zTemp=zBodyMarker(m,iBody) - zPivot(iBody)

                                
!                                        RY                
                                m11= cos(ap)
                                m12=0.0
                                m13= sin(ap)
                                m21= 0.0
                                m22= 1.0 
                                m23= 0.0
                                m31=-sin(ap)
                                m32= 0.0
                                m33= cos(ap)
                                xBodyMarker(m,iBody)= xPivot(iBody) + m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= yPivot(iBody) + m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= zPivot(iBody) + m31*xTemp + m32*yTemp + m33*zTemp

                                xTemp=xBodyMarker(m,iBody) - xPivot(iBody)
                                yTemp=yBodyMarker(m,iBody) - yPivot(iBody)
                                zTemp=zBodyMarker(m,iBody) - zPivot(iBody)

!                                        RX
                                m11= 1.0
                                m12= 0.0
                                m13= 0.0
                                m21= 0.0
                                m22= cos(pp) 
                                m23=-sin(pp)
                                m31= 0.0
                                m32= sin(pp)
                                m33= cos(pp)
                                xBodyMarker(m,iBody)= xPivot(iBody) + m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= yPivot(iBody) + m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= zPivot(iBody) + m31*xTemp + m32*yTemp + m33*zTemp


                                xTemp=xBodyMarker(m,iBody) - xPivot(iBody)
                                yTemp=yBodyMarker(m,iBody) - yPivot(iBody)
                                zTemp=zBodyMarker(m,iBody) - zPivot(iBody)

!                                        RZ
                                m11= cos(tp)
                                m12=-sin(tp)
                                m13= 0.0
                                m21= sin(tp)
                                m22= cos(tp)
                                m23= 0.0
                                m31= 0.0
                                m32= 0.0
                                m33= 1.0
                                xBodyMarker(m,iBody)= xPivot(iBody) + m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= yPivot(iBody) + m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= zPivot(iBody) + m31*xTemp + m32*yTemp + m33*zTemp

                ENDDO


        END SUBROUTINE rotate_wing
!------------------------------------------------------------------------------
   SUBROUTINE rotate_body_origin(ap,pp,tp)

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USe usr_module      

    IMPLICIT NONE


!...Loop variables
    INTEGER           :: i,j,k,iBody

!...Local variables
    INTEGER           :: m

    REAL(KIND=CGREAL) :: ap,pp,tp, xTemp, yTemp, zTemp
        REAL(KIND=CGREAL) :: m11,m12,m13,m21,m22,m23,m31,m32,m33
!------------------------------------------------ 

        DO iBody = 1, nBody
                
!                DO m=0,nPtsBodyMarker(iBody)
!                        xBodyMarker(m,iBody)=xBMPosition(m,iBody)
!            yBodyMarker(m,iBody)=yBMPosition(m,iBody)
!            zBodyMarker(m,iBody)=zBMPosition(m,iBody)
!                ENDDO

                DO m=0,nPtsBodyMarker(iBody)

                                xTemp=xBodyMarker(m,iBody) 
                                yTemp=yBodyMarker(m,iBody)
                                zTemp=zBodyMarker(m,iBody)
!                        
!                                                RY                
                                m11= cos(pp)
                                m12=0.0
                                m13= sin(pp)
                                m21= 0.0
                                m22= 1.0 
                                m23= 0.0
                                m31=-sin(pp)
                                m32= 0.0
                                m33= cos(pp)
                                xBodyMarker(m,iBody)=  m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)=  m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)=  m31*xTemp + m32*yTemp + m33*zTemp

                                xTemp=xBodyMarker(m,iBody)  
                                yTemp=yBodyMarker(m,iBody)  
                                zTemp=zBodyMarker(m,iBody)  

!                                        RX
                                m11= 1.0
                                m12= 0.0
                                m13= 0.0
                                m21= 0.0
                                m22= cos(ap) 
                                m23=-sin(ap)
                                m31= 0.0
                                m32= sin(ap)
                                m33= cos(ap)
                                xBodyMarker(m,iBody)= m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= m31*xTemp + m32*yTemp + m33*zTemp


                                xTemp=xBodyMarker(m,iBody) 
                                yTemp=yBodyMarker(m,iBody) 
                                zTemp=zBodyMarker(m,iBody)  

!                                        RZ
                                m11= cos(tp)
                                m12=-sin(tp)
                                m13= 0.0
                                m21= sin(tp)
                                m22= cos(tp)
                                m23= 0.0
                                m31= 0.0
                                m32= 0.0
                                m33= 1.0
                                xBodyMarker(m,iBody)= m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= m31*xTemp + m32*yTemp + m33*zTemp

                ENDDO
        ENDDO


        END SUBROUTINE rotate_body_origin
!------------------------------------------------------------------------------
   SUBROUTINE rotate_bodies_origin(iBody,ap,pp,tp)

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USe usr_module      

    IMPLICIT NONE


!...Loop variables
    INTEGER           :: i,j,k,iBody

!...Local variables
    INTEGER           :: m

    REAL(KIND=CGREAL) :: ap,pp,tp, xTemp, yTemp, zTemp
        REAL(KIND=CGREAL) :: m11,m12,m13,m21,m22,m23,m31,m32,m33
!------------------------------------------------ 



                DO m=0,nPtsBodyMarker(iBody)

                                xTemp=xBodyMarker(m,iBody) 
                                yTemp=yBodyMarker(m,iBody)
                                zTemp=zBodyMarker(m,iBody)
!                        
!                                                RY                
                                m11= cos(pp)
                                m12=0.0
                                m13= sin(pp)
                                m21= 0.0
                                m22= 1.0 
                                m23= 0.0
                                m31=-sin(pp)
                                m32= 0.0
                                m33= cos(pp)
                                xBodyMarker(m,iBody)=  m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)=  m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)=  m31*xTemp + m32*yTemp + m33*zTemp

                                xTemp=xBodyMarker(m,iBody)  
                                yTemp=yBodyMarker(m,iBody)  
                                zTemp=zBodyMarker(m,iBody) 
                                
!                                        RX
                                m11= 1.0
                                m12= 0.0
                                m13= 0.0
                                m21= 0.0
                                m22= cos(ap) 
                                m23=-sin(ap)
                                m31= 0.0
                                m32= sin(ap)
                                m33= cos(ap)
                                xBodyMarker(m,iBody)= m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= m31*xTemp + m32*yTemp + m33*zTemp


                                xTemp=xBodyMarker(m,iBody) 
                                yTemp=yBodyMarker(m,iBody) 
                                zTemp=zBodyMarker(m,iBody)  
                                 

!                                        RZ
                                m11= cos(tp)
                                m12=-sin(tp)
                                m13= 0.0
                                m21= sin(tp)
                                m22= cos(tp)
                                m23= 0.0
                                m31= 0.0
                                m32= 0.0
                                m33= 1.0
                                xBodyMarker(m,iBody)= m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= m31*xTemp + m32*yTemp + m33*zTemp

                ENDDO


        END SUBROUTINE rotate_bodies_origin
!------------------------------------------------------------------------------
   SUBROUTINE rotate_wing_strokeplane(iBody,ap)

    USE global_parameters
    USE flow_parameters
    USE grid_arrays
    USE boundary_arrays
    USe usr_module      

    IMPLICIT NONE


!...Loop variables
    INTEGER           :: i,j,k,iBody

!...Local variables
    INTEGER           :: m

    REAL(KIND=CGREAL) :: ap,pp,tp, xTemp, yTemp, zTemp
        REAL(KIND=CGREAL) :: m11,m12,m13,m21,m22,m23,m31,m32,m33
!------------------------------------------------ 

                
                DO m=0,nPtsBodyMarker(iBody)


                                xTemp=xBodyMarker(m,iBody) - xPivot(iBody)
                                yTemp=yBodyMarker(m,iBody) - yPivot(iBody)
                                zTemp=zBodyMarker(m,iBody) - zPivot(iBody)

                                
!                                        RY                
                                m11= cos(ap)
                                m12=0.0
                                m13= sin(ap)
                                m21= 0.0
                                m22= 1.0 
                                m23= 0.0
                                m31=-sin(ap)
                                m32= 0.0
                                m33= cos(ap)
                                xBodyMarker(m,iBody)= xPivot(iBody) + m11*xTemp + m12*yTemp + m13*zTemp
                                yBodyMarker(m,iBody)= yPivot(iBody) + m21*xTemp + m22*yTemp + m23*zTemp
                                zBodyMarker(m,iBody)= zPivot(iBody) + m31*xTemp + m32*yTemp + m33*zTemp


                ENDDO


        END SUBROUTINE rotate_wing_strokeplane