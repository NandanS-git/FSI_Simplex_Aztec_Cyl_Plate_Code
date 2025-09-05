c
c
c4400
c     NON-liner 3D EXPlicit incremental analysis 
      subroutine non_3D_exp_Tian(wk,pload, disp, fmag,
     &                        dispt , 
     &                   mass,vel,acc,uup,vvp,aap,
     &                   idbc,npijkm,maxnode,maxelem,
     &                   xyz0,maxxyz,
     &                   iglobal, ippp,
     &                   prop, nmprop,nelt)
c
          implicit real*8 (a-h,o-z)
          include 'commons.std'
!
         !--------------------------- F.-B. Tian
         include "mpif.h"
         INTEGER ::  IERR,IPES,ierror,npes,nrank,proc_m
         integer ::  istatus(MPI_STATUS_SIZE)
         integer ::  icvg
         !---------------------------
!
         parameter( ireadmax=101, iconelem=ireadmax*10)
         parameter( isize_t=300,maxforce=45000)
	   integer nmap [allocatable] (:)
	   real*8  xyz_s [allocatable] (:)
	   real*8  xyz_f [allocatable] (:),contact_f [allocatable] (:)
	   real*8  xyz_f_temp [allocatable] (:)
         real*8  A0 [allocatable] (:),r0 [allocatable] (:)
c
         integer nmprop(maxelem)
         integer npijkm(maxelem,21),idbc(maxnode,3),nelt(maxelem)
         integer inod(ireadmax,2),mnod(iconelem)
c
         real*8 tforce1(maxforce,2)
         real*8 velout(ireadmax)
         real*8 mass(maxmass),wk(neq)
     &          ,pload(neq ),pload_tmp(neq),vel(neq),acc(neq)
     &          ,uup(neq ),vvp(neq),aap(neq)
         real*8 xyz0(maxxyz), prop(ippp,10)
         real*8 xyzt(maxxyz)
         real*8 disp(neq  )
         real*8 fmag(neq  )
         real*8 grav(maxxyz)
         real*8 dispt(neq)
         real*8 dispfult(maxnode,3)
         real*8 disptm(neq),disptp(neq)

!=================for vel calculation
	   real*8 dispt_1(neq),dispt_0(neq),dispt2(neq),dispt1(neq)
!=========F.-B. Tian
         real*8 dispti(neq),dispfulti(maxnode,3),disptmi(neq)
	   real*8 xyzti(maxxyz)
!===================
c
         real*8 dload(neq),floadt(3*maxnode)
	   real*8  tempy,tempd,delta

         maxdim=maxnode
         maxdof=3*maxdim
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
          write(ilog,*)'@@  non_3D_exp ver270  November 2007 '
c
c        algorithm parameters
*          write(*,*) maxstiff,maxnode,neq,' ms'
*          stop
         kref=2
c
c
c
c        Get things ready for time integration loop
!         write(*,*)'TYPE:  time inc  |  # of incs  |  print count |',
!     &                                        ' snap count '
!         call zzwrt('  -->  ')
!         read(ikbd,*) deltat,npt,iprcnt,isnap
         write(*,*)'TYPE:  time inc  |  # of incs  |  print count |',
     &                       ' snap count | is_res | irestart | isub'
         call zzwrt('  -->  ')
         read(ikbd,*) deltat,npt,iprcnt,isnap, is_res,irestart,isub ! F.-B. Tian
!-------------------dt,    Nstep, nout, nscreen, res, ires===============

	if(is_res.eq.1)then
	 call nond_3D_exp_restart_read(time,itime0,tf1,tf1s,k1old, 
     & maxnode, maxxyz, xyzt,dispt,disptm, dispfult, vel, acc)

      dispt2=dispt
      dispt_0=dispt
      dispt_1=dispt
!      call restart_read
!xyzt(),gsize,itime0-->itime, mass,dispt,vel,acc,disptm,time,k1old,tf1s,tf1
	else
           xn=0.0
           yn=0.0
           zn=0.0
           do i=1,nnp
              xyzt(i)=xyz0(i)
              xyzt(maxnode+i)=xyz0(maxnode+i)
              xyzt(maxnode*2+i)=xyz0(maxnode*2+i)
              xn=xn+(xyzt(          i)-xyzt(          1))**2
              yn=yn+(xyzt(maxnode  +i)-xyzt(maxnode  +1))**2
              zn=zn+(xyzt(maxnode*2+i)-xyzt(maxnode*2+1))**2
           enddo
           gsize=( (xn+yn+zn)/neq )**0.5
           write(ilog,*)'@@ gsize: ',gsize
	    time = 0.0
	    itime0=1
	endif
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXX
         dt=deltat
!==========================================================================
! Communicate with the flow solver

         irankf = 0     ! the processor from the flow side

         call MPI_SEND(deltat, 1, MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(is_res, 1, MPI_INTEGER,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(irestart, 1, MPI_INTEGER,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(npt, 1, MPI_INTEGER,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

! 
      open(unit=1,file=fdn//'nmap.dat')
	read(1,*)nshare
	allocate(nmap(nshare))
	allocate(xyz_s(3*nshare))
	allocate(xyz_f(3*nshare))
	allocate(contact_f(nshare))
	allocate(xyz_f_temp(3*nshare))
	allocate(A0(nshare))
	allocate(r0(3*nshare))
	xyz_f = 0.0
	do i=1,nshare
      read(1,*)j,nmap(i),A0(i),r0(i)
	xyz_s(i)=xyzt(nmap(i))
	xyz_s(nshare+i)=xyzt(maxnode+nmap(i))
	xyz_s(2*nshare+i)=xyzt(2*maxnode+nmap(i))
	enddo
	close(1)
!
         !send the initial share coordinates
         call MPI_SEND(nshare, 1, MPI_INTEGER,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)  
          call MPI_SEND(xyz_s(1), nshare, MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(xyz_s(nshare+1  ), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(xyz_s(nshare*2+1), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)
!==========================================================================

         if (isnap .eq. 0) isnap=10000
ccccc
         write(ilog,'(1x,g13.6,1x,3(i8,1x),a)') deltat,npt,iprcnt,isnap,
     &                                 ' ::dt # pr# sn#'
c
         nsnapmax=npt
         write(*,*)' '
         write(*,*)'CHOOSE nodal output:'
         nout=0
27       continue
         nout=nout+1
         write(*,*)'TYPE:  node# |  DoF  | rate     <0 0 0 to end>'
         call zzwrt('  -->  ')
         read(ikbd,*) inode,idof,irate
         write(ilog,*) inode,idof,irate,' ::node  dof '
         if (inode .ne. 0) then
             inod(nout,1)=idbc(inode,idof)
             inod(nout,2)=irate
             write(ilog,*) '@@ eqn # ',inod(nout,1)
             goto 27
         endif
         nout=nout-1
         write(*,'(a)')' @@ '
c
c           form lumped mass
            ilump=1
*           write(*,*) maxstiff,maxnode,neq,' ms'
            write(ilog,*)'@@ FORMing lumped mass matrix '
!            call zztimer(ilog,'--> FORMmass')
            call formmass_Tian(mass(1), npijkm,
     &                      xyz0(1),xyz0(maxnode+1),xyz0(maxnode*2+1),
     &                      idbc, maxnode,maxelem,iglobal,
     &                      wk(1),
     &                      prop,nmprop,ippp)
            z1=0.0
            do i=1,neq
               z1=z1+mass(i)
            enddo
            write(iout,*)'Total Mass: ',z1/3
*              write(iout,86) (mass(j),j=1,neq)
!            call zztimer(ilog,'<-- FORMmass')
!            call zzflush(ilog)
c
            if (igravity_on .eq. 1) then
                call body_force_grav( iglobal,
     &                   npijkm,idbc,maxnode,maxelem,
     &                   xyz0(1),xyz0(maxnode+1),xyz0(maxnode*2+1),
     &                   prop,nmprop,ippp,
     &                   wk(1)
     &                          )
                z1=0.0
                do i=1,neq
                   grav(i)=wk(i)
                   z1=z1+grav(i)
                enddo
                write(iout,*)'Total gravity force: ',z1
*                write(iout,86) (grav(j),j=1,neq)
            else
                do i=1,neq
                   grav(i)=0.0  
                enddo
            endif
*           stop
c
c
         rewind(ilod)
         do i=1,neq
            read(ilod) fmag(i)
         enddo
         write(*   ,*) '@@ Reloaded  {P}   OK'
         write(ilog,*) '@@ Reloaded  {P}   OK'
c
c        INPUT load history from a file and interpolate 
         call getload_hist(tforce1,maxforce,npt,deltat)
         write(*,*)'                    {P}  | {Grav} |     |     '
         write(*,*)'TYPE force scales:   P1  |  P2    |  P3 | P4  '
         call zzwrt('  -->  ')
         read(ikbd,*) scale_p1,scale_p2,scale_p3,scale_p4
         write(ilog,83) scale_p1,scale_p2,scale_p3,scale_p4,' ::Psc 123'
c
c        INITIALize INCREMENTAL LOOP
         write(*    ,*)'@@  Beginning increment analysis   '
         write(ilog ,*)'@@  Beginning increment analysis   '
c
c        Initialize  times, disp
	if(is_res.eq.1)then


	else
	     write(*  ,*) '@@ INITIAL disps set to zero'
           do i= 1, neq  
              dispt(i)=0.0
              vel(i)=0.0
              acc(i)=-dmm*vel(i)
              disptm(i) = dispt(i)-dt*vel(i)+0.5*dt*dt*acc(i)
           enddo
*          do i= 1, nnp  
*             do j= 1,3  
*                dispfult(i,j)=0.0
*             enddo
*          enddo
              call update_geom_3D( dispt, dispfult,maxdim, idbc,maxnode,
     &                      xyz0(1),xyz0(maxnode+1),xyz0(maxnode*2+1),
     &                      xyzt(1),xyzt(maxnode+1),xyzt(maxnode*2+1))
	endif
c
           do 71 n=1,nout
              iprnode=inod(n,1)
              write(ilog,*)'@@ iprnode ',n,iprnode
              if (iprnode .eq. 0) then
                  velout(n) = 0.0
                  goto 71
              endif
              if (inod(n,2) .eq. 0) then
                  velout(n)=dispt(iprnode)
              endif
 71        continue
           rewind(idyn)

	if(is_res.eq.1)then
	istart0=itime0+1
	iend0=itime0+npt-1
	else
!           itime=0
!           time=0

           k1old=1
           tf1s=tforce1(1,2)*scale_p1
           tf1=tforce1(1,2)
           write(idyn,182) time,tf1,(velout(n), n=1,nout ),tf1
c
           rewind(isnp)
           write(isnp) time, neq, nsnapmax 
 !          do i= 1, neq  
 !             write(isnp) dispt(i)
 !          enddo
c
	   istart0=2
	   iend0=npt
	endif

         kount = 0
         ksnap=1
         ksnap=0
         inc=1
         inc=iprcnt
         icarriage=0

         call zzwrt(' @@ ')
c
c
c        BIG TIME LOOP
!============================
         ramp=2.0
	   kvelc=0
         do 200 itime= istart0,iend0
            kount = kount + 1
            ksnap = ksnap + 1
            dt=deltat
!            time = real(itime-1)*deltat
	      dt0=deltat/isub
	      ksub=0

2013        continue
            ksub=ksub+1
         	  time = real(itime-2)*deltat+dt0*ksub
	      pt1=1.0/(2.0*dt0)
	      pt2=1.0/dt0**2
!            call zzcount_2(itime,inc,icarriage)
c
c           set load increment
c           Fmag says where the load is applied
c           Done this way in case distributed load applied
            call load_interp(tforce1,maxforce,k1old,time,tf1)
            do i= 1, neq  
               pload(i) =  tf1*(fmag(i)*scale_p1 + grav(i)*scale_p2) 
               pload_tmp(i) = pload(i)
            enddo 
!============================
!      save the previous results
!!      xyzti=xyzt
!!	dispfulti=dispfult
!!	disptmi=disptm
!!	dispti=dispt

 130        continue
      xyzti=xyzt
	dispfulti=dispfult
	disptmi=disptm
	dispti=dispt
c------------------------------------------------------
c Communicate with the flow solver to receive the load
c for each node.  --F.-B. Tian

        if(ksub .eq. isub) then

         xyz_f_temp = xyz_f  ! dai
         xyz_f = 0.0

         call MPI_SEND(itime-1, 1, MPI_INTEGER, irankf, 1,  
     &                 MPI_COMM_WORLD,istatus,ierr)

         call MPI_RECV(xyz_f(1), nshare, MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_RECV(xyz_f(nshare+1  ), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_RECV(xyz_f(nshare*2+1), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)


         resMax_FSIp = 0.0d0
         do i=1,nshare*3
         resP = xyz_f_temp(i)-xyz_f(i)
         xyz_f(i) = xyz_f(i)+ resP*relax_FSIp
         resMax_FSIp  = max(resMax_FSIp,   abs(resP))
         enddo
         call MPI_SEND(resMax_fsip, 1, MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         endif
!=============================
        !reassign the distributed force to nodal load
       sc       = 1.0d0 - exp(-ramp*time) ! load ramp factor
!!     do i=1,nshare
!!     ii=nmap(i)
!!     pload(ii)=pload_tmp(ii)+xyz_f(i)*sc
!!	 pload(maxnode+ii)=pload_tmp(maxnode+ii)+xyz_f(nshare+i)*sc
!!	 pload(maxnode*2+ii)=pload_tmp(maxnode*2+ii)+xyz_f(nshare*2+i)*sc
!!	 enddo
      !contact force
       do i=1,nshare
       ii=nmap(i)
	 tempy=xyzti(2*maxnode+ii)
       tempd=2.0*(0.0-tempy)
	if(tempd.ge.0.1)then
       delta=0.0
       contact_f(i)=0.0
	 goto 603 
	else
       delta=abs(tempd-0.1)
	endif
!	if(r0(i).eq.0.0)then
!      contact_f(i)=0.0
!	else
	contact_f(i)= 0.0 !-1.33*prop(1,1)/(1-0.16)*sqrt(abs(r0(i))+1.0d-6)*
    ! &                                              delta**1.5*A0(i)
!	endif
 603  continue
	enddo

       do i=1,nshare
       ii=nmap(i)
       ij=idbc(ii,1)       
       pload(ij)=pload_tmp(ij)+xyz_f(i)*sc
       ij=idbc(ii,2)  
	 pload(ij)=pload_tmp(ij)+xyz_f(nshare+i)*sc
	 ij=idbc(ii,3) 
	 pload(ij)=pload_tmp(ij)+xyz_f(nshare*2+i)*sc+contact_f(i)
	 enddo
!============================

c
c             forces from body stresses
!              call body_stress_3D( dispfulti, iglobal,
!     &                    npijkm,idbc,maxnode,maxelem,
!     &                    xyz0(1),xyz0(maxnode+1),xyz0(maxnode*2+1),
*    &                    xyzt(1),xyzt(maxnode+1),xyzt(maxnode*2+1),
!     &                    prop,nmprop,ippp,
!     &                    floadt,iter,maxdim,maxdof
!     &                           )
               call body_stress_rub_tian(
     &                   dispfulti,
     &                   iglobal,
     &                   npijkm,idbc,maxnode,maxelem,
     &                   xyz0(1),xyz0(maxnode+1),xyz0(maxnode*2+1),
     &                   prop,nmprop,ippp,
     &                   floadt,maxdim,maxdof
     &                )
c
              do i= 1, neq  
                 aterm =  (pt2)*(2*dispti(i)-disptmi(i))
                 vterm =  (pt1)*disptmi(i)
                 dload(i) = pload(i) - floadt(i) 
     &                      + mass(i)*aterm + dmm*mass(i)*vterm 
                 coeff = pt2 + 1.0*dmm*pt1
                 disptp(i) = dload(i)/( coeff*mass(i))
! Fangbao commanded lines by "!" to optimize the code 
!              enddo 
*             do i= 1, neq  
*                write(iout,86) pload(i),floadt(i),coeff   
*             enddo 
c
!              do i= 1, neq  
!                 vel(i)=(disptp(i)-           disptmi(i))*pt1
!                 acc(i)=(disptp(i)-2*dispti(i)+disptmi(i))*pt2
!              enddo 
c
c             interchange time subscripts and update
!              do i= 1, neq  
              enddo 
             call update_geom_3D(disptp, dispfulti,maxdim, idbc,maxnode,
     &                     xyz0(1),xyz0(maxnode+1),xyz0(maxnode*2+1),
     &                     xyzti(1),xyzti(maxnode+1),xyzti(maxnode*2+1))
	
	do i=1,nshare
       ii=nmap(i)
	 ij=idbc(ii,3)
	 tempy=xyzti(2*maxnode+ii)
       if(tempy.gt. (-0.05))then
	  xyzti(2*maxnode+ii)=-0.05
        disptp(ij)=xyzti(2*maxnode+ii)-xyz0(2*maxnode+ii)
        disptmi(ij) = dispti(ij)
        dispti(ij)  = disptp(ij)
	 endif
	enddo
!////////////////////////////////////////////////////////
c-----------------------------------------------------
c Communicate with the flow solver and send the velocity and displacement
c --F.-B. Tian
        dispt1=disptp
         if( ksub.eq.isub) then
!================
      acc=(disptp-2*dispti+disptmi)*pt2

!      do i=1,neq
!	acc(i)=(disptp(i)-2*dispti(i)+disptmi(i))*pt2
	if(kvelc.lt.5)then
!                 vel(i)=(disptp(i)-           disptmi(i))*pt1
      vel=(disptp-disptmi)*pt1
	else
!
!	vel(i)=11.0*dispt1(i)-18.0*dispt2(i)+9.0*dispt_0(i)-2.0*dispt_1(i)
!	vel(i)=vel(i)/(6.0*deltat) !*pt1/6.0
	vel=(11.0*dispt1-18.0*dispt2+9.0*dispt_0-2.0*dispt_1)/(6.0*deltat)
!	vel(i)=vel(i)/(6.0*deltat) !*pt1/6.0
	endif
!	enddo
!-===============
         print*, 'Nonstad sending ... '             
         ! send the node position
	do i=1,nshare
	xyz_s(i)=xyzti(nmap(i))
	xyz_s(nshare+i)=xyzti(maxnode+nmap(i))
	xyz_s(2*nshare+i)=xyzti(2*maxnode+nmap(i))
	enddo
         
         call MPI_SEND(xyz_s(1), nshare, MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(xyz_s(nshare+1  ), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(xyz_s(nshare*2+1), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)
         endif

!          xyz_v = 0.0           ! initialize the array
         ! reassign the velcoity
	do i=1,nshare
       ii=nmap(i)
       ij=idbc(ii,1)  
	 xyz_s(i)=vel(ij)
	 ij=idbc(ii,2)
	 xyz_s(nshare+i)=vel(ij)
	 ij=idbc(ii,3)
	 xyz_s(2*nshare+i)=vel(ij)
	enddo

         ! send the velcocity
         icvg = 1
         if( ksub.eq.isub) then
         call MPI_SEND(xyz_s(1), nshare, MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(xyz_s(nshare+1  ), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         call MPI_SEND(xyz_s(nshare*2+1), nshare, 
     &        MPI_DOUBLE_PRECISION,
     &        irankf, 1, MPI_COMM_WORLD,istatus,ierr)

         !write(*,666) 'xvel in solv: ',xyz_v(1:10)
         !write(*,666) 'yvel in solv: ',xyz_v(maxnode+1: maxnode+10)
         !write(*,666) 'zvel in solv: ',xyz_v(maxnode*2+1:maxnode*2+10)

         ! Receive signal from the flow solver about the FSI convergence.
         call MPI_RECV(icvg, 1, MPI_INTEGER, irankf, 1,
     &                 MPI_COMM_WORLD,istatus,ierr)

         endif

         ! If not converged, go to back to load update
         if(icvg .eq. 0) then
            goto 130
         else
            write(*,*) 'NONSTAD: FSI iteration done.'
         endif
!////////////////////////////////////////////////////////	
 
      disptmi = dispti
      dispti  = disptp
                       
      xyzt=xyzti
	dispfult=dispfulti
	disptm=disptmi
	dispt=dispti

	if(ksub.lt.isub)go to 2013
      kvelc=kvelc+1
      dispt_1=dispt_0
	dispt_0=dispt2
	dispt2=disptp
c
c
c           Print out results of interest for this time loop
            if (iprcnt .eq. kount) then
                kount = 0
                nout1=nout-1
                do 172 n=1,nout
                   iprnode=inod(n,1)
                   irate  =inod(n,2)
                   if (iprnode .eq. 0) then
                       velout(n) = 0.0
                       goto 172
                   endif
                   if (inod(n,2) .eq. 0) then
                       velout(n)=dispt(iprnode)
                   elseif (inod(n,2) .eq. 1) then
                       velout(n)=vel(iprnode)
                   elseif (inod(n,2) .eq. 2) then
                       velout(n)=acc(iprnode)
                   endif
 172            continue
                tf1s=tf1*scale_p1
                write(idyn,182) time,tf1s,(velout(n), n=1,nout ),tf1
	         write(*,*)'Itime=',itime
               call write_coordHEX20(xyzt,                ! Fangbao Tian
     &                     npijkm,maxnode,maxelem,maxxyz,itime-1)!

             endif
             if (isnap .eq. ksnap) then
                 write(isnp) time, neq, nsnapmax 
!                 do i= 1, neq  
!                    write(isnp) dispt(i)
!                 enddo
                 ksnap=0
             endif
c
!  Fang-Bao Tian
! Writing the restart file
       if(mod(itime-1,irestart) .eq. 0) then
	 call nond_3D_exp_restart_write(time,itime,tf1,tf1s,k1old,
     &  maxnode, maxxyz, xyzt,dispt,disptm, dispfult, vel,acc)
       endif
       ij1=idbc(18,1)
       ij2=idbc(4061,1)
       ij3=idbc(13,1)
      if(itime.eq.2)then
	open(unit=11,file=fdn//'deflection.dat')
	write(11,*)"variables=t x1 y1 z1 x2 y2 z2 x3 y3 z3"
	write(11,*)time,xyzt(1312),xyzt(maxnode+1312),xyzt(2*maxnode+1312)
     &               ,xyzt(1388),xyzt(maxnode+1388),xyzt(2*maxnode+1388)
     &               ,xyzt(1445),xyzt(maxnode+1445),xyzt(2*maxnode+1445)
      close(11)
!      open(unit=11,file=fdn//'vel_deflection.dat')
!	write(11,*)"variables=t v1 v2 v3"
!	write(11,*)time, vel(ij1),vel(ij2),vel(ij3)
!      close(11)
	else
	open(unit=11,file=fdn//'deflection.dat',position='append')
	write(11,*)time,xyzt(1312),xyzt(maxnode+1312),xyzt(2*maxnode+1312)
     &               ,xyzt(1388),xyzt(maxnode+1388),xyzt(2*maxnode+1388)
     &               ,xyzt(1445),xyzt(maxnode+1445),xyzt(2*maxnode+1445)
      close(11)
!      open(unit=11,file=fdn//'vel_deflection.dat',position='append')
!	write(11,*)time, vel(ij1),vel(ij2),vel(ij3)
!      close(11)
	endif
 200  continue
 210  continue
         write(*,'(a)')' @@'
c     END BIG TIME LOOP
c
 81          format(1x,a,1x,90(1x,g12.6))
 82          format(1x,90(1x,g12.6))
 83        format(1x,4(1x,g12.6),1x,a)
 84        format(1x,a,1x,2(1x,g12.6),1x,2(i5,1x))
 85          format(1x,90(1x,g12.6))
 86          format(1x, 6(1x,g12.6))
 182       format(1x,20(g12.6,1x),/,20(g12.6,1x),/,20(g12.6,1x))
 183       format(1x,i5,4x,3(g12.6,1x))
c
      return
      end

      subroutine body_stress_rub_tian(
     &                   dispful,
     &                   iglobal,
     &                   npijkm,idbc,maxnode,maxelem,
     &                   xord0,yord0,zord0,
     &                   prop,nmprop,ippp,
     &                   gforce,maxdim,maxdof
     &                )
c
          implicit real*8 (a-h,o-z)
             include 'commons.std'
c
         integer npijkm(maxelem,21)
         integer idbc(maxnode,3)
         real*8  xord0(nnp), yord0(nnp), zord0(nnp)
!         real*8  dispful(900,3)
c
         real*8 prop(ippp,10),dd(6,6)
         integer nmprop(nel)
c
         real*8  stress(6,27), force20(3,20)
!         real*8  gforce(3000)
         real*8  dispful(maxdim,3)
         real*8  gforce(maxdof)
         real*8  uvw(3,20),xyz(3,20)
cccccccccccccccccc plastic  / rubber
         real*8  stresst(maxelem,6,27)
ccccccccccccccc


      call update_stress_rub_tian( 
     &                   stresst,
     &                   dispful, 
     &                   npijkm,idbc,maxnode,maxelem,
     &                   xord0,yord0,zord0,
     &                   prop,nmprop,ippp,maxdim)
ctag1
c
*        write(ilog,*)'@@ << in body_stress_rub >>'
c
         do i=1,neq
            gforce(i)=0.0
         enddo
c
*        rewind(igeo)
c
c          For each element, calculate the strain, stress at centroid
           do 50 n=1,nel
              mat=nmprop(n)
              neltype=npijkm(n,1)
c
c                 plate
                  e0=prop(mat,1)
                  g0=prop(mat,2)
                  t0=prop(mat,3)
                  r0=prop(mat,4)
                 pl0=prop(mat,5)
*               call dmat(e0,g0,dd)
c
c
*             write(iout,*)' [D] ',i
*             do ii=1,6
*                write(iout,82) (dd(ii,jj), jj=1,6)
*             enddo
c
              if (neltype .eq. 5) then
c                 tetra
c
              elseif (neltype .eq. 9) then
c                 hex8
c
              elseif (neltype .eq. 21) then
c                 hex20
                  kmax=neltype-1
                  do k=1,kmax
                     node=npijkm(n,1+k)
                     xyz(1,k)=xord0(node)
                     xyz(2,k)=yord0(node)
                     xyz(3,k)=zord0(node)
c
                      uvw(1,k)=dispful(node,1)
                      uvw(2,k)=dispful(node,2)
                      uvw(3,k)=dispful(node,3)
*                    duvw(1,k)=du  ful(node,1)
*                    duvw(2,k)=du  ful(node,2)
*                    duvw(3,k)=du  ful(node,3)
                  enddo
c
                  do i=1,6
                     do k=1,27
                        stress(i,k)=stresst(n,i,k)
                     enddo
                  enddo
c
               if (n .eq. 24) then
                  write(iout,*) '@@ stress elem ',n
                  do k=1,27  
                     write(iout,82) (stresst(n,i,k), i=1,6)
                  enddo
               endif
                  ired_int=3
                  ired_int=ri3
                  call fstress_rub_HEX20(neltype,ired_int, 
     &                            xyz,uvw,
     &                              stress,
     &                              force20)
*                 write(iout,*) '@@ force elem ',n
*                 do ii=1,20
*                    write(iout,82) (force20(jj,ii), jj=1,3)
*                 enddo
                  call assembFOR_HEX(gforce,force20,idbc,maxnode
     &                          ,npijkm,maxelem,n)
c
              endif
 50        continue
c          end of loop over elements
*             write(iout,*)'@@ gFORCE: '
*             write(iout,86) (gforce(k),k=1,neq)
c
 82        format(1x,40(g12.6,1x))
 83        format(1x,6(g12.6,1x))
 86        format(1x,6(g12.6,1x))
c
 999  continue
      return
      end

      subroutine update_stress_rub_tian( 
     &                   stresst_ip,
     &                   dispful, 
     &                   npijkm,idbc,maxnode,maxelem,
     &                   xord0,yord0,zord0,
     &                   prop,nmprop,ippp,maxdim)
c
          implicit real*8 (a-h,o-z)
             include 'commons.std'
c
         integer npijkm(maxelem,21)
         integer idbc(maxnode,3)
         real*8  xord0(nnp), yord0(nnp), zord0(nnp)
         real*8  dispful(maxdim,3)
c
         real*8 prop(ippp,10),dd(6,6)
         integer nmprop(nel)
c
         real*8 uvw(3,20),xyz(3,20)
         real*8 stresst_ip(maxelem,6,27)
         real*8 straint_ip(maxelem,6,27),stressc_ip(maxelem,6,27)
ccccccccccccccc
c
         real*8 uu(60),ee(6),ud(9),ss(6)
         real*8 skk(3,3),def(3,3),scc(3,3),cc(3,3)
         real*8 BE(6,60),Bd(9,60)
         real*8 xg(4,4),wgt(4,4)
         real*8 force(3,20),ff(60)
	nall=-1
      iextra=0
ccccccccccccccc
c
c        gauss-legendre sampling points
         data xg/ 0.0d0, 0.0d0, 0.0d0, 0.0d0,
     &       -.5773502691896d0, 
     &        .5773502691896d0, 0.0d0, 0.0d0, -.7745966692415d0, 0.0d0,
     &        .7745966692415d0,0.0d0, -.8611363115941d0,
     &       -.3399810435849d0,  .3399810435849d0,  .8611363115941d0 /
c        gauss-legendre weights
         data wgt/ 2.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 1.0d0,
     &        0.0d0, 0.0d0, .5555555555556d0, .8888888888889d0,
     &      .5555555555556d0, 0.0d0, .3478548451375d0, .6521451548625d0,
     &      .6521451548625d0, .3478548451375d0 /
c
c
*          write(ilog,*)'@@ << in update_stress_rub >>'
c
c          For each element, calculate the strain, stress at centroid
           if (nall .lt. 0) then
               nel1=1
               nel2=nel
           else
               nel1=nall
               nel2=nall
           endif
*          do 50 n=1,nel
           do 50 n=nel1,nel2
              mat=nmprop(n)
              neltype=npijkm(n,1)
c
c                 plate
                  e0=prop(mat,1)
                  g0=prop(mat,2)
                  t0=prop(mat,3)
                  r0=prop(mat,4)
                 pl0=prop(mat,5)
c
c
              if (neltype .eq. 5) then
c                 tetra
c
              elseif (neltype .eq. 9) then
c                 hex8
c
              elseif (neltype .eq. 21) then
c                 hex20
                  kmax=neltype-1
                  do k=1,kmax
                     node=npijkm(n,1+k)
                     xyz(1,k)=xord0(node)
                     xyz(2,k)=yord0(node)
                     xyz(3,k)=zord0(node)
c
                      uvw(1,k)=dispful(node,1)
                      uvw(2,k)=dispful(node,2)
                      uvw(3,k)=dispful(node,3)
*                    duvw(1,k)=du  ful(node,1)
*                    duvw(2,k)=du  ful(node,2)
*                    duvw(3,k)=du  ful(node,3)
*                 if (node .eq. 177 .OR. node .eq. 144) then
*                    write(iout,* ) ' u 177 ',node         
*                    write(iout,183) node, (dispful(node,m), m=1,3)
*                 endif
                  enddo
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c                 update at each integration point
c
                  nn=0
                  do i=1,kmax
                     do j=1,3
                        nn=nn+1
                        uu(nn)=uvw(j,i)
                     enddo
                  enddo
                  if (n .eq. 24) then
                     write(iout,* ) ' uu '         
                     write(iout,182) (uu(k), k=1,60)
                     do i=1,3
                        write(iout,182) (uvw(i,k), k=1,20)
                     enddo
                  endif
c
                  do i=1,kmax*3
                     ff(i) = 0.0 
                  enddo
                  ired_int=3
                  ired_int=ri3
                  nint=ired_int
                  ip_n=0
                        do 80 lz=1,nint
                     do 80 ly=1,nint
                  do 80 lx=1,nint
                     ip_n=ip_n+1
                           ri=xg(lx,nint)
                           si=xg(ly,nint)
                           ti=xg(lz,nint)
c
c                    deriv oper and jacobian
                     call BEmat20(neltype,xyz,uvw,ri,si,ti,BE,Bd,det)
c                    displacement gradient
                     do i=1,9
                        sum=0.0
                        do k=1,kmax*3
                           sum=sum+Bd(i,k)*uu(k)
                        enddo
                        ud(i)=sum
                     enddo
                    iconstit=1
                     call rub_mat(ud,e0,g0,ss,dd,iconstit)
*                    if (ip_n  .eq. 27) then
*                        write(iout,*) ' [D] ',n,lx,ly,lz
*                        do i=1,6
*                           write(iout,82) (dd(i,j), j=1,6)
*                        enddo
*                     write(iout,* ) ' ud ss '         
*                     write(iout,82) (ud(k), k=1,9)
c*                    write(iout,82) (ee(k), k=1,6)
*                     write(iout,82) (ss(k), k=1,6)
*                     endif
c
*              iconstit=2
*                    if (iconstit .eq. 1) then
*                        call dmat(e0,g0,dd)
*                        call elast_lin(ud,dd,ss)
*                    elseif (iconstit .eq. 2) then
*                        a10=e0
*                        a01=g0
*                        call elast_rub(ud,e0,g0,ss)
*                    endif
*                    write(iout,* ) ' ES '         
*                    write(iout,82) (ud(k), k=1,9)
*                    write(iout,82) (ee(k), k=1,6)
*                    write(iout,82) (ss(k), k=1,6)
c
                     do i=1,6
                        stresst_ip(n,i,ip_n)=ss(i)
                     enddo
c
c             extra stuff
              if (iextra .eq. 1) then
c                 add contib to force
                  wt = wgt(lx,nint)*wgt(ly,nint)*wgt(lz,nint)*det
                  do 70 j=1,kmax*3
                     sum = 0.0
                     do k=1,6
                        sum = sum + ss(k)*BE(k,j)
                     enddo
                     ff(j) = ff(j) + sum*wt
 70               continue
c
c                 Lagrange strain
         ee(1)= ud(1) + ( ud(1)**2 + ud(4)**2 + ud(7)**2 )/2.0
         ee(2)= ud(5) + ( ud(2)**2 + ud(5)**2 + ud(8)**2 )/2.0
         ee(3)= ud(9) + ( ud(3)**2 + ud(6)**2 + ud(9)**2 )/2.0
         ee(4)= ud(2)+ud(4) + ud(1)*ud(2)+ud(4)*ud(5) 
     &                        + ud(7)*ud(8)
         ee(5)= ud(6)+ud(8) + ud(2)*ud(3)+ud(5)*ud(6) 
     &                        + ud(8)*ud(9)
         ee(6)= ud(3)+ud(7) + ud(1)*ud(3)+ud(4)*ud(6) 
     &                        + ud(7)*ud(9)
c
                     do i=1,6
                        straint_ip(n,i,ip_n)=ee(i)
                     enddo
c
c                     Cauchy stress
                      skk(1,1)=ss(1)
                      skk(2,2)=ss(2)
                      skk(3,3)=ss(3)
                      skk(1,2)=ss(4)
                      skk(1,3)=ss(6)      !
                      skk(2,3)=ss(5)      !
                      skk(2,1)=skk(1,2)
                      skk(3,1)=skk(1,3)
                      skk(3,2)=skk(2,3)
c
                      do j=1,3
                         def(1,j)=ud(0+j)
                         def(2,j)=ud(3+j)
                         def(3,j)=ud(6+j)
                      enddo
                         def(1,1)=def(1,1)+1.0
                         def(2,2)=def(2,2)+1.0
                         def(3,3)=def(3,3)+1.0
                zjj = def(1,1)*(def(2,2)*def(3,3)-def(3,2)*def(2,3))
     &               -def(1,2)*(def(2,1)*def(3,3)-def(3,1)*def(2,3))
     &               +def(1,3)*(def(2,1)*def(3,2)-def(3,1)*def(2,2))
c                     write(ilog,*)'@@ J: ', zjj
                      do i=1,3
                         do j=1,3
                            sum=0.0
                            do k=1,3
                               sum=sum + skk(i,k)*def(j,k)
                            enddo
                            cc(i,j)=sum
                         enddo
                      enddo
                      do i=1,3
                         do j=1,3
                            sum=0.0
                            do k=1,3
                               sum=sum + def(i,k)*cc(k,j)
                            enddo
*                           scc(i,j)=sum/det
                            scc(i,j)=sum/zjj
                         enddo
                       enddo
                         stressc_ip(n,1,ip_n)=scc(1,1)
                         stressc_ip(n,2,ip_n)=scc(2,2)
                         stressc_ip(n,3,ip_n)=scc(3,3)
                         stressc_ip(n,4,ip_n)=scc(1,2)
                         stressc_ip(n,6,ip_n)=scc(1,3)  !
                         stressc_ip(n,5,ip_n)=scc(2,3)  !
              endif
 80             continue
c               bottom loop over IP
                  nn=0
                  do j=1,kmax
                     do i=1,3
                        nn=nn+1
                        force(i,j)=ff(nn)
                     enddo
                  enddo
*                 write(iout,*)' force'
*                 do i=1,3
*                 write(iout,182)(force(i,j), j=1,10)
*                 enddo
c
              endif
c             bottom diff elems
 50        continue
c          end of loop over elements
*          write(iout,*) ' [D] ',lx,ly,lz
*          do i=1,6
*             write(iout,82) (dd(i,j), j=1,6)
*          enddo
c
 82        format(1x,40(g12.6,1x))
 83        format(1x,6(g12.6,1x))
 86        format(1x,6(g12.6,1x))
 866       format(1x,6(g12.6,1x),a)
 182       format(1x,90(g12.6,1x))
 183       format(1x,i5,1x,90(g12.6,1x))
c
 999  continue
      return
      end