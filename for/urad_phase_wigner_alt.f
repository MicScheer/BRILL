*CMZ :  4.01/05 15/04/2024  11.54.00  by  Michael Scheer
*CMZ :  4.01/04 28/12/2023  15.30.57  by  Michael Scheer
*CMZ :  4.01/02 12/05/2023  17.13.05  by  Michael Scheer
*CMZ :  4.01/00 21/02/2023  16.51.29  by  Michael Scheer
*-- Author : Michael Scheer
      subroutine urad_phase_wigner(mthreads)

      use omp_lib
      use uradphasemod
      use wignermod

      implicit none

      double complex :: cee
      double precision, dimension(:,:), allocatable :: arin,aiin,arout,aiout

      double precision :: zminf,yminf,zminw,yminw,dzw,dyw,dzf,dyf,
     &  zp,zzp,zw,zzm,yw,yp,yym,yyp

      integer :: ktime=1,kdebug=0,
     &  mthreads,ithey,ithez,iy,iz,ixy,kx,ky,nobs,jy,jz,ly,lzp,lzm,iepho,
     &  lym,lyp,nm,np,isn,khmin=100000,khmax=-1,k,ifound,luna

*KEEP,PHYCONparam,T=F77.
c-----------------------------------------------------------------------
c     phyconparam.cmn
c-----------------------------------------------------------------------

      complex*16, parameter :: zone1=(1.0d0,0.0d0), zi1=(0.0d0,1.0d0)

      complex*16, dimension(4,3), parameter ::
     &  vstokes=reshape([
     &  ( 0.0000000000000000d0,  0.0000000000000000d0),
     &  ( 0.0000000000000000d0,  0.0000000000000000d0),
     &  ( 0.0000000000000000d0,  0.0000000000000000d0),
     &  ( 0.0000000000000000d0,  0.0000000000000000d0),
     &  ( 0.0000000000000000d0,  0.0000000000000000d0),
     &  ( 0.0000000000000000d0, -0.70710678118654746d0),
     &  ( 0.0000000000000000d0, -0.70710678118654746d0),
     &  ( 0.70710678118654746d0, 0.0000000000000000d0),
     &  (-0.70710678118654746d0,-0.70710678118654746d0),
     &  ( 0.70710678118654746d0, 0.0000000000000000d0),
     &  (-0.70710678118654746d0, 0.0000000000000000d0),
     &  (-0.70710678118654746d0, 0.0000000000000000d0)
     &  ],[4,3])

c      vstokes(1,1)=( 0.0d0,        0.0d0)      !horizontal polarization
c      vstokes(1,2)=( 0.0d0,        0.0d0)
c      vstokes(1,3)=(-sqrt(1./2.),       -sqrt(1./2.))
c
c      vstokes(2,1)=( 0.0d0,        0.0d0)      !right handed polarization
c      vstokes(2,2)=( 0.0d0,       -sqrt(1./2.))
c      vstokes(2,3)=(+sqrt(1./2.),        0.0d0)
c
c      vstokes(3,1)=( 0.0d0,        0.0d0)      !left handed polarization
c      vstokes(3,2)=( 0.0d0,       -sqrt(1./2.))
c      vstokes(3,3)=(-sqrt(1./2.),        0.0d0)
c
c      vstokes(4,1)=( 0.0d0,        0.0d0)      !45 degree linear polarization
c      vstokes(4,2)=( sqrt(1./2.),        0.0d0)
c      vstokes(4,3)=(-sqrt(1./2.),        0.0d0)

      double precision, parameter ::
     &  HBAREV1=6.58211889D-16
     &  ,CLIGHT1=2.99792458D8
     &  ,EMASSKG1=9.10938188D-31
     &  ,EMASSE1=0.510998902D6
     &  ,EMASSG1=0.510998902D-3
     &  ,ECHARGE1=1.602176462D-19
     &  ,ERAD1=2.8179380D-15
     &  ,EPS01=8.854187817D-12
     &  ,PI1=3.141592653589793D0
     &  ,rmu04pi1=1.0D-7
     &  ,dnull1=0.0d0
     &  ,done1=1.0d0
     & ,HPLANCK1=6.62606876D-34

      double precision, parameter ::
     & GRARAD1=PI1/180.0d0
     & ,RADGRA1=180.0d0/PI1
     & ,HBAR1=HBAREV1*ECHARGE1
     & ,WTOE1=CLIGHT1*HPLANCK1/ECHARGE1*1.0d9
     & ,CQ1=55.0d0/32.0d0/DSQRT(3.0D0)*HBAR1/EMASSKG1/CLIGHT1
     & ,CGAM1=4.0d0/3.0d0*PI1*ERAD1/EMASSG1**3
     & ,POL1CON1=8.0d0/5.0d0/DSQRT(3.0D0)
     & ,POL2CON1=8.0d0/5.0d0/DSQRT(3.0D0)/2.0d0/PI1/3600.0d0
     &  *EMASSKG1/HBAR1/ERAD1*EMASSG1**5
     & ,TWOPI1=2.0D0*PI1
     & ,HALFPI1=PI1/2.0D0
     & ,sqrttwopi1=sqrt(twopi1)
     & ,rmu01=4.0D0*PI1/1.0D7
     & ,alpha1=echarge1**2/(4.0d0*pi1*eps01*hbar1*clight1)
     & ,gaussn1=1.0d0/sqrt(twopi1)
     & ,cK934=ECHARGE1/(2.0d0*PI1*EMASSKG1*CLIGHT1)/100.0d0
     & ,powcon1=cgam1/2.0d0/pi1*clight1*(clight1/1.0d9)**2*emassg1
     &  ,gamma1=1.0d0/emassg1
     &  ,emom1=emasse1*dsqrt((gamma1-1.0d0)*(gamma1+1.0d0))
     &  ,rho1=emom1/clight1
     &  ,omegac1=1.5d0*gamma1**3*clight1/rho1
     &  ,ecdipev1=omegac1*hbar1/echarge1
     &  ,ecdipkev1=ecdipev1/1000.0d0

c-----------------------------------------------------------------------
c     end of phyconparam.cmn
c-----------------------------------------------------------------------
*KEND.
!+seq,uservar.

      if (ktime.eq.1) call util_zeit_kommentar_delta(6,'Entered urad_phase_wigner',1)

      if (kdebug.eq.10) then
        open(newunit=luna,file="urad_phase.amp")
      endif

      isn=1

      dyf=dyprop
      dzf=dzprop

      dyw=dyf*2.0d0
      dzw=dzf*2.0d0

      nywig=nint(pinhprop_u/1.5d0/dyw)+1
      nzwig=nint(pinwprop_u/1.5d0/dzw)+1
      nythewig=nywig-1
      nzthewig=nzwig-1

      yminf=-pinhprop_u/2.0d0
      zminf=-pinwprop_u/2.0d0

      yminw=yminf/1.5d0
      zminw=zminf/1.5d0
      if (kdebug.eq.1) then
        print*,nint(pinwprop_u/2.0d0/dzw)
      endif

      allocate(
     &  wigr(nzwig,nywig,nzthewig,nythewig,nepho_u,4),
     &  wigi(nzwig,nywig,nzthewig,nythewig,nepho_u,4),
     &  arin(nzthewig,nythewig),aiin(nzthewig,nythewig),
     &  arout(nzthewig,nythewig),aiout(nzthewig,nythewig)
     &  )

      obswig(1)=zminw
      obswig(2)=yminw
      obswig(3)=dzw
      obswig(4)=dyw

      if (kdebug.eq.1) then
        print*,npowywig,npinyprop_u/3,yminf,yminw
        do ixy=1,npinzprop_u
          print'(i5,2F15.5)',ixy,obsvprop_u(3,ixy),obsvprop_u(3,ixy)/2.0d0
        enddo
        print*,npinzprop_u,nzwig
        print*,zminf,zminw
      endif

      do ixy=1,4

        if (ixy.eq.1) then
          kx=3
          ky=3
        else if (ixy.eq.2) then
          kx=3
          ky=2
        else if (ixy.eq.3) then
          kx=2
          ky=3
        else if (ixy.eq.4) then
          kx=2
          ky=2
        endif

        do iepho=1,nepho_u

          zw=zminw-dzw
          do iz=1,nzwig
            zw=zw+dzw
            yw=yminw-dyw
            if (kdebug.eq.2) print*,'-------'
            do iy=1,nywig
              yw=yw+dyw

              do jz=1,nzthewig

                zp=zminw+(jz-1)*dzw
                if (abs(zp).lt.1.0d-12) zp=0.0d0
                zzp=zw+zp/2.0d0
                zzm=zw-zp/2.0d0
                lzp=nint((zzp-zminf)/dzf)+1
                lzm=nint((zzm-zminf)/dzf)+1
                if (kdebug.eq.5) then
                  ifound=0
                  do k=1,npinzprop_u
                    if (abs(zzp-obsvprop_u(3,k)).lt.1.0e-12) then
                      ifound=k
                      exit
                    endif
                  enddo
                  if (ifound.eq.0) then
                    print*,'-> ',iz,iy,jz,jy,zzp
                    stop "Böses P"
                  endif
                  ifound=0
                  do k=1,npinzprop_u
c                    print*,abs(zzm-obsvprop_u(3,k))
                    if (abs(zzm-obsvprop_u(3,k)).lt.1.0e-12) then
                      ifound=k
                      exit
                    endif
                  enddo
                  if (ifound.eq.0) then
                    print*,'-> ',iz,iy,jz,jy,zzm
                    stop "Böses M"
                  endif
                endif
                if (kdebug.eq.2.and.iy.eq.1) then
                  print*,iz,jz,lzm,lzp !,iz+iz*2+1
c                  print*,zzm,zp,zzp
c     &              iz*2+1+nzwig-jz,
c     &              iz*2+jz
                endif
c                lzm=iz*2+1+nzthewig-jz
c                lzp=iz*2+jz
                if (kdebug.eq.3) then
                  print*,zw-zzm,zzp-zw
                  print*,lzm,lzp,zzm-obsvprop_u(3,lzm),zzp-obsvprop_u(3,lzp)
                endif

                do jy=1,nythewig
                  yp=yminw+(jy-1)*dyw
                  if (abs(yp).lt.1.0d-12) yp=0.0d0
                  yyp=yw+yp/2.0d0
                  yym=yw-yp/2.0d0
                  lyp=nint((yyp-yminf)/dyf)+1
                  lym=nint((yym-yminf)/dyf)+1
                  if (kdebug.eq.2) then
                    print*,iy,jy,lym,lyp,
     &                iy*2+1+nywig-jy,
     &                iy*2+jy
                  endif
c                  lym=iy*2+1+nywig-jy
c                  lyp=iy*2+jy
                  if (kdebug.eq.2) then
                    print*,yw-yym,yyp-yw
                    print*,lym,lyp,yym,yyp
                  endif
                  np=lzp+(lyp-1)*npinzprop_u
                  nm=lzm+(lym-1)*npinzprop_u
                  if (kdebug.eq.2) then
                    print*,np,nm
                  endif

                  if (kdebug.eq.1) then
                    if (lzm.gt.khmax) khmax=lzm
                    if (lzm.lt.khmin) khmin=lzm
                    if (lzp.gt.khmax) khmax=lzp
                    if (lzp.lt.khmin) khmin=lzp
                  endif
                  !print*,iz,iy,jz,jy,nythewig
                  cee=dconjg(aradprop_u(kx,np))*aradprop_u(ky,nm)
                  arin(jz,jy)=dreal(cee)
                  aiin(jz,jy)=dimag(cee)
                  if (kdebug.eq.10.and.ixy.eq.1) then
                    if (abs(zw).lt.1.0d-12) zw=0.0d0
                    if (abs(yw).lt.1.0d-12) yw=0.0d0
                    if (abs(zp).lt.1.0d-12) zp=0.0d0
                    if (abs(yp).lt.1.0d-12) yp=0.0d0
                    write(luna,*),iz,iy,jz,jy,nm,np,zw,yw,zp,yp,dreal(cee),dimag(cee)
                  endif
                enddo !jy
              enddo !jz
              if (kdebug.eq.10) then
                cycle
              endif
              ! The intervall must be open
              call util_cft_2d(nzthewig,nythewig,arin,aiin,arout,aiout,isn)
              if (isn.eq.0) then
                print*,"nzwig,nywig,nzthewig,nythewig:",nzwig,nywig,nzthewig,nythewig
                return
              endif
              wigr(iz,iy,1:nzthewig,1:nythewig,iepho,ixy)=arout(1:nzthewig,1:nythewig)
              wigi(iz,iy,1:nzthewig,1:nythewig,iepho,ixy)=aiout(1:nzthewig,1:nythewig)
            enddo !nywig
          enddo !nzwig

        enddo !nepho
      enddo !ixy

      if (kdebug.eq.1) then
        print*,khmin,khmax
        print*,zminf,zminw,obsvprop_u(3,khmin)
        stop
      endif
      if (ktime.eq.1) call util_zeit_kommentar_delta(6,'Leaving urad_phase_wigner',0)

      if (kdebug.eq.10) then
        flush(luna)
        close(luna)
      endif

      return
      end
