*CMZ :          28/09/2025  07.21.35  by  Michael Scheer
*CMZ :  4.02/00 16/09/2025  09.13.49  by  Michael Scheer
*CMZ :  4.01/07 18/10/2024  08.57.02  by  Michael Scheer
*CMZ :  4.01/05 16/04/2024  14.41.20  by  Michael Scheer
*CMZ :  4.01/04 28/12/2023  15.32.18  by  Michael Scheer
*CMZ :  4.01/03 17/05/2023  10.57.05  by  Michael Scheer
*CMZ :  4.01/02 12/05/2023  13.32.32  by  Michael Scheer
*CMZ :  4.01/00 22/02/2023  14.57.49  by  Michael Scheer
*-- Author : Michael Scheer
*KEEP,GPLHINT.
!******************************************************************************
!
!      Copyright 2013 Helmholtz-Zentrum Berlin (HZB)
!      Hahn-Meitner-Platz 1
!      D-14109 Berlin
!      Germany
!
!      Author Michael Scheer, Michael.Scheer@Helmholtz-Berlin.de
!
! -----------------------------------------------------------------------
!
!    This program is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy (wave_gpl.txt) of the GNU General Public
!    License along with this program.
!    If not, see <http://www.gnu.org/licenses/>.
!
!    Dieses Programm ist Freie Software: Sie koennen es unter den Bedingungen
!    der GNU General Public License, wie von der Free Software Foundation,
!    Version 3 der Lizenz oder (nach Ihrer Option) jeder spaeteren
!    veroeffentlichten Version, weiterverbreiten und/oder modifizieren.
!
!    Dieses Programm wird in der Hoffnung, dass es nuetzlich sein wird, aber
!    OHNE JEDE GEWAEHRLEISTUNG, bereitgestellt; sogar ohne die implizite
!    Gewaehrleistung der MARKTFAEHIGKEIT oder EIGNUNG FueR EINEN BESTIMMTEN ZWECK.
!    Siehe die GNU General Public License fuer weitere Details.
!
!    Sie sollten eine Kopie (wave_gpl.txt) der GNU General Public License
!    zusammen mit diesem Programm erhalten haben. Wenn nicht,
!    siehe <http://www.gnu.org/licenses/>.
!
!******************************************************************************
*KEND.
      program urad_phase_main_alt

      use omp_lib
      use uradphasemod
      use wignermod

      implicit none

*KEEP,PHYCONPARAM.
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

      complex*16 :: czero=(0.0d0,0.0d0),cone=(1.0d0,0.0d0),amp(6),ci=(0.0d0,1.0d0),
     &  apoll,apol45,apolh,apolr

      !double precision :: ar(10000),ai(10000)

      double precision, dimension(:), allocatable :: z,y,zm,ym,zprop,yprop,f,ws1,ws2,fg,thez,they,
     &  buffz,buffy

      double precision, dimension(:,:), allocatable :: s,fzf,stokscr,f2d,fzfprop,f2dprop,
     &  fdspecesour,fdwig,fdwigtzty
      double precision, dimension(:,:,:), allocatable :: wigcheck
      double precision, dimension(:,:,:,:), allocatable :: aradf,aradfprop,wig
      double precision, dimension(:,:,:,:,:,:), allocatable :: wigefold

      complex*16, dimension(:,:), allocatable :: aradscr,esour
      complex*16, dimension(:,:,:), allocatable :: esourzy,esourz,esoury
      complex*16, dimension(:,:,:,:,:), allocatable :: esourzypol

      double precision :: banwid=0.001,xbeta=0.0d0,
     &  perlen,shift,ee,ebeam,ebeammean,curr,step,perl,ebeammin,debeam,deltae,g(1000),gsum,
     &  pincen(3),pinw,pinh,park,wlen1,wlen,gamma,
     &  ephmin,ephmax,beffv,beffh,pherror,phgshift,stosum(4),
     &  alphah,alphav,espread,harm,b0eff,rhv,fsum,ebeamnsig=3.0d0,
     &  betah,betav,pinx,piny,pinz,zz,yy,dzpin,dypin,zmin,ymin,zmax,ymax,
     &  disph,dispph,dispv,disppv,bunchcharge,bunchlen,efi(3),bfi(3),rn(3),
     &  emith,emitv,pinxprop,pinwprop,pinhprop,dy,dz,dthez,dthey,sigz,sigy,
     &  rnsigz=3.0d0,rnsigy=3.0d0,stok1,stok2,stok3,stok4,xo,yo,zo,globphase,globphaseprop
     &  ,ajj,gspecnor0,genor0,fdmaxanadist,fdmaxana,fdmax,fluxana,fspecesour,fdwigmax,esourabsmax,
     &  egam,zw,yw,tz,ty,er,ei,specnor_si,gspecnor,genor,dtz,dty,dph,wigsum(4),wigfdmax(4)
     &  ,dum5(5),wigslope(2),wigoffset(2),wigz,wigy,wigzp,wigyp
     &  ,ezr,ezi,eyr,eyi,zob,yob,zp,yp,wigvox,wigflux,wigfluxincut,
     &  wigfluxin,eps=1.0d-12,wigzcut,wigycut,wigmin,wigcenmax,w,fdwigtztymax,w0000,
     &  wigzcutw,wigycutw,depho,w1000(1000),v1000(1000),u1000(1000)

      real xran(1),rr(2),
     &  axr,axi,ayr,ayi,azr,azi,
     &  bxr,bxi,byr,byi,bzr,bzi
      real secin,secout

      integer :: idebug=0,noranone,i,ktime=0,iwig,
     &  npiny,npinz,nper,nephogam,nepho,modeph,modepin,isym,ifixphase,ifold,modesphere,
     &  nharm,iy,iz,iobs,kalloerr,nwigpho,
     &  mthreads,nelec,icohere,ihbunch,iepho,iobph,iel,modebunch,ifieldprop,ifieldsym,
     &  modewave=0,isto,nlpoi=0,nobsvprop,npinyprop,npinzprop,iywig,izwig,iypin,izpin,
     &  iwigner,iwignofile,iwigcheck,jz,jy,ic,iobsv,iobfr,nobsv,modepino,
     &  ispline=1,nz,ny,ntz,nty,itz,ity,ianalytic,kpola,kpol,idone,iesourext,
     &  mz,my,ktz,kty,mtz,mty,nzl,nzh,nyl,nyh,kepho,kpola1,kpola2,
     &  ianalytico,ierr,izobs,iyobs,lunwige,lunwig,lunpin,kwigpho,
     &  iwighor,iwigver,nwigcenhit,nwigincut,nosplineefold,nefold,icbrill,icbrillprop

      namelist/uradphasen/
     &  perlen,shift,nper,beffv,beffh,
     &  ebeam,curr,step,noranone,nobsvprop,npinyprop,npinzprop,iesourext,
     &  pinx,piny,pinz,pinw,pinh,npiny,npinz,modepin,isym,ifixphase,ifold,modesphere,nharm,harm,
     &  nepho,ephmin,ephmax,pherror,phgshift,pinxprop,pinwprop,pinhprop,
     &  mthreads,nelec,icohere,ihbunch,modeph,modebunch,ifieldprop,ifieldsym,iwignofile,
     &  iwigner,
     &  iwigcheck,ianalytic,
     &  betah,betav,alphah,alphav,emith,emitv,espread,wigzp,wigyp,wigz,wigy,
     &  disph,dispph,dispv,disppv,bunchcharge,bunchlen,
     &  nzwig,nywig,thezwig,theywig,nzthewig,nythewig,pinhwig,pinwwig,globphase,globphaseprop,
     &  iwighor,iwigver,
     &  wigzcut,wigycut,wigzcutw,wigycutw,nefold,nosplineefold

      integer, parameter :: nfoldp=16

      integer :: irnsize=64,irnseed(64),ifixseed,irun
      namelist/seedn/irnseed,ifixseed

      integer :: luna,lung,kstat,lunex,lunwigr,lunwigw,lunbun,lunebm,lunflx,lunfld,lunfdp,
     &  lunfldf,lunfdpf,lunwflx,lunwck,lunseed

      character(2048) cline

      integer :: ibackspace=8
      character cbs
      equivalence (ibackspace,cbs)

      if (ktime.eq.1) then
        call util_zeit_kommentar_delta(6,'Running urad_phase',1)
      endif

      kalloarad_u=0
      kalloepho_u=0
      kalloobsv_u=0
      kalloaradprop_u=0
      kallostokes_u=0
      kallostokesprop_u=0

      open(newunit=luna,file='urad_phase.run',status='old',iostat=kstat)
      if (kstat.ne.0) then
        open(newunit=luna,file='urad_phase.run')
        irun=1
      else
        read(luna,*)irun
        rewind(luna)
        irun=irun+1
      endif
      write(luna,*) irun
      flush(luna)
      !close(luna)

      open(newunit=luna,file='urad_phase.nam',status='old',iostat=kstat)
      if (kstat.ne.0) then
        stop "*** Error: Could not open urad_phase.nam"
      endif

      read(luna,uradphasen)
      read(luna,seedn)

      !close(luna)

      kwigpho=0

      if (nefold.eq.0) nefold=1
      nwigpho=nefold

      if (nwigpho.gt.1.and.nepho.gt.1) then
        stop "*** Both nEfold and Nepho are greater one ***"
      endif

      nephogam=nepho*nwigpho

      if  (iwigner.eq.0) then
        iwigcheck=0
      else
        ifieldprop=1
      endif

      if (nefold.gt.1) then
        ebeammin=ebeam*(1.0d0-ebeamnsig*espread)
        debeam=2.0d0*ebeamnsig*espread/dble(nefold-1)*ebeam
      else
        ebeammin=ebeam
        debeam=0.0d0
      endif

      ebeammean=ebeam
      deltae=espread*ebeam

      icbrill=npinz*npiny/2+1
      icbrillprop=npinzprop*npinyprop/2+1

      gamma=ebeam/emassg1

      if (nharm.gt.0.and.harm.gt.0.0d0) then

        wlen1=wtoe1/abs(harm/nharm)
        perl=perlen/1000.0d0
        park=2.0d0*(wlen1/(perl*1.0d9/2.0d0/gamma**2)-1.0d0)

        if (park.lt.0.0d0) then
          write(6,*)
     &      '*** Error in urad_phase_main:'
          write(6,*)
     &      'Inconsistent values of nharm, harm, and perlen'
          write(6,*)' '
          stop
        endif

        park=sqrt(park)
        b0eff=park/(echarge1*perl/(2.*pi1*emasskg1*clight1))

        if (beffh.eq.0.0d0.and.beffv.ne.0d0) then
          beffv=beffv/abs(beffv)*b0eff
        else if (beffv.eq.0.0d0.and.beffh.ne.0d0) then
          beffh=beffh/abs(beffh)*b0eff
        else
          rhv=beffh/beffv
          beffh=b0eff/sqrt(1.0d0+1.0d0/rhv**2)*beffh/abs(beffh)
          beffv=beffh/rhv
        endif

      else

        perl=perlen/1000.0d0
        b0eff=sqrt(beffh**2+beffv**2)
        park=b0eff*(echarge1*perl/(2.*pi1*emasskg1*clight1))
        !park=2.0d0*(wlen1/(perl*1.0d9/2.0d0/gamma**2)-1.0d0)
        wlen1=(1.0d0+park**2/2.0d0)*perl*1.0d9/2.0d0/gamma**2

        if (nharm.eq.0) then
          nharm=nint(wlen1/(wtoe1/((ephmin+ephmax)/2.0d0)))
        endif
      endif

      ebeam=ebeammin
      gamma=ebeam/emassg1

      npinyprop=npinyprop/2*2+1
      npinzprop=npinzprop/2*2+1

      nobsvprop=npinyprop*npinzprop
      dyprop=pinhprop/dble(max(1,npinyprop-1))/1000.0d0
      dzprop=pinwprop/dble(max(1,npinzprop-1))/1000.0d0

      !all util_break
      allocate(
     &  obsvzprop_u(npinzprop),obsvyprop_u(npinyprop),obsvprop_u(3,nobsvprop),
     &  aradprop_u(6,nobsvprop*nephogam),stokesprop_u(4,nobsvprop*nephogam),stat=kalloerr)

      allocate(zprop(npinzprop),yprop(npinyprop),s(npinz,npiny),
     &  f(max(npinz,npiny,npinzprop,npinyprop)),
     &  fg(max(npinz,npiny,npinzprop,npinyprop)),
     &  f2d(npinz,npiny),
     &  f2dprop(npinzprop,npinyprop),
     &  fzf(npinz,npiny),
     &  fzfprop(npinzprop,npinyprop),
     &  aradscr(6,nobsv*nephogam),stokscr(4,nobsv*nephogam),
     &  aradf(nfoldp,npinz,npiny,nephogam),
     &  aradfprop(nfoldp,npinzprop,npinyprop,nephogam),
     &  ws1(max(npinz,npiny,npinzprop,npinyprop)),ws2(max(npinz,npiny,npinzprop,npinyprop)),
     &  stat=kalloerr)

      if (nepho.le.0) nepho=1

      if (ianalytic.ne.0) then

        if (ianalytic.gt.0 .and. nepho.gt.1) then
          write(6,*)''
          write(6,*)'*** Warning: Ianalytic > 0 and Nepho > 1; Nepho set to 1'
          write(6,*)''
          nepho=1
        endif

        allocate(epho_u(nepho),stat=kalloerr)

        if (nepho.eq.1) then
          epho_u(1)=(ephmin+ephmax)/2.0d0
        else
          depho=(ephmax-ephmin)/dble(nepho-1)
          epho_u(1)=ephmin
          do iepho=2,nepho
            epho_u(iepho)=epho_u(iepho-1)+depho
          enddo
        endif

      endif

      nobsv=npinz*npiny
      nobsv_u=nobsv

      ymin=pincen(2)-pinh/2.0d0
      zmin=pincen(3)-pinw/2.0d0
      ymax=pincen(2)+pinh/2.0d0
      zmax=pincen(3)+pinw/2.0d0
      dypin=pinh/max(1,npiny-1)
      dzpin=pinw/max(1,npinz-1)

      if (ianalytic.lt.0) then
        allocate(stokes_u(1:4,nephogam*nobsv),arad_u(6,nephogam*nobsv),pow_u(nobsv),stat=kalloerr)
      endif

      !all util_break
      obsvyprop_u(1)=-pinhprop/2.0d0/1000.0d0
      yprop(1)=obsvyprop_u(1)*1000.0d0
      do iy=2,npinyprop
        obsvyprop_u(iy)=obsvyprop_u(iy-1)+dyprop
        if (abs(obsvyprop_u(iy)).lt.1.0d-12) obsvyprop_u(iy)=0.0d0
        yprop(iy)=obsvyprop_u(iy)*1000.0d0
      enddo

      obsvzprop_u(1)=-pinwprop/2.0d0/1000.0d0
      zprop(1)=obsvzprop_u(1)*1000.0d0
      do iz=2,npinzprop
        obsvzprop_u(iz)=obsvzprop_u(iz-1)+dzprop
        if (abs(obsvzprop_u(iz)).lt.1.0d-12) obsvzprop_u(iz)=0.0d0
        zprop(iz)=obsvzprop_u(iz)*1000.0d0
      enddo

      iobs=0
      do iy=1,npinyprop
        do iz=1,npinzprop
          iobs=iobs+1
          obsvprop_u(1,iobs)=pinxprop/1000.0d0
          obsvprop_u(2,iobs)=obsvyprop_u(iy)
          obsvprop_u(3,iobs)=obsvzprop_u(iz)
        enddo
      enddo

      nzthewig=(max(1,nzthewig)/2)*2+1
      nythewig=(max(1,nythewig)/2)*2+1

      nz=npinzprop
      ny=npinyprop
      ntz=nzthewig
      nty=nythewig

      !all util_break

      allocate(thez(ntz),they(nty),
     &  fdwig(nz,ny),fdwigtzty(ntz,nty),
     &  buffz(max(nz,ntz)),buffy(max(ny,nty)),stat=kalloerr)

      if (ntz.gt.1) then
        dthez=thezwig/dble(max(1,ntz-1))/1000.0d0
        thez(1)=-thezwig/2.0d0/1000.0d0
        do iz=2,ntz
          thez(iz)=thez(iz-1)+dthez
          if (abs(thez(iz)).lt.1.0d-12) thez(iz)=0.0d0
        enddo
      else
        dthez=1.0d0
        thez(1)=0.0d0
      endif

      if (nty.gt.1) then
        dthey=theywig/dble(max(1,nty-1))/1000.0d0
        they(1)=-theywig/2.0d0/1000.0d0
        do iy=2,nythewig
          they(iy)=they(iy-1)+dthey
          if (abs(they(iy)).lt.1.0d-12) they(iy)=0.0d0
        enddo
      else
        dthey=1.0d0
        they(1)=0.0d0
      endif

      wigoffset(1)=wigz
      wigoffset(2)=wigy
      wigslope(1)=wigzp
      wigslope(2)=wigyp

      SPECNOR_SI= !merke/synchrotron_radiation.txt
     &  curr ! Strom
     &  /echarge1/hbar1*clight1/PI1*EPS01
     &  *banwid !BW
     &  /1.0d6 !m**s -> mm**2

      globphase_u=globphase
      globphaseprop_u=globphaseprop

      modepino=modepin
      if (ifold.ne.0) modepin=2
      ifixphase_u=ifixphase
      ifold_u=ifold

      pinxprop_u=pinxprop
      pinwprop_u=pinwprop
      pinhprop_u=pinhprop

      npinyprop_u=npinyprop
      npinzprop_u=npinzprop

      nobsvprop_u=nobsvprop

      ifieldsym_u=ifieldsym

      npinz_u=npinz
      npiny_u=npiny
      nobsv_u=nobsv

      pinw_u=pinw
      pinh_u=pinh

      pinxprop_u=pinxprop
      pinwprop_u=pinwprop
      pinhprop_u=pinhprop

      curr_u=curr
      banwid_u=banwid

      ifieldprop_u=ifieldprop
      modepin_u=modepin

      !all util_break

      nywig=npinyprop
      nzwig=npinzprop

      nepho_u=nepho
      nepho_u=max(1,nepho_u)

      pincen=[pinx,piny,pinz]
      emith=emith*1.0d-9
      emitv=emitv*1.0d-9

      bunchlen=bunchlen/1.0d9 !nm->m

      nelec_u=nelec

      !print*,"sigz, sizp:",sigz/1000.0d0,sigzp/1000.0d0
      !print*,"sigy, siyp:",sigy/1000.0d0,sigyp/1000.0d0

      if (ifixseed.ne.0) then
        ifixseed=1
        call util_random_set_seed(irnsize,irnseed)
      endif

      !all util_break

      npiny=max(1,npiny)
      npinz=max(1,npinz)

      npinyo_u=npiny
      npinzo_u=npinz

      open(newunit=luna,file='urad_phase.nor')
      write(luna,*)curr,banwid
      close(luna)

      open(newunit=lunpin,file='urad_phase.pin')
      write(luna,*)npinz,npiny,pinw,pinh
      write(luna,*)pincen
      write(luna,*)modepino,ifold,ifixphase,ifieldprop,nelec,ihbunch,ianalytic
      write(luna,*)betah,emith,betav,emitv,espread
      write(luna,*)npinzprop,npinyprop,pinxprop,pinwprop,pinhprop
      write(luna,*)nzthewig,nythewig,thezwig,theywig
      write(luna,*)iwigner,iwignofile,nefold
      close(luna)
      !all util_break

      if (mthreads.lt.0) then
        mthreads=OMP_GET_MAX_THREADS()
      else if (mthreads.eq.0) then
        mthreads=1
      endif

      mthreads_u=mthreads

      !all util_break

      ! Calculate fields

      allocate(z(npinz),y(npiny),zm(npinz),ym(npiny),stat=kalloerr)

      gsum=0.0d0
      do iwig=1,nwigpho
        if (deltae.ne.0.0d0) then
          g(iwig)=exp(-((ebeammin+(iwig-1)*debeam-ebeammean)/deltae)**2/2.0d0)/sqrt(twopi1)/deltae
        else
          g(iwig)=1.0d0
        endif
        gsum=gsum+g(iwig)
      enddo

      if (nefold.le.3.or.nosplineefold.ne.0) then
        g=g/gsum
        gsum=1.0d0
      endif

 1    continue
      kwigpho=kwigpho+1 !Main loop

      if (nwigpho.gt.1) then
        write(cline,*)'Ebeam loop:',kwigpho,' of ',nwigpho,sngl(ebeam)
        write(6,'(a)',advance='no') cline(1:len_trim(cline))
        do ic=1,len_trim(cline)
           write(6,'(a)',advance='no') cbs
         enddo
       endif

      aradprop_u=(0.0d0,0.0d0)
      stokesprop_u=0.0d0

      !all util_break

      if (ianalytic.lt.0) then
        stokes_u=0.0d0
        arad_u=(0.0d0,0.0d0)
        pow_u=0.0
      endif

      if (ianalytic.eq.0) then

        !all util_break
        call urad_phase_alt(
     &    mthreads,nelec,noranone,icohere,modebunch,bunchlen,bunchcharge,ihbunch,
     &    perlen,shift,nper,beffv,beffh,
     &    ebeam,curr,step,nlpoi,
     &    pincen,pinw,pinh,npiny,npinz,modepin,modesphere,
     &    nephogam,ephmin,ephmax,banwid,
     &    xbeta,betah,alphah,betav,alphav,espread,emith,emitv,
     &    disph,dispph,dispv,disppv,
     &    modeph,pherror,phgshift,modewave
     &    )

        do iepho=1,nepho
          iobs=0
          do iy=1,npiny_u
            do iz=1,npinz_u
              iobs=iobs+1
              if (iepho.eq.1) then
                y(iy)=obsv_u(2,iobs)
                z(iz)=obsv_u(3,iobs)
                ym(iy)=y(iy)/1000.0d0
                zm(iz)=z(iz)/1000.0d0
              endif
            enddo
          enddo
        enddo

      else !(ianalytic.eq.0)

        y(1)=ymin
        ym(1)=y(1)/1000.0d0
        do iy=2,npiny
          y(iy)=y(iy-1)+dypin
          if(abs(y(iy)).lt.1.0e-9) y(iy)=0.0d0
          ym(iy)=y(iy)/1000.0d0
        enddo

        z(1)=zmin
        zm(1)=z(1)/1000.0d0
        do iz=2,npinz
          z(iz)=z(iz-1)+dzpin
          if(abs(z(iz)).lt.1.0e-9) z(iz)=0.0d0
          zm(iz)=z(iz)/1000.0d0
        enddo

        allocate(obsv_u(3,nobsv),stat=kalloerr)

        do iepho=1,nepho
          iobs=0
          do iy=1,npiny
            do iz=1,npinz
              iobs=iobs+1
              if (iepho.eq.1) then
                obsv_u(2,iobs)=y(iy)
                obsv_u(3,iobs)=z(iz)
              endif
            enddo
          enddo
        enddo

        !all util_break

        if (ianalytic.gt.0) then

          ifieldprop=0
          pinxprop=0.0d0

          obsv_u(1,:)=0.0d0

          allocate(
     &      esour(npinzprop,npinyprop),
     &      esourz(npinzprop,npinyprop,nephogam),
     &      esoury(npinzprop,npinyprop,nephogam),
     &      esourzy(2,npinzprop,npinyprop),
     &      esourzypol(2,npinzprop,npinyprop,nephogam,4),
     &      fdspecesour(npinzprop,npinyprop),stat=kalloerr)

          do iepho=1,nepho

            if (nefold.eq.1) then
              call undulator_source_analytic(curr,banwid,park,gamma,npinzprop,npinyprop,
     &          pinxprop*0.0d0,pinwprop/1000.0d0,pinhprop/1000.0d0,epho_u(iepho)/hbarev1,
     &          perlen/1000.0d0,
     &          nper,0.0d0,wigoffset/1000.0d0,wigslope/1000.0d0,esour,nharm,ajj,
     &          gspecnor,genor,fdmaxana,fluxana)
            else
              call undulator_source_analytic(curr,banwid,park,gamma,npinzprop,npinyprop,
     &          pinxprop*0.0d0,pinwprop/1000.0d0,pinhprop/1000.0d0,epho_u(1)/hbarev1,
     &          perlen/1000.0d0,
     &          nper,0.0d0,wigoffset/1000.0d0,wigslope/1000.0d0,esour,nharm,ajj,
     &          gspecnor,genor,fdmaxana,fluxana)
            endif

            esourz(:,:,iepho)=esour(:,:)

            if (fdmaxanadist.lt.fdmaxana) then
              fdmaxanadist=fdmaxana/(pinx/1000.0d0)**2
            endif

            esourzy(1,:,:)=esour(:,:)
            esourzy(2,:,:)=conjg(esour(:,:))

c          fdspecesour=abs(esourz*1000.0d0)**2*gspecnor !Faktor 1000, da gspecnor sich auf 1/mm*2 bezieht
c
c          call util_spline_integral_2d(npinzprop,npinyprop,obsvzprop_u,obsvyprop_u,
c     &      fdspecesour,fspecesour,kstat)

c          esourabsmax=maxval(abs(esourz))

            iobs=0
            do iy=1,npinyprop
              do iz=1,npinzprop
                iobs=iobs+1
                iobph=iobs+nobsvprop_u*(iepho-1)
                aradprop_u(3,iobph)=esour(iz,iy)
              enddo
            enddo

          enddo

        else !ianalytic

          obsv_u(1,:)=pinx

          deallocate(esour,esourz,esoury,esourzy,esourzypol,fdspecesour,stat=kalloerr)

          allocate(
     &      esour(npinz,npiny),
     &      esourz(npinz,npiny,nephogam),
     &      esoury(npinz,npiny,nephogam),
     &      esourzy(2,npinz,npiny),
     &      esourzypol(2,npinz,npiny,nephogam,4),
     &      fdspecesour(npinz,npiny),stat=kalloerr)

          do iepho=1,nepho

            if (nefold.eq.1) then
              call undulator_source_analytic(curr,banwid,park,gamma,npinz,npiny,
     &          pinx/1000.0d0,pinw/1000.0d0,pinh/1000.0d0,epho_u(iepho)/hbarev1,perlen/1000.0d0,
     &          nper,pinx/1000.0d0,wigoffset/1000.0d0,wigslope/1000.0d0,esour,nharm,ajj,
     &          gspecnor,genor,fdmaxana,fluxana)
            else
              call undulator_source_analytic(curr,banwid,park,gamma,npinz,npiny,
     &          pinx/1000.0d0,pinw/1000.0d0,pinh/1000.0d0,epho_u(1)/hbarev1,perlen/1000.0d0,
     &          nper,pinx/1000.0d0,wigoffset/1000.0d0,wigslope/1000.0d0,esour,nharm,ajj,
     &          gspecnor,genor,fdmaxana,fluxana)
            endif

            if (fdmaxanadist.lt.fdmaxana) then
              fdmaxanadist=fdmaxana
            endif

            esourz(:,:,iepho)=esour(:,:)

            esourzy(1,:,:)=esour(:,:)
            esourzy(2,:,:)=conjg(esour(:,:))

            iobs=0
            do iy=1,npiny
              do iz=1,npinz
                iobs=iobs+1
                iobph=iobs+nobsv_u*(iepho-1)
                arad_u(3,iobph)=esour(iz,iy)
                stokes_u(1,iobph)=abs(esour(iz,iy))**2*specnor_si
              enddo
            enddo

          enddo

          deallocate(esour,esourz,esoury,esourzy,fdspecesour)

          allocate(
     &      esour(npinzprop,npinyprop),
     &      esourz(npinzprop,npinyprop,nephogam),
     &      esoury(npinzprop,npinyprop,nephogam),
     &      esourzy(2,npinzprop,npinyprop),
     &      esourzypol(2,npinzprop,npinyprop,nephogam,4),
     &      fdspecesour(npinzprop,npinyprop),stat=kalloerr)

c          esourabsmax=maxval(abs(esourz))
c          fdspecesour=abs(esourz)**2*specnor_si

c          call util_spline_integral_2d(npinz,npiny,z,y,fdspecesour,fspecesour,kstat)

        endif !(ianalytic.gt.0)

      endif !(ianalytic.eq.0)

      !all util_break

      if (ifold.ne.0.and.(emith.ne.0.or.emitv.ne.0)) then

        !Fold with beam

        if (emith.gt.0) then
          sigz=sqrt(betah*emith+(pinx/1000.0d0)**2*emith/betah)*1000.0d0
        else
          sigz=0.0d0
        endif

        if (emitv.gt.0) then
          sigy=sqrt(betav*emitv+(pinx/1000.0d0)**2*emitv/betav)*1000.0d0
        else
          sigy=0.0d0
        endif

        do iepho=1,nepho
          do ic=1,nfoldp
            iobs=0
            do iy=1,npiny
              do iz=1,npinz
                iobs=iobs+1
                iobph=iobs+nobsv_u*(iepho-1)
                if (ic.le.12) then
                  if (mod(ic,2).eq.0) then
                    f2d(iz,iy)=dimag(arad_u(ic/2,iobph))
                  else
                    f2d(iz,iy)=dreal(arad_u(ic/2+1,iobph))
                  endif
                else if (ic.le.16) then
                  f2d(iz,iy)=stokes_u(ic-12,iobph)
                else
                  cycle
                endif
              enddo
            enddo
            call util_fold_gauss_2d(npinz,npiny,z,y,f2d,sigz,rnsigz,sigy,rnsigy,fzf,ispline,kstat)
            aradf(ic,1:npinz,1:npiny,iepho)=fzf(1:npinz,1:npiny)
            if (kstat.ne.0) then
              write(6,*)"*** Warning: Folding failed, since pinhole is to small ***"
            endif
          enddo
        enddo

        if (kwigpho.eq.1) then
          open(newunit=lunfdpf,file='urad_phase.fdpf')
c        else
c          open(newunit=lunfdpf,file='urad_phase.fdpf',access='append')
        endif

        do iepho=1,nepho
          do iy=1,npiny
            do iz=1,npinz
              if (nepho.eq.1) then
                write(lunfdpf,'(3I5,100(1PE17.8E3))') iepho,iy,iz,epho_u(iepho),
     &            obsv_u(1,1),y(iy),z(iz),
     &            aradf(:,iz,iy,iepho)
              else
                write(lunfdpf,'(3I5,100(1PE17.8E3))') iepho,iy,iz,-kwigpho,ebeam,
     &            obsv_u(1,1),y(iy),z(iz),
     &            aradf(:,iz,iy,iepho)
              endif
            enddo
          enddo
        enddo

        !close(lunfdpf)

      endif !ifold

      !all util_break

      if (ifieldprop.ne.0.or.ianalytic.ne.0) then

        if (ifold.eq.2) then

          aradscr=arad_u
          do ic=1,6
            do iepho=1,nepho
              iz=1
              iy=1
              do iobs=1,nobsv_u
                iobph=iobs+nobsv_u*(iepho-1)
                arad_u(ic,iobph)=dcmplx(aradf(ic*2-1,iz,iy,iepho),aradf(ic*2,iz,iy,iepho))
                iz=iz+1
                if (iz.gt.npinz) then
                  iz=1
                  iy=iy+1
                endif
              enddo
            enddo
          enddo
          stokscr=stokes_u
        endif

        ianalytico=ianalytic

        if (ianalytic.le.0.and.ifieldprop.ne.0) then
          call urad_phase_prop(mthreads)
          if (ianalytic.eq.-2) ianalytic=0
        endif

        if (ifold.eq.2) then
          arad_u=aradscr
          stokes_u=stokscr
        endif

        !all util_break
        if (kwigpho.eq.1) then
          open(newunit=lunfdp,file='urad_phase.fdp')
c        else
c          open(newunit=lunfdp,file='urad_phase.fdp',access='append')
        endif

        rn=0.0d0
        bxr=0.0d0
        bxi=0.0d0
        byr=0.0d0
        byi=0.0d0
        bzr=0.0d0
        bzi=0.0d0

        do iobs=1,nobsvprop_u
          do iepho=1,nepho

            iobph=iobs+nobsvprop_u*(iepho-1)

            ! rnx = (eyr+i*eyi)*(bzr-i*bzi) - (ezr+i*ezi)*(byr-i*byi)
            !     = eyr*bzr - i*eyr*bzi + i*eyi*bzr + eyi*bzi
            !     - ezr*byr + i*erz*byi - i*ezi*byr - ezi*byi
            ! real(rnx) = eyr*bzr + eyi*bzi - ezr*byr - ezi*byi

            axr=real(aradprop_u(1,iobph))
            axi=imag(aradprop_u(1,iobph))
            ayr=real(aradprop_u(2,iobph))
            ayi=imag(aradprop_u(2,iobph))
            azr=real(aradprop_u(3,iobph))
            azi=imag(aradprop_u(3,iobph))

            if (ianalytic.le.0) then

              if (ifieldprop.gt.0) then
                rn(1)=real(aradprop_u(2,iobph)*conjg(aradprop_u(6,iobph))-aradprop_u(3,iobph)*conjg(aradprop_u(5,iobph)))
                rn(2)=real(aradprop_u(3,iobph)*conjg(aradprop_u(4,iobph))-aradprop_u(1,iobph)*conjg(aradprop_u(6,iobph)))
                rn(3)=real(aradprop_u(1,iobph)*conjg(aradprop_u(5,iobph))-aradprop_u(2,iobph)*conjg(aradprop_u(4,iobph)))
                rn=rn/norm2(rn)
              else if (ifieldprop.eq.-1) then
                rn(1:3)=obsvprop_u(4:6,iobs)
              endif

              bxr=real(aradprop_u(4,iobph))
              bxi=imag(aradprop_u(4,iobph))
              byr=real(aradprop_u(5,iobph))
              byi=imag(aradprop_u(5,iobph))
              bzr=real(aradprop_u(6,iobph))
              bzi=imag(aradprop_u(6,iobph))

            else

              amp(1:3)=aradprop_u(1:3,iobph)

              apolh=
     &          amp(1)*conjg(vstokes(1,1))
     &          +amp(2)*conjg(vstokes(1,2))
     &          +amp(3)*conjg(vstokes(1,3))

              apolr=
     &          amp(1)*conjg(vstokes(2,1))
     &          +amp(2)*conjg(vstokes(2,2))
     &          +amp(3)*conjg(vstokes(2,3))

              apoll=
     &          amp(1)*conjg(vstokes(3,1))
     &            +amp(2)*conjg(vstokes(3,2))
     &          +amp(3)*conjg(vstokes(3,3))

              apol45=
     &          amp(1)*conjg(vstokes(4,1))
     &          +amp(2)*conjg(vstokes(4,2))
     &          +amp(3)*conjg(vstokes(4,3))

              stok1=dreal(apolr*conjg(apolr)+apoll*conjg(apoll))
              stok2=dreal(-stok1+2.0d0*apolh*conjg(apolh))
              stok3=dreal(2.0d0*apol45*conjg(apol45)-stok1)
              stok4=dreal(apolr*conjg(apolr)-apoll*conjg(apoll))

              stokesprop_u(1:4,iobph)=[stok1,stok2,stok3,stok4]*gspecnor

            endif !ianalytic

            if (nefold.eq.1) then
              write(lunfdp,'(3(1pe15.6e3),i10,25(1pe15.6e3))')
     &          obsvprop_u(1:3,iobs),iepho,epho_u(iepho),
     &          stokesprop_u(1:4,iobph),
     &          axr,axi,ayr,ayi,azr,azi,
     &          bxr,bxr,byr,byi,bzr,bzi,
     &          rn,g(iepho)/gsum
            else
              write(lunfdp,'(3(1pe15.6e3),i10,25(1pe15.6e3))')
     &          obsvprop_u(1:3,iobs),-kwigpho,ebeam,
     &          stokesprop_u(1:4,iobph),
     &          axr,axi,ayr,ayi,azr,azi,
     &          bxr,bxr,byr,byi,bzr,bzi,
     &          rn,g(iepho)/gsum
            endif

          enddo
        enddo

        !close(lunfdp)

      endif !ifieldprop

      !all util_break

      if (ktime.eq.1) then
        call util_zeit_kommentar_delta(6,'Writing results to files',1)
      endif

      !if (ifold.eq.0.or.modepin.eq.1.or.emith.eq.0.and.emitv.eq.0) goto 91
      !if (ifieldprop.eq.0.or.ifold.eq.2) goto 91
      if (ifieldprop.ne.0.and.ifold.eq.1.and.(emith.ne.0.or.emitv.ne.0)) then

        !Fold with beam

        if (emith.gt.0) then
          sigz=sqrt(betah*emith+(pinx/1000.0d0)**2*emith/betah)*1000.0d0
        else
          sigz=0.0d0
        endif

        if (emitv.gt.0) then
          sigy=sqrt(betav*emitv+(pinx/1000.0d0)**2*emitv/betav)*1000.0d0
        else
          sigy=0.0d0
        endif

        do iepho=1,nepho
          do ic=1,nfoldp
            iobs=0
            do iy=1,npinyprop
              do iz=1,npinzprop
                iobs=iobs+1
                iobph=iobs+nobsvprop_u*(iepho-1)
                if (ic.le.12) then
                  if (mod(ic,2).eq.0) then
                    f2dprop(iz,iy)=dimag(aradprop_u(ic/2,iobph))
                  else
                    f2dprop(iz,iy)=dreal(aradprop_u(ic/2+1,iobph))
                  endif
! not working for Stokes                else if (ic.le.16) then
! calculate Stokes from fields later
                else if (ic.le.12) then
                  f2dprop(iz,iy)=stokesprop_u(ic-12,iobph)
                else
                  exit !cycle
                endif
              enddo
            enddo
            call util_fold_gauss_2d(npinzprop,npinyprop,zprop,yprop,f2dprop,
     &        sigz,rnsigz,sigy,rnsigy,
     &        fzfprop,ispline,kstat)
            aradfprop(ic,1:npinzprop,1:npinyprop,iepho)=fzfprop(1:npinzprop,1:npinyprop)
            if (kstat.ne.0) then
              write(6,*)"*** Warning: Folding failed, since pinhole is to small ***"
            endif
          enddo
        enddo

        do iepho=1,nepho
          do iy=1,npinyprop
            do iz=1,npinzprop

              amp(1)=dcmplx(aradfprop(1,iz,iy,iepho),aradfprop(2,iz,iy,iepho))
              amp(2)=dcmplx(aradfprop(3,iz,iy,iepho),aradfprop(4,iz,iy,iepho))
              amp(3)=dcmplx(aradfprop(5,iz,iy,iepho),aradfprop(6,iz,iy,iepho))
              amp(4)=dcmplx(aradfprop(7,iz,iy,iepho),aradfprop(8,iz,iy,iepho))
              amp(5)=dcmplx(aradfprop(9,iz,iy,iepho),aradfprop(10,iz,iy,iepho))
              amp(6)=dcmplx(aradfprop(11,iz,iy,iepho),aradfprop(12,iz,iy,iepho))

              apolh=
     &          amp(1)*conjg(vstokes(1,1))
     &          +amp(2)*conjg(vstokes(1,2))
     &          +amp(3)*conjg(vstokes(1,3))

              apolr=
     &          amp(1)*conjg(vstokes(2,1))
     &          +amp(2)*conjg(vstokes(2,2))
     &          +amp(3)*conjg(vstokes(2,3))

              apoll=
     &          amp(1)*conjg(vstokes(3,1))
     &          +amp(2)*conjg(vstokes(3,2))
     &          +amp(3)*conjg(vstokes(3,3))

              apol45=
     &          amp(1)*conjg(vstokes(4,1))
     &          +amp(2)*conjg(vstokes(4,2))
     &          +amp(3)*conjg(vstokes(4,3))

              stok1=dreal(apolr*conjg(apolr)+apoll*conjg(apoll))
              stok2=dreal(-stok1+2.0d0*apolh*conjg(apolh))
              stok3=dreal(2.0d0*apol45*conjg(apol45)-stok1)
              stok4=dreal(apolr*conjg(apolr)-apoll*conjg(apoll))

              aradfprop(13,iz,iy,iepho)=stok1
              aradfprop(14,iz,iy,iepho)=stok2
              aradfprop(15,iz,iy,iepho)=stok3
              aradfprop(16,iz,iy,iepho)=stok4

            enddo
          enddo
        enddo

        if (kwigpho.eq.1) then
          open(newunit=lunfdpf,file='urad_phase.fdpf')
c        else
c          open(newunit=lunfdpf,file='urad_phase.fdpf',access='append')
        endif

        do iepho=1,nepho
          do iy=1,npinyprop
            do iz=1,npinzprop
              if (nefold.eq.1) then
                write(lunfdpf,'(3I5,100(1PE17.8E3))') iepho,iy,iz,epho_u(iepho),
     &            pinxprop,yprop(iy),zprop(iz),
     &            aradfprop(:,iz,iy,iepho)
              else
                write(lunfdpf,'(3I5,100(1PE17.8E3))') -kwigpho,iy,iz,ebeam,
     &            pinxprop,yprop(iy),zprop(iz),
     &            aradfprop(:,iz,iy,iepho)
              endif
            enddo
          enddo
        enddo

        !close(lunfdpf)

      endif

91    continue

      !all util_break

      if (ianalytic.le.0) then

        if (kwigpho.eq.1) then
          open(newunit=lunfld,file='urad_phase.fld')
          open(newunit=lung,file='urad_phase.geo')
        endif

        do iobs=1,nobsv_u
          do iepho=1,nepho
            iobph=iobs+nobsv_u*(iepho-1)

            rn(1)=real(arad_u(2,iobph)*conjg(arad_u(6,iobph))-arad_u(3,iobph)*conjg(arad_u(5,iobph)))
            rn(2)=real(arad_u(3,iobph)*conjg(arad_u(4,iobph))-arad_u(1,iobph)*conjg(arad_u(6,iobph)))
            rn(3)=real(arad_u(1,iobph)*conjg(arad_u(5,iobph))-arad_u(2,iobph)*conjg(arad_u(4,iobph)))
            rn=rn/norm2(rn)

            axr=real(arad_u(1,iobph))
            axi=imag(arad_u(1,iobph))
            ayr=real(arad_u(2,iobph))
            ayi=imag(arad_u(2,iobph))
            azr=real(arad_u(3,iobph))
            azi=imag(arad_u(3,iobph))

            if (nefold.eq.1) then
              write(lunfld,'(3(1pe17.8e3),i10,25(1pe17.8e3))')
     &          obsv_u(1:3,iobs),iepho,epho_u(iepho),stokes_u(1:4,iobph),pow_u(iobs),
     &          real(arad_u(1,iobph)),imag(arad_u(1,iobph)),
     &          real(arad_u(2,iobph)),imag(arad_u(2,iobph)),
     &          real(arad_u(3,iobph)),imag(arad_u(3,iobph)),
     &          real(arad_u(4,iobph)),imag(arad_u(4,iobph)),
     &          real(arad_u(5,iobph)),imag(arad_u(5,iobph)),
     &          real(arad_u(6,iobph)),imag(arad_u(6,iobph)),
     &          rn,g(iepho)/gsum
            else
              write(lunfld,'(3(1pe17.8e3),i10,25(1pe17.8e3))')
     &          obsv_u(1:3,iobs),-kwigpho,ebeam,stokes_u(1:4,iobph),pow_u(iobs),
     &          real(arad_u(1,iobph)),imag(arad_u(1,iobph)),
     &          real(arad_u(2,iobph)),imag(arad_u(2,iobph)),
     &          real(arad_u(3,iobph)),imag(arad_u(3,iobph)),
     &          real(arad_u(4,iobph)),imag(arad_u(4,iobph)),
     &          real(arad_u(5,iobph)),imag(arad_u(5,iobph)),
     &          real(arad_u(6,iobph)),imag(arad_u(6,iobph)),
     &          rn,g(kwigpho)/gsum
            endif

            xo=obsv_u(1,iobs)
            yo=obsv_u(2,iobs)
            zo=obsv_u(3,iobs)
            if (abs(yo).le.1.0e-9) yo=0.0d0
            if (abs(zo).le.1.0e-9) zo=0.0d0

            fdmax=0.0d0
            if (fdmax.lt.stokes_u(1,iobph)) then
              fdmax=stokes_u(1,iobph)
            endif

            if (nefold.eq.1) then
              write(lung,'(3(1pe17.8e3),i10,21(1pe17.8e3))') xo,yo,zo,iepho,epho_u(iepho),
     &          stokes_u(1:4,iobph),
     &          rn,obsv_u(:,iobs)-rn*norm2(obsv_u(1:3,iobs))
            else
              write(lung,'(3(1pe17.8e3),i10,21(1pe17.8e3))') xo,yo,zo,-kwigpho,ebeam,
     &          stokes_u(1:4,iobph),
     &          rn,obsv_u(:,iobs)-rn*norm2(obsv_u(1:3,iobs))
            endif

          enddo
        enddo

        fdmax=fdmax/pinx**2

        !close(lunfld)
        !close(lung)

      endif !ianalytic .le.0

      if (modepin_u.ne.0) then
        !all util_break
        if (kwigpho.eq.1) then
          open(newunit=lunebm,file='urad_phase.ebm')
c        else
c          open(newunit=lunebm,file='urad_phase.ebm',access='append')
        endif

        do iepho=1,nepho
          do iy=1,npinyo_u-1

c            yy=ymin+(dble(iy)-0.5)*dypin
            yy=y(iy)+0.5d0*dypin
            if(abs(yy).lt.1.0e-9) yy=0.0d0

            do iz=1,npinzo_u-1

c              zz=zmin+(dble(iz)-0.5)*dzpin
              zz=z(iz)+0.5d0*dzpin
              if(abs(zz).lt.1.0e-9) zz=0.0d0

              amp(1:6)=fieldbunch(1:6,iz,iy,iepho)

              apolh=
     &          amp(1)*conjg(vstokes(1,1))
     &          +amp(2)*conjg(vstokes(1,2))
     &          +amp(3)*conjg(vstokes(1,3))

              apolr=
     &          amp(1)*conjg(vstokes(2,1))
     &          +amp(2)*conjg(vstokes(2,2))
     &          +amp(3)*conjg(vstokes(2,3))

              apoll=
     &          amp(1)*conjg(vstokes(3,1))
     &          +amp(2)*conjg(vstokes(3,2))
     &          +amp(3)*conjg(vstokes(3,3))

              apol45=
     &          amp(1)*conjg(vstokes(4,1))
     &          +amp(2)*conjg(vstokes(4,2))
     &          +amp(3)*conjg(vstokes(4,3))

              stok1=dreal(apolr*conjg(apolr)+apoll*conjg(apoll))
              stok2=dreal(-stok1+2.0d0*apolh*conjg(apolh))
              stok3=dreal(2.0d0*apol45*conjg(apol45)-stok1)
              stok4=dreal(apolr*conjg(apolr)-apoll*conjg(apoll))

              rn(1)=real(amp(2)*conjg(amp(6))-amp(3)*conjg(amp(5)))
              rn(2)=real(amp(3)*conjg(amp(4))-amp(1)*conjg(amp(6)))
              rn(3)=real(amp(1)*conjg(amp(5))-amp(2)*conjg(amp(4)))
              rn=rn/norm2(rn)

c              fsum=max(1.0d0,dreal(fieldbunch(7,iz,iy,iepho)))
              write(lunebm,*)iepho,iz,iy,epho_u(iepho),zz,yy,
     &          dreal(amp(1)),
     &          dimag(amp(1)),
     &          dreal(amp(2)),
     &          dimag(amp(2)),
     &          dreal(amp(3)),
     &          dimag(amp(3)),
     &          dreal(amp(4)),
     &          dimag(amp(4)),
     &          dreal(amp(5)),
     &          dimag(amp(5)),
     &          dreal(amp(6)),
     &          dimag(amp(6)),
     &          stok1*specnor_si,stok2*specnor_si,stok3*specnor_si,stok4*specnor_si,
     &          dreal(fieldbunch(7,iz,iy,iepho)),
     &          rn
            enddo
          enddo
        enddo
        !close(lunebm)
      endif

      if (ianalytic.le.0) then

        if (kwigpho.eq.1) then
          open(newunit=lunflx,file='urad_phase.flx')
c        else
c          open(newunit=lunflx,file='urad_phase.flx',access='append')
        endif

        do iepho=1,nepho
          if (modepin.eq.0.and.npinz_u.ge.3.and.npiny_u.ge.3) then
            do isto=1,4
              iobs=0
              do iz=1,npinz_u
                do iy=1,npiny_u
                  iobs=iobs+1
                  iobph=iobs+nobsv_u*(iepho-1)
                  s(iz,iy)=stokes_u(isto,iobph)
                enddo
              enddo
              call util_spline_integral_2d(npinz_u,npiny_u,z,y,s,stosum(isto),kstat)
c              if (ianalytic.eq.0) then
c                print '(a55,2i5,5(1pe15.4))',"iepho,istok,epho,Stokes-Flux:",iepho,isto,
c     &            epho_u(iepho),stosum(isto)
c              endif
            enddo !isto
            if (nefold.eq.1) then
              write(lunflx,*)iepho,epho_u(iepho),stosum
            else
              write(lunflx,*)-kwigpho,ebeam,stosum
            endif
          else
            iobs=0
            stosum=0.0d0
            do iz=1,npinz_u
              do iy=1,npiny_u
                iobs=iobs+1
                iobph=iobs+nobsv_u*(iepho-1)
                stosum=stosum+stokes_u(1:4,iobph)
              enddo
            enddo
            if (nefold.eq.1) then
              write(lunflx,*)iepho,epho_u(iepho),stosum/nobsv_u*pinw*pinh
            else
              write(lunflx,*)-kwigpho,ebeam,stosum/nobsv_u*pinw*pinh
            endif
c            if (ianalytic.eq.0) then
c              do isto=1,4
c                print '(a55,2i5,5(1pe15.4))',"iepho,istok,epho,Stokes-Flux:",iepho,isto,epho_u(iepho),
c     &            stosum(isto)/nobsv_u*pinw*pinh
c              enddo
c            endif
          endif
        enddo
        !close(lunflx)

      endif

      if (ihbunch_u.gt.0) then
        if (kwigpho.eq.1) then
          open(newunit=lunbun,file='urad_phase.bun')
c        else
c          open(newunit=lunbun,file='urad_phase.bun',access='append')
        endif

        do iel=1,nelec_u/iabs(ihbunch_u)*nepho
          if(fbunch_u(21,iel).ne.0.0d0) then
            write(lunbun,*)fbunch_u(:,iel)
          endif
        enddo
        !close(lunbun)
      else if (ihbunch_u.lt.0) then
        if (kwigpho.eq.1) then
          open(newunit=lunbun,file='urad_phase.bun')
c        else
c          open(newunit=lunbun,file='urad_phase.bun',access='append')
        endif

        do iel=1,nobsv_u*nelec_u/iabs(ihbunch_u)*nephogam
          if(fbunch_u(21,iel).ne.0.0d0) then
            write(lunbun,*)fbunch_u(:,iel)
          endif
        enddo
        !close(lunbun)
      endif

      call  util_random_get_seed(irnsize,irnseed)

      open(newunit=lunseed,file='urad_phase.seeds',status='unknown')
      write(lunseed,*)irnsize
      do i=1,irnsize
        write(lunseed,*)i,irnseed(i)
      enddo
      flush(lunseed)
      !close(lunseed)

      !all util_break

      if (iwigner.gt.-5.and.iwigner.ne.0) then

        nz=NpinZprop
        ny=NpinYprop
        ntz=nzthewig
        nty=nythewig

        if (kwigpho.eq.1) then
          allocate(wig(nz,ny,ntz,nty),stat=kalloerr)
          if (iwigner.lt.0) then
            allocate(wigefold(nefold+1,nz,ny,ntz,nty,1),stat=kalloerr)
          else
            allocate(wigefold(nefold+1,nz,ny,ntz,nty,4),stat=kalloerr)
          endif
        endif

        !if (ianalytic.ge.0) then

        !all util_break
        if (ianalytic.eq.0) then
          if (ianalytico.ne.0) then
            deallocate(esourz,esoury,esourzy,esourzypol)
          endif
          allocate(esourz(nz,ny,nephogam),esoury(nz,ny,nephogam),esourzy(2,nz,ny),
     &      esourzypol(2,nz,ny,nephogam,4),
     &      stat=kalloerr)
        endif

        if (iwignofile.eq.0) then
          if (kwigpho.eq.nwigpho/2+1) then
            !all util_break
            open(newunit=lunwigw,file='urad_phase.wig')
c          else
c            open(newunit=lunwigw,file='urad_phase.wig',access='append')
          endif
        endif

        wigsum=0.0d0
        idone=1

        !print*
        !print*,"     Calculating Wigner Distributions"
        !print*

        !secin=secnds(0.0)

        do iepho=1,nepho

c          if (ifieldprop.ne.0) then
            iobs=0
            do iy=1,npinyprop
              do iz=1,npinzprop
                iobs=iobs+1
                iobph=iobs+npinzprop*npinyprop*(iepho-1)
                esourz(iz,iy,iepho)=aradprop_u(3,iobph)
                esoury(iz,iy,iepho)=aradprop_u(2,iobph)
               enddo
            enddo
c          endif

          wlen=wtoe1/epho_u(iepho)
          !all util_break

          kpola1=1
          kpola2=4

          if (iwigner.lt.0) then
            kpola1=-iwigner
            kpola2=kpola1
          endif

          do kpola=kpola1,kpola2

            !all util_break

            if (kpola.eq.1) then
              if (iwigner.eq.-2.or.iwigner.eq.-3.or.iwigner.eq.-4) cycle
              esourzy(1,:,:)=esourz(:,:,iepho)
              esourzy(2,:,:)=conjg(esourz(:,:,iepho))
            else if (kpola.eq.2) then
              if (iwigner.eq.-1.or.iwigner.eq.-3.or.iwigner.eq.-4) cycle
              esourzy(1,:,:)=esoury(:,:,iepho)
              esourzy(2,:,:)=conjg(esoury(:,:,iepho))
            else if (kpola.eq.3) then
              if (iwigner.eq.-1.or.iwigner.eq.-2.or.iwigner.eq.-4) cycle
              esourzy(1,:,:)=esourz(:,:,iepho)
              esourzy(2,:,:)=conjg(esoury(:,:,iepho))
            else if (kpola.eq.4) then
              if (iwigner.eq.-1.or.iwigner.eq.-2.or.iwigner.eq.-3) cycle
              esourzy(1,:,:)=esoury(:,:,iepho)
              esourzy(2,:,:)=conjg(esourz(:,:,iepho))
            endif

            call util_break
            esourzypol(:,:,:,iepho,kpola)=esourzy(:,:,:)

            call undulator_wigner_num(npinzprop,npinyprop,dzprop,dyprop,wtoe1/epho_u(iepho),
     &        esourzy,ntz,nty,thez,they,wig,curr,banwid)

            wigefold(kwigpho,:,:,:,:,kpola)=wig(:,:,:,:)

            if (nefold.gt.1.and.kwigpho.eq.nwigpho) then
              if (espread.eq.0.0d0) then
                wigefold(nefold+1,:,:,:,:,kpola)=wigefold(1,:,:,:,:,kpola)
              else
                if (nefold.le.3.or.nosplineefold.ne.0) then
                  do iwig=1,nwigpho
c                    g=exp(-((ebeammin+(iwig-1)*debeam-ebeammean)/deltae)**2/2.0d0)/sqrt(twopi1)/deltae
c                    g=1.0d0
c                    g=g/gsum*debeam
                    wigefold(nefold+1,:,:,:,:,kpola)=wigefold(nefold+1,:,:,:,:,kpola)+
     &                g(iwig)*debeam*wigefold(iwig,:,:,:,:,kpola)
                  enddo
                else
                  do ity=1,nty
                    do itz=1,ntz
                      do iy=1,ny
                        do iz=1,nz
                          do iwig=1,nwigpho
                            ee=ebeammin+(iwig-1)*debeam-ebeammean
c                            g=exp(-(ee/deltae)**2/2.0d0)/sqrt(twopi1)/deltae
                            w1000(iwig)=ee
                            v1000(iwig)=g(iwig)*wigefold(iwig,iz,iy,itz,ity,kpola)
                          enddo
                          call util_integral_spline(w1000,v1000,nwigpho,
     &                      wigefold(nefold+1,iz,iy,itz,ity,kpola))
                        enddo
                      enddo
                    enddo
                  enddo
                endif
              endif !(espread.eq.0.0d0)
            endif !(kwigpho.eq.nwigpho)

            wigvox=dzprop*dyprop*dthey*dthez  !??*4.0d0 ! Factor 4 due to change in integration vari.

            if (iwigcheck.ne.0.0d0) then
              wigflux=0.0d0
              fdwigmax=-1.0d30
              esourabsmax=maxval(abs(esourz))

              do iy=1,ny
                do iz=1,nz
                  fdwig(iz,iy)=0.0d0
                  do ity=1,nty
                    do itz=1,ntz
                      wigflux=wigflux+wig(iz,iy,itz,ity)*wigvox
                      buffz(itz)=wig(iz,iy,itz,ity)
                    enddo
                    call UTIL_integral_spline(thez,buffz,ntz,buffy(ity))
                  enddo
                  call UTIL_integral_spline(they,buffy,nty,fdwig(iz,iy))
                  if (fdwig(iz,iy).gt.fdwigmax) fdwigmax=fdwig(iz,iy)
                enddo
              enddo

              fdwigtztymax=0.0d0
              do ity=1,nty
                do itz=1,ntz
                  fdwigtzty(itz,ity)=0.0d0
                  do iy=1,ny
                    do iz=1,nz
                      buffz(iz)=wig(iz,iy,itz,ity)
                    enddo
                    call UTIL_integral_spline(zprop,buffz,nz,buffy(iy))
                  enddo
                  call UTIL_integral_spline(yprop,buffy,ny,fdwigtzty(itz,ity))
                  if (fdwigtzty(itz,ity).gt.fdwigtztymax) then
                    fdwigtztymax=fdwigtzty(itz,ity)
                    ktz=itz
                    kty=ity
                  endif
                enddo
              enddo

            endif !iwigcheck

            if (idone==1) then

c              if (iwigcheck.ne.0) then
c                print*,""
c                print*,"FdMaxAna, FdMaxAnaDist [1/mm**2]:",sngl(fdmaxana),sngl(fdmaxanadist)
c                print '(a55,5(1pe15.4))',"Totally integrated Wigner, Fd_max (esourz), FdWigMax:",
c     &            wigflux,esourabsmax**2*1.0d6*gspecnor,fdwigmax
c                print '(a55,5(1pe15.4))',"EsourAbsMax; WigMax:",esourabsmax,maxval(wig)
c                print*,""
c              endif

              !all util_break
              if (iwignofile.eq.0) then
                iz=0
                iy=1
                do iobs=1,nz*ny

                  iz=iz+1
                  if (iz.gt.nz) then
                    iz=1
                    iy=iy+1
                  endif

                  if (nefold.eq.1) then
                    do itz=1,ntz
                      do ity=1,nty
                        write(lunwigw,'(5i10,5(1pe15.6e3),i10,9(1pe15.6e3))')
     &                    kpola,iz,iy,itz,ity,
     &                    obsvprop_u(1,1),
     &                    yprop(iy),zprop(iz),they(ity)*1000.0d0,thez(itz)*1000.0d0,
     &                    iepho,epho_u(iepho),
     &                    dreal(esourzy(1,iz,iy)),dimag(esourzy(1,iz,iy)),
     &                    dreal(esourzy(2,iz,iy)),dimag(esourzy(2,iz,iy)),
     &                    wig(iz,iy,itz,ity),g(iepho)/gsum
                      enddo
                    enddo
                  else if (kwigpho.eq.nwigpho/2+1) then
                    !all util_break
                    do itz=1,ntz
                      do ity=1,nty
                        write(lunwigw,'(5i10,5(1pe15.6e3),i10,9(1pe15.6e3))')
     &                    kpola,iz,iy,itz,ity,
     &                    obsvprop_u(1,1),
     &                    yprop(iy),zprop(iz),they(ity)*1000.0d0,thez(itz)*1000.0d0,
     &                    -kwigpho,ebeam,
     &                    dreal(esourzy(1,iz,iy)),dimag(esourzy(1,iz,iy)),
     &                    dreal(esourzy(2,iz,iy)),dimag(esourzy(2,iz,iy)),
     &                    wig(iz,iy,itz,ity),g(kwigpho)/gsum
                      enddo
                    enddo
                  endif

                enddo
              endif !iwignofile

            endif !idone

c              flush(lunwigw)
            !all util_break

            if (ianalytic.ne.0) exit

          enddo !kpola

        enddo !iepho

        !secout=secnds(0.0)
        !print*,"     Seconds used:",secout-secin

        !if (iwignofile.eq.0) close(lunwigw)

        !endif !ianalytic

      endif !iwigner

      !all util_break
      if (iwigcheck.ne.0) then

        if (iwignofile.eq.0) then

          open(newunit=lunwigr,file='urad_phase.wig')

          read(lunwigr,'(a)') cline
          read(cline(3:),*) nz,ny,ntz,nty,nephogam

          deallocate(thez,stat=ierr)
          deallocate(they,stat=ierr)
          deallocate(yprop,stat=ierr)
          deallocate(zprop,stat=ierr)
          deallocate(epho_u,stat=ierr)
          deallocate(fdwig,fdwigtzty,stat=ierr)

          allocate(thez(ntz),they(nty),fdwig(nz,ny),fdwigtzty(ntz,nty),yprop(ny),zprop(nz),
     &      epho_u(nepho))

          do iepho=1,nepho
            iz=0
            iy=1
            do iobs=1,nz*ny

              iz=iz+1
              if (iz.gt.nz) then
                iz=1
                iy=iy+1
              endif

              do itz=1,ntz
                do ity=1,nty
                  read(lunwigr,*)
     &              kpola,mz,my,mtz,mty,
     &              obsvprop_u(1,1),
     &              yprop(iy),zprop(iz),they(ity),thez(itz),
     &              kepho,epho_u(kepho),
     &              ezr,ezi,eyr,eyi,
     &              wig(iz,iy,itz,ity),fdwig(iz,iy),fdwigtzty(itz,ity)
                enddo
              enddo
            enddo
          enddo

          !close(lunwigr)

        endif !iwignofile
        !all util_break
        !print*
c        print*,"FdWigMax, FdWigMax/FdMaxAna",
c     &    sngl(fdwigmax),sngl(fdwigmax*1.0d-6/fdmaxana)

c        print*,"FdWigTzTyMax, FdWigTzTyMax/FdMaxAna",
c     &    sngl(fdwigtztymax*1.0d-6),
c     &    sngl(fdwigtztymax*1.0d-12/fdmaxana)

        !print*

        wigvox=dzprop*dyprop*dthey*dthez

        !all util_break

        wigvox=dzprop*dyprop/pinx**2
        wigvox=1.0d0
        wigvox=dyprop*dzprop*dthez*dthey

        !print*
        !print*,"pinx,wigvox:",pinx,wigvox
        !print*,"dzprop,dyprop",dzprop,dyprop
        !print*,"dthez,dthey:",dthez,dthey
        !print*,"dzpin,dypin:",dzpin,dypin
        !print*

        wigfluxin=0.0d0
        wigfluxincut=0.0d0
        wigcenmax=0.0d0
        wigmin=1.0d30
        nwigcenhit=0

        !do i=1,nwigpho
        do ity=1,nty
          yp=they(ity)
          do itz=1,ntz
            zp=thez(itz)
            do iy=1,ny
              yob=yprop(iy)+yp*pinx
              if (yob.gt.ymax+eps.or.yob.lt.ymin-eps) cycle
              if (abs(yob).lt.eps) yob=0.0d0
              do iz=1,nz
                zob=zprop(iz)+zp*pinx
                if (zob.gt.zmax+eps.or.zob.lt.zmin-eps) cycle
                if (abs(zob).lt.eps) zob=0.0d0
                w=wig(iz,iy,itz,ity)*wigvox
                if (zob.ge.pinz-dzpin/2.0d0.and.zob.lt.pinz+dzpin/2.0d0
     &              .and.
     &              yob.ge.piny-dypin/2.0d0.and.yob.lt.piny+dypin/2.0d0) then
                  nwigcenhit=nwigcenhit+1
                  wigcenmax=wigcenmax+w
                endif
                wigfluxin=wigfluxin+w
                if (wigzcut.gt.0.0d0.and.abs(zob).gt.wigzcut) cycle
                if (wigycut.gt.0.0d0.and.abs(yob).gt.wigycut) cycle
                wigfluxincut=wigfluxincut+w
                nwigincut=nwigincut+1
                if (w.lt.wigmin) wigmin=w
c                  if (iz.eq.nz/2+1.and.iy.eq.ny/2+1) then
              enddo
            enddo
          enddo
        enddo
        !enddo

        !print*
        !print*,"WigMin, WigCenMax, nWigCenHit:",sngl(WigMin), sngl(WigCenMax), nWigCenHit
        !print*

        if (kwigpho.eq.1) then
          open(newunit=lunwck,file='urad_phase.wck')
c        else
c          open(newunit=lunwck,file='urad_phase.wck',access='append')
        endif

        !do i=1,nwigpho
        do ity=1,nty
          yp=they(ity)
          do itz=1,ntz
            zp=thez(itz)
            do iy=1,ny
              yob=yprop(iy)+yp*pinx
              if (yob.gt.ymax+eps.or.yob.lt.ymin-eps) cycle
              if (abs(yob).lt.eps) yob=0.0d0
              do iz=1,nz
                zob=zprop(iz)+zp*pinx
                if (zob.gt.zmax+eps.or.zob.lt.zmin-eps) cycle
                if (abs(zob).lt.eps) zob=0.0d0
c                  if (wig(iz,iy,itz,ity).gt.0.0d0) then
                if (wigzcutw.gt.0.0d0.and.abs(zob).gt.wigzcutw) cycle
                if (wigycutw.gt.0.0d0.and.abs(yob).gt.wigycutw) cycle
                write(lunwck,*)iy,iz,ity,itz,pinx,yob,zob,wig(iz,iy,itz,ity)*wigvox
c                  endif
              enddo
            enddo
          enddo
        enddo
        !enddo

        !close(lunwck)

c        print*,"WigFlux, WigFluxIn, Ratio:",
c     &    sngl(WigFlux),sngl(WigFluxIn),sngl(Wigflux/wigfluxin)
c        print*,"WigFlux, WigFluxInCut, Ratio:",
c     &    sngl(WigFlux),sngl(WigFluxInCut),sngl(Wigflux/wigfluxincut)
c        print*,"WigFluxInCut/FdMaxAnaDist",sngl(WigFluxInCut/FdMaxAnaDist)
c        print*,"WigFluxInCut/(WigZcut*WigYcut*(WigZcut/PinX)*(WigYcut/PinX)), dito/FdMaxAnaDist:",
c        WigFluxInCut/(WigZcut*WigYcut*(WigZcut/PinX)*(WigYcut/PinX)),
c        WigFluxInCut/(WigZcut*WigYcut*(WigZcut/PinX)*(WigYcut/PinX))/FdMaxAnaDist

        open(newunit=lunwflx,file='urad_phase.wflx')
        write(lunwflx,'(4(1pe15.6),i8,a80)')
     &    wigflux,wigfluxin,wigfluxincut,wigfluxincut/fdmaxanadist,nwigincut,
     &    ' !wigflux, wigfluxin, wigfluxincut, dito/FdmaxAnaDist, nwigincut'
        write(lunwflx,'(3(1pe15.6),a60)')
     &    fdmaxanadist,fdwigmax,fdwigtztymax/pinx**2/1.0d6,
     &    ' !FdMaxAnaDist,fdwigmax,fdwigtztymax/pinx**2'
        write(lunwflx,'(3(1pe15.6),i8,a60)')
     &    WigMin,WigCenMax, wigvox,nWigCenHit,
     &    ' !WigMin,WigCenMax, wigvox,nWigCenHit'
        w0000=wig(npinzprop/2+1,npinyprop/2+1,nzthewig/2+1,nythewig/2+1)
        write(lunwflx,'(3(1pe15.6),a60)')
     &    w0000,w0000*wigvox,w0000*wigvox/fdmaxanadist,
     &    ' !W0000, W0000*wigvox, w0000*wigvox/FdMaxAnaDist'
        write(lunwflx,'(2(1pe15.6),a60)')
     &    wigzcut,wigycut,' !WigZcut, WigYcut'
        write(lunwflx,'(2(1pe15.6),a60)')
     &    wigzcutw,wigycutw,' !WigZcutW, WigYcutW'
        !close(lunwflx)

      endif !iwigner

      if (ktime.eq.1) then
        call util_zeit_kommentar_delta(6,'Done',0)
      endif

c      if (ianalytic.le.0) then
c        print*,''
c        print*,"icbrill, Ez-field, S0:",icbrill,
c     &    sngl(abs(arad_u(3,icbrill))),
c     &    sngl(stokes_u(1,icbrill))
c      endif

c      print*,''
c      print*,"icbrillprop, Ez-field_prop, S0_prop:",icbrillprop,
c     &  sngl(abs(aradprop_u(3,icbrillprop))),
c     &  sngl(stokesprop_u(1,icbrillprop))

      if (kwigpho.lt.nwigpho) then
        ebeam=ebeam+debeam
        gamma=ebeam/emassg1
        goto 1
      endif

      if (iwigner.ne.0) then
        open(newunit=lunwige,file='urad_phase.wge')
        iz=0
        iy=1
        do iobs=1,nz*ny

          iz=iz+1
          if (iz.gt.nz) then
            iz=1
            iy=iy+1
          endif

          if (nefold.eq.1) then
            do iepho=1,nepho
              do itz=1,ntz
                do ity=1,nty
                  write(lunwige,'(5i10,5(1pe15.6e3),i10,9(1pe15.6e3))')
     &              kpola,iz,iy,itz,ity,
     &              obsvprop_u(1,1),
     &              yprop(iy),zprop(iz),they(ity)*1000.0d0,thez(itz)*1000.0d0,
     &              iepho,epho_u(iepho),
     &              wig(iz,iy,itz,ity)
                enddo
              enddo
            enddo
          else
            do kpola=kpola1,kpola2
              do itz=1,ntz
                do ity=1,nty
                  write(lunwige,'(5i10,5(1pe15.6e3),i10,9(1pe15.6e3))')
     &              kpola,iz,iy,itz,ity,
     &              obsvprop_u(1,1),
     &              yprop(iy),zprop(iz),they(ity)*1000.0d0,thez(itz)*1000.0d0,
     &              -kwigpho-1,ebeammean,
     &              wigefold(nefold+1,iz,iy,itz,ity,kpola)
                enddo
              enddo
            enddo
          endif

        enddo

        open(newunit=lunwige,file='urad_phase.efl')

        do iepho=1,nepho
          do kpola=kpola1,kpola2

            iz=0
            iy=1
            do iobs=1,nz*ny

              iz=iz+1
              if (iz.gt.nz) then
                iz=1
                iy=iy+1
              endif

              do itz=1,ntz
                do ity=1,nty
                  write(lunwige,'(5i10,5(1pe15.6e3),i10,9(1pe15.6e3))')
     &              kpola,iz,iy,itz,ity,
     &              obsvprop_u(1,1),
     &              yprop(iy),zprop(iz),they(ity)*1000.0d0,thez(itz)*1000.0d0,
     &              -kwigpho-1,ebeammean,
     &              dreal(esourzypol(1,iz,iy,iepho,kpola)),dimag(esourzypol(1,iz,iy,iepho,kpola)),
     &              dreal(esourzypol(2,iz,iy,iepho,kpola)),dimag(esourzypol(2,iz,iy,iepho,kpola))
                enddo
              enddo

            enddo
          enddo
        enddo
        !close(lunwige)

      endif

      print*,' '
      print*,' '

      end
