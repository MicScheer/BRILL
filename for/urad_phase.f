*CMZ :          02/11/2026  12.48.43  by  Michael Scheer
*CMZ :  4.03/00 08/09/2026  12.41.50  by  Michael Scheer
*CMZ :  4.02/01 31/08/2026  07.37.54  by  Michael Scheer
*CMZ :  4.02/00 13/09/2025  10.16.17  by  Michael Scheer
*CMZ :  4.01/07 13/08/2024  10.11.51  by  Michael Scheer
*CMZ :  4.01/05 26/04/2024  10.49.56  by  Michael Scheer
*CMZ :  4.01/04 28/12/2023  15.30.57  by  Michael Scheer
*CMZ :  4.01/02 12/05/2023  17.13.05  by  Michael Scheer
*CMZ :  4.01/00 21/02/2023  16.51.29  by  Michael Scheer
*-- Author : Michael Scheer
      subroutine urad_phase(
     &  mthreads,nelec,noranone,icohere,modebunch,bunchlen,bunchcharge,ihbunch,
     &  perlen,shift,nper,beffv,beffh,
     &  ebeam,curr,step,nlpoi,
     &  pincen,pinw,pinh,npiny,npinz,modepin,modesphere,
     &  nepho,ephmin,ephmax,banwid,
     &  xbeta,betah,alphah,betav,alphav,espread,emith,emitv,
     &  disph,dispph,dispv,disppv,
     &  modeph,pherror,phgshift,modewave
     &  )

c    Calculates stokes_u, arad_u, and fieldbunch on the mm scale

      use omp_lib
      use uradphasemod

      implicit none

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
c+seq,uservar.

      double complex :: rea(3),expsh,esour(max(npinz_u,npinzprop_u),max(npiny_u,npinyprop_u))

      double precision
     &  perlen,shift,ebeam,curr,step,banwid,
     &  pincen(3),pinw,pinh,betah,alphah,betav,alphav,
     &  ephmin,ephmax,beffv,beffh,pherror,phgshift,espread,emith,emitv,
     &  disph,dispph,dispv,disppv,y,z,dy,dz,ymin,zmin,bunchlen,bunchcharge,
     &  xbeta,df,xx,yy,zz,r,xn,yn,zn,h2
     &  ,ajj,enor,fdmax,flux

      integer :: ktime=0,ical=0,
     &  npiny,npinz,nper,nepho,mthreads,nelec,icohere,ihbunch,i,nlpoi,
     &  modeph,modepin,modesphere,modebunch,iy,iz,iobsv,noranone,modewave,
     &  icbrill,iobs,iobfr,ifrq,kalloerr,nobsv

      save ical

      if (ktime.eq.1) call util_zeit_kommentar_delta(6,'Entered urad_phase',1)

      nobsv=npinz*npiny

c      if (modepin.ne.0.and.nelec.eq.1) then
c        print*,""
c        print*,"        *** Warning in urad_phase: Nelec = 1 and ModePin = 1"
c        print*,""
c      endif

      ebeam_u=ebeam
      gamma_u=ebeam_u/emassg1

      if (ical.eq.0) then

        mthreads_u=mthreads

        if (modewave.ne.0) then
          npinzo_u=npinz
          npinyo_u=npiny
        endif

        if (modewave.eq.1) then
          allocate(electrons_u(5*nelec))
        endif

        nelec_u=nelec
        noranone_u=noranone
        icohere_u=icohere
        modebunch=modebunch_u
        bunchlen_u=bunchlen
        bunchcharge_u=bunchcharge
        ihbunch_u=ihbunch

        perlen_u=perlen/1000.0d0
        shift_u=shift/1000.0d0
        nper_u=nper
        beffv_u=beffv
        beffh_u=beffh

        step_u=step/1000.0d0
        nstep_u=max(1,nint(perlen_u/step_u))

        curr_u=curr

        pincen_u=pincen/1000.0d0
        pinw_u=pinw/1000.0d0
        pinh_u=pinh/1000.0d0
        npiny_u=npiny
        npinz_u=npinz
        modepin_u=modepin

        ephmin_u=ephmin
        ephmax_u=ephmax
        banwid_u=banwid
        nepho_u=nepho

        npiny_u=max(1,npiny_u)
        npinz_u=max(1,npinz_u)

        nlpoi_u=nlpoi
        phgshift_u=phgshift

        nobsv_u=npiny_u*npinz_u
c        if (ifieldprop_u.ne.0) then
          allocate(arad_u(6,nobsv_u*nepho_u))
c        endif

c        if (modepin.ne.1) then
          nobsv_u=npiny_u*npinz_u
c        else
        if (abs(modepin).eq.1) then
          if (phgshift.ne.0.0d0) then
            print*,"        *** Warning in urad_phase: For this Monte-Carlo mode, PHGSHIFT must be 0.0 ***"
            print*,"        *** PHGSHIFT set 0.0 ***"
            phgshift=0.0d0
          endif
c          npinz_u=1
c          npiny_u=1
c          nobsv_u=1
        endif

c        if (ifieldprop_u.eq.0) then
c          allocate(arad_u(6,nobsv_u*nepho_u))
c        endif

        allocate(epho_u(nepho),obsv_u(3,nobsv_u),
     &    specpow_u(nobsv_u),
     &    stokes_u(4,nobsv_u*nepho_u),pow_u(nobsv_u),nrad_u(nobsv_u+1))
        nrad_u=0

        !all util_break
        if (ihbunch_u.gt.0) then
          deallocate(fbunch)
          allocate(fbunch_u(41,nelec_u/ihbunch_u*nepho_u),stat=kalloerr)
          if (kalloerr.ne.0) then
              print*,'*** Error in urad_phase: Could not allocate fbunch_u(41,nelec_u/ihbunch_u*nepho_u)'
              print*,'*** Please check IHBUNCH ***'
              stop
          endif
          fbunch_u=0.0d0
        else if (ihbunch_u.lt.0) then
          allocate(fbunch_u(41,nobsv_u*nelec_u/(-ihbunch_u)*nepho_u),stat=kalloerr)
          if (kalloerr.ne.0) then
            print*,'*** Error in urad_phase: Could not allocate fbunch_u(41,nobsv_u*nelec_u/(-ihbunch_u)*nepho_u)'
            print*,'*** Please check IHBUNCH ***'
            stop
          endif
          fbunch_u=0.0d0
        endif

      else !ical

        if (ihbunch_u.ne.0) deallocate(fbunch)

        if (ihbunch_u.gt.0) then
          deallocate(fbunch)
          allocate(fbunch_u(41,nelec_u/ihbunch_u*nepho_u),stat=kalloerr)
          if (kalloerr.ne.0) then
              print*,'*** Error in urad_phase: Could not allocate fbunch_u(41,nelec_u/ihbunch_u*nepho_u)'
              print*,'*** Please check IHBUNCH ***'
              stop
          endif
          fbunch_u=0.0d0
        else if (ihbunch_u.lt.0) then
          allocate(fbunch_u(41,nobsv_u*nelec_u/(-ihbunch_u)*nepho_u),stat=kalloerr)
          if (kalloerr.ne.0) then
            print*,'*** Error in urad_phase: Could not allocate fbunch_u(41,nobsv_u*nelec_u/(-ihbunch_u)*nepho_u)'
            print*,'*** Please check IHBUNCH ***'
            stop
          endif
          fbunch_u=0.0d0
        endif

      endif !ical

      stokes_u=0.0d0
      specpow_u=0.0d0
      arad_u=(0.0d0,0.0d0)
      pow_u=0.0d0

      if (npiny_u.eq.1) then
        dy=0.0d0
        ymin=pincen_u(2)
      else
        dy=pinh_u/(npiny_u-1)
        ymin=pincen_u(2)-pinh_u/2.0d0
      endif

      if (npinz_u.eq.1) then
        dz=0.0d0
        zmin=pincen_u(3)
      else
        dz=pinw_u/(npinz_u-1)
        zmin=pincen_u(3)-pinw_u/2.0d0
      endif

      iobsv=0
      y=ymin-dy
      do iy=1,npiny_u
        y=y+dy
        z=zmin-dz
        if (abs(y).le.1.0d-15) y=0.0d0
        do iz=1,npinz_u
          iobsv=iobsv+1
          z=z+dz
          if (abs(z).le.1.0d-15) z=0.0d0
          obsv_u(1,iobsv)=pincen_u(1)
          obsv_u(2,iobsv)=y
          obsv_u(3,iobsv)=z
          if (modesphere.ne.0) then
            !all util_break
            xx=obsv_u(1,iobsv)
            yy=obsv_u(2,iobsv)
            zz=obsv_u(3,iobsv)
c            r=sqrt(xx*xx+yy*yy+zz*zz)
            h2=(zz**2+yy**2)/xx**2
            if (h2.lt.0.01) then
c              r=xx*(1.0d0+h2/2.0d0-h2**2/8.0d0)
              r=xx*(1.0d0+(((((-0.0205078125D0*h2+0.02734375D0)*h2
     &      -0.0390625D0)*h2+0.0625D0)*h2-0.125D0)*h2+0.5D0)*h2)
            else
              r=xx*(1.0d0+sqrt(1.0d0+h2))
            endif
            xn=xx/r
            yn=yy/r
            zn=zz/r
            obsv_u(1,iobsv)=xn*xx
            obsv_u(2,iobsv)=yn*xx
            obsv_u(3,iobsv)=zn*xx
          endif
        enddo
      enddo

      nepho_u=max(1,nepho_u)

      if (nepho_u.gt.1) then
        df=(ephmax-ephmin)/(nepho_u-1)
        do i=1,nepho_u
          epho_u(i)=ephmin+(i-1)*df
        enddo
      else
        epho_u(1)=(ephmin+ephmax)/2.0d0
      endif

      xbeta_u=xbeta
      betah_u=betah
      alphah_u=alphah
      betav_u=betav
      alphav_u=alphav
      emith_u=emith
      emitv_u=emitv
      disph_u=disph
      dispph_u=dispph
      dispv_u=dispv
      dispph_u=disppv
      espread_u=espread

      modeph_u=modeph
      pherror_u=pherror

c     urad_amprep calculates stokes_u and arad_u on the m scale
      call urad_amprep(modewave)

      nrad_u(nobsv+1)=sum(nrad_u(1:nobsv))

      !allutil_break

      stokes_u=stokes_u/1.0d6 ! photons/mm**2

      if (ihbunch.ne.0) then
        fbunch_u(4:14,:)=fbunch_u(4:14,:)*1000.0d0 ! mm
        fbunch_u(17:19,:)=fbunch_u(17:19,:)*1000.0d0 ! mm
        fbunch_u(22:26,:)=fbunch_u(22:26,:)/1.0d6 ! 1/mm**2
        fbunch_u(30:41,:)=fbunch_u(30:41,:)/1.0d3 ! 1/mm
      endif

      icbrill=nobsv_u/2+1
      if (abs(phgshift).eq.9999.0d0) then
        do ifrq=1,nepho
          iobfr=icbrill+nobsv_u*(ifrq-1)
          rea(1:2)=(0.0d0,0.0d0)
          rea(3)=arad_u(3,iobfr)
          if (abs(rea(3)).ne.0.0d0) then
            expsh=rea(3)/abs(rea(3))*1.0d3
          else
            expsh=1.0d3
          endif
          if (phgshift.eq.-9999.0d0) expsh=expsh*cdexp(dcmplx(0.0d0,-pi1/2.0d0))
          DO iobs=1,nobsv_u
            iobfr=iobs+nobsv_u*(ifrq-1)
            arad_u(1:6,iobfr)=arad_u(1:6,iobfr)/expsh
          enddo
        enddo
      else if (phgshift.ne.0.0d0) then
        expsh=cdexp(dcmplx(0.0d0,phgshift))*1.0d3
        arad_u=arad_u/expsh
      else
        arad_u=arad_u/1.0d3
      endif

c      pincen_u=pincen_u*1000.0d0
c      pinw_u=pinw_u*1000.0d0
c      pinh_u=pinh_u*1000.0d0
c      obsv_u=obsv_u*1000.0d0

c      if (modewave.ne.0) call util_zeit_kommentar(6,'Leaving urad_phase')
      if (ktime.eq.1) call util_zeit_kommentar_delta(6,'Leaving urad_phase',0)

      ical=1
      end
