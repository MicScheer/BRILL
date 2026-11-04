*CMZ :  4.01/05 04/01/2024  09.27.11  by  Michael Scheer
*CMZ :  4.01/04 09/12/2023  14.20.32  by  Michael Scheer
*-- Author :    Michael Scheer   02/12/2023
      subroutine urad_spline_alt(park,perl,nper,gam)
      implicit none

*KEEP,CMPARA.

      INTEGER LIDIMP,NOMDIMP,IBFDIM4P,IBFDIM2P,NXPANP,NYPANP
      INTEGER NBTABP,NDMASHZP,NDMASHYP,MAXFOUR,NFOURD

      INTEGER NWMAXP,NDFREQP,NDOBSVP,NDARGUP,NDWSOUP
      INTEGER NGCOEFP,NDOBSVZP,NDOBSVYP,NSPLINEP,NDPOLP,NDSPARP

      INTEGER N3DPOIP,N2DHPOIP,NPHPOIP


      PARAMETER (LIDIMP=501)    ! MAX. NUMBER OF SOURCES
      PARAMETER (NDPOLP=101)    ! MAX. NUMBER OF POLES
                                ! IN SR BEAMPOW POLES MAY BE SPLITTED, I.E.
                                ! NUMBER OF POLES ARE NOT NUMBER OF
                                ! HARDWAREPOLES
      !
      PARAMETER (NWMAXP=2**15)    !NUMBER OF POINTS OF REFERENCE ORBIT
      PARAMETER (NDFREQP=1100001)    !NUMBER OF FREQUENCES FOR SPECTRUM-CALCULATION
      PARAMETER (NDSPARP=1024)   !TO HAVE SOME SPARE IN BUFFER
      PARAMETER (NDWSOUP=NDSPARP+1024)!NUMBER OF STEPS PER SOURCE OF
                                      !(MINI-TRAJEKTORY)
               !SEE ALSO PARAMETER NBADDP IN SOURCE.CMN
               !FOR INTEGRATION BUFFER IN SR SPECTRUM
      !
      PARAMETER (NDARGUP=NDSPARP+1024)!NUMBER OF INTEGRATION STEPS PER SOURCE
                                      !MUST BE LOWER OR EQUAL NDWSOUP
      !
      PARAMETER (NDOBSVZP=2048)    !NUMBER OF OBSERVATION POINTS IN Z-DIRECTION
      ! SAME FOR Z AND Y, OR PROBLEMS...
      PARAMETER (NDOBSVYP=NDOBSVZP)    !NUMBER OF OBSERVATION POINTS IN Y-DIRECTION
      PARAMETER (NDOBSVP=NDOBSVZP*NDOBSVYP) !NUMBER OF OBSERVATION POINTS
      PARAMETER (NSPLINEP=NDOBSVZP+NDOBSVYP)!FOR SR FSPLINE

      PARAMETER (NGCOEFP=32)         !NUMBER FOURIER COEFFICIENT FOR GAUSSIAN FOR
      !                                !FOLDING PROCEDURE
      PARAMETER (NDMASHZP=NDOBSVZP/2)   !NUMBER OF ADJACENT MASHES FOR FOLDING
      PARAMETER (NDMASHYP=NDOBSVYP/2)   !NUMBER OF ADJACENT MASHES FOR FOLDING

      PARAMETER(MAXFOUR=2**15)  !NUMBER OF FOURIER COEFFICIENTS FOR B-FIELD
      PARAMETER (NFOURD=2*MAXFOUR) !NUMBER OF FOURIER COEFFICIENTS FOR SR FOURWLS

      INTEGER NBMESSXP,NBMESSYP,NBMESSZP
      PARAMETER (NBMESSXP=3,NBMESSYP=3,NBMESSZP=3)

      PARAMETER(N3DPOIP=NBMESSXP*NBMESSYP*NBMESSZP) !NUMBER DATA POINTS FOR BPOLY3D
      PARAMETER(N2DHPOIP=NBMESSXP*NBMESSYP*NBMESSZP) !NUMBER DATA POINTS FOR BPOLY3D
      PARAMETER(NPHPOIP=NBMESSXP*NBMESSYP*NBMESSZP) !NUMBER DATA POINTS FOR BPOLY3D

      INTEGER NLIOBFRP,NOBFRP,NLIFRP,NLIOBZP,NLIOBP
      INTEGER ILIOB,ILIOBFR,IOBFR,ILIOBZ,ILIFR,IFROB
        PARAMETER (NLIOBFRP=600000)  !GENERAL DIMENSION OF SPECTRUM ARRAYS
      PARAMETER (NLIOBP=NLIOBFRP)
      PARAMETER (NLIOBZP=NLIOBFRP)
      PARAMETER (NOBFRP=NLIOBFRP)
      PARAMETER (NLIFRP=NLIOBFRP)

C------------ OLD STUFF (??) --------------------------------

      PARAMETER (NOMDIMP=1)   ! MAX. ANZAHL VON FREQUENZEN IM SPEKTRUM
      PARAMETER (IBFDIM4P=1)    ! BUFFER GROESSE FUER RBUFF4,IBUFF4
      PARAMETER (IBFDIM2P=8)    ! BUFFER GROESSE FUER RBUFF2
      PARAMETER (NXPANP=1)      ! PANDIRA X-DIMENSION
      PARAMETER (NYPANP=1)      ! PANDIRA Y-DIMENSION
      PARAMETER (NBTABP=2**14+2**13)   ! BTAB DIMENSION

c20180509      REAL*4 RBUFF4(4,IBFDIM4P)
c      REAL*4 RBUFF2(2,IBFDIM2P)
c      INTEGER IBUFF4(4,IBFDIM4P)
c      INTEGER IBUFF2(2,IBFDIM2P)
c      EQUIVALENCE (RBUFF4(1,1),IBUFF4(1,1)),(RBUFF2(1,1),IBUFF2(1,1))
c      COMMON/BUFCOM/RBUFF4,RBUFF2,ILIOB,ILIOBFR,IOBFR,ILIOBZ,ILIFR,IFROB
*KEEP,OBSERV.


      DOUBLE PRECISION PINCEN(3),PINW,PINH,pinr,pinrad,
     &  OBSVDZ,OBSVDY,OBS1X,OBS1Y,OBS1Z,OBSVDR,OBSVDPHI
     &  ,pinhsc,pinwsc,rpinsph

      INTEGER NOBSV,NOBSVZ,NOBSVY,MPINZ,MPINY,MPINR,MPINPHI
     &  ,mpinyorig,mpinzorig
      INTEGER MOBSV,MOBSVZ,MOBSVY,MEDGEZ,MEDGEY
      INTEGER MMEDGEZ,MMEDGEY,IRFILOB,MEDGER
     &  ,IPBRILL,ICBRILL
     &  ,NOBSVRPHI,NOBSVR,NOBSVPHI
     &  ,MOBSVRPHI,MOBSVR,MOBSVPHI,IQUADPHI

      COMMON/OBSERV/OBSVDZ,OBSVDY,OBS1X,OBS1Y,OBS1Z
     &  ,PINCEN,PINW,PINH,pinr,pinrad,OBSVDR,OBSVDPHI
     &  ,pinhsc,pinwsc
     &  ,rpinsph
     &  ,NOBSV,NOBSVZ,NOBSVY,MPINZ,MPINY,MPINR,MPINPHI
     &  ,mpinyorig,mpinzorig
     &  ,MOBSV,MOBSVZ,MOBSVY,MEDGEZ,MEDGEY
     &  ,MMEDGEZ,MMEDGEY,IRFILOB,MEDGER
     &  ,NOBSVRPHI,NOBSVR,NOBSVPHI
     &  ,MOBSVRPHI,MOBSVR,MOBSVPHI
     &  ,IPBRILL,ICBRILL,IQUADPHI

      NAMELIST/PINHOLE/PINCEN,MPINZ,MPINY,MPINR,MPINPHI,OBSVDR,OBSVDPHI,
     &  PINW,PINH,pinr,pinrad,MEDGEZ,MEDGEY
     &  ,MMEDGEZ,MMEDGEY,IRFILOB,OBS1X,OBS1Y,OBS1Z,OBSVDZ,OBSVDY
     &  ,IPBRILL,IQUADPHI
     &  ,pinhsc,pinwsc
     &  ,rpinsph
*KEEP,FREQS.
      CHARACTER(65) ABSCOM,EFFCOM

      INTEGER NFREQ,NINTFREQ,IFILTER,IFILMUL,IEFFI,IHFIL
     &         ,NFREQEP,NFREQEM
     &         ,NFREQ0,NFREQ0M,NFREQ0P

C260194 {
      DOUBLE PRECISION WELLEN(NDFREQP),WELLENC,WELLENCF
C260194 }

      DOUBLE PRECISION FREQ(NDFREQP),ABSMU(NDFREQP),ABSMUTOT(NDFREQP),
     &  FREQLOW,FREQHIG,ABSTHI,ABSDEN
      DOUBLE PRECISION EXPMU(NDFREQP),FREQC,FREQCF,SPECCUT
     &        ,ABSMUEN(NDFREQP),AREAM2,FRSCALE,EFF(NDFREQP)

      COMMON/FREQSC/
     &         WELLEN,WELLENC,WELLENCF
     &        ,FREQ,ABSMU,ABSMUTOT,FREQLOW,FREQHIG,ABSTHI,ABSDEN
     &        ,EXPMU,FREQC,FREQCF,SPECCUT
     &        ,ABSMUEN,AREAM2,FRSCALE,EFF
     &        ,NFREQ,NINTFREQ,IFILTER,IFILMUL,IEFFI,IHFIL
     &        ,NFREQEP,NFREQEM
     &        ,NFREQ0,NFREQ0M,NFREQ0P
     &        ,ABSCOM,EFFCOM

      NAMELIST/FREQN/FREQLOW,FREQHIG,NINTFREQ,ABSTHI,AREAM2
     &               ,IHFIL,IFILTER,IFILMUL,IEFFI,FREQC,FREQCF,SPECCUT,FRSCALE
*KEND.
c+seq,uservar.
*KEEP,PHYCON.
      DOUBLE PRECISION
     &  CLIGHT1,CGAM1,CQ1,alpha1,
     &  dnull1,done1,sqrttwopi1,
     &  EMASSG1,EMASSE1,ECHARGE1,EMASSKG1,EPS01,ERAD1,
     &  GRARAD1,
     &  HBAR1,HBAREV1,HPLANCK1,
     &  PI1,POL1CON1,POL2CON1,
     &  RADGRA1,rmu01,rmu04pi1,
     &  TWOPI1,HALFPI1,
     &  WTOE1,gaussn1,cK934,powcon1,ecdipev1,ecdipkev1

      COMMON/PHYCON1/
     &  CLIGHT1,CGAM1,CQ1,alpha1,
     &  dnull1,done1,sqrttwopi1,
     &  EMASSG1,EMASSE1,ECHARGE1,EMASSKG1,EPS01,ERAD1,
     &  GRARAD1,
     &  HBAR1,HBAREV1,HPLANCK1,
     &  PI1,POL1CON1,POL2CON1,
     &  RADGRA1,rmu01,rmu04pi1,
     &  TWOPI1,HALFPI1,
     &  WTOE1,gaussn1,cK934,powcon1,ecdipev1,ecdipkev1
*KEND.

      double complex :: ay,az,zi=(0.0d0,1.0d0),expom

      double precision park,perl,gam,beta0,betx,bety,betz,om,wlen1,eharm1,
     &  tharm1,tperl,Tu,zp,t,dt,tk,x,y,z,s,xk,xkx,x0,dx,v0,obs(3),yp,
     &  rnnb(3),rnx,rny,rnz,r,azr,azi,ayr,ayi,eyr,eyi,ezr,ezi,h2

      double precision amp(5,10000),dtdx(10000),
     &  tspl(10000),aspl(10000),y2p(10000),
     &  w1(10000),
     &  w2(10000),
     &  w3(10000),
     &  w5(10000),
     &  w4(10000)

      integer nper,nx,ix,luno,luna,ifr,ifail,k

      open(newunit=luno,file='urad_spline.out',recl=1024)
      open(newunit=luna,file='urad_spline.amp',recl=1024)

      nx=max(4,int(user(10)))
      x0=user(11)
      !iobsv=max(1,int(user(12)))
      obs(1)=100.0d0
      obs(2)=0.0d0
      obs(3)=0.0d0

      beta0=dsqrt((1.0d0-1.0d0/gam)*(1.0d0+1.0d0/gam))
      v0=beta0*clight1

      wlen1=(1.0d0+park**2/2.0d0)/2.0d0/gam**2*perl*1.0d9
      eharm1=wtoe1/wlen1
      tharm1=wlen1/clight1

      Tu=(perl+wlen1)/clight1
      tk=twopi1/Tu

      xk=twopi1/perl

      dt=Tu/(nx-1)
      t=-dt
      dx=perl/(nx-1)
      yp=0.0d0

      do ifr=1,nfreq
        om=freq(ifr)/hbarev1
        do k=1,4
          x=x0-dx
          do ix=1,nx

            x=x+dx
            xkx=xk*x

            z=park/gam/xk*cos(xkx)
            zp=-park/gam*sin(xkx)

            s=(4.0d0*gam**2*xk*(x-x0)+park**2*xk*(x-x0)-park**2*sin(2.0d0*xk*(x-x0)))/(4.0d0*gam**2*xk)

            t=s/v0
            dtdx(ix)=(1.0d0+zp**2/2.0d0)/v0

            betx=1.0d0/dtdx(ix)/clight1
            bety=beta0*yp
            betz=beta0*zp

            rnx=obs(1)-x
            rny=0.0d0
            rnz=obs(3)-z

            h2=(rny*rny+rnz*rnz)/(rnx*rnx)

            if(h2.lt.0.01) then
              r=rnx*(1.0d0+(((((-0.0205078125D0*h2+0.02734375D0)*h2
     &          -0.0390625D0)*h2+0.0625D0)*h2-0.125D0)*h2+0.5D0)*h2)
            else
              r=sqrt(rnx**2+rny**2+rnz**2)
            endif

            rnx=rnx/r
            rny=rny/r
            rnz=rnz/r

            rnnb(1)=rny*(rnx*bety-rny*betx)-rnz*(rnz*betx-rnx*betz)
            rnnb(2)=rnz*(rny*betz-rnz*bety)-rnx*(rnx*bety-rny*betx)
            rnnb(3)=rnx*(rnz*betx-rnx*betz)-rny*(rny*betz-rnz*bety)

            amp(1:3,ix)=rnnb(1:3)
            amp(4,ix)=t-(rnx*x+rny*y+rnz*z)/clight1
            amp(5,ix)=t

            expom=cdexp(zi*om*amp(4,ix))

            ayr=dreal(rnnb(2)*expom)/r*om
            ayi=dimag(rnnb(2)*expom)/r*om
            azr=dreal(rnnb(3)*expom)/r*om
            azi=dimag(rnnb(3)*expom)/r*om

            if (ifr.eq.1.and.k.eq.3) then
              write(luno,*)ix,x,z,zp,s,t,dtdx(ix),betx,betz,r,rnx,rny,rnz,
     &          amp(1:4,ix),om,azr,azi
c              write(6,*)ix,x,z,zp,s,t,dtdx(ix),betx,betz,r,rnx,rny,rnz,
c    &          amp(1:4,ix),om
c              stop
            endif

            tspl(ix)=amp(5,ix)
            if (k.eq.1) then
              aspl(ix)=ayr
            else if (k.eq.2) then
              aspl(ix)=ayi
            else if (k.eq.3) then
              aspl(ix)=azr
            else if (k.eq.4) then
              aspl(ix)=azi
            endif
          enddo !nx

          call util_spline_coef_periodic(tspl,aspl,nx,y2p,w1,w2,w3,w4,w5,ifail)

          if (k.eq.1) then
            call util_spline_integral(tspl,aspl,nx,eyr,y2p,w1,w2,w3,w4)
          else if (k.eq.2) then
            call util_spline_integral(tspl,aspl,nx,eyi,y2p,w1,w2,w3,w4)
          else if (k.eq.3) then
            call util_spline_integral(tspl,aspl,nx,ezr,y2p,w1,w2,w3,w4)
          else if (k.eq.4) then
            call util_spline_integral(tspl,aspl,nx,ezi,y2p,w1,w2,w3,w4)
          endif
        enddo !k
        write(luna,*)ifr,freq(ifr),eyr,eyi,ezr,ezi,eyr**2+eyi**2+ezr**2+ezi**2

      enddo !nfreq

      flush(luno)
      close(luno)

      flush(luna)
      close(luna)

      stop '*** Ende in urad_spline ***'
      end
