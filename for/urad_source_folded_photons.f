*CMZ :          26/10/2026  16.38.46  by  Michael Scheer
*CMZ :  4.03/00 08/09/2026  12.41.50  by  Michael Scheer
*CMZ :  4.02/01 31/08/2026  07.37.54  by  Michael Scheer
*CMZ :  4.02/00 13/09/2025  10.16.17  by  Michael Scheer
*CMZ :  4.01/07 13/08/2024  10.11.51  by  Michael Scheer
*CMZ :  4.01/05 26/04/2024  10.49.56  by  Michael Scheer
*CMZ :  4.01/04 28/12/2023  15.30.57  by  Michael Scheer
*CMZ :  4.01/02 12/05/2023  17.13.05  by  Michael Scheer
*CMZ :  4.01/00 21/02/2023  16.51.29  by  Michael Scheer
*-- Author : Michael Scheer
      subroutine urad_source_folded_photons(nelec,ifieldprop,nepho,ndimpho,npho,
     &  photons,propweights,s0thresh)

      use uradphasemod

      implicit none

      real*8 depho,s0sum(nepho),s0meanprop(nepho),s0maxprop(nepho),p,dy,dz,s0max(nepho),s0thresh,
     &  s0fluxprop,s0fluxpin

      real :: photons(9*npho),propweights(npho)
      real s0ran(3)

      integer :: nelec,ifieldprop,nepho,ndimpho,npho,
     &  k,l,iy,iz,iepho,iobfr,iobs,kcount,maxcount=100000,ks0max

      if (nepho.gt.1) then
        depho=epho_u(2)-epho_u(1)
      else
        depho=0.0d0
      endif

      npho=0
      propweights=0.0

      if (ifieldprop.ne.0) then

        s0meanprop=0.0d0
        s0sum=0.0d0
        s0maxprop=0.0d0
        s0max=0.0d0

c        do iobs=1,nobsv_u
c          do iepho=1,nepho_u
c            iobfr=iobs+(iepho-1)*nobsv_u
c            if(stokes_u(1,iobfr).gt.s0max(iepho)) s0max(iepho)=stokes_u(1,iobfr)
c          enddo
c        enddo

        npho=0
        do l=1,ndimpho,9
          npho=npho+1
          if (nepho.gt.1) then
            iepho=nint(photons_u(l)/depho)+1
          else
            iepho=1
          endif
          if (photons_u(l+5).gt.s0max(iepho)) then
            ks0max=l
            s0max(iepho)=photons_u(l+5)
          endif
        enddo

        npho=0
        do l=1,ndimpho,9
          npho=npho+1
          if (nepho.gt.1) then
            iepho=nint(photons_u(l)/depho)+1
          else
            iepho=1
          endif
          if (photons_u(l+5).lt.s0max(iepho)*s0thresh) then
            s0sum(iepho)=s0sum(iepho)+photons_u(l+5)
          endif
        enddo

c        print*,ks0max,photons_u(ks0max+5)

        do iobs=1,nobsvprop_u
          do iepho=1,nepho_u
            iobfr=iobs+(iepho-1)*nobsvprop_u
            if(stokesprop_u(1,iobfr).gt.s0maxprop(iepho)) s0maxprop(iepho)=stokesprop_u(1,iobfr)
            s0meanprop(iepho)=s0meanprop(iepho)+stokesprop_u(1,iobfr)
          enddo
        enddo

        s0meanprop=s0meanprop/nobsvprop_u
        s0fluxpin=sum(stokes_u(1,:))
        s0fluxprop=s0meanprop(nepho/2+1)*pinwprop_u*pinhprop_u

        print*,s0fluxpin,s0fluxprop

        print*,s0max,s0maxprop
        print*,s0sum,s0meanprop

        k=1
        npho=0
        do l=1,ndimpho,9
          npho=npho+1
          k=l
          if (nepho.gt.1) then
            iepho=nint(photons_u(l)/depho)+1
          else
            iepho=1
          endif
          if (photons_u(l+5).lt.s0max(iepho)*s0thresh) then
            photons(k)=photons_u(k)
            photons(k+1:k+4)=photons_u(k+1:k+4)*1.0e3
            photons(k+5:k+8)=photons_u(k+5:k+8)/1.0e6
            cycle
          endif
c          kcount=0
c          do while (.true.)
c            kcount=kcount+1
c            if(kcount.gt.maxcount) then
c              print*,"*** Warning in urad_source_folded_photons: More than 100000 tries to randomize photon exceeded"
c              print*,"*** Skipping photon"
c              exit
c            endif
c          call util_random(3,s0ran)
            call util_random(2,s0ran)
            iz=int(s0ran(1)*npinzprop_u)+1
            iy=int(s0ran(2)*npinyprop_u)+1
            iobs=(iy-1)*npinzprop_u+iz
            iobfr=iobs+(iepho-1)*nobsvprop_u
            dy=obsvyprop_u(iy)
            dz=obsvyprop_u(iz)
            p=stokesprop_u(1,iobfr)
c           if (s0ran(3)*s0maxprop(iepho).le.p) then
              photons(k)=photons_u(l)
              photons(k+1)=(photons_u(l+1)+dy)*1.0e3
              photons(k+2)=(photons_u(l+2)+dz)*1.0e3
              photons(k+3:k+4)=photons_u(l+3:l+4)*1.0e3
              photons(k+5:k+8)=photons_u(l+5:l+8)/1.0e6
              propweights(npho)=p/s0meanprop(iepho)
c              exit
c            endif
c          enddo !while
        enddo
      else
        propweights_u=1.0
        do k=1,ndimpho,9
          npho=npho+1
          photons(k)=photons_u(k)
          photons(k+1:k+4)=photons_u(k+1:k+4)*1.0e3
          photons(k+5:k+8)=photons_u(k+5:k+8)/1.0e6
          propweights(npho)=1.0
        enddo
      endif
c      print*,"npho:",npho
      !allutil_break

      end
