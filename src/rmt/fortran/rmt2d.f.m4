c ---------------------------------------------------------------------
c dnl Process this file with m4 to produce FORTRAN source code
define(NDIM,2)dnl
define(real,`double precision')dnl
define(INTEGER,`integer')dnl
include(SAMRAI_FORTDIR/pdat_m4arrdim2d.i)dnl
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c    Reference Map Technique
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c------------------------------ div_t_2d ---------------------------------
      subroutine div_tmain2d(
     &     GGS,
     &     Txx_s, Txy_s, Tyx_s, Tyy_s, ts_gcw,
     &     phi, phi_gcw, H_phi, H_phi_gcw,
     &     xi0, xi1, xi_gcw,
     &     ilower0, iupper0, ilower1, iupper1,
     &     dx, div_t_gcw,
     &     div_t1, div_t2)
 
      implicit none

c-----------------------------------------------------------------------
c  arguments
c-----------------------------------------------------------------------
      integer ilower0, iupper0
      integer ilower1, iupper1
      integer f_gcw, ts_gcw, div_t_gcw
      integer phi_gcw, H_phi_gcw, xi_gcw
      real    dx(0:1)
      real    GGS


      real  Txx_s(CELL2d(ilower,iupper,ts_gcw))
      real  Txy_s(CELL2d(ilower,iupper,ts_gcw))
      real  Tyx_s(CELL2d(ilower,iupper,ts_gcw))
      real  Tyy_s(CELL2d(ilower,iupper,ts_gcw))

      real  phi(CELL2d(ilower,iupper,phi_gcw))
      real  H_phi(CELL2d(ilower,iupper,H_phi_gcw))
      real  xi0(CELL2d(ilower,iupper,xi_gcw))
      real  xi1(CELL2d(ilower,iupper,xi_gcw))

      real  div_t1(SIDE2d0(ilower,iupper,div_t_gcw))
      real  div_t2(SIDE2d1(ilower,iupper,div_t_gcw))

c-----------------------------------------------------------------------
c  locals
c-----------------------------------------------------------------------
      integer i0,i1
      integer imax1_0, imax1_1, imax2_0, imax2_1
      real fac0,fac1
      double precision a, max1, max2
      double precision thr
      logical valid

      double precision sxx_l, sxx_r
      double precision syx_b, syx_t
      double precision syy_b, syy_t
      double precision sxy_l, sxy_r
c-----------------------------------------------------------------------
c  setup
c-----------------------------------------------------------------------
      fac0 = 1.d0/dx(0)
      fac1 = 1.d0/dx(1)

c     simple threshold for reporting
      thr = 1.d-2


c-----------------------------------------------------------------------
c  zero outputs first
c-----------------------------------------------------------------------
      do i1 = ilower1, iupper1
         do i0 = ilower0, iupper0+1
            div_t1(i0,i1) = 0.d0
         enddo
      enddo

      do i1 = ilower1, iupper1+1
         do i0 = ilower0, iupper0
            div_t2(i0,i1) = 0.d0
         enddo
      enddo


      call smoothed_heaviside_2d(phi, H_phi, dx,
     &     ilower0,iupper0, ilower1,iupper1, phi_gcw, H_phi_gcw)
c-----------------------------------------------------------------------
c  div_t1 at x-faces
c-----------------------------------------------------------------------
c      do i1 = ilower1+1, iupper1-1
c         do i0 = ilower0+1, iupper0

       do i1 = ilower1, iupper1
         do i0 = ilower0, iupper0+1
c            do i1 = ilower1, iupper1
c         do i0 = ilower0, iupper0+1

            sxx_r = H_phi(i0  ,i1) * Txx_s(i0  ,i1)
            sxx_l = H_phi(i0-1,i1) * Txx_s(i0-1,i1)

            syx_t = 0.25d0 * (
     &          H_phi(i0  ,i1+1) * Tyx_s(i0  ,i1+1)
     &        + H_phi(i0-1,i1+1) * Tyx_s(i0-1,i1+1) )

            syx_b = 0.25d0 * (
     &          H_phi(i0  ,i1-1) * Tyx_s(i0  ,i1-1)
     &        + H_phi(i0-1,i1-1) * Tyx_s(i0-1,i1-1) )

            div_t1(i0,i1) = 1.0 *((sxx_r - sxx_l) * fac0
     &                     + (syx_t - syx_b) * fac1)

c      if (i1 .ge. iupper1-3) then
c         div_t1(i0,i1) = 0.d0
c         endif

         enddo
      enddo

c-----------------------------------------------------------------------
c  div_t2 at y-faces
c-----------------------------------------------------------------------
c      do i1 = ilower1+1, iupper1
c         do i0 = ilower0+1, iupper0-1

      do i1 = ilower1, iupper1+1
         do i0 = ilower0, iupper0

c          do i1 = ilower1, iupper1+1
c         do i0 = ilower0, iupper0

            syy_t = H_phi(i0,i1  ) * Tyy_s(i0,i1  )
            syy_b = H_phi(i0,i1-1) * Tyy_s(i0,i1-1)

            sxy_r = 0.25d0 * (
     &          H_phi(i0+1,i1  ) * Txy_s(i0+1,i1  )
     &        + H_phi(i0+1,i1-1) * Txy_s(i0+1,i1-1) )

            sxy_l = 0.25d0 * (
     &          H_phi(i0-1,i1  ) * Txy_s(i0-1,i1  )
     &        + H_phi(i0-1,i1-1) * Txy_s(i0-1,i1-1) )

            div_t2(i0,i1) = 1.0 *( (syy_t - syy_b) * fac1
     &                     + (sxy_r - sxy_l) * fac0)


c      if (i1 .ge. iupper1-3) then
c         div_t2(i0,i1) = 0.d0
c         endif

         enddo
      enddo

c-----------------------------------------------------------------------
c  compact debug summary
c-----------------------------------------------------------------------
      max1 = 0.d0
      imax1_0 = ilower0
      imax1_1 = ilower1
      do i1 = ilower1, iupper1
         do i0 = ilower0, iupper0+1
            a = dabs(dble(div_t1(i0,i1)))
            if (a .gt. max1) then
               max1 = a
               imax1_0 = i0
               imax1_1 = i1
            endif
         enddo
      enddo

      max2 = 0.d0
      imax2_0 = ilower0
      imax2_1 = ilower1
      do i1 = ilower1, iupper1+1
         do i0 = ilower0, iupper0
            a = dabs(dble(div_t2(i0,i1)))
            if (a .gt. max2) then
               max2 = a
               imax2_0 = i0
               imax2_1 = i1
            endif
         enddo
      enddo

      print *, 'DBG divT: patch=', ilower0, iupper0, ilower1, iupper1
      print *, 'DBG divT: max|div_t1|=', max1, ' at ', imax1_0, imax1_1
      print *, 'DBG divT: max|div_t2|=', max2, ' at ', imax2_0, imax2_1

c      if (max1 .gt. thr) then
c         print *, 'DBG divT1 spike: phi/H = ',
c     &        phi(imax1_0,imax1_1), H_phi(imax1_0,imax1_1)
c      endif

c      if (max2 .gt. thr) then
c         print *, 'DBG divT2 spike: phi/H = ',
c     &        phi(imax2_0,imax2_1), H_phi(imax2_0,imax2_1)
c      endif

      return
      end


ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c-------------------------- smoothed_heaviside_2d -------------------------
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
            subroutine smoothed_heaviside_2d(phi, H_phi, dx, 
     &  ilower0,iupper0, ilower1, iupper1, phi_gcw , H_phi_gcw)

      implicit none
      integer ilower0, iupper0, ilower1, iupper1
      integer phi_gcw, H_phi_gcw
      real phi(CELL2d(ilower,iupper,phi_gcw))
      real H_phi(CELL2d(ilower,iupper,H_phi_gcw))
      integer :: i0, i1
      real :: epsilon, ph
      real, parameter :: pi = 3.14159265358979323846
      real dx(0:NDIM-1)
      real x
            integer ng
 
                  ng = min(phi_gcw, H_phi_gcw)
      epsilon = 1.5d0 * max(dx(0), dx(1))

c      do i1 = ilower1, iupper1
c         do i0 = ilower0, iupper0

         do i1 = ilower1-ng, iupper1+ng   
            do i0 = ilower0-ng, iupper0+ng


            ph = phi(i0,i1)

            if (ph <= -epsilon) then 
               H_phi(i0,i1) = 1.d0
            else if (ph >=  epsilon) then
               H_phi(i0,i1) = 0.d0
            else
              H_phi(i0,i1) = 0.5d0 * ( 1.0d0 - ph/epsilon -
     &            1/pi * sin(pi* ph/epsilon) )
      endif


         end do
      end do


      return
      end


