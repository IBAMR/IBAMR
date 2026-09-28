c ---------------------------------------------------------------------
c
c Copyright (c) 2017 - 2023 by the IBAMR developers
c All rights reserved.
c
c This file is part of IBAMR.
c
c IBAMR is free software and is distributed under the 3-clause BSD
c license. The full text of the license can be found in the file
c COPYRIGHT at the top level directory of IBAMR.
c
c ---------------------------------------------------------------------

define(NDIM,2)dnl
define(REAL,`double precision')dnl
define(INTEGER,`integer')dnl
include(SAMRAI_FORTDIR/pdat_m4arrdim2d.i)dnl

c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Mollify indicator function using IB_4 kernel
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine mollify_ib_4_2d(
     &     V,V_gcw,
     &     U,U_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1)
c
      implicit none
include(TOP_SRCDIR/src/fortran/const.i)dnl
c
c     Input.
c
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER V_gcw,U_gcw
    
c
c     Input/Output.
c
      REAL U(CELL2d(ilower,iupper,U_gcw))
      REAL V(CELL2d(ilower,iupper,V_gcw))
      REAL w0(-1:1),w1(-1:1),wy
      REAL w(-1:1,-1:1)

c
c     Local variables.
c
      INTEGER k0,k1
      INTEGER i0,i1
      

c     Compute 1D weights.
      w0(-1) = fourth; w1(-1) = fourth
      w0(0) = half; w1(0) = half
      w0(1) = fourth; w1(1) = fourth

c     Compute the tensor product weight
      do k1 = -1,1
         wy = w1(k1)
         do k0 = -1,1
            w(k0,k1) = w0(k0)*wy
         enddo
      enddo  
    
c     Mollify U to V.
      do i1 = ilower1,iupper1
         do i0 = ilower0,iupper0

            V(i0,i1) = 0.d0
            do k1 = -1,1
               do k0 = -1,1
               V(i0,i1) = V(i0,i1) + U(i0+k0,i1+k1)*w(k0,k1)
               enddo
            enddo
 
         enddo
      enddo
      

      return
      end

c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Compute gradient of the indicator function to estimate 
c     interface normal
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine sc_normal_2d(
     &     N00,N01,
     &     N10,N11,
     &     N_gcw,
     &     U,U_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1,
     &     dx)
c
      implicit none
include(TOP_SRCDIR/src/fortran/const.i)dnl
c
c     Input.
c
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER N_gcw,U_gcw
    
c
c     Input/Output.
c
      REAL N00(SIDE2d0(ilower,iupper,N_gcw))
      REAL N01(SIDE2d0(ilower,iupper,N_gcw))
      REAL N10(SIDE2d1(ilower,iupper,N_gcw))
      REAL N11(SIDE2d1(ilower,iupper,N_gcw))
      REAL U(CELL2d(ilower,iupper,U_gcw))
     
      REAL dx(0:NDIM-1)

c
c     Local variables.
c
      INTEGER i0,i1
      REAL fac0,fac1
      
      fac0 = 1.d0/(dx(0))
      fac1 = 1.d0/(dx(1))      

c
c     Find face normal gradients first and then interpolate 
c     face tangential gradients

c     Do N00.
      do i1 = ilower1 - N_gcw, iupper1 + N_gcw
         do i0 = ilower0 + 1 - N_gcw, iupper0 + N_gcw
             
            N00(i0,i1) = fac0*(U(i0,i1) - U(i0-1,i1))

         enddo
      enddo
      
c     Do N11.
      do i1 = ilower1 + 1 - N_gcw, iupper1 + N_gcw
         do i0 = ilower0 - N_gcw, iupper0 + N_gcw
             
            N11(i0,i1) = fac1*(U(i0,i1) - U(i0,i1-1))

         enddo
      enddo

c     Interpolate N11 to N01
      do i1 = ilower1 + 1 - N_gcw, iupper1 + N_gcw - 1
         do i0 = ilower0 + 1 - N_gcw, iupper0 + N_gcw
             
            N01(i0,i1) = fourth*(N11(i0-1,i1) + N11(i0,i1) + 
     &                    N11(i0-1,i1+1) + N11(i0,i1+1)) 

         enddo
      enddo

c     Interpolate N00 to N10
      do i1 = ilower1 + 1 - N_gcw, iupper1 + N_gcw
         do i0 = ilower0 + 1 - N_gcw, iupper0 + N_gcw - 1

            N10(i0,i1) = fourth*(N00(i0,i1) + N00(i0+1,i1) +
     &                   N00(i0,i1-1) + N00(i0+1,i1-1))

         enddo
      enddo

      return
      end
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Compute cell center curvature of the interface.
c
c           K = - div (n/|n|)
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine cc_curvature_2d(
     &     K,K_gcw,
     &     N00,N01,
     &     N10,N11,
     &     N_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1,
     &     dx)
c
      implicit none
c
c     Input.
c
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER K_gcw,N_gcw
    
c
c     Input/Output.
c
      REAL N00(SIDE2d0(ilower,iupper,N_gcw))
      REAL N01(SIDE2d0(ilower,iupper,N_gcw))
      REAL N10(SIDE2d1(ilower,iupper,N_gcw))
      REAL N11(SIDE2d1(ilower,iupper,N_gcw))
      REAL K(CELL2d(ilower,iupper,K_gcw))
     
      REAL dx(0:NDIM-1)

c
c     Local variables.
c
      INTEGER i0,i1
      REAL fac0,fac1
      REAL norm_grad_upper,norm_grad_lower,eps
 
      fac0 = 1.d0/(dx(0))
      fac1 = 1.d0/(dx(1))      
      eps = 1.d-10

c
c     Compute curvature K = -div (n/|n|) 
c     
      do i1 = ilower1 - 1, iupper1 + 1
         do i0 = ilower0 - 1, iupper0 + 1
            
c           compute -d/dx term.

            norm_grad_upper = sqrt(N00(i0+1,i1)**2+N01(i0+1,i1)**2)
            norm_grad_lower = sqrt(N00(i0,i1)**2+N01(i0,i1)**2)
            
            if (norm_grad_upper .gt. eps) then
                norm_grad_upper = 1.d0/norm_grad_upper
            else
                norm_grad_upper = 0.d0
            endif

            if (norm_grad_lower .gt. eps) then
                norm_grad_lower = 1.d0/norm_grad_lower
            else
                norm_grad_lower = 0.d0
            endif

c           Compute -div
            K(i0,i1) = fac0*(N00(i0,i1)*norm_grad_lower - 
     &              N00(i0+1,i1)*norm_grad_upper)
            

c           compute -d/dy term.

            norm_grad_upper = sqrt(N10(i0,i1+1)**2+N11(i0,i1+1)**2)
            norm_grad_lower = sqrt(N10(i0,i1)**2+N11(i0,i1)**2)

            if (norm_grad_upper .gt. eps) then
                norm_grad_upper = 1.d0/norm_grad_upper
            else
                norm_grad_upper = 0.d0
            endif
            
            if (norm_grad_lower .gt. eps) then
                norm_grad_lower = 1.d0/norm_grad_lower
            else
                norm_grad_lower = 0.d0
            endif    
              
c           Compute -div
            K(i0,i1) = K(i0,i1) + fac1*(N11(i0,i1)*norm_grad_lower -
     &              N11(i0,i1+1)*norm_grad_upper)          

         enddo
      enddo
      
      return
      end
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Compute surface tension forcing
c
c           F = K * grad(f)
c
c     It is the caller's responsibility to multiply F by the (possibly
c     spatially-dependent) sigma coefficient.
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine sc_surface_tension_force_2d(
     &     F0,F1,F_gcw,
     &     K,K_gcw,
     &     N00,N11,N_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1)
c
      implicit none
c
c     Input.
c
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER F_gcw,K_gcw,N_gcw
    
c
c     Input/Output.
c
      REAL F0(SIDE2d0(ilower,iupper,F_gcw))
      REAL F1(SIDE2d1(ilower,iupper,F_gcw))
      REAL N00(SIDE2d0(ilower,iupper,N_gcw))
      REAL N11(SIDE2d1(ilower,iupper,N_gcw))
      REAL K(CELL2d(ilower,iupper,K_gcw))

c
c     Local variables.
c
      INTEGER i0,i1
      REAL kappa
  
c
c     Compute F0  = K_x * N_x
c     
      do i1 = ilower1, iupper1
         do i0 = ilower0, iupper0 + 1
            
            kappa = 0.5d0*(K(i0-1,i1)+K(i0,i1))
            F0(i0,i1) = kappa*N00(i0,i1)
            
         enddo
      enddo

c
c     Compute F1  = K_y * N_y
c
      do i1 = ilower1, iupper1 + 1
         do i0 = ilower0, iupper0

            kappa = 0.5d0*(K(i0,i1-1)+K(i0,i1))
            F1(i0,i1) = kappa*N11(i0,i1)
                    
         enddo
      enddo
      
      return
      end
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Compute Marangoni force
c
c     F = grad T |grad C| - (grad T dot grad \phi)grad C
c
c     It is the caller's responsibility to multiply F by the (possibly
c     spatially-dependent) Marangoni coefficient.
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine sc_marangoni_force_2d(
     &     F0,F1,F_gcw,
     &     gradT00,gradT01,
     &     gradT10,gradT11,
     &     gradT_gcw,
     &     N00,N01,
     &     N10,N11,
     &     N_gcw,
     &     gradC00,gradC01,
     &     gradC10,gradC11,
     &     gradC_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1)
c
      implicit none
c
c     Input.
c
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER F_gcw,gradT_gcw,N_gcw,gradC_gcw
c
c     Input/Output.
c
      REAL F0(SIDE2d0(ilower,iupper,F_gcw))
      REAL F1(SIDE2d1(ilower,iupper,F_gcw))
      REAL gradT00(SIDE2d0(ilower,iupper,gradT_gcw))
      REAL gradT01(SIDE2d0(ilower,iupper,gradT_gcw))
      REAL gradT10(SIDE2d1(ilower,iupper,gradT_gcw))
      REAL gradT11(SIDE2d1(ilower,iupper,gradT_gcw))
      REAL N00(SIDE2d0(ilower,iupper,N_gcw))
      REAL N01(SIDE2d0(ilower,iupper,N_gcw))
      REAL N10(SIDE2d1(ilower,iupper,N_gcw))
      REAL N11(SIDE2d1(ilower,iupper,N_gcw))
      REAL gradC00(SIDE2d0(ilower,iupper,gradC_gcw))
      REAL gradC01(SIDE2d0(ilower,iupper,gradC_gcw))
      REAL gradC10(SIDE2d1(ilower,iupper,gradC_gcw))
      REAL gradC11(SIDE2d1(ilower,iupper,gradC_gcw))
c
c     Local variables.
c
      INTEGER i0,i1
      REAL gradC_mag
      REAL gradT_dot_gradphi
      REAL norm_grad,eps
      eps = 1.d-10
c
      do i1 = ilower1, iupper1
        do i0 = ilower0, iupper0 + 1
          norm_grad = sqrt(N00(i0,i1)**2 + N01(i0,i1)**2)
          if (norm_grad .gt. eps) then
              norm_grad = 1.d0/norm_grad
          else
              norm_grad = 0.d0
          endif
          N00(i0,i1) = N00(i0,i1)*norm_grad
          N01(i0,i1) = N01(i0,i1)*norm_grad

          gradC_mag = sqrt(gradC00(i0,i1)**2 + gradC01(i0,i1)**2)
          gradT_dot_gradphi = gradT00(i0,i1)*N00(i0,i1) +
     &                          gradT01(i0,i1)*N01(i0,i1)
          F0(i0,i1) = gradT00(i0,i1)
     &                *gradC_mag-gradT_dot_gradphi*gradC00(i0,i1)
        enddo
      enddo
c
      do i1 = ilower1, iupper1 + 1
        do i0 = ilower0, iupper0
          norm_grad = sqrt(N10(i0,i1)**2 + N11(i0,i1)**2)
          if (norm_grad .gt. eps) then
              norm_grad = 1.d0/norm_grad
          else
              norm_grad = 0.d0
          endif
          N10(i0,i1) = N10(i0,i1)*norm_grad
          N11(i0,i1) = N11(i0,i1)*norm_grad

          gradC_mag = sqrt(gradC10(i0,i1)**2 + gradC11(i0,i1)**2)
          gradT_dot_gradphi = gradT10(i0,i1)*N10(i0,i1) +
     &                          gradT11(i0,i1)*N11(i0,i1)
          F1(i0,i1) = gradT11(i0,i1)
     &                *gradC_mag-gradT_dot_gradphi*gradC11(i0,i1)
        enddo
      enddo
      return
      end

c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Legacy fixed-width height-function curvature for a 2-D Cartesian grid.
c
c     The VOF surface-tension class uses the generalized routine
c     ghf_curvature_2d below.
c
c     K_valid = 1 when height-function curvature is available.
c     K_valid = 0 otherwise.
c
c     Curvature convention:
c
c              kappa = -div(grad(C)/|grad(C)|)
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine hf_curvature_2d(
     &     K,K_valid,K_gcw,
     &     C,C_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1,
     &     dx,hf_radius,vof_tol,gradient_tol)

      implicit none

c
c     Patch information.
c
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER K_gcw,C_gcw
      INTEGER hf_radius

c
c     Data arrays.
c
      REAL K(CELL2d(ilower,iupper,K_gcw))
      REAL K_valid(CELL2d(ilower,iupper,K_gcw))
      REAL C(CELL2d(ilower,iupper,C_gcw))

c
c     Grid spacing and tolerances.
c
      REAL dx(0:NDIM-1)
      REAL vof_tol
      REAL gradient_tol

c
c     Local variables.
c
      INTEGER i0,i1
      INTEGER m,kk
      INTEGER all_ok
      INTEGER ok

      REAL alpha
      REAL gx,gy,gmag
      REAL h(-1:1)
      REAL clow,chigh
      REAL hd,hdd
      REAL denom

      do i1 = ilower1-1,iupper1+1
         do i0 = ilower0-1,iupper0+1

            K(i0,i1) = 0.d0
            K_valid(i0,i1) = 0.d0
            alpha = C(i0,i1)

            if (alpha .gt. vof_tol .and.
     &          alpha .lt. 1.d0-vof_tol) then

c
c              Estimate the interface normal.
c
               gx = (C(i0+1,i1)-C(i0-1,i1))
     &              /(2.d0*dx(0))

               gy = (C(i0,i1+1)-C(i0,i1-1))
     &              /(2.d0*dx(1))

               gmag = sqrt(gx*gx+gy*gy)

               if (gmag .gt. gradient_tol) then

                  if (abs(gy) .ge. abs(gx)) then

                     all_ok = 1

                     do m = -1,1

                        clow = max(0.d0,
     &                       min(1.d0,C(i0+m,i1-3)))

                        chigh = max(0.d0,
     &                        min(1.d0,C(i0+m,i1+3)))

                        ok = 0

c
c                       grad(C) points from C=0 toward C=1.
c
                        if (gy .gt. 0.d0) then

                           if (clow .le. vof_tol .and.
     &                         chigh .ge.
     &                         1.d0-vof_tol) then
                              ok = 1
                           endif

                        else

c
c                          gy < 0: opposite phase ordering.
c
                           if (clow .ge.
     &                         1.d0-vof_tol .and.
     &                         chigh .le. vof_tol) then
                              ok = 1
                           endif

                        endif

                        if (ok .eq. 0) all_ok = 0

c
c                       Construct the physical height.
c
                        h(m) = 0.d0

                        do kk = -3,3

                           h(m) = h(m)
     &                          + dx(1)*max(0.d0,
     &                            min(1.d0,
     &                            C(i0+m,i1+kk)))

                        enddo

                     enddo

c
c                    All three columns must have valid pure ends.
c
                     if (all_ok .eq. 1) then

c
c                       h varies in the x direction.
c
                        hd = (h(1)-h(-1))
     &                       /(2.d0*dx(0))

                        hdd = (h(1)-2.d0*h(0)+h(-1))
     &                        /(dx(0)*dx(0))

                        denom = (1.d0+hd*hd)**1.5d0

                        K(i0,i1) = -hdd/denom
                        K_valid(i0,i1) = 1.d0

                     endif

c
c                 |gx| > |gy| now check for the x cells
c
                  else 

                     all_ok = 1

                     do m = -1,1

c
c                       Fixed left and right ends.
c
                        clow = max(0.d0,
     &                       min(1.d0,C(i0-3,i1+m)))

                        chigh = max(0.d0,
     &                        min(1.d0,C(i0+3,i1+m)))

                        ok = 0

c
c                       If gx > 0, C increases from left to right.
c
                        if (gx .gt. 0.d0) then

                           if (clow .le. vof_tol .and.
     &                         chigh .ge.
     &                         1.d0-vof_tol) then
                              ok = 1
                           endif

                        else

c
c                          gx < 0: opposite phase ordering.
c
                           if (clow .ge.
     &                         1.d0-vof_tol .and.
     &                         chigh .le. vof_tol) then
                              ok = 1
                           endif

                        endif

                        if (ok .eq. 0) all_ok = 0

c
c                       Construct physical height by integrating
c                       over exactly seven cells in x.
c
                        h(m) = 0.d0

                        do kk = -3,3

                           h(m) = h(m)
     &                          + dx(0)*max(0.d0,
     &                            min(1.d0,
     &                            C(i0+kk,i1+m)))

                        enddo

                     enddo

                     if (all_ok .eq. 1) then

c
c                       h varies in the y direction.
c
                        hd = (h(1)-h(-1))
     &                       /(2.d0*dx(1))

                        hdd = (h(1)-2.d0*h(0)+h(-1))
     &                        /(dx(1)*dx(1))

                        denom = (1.d0+hd*hd)**1.5d0

                        K(i0,i1) = -hdd/denom
                        K_valid(i0,i1) = 1.d0

                     endif

                  endif

               endif

            endif

         enddo
      enddo

      return
      end

c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Generalized/adaptive height-function curvature for a 2-D Cartesian
c     grid.  This is deliberately separate from the original fixed-width
c     hf_curvature_2d routine above so that the old entry point remains
c     available while the VOF surface-tension class uses this implementation.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine ghf_curvature_2d(
     &     K,K_valid,K_gcw,
     &     C,C_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1,
     &     dx,hf_radius,vof_tol,gradient_tol)

      implicit none

      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER K_gcw,C_gcw
      INTEGER hf_radius

      REAL K(CELL2d(ilower,iupper,K_gcw))
      REAL K_valid(CELL2d(ilower,iupper,K_gcw))
      REAL C(CELL2d(ilower,iupper,C_gcw))

      REAL dx(0:NDIM-1)
      REAL vof_tol
      REAL gradient_tol

      INTEGER i0,i1
      INTEGER r,dir_try,use_y,increasing
      INTEGER m,all_ok,ok,found
      REAL alpha,gx,gy,gmag
      REAL h(-1:1)
      REAL hd,hdd,denom

      do i1 = ilower1-1,iupper1+1
         do i0 = ilower0-1,iupper0+1

            K(i0,i1) = 0.d0
            K_valid(i0,i1) = 0.d0
            alpha = max(0.d0,min(1.d0,C(i0,i1)))

            if (alpha .gt. vof_tol .and.
     &          alpha .lt. 1.d0-vof_tol .and.
     &          hf_radius .ge. 1) then

               gx = (C(i0+1,i1)-C(i0-1,i1))
     &              /(2.d0*dx(0))
               gy = (C(i0,i1+1)-C(i0,i1-1))
     &              /(2.d0*dx(1))
               gmag = sqrt(gx*gx+gy*gy)

               if (gmag .gt. gradient_tol) then

                  if (abs(gy) .ge. abs(gx)) then
                     use_y = 1
                  else
                     use_y = 0
                  endif

                  found = 0

c                 Try the direction closest to the normal first, then
c                 try the transverse direction if the first one fails.
                  do dir_try = 1,2

                     if (dir_try .eq. 2) use_y = 1-use_y

                     if (use_y .eq. 1) then
                        increasing = 1
                        if (gy .lt. 0.d0) increasing = 0
                     else
                        increasing = 1
                        if (gx .lt. 0.d0) increasing = 0
                     endif

                     do r = 1,hf_radius
                        all_ok = 1

                        do m = -1,1
                           call ghf_column_2d(
     &                       C,C_gcw,ilower0,iupper0,
     &                       ilower1,iupper1,i0,i1,use_y,m,r,
     &                       increasing,ok,h(m),dx,vof_tol)
                           if (ok .eq. 0) all_ok = 0
                        enddo

                        if (all_ok .eq. 1) then
                           if (use_y .eq. 1) then
                              hd = (h(1)-h(-1))
     &                             /(2.d0*dx(0))
                              hdd = (h(1)-2.d0*h(0)+h(-1))
     &                              /(dx(0)*dx(0))
                           else
                              hd = (h(1)-h(-1))
     &                             /(2.d0*dx(1))
                              hdd = (h(1)-2.d0*h(0)+h(-1))
     &                              /(dx(1)*dx(1))
                           endif

                           denom = (1.d0+hd*hd)**1.5d0
                           K(i0,i1) = -hdd/denom
                           K_valid(i0,i1) = 1.d0
                           found = 1
                           exit
                        endif
                     enddo

                     if (found .eq. 1) exit
                  enddo

               endif
            endif
         enddo
      enddo

      return
      end

c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Check and integrate one adaptive height-function column.
c
c     use_y = 1: integrate in y and offset in x.
c     use_y = 0: integrate in x and offset in y.
c     increasing = 1: pure states must go from 0 to 1.
c     increasing = 0: pure states must go from 1 to 0.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine ghf_column_2d(
     &     C,C_gcw,ilower0,iupper0,
     &     ilower1,iupper1,i0,i1,use_y,offset,r,
     &     increasing,valid,height,dx,vof_tol)

      implicit none

      INTEGER C_gcw
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER i0,i1
      INTEGER use_y,offset,r,increasing
      INTEGER valid
      INTEGER kk,phase
      INTEGER has_low,has_high,seen_low,seen_high

      REAL C(CELL2d(ilower,iupper,C_gcw))
      REAL dx(0:NDIM-1)
      REAL vof_tol,height
      REAL value,spacing

      valid = 1
      height = 0.d0
      has_low = 0
      has_high = 0
      seen_low = 0
      seen_high = 0

      if (use_y .eq. 1) then
         spacing = dx(1)
      else
         spacing = dx(0)
      endif

      do kk = -r,r

         if (use_y .eq. 1) then
            value = C(i0+offset,i1+kk)
         else
            value = C(i0+kk,i1+offset)
         endif

         value = max(0.d0,min(1.d0,value))
         height = height + spacing*value

         if (value .le. vof_tol) then
            phase = 0
            has_low = 1
            if (increasing .eq. 1 .and. seen_high .eq. 1) valid = 0
            seen_low = 1
         else if (value .ge. 1.d0-vof_tol) then
            phase = 1
            has_high = 1
            if (increasing .eq. 0 .and. seen_low .eq. 1) valid = 0
            seen_high = 1
         else
            phase = 2
         endif

         if (kk .eq. -r) then
            if (increasing .eq. 1 .and. phase .ne. 0) valid = 0
            if (increasing .eq. 0 .and. phase .ne. 1) valid = 0
         endif

         if (kk .eq. r) then
            if (increasing .eq. 1 .and. phase .ne. 1) valid = 0
            if (increasing .eq. 0 .and. phase .ne. 0) valid = 0
         endif

      enddo

      if (has_low .eq. 0 .or. has_high .eq. 0) valid = 0

      return
      end

c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Compute side-centered VOF surface tension force using the final
c     hybrid cell-centered curvature supplied by the C++ caller.
c
c     Face-centered curvature is interpolated with the Patel et al.
c     weighting
c
c             w = C*(1-C)
c
c     and the balanced-force CSF term is
c
c             F = kappa_f * grad(C).
c
c     The returned force does NOT include sigma. The caller multiplies
c     by the surface tension coefficient.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine sc_surface_tension_force_vof_2d(
     &     F0,F1,F_gcw,
     &     K,K_gcw,
     &     C,C_gcw,
     &     N00,N11,N_gcw,
     &     ilower0,iupper0,
     &     ilower1,iupper1)

      implicit none

c     Patch information.
      INTEGER ilower0,iupper0
      INTEGER ilower1,iupper1
      INTEGER F_gcw
      INTEGER K_gcw
      INTEGER C_gcw
      INTEGER N_gcw

c     Side-centered force.
      REAL F0(SIDE2d0(ilower,iupper,F_gcw))
      REAL F1(SIDE2d1(ilower,iupper,F_gcw))

c     Final cell-centered hybrid curvature.  K has already been formed as
c
c           K = K_CV
c           if (K_HF .ne. 0) K = K_HF
c
c     by the C++ caller. There is intentionally no validity mask here.
      REAL K(CELL2d(ilower,iupper,K_gcw))

c     Raw VOF field and its side-centered gradient.
      REAL C(CELL2d(ilower,iupper,C_gcw))
      REAL N00(SIDE2d0(ilower,iupper,N_gcw))
      REAL N11(SIDE2d1(ilower,iupper,N_gcw))

c     Local variables.
      INTEGER i0,i1
      REAL al,ar
      REAL wl,wr,wsum
      REAL kappa
      REAL eps

      eps = 1.d-14

c
c     X faces. Face i0 lies between (i0-1,i1) and (i0,i1).
c
      do i1 = ilower1,iupper1
         do i0 = ilower0,iupper0+1

            al = max(0.d0,min(1.d0,C(i0-1,i1)))
            ar = max(0.d0,min(1.d0,C(i0,i1)))

            wl = al*(1.d0-al)
            wr = ar*(1.d0-ar)
            wsum = wl+wr

c           Patel et al. weighted interpolation, Eqs. (10)-(11).
            if (wsum .gt. eps) then
               kappa = (wl*K(i0-1,i1)+wr*K(i0,i1))/wsum
            else
c              Both weights vanish. Use a symmetric finite fallback.
c              If grad(C) also vanishes, the CSF force is exactly zero.
               kappa = 0.5d0*(K(i0-1,i1)+K(i0,i1))
            endif

            F0(i0,i1) = kappa*N00(i0,i1)

         enddo
      enddo

c
c     Y faces. Face i1 lies between (i0,i1-1) and (i0,i1).
c
      do i1 = ilower1,iupper1+1
         do i0 = ilower0,iupper0

            al = max(0.d0,min(1.d0,C(i0,i1-1)))
            ar = max(0.d0,min(1.d0,C(i0,i1)))

            wl = al*(1.d0-al)
            wr = ar*(1.d0-ar)
            wsum = wl+wr

            if (wsum .gt. eps) then
               kappa = (wl*K(i0,i1-1)+wr*K(i0,i1))/wsum
            else
               kappa = 0.5d0*(K(i0,i1-1)+K(i0,i1))
            endif

            F1(i0,i1) = kappa*N11(i0,i1)

         enddo
      enddo

      return
      end
