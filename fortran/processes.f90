!  FourPhonon: An extension module to ShengBTE for computing four phonon anharmonicity
!  Copyright (C) 2021-2023 Zherui Han <zrhan@purdue.edu>
!  Copyright (C) 2021 Xiaolong Yang <xiaolongyang1990@gmail.com>
!  Copyright (C) 2021 Wu Li <wu.li.phys2011@gmail.com>
!  Copyright (C) 2021 Tianli Feng <Tianli.Feng2011@gmail.com>
!  Copyright (C) 2021-2023 Xiulin Ruan <ruan@purdue.edu>
!  Copyright (C) 2023 Ziqi Guo <gziqi@purdue.edu>
!  Copyright (C) 2023 Guang Lin <guanglin@purdue.edu>
! 
!  ShengBTE, a solver for the Boltzmann Transport Equation for phonons
!  Copyright (C) 2012-2017 Wu Li <wu.li.phys2011@gmail.com>
!  Copyright (C) 2012-2017 Jesús Carrete Montaña <jcarrete@gmail.com>
!  Copyright (C) 2012-2017 Nebil Ayape Katcho <nebil.ayapekatcho@cea.fr>
!  Copyright (C) 2012-2017 Natalio Mingo Bisquert <natalio.mingo@cea.fr>
!
!  This program is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, either version 3 of the License, or
!  (at your option) any later version.
!
!  This program is distributed in the hope that it will be useful,
!  but WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!  GNU General Public License for more details.
!
!  You should have received a copy of the GNU General Public License
!  along with this program.  If not, see <http://www.gnu.org/licenses/>.


! Compute the number of allowed three-phonon / four-phonon processes, their
! scattering amplitudes and their phase-space volume.

module processes
  use iso_fortran_env
  use misc
  use data
  use config
  !use omp_lib
  implicit none

  real(kind=8),parameter :: hbarp=hbar*1e22

  ! Per-target-mode acoustic/optical composition bookkeeping.  The first
  ! three branches are acoustic and the remaining three are optical for the
  ! two-atom primitive cells targeted by this instrumentation.
  real(kind=8),allocatable :: rate_scatt_ao3(:,:,:)
  real(kind=8),allocatable :: rate_scatt_ao4(:,:,:)
  real(kind=8),allocatable :: mode_wA(:,:)
  integer(kind=4),allocatable :: mode_isA_top3(:,:)
  real(kind=8),allocatable :: rate_scatt_ao3_eig(:,:,:)
  real(kind=8),allocatable :: rate_scatt_ao3_top3(:,:,:)
  real(kind=8),allocatable :: rate_scatt_ao4_eig(:,:,:)
  real(kind=8),allocatable :: rate_scatt_ao4_top3(:,:,:)

contains

  subroutine init_acoustic_weights(eigenvect, Nlist, List, energy)
    implicit none
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(in) :: Nlist, List(Nlist)
    real(kind=8),intent(in) :: energy(nptk,Nbands)
    integer(kind=4) :: q, s, a, alpha, idx, k, best_idx(3), used(Nbands), ll, n_mismatch
    integer(kind=4) :: i1, i2, i3, qtmp
    real(kind=8) :: mtot, w, norm2, max_norm_err, max_sum_err, sum_w, leak_sum, best_w
    real(kind=8) :: leak_neg, leak_pos, leak_zero, qr_a, qf(3)
    complex(kind=8) :: cvec(3), cneg(3), cpos(3), czero(3), ph
    real(kind=8) :: gauge_sign

    if (allocated(mode_wA)) deallocate(mode_wA)
    if (allocated(mode_isA_top3)) deallocate(mode_isA_top3)
    allocate(mode_wA(nptk, Nbands))
    allocate(mode_isA_top3(nptk, Nbands))
    mode_wA = 0.d0
    mode_isA_top3 = 0

    mtot = 0.d0
    do a = 1, natoms
       mtot = mtot + masses(types(a))
    end do

    ! Audit C-to-D gauge using Wigner-Seitz 1st-BZ wavevector q_WS (via ws_cell)
    ! Note: ShengBTE stores q on [0,1)^3; wrapping to 1st BZ via ws_cell avoids spurious
    ! G.r_a phase jumps for non-integer atomic positions.
    leak_neg = 0.d0; leak_pos = 0.d0; leak_zero = 0.d0
    do q = 1, nptk
       qtmp = q - 1
       i1 = modulo(qtmp, Ngrid(1))
       qtmp = qtmp / Ngrid(1)
       i2 = modulo(qtmp, Ngrid(2))
       i3 = qtmp / Ngrid(2)
       call ws_cell((/i1, i2, i3/), qf)
       ! qf is now shortest Cartesian q in 1st BZ (units 1/nm); dot with cartesian(:,a) (nm)
       do s = 1, 3
          cneg = (0.d0, 0.d0); cpos = (0.d0, 0.d0); czero = (0.d0, 0.d0)
          do a = 1, natoms
             qr_a = dot_product(qf, cartesian(:, a))
             do alpha = 1, 3
                idx = alpha + 3*(a-1)
                cneg(alpha)  = cneg(alpha)  + sqrt(masses(types(a))) * phexp(-qr_a) * eigenvect(q, s, idx)
                cpos(alpha)  = cpos(alpha)  + sqrt(masses(types(a))) * phexp(+qr_a) * eigenvect(q, s, idx)
                czero(alpha) = czero(alpha) + sqrt(masses(types(a))) * eigenvect(q, s, idx)
             end do
          end do
          leak_neg  = leak_neg  + (abs(cneg(1))**2  + abs(cneg(2))**2  + abs(cneg(3))**2)  / mtot
          leak_pos  = leak_pos  + (abs(cpos(1))**2  + abs(cpos(2))**2  + abs(cpos(3))**2)  / mtot
          leak_zero = leak_zero + (abs(czero(1))**2 + abs(czero(2))**2 + abs(czero(3))**2) / mtot
       end do
    end do
    leak_neg  = 3.d0 - leak_neg  / dble(nptk)
    leak_pos  = 3.d0 - leak_pos  / dble(nptk)
    leak_zero = 3.d0 - leak_zero / dble(nptk)

    ! Select the gauge that minimizes leakage (exact D-type vs C-type check)
    if (leak_neg <= leak_pos .and. leak_neg <= leak_zero) then
       gauge_sign = -1.d0
    else if (leak_pos <= leak_neg .and. leak_pos <= leak_zero) then
       gauge_sign = +1.d0
    else
       gauge_sign = 0.d0
    end if

    max_norm_err = 0.d0
    max_sum_err = 0.d0
    leak_sum = 0.d0
    n_mismatch = 0

    do q = 1, nptk
       qtmp = q - 1
       i1 = modulo(qtmp, Ngrid(1))
       qtmp = qtmp / Ngrid(1)
       i2 = modulo(qtmp, Ngrid(2))
       i3 = qtmp / Ngrid(2)
       call ws_cell((/i1, i2, i3/), qf)

       sum_w = 0.d0
       do s = 1, Nbands
          norm2 = 0.d0
          cvec = (0.d0, 0.d0)
          do a = 1, natoms
             qr_a = dot_product(qf, cartesian(:, a))
             ph = phexp(gauge_sign * qr_a)
             do alpha = 1, 3
                idx = alpha + 3*(a-1)
                norm2 = norm2 + abs(eigenvect(q, s, idx))**2
                cvec(alpha) = cvec(alpha) + sqrt(masses(types(a))) * ph * eigenvect(q, s, idx)
             end do
          end do
          max_norm_err = max(max_norm_err, abs(norm2 - 1.d0))
          w = (abs(cvec(1))**2 + abs(cvec(2))**2 + abs(cvec(3))**2) / mtot
          if (w < 0.d0 .and. w > -1.d-12) w = 0.d0
          if (w > 1.d0 .and. w < 1.d0 + 1.d-12) w = 1.d0
          mode_wA(q, s) = w
          sum_w = sum_w + w
       end do
       max_sum_err = max(max_sum_err, abs(sum_w - 3.d0))
       leak_sum = leak_sum + (3.d0 - (mode_wA(q,1) + mode_wA(q,2) + mode_wA(q,3)))

       ! Identify top-3 branches with largest w_A at this q-point
       used = 0
       do k = 1, 3
          best_w = -1.d0
          best_idx(k) = 1
          do s = 1, Nbands
             if (used(s) == 0 .and. mode_wA(q, s) > best_w) then
                best_w = mode_wA(q, s)
                best_idx(k) = s
             end if
          end do
          used(best_idx(k)) = 1
          mode_isA_top3(q, best_idx(k)) = 1
       end do
       if (mode_isA_top3(q,1) + mode_isA_top3(q,2) + mode_isA_top3(q,3) < 3) then
          n_mismatch = n_mismatch + 1
       end if
    end do

    if (myid .eq. 0) then
       write(*,"(A,3F10.6,A,F5.1)") "Info: Gauge check L_{>=4} (-q.r, +q.r, 0) = ", &
            leak_neg, leak_pos, leak_zero, " | selected sign = ", gauge_sign
       write(*,"(A,2E14.5)") "Info: Eigenvector w_A audit max_norm_err, max_|sum_wA-3| = ", max_norm_err, max_sum_err
       write(*,"(A,F10.6,A,I6,A,I6)") "Info: Full-BZ mean L_{>=4} (D-type) = ", leak_sum / dble(nptk), &
            ", top3!=1..3 q-points = ", n_mismatch, " / ", nptk
       open(88, file="BTE.acoustic_weights", status="replace")
       do s = 1, Nbands
          do ll = 1, Nlist
             q = List(ll)
             write(88,"(3I10,2E24.14,I6)") (ll-1)*Nbands+s, q, s, energy(q,s), mode_wA(q,s), mode_isA_top3(q,s)
          end do
       end do
       close(88)
       open(89, file="BTE.acoustic_weights_audit", status="replace")
       write(89,"(A,3E18.8)") "gauge_L_ge4_neg_pos_zero ", leak_neg, leak_pos, leak_zero
       write(89,"(A,F6.1)") "selected_gauge_sign ", gauge_sign
       write(89,"(A,E24.14)") "max_norm_err ", max_norm_err
       write(89,"(A,E24.14)") "max_sum_wA_minus_3 ", max_sum_err
       write(89,"(A,E24.14)") "full_bz_mean_L_ge4 ", leak_sum / dble(nptk)
       write(89,"(A,I10,I10)") "top3_diff_qpoints_total ", n_mismatch, nptk
       close(89)
    end if
  end subroutine init_acoustic_weights

  subroutine accum_ao3_eig(g, q1, b1, q2, b2, q3, b3, ao_eig, ao_top3)
    implicit none
    real(kind=8),intent(in) :: g
    integer(kind=4),intent(in) :: q1, b1, q2, b2, q3, b3
    real(kind=8),intent(inout) :: ao_eig(4), ao_top3(4)
    real(kind=8) :: a1, a2, a3, o1, o2, o3
    integer(kind=4) :: na
    a1 = mode_wA(q1, b1); o1 = 1.d0 - a1
    a2 = mode_wA(q2, b2); o2 = 1.d0 - a2
    a3 = mode_wA(q3, b3); o3 = 1.d0 - a3
    ao_eig(1) = ao_eig(1) + g * (a1*a2*a3)
    ao_eig(2) = ao_eig(2) + g * (a1*a2*o3 + a1*o2*a3 + o1*a2*a3)
    ao_eig(3) = ao_eig(3) + g * (a1*o2*o3 + o1*a2*o3 + o1*o2*a3)
    ao_eig(4) = ao_eig(4) + g * (o1*o2*o3)
    na = mode_isA_top3(q1, b1) + mode_isA_top3(q2, b2) + mode_isA_top3(q3, b3)
    ao_top3(4 - na) = ao_top3(4 - na) + g
  end subroutine accum_ao3_eig

  subroutine accum_ao4_eig(g, q1, b1, q2, b2, q3, b3, q4, b4, ao_eig, ao_top3)
    implicit none
    real(kind=8),intent(in) :: g
    integer(kind=4),intent(in) :: q1, b1, q2, b2, q3, b3, q4, b4
    real(kind=8),intent(inout) :: ao_eig(5), ao_top3(5)
    real(kind=8) :: a1, a2, a3, a4, o1, o2, o3, o4
    integer(kind=4) :: na
    a1 = mode_wA(q1, b1); o1 = 1.d0 - a1
    a2 = mode_wA(q2, b2); o2 = 1.d0 - a2
    a3 = mode_wA(q3, b3); o3 = 1.d0 - a3
    a4 = mode_wA(q4, b4); o4 = 1.d0 - a4
    ao_eig(1) = ao_eig(1) + g * (a1*a2*a3*a4)
    ao_eig(2) = ao_eig(2) + g * (o1*a2*a3*a4 + a1*o2*a3*a4 + a1*a2*o3*a4 + a1*a2*a3*o4)
    ao_eig(3) = ao_eig(3) + g * (a1*a2*o3*o4 + a1*o2*a3*o4 + a1*o2*o3*a4 + &
                                 o1*a2*a3*o4 + o1*a2*o3*a4 + o1*o2*a3*a4)
    ao_eig(4) = ao_eig(4) + g * (a1*o2*o3*o4 + o1*a2*o3*o4 + o1*o2*a3*o4 + o1*o2*o3*a4)
    ao_eig(5) = ao_eig(5) + g * (o1*o2*o3*o4)
    na = mode_isA_top3(q1, b1) + mode_isA_top3(q2, b2) + mode_isA_top3(q3, b3) + mode_isA_top3(q4, b4)
    ao_top3(5 - na) = ao_top3(5 - na) + g
  end subroutine accum_ao4_eig

  ! Compute one of the matrix elements involved in the calculation of Ind_plus.
  function Vp_plus(i,j,k,q,qprime,qdprime,realqprime,realqdprime,eigenvect,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
    implicit none

    integer(kind=4),intent(in) :: i
    integer(kind=4),intent(in) :: j
    integer(kind=4),intent(in) :: k
    integer(kind=4),intent(in) :: q
    integer(kind=4),intent(in) :: qprime
    integer(kind=4),intent(in) :: qdprime
    real(kind=8),intent(in) :: realqprime(3)
    real(kind=8),intent(in) :: realqdprime(3)    
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(in) :: Ntri
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri)
    real(kind=8),intent(in) :: R_j(3,Ntri)
    real(kind=8),intent(in) :: R_k(3,Ntri)
    integer(kind=4),intent(in) :: Index_i(Ntri)
    integer(kind=4),intent(in) :: Index_j(Ntri)
    integer(kind=4),intent(in) :: Index_k(Ntri)

    complex(kind=8) :: Vp_plus

    integer(kind=4) :: ll
    integer(kind=4) :: rr
    integer(kind=4) :: ss
    integer(kind=4) :: tt
    complex(kind=8) :: prefactor
    complex(kind=8) :: Vp0

    Vp_plus=0.d0
    
    do ll=1,Ntri
       prefactor=1.d0/sqrt(masses(types(Index_i(ll)))*&
            masses(types(Index_j(ll)))*masses(types(Index_k(ll))))*&
            phexp(dot_product(realqprime,R_j(:,ll)))*&
            phexp(-dot_product(realqdprime,R_k(:,ll)))
       Vp0=0.d0
       do rr=1,3
          do ss=1,3
             do tt=1,3
                Vp0=Vp0+Phi(tt,ss,rr,ll)*&
                     eigenvect(q,i,tt+3*(Index_i(ll)-1))*&
                     eigenvect(qprime,j,ss+3*(Index_j(ll)-1))*&
                     conjg(eigenvect(qdprime,k,rr+3*(Index_k(ll)-1)))
             end do
          end do
       end do
       Vp_plus=Vp_plus+prefactor*Vp0
    end do
  end function Vp_plus

  ! Compute one of the matrix elements involved in the calculation of Ind_minus.
  function Vp_minus(i,j,k,q,qprime,qdprime,realqprime,realqdprime,eigenvect,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
    implicit none

    integer(kind=4),intent(in) :: i
    integer(kind=4),intent(in) :: j
    integer(kind=4),intent(in) :: k
    integer(kind=4),intent(in) :: q
    integer(kind=4),intent(in) :: qprime
    integer(kind=4),intent(in) :: qdprime
    real(kind=8),intent(in) :: realqprime(3)
    real(kind=8),intent(in) :: realqdprime(3)    
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(in) :: Ntri
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri)
    real(kind=8),intent(in) :: R_j(3,Ntri)
    real(kind=8),intent(in) :: R_k(3,Ntri)
    integer(kind=4),intent(in) :: Index_i(Ntri)
    integer(kind=4),intent(in) :: Index_j(Ntri)
    integer(kind=4),intent(in) :: Index_k(Ntri)

    complex(kind=8) :: Vp_minus

    integer(kind=4) :: ll
    integer(kind=4) :: rr
    integer(kind=4) :: ss
    integer(kind=4) :: tt
    complex(kind=8) :: prefactor
    complex(kind=8) :: Vp0

    Vp_minus=0.d0

    do ll=1,Ntri
       prefactor=1.d0/sqrt(masses(types(Index_i(ll)))*&
            masses(types(Index_j(ll)))*masses(types(Index_k(ll))))*&
            phexp(-dot_product(realqprime,R_j(:,ll)))*&
            phexp(-dot_product(realqdprime,R_k(:,ll)))
       Vp0=0.
       do rr=1,3
          do ss=1,3
             do tt=1,3
                Vp0=Vp0+Phi(tt,ss,rr,ll)*&
                     eigenvect(q,i,tt+3*(Index_i(ll)-1))*&
                     conjg(eigenvect(qprime,j,ss+3*(Index_j(ll)-1)))*&
                     conjg(eigenvect(qdprime,k,rr+3*(Index_k(ll)-1)))
             end do
          end do
       end do
       Vp_minus=Vp_minus+prefactor*Vp0
    end do
  end function Vp_minus

  ! Compute the matrix elements for 4ph ++ process, Ind_plusplus
  function Vp_pp(i,j,k,l,q,qprime,qdprime,qtprime,realqprime,realqdprime,realqtprime,eigenvect,&
         Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
      implicit none

      integer(kind=4),intent(in) :: i
      integer(kind=4),intent(in) :: j
      integer(kind=4),intent(in) :: k
      integer(kind=4),intent(in) :: l
      integer(kind=4),intent(in) :: q
      integer(kind=4),intent(in) :: qprime
      integer(kind=4),intent(in) :: qdprime
      integer(kind=4),intent(in) :: qtprime
      real(kind=8),intent(in) :: realqprime(3)
      real(kind=8),intent(in) :: realqdprime(3) 
      real(kind=8),intent(in) :: realqtprime(3)   
      complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
      integer(kind=4),intent(in) :: Ntri
      real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri)
      real(kind=8),intent(in) :: R_j(3,Ntri)
      real(kind=8),intent(in) :: R_k(3,Ntri)
      real(kind=8),intent(in) :: R_l(3,Ntri)
      integer(kind=4),intent(in) :: Index_i(Ntri)
      integer(kind=4),intent(in) :: Index_j(Ntri)
      integer(kind=4),intent(in) :: Index_k(Ntri)
      integer(kind=4),intent(in) :: Index_l(Ntri)

      complex(kind=8) :: Vp_pp

      integer(kind=4) :: ll
      integer(kind=4) :: rr
      integer(kind=4) :: ss
      integer(kind=4) :: tt
      integer(kind=4) :: uu
      complex(kind=8) :: prefactor
      complex(kind=8) :: Vp0

      Vp_pp=0.d0

      do ll=1,Ntri
         prefactor=1.d0/sqrt(masses(types(Index_i(ll)))*masses(types(Index_j(ll)))*&
               masses(types(Index_k(ll)))*masses(types(Index_l(ll))))*&
               phexp(dot_product(realqprime,R_j(:,ll)))*&
               phexp(dot_product(realqdprime,R_k(:,ll)))*&
               phexp(-dot_product(realqtprime,R_l(:,ll)))
         Vp0=0.d0
         do rr=1,3
            do ss=1,3
               do tt=1,3
                  do uu=1,3
                     Vp0=Vp0+Phi(uu,tt,ss,rr,ll)*&
                        eigenvect(q,i,uu+3*(Index_i(ll)-1))*&
                        eigenvect(qprime,j,tt+3*(Index_j(ll)-1))*&
                        eigenvect(qdprime,k,ss+3*(Index_k(ll)-1))*&
                        conjg(eigenvect(qtprime,l,rr+3*(Index_l(ll)-1)))
                  end do
               end do
            end do
         end do
         Vp_pp=Vp_pp+prefactor*Vp0
      end do

  end function Vp_pp

  ! Compute the matrix elements for 4ph +- process, Ind_plusminus
  function Vp_pm(i,j,k,l,q,qprime,qdprime,qtprime,realqprime,realqdprime,realqtprime,eigenvect,&
         Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
      implicit none

      integer(kind=4),intent(in) :: i
      integer(kind=4),intent(in) :: j
      integer(kind=4),intent(in) :: k
      integer(kind=4),intent(in) :: l
      integer(kind=4),intent(in) :: q
      integer(kind=4),intent(in) :: qprime
      integer(kind=4),intent(in) :: qdprime
      integer(kind=4),intent(in) :: qtprime
      real(kind=8),intent(in) :: realqprime(3)
      real(kind=8),intent(in) :: realqdprime(3) 
      real(kind=8),intent(in) :: realqtprime(3)   
      complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
      integer(kind=4),intent(in) :: Ntri
      real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri)
      real(kind=8),intent(in) :: R_j(3,Ntri)
      real(kind=8),intent(in) :: R_k(3,Ntri)
      real(kind=8),intent(in) :: R_l(3,Ntri)
      integer(kind=4),intent(in) :: Index_i(Ntri)
      integer(kind=4),intent(in) :: Index_j(Ntri)
      integer(kind=4),intent(in) :: Index_k(Ntri)
      integer(kind=4),intent(in) :: Index_l(Ntri)

      complex(kind=8) :: Vp_pm

      integer(kind=4) :: ll
      integer(kind=4) :: rr
      integer(kind=4) :: ss
      integer(kind=4) :: tt
      integer(kind=4) :: uu
      complex(kind=8) :: prefactor
      complex(kind=8) :: Vp0

      Vp_pm=0.d0

      do ll=1,Ntri
         prefactor=1.d0/sqrt(masses(types(Index_i(ll)))*masses(types(Index_j(ll)))*&
               masses(types(Index_k(ll)))*masses(types(Index_l(ll))))*&
               phexp(dot_product(realqprime,R_j(:,ll)))*&
               phexp(-dot_product(realqdprime,R_k(:,ll)))*&
               phexp(-dot_product(realqtprime,R_l(:,ll)))
         Vp0=0.d0
         do rr=1,3
            do ss=1,3
               do tt=1,3
                  do uu=1,3
                     Vp0=Vp0+Phi(uu,tt,ss,rr,ll)*&
                        eigenvect(q,i,uu+3*(Index_i(ll)-1))*&
                        eigenvect(qprime,j,tt+3*(Index_j(ll)-1))*&
                        conjg(eigenvect(qdprime,k,ss+3*(Index_k(ll)-1)))*&
                        conjg(eigenvect(qtprime,l,rr+3*(Index_l(ll)-1)))
                  end do
               end do
            end do
         end do
         Vp_pm=Vp_pm+prefactor*Vp0
      end do

  end function Vp_pm

  ! Compute the matrix elements for 4ph -- process, Ind_minusminus
  function Vp_mm(i,j,k,l,q,qprime,qdprime,qtprime,realqprime,realqdprime,realqtprime,eigenvect,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
   implicit none

   integer(kind=4),intent(in) :: i
   integer(kind=4),intent(in) :: j
   integer(kind=4),intent(in) :: k
   integer(kind=4),intent(in) :: l
   integer(kind=4),intent(in) :: q
   integer(kind=4),intent(in) :: qprime
   integer(kind=4),intent(in) :: qdprime
   integer(kind=4),intent(in) :: qtprime
   real(kind=8),intent(in) :: realqprime(3)
   real(kind=8),intent(in) :: realqdprime(3) 
   real(kind=8),intent(in) :: realqtprime(3)   
   complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
   integer(kind=4),intent(in) :: Ntri
   real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri)
   real(kind=8),intent(in) :: R_j(3,Ntri)
   real(kind=8),intent(in) :: R_k(3,Ntri)
   real(kind=8),intent(in) :: R_l(3,Ntri)
   integer(kind=4),intent(in) :: Index_i(Ntri)
   integer(kind=4),intent(in) :: Index_j(Ntri)
   integer(kind=4),intent(in) :: Index_k(Ntri)
   integer(kind=4),intent(in) :: Index_l(Ntri)

   complex(kind=8) :: Vp_mm

   integer(kind=4) :: ll
   integer(kind=4) :: rr
   integer(kind=4) :: ss
   integer(kind=4) :: tt
   integer(kind=4) :: uu
   complex(kind=8) :: prefactor
   complex(kind=8) :: Vp0

   Vp_mm=0.d0

   do ll=1,Ntri
      prefactor=1.d0/sqrt(masses(types(Index_i(ll)))*masses(types(Index_j(ll)))*&
            masses(types(Index_k(ll)))*masses(types(Index_l(ll))))*&
            phexp(-dot_product(realqprime,R_j(:,ll)))*&
            phexp(-dot_product(realqdprime,R_k(:,ll)))*&
            phexp(-dot_product(realqtprime,R_l(:,ll)))
      Vp0=0.d0
      do rr=1,3
         do ss=1,3
            do tt=1,3
               do uu=1,3
                  Vp0=Vp0+Phi(uu,tt,ss,rr,ll)*&
                     eigenvect(q,i,uu+3*(Index_i(ll)-1))*&
                     conjg(eigenvect(qprime,j,tt+3*(Index_j(ll)-1)))*&
                     conjg(eigenvect(qdprime,k,ss+3*(Index_k(ll)-1)))*&
                     conjg(eigenvect(qtprime,l,rr+3*(Index_l(ll)-1)))
               end do
            end do
         end do
      end do
      Vp_mm=Vp_mm+prefactor*Vp0
   end do
  end function Vp_mm


  ! Use the 1st BZ image of each q point to distinguish normal and umklapp  processes
  subroutine ws_cell(q,shortest)
    implicit none

    integer(kind=4),intent(in) :: q(3)
    real(kind=8) :: r(3),dnrm2,tmp1,tmp2
    integer(kind=4) :: ix1,iy1,iz1
    real(kind=8),intent(out) :: shortest(3)

    shortest=matmul(rlattvec,q/dble(ngrid))
    tmp1=dnrm2(3,shortest,1)
    do ix1=-3,3
       do iy1=-3,3
          do iz1=-3,3
             r=matmul(rlattvec,q/dble(ngrid))+ix1*rlattvec(:,1)+iy1*rlattvec(:,2)+&
                     iz1*rlattvec(:,3)
             tmp2=dnrm2(3,r,1)
             if(tmp2.lt.tmp1) then
               tmp1=tmp2
               shortest=r
             end if
          end do
       end do
    end do
  end subroutine ws_cell


  ! Scattering amplitudes of absorption processes.
  subroutine Ind_plus(mm,N_plus,energy,velocity,eigenvect,Nlist,List,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
       Indof2ndPhonon_plus,Indof3rdPhonon_plus,Gamma_plus,WP3_plus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),N_plus,Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(out) :: Indof2ndPhonon_plus(N_plus),Indof3rdPhonon_plus(N_plus)
    real(kind=8),intent(out) :: Gamma_plus(N_plus),WP3_plus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k,N_plus_count
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: realqprime(3),realqdprime(3)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)
    real(kind=8) :: WP3
    complex(kind=8) :: Vp

    do ii=0,Ngrid(1)-1        ! G1 direction
       do jj=0,Ngrid(2)-1     ! G2 direction
          do kk=0,Ngrid(3)-1  ! G3 direction
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_plus_count=0
    WP3_plus=0.d0
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    ! Loop over all processes, detecting those that are allowed and
    ! computing their amplitudes.
    if(omega.ne.0) then
       do j=1,Nbands
          do ii=1,nptk
             qprime=IJK(:,ii)
             realqprime=matmul(rlattvec,qprime/dble(ngrid))
             omegap=energy(ii,j)
             fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
             !--------BEGIN absorption process-----------
             do k=1,Nbands
                qdprime=q+qprime
                qdprime=modulo(qdprime,Ngrid)
                realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
                ss=Index_N(qdprime(1),qdprime(2),qdprime(3))
                omegadp=energy(ss,k)
                if ((omegap.ne.0).and.(omegadp.ne.0)) then
                   sigma=scalebroad*base_sigma(&
                        velocity(ii,j,:)-&
                        velocity(ss,k,:))
                   if(abs(omega+omegap-omegadp).le.(2.d0*sigma)) then
                   !-------- call ws_cell function to distinguish normal and umklapp processes
                   call ws_cell(q,shortest_q)
                   call ws_cell(qprime,shortest_qprime)
                   call ws_cell(qdprime,shortest_qdprime)     
                   !  write(*,"(1E20.10)") shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1)
                   !  write(*,"(1E20.10)") shortest_qdprime(1)-realqdprime(1)
                   !----------------------Normal process condition
                   if (normal) then
                   if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                       abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                       abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                   !-----------------------------------------------------------
                      N_plus_count=N_plus_count+1
                      Indof2ndPhonon_plus(N_plus_count)=(ii-1)*Nbands+j
                      Indof3rdPhonon_plus(N_plus_count)=(ss-1)*Nbands+k
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      Vp=Vp_plus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      WP3=(fBEprime-fBEdprime)*&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_plus=WP3_plus+WP3
                      Gamma_plus(N_plus_count)=hbarp*pi/4.d0*WP3*abs(Vp)**2
                      ! At this point, Gamma's units are
                      ! (1.d-34J*s)*(1.d12/s)^(-4)*1amu^(-3)*(ev/angstrom**3)^2,
                      ! that is, 5.60626442*1.d8 THz
                      Gamma_plus(N_plus_count)=Gamma_plus(N_plus_count)*5.60626442*1.d8/nptk ! THz
                   end if
                   !---------------------Umklapp process condition
                   else if (umklapp) then
                   if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))>1e-10.or.&
                       abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))>1e-10.or.&
                       abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))>1e-10) then
                   !-----------------------------------------------------------
                      N_plus_count=N_plus_count+1
                      Indof2ndPhonon_plus(N_plus_count)=(ii-1)*Nbands+j
                      Indof3rdPhonon_plus(N_plus_count)=(ss-1)*Nbands+k
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      Vp=Vp_plus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      WP3=(fBEprime-fBEdprime)*&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_plus=WP3_plus+WP3
                      Gamma_plus(N_plus_count)=hbarp*pi/4.d0*WP3*abs(Vp)**2
                      ! At this point, Gamma's units are
                      ! (1.d-34J*s)*(1.d12/s)^(-4)*1amu^(-3)*(ev/angstrom**3)^2,
                      ! that is, 5.60626442*1.d8 THz
                      Gamma_plus(N_plus_count)=Gamma_plus(N_plus_count)*5.60626442*1.d8/nptk ! THz
                   end if
                   !----------------------------total scattering process
                   else
                      N_plus_count=N_plus_count+1
                      Indof2ndPhonon_plus(N_plus_count)=(ii-1)*Nbands+j
                      Indof3rdPhonon_plus(N_plus_count)=(ss-1)*Nbands+k
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      Vp=Vp_plus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      WP3=(fBEprime-fBEdprime)*&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_plus=WP3_plus+WP3
                      Gamma_plus(N_plus_count)=hbarp*pi/4.d0*WP3*abs(Vp)**2
                      ! At this point, Gamma's units are
                      ! (1.d-34J*s)*(1.d12/s)^(-4)*1amu^(-3)*(ev/angstrom**3)^2,
                      ! that is, 5.60626442*1.d8 THz
                      Gamma_plus(N_plus_count)=Gamma_plus(N_plus_count)*5.60626442*1.d8/nptk ! THz
                   end if
                   end if
                end if
             end do ! k
             !--------END absorption process-------------!
          end do ! ii
       end do  ! j
       WP3_plus=WP3_plus/nptk
    end if
  end subroutine Ind_plus

  ! Scattering amplitudes of emission processes. See Ind_plus() for details.
  subroutine Ind_minus(mm,N_minus,energy,velocity,eigenvect,Nlist,List,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
       Indof2ndPhonon_minus,Indof3rdPhonon_minus,Gamma_minus,WP3_minus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),N_minus,Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(out) :: Indof2ndPhonon_minus(N_minus),Indof3rdPhonon_minus(N_minus)
    real(kind=8),intent(out) :: Gamma_minus(N_minus),WP3_minus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k,N_minus_count
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime
    real(kind=8) ::  omega,omegap,omegadp
    real(kind=8) :: realqprime(3),realqdprime(3)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)
    real(kind=8) :: WP3
    complex(kind=8) :: Vp

    do ii=0,Ngrid(1)-1        ! G1 direction
       do jj=0,Ngrid(2)-1     ! G2 direction
          do kk=0,Ngrid(3)-1  ! G3 direction
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_minus_count=0
    WP3_minus=0.d0
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
       do j=1,Nbands
          do ii=1,nptk
             qprime=IJK(:,ii)
             realqprime=matmul(rlattvec,qprime/dble(ngrid))
             omegap=energy(ii,j)
             fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
             !--------BEGIN emission process-----------
             do k=1,Nbands
                qdprime=q-qprime
                qdprime=modulo(qdprime,Ngrid)
                realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
                ss=Index_N(qdprime(1),qdprime(2),qdprime(3))
                omegadp=energy(ss,k)
                if ((omegap.ne.0).and.(omegadp.ne.0)) then
                   sigma=scalebroad*base_sigma(&
                        velocity(ii,j,:)-&
                        velocity(ss,k,:))
                   if (abs(omega-omegap-omegadp).le.(2.d0*sigma)) then
                   !-------- call ws_cell function to distinguish normal and umklapp processes
                   call ws_cell(q,shortest_q)
                   call ws_cell(qprime,shortest_qprime)
                   call ws_cell(qdprime,shortest_qdprime)
                   !----------------------Normal process condition
                   if (normal) then
                   if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                       abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                       abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                    !-----------------------------------------------------------------------------
                      N_minus_count=N_minus_count+1
                      Indof2ndPhonon_minus(N_minus_count)=(ii-1)*Nbands+j
                      Indof3rdPhonon_minus(N_minus_count)=(ss-1)*Nbands+k
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      Vp=Vp_minus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      WP3=(fBEprime+fBEdprime+1)*&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_minus=WP3_minus+WP3
                      Gamma_minus(N_minus_count)=hbarp*pi/4.d0*WP3*abs(Vp)**2
                      Gamma_minus(N_minus_count)=Gamma_minus(N_minus_count)*5.60626442*1.d8/nptk
                   end if
                   !--------------------Umklapp process condition
                   else if (umklapp) then
                   if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))>1e-10.or.&
                       abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))>1e-10.or.&
                       abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))>1e-10) then
                    !-----------------------------------------------------------------------------
                      N_minus_count=N_minus_count+1
                      Indof2ndPhonon_minus(N_minus_count)=(ii-1)*Nbands+j
                      Indof3rdPhonon_minus(N_minus_count)=(ss-1)*Nbands+k
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      Vp=Vp_minus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      WP3=(fBEprime+fBEdprime+1)*&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_minus=WP3_minus+WP3
                      Gamma_minus(N_minus_count)=hbarp*pi/4.d0*WP3*abs(Vp)**2
                      Gamma_minus(N_minus_count)=Gamma_minus(N_minus_count)*5.60626442*1.d8/nptk
                   end if
                   !------------------total scattering process
                   else
                      N_minus_count=N_minus_count+1
                      Indof2ndPhonon_minus(N_minus_count)=(ii-1)*Nbands+j
                      Indof3rdPhonon_minus(N_minus_count)=(ss-1)*Nbands+k
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      Vp=Vp_minus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      WP3=(fBEprime+fBEdprime+1)*&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_minus=WP3_minus+WP3
                      Gamma_minus(N_minus_count)=hbarp*pi/4.d0*WP3*abs(Vp)**2
                      Gamma_minus(N_minus_count)=Gamma_minus(N_minus_count)*5.60626442*1.d8/nptk
                   end if
                   end if
                end if
             end do ! k
             !--------END emission process-------------
          end do ! ii
       end do  ! j
       WP3_minus=WP3_minus*5.d-1/nptk
    end if
  end subroutine Ind_minus

  ! Wrapper around Ind_plus and Ind_minus that splits the work among processors.
  subroutine Ind_driver(energy,velocity,eigenvect,Nlist,List,IJK,N_plus,N_minus,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,&
       Indof2ndPhonon_plus,Indof3rdPhonon_plus,Gamma_plus,&
       Indof2ndPhonon_minus,Indof3rdPhonon_minus,Gamma_minus,rate_scatt,rate_scatt_plus,rate_scatt_minus,WP3_plus,WP3_minus)
    implicit none

    include "mpif.h"

    real(kind=8),intent(in) :: energy(nptk,nbands)
    real(kind=8),intent(in) :: velocity(nptk,nbands,3)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(in) :: NList
    integer(kind=4),intent(in) :: List(Nlist)
    integer(kind=4),intent(in) :: IJK(3,nptk)
    integer(kind=4),intent(in) :: N_plus(Nlist*Nbands)
    integer(kind=4),intent(in) :: N_minus(Nlist*Nbands)
    integer(kind=4),intent(in) :: Ntri
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri)
    real(kind=8),intent(in) :: R_j(3,Ntri)
    real(kind=8),intent(in) :: R_k(3,Ntri)
    integer(kind=4),intent(in) :: Index_i(Ntri)
    integer(kind=4),intent(in) :: Index_j(Ntri)
    integer(kind=4),intent(in) :: Index_k(Ntri)
    integer(kind=4),intent(out) :: Indof2ndPhonon_plus(:)
    integer(kind=4),intent(out) :: Indof3rdPhonon_plus(:)
    real(kind=8),intent(out) :: Gamma_plus(:)
    integer(kind=4),intent(out) :: Indof2ndPhonon_minus(:)
    integer(kind=4),intent(out) :: Indof3rdPhonon_minus(:)
    real(kind=8),intent(out) :: Gamma_minus(:)
    real(kind=8),intent(out) :: rate_scatt(Nbands,Nlist),rate_scatt_plus(Nbands,Nlist),rate_scatt_minus(Nbands,Nlist)
    real(kind=8),intent(out) :: WP3_plus(Nbands,Nlist)
    real(kind=8),intent(out) :: WP3_minus(Nbands,Nlist)

    integer(kind=4) :: i
    integer(kind=4) :: ll
    integer(kind=4) :: mm
    integer(kind=4) :: event_index,branch2,branch3,nacoustic,ao_channel
    integer(kind=4) :: maxsize
    integer(kind=4) :: Ntotal_plus
    integer(kind=4) :: Ntotal_minus
    integer(kind=4) :: Naccum_plus(Nbands*Nlist)
    integer(kind=4) :: Naccum_minus(Nbands*Nlist)
    integer(kind=4),allocatable :: Indof2ndPhonon(:)
    integer(kind=4),allocatable :: Indof3rdPhonon(:)
    integer(kind=4),allocatable :: Indof2ndPhonon_plus_reduce(:)
    integer(kind=4),allocatable :: Indof3rdPhonon_plus_reduce(:)
    integer(kind=4),allocatable :: Indof2ndPhonon_minus_reduce(:)
    integer(kind=4),allocatable :: Indof3rdPhonon_minus_reduce(:)
    real(kind=8) :: rate_scatt_plus_reduce(Nbands,Nlist),rate_scatt_minus_reduce(Nbands,Nlist)
    real(kind=8),allocatable :: Gamma0(:)
    real(kind=8),allocatable :: Gamma_plus_reduce(:)
    real(kind=8),allocatable :: Gamma_minus_reduce(:)
    real(kind=8) :: WP3_plus_reduce(Nbands*Nlist)
    real(kind=8) :: WP3_minus_reduce(Nbands*Nlist)
    real(kind=8) :: rate_scatt_ao3_reduce(4,Nbands,Nlist)
    real(kind=8) :: rate_scatt_ao3_eig_reduce(4,Nbands,Nlist)
    real(kind=8) :: rate_scatt_ao3_top3_reduce(4,Nbands,Nlist)
    integer(kind=4) :: q2_idx, q3_idx

    maxsize=max(maxval(N_plus),maxval(N_minus))
    allocate(Indof2ndPhonon(maxsize))
    allocate(Indof3rdPhonon(maxsize))
    allocate(Gamma0(maxsize))

    Naccum_plus(1)=0
    Naccum_minus(1)=0
    do mm=2,Nbands*Nlist
       Naccum_plus(mm)=Naccum_plus(mm-1)+N_plus(mm-1)
       Naccum_minus(mm)=Naccum_minus(mm-1)+N_minus(mm-1)
    end do
    Ntotal_plus=sum(N_plus)
    Ntotal_minus=sum(N_minus)

    allocate(Indof2ndPhonon_plus_reduce(Ntotal_plus))
    allocate(Indof3rdPhonon_plus_reduce(Ntotal_plus))
    allocate(Indof2ndPhonon_minus_reduce(Ntotal_minus))
    allocate(Indof3rdPhonon_minus_reduce(Ntotal_minus))
    allocate(Gamma_plus_reduce(Ntotal_plus))
    allocate(Gamma_minus_reduce(Ntotal_minus))

    Indof2ndPhonon_plus_reduce=0
    Indof3rdPhonon_plus_reduce=0
    Indof2ndPhonon_minus_reduce=0
    Indof3rdPhonon_minus_reduce=0
    Gamma_plus_reduce=0.d0
    Gamma_minus_reduce=0.d0
    rate_scatt_plus_reduce=0.d0
    rate_scatt_minus_reduce=0.d0
    WP3_plus=0.d0
    WP3_minus=0.d0
    WP3_plus_reduce=0.d0
    WP3_minus_reduce=0.d0
    rate_scatt_ao3_reduce=0.d0
    rate_scatt_ao3_eig_reduce=0.d0
    rate_scatt_ao3_top3_reduce=0.d0
    if (allocated(rate_scatt_ao3)) deallocate(rate_scatt_ao3)
    allocate(rate_scatt_ao3(4,Nbands,Nlist))
    rate_scatt_ao3=0.d0
    if (allocated(rate_scatt_ao3_eig)) deallocate(rate_scatt_ao3_eig)
    allocate(rate_scatt_ao3_eig(4,Nbands,Nlist))
    rate_scatt_ao3_eig=0.d0
    if (allocated(rate_scatt_ao3_top3)) deallocate(rate_scatt_ao3_top3)
    allocate(rate_scatt_ao3_top3(4,Nbands,Nlist))
    rate_scatt_ao3_top3=0.d0

    do mm=myid+1,Nbands*NList,numprocs
       i=modulo(mm-1,Nbands)+1
       ll=int((mm-1)/Nbands)+1
       if(N_plus(mm).ne.0) then
          call Ind_plus(mm,N_plus(mm),energy,velocity,eigenvect,Nlist,List,&
               Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
               Indof2ndPhonon(1:N_plus(mm)),Indof3rdPhonon(1:N_plus(mm)),&
               Gamma0(1:N_plus(mm)),WP3_plus_reduce(mm))
          Indof2ndPhonon_plus_reduce((Naccum_plus(mm)+1):(Naccum_plus(mm)+N_plus(mm)))=&
               Indof2ndPhonon(1:N_plus(mm))
          Indof3rdPhonon_plus_reduce((Naccum_plus(mm)+1):(Naccum_plus(mm)+N_plus(mm)))=&
               Indof3rdPhonon(1:N_plus(mm))
          Gamma_plus_reduce((Naccum_plus(mm)+1):(Naccum_plus(mm)+N_plus(mm)))=&
               Gamma0(1:N_plus(mm))
          rate_scatt_plus_reduce(i,ll)=sum(Gamma0(1:N_plus(mm)))
          do event_index=1,N_plus(mm)
             branch2=modulo(Indof2ndPhonon(event_index)-1,Nbands)+1
             branch3=modulo(Indof3rdPhonon(event_index)-1,Nbands)+1
             q2_idx=int((Indof2ndPhonon(event_index)-1)/Nbands)+1
             q3_idx=int((Indof3rdPhonon(event_index)-1)/Nbands)+1
             nacoustic=merge(1,0,i.le.3)+merge(1,0,branch2.le.3)+merge(1,0,branch3.le.3)
             ao_channel=4-nacoustic
             rate_scatt_ao3_reduce(ao_channel,i,ll)=rate_scatt_ao3_reduce(ao_channel,i,ll)+Gamma0(event_index)
             call accum_ao3_eig(Gamma0(event_index), List(ll), i, q2_idx, branch2, q3_idx, branch3, &
                  rate_scatt_ao3_eig_reduce(:,i,ll), rate_scatt_ao3_top3_reduce(:,i,ll))
          end do
       end if
       if(N_minus(mm).ne.0) then
          call Ind_minus(mm,N_minus(mm),energy,velocity,eigenvect,Nlist,List,&
               Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
               Indof2ndPhonon(1:N_minus(mm)),Indof3rdPhonon(1:N_minus(mm)),&
               Gamma0(1:N_minus(mm)),WP3_minus_reduce(mm))
          Indof2ndPhonon_minus_reduce((Naccum_minus(mm)+1):(Naccum_minus(mm)+N_minus(mm)))=&
               Indof2ndPhonon(1:N_minus(mm))
          Indof3rdPhonon_minus_reduce((Naccum_minus(mm)+1):(Naccum_minus(mm)+N_minus(mm)))=&
               Indof3rdPhonon(1:N_minus(mm))
          Gamma_minus_reduce((Naccum_minus(mm)+1):(Naccum_minus(mm)+N_minus(mm)))=&
               Gamma0(1:N_minus(mm))
          rate_scatt_minus_reduce(i,ll)=sum(Gamma0(1:N_minus(mm)))*5.D-1
          do event_index=1,N_minus(mm)
             branch2=modulo(Indof2ndPhonon(event_index)-1,Nbands)+1
             branch3=modulo(Indof3rdPhonon(event_index)-1,Nbands)+1
             q2_idx=int((Indof2ndPhonon(event_index)-1)/Nbands)+1
             q3_idx=int((Indof3rdPhonon(event_index)-1)/Nbands)+1
             nacoustic=merge(1,0,i.le.3)+merge(1,0,branch2.le.3)+merge(1,0,branch3.le.3)
             ao_channel=4-nacoustic
             rate_scatt_ao3_reduce(ao_channel,i,ll)=rate_scatt_ao3_reduce(ao_channel,i,ll)+Gamma0(event_index)*5.d-1
             call accum_ao3_eig(Gamma0(event_index)*5.d-1, List(ll), i, q2_idx, branch2, q3_idx, branch3, &
                  rate_scatt_ao3_eig_reduce(:,i,ll), rate_scatt_ao3_top3_reduce(:,i,ll))
          end do
       end if
    end do

    deallocate(Gamma0)
    deallocate(Indof3rdPhonon)
    deallocate(Indof2ndPhonon)

    call MPI_ALLREDUCE(Indof2ndPhonon_plus_reduce,Indof2ndPhonon_plus,&
         Ntotal_plus,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(Indof3rdPhonon_plus_reduce,Indof3rdPhonon_plus,&
         Ntotal_plus,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(Indof2ndPhonon_minus_reduce,Indof2ndPhonon_minus,&
         Ntotal_minus,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(Indof3rdPhonon_minus_reduce,Indof3rdPhonon_minus,&
         Ntotal_minus,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(Gamma_plus_reduce,Gamma_plus,Ntotal_plus,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(Gamma_minus_reduce,Gamma_minus,Ntotal_minus,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(rate_scatt_plus_reduce,rate_scatt_plus,Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(rate_scatt_minus_reduce,rate_scatt_minus,Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(WP3_plus_reduce,WP3_plus,Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(WP3_minus_reduce,WP3_minus,Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(rate_scatt_ao3_reduce,rate_scatt_ao3,4*Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(rate_scatt_ao3_eig_reduce,rate_scatt_ao3_eig,4*Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    call MPI_ALLREDUCE(rate_scatt_ao3_top3_reduce,rate_scatt_ao3_top3,4*Nbands*Nlist,MPI_DOUBLE_PRECISION,&
         MPI_SUM,MPI_COMM_WORLD,ll)
    rate_scatt=rate_scatt_plus+rate_scatt_minus

    deallocate(Indof2ndPhonon_plus_reduce)
    deallocate(Indof3rdPhonon_plus_reduce)
    deallocate(Indof2ndPhonon_minus_reduce)
    deallocate(Indof3rdPhonon_minus_reduce)
    deallocate(Gamma_plus_reduce)
    deallocate(Gamma_minus_reduce)
  end subroutine Ind_driver

 
  ! Compute the number of allowed absorption processes and their contribution
  ! to phase space.
  subroutine NP_plus(mm,energy,velocity,Nlist,List,IJK,N_plus,P_plus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    integer(kind=4),intent(out) :: N_plus
    real(kind=8),intent(out) :: P_plus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss
    real(kind=8) :: sigma
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

    do ii=0,Ngrid(1)-1        ! G1 direction
       do jj=0,Ngrid(2)-1     ! G2 direction
          do kk=0,Ngrid(3)-1  ! G3 direction
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_plus=0
    P_plus=0.d00
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
       do j=1,Nbands
          do ii=1,nptk
             qprime=IJK(:,ii)
             omegap=energy(ii,j)
             !--------BEGIN absorption process-----------
             do k=1,Nbands
                qdprime=q+qprime
                qdprime=modulo(qdprime,Ngrid)
                ss=Index_N(qdprime(1),qdprime(2),qdprime(3))
                omegadp=energy(ss,k)
                if ((omegap.ne.0).and.(omegadp.ne.0)) then
                   sigma=scalebroad*base_sigma(&
                        velocity(ii,j,:)-&
                        velocity(ss,k,:))
                   if(abs(omega+omegap-omegadp).le.(2.d0*sigma)) then
                   !-------- call ws_cell function to distinguish normal and
                   !umklapp processes
                   call ws_cell(q,shortest_q)
                   call ws_cell(qprime,shortest_qprime)
                   call ws_cell(qdprime,shortest_qdprime)
                   !----------------------Normal process condition
                   if (normal) then
                   if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                       abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                       abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                   !-----------------------------------------------------------
                      N_plus=N_plus+1
                      P_plus=P_plus+&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*nptk**2*nbands**3)
                   end if
                   !---------------------Umklapp process condition
                   else if (umklapp) then
                   if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))>1e-10.or.&
                       abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))>1e-10.or.&
                       abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))>1e-10) then
                   !-----------------------------------------------------------
                      N_plus=N_plus+1
                      P_plus=P_plus+&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*nptk**2*nbands**3)
                   end if
                   !-------------------total scattering process
                   else
                   !-----------------------------------------------------------
                      N_plus=N_plus+1
                      P_plus=P_plus+&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*nptk**2*nbands**3)
                   end if
                   end if
                end if
             end do ! k
             !--------END absorption process-------------!
          end do ! ii
       end do  ! j
    end if
  end subroutine NP_plus

  ! Same as NP_plus, but for emission processes.
  subroutine NP_minus(mm,energy,velocity,Nlist,List,IJK,N_minus,P_minus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    integer(kind=4),intent(out) :: N_minus
    real(kind=8),intent(out) :: P_minus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss
    real(kind=8) :: sigma
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

    do ii=0,Ngrid(1)-1        ! G1 direction
       do jj=0,Ngrid(2)-1     ! G2 direction
          do kk=0,Ngrid(3)-1  ! G3 direction
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_minus=0
    P_minus=0.d00
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
       do j=1,Nbands
          do ii=1,nptk
             qprime=IJK(:,ii)
             omegap=energy(ii,j)
             !--------BEGIN emission process-----------
             do k=1,Nbands
                qdprime=q-qprime
                qdprime=modulo(qdprime,Ngrid)
                ss=Index_N(qdprime(1),qdprime(2),qdprime(3))
                omegadp=energy(ss,k)
                if ((omegap.ne.0).and.(omegadp.ne.0)) then
                   sigma=scalebroad*base_sigma(&
                        velocity(ii,j,:)-&
                        velocity(ss,k,:))
                   if(abs(omega-omegap-omegadp).le.(2.d0*sigma)) then
                   !-------- call ws_cell function to distinguish normal and
                   !umklapp processes
                   call ws_cell(q,shortest_q)
                   call ws_cell(qprime,shortest_qprime)
                   call ws_cell(qdprime,shortest_qdprime)
                   !----------------------Normal process condition
                   if (normal) then
                   if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                       abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                       abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                    !-----------------------------------------------------------------------------
                      N_minus=N_minus+1
                      P_minus=P_minus+&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*nptk**2*nbands**3)
                   end if
                   !--------------------Umklapp process condition
                   else if (umklapp) then
                   if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))>1e-10.or.&
                       abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))>1e-10.or.&
                       abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))>1e-10) then
                    !-----------------------------------------------------------------------------
                      N_minus=N_minus+1
                      P_minus=P_minus+&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*nptk**2*nbands**3)
                   end if
                   !--------------------total scattering process
                   else
                    !-----------------------------------------------------------------------------
                      N_minus=N_minus+1
                      P_minus=P_minus+&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*nptk**2*nbands**3)
                   end if
                   end if
                end if
             end do ! k
             !--------END emission process-------------!
          end do ! ii
       end do  ! j
    end if
  end subroutine NP_minus


  ! Compute the number of allowed absorption processes and their contribution
  ! to phase space using sampling method.
  subroutine NP_plus_sample(mm,energy,velocity,Nlist,List,IJK,N_plus,P_plus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    integer(kind=4),intent(out) :: N_plus
    real(kind=8),intent(out) :: P_plus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss
    real(kind=8) :: sigma
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

   ! ----------- sampling method add -----------
    integer(kind=4) :: nn, rand_num, iter
    real :: rand_matrix(num_sample_process_3ph_phase_space),rand
   ! ----------- end sampling method add -----------

    do ii=0,Ngrid(1)-1        ! G1 direction
       do jj=0,Ngrid(2)-1     ! G2 direction
          do kk=0,Ngrid(3)-1  ! G3 direction
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_plus=0
    P_plus=0.d00
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: ss is momentum [1:nptk], k is energy [1:Nband]
      call random_seed()
      call random_number(rand_matrix)
      do iter=1,num_sample_process_3ph_phase_space
         rand = rand_matrix(iter-1)
         rand_num = FLOOR(INT(Nbands*nptk*Nbands)*rand)+1  ! generate random integer in [1,Nbands*nptk*Nbands]
         nn = int((rand_num-1)/Nbands)+1 ! get a random phonon number for 2nd phonon
         k = modulo(rand_num-1,Nbands)+1 ! phonon3 branch [1:Nband]
         j=modulo(nn-1,Nbands)+1 ! phonon2 branch [1:Nband]
         ii=int((nn-1)/Nbands)+1 ! phonon2 momentum [1:nptk]
      ! ----------- end sampling method add -----------
         qprime=IJK(:,ii)
         omegap=energy(ii,j)
         !--------BEGIN absorption process-----------
         qdprime=q+qprime
         qdprime=modulo(qdprime,Ngrid)
         ss=Index_N(qdprime(1),qdprime(2),qdprime(3)) ! phonon3 momentum [1:nptk]
         omegadp=energy(ss,k)
         if ((omegap.ne.0).and.(omegadp.ne.0)) then
            sigma=scalebroad*base_sigma(&
               velocity(ii,j,:)-&
               velocity(ss,k,:))
            if(abs(omega+omegap-omegadp).le.(2.d0*sigma)) then

            !-------- call ws_cell function to distinguish normal and
            !umklapp processes
            call ws_cell(q,shortest_q)
            call ws_cell(qprime,shortest_qprime)
            call ws_cell(qdprime,shortest_qdprime)
            !----------------------Normal process condition
            if (normal) then
            if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
               abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
               abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
            !-----------------------------------------------------------
               N_plus=N_plus+1
               P_plus=P_plus+&
                  exp(-(omega+omegap-omegadp)**2/(sigma**2))/&
                  (sigma*sqrt(Pi)*nptk**2*nbands**3)
            end if
            !---------------------Umklapp process condition
            else if (umklapp) then
            if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))>1e-10.or.&
               abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))>1e-10.or.&
               abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))>1e-10) then
            !-----------------------------------------------------------
               N_plus=N_plus+1
               P_plus=P_plus+&
                  exp(-(omega+omegap-omegadp)**2/(sigma**2))/&
                  (sigma*sqrt(Pi)*nptk**2*nbands**3)
            end if
            !-------------------total scattering process
            else
            !-----------------------------------------------------------
               N_plus=N_plus+1
               P_plus=P_plus+&
                  exp(-(omega+omegap-omegadp)**2/(sigma**2))/&
                  (sigma*sqrt(Pi)*nptk**2*nbands**3)
            end if
            end if
         end if
         !--------END absorption process-------------!
      end do ! iter
    end if
   ! ----------- sampling method add -----------
    N_plus = INT(REAL(N_plus, 8)/num_sample_process_3ph_phase_space*Nbands*nptk*Nbands, 4)   ! must first do the division and then do the multiplication. Otherwise it will overflow the max of int32
    P_plus = P_plus*Nbands*nptk*Nbands/num_sample_process_3ph_phase_space
   ! ----------- end sampling method add -----------

  end subroutine NP_plus_sample

  ! Same as NP_plus, but for emission processes using sampling method.
  subroutine NP_minus_sample(mm,energy,velocity,Nlist,List,IJK,N_minus,P_minus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    integer(kind=4),intent(out) :: N_minus
    real(kind=8),intent(out) :: P_minus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss
    real(kind=8) :: sigma
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

   ! ----------- sampling method add -----------
    integer(kind=4) :: nn, rand_num, iter
    real :: rand_matrix(num_sample_process_3ph_phase_space),rand
   ! ----------- end sampling method add -----------

    do ii=0,Ngrid(1)-1        ! G1 direction
       do jj=0,Ngrid(2)-1     ! G2 direction
          do kk=0,Ngrid(3)-1  ! G3 direction
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_minus=0
    P_minus=0.d00
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: ss is momentum [1:nptk], k is energy [1:Nband]
      call random_seed()
      call random_number(rand_matrix)
      do iter=1,num_sample_process_3ph_phase_space
         rand = rand_matrix(iter-1)
         rand_num = FLOOR(INT(Nbands*nptk*Nbands)*rand)+1  ! generate random integer in [1,Nbands*nptk*Nbands]
         nn = int((rand_num-1)/Nbands)+1 ! get a random phonon number for 2nd phonon
         k = modulo(rand_num-1,Nbands)+1 ! phonon3 branch [1:Nband]
         j=modulo(nn-1,Nbands)+1 ! phonon2 branch [1:Nband]
         ii=int((nn-1)/Nbands)+1 ! phonon2 momentum [1:nptk]
      ! ----------- end sampling method add -----------
         qprime=IJK(:,ii)
         omegap=energy(ii,j)
         !--------BEGIN emission process-----------
         qdprime=q-qprime
         qdprime=modulo(qdprime,Ngrid)
         ss=Index_N(qdprime(1),qdprime(2),qdprime(3)) ! phonon3 momentum [1:nptk]
         omegadp=energy(ss,k)
         if ((omegap.ne.0).and.(omegadp.ne.0)) then
            sigma=scalebroad*base_sigma(&
               velocity(ii,j,:)-&
               velocity(ss,k,:))
            if(abs(omega-omegap-omegadp).le.(2.d0*sigma)) then
            !-------- call ws_cell function to distinguish normal and
            !umklapp processes
            call ws_cell(q,shortest_q)
            call ws_cell(qprime,shortest_qprime)
            call ws_cell(qdprime,shortest_qdprime)
            !----------------------Normal process condition
            if (normal) then
            if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
               abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
               abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
            !-----------------------------------------------------------------------------
               N_minus=N_minus+1
               P_minus=P_minus+&
                  exp(-(omega-omegap-omegadp)**2/(sigma**2))/&
                  (sigma*sqrt(Pi)*nptk**2*nbands**3)
            end if
            !--------------------Umklapp process condition
            else if (umklapp) then
            if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))>1e-10.or.&
               abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))>1e-10.or.&
               abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))>1e-10) then
            !-----------------------------------------------------------------------------
               N_minus=N_minus+1
               P_minus=P_minus+&
                  exp(-(omega-omegap-omegadp)**2/(sigma**2))/&
                  (sigma*sqrt(Pi)*nptk**2*nbands**3)
            end if
            !--------------------total scattering process
            else
            !-----------------------------------------------------------------------------
               N_minus=N_minus+1
               P_minus=P_minus+&
                  exp(-(omega-omegap-omegadp)**2/(sigma**2))/&
                  (sigma*sqrt(Pi)*nptk**2*nbands**3)
            end if
            end if
         end if
      !--------END emission process-------------!
      end do ! iter
    end if
   ! ----------- end sampling method add -----------
    N_minus = INT(REAL(N_minus, 8)/num_sample_process_3ph_phase_space*Nbands*nptk*Nbands, 4)   ! must first do the division and then do the multiplication. Otherwise it will overflow the max of int32
    P_minus = P_minus*Nbands*nptk*Nbands/num_sample_process_3ph_phase_space
   ! ----------- end sampling method add -----------

  end subroutine NP_minus_sample

 
  ! Wrapper around NP_plus and NP_minus that splits the work among processors.
  subroutine NP_driver(energy,velocity,Nlist,List,IJK,&
       N_plus,Pspace_plus_total,N_minus,Pspace_minus_total)
    implicit none

    include "mpif.h"

    real(kind=8),intent(in) :: energy(nptk,nbands)
    real(kind=8),intent(in) :: velocity(nptk,nbands,3)
    integer(kind=4),intent(in) :: NList
    integer(kind=4),intent(in) :: List(Nlist)
    integer(kind=4),intent(in) :: IJK(3,nptk)
    integer(kind=4),intent(out) :: N_plus(Nlist*Nbands)
    integer(kind=4),intent(out) :: N_minus(Nlist*Nbands)
    real(kind=8),intent(out) :: Pspace_plus_total(Nbands,Nlist)
    real(kind=8),intent(out) :: Pspace_minus_total(Nbands,Nlist)

    integer(kind=4) :: mm
    integer(kind=4) :: N_plus_reduce(Nlist*Nbands)
    integer(kind=4) :: N_minus_reduce(Nlist*Nbands)
    real(kind=8) :: Pspace_plus_reduce(Nlist*Nbands)
    real(kind=8) :: Pspace_minus_reduce(Nlist*Nbands)

    Pspace_plus_total=0.d0
    Pspace_plus_reduce=0.d0
    Pspace_minus_total=0.d0
    Pspace_minus_reduce=0.d0
    N_plus=0
    N_minus=0
    N_plus_reduce=0
    N_minus_reduce=0

    do mm=myid+1,Nbands*Nlist,numprocs
       if (energy(List(int((mm-1)/Nbands)+1),modulo(mm-1,Nbands)+1).le.omega_max) then
         if (num_sample_process_3ph_phase_space==-1) then ! do not sample
            call NP_plus(mm,energy,velocity,Nlist,List,IJK,&
               N_plus_reduce(mm),Pspace_plus_reduce(mm))
            call NP_minus(mm,energy,velocity,Nlist,List,IJK,&
               N_minus_reduce(mm),Pspace_minus_reduce(mm))
         else ! do sampling method
            call NP_plus_sample(mm,energy,velocity,Nlist,List,IJK,&
               N_plus_reduce(mm),Pspace_plus_reduce(mm))
            call NP_minus_sample(mm,energy,velocity,Nlist,List,IJK,&
               N_minus_reduce(mm),Pspace_minus_reduce(mm))
         endif
       endif
    end do

    call MPI_ALLREDUCE(N_plus_reduce,N_plus,Nbands*Nlist,MPI_INTEGER,&
         MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(N_minus_reduce,N_minus,Nbands*Nlist,MPI_INTEGER,&
         MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(Pspace_plus_reduce,Pspace_plus_total,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(Pspace_minus_reduce,Pspace_minus_total,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
  end subroutine NP_driver


  ! RTA-only version of Ind_plus.
  subroutine RTA_plus(mm,energy,velocity,eigenvect,Nlist,List,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
       Gamma_plus,WP3_plus,Gamma_plus_N,Gamma_plus_U,Gamma_ao)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_plus,WP3_plus
    real(kind=8),intent(out) :: Gamma_plus_N,Gamma_plus_U
    real(kind=8),intent(out) :: Gamma_ao(4)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3)
    real(kind=8) :: WP3
    complex(kind=8) :: Vp

    Gamma_plus=0.d00
    Gamma_plus_N=0.d00
    Gamma_plus_U=0.d00
    Gamma_ao=0.d00

    WP3_plus=0.d00
  
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
       do j=1,Nbands
          do ii=1,nptk
             qprime=IJK(:,ii)
             realqprime=matmul(rlattvec,qprime/dble(ngrid))
             omegap=energy(ii,j)
             fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
             !--------BEGIN absorption process-----------
             do k=1,Nbands
                qdprime=q+qprime
                qdprime=modulo(qdprime,Ngrid)
                realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
                ss=Index_N(qdprime(1),qdprime(2),qdprime(3))
                omegadp=energy(ss,k)
                if ((omegap.ne.0).and.(omegadp.ne.0)) then
                   sigma=scalebroad*base_sigma(&
                        velocity(ii,j,:)-&
                        velocity(ss,k,:))
                   if(abs(omega+omegap-omegadp).le.(2.d0*sigma)) then
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      WP3=(fBEprime-fBEdprime)*&
                           exp(-(omega+omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_plus=WP3_plus+WP3
                      if (.not.onlyharmonic) then
                      Vp=Vp_plus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      Gamma_plus=Gamma_plus+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)
                      ao_channel=4-nacoustic
                      Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      !======================Normal and Umklapp scattering===========================
                      !-------- call ws_cell function to distinguish normal and umklapp processes
                      call ws_cell(q,shortest_q)
                      call ws_cell(qprime,shortest_qprime)
                      call ws_cell(qdprime,shortest_qdprime)
                      !----------------------Normal process condition
                      if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                          abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                          abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                         Gamma_plus_N=Gamma_plus_N+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      else
                         Gamma_plus_U=Gamma_plus_U+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      endif
                      !==============================================================================================
                      endif
                   end if
                end if
             end do ! k
             !--------END absorption process-------------!
          end do ! ii
       end do  ! j
       WP3_plus=WP3_plus/nptk
    end if
    Gamma_plus=Gamma_plus*5.60626442*1.d8/nptk ! THz
    Gamma_plus_N=Gamma_plus_N*5.60626442*1.d8/nptk ! THz
    Gamma_plus_U=Gamma_plus_U*5.60626442*1.d8/nptk ! THz
    Gamma_ao=Gamma_ao*5.60626442*1.d8/nptk ! THz
  end subroutine RTA_plus

  ! RTA-only version of Ind_minus.
  subroutine RTA_minus(mm,energy,velocity,eigenvect,Nlist,List,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
       Gamma_minus,WP3_minus,Gamma_minus_N,Gamma_minus_U,Gamma_ao)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_minus,WP3_minus
    real(kind=8),intent(out) :: Gamma_minus_N,Gamma_minus_U
    real(kind=8),intent(out) :: Gamma_ao(4)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k,N_minus_count
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime
    real(kind=8) ::  omega,omegap,omegadp
    real(kind=8) :: realqprime(3),realqdprime(3)
    real(kind=8) :: WP3
    complex(kind=8) :: Vp

    Gamma_minus=0.d00
    Gamma_minus_N=0.d00
    Gamma_minus_U=0.d00
    Gamma_ao=0.d00
    WP3_minus=0.d00

    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_minus_count=0
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
       do j=1,Nbands
          do ii=1,nptk
             qprime=IJK(:,ii)
             realqprime=matmul(rlattvec,qprime/dble(ngrid))
             omegap=energy(ii,j)
             fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
             !--------BEGIN emission process-----------
             do k=1,Nbands
                qdprime=q-qprime
                qdprime=modulo(qdprime,Ngrid)
                realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
                ss=Index_N(qdprime(1),qdprime(2),qdprime(3))
                omegadp=energy(ss,k)
                if ((omegap.ne.0).and.(omegadp.ne.0)) then
                   sigma=scalebroad*base_sigma(&
                        velocity(ii,j,:)-&
                        velocity(ss,k,:))
                   if (abs(omega-omegap-omegadp).le.(2.d0*sigma)) then
                      fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                      WP3=(fBEprime+fBEdprime+1)*&
                           exp(-(omega-omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                           (omega*omegap*omegadp)
                      WP3_minus=WP3_minus+WP3
                      if (.not.onlyharmonic) then
                      Vp=Vp_minus(i,j,k,list(ll),ii,ss,&
                           realqprime,realqdprime,eigenvect,&
                           Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
                      Gamma_minus=Gamma_minus+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)
                      ao_channel=4-nacoustic
                      Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*pi/4.d0*WP3*abs(Vp)**2
                     !---------------------------Normal and Umklapp scattering rates---------------------------
                     !-------- call ws_cell function to distinguish normal and umklapp processes
                     call ws_cell(q,shortest_q)
                     call ws_cell(qprime,shortest_qprime)
                     call ws_cell(qdprime,shortest_qdprime)
                     !----------------------Normal process condition----------------------
                      if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                          abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                          abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                         Gamma_minus_N=Gamma_minus_N+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      else
                         Gamma_minus_U=Gamma_minus_U+hbarp*pi/4.d0*WP3*abs(Vp)**2
                      endif
                     !==================================================                     
                      endif
                   end if
                end if
             end do ! k
             !--------END emission process-------------
          end do ! ii
       end do  ! j
       WP3_minus=WP3_minus*5.d-1/nptk

    end if
    Gamma_minus=Gamma_minus*5.60626442*1.d8/nptk
    Gamma_minus_N=Gamma_minus_N*5.60626442*1.d8/nptk
    Gamma_minus_U=Gamma_minus_U*5.60626442*1.d8/nptk
    Gamma_ao=Gamma_ao*5.60626442*1.d8/nptk

  end subroutine RTA_minus

  ! RTA-only version of Ind_plus using sampling method.
  subroutine RTA_plus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
       Gamma_plus,WP3_plus,Gamma_plus_N,Gamma_plus_U,Gamma_ao)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_plus,WP3_plus
    real(kind=8),intent(out) :: Gamma_plus_N,Gamma_plus_U
    real(kind=8),intent(out) :: Gamma_ao(4)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime
    real(kind=8) :: omega,omegap,omegadp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3)
    real(kind=8) :: WP3
    complex(kind=8) :: Vp

   ! ----------- sampling method add -----------
    integer(kind=4) :: nn, rand_num, iter
    real :: rand_matrix(num_sample_process_3ph),rand
   ! ----------- end sampling method add -----------

    Gamma_plus=0.d00
    Gamma_plus_N=0.d00
    Gamma_plus_U=0.d00
    Gamma_ao=0.d00

    WP3_plus=0.d00
  
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)
    if(omega.ne.0) then

      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: ss is momentum [1:nptk], k is energy [1:Nband]
      call random_seed()
      call random_number(rand_matrix)
      do iter=1,num_sample_process_3ph
         rand = rand_matrix(iter-1)
         rand_num = FLOOR(INT(Nbands*nptk*Nbands)*rand)+1  ! generate random integer in [1,Nbands*nptk*Nbands]
         nn = int((rand_num-1)/Nbands)+1 ! get a random phonon number for 2nd phonon
         k = modulo(rand_num-1,Nbands)+1 ! phonon3 branch [1:Nband]
         j=modulo(nn-1,Nbands)+1 ! phonon2 branch [1:Nband]
         ii=int((nn-1)/Nbands)+1 ! phonon2 momentum [1:nptk]
      ! ----------- end sampling method add -----------

         qprime=IJK(:,ii)
         realqprime=matmul(rlattvec,qprime/dble(ngrid))
         omegap=energy(ii,j)
         fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
         !--------BEGIN absorption process-----------
         qdprime=q+qprime
         qdprime=modulo(qdprime,Ngrid)
         realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
         ss=Index_N(qdprime(1),qdprime(2),qdprime(3)) ! phonon3 momentum [1:nptk]
         omegadp=energy(ss,k)
         if ((omegap.ne.0).and.(omegadp.ne.0)) then ! obey energy conservation
            sigma=scalebroad*base_sigma(&
               velocity(ii,j,:)-&
               velocity(ss,k,:))
            if(abs(omega+omegap-omegadp).le.(2.d0*sigma)) then
               fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
               WP3=(fBEprime-fBEdprime)*&
                  exp(-(omega+omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                  (omega*omegap*omegadp)
               WP3_plus=WP3_plus+WP3
               if (.not.onlyharmonic) then
               Vp=Vp_plus(i,j,k,list(ll),ii,ss,&
                  realqprime,realqdprime,eigenvect,&
                  Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
               Gamma_plus=Gamma_plus+hbarp*pi/4.d0*WP3*abs(Vp)**2
               nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)
               ao_channel=4-nacoustic
               Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*pi/4.d0*WP3*abs(Vp)**2
               !======================Normal and Umklapp scattering===========================
               !-------- call ws_cell function to distinguish normal and umklapp processes
               call ws_cell(q,shortest_q)
               call ws_cell(qprime,shortest_qprime)
               call ws_cell(qdprime,shortest_qdprime)
               !----------------------Normal process condition
               if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                  abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                  abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                  Gamma_plus_N=Gamma_plus_N+hbarp*pi/4.d0*WP3*abs(Vp)**2
               else
                  Gamma_plus_U=Gamma_plus_U+hbarp*pi/4.d0*WP3*abs(Vp)**2
               endif
               !==============================================================================================
               endif
            end if
         end if ! end energy conservation
         !--------END absorption process-------------!
      end do ! iter
       WP3_plus=WP3_plus/nptk
    end if
   ! ----------- sampling method add -----------
    Gamma_plus = Gamma_plus*Nbands*nptk*Nbands/num_sample_process_3ph
    Gamma_plus_N = Gamma_plus_N*Nbands*nptk*Nbands/num_sample_process_3ph
    Gamma_plus_U = Gamma_plus_U*Nbands*nptk*Nbands/num_sample_process_3ph
    Gamma_ao = Gamma_ao*Nbands*nptk*Nbands/num_sample_process_3ph
    WP3_plus=WP3_plus*Nbands*nptk*Nbands/num_sample_process_3ph
   ! ----------- end sampling method add -----------

    Gamma_plus=Gamma_plus*5.60626442*1.d8/nptk ! THz
    Gamma_plus_N=Gamma_plus_N*5.60626442*1.d8/nptk ! THz
    Gamma_plus_U=Gamma_plus_U*5.60626442*1.d8/nptk ! THz
    Gamma_ao=Gamma_ao*5.60626442*1.d8/nptk ! THz
  end subroutine RTA_plus_sample

  ! RTA-only version of Ind_minus using sampling method.
  subroutine RTA_minus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
       Gamma_minus,WP3_minus,Gamma_minus_N,Gamma_minus_U,Gamma_ao)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_minus,WP3_minus
    real(kind=8),intent(out) :: Gamma_minus_N,Gamma_minus_U
    real(kind=8),intent(out) :: Gamma_ao(4)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),i,j,k,N_minus_count
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime
    real(kind=8) ::  omega,omegap,omegadp
    real(kind=8) :: realqprime(3),realqdprime(3)
    real(kind=8) :: WP3
    complex(kind=8) :: Vp

   ! ----------- sampling method add -----------
    integer(kind=4) :: nn, rand_num, iter
    real :: rand_matrix(num_sample_process_3ph),rand
   ! ----------- end sampling method add -----------

    Gamma_minus=0.d00
    Gamma_minus_N=0.d00
    Gamma_minus_U=0.d00
    Gamma_ao=0.d00
    WP3_minus=0.d00

    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
             Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    N_minus_count=0
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if(omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: ss is momentum [1:nptk], k is energy [1:Nband]
      call random_seed()
      call random_number(rand_matrix)
      do iter=1,num_sample_process_3ph
         rand = rand_matrix(iter-1)
         rand_num = FLOOR(INT(Nbands*nptk*Nbands)*rand)+1  ! generate random integer in [1,Nbands*nptk*Nbands]
         nn = int((rand_num-1)/Nbands)+1 ! get a random phonon number for 2nd phonon
         k = modulo(rand_num-1,Nbands)+1 ! phonon3 branch [1:Nband]
         j=modulo(nn-1,Nbands)+1 ! phonon2 branch [1:Nband]
         ii=int((nn-1)/Nbands)+1 ! phonon2 momentum [1:nptk]
      ! ----------- end sampling method add -----------

         qprime=IJK(:,ii)
         realqprime=matmul(rlattvec,qprime/dble(ngrid))
         omegap=energy(ii,j)
         fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
         !--------BEGIN emission process-----------
         qdprime=q-qprime
         qdprime=modulo(qdprime,Ngrid)
         realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
         ss=Index_N(qdprime(1),qdprime(2),qdprime(3)) ! phonon3 momentum [1:nptk]
         omegadp=energy(ss,k)
         if ((omegap.ne.0).and.(omegadp.ne.0)) then
            sigma=scalebroad*base_sigma(&
               velocity(ii,j,:)-&
               velocity(ss,k,:))
            if (abs(omega-omegap-omegadp).le.(2.d0*sigma)) then
               fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
               WP3=(fBEprime+fBEdprime+1)*&
                  exp(-(omega-omegap-omegadp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                  (omega*omegap*omegadp)
               WP3_minus=WP3_minus+WP3
               if (.not.onlyharmonic) then
               Vp=Vp_minus(i,j,k,list(ll),ii,ss,&
                  realqprime,realqdprime,eigenvect,&
                  Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k)
               Gamma_minus=Gamma_minus+hbarp*pi/4.d0*WP3*abs(Vp)**2
               nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)
               ao_channel=4-nacoustic
               Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*pi/4.d0*WP3*abs(Vp)**2
            !---------------------------Normal and Umklapp scattering rates---------------------------
            !-------- call ws_cell function to distinguish normal and umklapp processes
            call ws_cell(q,shortest_q)
            call ws_cell(qprime,shortest_qprime)
            call ws_cell(qdprime,shortest_qdprime)
            !----------------------Normal process condition----------------------
               if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1))<1e-10.and.&
                  abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2))<1e-10.and.&
                  abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3))<1e-10) then
                  Gamma_minus_N=Gamma_minus_N+hbarp*pi/4.d0*WP3*abs(Vp)**2
               else
                  Gamma_minus_U=Gamma_minus_U+hbarp*pi/4.d0*WP3*abs(Vp)**2
               endif
            !==================================================                     
               endif
            end if
         end if ! end energy conservation
         !--------END emission process-------------
      end do ! iter
       WP3_minus=WP3_minus*5.d-1/nptk
    end if

   ! ----------- sampling method add -----------
    Gamma_minus = Gamma_minus*Nbands*nptk*Nbands/num_sample_process_3ph
    Gamma_minus_N = Gamma_minus_N*Nbands*nptk*Nbands/num_sample_process_3ph
    Gamma_minus_U = Gamma_minus_U*Nbands*nptk*Nbands/num_sample_process_3ph
    Gamma_ao = Gamma_ao*Nbands*nptk*Nbands/num_sample_process_3ph
    WP3_minus = WP3_minus*Nbands*nptk*Nbands/num_sample_process_3ph
   ! ----------- end sampling method add -----------

    Gamma_minus=Gamma_minus*5.60626442*1.d8/nptk
    Gamma_minus_N=Gamma_minus_N*5.60626442*1.d8/nptk
    Gamma_minus_U=Gamma_minus_U*5.60626442*1.d8/nptk
    Gamma_ao=Gamma_ao*5.60626442*1.d8/nptk

  end subroutine RTA_minus_sample

  ! Wrapper around 3ph RTA_plus and RTA_minus that splits the work among processors.
  subroutine RTA_driver(energy,velocity,eigenvect,Nlist,List,IJK,&
       Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,rate_scatt,rate_scatt_plus,rate_scatt_minus,WP3_plus,WP3_minus,&
       rate_scatt_plus_N,rate_scatt_minus_N,rate_scatt_plus_U,rate_scatt_minus_U)
    implicit none

    include "mpif.h"

    real(kind=8),intent(in) :: energy(nptk,nbands)
    real(kind=8),intent(in) :: velocity(nptk,nbands,3)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(in) :: NList
    integer(kind=4),intent(in) :: List(Nlist)
    integer(kind=4),intent(in) :: IJK(3,nptk)
    integer(kind=4),intent(in) :: Ntri
    real(kind=8),intent(in) :: Phi(3,3,3,Ntri)
    real(kind=8),intent(in) :: R_j(3,Ntri)
    real(kind=8),intent(in) :: R_k(3,Ntri)
    integer(kind=4),intent(in) :: Index_i(Ntri)
    integer(kind=4),intent(in) :: Index_j(Ntri)
    integer(kind=4),intent(in) :: Index_k(Ntri)
    real(kind=8),intent(out) :: rate_scatt(Nbands,Nlist),rate_scatt_plus(Nbands,Nlist),rate_scatt_minus(Nbands,Nlist)
    real(kind=8),intent(out) :: rate_scatt_plus_N(Nbands,Nlist),rate_scatt_minus_N(Nbands,Nlist),rate_scatt_plus_U(Nbands,Nlist),rate_scatt_minus_U(Nbands,Nlist)
    real(kind=8),intent(out) :: WP3_plus(Nbands,Nlist)
    real(kind=8),intent(out) :: WP3_minus(Nbands,Nlist)

    integer(kind=4) :: i
    integer(kind=4) :: ll
    integer(kind=4) :: mm
    real(kind=8) :: Gamma_plus,Gamma_minus
    real(kind=8) :: Gamma_plus_ao(4),Gamma_minus_ao(4)
    real(kind=8) :: Gamma_plus_N,Gamma_minus_N,Gamma_plus_U,Gamma_minus_U
    real(kind=8) :: rate_scatt_plus_reduce(Nbands,Nlist),rate_scatt_minus_reduce(Nbands,Nlist)
    real(kind=8) :: rate_scatt_plus_reduce_N(Nbands,Nlist),rate_scatt_minus_reduce_N(Nbands,Nlist)
    real(kind=8) :: rate_scatt_plus_reduce_U(Nbands,Nlist),rate_scatt_minus_reduce_U(Nbands,Nlist) 
    real(kind=8) :: WP3_plus_reduce(Nbands*Nlist)
    real(kind=8) :: WP3_minus_reduce(Nbands*Nlist)
    real(kind=8) :: rate_scatt_ao3_reduce(4,Nbands,Nlist)


    rate_scatt=0.d00
    rate_scatt_plus_reduce=0.d00
    rate_scatt_plus_reduce_N=0.d00
    rate_scatt_plus_reduce_U=0.d00
    rate_scatt_minus_reduce=0.d00
    rate_scatt_minus_reduce_N=0.d00
    rate_scatt_minus_reduce_U=0.d00
    WP3_plus=0.d00
    WP3_minus=0.d00
    WP3_plus_reduce=0.d00
    WP3_minus_reduce=0.d00
    rate_scatt_ao3_reduce=0.d00
    if (allocated(rate_scatt_ao3)) deallocate(rate_scatt_ao3)
    allocate(rate_scatt_ao3(4,Nbands,Nlist))
    rate_scatt_ao3=0.d00


    do mm=myid+1,Nbands*NList,numprocs
       i=modulo(mm-1,Nbands)+1
       ll=int((mm-1)/Nbands)+1
       if (energy(List(ll),i).le.omega_max) then
         if (num_sample_process_3ph==-1) then ! do not sample
            call RTA_plus(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
                  Gamma_plus,WP3_plus_reduce(mm),&
                  Gamma_plus_N,Gamma_plus_U,Gamma_plus_ao)
            rate_scatt_plus_reduce(i,ll)=Gamma_plus
            rate_scatt_plus_reduce_N(i,ll)=Gamma_plus_N
            rate_scatt_plus_reduce_U(i,ll)=Gamma_plus_U
            call RTA_minus(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
                  Gamma_minus,WP3_minus_reduce(mm),Gamma_minus_N,Gamma_minus_U,Gamma_minus_ao)
            rate_scatt_minus_reduce(i,ll)=Gamma_minus*5.D-1
            rate_scatt_minus_reduce_N(i,ll)=Gamma_minus_N*5.D-1
            rate_scatt_minus_reduce_U(i,ll)=Gamma_minus_U*5.D-1
            rate_scatt_ao3_reduce(:,i,ll)=Gamma_plus_ao+Gamma_minus_ao*5.d-1
         else ! do sampling method
            call RTA_plus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
                  Gamma_plus,WP3_plus_reduce(mm),&
                  Gamma_plus_N,Gamma_plus_U,Gamma_plus_ao)
            rate_scatt_plus_reduce(i,ll)=Gamma_plus
            rate_scatt_plus_reduce_N(i,ll)=Gamma_plus_N
            rate_scatt_plus_reduce_U(i,ll)=Gamma_plus_U
            call RTA_minus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,Index_i,Index_j,Index_k,IJK,&
                  Gamma_minus,WP3_minus_reduce(mm),Gamma_minus_N,Gamma_minus_U,Gamma_minus_ao)
            rate_scatt_minus_reduce(i,ll)=Gamma_minus*5.D-1
            rate_scatt_minus_reduce_N(i,ll)=Gamma_minus_N*5.D-1
            rate_scatt_minus_reduce_U(i,ll)=Gamma_minus_U*5.D-1
            rate_scatt_ao3_reduce(:,i,ll)=Gamma_plus_ao+Gamma_minus_ao*5.d-1

         endif

       endif
    end do

    call MPI_ALLREDUCE(rate_scatt_plus_reduce,rate_scatt_plus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_plus_reduce_N,rate_scatt_plus_N,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_plus_reduce_U,rate_scatt_plus_U,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_minus_reduce,rate_scatt_minus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_minus_reduce_N,rate_scatt_minus_N,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_minus_reduce_U,rate_scatt_minus_U,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(WP3_plus_reduce,WP3_plus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(WP3_minus_reduce,WP3_minus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_ao3_reduce,rate_scatt_ao3,4*Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)

    rate_scatt=rate_scatt_plus+rate_scatt_minus
  end subroutine RTA_driver

  ! Subroutines for 4ph calculations


  ! Compute the number of allowed four-phonon ++ +- -- processes and
  ! their contribution to phase space.
  subroutine NP_plusplus(mm,energy,velocity,Nlist,List,IJK,N_plusplus,P_plusplus)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    integer(kind=8),intent(out) :: N_plusplus
    real(kind=8),intent(out) :: P_plusplus

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch
    real(kind=8) :: sigma
    real(kind=8) :: omega,omegap,omegadp,omegatp

    do ii=0,Ngrid(1)-1       ! G1 direction
      do jj=0,Ngrid(2)-1     ! G2 direction
         do kk=0,Ngrid(3)-1  ! G3 direction
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
         end do
      end do
    end do
    N_plusplus=0
    P_plusplus=0.d00
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    omega=energy(list(ll),i)
    if (omega.ne.0) then
      do ii=1,nptk
         do jj=ii,nptk
            ! do ss=1,nptk    
               qprime=IJK(:,ii)
               qdprime=IJK(:,jj)
               ! ----------- fix -----------
               qtprime=modulo(q+qprime+qdprime,ngrid)
               ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! Instead of iteration, calculate momentem ss from other phonons can have higher efficiency.
               ! ----------- end fix -----------
               ! qtprime=IJK(:,ss)
               if (ss.ge.1) then
                  ! if (all(qtprime.eq.modulo(q+qprime+qdprime,ngrid))) then
                     do j=1,Nbands
                        startbranch=1
                        if(jj==ii) startbranch=j
                        do k=startbranch,Nbands
                           do l=1,Nbands
                              omegap=energy(ii,j)
                              omegadp=energy(jj,k)
                              omegatp=energy(ss,l)
                              if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                                 sigma=scalebroad*base_sigma(&
                                 -velocity(jj,k,:)+velocity(ss,l,:))
                                 if (abs(omega+omegap+omegadp-omegatp).le.sigma) then
                                    if (sigma.le.0.001) sigma=1/sqrt(Pi)
                                    N_plusplus=N_plusplus+1
                                    P_plusplus=P_plusplus+&
                                          exp(-(omega+omegap+omegadp-omegatp)**2/(sigma**2))/&
                                          (sigma*sqrt(Pi)*dble(nptk)**3*nbands**4)
                                 end if
                              end if
                           end do
                        end do
                     end do
                  ! end if
               end if
            ! end do
         end do
      end do
    end if
  end subroutine

  subroutine NP_plusminus(mm,energy,velocity,Nlist,List,IJK,N_plusminus,P_plusminus)
      implicit none

      integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
      real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
      integer(kind=8),intent(out) :: N_plusminus
      real(kind=8),intent(out) :: P_plusminus

      integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
      integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
      integer(kind=4) :: ii,jj,kk,ll,ss,startbranch
      real(kind=8) :: sigma
      real(kind=8) :: omega,omegap,omegadp,omegatp

      do ii=0,Ngrid(1)-1     ! G1 direction
      do jj=0,Ngrid(2)-1     ! G2 direction
         do kk=0,Ngrid(3)-1  ! G3 direction
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
         end do
      end do
      end do
      N_plusminus=0
      P_plusminus=0.d00
      i=modulo(mm-1,Nbands)+1
      ll=int((mm-1)/Nbands)+1
      q=IJK(:,list(ll))
      omega=energy(list(ll),i)
      if (omega.ne.0) then
         do ii=1,nptk
            do jj=1,nptk
               ! do ss=jj,nptk
                  qprime=IJK(:,ii)
                  qdprime=IJK(:,jj)
               ! ----------- fix -----------
                  qtprime=modulo(q+qprime-qdprime,ngrid)
                  ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! Instead of iteration, calculate momentem ss from other phonons can have higher efficiency.
               ! ----------- end fix -----------
                  ! qtprime=IJK(:,ss)
                  if (ss.ge.jj) then
                     ! if (all(qtprime.eq.modulo(q+qprime-qdprime,ngrid))) then
                        do j=1,Nbands
                           do k=1,Nbands
                              startbranch=1
                              if(ss==jj) startbranch=k
                              do l=startbranch,Nbands
                                 omegap=energy(ii,j)
                                 omegadp=energy(jj,k)
                                 omegatp=energy(ss,l)
                                 if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                                    sigma=scalebroad*base_sigma(&
                                    velocity(jj,k,:)-velocity(ss,l,:))
                                    if ((list(ll).ne.jj .or. i.ne.k).and.(list(ll).ne.ss .or. i.ne.l).and.&
                                       (ii.ne.jj .or. j.ne.k).and.(ii.ne.ss .or. j.ne.l) )then ! none of the two pairs can be the same
                                       if (abs(omega+omegap-omegadp-omegatp).le.sigma) then
                                          if (sigma.le.0.001) sigma=1/sqrt(Pi)
                                          N_plusminus=N_plusminus+1
                                          P_plusminus=P_plusminus+&
                                                exp(-(omega+omegap-omegadp-omegatp)**2/(sigma**2))/&
                                                (sigma*sqrt(Pi)*dble(nptk)**3*nbands**4) 
                                       end if
                                    end if
                                 end if
                              end do
                           end do
                        end do
                     ! end if
                  end if
               ! end do
            end do
         end do
       end if
  end subroutine

  subroutine NP_minusminus(mm,energy,velocity,Nlist,List,IJK,N_minusminus,P_minusminus)
      implicit none

      integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
      real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
      integer(kind=8),intent(out) :: N_minusminus
      real(kind=8),intent(out) :: P_minusminus

      integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
      integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
      integer(kind=4) :: ii,jj,kk,ll,ss,startbranch
      real(kind=8) :: sigma
      real(kind=8) :: omega,omegap,omegadp,omegatp

      do ii=0,Ngrid(1)-1        ! G1 direction
      do jj=0,Ngrid(2)-1     ! G2 direction
         do kk=0,Ngrid(3)-1  ! G3 direction
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
         end do
      end do
      end do
      N_minusminus=0
      P_minusminus=0.d00
      i=modulo(mm-1,Nbands)+1
      ll=int((mm-1)/Nbands)+1
      q=IJK(:,list(ll))
      omega=energy(list(ll),i)
      if (omega.ne.0) then
         do ii=1,nptk
            do jj=ii,nptk
               ! do ss=jj,nptk
                  qprime=IJK(:,ii)
                  qdprime=IJK(:,jj)
               ! ----------- fix -----------
                  qtprime=modulo(q-qprime-qdprime,ngrid)
                  ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! Instead of iteration, calculate momentem ss from other phonons can have higher efficiency.
               ! ----------- end fix -----------
                  ! qtprime=IJK(:,ss)
                  if (ss.ge.jj) then
                     ! if (all(qtprime.eq.modulo(q-qprime-qdprime,ngrid))) then
                        do j=1,Nbands
                           startbranch=1
                           if(jj==ii) startbranch=j
                           do k=startbranch,Nbands
                              startbranch=1
                              if(ss==jj) startbranch=k
                              do l=startbranch,Nbands
                                 omegap=energy(ii,j)
                                 omegadp=energy(jj,k)
                                 omegatp=energy(ss,l)
                                 if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                                    sigma=scalebroad*base_sigma(&
                                    velocity(jj,k,:)-velocity(ss,l,:))
                                    if (abs(omega-omegap-omegadp-omegatp).le.sigma) then
                                       if (sigma.le.0.001) sigma=1/sqrt(Pi)
                                       N_minusminus=N_minusminus+1
                                       P_minusminus=P_minusminus+&
                                             exp(-(omega-omegap-omegadp-omegatp)**2/(sigma**2))/&
                                             (sigma*sqrt(Pi)*dble(nptk)**3*nbands**4)
                                    end if
                                 end if
                              end do
                           end do
                        end do
                     ! end if
                  end if
               ! end do
            end do
         end do
       end if
  end subroutine

  ! Compute the number of allowed four-phonon ++ +- -- processes and
  ! their contribution to phase space using sampling method.
   subroutine NP_plusplus_sample(mm,energy,velocity,Nlist,List,IJK,N_plusplus,P_plusplus)
      implicit none

      integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
      real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
      integer(kind=8),intent(out) :: N_plusplus
      real(kind=8),intent(out) :: P_plusplus

      integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
      integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
      integer(kind=4) :: ii,jj,kk,ll,ss,startbranch
      real(kind=8) :: sigma
      real(kind=8) :: omega,omegap,omegadp,omegatp

      ! ----------- sampling method add -----------
      integer(kind=8) :: rand_num, iter, total_process, matrix_iter, temp_int
      real :: rand_matrix(num_sample_process_4ph_phase_space*5)
      total_process = Nbands*nptk*Nbands*nptk*Nbands
      ! ----------- end sampling method add -----------

      do ii=0,Ngrid(1)-1       ! G1 direction
      do jj=0,Ngrid(2)-1     ! G2 direction
         do kk=0,Ngrid(3)-1  ! G3 direction
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
         end do
      end do
      end do
      N_plusplus=0
      P_plusplus=0.d00
      i=modulo(mm-1,Nbands)+1
      ll=int((mm-1)/Nbands)+1
      q=IJK(:,list(ll))
      omega=energy(list(ll),i)
      if (omega.ne.0) then
         ! ----------- sampling method add -----------
         ! Note: 
         ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
         ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
         ! phonon3: jj is momentum [ii:nptk], k is energy [startbranch:Nband]
         ! phonon4: ss is momentum [1:nptk], l is energy [1:Nband]
         ! total combination: Nbands*nptk*Nbands*nptk*Nbands/2
         ! j = n + FLOOR((m+1-n)*u)  ! equation to generate random number j in [n,m] from a uniform distribution u in [0,1]

         call random_seed()
         call random_number(rand_matrix)
         iter=1
         do while (iter<=num_sample_process_4ph_phase_space)
            matrix_iter = (iter-1)*5
            ii=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+1)) ! phonon2 momentum [1:nptk]
            j=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+2)) ! phonon2 branch [1:Nband]
            jj=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+3)) ! phonon3 momentum [ii:nptk]
            startbranch=1
            if(jj==ii) startbranch=j
            k=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+4)) ! phonon3 branch [startbranch:Nband]

            qprime=IJK(:,ii)
            qdprime=IJK(:,jj)
            qtprime=modulo(q+qprime+qdprime,ngrid)
            ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! phonon4 momentum [1:nptk]
            l=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+5)) ! phonon4 branch [1:Nband]
            ! ----------- end sampling method add -----------

            if (jj>=ii .AND. k>=startbranch) then ! make sure that the phonon3 is in [ii:nptk], phonon3 branch is in [startbranch:Nband]
               omegap=energy(ii,j)
               omegadp=energy(jj,k)
               omegatp=energy(ss,l)
               if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                  sigma=scalebroad*base_sigma(&
                  -velocity(jj,k,:)+velocity(ss,l,:))
                  if (abs(omega+omegap+omegadp-omegatp).le.sigma) then
                     if (sigma.le.0.001) sigma=1/sqrt(Pi)
                     N_plusplus=N_plusplus+1
                     P_plusplus=P_plusplus+&
                           exp(-(omega+omegap+omegadp-omegatp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*dble(nptk)**3*nbands**4)
                  end if
               end if
            end if ! check momentum and energy conservation
            iter = iter + 1
         end do ! iter
      end if
      ! ----------- sampling method add -----------
      N_plusplus = INT(REAL(N_plusplus, 8)/num_sample_process_4ph_phase_space*total_process, 8)    ! must first do the division and then do the multiplication. 
                                                                                             ! Otherwise it will overflow the max of int32
      P_plusplus = P_plusplus*total_process/num_sample_process_4ph_phase_space
      ! ----------- end sampling method add -----------
   end subroutine

  subroutine NP_plusminus_sample(mm,energy,velocity,Nlist,List,IJK,N_plusminus,P_plusminus)
      implicit none

      integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
      real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
      integer(kind=8),intent(out) :: N_plusminus
      real(kind=8),intent(out) :: P_plusminus

      integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
      integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
      integer(kind=4) :: ii,jj,kk,ll,ss,startbranch
      real(kind=8) :: sigma
      real(kind=8) :: omega,omegap,omegadp,omegatp

      ! ----------- sampling method add -----------
      integer(kind=8) :: rand_num, iter, total_process, matrix_iter, temp_int
      real :: rand_matrix(num_sample_process_4ph_phase_space*5)
      total_process = Nbands*nptk*Nbands*nptk*Nbands
      ! ----------- end sampling method add -----------

      do ii=0,Ngrid(1)-1     ! G1 direction
      do jj=0,Ngrid(2)-1     ! G2 direction
         do kk=0,Ngrid(3)-1  ! G3 direction
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
         end do
      end do
      end do
      N_plusminus=0
      P_plusminus=0.d00
      i=modulo(mm-1,Nbands)+1
      ll=int((mm-1)/Nbands)+1
      q=IJK(:,list(ll))
      omega=energy(list(ll),i)
      if (omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: jj is momentum [1:nptk], k is energy [1:Nband]
      ! phonon4: ss is momentum [jj:nptk], l is energy [startbranch:Nband]
      ! total combination: Nbands*nptk*Nbands*nptk*Nbands/2
      ! j = n + FLOOR((m+1-n)*u)  ! equation to generate random number j in [n,m] from a uniform distribution u in [0,1]

         call random_seed()
         call random_number(rand_matrix)
         iter=1
         do while (iter<=num_sample_process_4ph_phase_space)
            matrix_iter = (iter-1)*5
            ii=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+1)) ! phonon2 momentum [1:nptk]
            j=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+2)) ! phonon2 branch [1:Nband]
            jj=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+3)) ! phonon3 momentum [1:nptk]
            k=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+4)) ! phonon3 branch [1:Nband]

            qprime=IJK(:,ii)
            qdprime=IJK(:,jj)
            qtprime=modulo(q+qprime-qdprime,ngrid)
            ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! phonon4 momentum [1:nptk]
            ! ----------- end sampling method add -----------
            startbranch=1
            if(ss==jj) startbranch=k
            l=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+5)) ! phonon4 branch [startbranch:Nband]
            if (ss>=jj .AND. l>=startbranch) then ! make sure that the phonon4 is in [jj:nptk], phonon4 branch is in [startbranch:Nband]
               omegap=energy(ii,j)
               omegadp=energy(jj,k)
               omegatp=energy(ss,l)
               if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                  sigma=scalebroad*base_sigma(&
                  velocity(jj,k,:)-velocity(ss,l,:))
                  if ((list(ll).ne.jj .or. i.ne.k).and.(list(ll).ne.ss .or. i.ne.l).and.&
                     (ii.ne.jj .or. j.ne.k).and.(ii.ne.ss .or. j.ne.l) )then ! none of the two pairs can be the same
                     if (abs(omega+omegap-omegadp-omegatp).le.sigma) then
                        if (sigma.le.0.001) sigma=1/sqrt(Pi)
                        N_plusminus=N_plusminus+1
                        P_plusminus=P_plusminus+&
                              exp(-(omega+omegap-omegadp-omegatp)**2/(sigma**2))/&
                              (sigma*sqrt(Pi)*dble(nptk)**3*nbands**4) 
                     end if
                  end if
               end if
            end if ! check momentum and energy conservation
            iter = iter + 1
         end do ! iter
       end if
      N_plusminus = INT(REAL(N_plusminus, 8)/num_sample_process_4ph_phase_space*total_process, 8)    ! must first do the division and then do the multiplication. 
                                                                                               ! Otherwise it will overflow the max of int32
      P_plusminus = P_plusminus*total_process/num_sample_process_4ph_phase_space
  end subroutine

  subroutine NP_minusminus_sample(mm,energy,velocity,Nlist,List,IJK,N_minusminus,P_minusminus)
      implicit none

      integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk)
      real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
      integer(kind=8),intent(out) :: N_minusminus
      real(kind=8),intent(out) :: P_minusminus

      integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
      integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
      integer(kind=4) :: ii,jj,kk,ll,ss,startbranch1,startbranch2 ! Ziqi add
      real(kind=8) :: sigma
      real(kind=8) :: omega,omegap,omegadp,omegatp

      ! ----------- sampling method add -----------
      integer(kind=8) :: rand_num, iter, total_process, matrix_iter, temp_int
      real :: rand_matrix(num_sample_process_4ph_phase_space*5)
      total_process = Nbands*nptk*Nbands*nptk*Nbands
      ! ----------- end sampling method add -----------


      do ii=0,Ngrid(1)-1        ! G1 direction
      do jj=0,Ngrid(2)-1     ! G2 direction
         do kk=0,Ngrid(3)-1  ! G3 direction
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
         end do
      end do
      end do
      N_minusminus=0
      P_minusminus=0.d00
      i=modulo(mm-1,Nbands)+1
      ll=int((mm-1)/Nbands)+1
      q=IJK(:,list(ll))
      omega=energy(list(ll),i)
      if (omega.ne.0) then
         ! ----------- sampling method add -----------
         ! Note: 
         ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
         ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
         ! phonon3: jj is momentum [ii:nptk], k is energy [startbranch1:Nband]
         ! phonon4: ss is momentum [jj:nptk], l is energy [startbranch2:Nband]
         ! total combination: Nbands*nptk*Nbands*nptk*Nbands/2
         ! j = n + FLOOR((m+1-n)*u)  ! equation to generate random number j in [n,m] from a uniform distribution u in [0,1]

         call random_seed()
         call random_number(rand_matrix)
         iter=1
         do while (iter<=num_sample_process_4ph_phase_space)
            matrix_iter = (iter-1)*5
            ii=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+1)) ! phonon2 momentum [1:nptk]
            j=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+2)) ! phonon2 branch [1:Nband]
            jj=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+3)) ! phonon3 momentum [ii:nptk]
            startbranch1=1
            if(jj==ii) startbranch1=j
            k=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+4)) ! phonon3 branch [startbranch1:Nband]

            qprime=IJK(:,ii)
            qdprime=IJK(:,jj)
            qtprime=modulo(q-qprime-qdprime,ngrid)
            ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! phonon4 momentum [jj:nptk]
            startbranch2=1
            if(ss==jj) startbranch2=k
            l=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+5)) ! phonon4 branch [startbranch2:Nband]
            ! ----------- end sampling method add -----------

            if (jj>=ii .AND. k>=startbranch1 .AND. ss>=jj .AND. l>=startbranch2) then ! make sure that the phonon3 is in [ii:nptk], phonon3 branch is in [startbranch:Nband]
               omegap=energy(ii,j)
               omegadp=energy(jj,k)
               omegatp=energy(ss,l)
               if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                  sigma=scalebroad*base_sigma(&
                  velocity(jj,k,:)-velocity(ss,l,:))
                  if (abs(omega-omegap-omegadp-omegatp).le.sigma) then
                     if (sigma.le.0.001) sigma=1/sqrt(Pi)
                     N_minusminus=N_minusminus+1
                     P_minusminus=P_minusminus+&
                           exp(-(omega-omegap-omegadp-omegatp)**2/(sigma**2))/&
                           (sigma*sqrt(Pi)*dble(nptk)**3*nbands**4)
                  end if
               end if
            end if ! check momentum and energy conservation
            iter = iter + 1
         end do ! iter
       end if

      ! ----------- sampling method add -----------
      N_minusminus = INT(REAL(N_minusminus, 8)/num_sample_process_4ph_phase_space*total_process, 8)    ! must first do the division and then do the multiplication. 
                                                                                                 ! Otherwise it will overflow the max of int32
      P_minusminus = P_minusminus*total_process/num_sample_process_4ph_phase_space
      ! ----------- end sampling method add -----------
  end subroutine

  ! Wrapper around NP_plusplus,NP_plusminus and NP_minusminus that splits the work among processors.
  subroutine NP_driver_4ph(energy,velocity,Nlist,List,IJK,&
         N_plusplus,Pspace_plusplus_total,N_plusminus,Pspace_plusminus_total,N_minusminus,Pspace_minusminus_total)
    implicit none

    include "mpif.h"

    real(kind=8),intent(in) :: energy(nptk,nbands)
    real(kind=8),intent(in) :: velocity(nptk,nbands,3)
    integer(kind=4),intent(in) :: NList
    integer(kind=4),intent(in) :: List(Nlist)
    integer(kind=4),intent(in) :: IJK(3,nptk)
    integer(kind=8),intent(out) :: N_plusplus(Nlist*Nbands)
    integer(kind=8),intent(out) :: N_plusminus(Nlist*Nbands)
    integer(kind=8),intent(out) :: N_minusminus(Nlist*Nbands)
    real(kind=8),intent(out) :: Pspace_plusplus_total(Nbands,Nlist)
    real(kind=8),intent(out) :: Pspace_plusminus_total(Nbands,Nlist)
    real(kind=8),intent(out) :: Pspace_minusminus_total(Nbands,Nlist)

    integer(kind=4) :: mm
    integer(kind=8) :: N_plusplus_reduce(Nlist*Nbands)
    integer(kind=8) :: N_plusminus_reduce(Nlist*Nbands)
    integer(kind=8) :: N_minusminus_reduce(Nlist*Nbands)
    real(kind=8) :: Pspace_plusplus_reduce(Nlist*Nbands)
    real(kind=8) :: Pspace_plusminus_reduce(Nlist*Nbands)
    real(kind=8) :: Pspace_minusminus_reduce(Nlist*Nbands)

    Pspace_plusplus_total=0.d0
    Pspace_plusplus_reduce=0.d0
    Pspace_plusminus_total=0.d0
    Pspace_plusminus_reduce=0.d0
    Pspace_minusminus_total=0.d0
    Pspace_minusminus_reduce=0.d0
    N_plusplus=0
    N_plusminus=0
    N_minusminus=0
    N_plusplus_reduce=0
    N_plusminus_reduce=0
    N_minusminus_reduce=0

    do mm=myid+1,Nbands*Nlist,numprocs
      if (energy(List(int((mm-1)/Nbands)+1),modulo(mm-1,Nbands)+1).le.omega_max) then
         if (num_sample_process_4ph_phase_space==-1) then ! do not sample
            call NP_plusplus(mm,energy,velocity,Nlist,List,IJK,N_plusplus_reduce(mm),Pspace_plusplus_reduce(mm))
            call NP_plusminus(mm,energy,velocity,Nlist,List,IJK,N_plusminus_reduce(mm),Pspace_plusminus_reduce(mm))
            call NP_minusminus(mm,energy,velocity,Nlist,List,IJK,N_minusminus_reduce(mm),Pspace_minusminus_reduce(mm))
         else ! do sampling method
            call NP_plusplus_sample(mm,energy,velocity,Nlist,List,IJK,N_plusplus_reduce(mm),Pspace_plusplus_reduce(mm))
            call NP_plusminus_sample(mm,energy,velocity,Nlist,List,IJK,N_plusminus_reduce(mm),Pspace_plusminus_reduce(mm))
            call NP_minusminus_sample(mm,energy,velocity,Nlist,List,IJK,N_minusminus_reduce(mm),Pspace_minusminus_reduce(mm))
       
         endif

      endif
    end do

    call MPI_ALLREDUCE(N_plusplus_reduce,N_plusplus,Nbands*Nlist,MPI_INTEGER8,&
         MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(N_plusminus_reduce,N_plusminus,Nbands*Nlist,MPI_INTEGER8,&
         MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(N_minusminus_reduce,N_minusminus,Nbands*Nlist,MPI_INTEGER8,&
         MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(Pspace_plusplus_reduce,Pspace_plusplus_total,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(Pspace_plusminus_reduce,Pspace_plusminus_total,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(Pspace_minusminus_reduce,Pspace_minusminus_total,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)

  end subroutine NP_driver_4ph
  ! RTA-only version of 4ph ++ process, Ind_plusplus; Avoid double counting
  subroutine RTA_plusplus(mm,energy,velocity,eigenvect,Nlist,List,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
      Gamma_plusplus,WP4_plusplus,Gamma_plusplus_N,Gamma_plusplus_U,Gamma_ao,Gamma_ao_eig,Gamma_ao_top3)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri),Index_l(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri),R_l(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_plusplus,WP4_plusplus
    real(kind=8),intent(out) :: Gamma_plusplus_N,Gamma_plusplus_U
    real(kind=8),intent(out) :: Gamma_ao(5),Gamma_ao_eig(5),Gamma_ao_top3(5)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3),shortest_qtprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime,fBEtprime
    real(kind=8) :: omega,omegap,omegadp,omegatp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3),realqtprime(3)
    real(kind=8) :: WP4
    complex(kind=8) :: Vp

    Gamma_plusplus=0.d00
    Gamma_plusplus_N=0.d00
    Gamma_plusplus_U=0.d00
    Gamma_ao=0.d0; Gamma_ao_eig=0.d0; Gamma_ao_top3=0.d00
    WP4_plusplus=0.d00
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)

    if (omega.ne.0) then
      do ii=1,nptk
         do jj=ii,nptk
            ! do ss=1,nptk
               qprime=IJK(:,ii)
               realqprime=matmul(rlattvec,qprime/dble(ngrid))
               qdprime=IJK(:,jj)
               realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
               ! ----------- fix -----------
               qtprime=modulo(q+qprime+qdprime,ngrid)
               realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
               ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! Instead of iteration, calculate momentem ss from other phonons can have higher efficiency.
               ! ----------- end fix -----------
               ! qtprime=IJK(:,ss)
               ! realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
               if (ss.ge.1) then
                  ! if (all(qtprime.eq.modulo(q+qprime+qdprime,ngrid))) then
                     do j=1,Nbands
                        startbranch=1
                        if(jj==ii) startbranch=j
                        do k=startbranch,Nbands
                           do l=1,Nbands
                              omegap=energy(ii,j)
                              omegadp=energy(jj,k)
                              omegatp=energy(ss,l)
                              if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                                 sigma=scalebroad*base_sigma(&
                                 -velocity(jj,k,:)+velocity(ss,l,:))
                                 if (abs(omega+omegap+omegadp-omegatp).le.sigma) then
                                    if (sigma.le.0.001) sigma=1/sqrt(Pi)
                                    fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
                                    fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                                    fBEtprime=1.d0/(exp(hbar*omegatp/Kb/T)-1.D0)
                                    WP4=(fBEprime*fBEdprime*(1+fBEtprime)-(1+fBEprime)*(1+fBEdprime)*fBEtprime)*&
                                       exp(-(omega+omegap+omegadp-omegatp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                                       (omega*omegap*omegadp*omegatp)
                                    if(omegap.le.1.25 .or. omegadp.le.1.25 .or.omegatp.le.1.25) WP4=0
                                    WP4_plusplus=WP4_plusplus+WP4
                                    if (.not.onlyharmonic) then
                                       Vp=Vp_pp(i,j,k,l,list(ll),ii,jj,ss,&
                                                realqprime,realqdprime,realqtprime,eigenvect,&
                                                Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
                                       Gamma_plusplus=Gamma_plusplus+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                       nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)+merge(1,0,l.le.3)
                                       ao_channel=5-nacoustic
                                       Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     call accum_ao4_eig(hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2, &
                          list(ll), i, ii, j, jj, k, ss, l, Gamma_ao_eig, Gamma_ao_top3)
                                       !========Normal and Umklapp scattering========
                                       call ws_cell(q,shortest_q)
                                       call ws_cell(qprime,shortest_qprime)
                                       call ws_cell(qdprime,shortest_qdprime)
                                       call ws_cell(qtprime,shortest_qtprime)
                                       if (abs(shortest_q(1)+shortest_qprime(1)+shortest_qdprime(1)-shortest_qtprime(1))<1e-10.and.&
                                          abs(shortest_q(2)+shortest_qprime(2)+shortest_qdprime(2)-shortest_qtprime(2))<1e-10.and.&
                                          abs(shortest_q(3)+shortest_qprime(3)+shortest_qdprime(3)-shortest_qtprime(3))<1e-10) then
                                          Gamma_plusplus_N=Gamma_plusplus_N+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                          else
                                          Gamma_plusplus_U=Gamma_plusplus_U+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                       end if
                                    end if
                                 end if
                              end if
                           end do
                        end do
                     end do
                  ! end if
               end if ! greater equal than 1
            ! end do
         end do
      end do
      WP4_plusplus=WP4_plusplus/nptk/nptk
    end if
    ! converting to THz
    Gamma_plusplus=Gamma_plusplus*3.37617087*1.d9/nptk/nptk
    Gamma_plusplus_N=Gamma_plusplus_N*3.37617087*1.d9/nptk/nptk
    Gamma_plusplus_U=Gamma_plusplus_U*3.37617087*1.d9/nptk/nptk
    Gamma_ao=Gamma_ao*3.37617087*1.d9/nptk/nptk
    Gamma_ao_eig=Gamma_ao_eig*3.37617087*1.d9/nptk/nptk
    Gamma_ao_top3=Gamma_ao_top3*3.37617087*1.d9/nptk/nptk

  end subroutine

  ! RTA-only version of 4ph +- process, Ind_plusminus
  subroutine RTA_plusminus(mm,energy,velocity,eigenvect,Nlist,List,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
      Gamma_plusminus,WP4_plusminus,Gamma_plusminus_N,Gamma_plusminus_U,Gamma_ao,Gamma_ao_eig,Gamma_ao_top3)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri),Index_l(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri),R_l(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_plusminus,WP4_plusminus
    real(kind=8),intent(out) :: Gamma_plusminus_N,Gamma_plusminus_U
    real(kind=8),intent(out) :: Gamma_ao(5),Gamma_ao_eig(5),Gamma_ao_top3(5)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3),shortest_qtprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime,fBEtprime
    real(kind=8) :: omega,omegap,omegadp,omegatp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3),realqtprime(3)
    real(kind=8) :: WP4
    complex(kind=8) :: Vp

    Gamma_plusminus=0.d00
    Gamma_plusminus_N=0.d00
    Gamma_plusminus_U=0.d00
    Gamma_ao=0.d0; Gamma_ao_eig=0.d0; Gamma_ao_top3=0.d00
    WP4_plusminus=0.d00
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)

    if (omega.ne.0) then
      do ii=1,nptk
         do jj=1,nptk
            ! do ss=jj,nptk
               qprime=IJK(:,ii)
               realqprime=matmul(rlattvec,qprime/dble(ngrid))
               qdprime=IJK(:,jj)
               realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
               ! ----------- fix -----------
               qtprime=modulo(q+qprime-qdprime,ngrid)
               realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
               ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! Instead of iteration, calculate momentem ss from other phonons can have higher efficiency.
               ! ----------- end fix -----------
               ! qtprime=IJK(:,ss)
               ! realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
               if (ss.ge.jj) then
                  ! if (all(qtprime.eq.modulo(q+qprime-qdprime,ngrid))) then
                     do j=1,Nbands
                        do k=1,Nbands
                           startbranch=1
                           if(ss==jj) startbranch=k
                           do l=startbranch,Nbands
                              omegap=energy(ii,j)
                              omegadp=energy(jj,k)
                              omegatp=energy(ss,l)
                              if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                                 sigma=scalebroad*base_sigma(&
                                 velocity(jj,k,:)-velocity(ss,l,:))
                                 if ((list(ll).ne.jj .or. i.ne.k).and.(list(ll).ne.ss .or. i.ne.l).and.&
                                    (ii.ne.jj .or. j.ne.k).and.(ii.ne.ss .or. j.ne.l) )then ! none of the two pairs can be the same
                                    if (abs(omega+omegap-omegadp-omegatp).le.sigma) then
                                       if (sigma.le.0.001) sigma=1/sqrt(Pi)
                                       fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
                                       fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                                       fBEtprime=1.d0/(exp(hbar*omegatp/Kb/T)-1.D0)
                                       WP4=(fBEprime*(1+fBEdprime)*(1+fBEtprime)-(1+fBEprime)*fBEdprime*fBEtprime)*&
                                          exp(-(omega+omegap-omegadp-omegatp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                                          (omega*omegap*omegadp*omegatp)
                                       if(omegap.le.1.25 .or. omegadp.le.1.25 .or.omegatp.le.1.25) WP4=0
                                       WP4_plusminus=WP4_plusminus+WP4
                                       if (.not.onlyharmonic) then
                                          Vp=Vp_pm(i,j,k,l,list(ll),ii,jj,ss,&
                                                   realqprime,realqdprime,realqtprime,eigenvect,&
                                                   Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
                                          Gamma_plusminus=Gamma_plusminus+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                          nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)+merge(1,0,l.le.3)
                                          ao_channel=5-nacoustic
                                          Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     call accum_ao4_eig(hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2, &
                          list(ll), i, ii, j, jj, k, ss, l, Gamma_ao_eig, Gamma_ao_top3)
                                          !========Normal and Umklapp scattering========
                                          call ws_cell(q,shortest_q)
                                          call ws_cell(qprime,shortest_qprime)
                                          call ws_cell(qdprime,shortest_qdprime)
                                          call ws_cell(qtprime,shortest_qtprime)
                                          if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1)-shortest_qtprime(1))<1e-10.and.&
                                             abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2)-shortest_qtprime(2))<1e-10.and.&
                                             abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3)-shortest_qtprime(3))<1e-10) then
                                             Gamma_plusminus_N=Gamma_plusminus_N+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                             else
                                             Gamma_plusminus_U=Gamma_plusminus_U+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                          end if
                                       end if
                                    end if
                                 end if
                              end if
                           end do
                        end do
                     end do
                  ! end if
               end if ! greater equal than jj
            ! end do
         end do
      end do
      WP4_plusminus=WP4_plusminus/nptk/nptk
    end if
    
    ! converting to THz
    Gamma_plusminus=Gamma_plusminus*3.37617087*1.d9/nptk/nptk
    Gamma_plusminus_N=Gamma_plusminus_N*3.37617087*1.d9/nptk/nptk
    Gamma_plusminus_U=Gamma_plusminus_U*3.37617087*1.d9/nptk/nptk
    Gamma_ao=Gamma_ao*3.37617087*1.d9/nptk/nptk
    Gamma_ao_eig=Gamma_ao_eig*3.37617087*1.d9/nptk/nptk
    Gamma_ao_top3=Gamma_ao_top3*3.37617087*1.d9/nptk/nptk

  end subroutine

  ! RTA-only version of 4ph -- process, Ind_minusminus
  subroutine RTA_minusminus(mm,energy,velocity,eigenvect,Nlist,List,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
      Gamma_minusminus,WP4_minusminus,Gamma_minusminus_N,Gamma_minusminus_U,Gamma_ao,Gamma_ao_eig,Gamma_ao_top3)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri),Index_l(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri),R_l(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_minusminus,WP4_minusminus
    real(kind=8),intent(out) :: Gamma_minusminus_N,Gamma_minusminus_U
    real(kind=8),intent(out) :: Gamma_ao(5),Gamma_ao_eig(5),Gamma_ao_top3(5)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3),shortest_qtprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime,fBEtprime
    real(kind=8) :: omega,omegap,omegadp,omegatp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3),realqtprime(3)
    real(kind=8) :: WP4
    complex(kind=8) :: Vp

    Gamma_minusminus=0.d00
    Gamma_minusminus_N=0.d00
    Gamma_minusminus_U=0.d00
    Gamma_ao=0.d0; Gamma_ao_eig=0.d0; Gamma_ao_top3=0.d00
    WP4_minusminus=0.d00
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)

    if (omega.ne.0) then
      do ii=1,nptk
         do jj=ii,nptk
            ! do ss=jj,nptk
               qprime=IJK(:,ii)
               realqprime=matmul(rlattvec,qprime/dble(ngrid))
               qdprime=IJK(:,jj)
               realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
               ! ----------- fix -----------
               qtprime=modulo(q-qprime-qdprime,ngrid)
               realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
               ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! Instead of iteration, calculate momentem ss from other phonons can have higher efficiency.
               ! ----------- end fix -----------
               ! qtprime=IJK(:,ss)
               ! realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
               if (ss.ge.jj) then
                  ! if (all(qtprime.eq.modulo(q-qprime-qdprime,ngrid))) then
                     do j=1,Nbands
                        startbranch=1
                        if(jj==ii) startbranch=j
                        do k=startbranch,Nbands
                           startbranch=1
                           if(ss==jj) startbranch=k
                           do l=startbranch,Nbands
                              omegap=energy(ii,j)
                              omegadp=energy(jj,k)
                              omegatp=energy(ss,l)
                              if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
                                 sigma=scalebroad*base_sigma(&
                                 velocity(jj,k,:)-velocity(ss,l,:))
                                 if (abs(omega-omegap-omegadp-omegatp).le.sigma) then
                                    if (sigma.le.0.001) sigma=1/sqrt(Pi)
                                    fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
                                    fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                                    fBEtprime=1.d0/(exp(hbar*omegatp/Kb/T)-1.D0)
                                    WP4=((1+fBEprime)*(1+fBEdprime)*(1+fBEtprime)-fBEprime*fBEdprime*fBEtprime)*&
                                       exp(-(omega-omegap-omegadp-omegatp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                                       (omega*omegap*omegadp*omegatp)
                                    if(omegap.le.1.25 .or. omegadp.le.1.25 .or.omegatp.le.1.25) WP4=0
                                    WP4_minusminus=WP4_minusminus+WP4
                                    if (.not.onlyharmonic) then
                                       Vp=Vp_mm(i,j,k,l,list(ll),ii,jj,ss,&
                                                realqprime,realqdprime,realqtprime,eigenvect,&
                                                Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
                                       Gamma_minusminus=Gamma_minusminus+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                       nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)+merge(1,0,l.le.3)
                                       ao_channel=5-nacoustic
                                       Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     call accum_ao4_eig(hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2, &
                          list(ll), i, ii, j, jj, k, ss, l, Gamma_ao_eig, Gamma_ao_top3)
                                       !========Normal and Umklapp scattering========
                                       call ws_cell(q,shortest_q)
                                       call ws_cell(qprime,shortest_qprime)
                                       call ws_cell(qdprime,shortest_qdprime)
                                       call ws_cell(qtprime,shortest_qtprime)
                                       if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1)-shortest_qtprime(1))<1e-10.and.&
                                          abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2)-shortest_qtprime(2))<1e-10.and.&
                                          abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3)-shortest_qtprime(3))<1e-10) then
                                          Gamma_minusminus_N=Gamma_minusminus_N+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                          else
                                          Gamma_minusminus_U=Gamma_minusminus_U+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                                       end if
                                    end if
                                 end if
                              end if
                           end do
                        end do
                     end do
                  ! end if
               end if ! greater than jj
            ! end do
         end do
      end do
      WP4_minusminus=WP4_minusminus/nptk/nptk
    end if
    
    ! converting to THz
    Gamma_minusminus=Gamma_minusminus*3.37617087*1.d9/nptk/nptk
    Gamma_minusminus_N=Gamma_minusminus_N*3.37617087*1.d9/nptk/nptk
    Gamma_minusminus_U=Gamma_minusminus_U*3.37617087*1.d9/nptk/nptk
    Gamma_ao=Gamma_ao*3.37617087*1.d9/nptk/nptk
    Gamma_ao_eig=Gamma_ao_eig*3.37617087*1.d9/nptk/nptk
    Gamma_ao_top3=Gamma_ao_top3*3.37617087*1.d9/nptk/nptk

  end subroutine
  ! RTA-only version of 4ph ++ process using sampling method, Ind_plusplus; Avoid double counting
  subroutine RTA_plusplus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
      Gamma_plusplus,WP4_plusplus,Gamma_plusplus_N,Gamma_plusplus_U,Gamma_ao,Gamma_ao_eig,Gamma_ao_top3)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri),Index_l(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri),R_l(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_plusplus,WP4_plusplus
    real(kind=8),intent(out) :: Gamma_plusplus_N,Gamma_plusplus_U
    real(kind=8),intent(out) :: Gamma_ao(5),Gamma_ao_eig(5),Gamma_ao_top3(5)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3),shortest_qtprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime,fBEtprime
    real(kind=8) :: omega,omegap,omegadp,omegatp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3),realqtprime(3)
    real(kind=8) :: WP4
    complex(kind=8) :: Vp

   ! ----------- sampling method add -----------
   integer(kind=8) :: rand_num, iter, total_process, matrix_iter, temp_int
   real :: rand_matrix(num_sample_process_4ph*5)
   total_process = Nbands*nptk*Nbands*nptk*Nbands
   ! ----------- end sampling method add -----------


    Gamma_plusplus=0.d00
    Gamma_plusplus_N=0.d00
    Gamma_plusplus_U=0.d00
    Gamma_ao=0.d0; Gamma_ao_eig=0.d0; Gamma_ao_top3=0.d00
    WP4_plusplus=0.d00
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)

    if (omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: jj is momentum [ii:nptk], k is energy [startbranch:Nband]
      ! phonon4: ss is momentum [1:nptk], l is energy [1:Nband]
      ! total combination: Nbands*nptk*Nbands*nptk*Nbands/2
      ! j = n + FLOOR((m+1-n)*u)  ! equation to generate random number j in [n,m] from a uniform distribution u in [0,1]

      call random_seed()
      call random_number(rand_matrix)
      iter=1
      do while (iter<=num_sample_process_4ph)
         matrix_iter = (iter-1)*5
         ii=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+1)) ! phonon2 momentum [1:nptk]
         j=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+2)) ! phonon2 branch [1:Nband]
         jj=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+3)) ! phonon3 momentum [ii:nptk]
         startbranch=1
         if(jj==ii) startbranch=j
         k=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+4)) ! phonon3 branch [startbranch:Nband]

         qprime=IJK(:,ii)
         realqprime=matmul(rlattvec,qprime/dble(ngrid))

         qdprime=IJK(:,jj)
         realqdprime=matmul(rlattvec,qdprime/dble(ngrid))

         qtprime=modulo(q+qprime+qdprime,ngrid)
         realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
         ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! phonon4 momentum [1:nptk]
         l=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+5)) ! phonon4 branch [1:Nband]
         ! ----------- end sampling method add -----------
         if (jj>=ii .AND. k>=startbranch) then ! make sure that the phonon3 is in [ii:nptk], phonon3 branch is in [startbranch:Nband]
            omegap=energy(ii,j)
            omegadp=energy(jj,k)
            omegatp=energy(ss,l)
            if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
               sigma=scalebroad*base_sigma(&
               -velocity(jj,k,:)+velocity(ss,l,:))
               if (abs(omega+omegap+omegadp-omegatp).le.sigma) then
                  if (sigma.le.0.001) sigma=1/sqrt(Pi)
                  fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
                  fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                  fBEtprime=1.d0/(exp(hbar*omegatp/Kb/T)-1.D0)
                  WP4=(fBEprime*fBEdprime*(1+fBEtprime)-(1+fBEprime)*(1+fBEdprime)*fBEtprime)*&
                     exp(-(omega+omegap+omegadp-omegatp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                     (omega*omegap*omegadp*omegatp)
                  if(omegap.le.1.25 .or. omegadp.le.1.25 .or.omegatp.le.1.25) WP4=0
                  WP4_plusplus=WP4_plusplus+WP4
                  if (.not.onlyharmonic) then
                     Vp=Vp_pp(i,j,k,l,list(ll),ii,jj,ss,&
                              realqprime,realqdprime,realqtprime,eigenvect,&
                              Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
                     Gamma_plusplus=Gamma_plusplus+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)+merge(1,0,l.le.3)
                     ao_channel=5-nacoustic
                     Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     call accum_ao4_eig(hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2, &
                          list(ll), i, ii, j, jj, k, ss, l, Gamma_ao_eig, Gamma_ao_top3)
                     !========Normal and Umklapp scattering========
                     call ws_cell(q,shortest_q)
                     call ws_cell(qprime,shortest_qprime)
                     call ws_cell(qdprime,shortest_qdprime)
                     call ws_cell(qtprime,shortest_qtprime)
                     if (abs(shortest_q(1)+shortest_qprime(1)+shortest_qdprime(1)-shortest_qtprime(1))<1e-10.and.&
                        abs(shortest_q(2)+shortest_qprime(2)+shortest_qdprime(2)-shortest_qtprime(2))<1e-10.and.&
                        abs(shortest_q(3)+shortest_qprime(3)+shortest_qdprime(3)-shortest_qtprime(3))<1e-10) then
                        Gamma_plusplus_N=Gamma_plusplus_N+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                        else
                        Gamma_plusplus_U=Gamma_plusplus_U+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     end if
                  end if
               end if
            end if
         end if ! check momentum and energy conservation
         iter = iter + 1
      end do ! iter                        
      WP4_plusplus=WP4_plusplus/nptk/nptk
    end if
    ! converting to THz
    Gamma_plusplus=Gamma_plusplus*3.37617087*1.d9/nptk/nptk
    Gamma_plusplus_N=Gamma_plusplus_N*3.37617087*1.d9/nptk/nptk
    Gamma_plusplus_U=Gamma_plusplus_U*3.37617087*1.d9/nptk/nptk
    Gamma_ao=Gamma_ao*3.37617087*1.d9/nptk/nptk
    Gamma_ao_eig=Gamma_ao_eig*3.37617087*1.d9/nptk/nptk
    Gamma_ao_top3=Gamma_ao_top3*3.37617087*1.d9/nptk/nptk

   ! ----------- sampling method add -----------
   Gamma_plusplus = Gamma_plusplus/num_sample_process_4ph*total_process  
   Gamma_plusplus_N = Gamma_plusplus_N*total_process/num_sample_process_4ph
   Gamma_plusplus_U = Gamma_plusplus_U*total_process/num_sample_process_4ph
   Gamma_ao = Gamma_ao*total_process/num_sample_process_4ph
   Gamma_ao_eig = Gamma_ao_eig*total_process/num_sample_process_4ph
   Gamma_ao_top3 = Gamma_ao_top3*total_process/num_sample_process_4ph
   WP4_plusplus = WP4_plusplus*total_process/num_sample_process_4ph
   ! ----------- end sampling method add -----------


  end subroutine

  ! RTA-only version of 4ph +- process using sampling method, Ind_plusminus
  subroutine RTA_plusminus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
      Gamma_plusminus,WP4_plusminus,Gamma_plusminus_N,Gamma_plusminus_U,Gamma_ao,Gamma_ao_eig,Gamma_ao_top3)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri),Index_l(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri),R_l(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_plusminus,WP4_plusminus
    real(kind=8),intent(out) :: Gamma_plusminus_N,Gamma_plusminus_U
    real(kind=8),intent(out) :: Gamma_ao(5),Gamma_ao_eig(5),Gamma_ao_top3(5)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3),shortest_qtprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch,ao_channel,nacoustic
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime,fBEtprime
    real(kind=8) :: omega,omegap,omegadp,omegatp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3),realqtprime(3)
    real(kind=8) :: WP4
    complex(kind=8) :: Vp

   ! ----------- sampling method add -----------
   integer(kind=8) :: rand_num, iter, total_process, matrix_iter, temp_int
   real :: rand_matrix(num_sample_process_4ph*5)
   total_process = Nbands*nptk*Nbands*nptk*Nbands
   ! ----------- end sampling method add -----------


    Gamma_plusminus=0.d00
    Gamma_plusminus_N=0.d00
    Gamma_plusminus_U=0.d00
    Gamma_ao=0.d0; Gamma_ao_eig=0.d0; Gamma_ao_top3=0.d00
    WP4_plusminus=0.d00
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)

    if (omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: jj is momentum [1:nptk], k is energy [1:Nband]
      ! phonon4: ss is momentum [jj:nptk], l is energy [startbranch:Nband]
      ! total combination: Nbands*nptk*Nbands*nptk*Nbands/2
      ! j = n + FLOOR((m+1-n)*u)  ! equation to generate random number j in [n,m] from a uniform distribution u in [0,1]

      call random_seed()
      call random_number(rand_matrix)
      iter=1
      do while (iter<=num_sample_process_4ph)
         matrix_iter = (iter-1)*5
         ii=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+1)) ! phonon2 momentum [1:nptk]
         j=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+2)) ! phonon2 branch [1:Nband]
         jj=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+3)) ! phonon3 momentum [1:nptk]
         k=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+4)) ! phonon3 branch [1:Nband]

         qprime=IJK(:,ii)
         realqprime=matmul(rlattvec,qprime/dble(ngrid))
         qdprime=IJK(:,jj)
         realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
         qtprime=modulo(q+qprime-qdprime,ngrid)
         ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! phonon4 momentum [1:nptk]
         realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
         ! ----------- end sampling method add -----------
         startbranch=1
         if(ss==jj) startbranch=k
         l=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+5)) ! phonon4 branch [startbranch:Nband]
         if (ss>=jj .AND. l>=startbranch) then ! make sure that the phonon4 is in [jj:nptk], phonon4 branch is in [startbranch:Nband]
            omegap=energy(ii,j)
            omegadp=energy(jj,k)
            omegatp=energy(ss,l)
            if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
               sigma=scalebroad*base_sigma(&
               velocity(jj,k,:)-velocity(ss,l,:))
               if ((list(ll).ne.jj .or. i.ne.k).and.(list(ll).ne.ss .or. i.ne.l).and.&
                  (ii.ne.jj .or. j.ne.k).and.(ii.ne.ss .or. j.ne.l) )then ! none of the two pairs can be the same
                  if (abs(omega+omegap-omegadp-omegatp).le.sigma) then
                     if (sigma.le.0.001) sigma=1/sqrt(Pi)
                     fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
                     fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                     fBEtprime=1.d0/(exp(hbar*omegatp/Kb/T)-1.D0)
                     WP4=(fBEprime*(1+fBEdprime)*(1+fBEtprime)-(1+fBEprime)*fBEdprime*fBEtprime)*&
                        exp(-(omega+omegap-omegadp-omegatp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                        (omega*omegap*omegadp*omegatp)
                     if(omegap.le.1.25 .or. omegadp.le.1.25 .or.omegatp.le.1.25) WP4=0
                     WP4_plusminus=WP4_plusminus+WP4
                     if (.not.onlyharmonic) then
                        Vp=Vp_pm(i,j,k,l,list(ll),ii,jj,ss,&
                                 realqprime,realqdprime,realqtprime,eigenvect,&
                                 Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
                        Gamma_plusminus=Gamma_plusminus+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                        nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)+merge(1,0,l.le.3)
                        ao_channel=5-nacoustic
                        Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     call accum_ao4_eig(hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2, &
                          list(ll), i, ii, j, jj, k, ss, l, Gamma_ao_eig, Gamma_ao_top3)
                        !========Normal and Umklapp scattering========
                        call ws_cell(q,shortest_q)
                        call ws_cell(qprime,shortest_qprime)
                        call ws_cell(qdprime,shortest_qdprime)
                        call ws_cell(qtprime,shortest_qtprime)
                        if (abs(shortest_q(1)+shortest_qprime(1)-shortest_qdprime(1)-shortest_qtprime(1))<1e-10.and.&
                           abs(shortest_q(2)+shortest_qprime(2)-shortest_qdprime(2)-shortest_qtprime(2))<1e-10.and.&
                           abs(shortest_q(3)+shortest_qprime(3)-shortest_qdprime(3)-shortest_qtprime(3))<1e-10) then
                           Gamma_plusminus_N=Gamma_plusminus_N+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                           else
                           Gamma_plusminus_U=Gamma_plusminus_U+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                        end if
                     end if
                  end if
               end if
            end if
         end if ! check momentum and energy conservation
         iter = iter + 1
      end do ! iter
      WP4_plusminus=WP4_plusminus/nptk/nptk
    end if
    
    ! converting to THz
    Gamma_plusminus=Gamma_plusminus*3.37617087*1.d9/nptk/nptk
    Gamma_plusminus_N=Gamma_plusminus_N*3.37617087*1.d9/nptk/nptk
    Gamma_plusminus_U=Gamma_plusminus_U*3.37617087*1.d9/nptk/nptk
    Gamma_ao=Gamma_ao*3.37617087*1.d9/nptk/nptk
    Gamma_ao_eig=Gamma_ao_eig*3.37617087*1.d9/nptk/nptk
    Gamma_ao_top3=Gamma_ao_top3*3.37617087*1.d9/nptk/nptk

   ! ----------- sampling method add -----------
   Gamma_plusminus = Gamma_plusminus/num_sample_process_4ph*total_process    
   Gamma_plusminus_N = Gamma_plusminus_N*total_process/num_sample_process_4ph
   Gamma_plusminus_U = Gamma_plusminus_U*total_process/num_sample_process_4ph
   Gamma_ao = Gamma_ao*total_process/num_sample_process_4ph
   Gamma_ao_eig = Gamma_ao_eig*total_process/num_sample_process_4ph
   Gamma_ao_top3 = Gamma_ao_top3*total_process/num_sample_process_4ph
   WP4_plusminus = WP4_plusminus*total_process/num_sample_process_4ph
   ! ----------- end sampling method add -----------


  end subroutine

  ! RTA-only version of 4ph -- process using sampling method, Ind_minusminus
  subroutine RTA_minusminus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
      Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
      Gamma_minusminus,WP4_minusminus,Gamma_minusminus_N,Gamma_minusminus_U,Gamma_ao,Gamma_ao_eig,Gamma_ao_top3)
    implicit none

    integer(kind=4),intent(in) :: mm,NList,List(Nlist),IJK(3,nptk),Ntri
    integer(kind=4),intent(in) :: Index_i(Ntri),Index_j(Ntri),Index_k(Ntri),Index_l(Ntri)
    real(kind=8),intent(in) :: energy(nptk,Nbands),velocity(nptk,Nbands,3)
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri),R_j(3,Ntri),R_k(3,Ntri),R_l(3,Ntri)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    real(kind=8),intent(out) :: Gamma_minusminus,WP4_minusminus
    real(kind=8),intent(out) :: Gamma_minusminus_N,Gamma_minusminus_U
    real(kind=8),intent(out) :: Gamma_ao(5),Gamma_ao_eig(5),Gamma_ao_top3(5)
    real(kind=8) :: shortest_q(3),shortest_qprime(3),shortest_qdprime(3),shortest_qtprime(3)

    integer(kind=4) :: q(3),qprime(3),qdprime(3),qtprime(3),i,j,k,l
    integer(kind=4) :: Index_N(0:(Ngrid(1)-1),0:(Ngrid(2)-1),0:(Ngrid(3)-1))
    integer(kind=4) :: ii,jj,kk,ll,ss,startbranch1,startbranch2,ao_channel,nacoustic ! Ziqi add
    real(kind=8) :: sigma
    real(kind=8) :: fBEprime,fBEdprime,fBEtprime
    real(kind=8) :: omega,omegap,omegadp,omegatp
    real(kind=8) :: realq(3),realqprime(3),realqdprime(3),realqtprime(3)
    real(kind=8) :: WP4
    complex(kind=8) :: Vp

   ! ----------- sampling method add -----------
   integer(kind=8) :: rand_num, iter, total_process, matrix_iter, temp_int
   real :: rand_matrix(num_sample_process_4ph*5)
   total_process = Nbands*nptk*Nbands*nptk*Nbands
   ! ----------- end sampling method add -----------


    Gamma_minusminus=0.d00
    Gamma_minusminus_N=0.d00
    Gamma_minusminus_U=0.d00
    Gamma_ao=0.d0; Gamma_ao_eig=0.d0; Gamma_ao_top3=0.d00
    WP4_minusminus=0.d00
    do ii=0,Ngrid(1)-1
       do jj=0,Ngrid(2)-1
          do kk=0,Ngrid(3)-1
            Index_N(ii,jj,kk)=(kk*Ngrid(2)+jj)*Ngrid(1)+ii+1
          end do
       end do
    end do
    i=modulo(mm-1,Nbands)+1
    ll=int((mm-1)/Nbands)+1
    q=IJK(:,list(ll))
    realq=matmul(rlattvec,q/dble(ngrid))
    omega=energy(list(ll),i)

    if (omega.ne.0) then
      ! ----------- sampling method add -----------
      ! Note: 
      ! phonon1: ll is momentum [1:nptk], i is energy [1:Nband], ll and i are calculated from mm, mm is phonon number [1, Nbands*NList]
      ! phonon2: ii is momentum [1:nptk], j is energy [1:Nband]
      ! phonon3: jj is momentum [ii:nptk], k is energy [startbranch1:Nband]
      ! phonon4: ss is momentum [jj:nptk], l is energy [startbranch2:Nband]
      ! total combination: Nbands*nptk*Nbands*nptk*Nbands/2
      ! j = n + FLOOR((m+1-n)*u)  ! equation to generate random number j in [n,m] from a uniform distribution u in [0,1]

      call random_seed()
      call random_number(rand_matrix)
      iter=1
      do while (iter<=num_sample_process_4ph)
         matrix_iter = (iter-1)*5
         ii=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+1)) ! phonon2 momentum [1:nptk]
         j=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+2)) ! phonon2 branch [1:Nband]
         jj=1+FLOOR(INT(nptk+1-1)*rand_matrix(matrix_iter+3)) ! phonon3 momentum [ii:nptk]
         startbranch1=1
         if(jj==ii) startbranch1=j
         k=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+4)) ! phonon3 branch [startbranch1:Nband]

         qprime=IJK(:,ii)
         realqprime=matmul(rlattvec,qprime/dble(ngrid))
         qdprime=IJK(:,jj)
         realqdprime=matmul(rlattvec,qdprime/dble(ngrid))
         qtprime=modulo(q-qprime-qdprime,ngrid)
         realqtprime=matmul(rlattvec,qtprime/dble(ngrid))
         ss=Index_N(qtprime(1),qtprime(2),qtprime(3)) ! phonon4 momentum [jj:nptk]
         startbranch2=1
         if(ss==jj) startbranch2=k
         l=1+FLOOR(INT(Nbands+1-1)*rand_matrix(matrix_iter+5)) ! phonon4 branch [startbranch2:Nband]
         ! ----------- end sampling method add -----------

         if (jj>=ii .AND. k>=startbranch1 .AND. ss>=jj .AND. l>=startbranch2) then ! make sure that the phonon3 is in [ii:nptk], phonon3 branch is in [startbranch:Nband]

            omegap=energy(ii,j)
            omegadp=energy(jj,k)
            omegatp=energy(ss,l)
            if ((omegap.ne.0).and.(omegadp.ne.0).and.(omegatp.ne.0)) then
               sigma=scalebroad*base_sigma(&
               velocity(jj,k,:)-velocity(ss,l,:))
               if (abs(omega-omegap-omegadp-omegatp).le.sigma) then
                  if (sigma.le.0.001) sigma=1/sqrt(Pi)
                  fBEprime=1.d0/(exp(hbar*omegap/Kb/T)-1.D0)
                  fBEdprime=1.d0/(exp(hbar*omegadp/Kb/T)-1.D0)
                  fBEtprime=1.d0/(exp(hbar*omegatp/Kb/T)-1.D0)
                  WP4=((1+fBEprime)*(1+fBEdprime)*(1+fBEtprime)-fBEprime*fBEdprime*fBEtprime)*&
                     exp(-(omega-omegap-omegadp-omegatp)**2/(sigma**2))/sigma/sqrt(Pi)/&
                     (omega*omegap*omegadp*omegatp)
                  if(omegap.le.1.25 .or. omegadp.le.1.25 .or.omegatp.le.1.25) WP4=0
                  WP4_minusminus=WP4_minusminus+WP4
                  if (.not.onlyharmonic) then
                     Vp=Vp_mm(i,j,k,l,list(ll),ii,jj,ss,&
                              realqprime,realqdprime,realqtprime,eigenvect,&
                              Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l)
                     Gamma_minusminus=Gamma_minusminus+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     nacoustic=merge(1,0,i.le.3)+merge(1,0,j.le.3)+merge(1,0,k.le.3)+merge(1,0,l.le.3)
                     ao_channel=5-nacoustic
                     Gamma_ao(ao_channel)=Gamma_ao(ao_channel)+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     call accum_ao4_eig(hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2, &
                          list(ll), i, ii, j, jj, k, ss, l, Gamma_ao_eig, Gamma_ao_top3)
                     !========Normal and Umklapp scattering========
                     call ws_cell(q,shortest_q)
                     call ws_cell(qprime,shortest_qprime)
                     call ws_cell(qdprime,shortest_qdprime)
                     call ws_cell(qtprime,shortest_qtprime)
                     if (abs(shortest_q(1)-shortest_qprime(1)-shortest_qdprime(1)-shortest_qtprime(1))<1e-10.and.&
                        abs(shortest_q(2)-shortest_qprime(2)-shortest_qdprime(2)-shortest_qtprime(2))<1e-10.and.&
                        abs(shortest_q(3)-shortest_qprime(3)-shortest_qdprime(3)-shortest_qtprime(3))<1e-10) then
                        Gamma_minusminus_N=Gamma_minusminus_N+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                        else
                        Gamma_minusminus_U=Gamma_minusminus_U+hbarp*hbarp*pi/8.d0*WP4*abs(Vp)**2
                     end if
                  end if
               end if
            end if
         end if ! check momentum and energy conservation
         iter = iter + 1
      end do ! iter
      WP4_minusminus=WP4_minusminus/nptk/nptk
    end if
    
    ! converting to THz
    Gamma_minusminus=Gamma_minusminus*3.37617087*1.d9/nptk/nptk
    Gamma_minusminus_N=Gamma_minusminus_N*3.37617087*1.d9/nptk/nptk
    Gamma_minusminus_U=Gamma_minusminus_U*3.37617087*1.d9/nptk/nptk
    Gamma_ao=Gamma_ao*3.37617087*1.d9/nptk/nptk
    Gamma_ao_eig=Gamma_ao_eig*3.37617087*1.d9/nptk/nptk
    Gamma_ao_top3=Gamma_ao_top3*3.37617087*1.d9/nptk/nptk

   ! ----------- sampling method add -----------
   Gamma_minusminus = Gamma_minusminus/num_sample_process_4ph*total_process  
   Gamma_minusminus_N = Gamma_minusminus_N*total_process/num_sample_process_4ph
   Gamma_minusminus_U = Gamma_minusminus_U*total_process/num_sample_process_4ph
   Gamma_ao = Gamma_ao*total_process/num_sample_process_4ph
   Gamma_ao_eig = Gamma_ao_eig*total_process/num_sample_process_4ph
   Gamma_ao_top3 = Gamma_ao_top3*total_process/num_sample_process_4ph
   WP4_minusminus = WP4_minusminus*total_process/num_sample_process_4ph
   ! ----------- end sampling method add -----------



  end subroutine

  ! Wrapper around 4ph RTA subroutines with 3ph subroutines that splits the work among processors.
  subroutine RTA_driver_4ph(energy,velocity,eigenvect,Nlist,List,IJK,&
       Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,rate_scatt_4ph,rate_scatt_plusplus,rate_scatt_plusminus,rate_scatt_minusminus,&
       WP4_plusplus,WP4_plusminus,WP4_minusminus,&
       rate_scatt_plusplus_N,rate_scatt_plusminus_N,rate_scatt_minusminus_N,&
       rate_scatt_plusplus_U,rate_scatt_plusminus_U,rate_scatt_minusminus_U)
    implicit none

    include "mpif.h"

    real(kind=8),intent(in) :: energy(nptk,nbands)
    real(kind=8),intent(in) :: velocity(nptk,nbands,3)
    complex(kind=8),intent(in) :: eigenvect(nptk,Nbands,Nbands)
    integer(kind=4),intent(in) :: NList
    integer(kind=4),intent(in) :: List(Nlist)
    integer(kind=4),intent(in) :: IJK(3,nptk)
    integer(kind=4),intent(in) :: Ntri
    real(kind=8),intent(in) :: Phi(3,3,3,3,Ntri)
    real(kind=8),intent(in) :: R_j(3,Ntri)
    real(kind=8),intent(in) :: R_k(3,Ntri)
    real(kind=8),intent(in) :: R_l(3,Ntri)
    integer(kind=4),intent(in) :: Index_i(Ntri)
    integer(kind=4),intent(in) :: Index_j(Ntri)
    integer(kind=4),intent(in) :: Index_k(Ntri)
    integer(kind=4),intent(in) :: Index_l(Ntri)
    real(kind=8),intent(out) :: rate_scatt_4ph(Nbands,Nlist)
    real(kind=8),intent(out) :: rate_scatt_plusplus(Nbands,Nlist),rate_scatt_plusminus(Nbands,Nlist),rate_scatt_minusminus(Nbands,Nlist)
    real(kind=8),intent(out) :: rate_scatt_plusplus_N(Nbands,Nlist),rate_scatt_plusminus_N(Nbands,Nlist),rate_scatt_minusminus_N(Nbands,Nlist)
    real(kind=8),intent(out) :: rate_scatt_plusplus_U(Nbands,Nlist),rate_scatt_plusminus_U(Nbands,Nlist),rate_scatt_minusminus_U(Nbands,Nlist)
    real(kind=8),intent(out) :: WP4_plusplus(Nbands,Nlist),WP4_plusminus(Nbands,Nlist),WP4_minusminus(Nbands,Nlist)

    integer(kind=4) :: i
    integer(kind=4) :: ll
    integer(kind=4) :: mm
    real(kind=8) :: Gamma_plusplus,Gamma_plusminus,Gamma_minusminus
    real(kind=8) :: Gamma_plusplus_ao(5),Gamma_plusminus_ao(5),Gamma_minusminus_ao(5)
    real(kind=8) :: Gamma_plusplus_ao_eig(5),Gamma_plusminus_ao_eig(5),Gamma_minusminus_ao_eig(5)
    real(kind=8) :: Gamma_plusplus_ao_top3(5),Gamma_plusminus_ao_top3(5),Gamma_minusminus_ao_top3(5)
    real(kind=8) :: Gamma_plusplus_N,Gamma_plusminus_N,Gamma_minusminus_N,Gamma_plusplus_U,Gamma_plusminus_U,Gamma_minusminus_U
    real(kind=8) :: rate_scatt_plusplus_reduce(Nbands,Nlist),rate_scatt_plusminus_reduce(Nbands,Nlist),rate_scatt_minusminus_reduce(Nbands,Nlist)
    real(kind=8) :: rate_scatt_plusplus_reduce_N(Nbands,Nlist),rate_scatt_plusminus_reduce_N(Nbands,Nlist),rate_scatt_minusminus_reduce_N(Nbands,Nlist)
    real(kind=8) :: rate_scatt_plusplus_reduce_U(Nbands,Nlist),rate_scatt_plusminus_reduce_U(Nbands,Nlist),rate_scatt_minusminus_reduce_U(Nbands,Nlist) 
    real(kind=8) :: WP4_plusplus_reduce(Nbands*Nlist),WP4_plusminus_reduce(Nbands*Nlist),WP4_minusminus_reduce(Nbands*Nlist)
    real(kind=8) :: rate_scatt_ao4_reduce(5,Nbands,Nlist)
    real(kind=8) :: rate_scatt_ao4_eig_reduce(5,Nbands,Nlist)
    real(kind=8) :: rate_scatt_ao4_top3_reduce(5,Nbands,Nlist)

    rate_scatt_4ph=0.d00
    rate_scatt_plusplus_reduce=0.d00
    rate_scatt_plusplus_reduce_N=0.d00
    rate_scatt_plusplus_reduce_U=0.d00

    rate_scatt_plusminus_reduce=0.d00
    rate_scatt_plusminus_reduce_N=0.d00
    rate_scatt_plusminus_reduce_U=0.d00

    rate_scatt_minusminus_reduce=0.d00
    rate_scatt_minusminus_reduce_N=0.d00
    rate_scatt_minusminus_reduce_U=0.d00

    WP4_plusplus=0.d00
    WP4_plusminus=0.d00
    WP4_minusminus=0.d00

    WP4_plusplus_reduce=0.d00
    WP4_plusminus_reduce=0.d00
    WP4_minusminus_reduce=0.d00
    rate_scatt_ao4_reduce=0.d00
    rate_scatt_ao4_eig_reduce=0.d00
    rate_scatt_ao4_top3_reduce=0.d00
    if (allocated(rate_scatt_ao4)) deallocate(rate_scatt_ao4)
    allocate(rate_scatt_ao4(5,Nbands,Nlist))
    rate_scatt_ao4=0.d00
    if (allocated(rate_scatt_ao4_eig)) deallocate(rate_scatt_ao4_eig)
    allocate(rate_scatt_ao4_eig(5,Nbands,Nlist))
    rate_scatt_ao4_eig=0.d00
    if (allocated(rate_scatt_ao4_top3)) deallocate(rate_scatt_ao4_top3)
    allocate(rate_scatt_ao4_top3(5,Nbands,Nlist))
    rate_scatt_ao4_top3=0.d00

    do mm=myid+1,Nbands*NList,numprocs
       i=modulo(mm-1,Nbands)+1
       ll=int((mm-1)/Nbands)+1
       if (energy(List(ll),i).le.omega_max) then
         if (num_sample_process_4ph==-1) then ! do not sample
            call RTA_plusplus(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
                  Gamma_plusplus,WP4_plusplus_reduce(mm),Gamma_plusplus_N,Gamma_plusplus_U,Gamma_plusplus_ao,Gamma_plusplus_ao_eig,Gamma_plusplus_ao_top3)
            rate_scatt_plusplus_reduce(i,ll)=Gamma_plusplus
            rate_scatt_plusplus_reduce_N(i,ll)=Gamma_plusplus_N
            rate_scatt_plusplus_reduce_U(i,ll)=Gamma_plusplus_U
            call RTA_plusminus(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
                  Gamma_plusminus,WP4_plusminus_reduce(mm),Gamma_plusminus_N,Gamma_plusminus_U,Gamma_plusminus_ao,Gamma_plusminus_ao_eig,Gamma_plusminus_ao_top3)
            rate_scatt_plusminus_reduce(i,ll)=Gamma_plusminus
            rate_scatt_plusminus_reduce_N(i,ll)=Gamma_plusminus_N
            rate_scatt_plusminus_reduce_U(i,ll)=Gamma_plusminus_U
            call RTA_minusminus(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
                  Gamma_minusminus,WP4_minusminus_reduce(mm),Gamma_minusminus_N,Gamma_minusminus_U,Gamma_minusminus_ao,Gamma_minusminus_ao_eig,Gamma_minusminus_ao_top3)
            rate_scatt_minusminus_reduce(i,ll)=Gamma_minusminus
            rate_scatt_minusminus_reduce_N(i,ll)=Gamma_minusminus_N
            rate_scatt_minusminus_reduce_U(i,ll)=Gamma_minusminus_U
            rate_scatt_ao4_reduce(:,i,ll)=Gamma_plusplus_ao+Gamma_plusminus_ao+Gamma_minusminus_ao
            rate_scatt_ao4_eig_reduce(:,i,ll)=Gamma_plusplus_ao_eig+Gamma_plusminus_ao_eig+Gamma_minusminus_ao_eig
            rate_scatt_ao4_top3_reduce(:,i,ll)=Gamma_plusplus_ao_top3+Gamma_plusminus_ao_top3+Gamma_minusminus_ao_top3
         else ! do sampling method
            call RTA_plusplus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
                  Gamma_plusplus,WP4_plusplus_reduce(mm),Gamma_plusplus_N,Gamma_plusplus_U,Gamma_plusplus_ao,Gamma_plusplus_ao_eig,Gamma_plusplus_ao_top3)
            rate_scatt_plusplus_reduce(i,ll)=Gamma_plusplus
            rate_scatt_plusplus_reduce_N(i,ll)=Gamma_plusplus_N
            rate_scatt_plusplus_reduce_U(i,ll)=Gamma_plusplus_U
            call RTA_plusminus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
                  Gamma_plusminus,WP4_plusminus_reduce(mm),Gamma_plusminus_N,Gamma_plusminus_U,Gamma_plusminus_ao,Gamma_plusminus_ao_eig,Gamma_plusminus_ao_top3)
            rate_scatt_plusminus_reduce(i,ll)=Gamma_plusminus
            rate_scatt_plusminus_reduce_N(i,ll)=Gamma_plusminus_N
            rate_scatt_plusminus_reduce_U(i,ll)=Gamma_plusminus_U
            call RTA_minusminus_sample(mm,energy,velocity,eigenvect,Nlist,List,&
                  Ntri,Phi,R_j,R_k,R_l,Index_i,Index_j,Index_k,Index_l,IJK,&
                  Gamma_minusminus,WP4_minusminus_reduce(mm),Gamma_minusminus_N,Gamma_minusminus_U,Gamma_minusminus_ao,Gamma_minusminus_ao_eig,Gamma_minusminus_ao_top3)
            rate_scatt_minusminus_reduce(i,ll)=Gamma_minusminus
            rate_scatt_minusminus_reduce_N(i,ll)=Gamma_minusminus_N
            rate_scatt_minusminus_reduce_U(i,ll)=Gamma_minusminus_U
            rate_scatt_ao4_reduce(:,i,ll)=Gamma_plusplus_ao+Gamma_plusminus_ao+Gamma_minusminus_ao
            rate_scatt_ao4_eig_reduce(:,i,ll)=Gamma_plusplus_ao_eig+Gamma_plusminus_ao_eig+Gamma_minusminus_ao_eig
            rate_scatt_ao4_top3_reduce(:,i,ll)=Gamma_plusplus_ao_top3+Gamma_plusminus_ao_top3+Gamma_minusminus_ao_top3
         endif

       endif
    end do

    call MPI_ALLREDUCE(rate_scatt_plusplus_reduce,rate_scatt_plusplus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_plusplus_reduce_N,rate_scatt_plusplus_N,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_plusplus_reduce_U,rate_scatt_plusplus_U,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)

    call MPI_ALLREDUCE(rate_scatt_plusminus_reduce,rate_scatt_plusminus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_plusminus_reduce_N,rate_scatt_plusminus_N,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_plusminus_reduce_U,rate_scatt_plusminus_U,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)

    call MPI_ALLREDUCE(rate_scatt_minusminus_reduce,rate_scatt_minusminus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_minusminus_reduce_N,rate_scatt_minusminus_N,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_minusminus_reduce_U,rate_scatt_minusminus_U,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)

    call MPI_ALLREDUCE(WP4_plusplus_reduce,WP4_plusplus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(WP4_plusminus_reduce,WP4_plusminus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(WP4_minusminus_reduce,WP4_minusminus,Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_ao4_reduce,rate_scatt_ao4,5*Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_ao4_eig_reduce,rate_scatt_ao4_eig,5*Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)
    call MPI_ALLREDUCE(rate_scatt_ao4_top3_reduce,rate_scatt_ao4_top3,5*Nbands*Nlist,&
         MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,mm)

    rate_scatt_4ph=rate_scatt_plusplus+rate_scatt_plusminus+rate_scatt_minusminus
  end subroutine RTA_driver_4ph

end module processes
