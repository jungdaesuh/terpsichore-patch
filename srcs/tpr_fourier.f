! Copyright 2026 terpsichore-patch contributors
! Part of terpsichore-patch, a modified TERPSICHORE (2025 SPC-EPFL).
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!----------------------------------------------------------------------
!
! 1D separable Fourier synthesis/analysis and the Boozer-angle
! projection engine.  All routines are plain external subroutines:
! no modules, no saved variables and no shared mutable state.
!
! Grid conventions (uniform):
!   theta(j) = (j-1)*tpi/nj              j = 1..nj
!   phi(k)   = (k-1)*tpi/(nk*nper)       k = 1..nk
!   jk       = (k-1)*nj + j
!
! The two-dimensional phase is always split with the addition
! theorems
!   cos(m*th - n*ph) = cos(m*th)*cos(n*ph)
!                    + sin(m*th)*sin(n*ph)
!   sin(m*th - n*ph) = sin(m*th)*cos(n*ph)
!                    - cos(m*th)*sin(n*ph)
! so that all trig tables are one dimensional and all heavy
! contractions are cache-resident blocked DGEMM calls.
!----------------------------------------------------------------------

      recursive subroutine tpr_fourier_syn(nj,nk,nper,tpi,nmode,m_arr,
     &     n_arr,fc,fs,has_c,has_s,fout)
      implicit none
      integer nj,nk,nper,nmode
      integer m_arr(*),n_arr(*)
      logical has_c,has_s
      real tpi,fc(*),fs(*),fout(*)
c
c     Single-field synthesis is the nf=1 case of the batched kernel.
c
      call tpr_fourier_syn_batch(nj,nk,nper,tpi,nmode,
     &     m_arr,n_arr,1,fc,fs,has_c,has_s,fout)
      return
      end subroutine tpr_fourier_syn

      recursive subroutine tpr_fourier_syn_batch(nj,nk,nper,tpi,nmode,
     &     m_arr,n_arr,nf,fc,fs,has_c,has_s,fout)
      implicit none
      integer nj,nk,nper,nmode,nf
      integer m_arr(*),n_arr(*)
      logical has_c,has_s
      real tpi,fc(nmode,*),fs(nmode,*),fout(nj*nk,*)
c
      integer, parameter :: i8 = selected_int_kind(18)
      integer j,k,l,f,jk,mu,nu,im,in
      integer, allocatable :: mim(:),nin(:),mmap(:),nmap(:)
      real, allocatable :: cm(:,:),sm(:,:),cn(:,:),sn(:,:)
      real, allocatable :: ac(:,:),as(:,:),bc(:,:),bs(:,:)
      logical lsparse
      real th,ph,ct,st,cp,sp,cc,ss
      external tpr_dgemm
c
      if (nj .le. 0 .or. nk .le. 0) return
      if (nf .le. 0) return
      if (nmode .le. 0 .or. nper .le. 0 .or.
     &     (.not. has_c .and. .not. has_s)) then
         do f = 1, nf
            do jk = 1, nj*nk
               fout(jk,f) = 0.
            end do
         end do
         return
      end if
c
c     Compress the mode table to unique signed m and n values.
c
      allocate(mim(nmode),nin(nmode))
      allocate(mmap(nmode),nmap(nmode))
      call tpr_unique_int(nmode,m_arr,.false.,mim,mmap,mu)
      call tpr_unique_int(nmode,n_arr,.false.,nin,nmap,nu)
c
c     The dense plane is the scarce resource: bypass it when the unique
c     mode table is sparse compared with the (mu,nu) rectangle.
c
      lsparse = int(mu,i8)*int(nu,i8) .gt. 8_i8*int(nmode,i8)
c
c     One-dimensional trig tables (direct libm calls, full precision).
c
      allocate(cm(nj,mu),sm(nj,mu))
      allocate(cn(nk,nu),sn(nk,nu))
      do j = 1, nj
         th = (j-1)*tpi/nj
         do im = 1, mu
            cm(j,im) = cos(mim(im)*th)
            sm(j,im) = sin(mim(im)*th)
         end do
      end do
      do k = 1, nk
         ph = (k-1)*tpi/(nk*nper)
         do in = 1, nu
            cn(k,in) = cos(nin(in)*ph)
            sn(k,in) = sin(nin(in)*ph)
         end do
      end do
c
      if (lsparse) then
c
c        Bounded-memory path: contract each unique mode directly on the
c        (nj,nk) grid, accumulating its signed contribution in place.
c
         do f = 1, nf
            do jk = 1, nj*nk
               fout(jk,f) = 0.
            end do
            do l = 1, nmode
               im = mmap(l)
               in = nmap(l)
               do k = 1, nk
                  cp = cn(k,in)
                  sp = sn(k,in)
                  do j = 1, nj
                     jk = (k-1)*nj+j
                     ct = cm(j,im)
                     st = sm(j,im)
                     cc = ct*cp+st*sp
                     ss = st*cp-ct*sp
                     if (has_c) fout(jk,f) = fout(jk,f)
     &                    + fc(l,f)*cc
                     if (has_s) fout(jk,f) = fout(jk,f)
     &                    + fs(l,f)*ss
                  end do
               end do
            end do
         end do
      else
      allocate(ac(mu,nu),as(mu,nu),bc(mu,nk),bs(mu,nk))
      do f = 1, nf
         if (has_c) then
            do in = 1, nu
               do im = 1, mu
                  ac(im,in) = 0.
               end do
            end do
            do l = 1, nmode
               ac(mmap(l),nmap(l)) = ac(mmap(l),nmap(l)) + fc(l,f)
            end do
         end if
         if (has_s) then
            do in = 1, nu
               do im = 1, mu
                  as(im,in) = 0.
               end do
            end do
            do l = 1, nmode
               as(mmap(l),nmap(l)) = as(mmap(l),nmap(l)) + fs(l,f)
            end do
         end if
c
c        Stage 1: contract the n direction for every unique m.
c
         if (has_c .and. has_s) then
            call tpr_dgemm('N','T',mu,nk,nu,1.0,ac,mu,cn,nk,
     &           0.0,bc,mu)
            call tpr_dgemm('N','T',mu,nk,nu,-1.0,as,mu,sn,nk,
     &           1.0,bc,mu)
            call tpr_dgemm('N','T',mu,nk,nu,1.0,ac,mu,sn,nk,
     &           0.0,bs,mu)
            call tpr_dgemm('N','T',mu,nk,nu,1.0,as,mu,cn,nk,
     &           1.0,bs,mu)
         else if (has_c) then
            call tpr_dgemm('N','T',mu,nk,nu,1.0,ac,mu,cn,nk,
     &           0.0,bc,mu)
            call tpr_dgemm('N','T',mu,nk,nu,1.0,ac,mu,sn,nk,
     &           0.0,bs,mu)
         else
            call tpr_dgemm('N','T',mu,nk,nu,-1.0,as,mu,sn,nk,
     &           0.0,bc,mu)
            call tpr_dgemm('N','T',mu,nk,nu,1.0,as,mu,cn,nk,
     &           0.0,bs,mu)
         end if
c
c        Stage 2: contract the m direction onto the theta grid.
c
         call tpr_dgemm('N','N',nj,nk,mu,1.0,cm,nj,bc,mu,
     &        0.0,fout(1,f),nj)
         call tpr_dgemm('N','N',nj,nk,mu,1.0,sm,nj,bs,mu,
     &        1.0,fout(1,f),nj)
      end do
c
      deallocate(ac,as,bc,bs)
      end if
      deallocate(cm,sm,cn,sn)
      deallocate(mim,nin,mmap,nmap)
      return
      end subroutine tpr_fourier_syn_batch

      recursive subroutine tpr_fourier_anl(nj,nk,nper,tpi,scale,nmode,
     &     m_arr,n_arr,fin,want_c,want_s,fc_out,fs_out)
      implicit none
      integer nj,nk,nper,nmode
      integer m_arr(*),n_arr(*)
      logical want_c,want_s
      real tpi,scale,fin(*),fc_out(*),fs_out(*)
c
c     Single-field analysis is the nf=1 case of the batched kernel.
c
      call tpr_fourier_anl_batch(nj,nk,nper,tpi,scale,nmode,
     &     m_arr,n_arr,1,fin,want_c,want_s,fc_out,fs_out)
      return
      end subroutine tpr_fourier_anl

      recursive subroutine tpr_fourier_anl_batch(nj,nk,nper,tpi,scale,
     &     nmode,m_arr,n_arr,nf,fin,want_c,want_s,fc_out,fs_out)
      implicit none
      integer nj,nk,nper,nmode,nf
      integer m_arr(*),n_arr(*)
      logical want_c,want_s
      real tpi,scale,fin(nj*nk,*)
      real fc_out(nmode,*),fs_out(nmode,*)
c
      integer, parameter :: i8 = selected_int_kind(18)
      integer j,k,l,f,jk,mu,nu,im,in
      integer, allocatable :: mim(:),nin(:),mmap(:),nmap(:)
      real, allocatable :: cm(:,:),sm(:,:),cn(:,:),sn(:,:)
      real, allocatable :: tc(:,:),ts(:,:),g1(:,:),g2(:,:)
      logical lsparse
      real th,ph,ct,st,cp,sp,cc,ss,sumc,sums
      external tpr_dgemm
c
      if (nf .le. 0) return
      if (nmode .le. 0) return
      if (.not. want_c .and. .not. want_s) return
      if (nj .le. 0 .or. nk .le. 0 .or. nper .le. 0) then
         if (want_c) then
            do f = 1, nf
               do l = 1, nmode
                  fc_out(l,f) = 0.
               end do
            end do
         end if
         if (want_s) then
            do f = 1, nf
               do l = 1, nmode
                  fs_out(l,f) = 0.
               end do
            end do
         end if
         return
      end if
c
c     Compress the mode table to unique signed m and n values.
c
      allocate(mim(nmode),nin(nmode))
      allocate(mmap(nmode),nmap(nmode))
      call tpr_unique_int(nmode,m_arr,.false.,mim,mmap,mu)
      call tpr_unique_int(nmode,n_arr,.false.,nin,nmap,nu)
      lsparse = int(mu,i8)*int(nu,i8) .gt. 8_i8*int(nmode,i8)
c
      allocate(cm(nj,mu),sm(nj,mu))
      allocate(cn(nk,nu),sn(nk,nu))
      do j = 1, nj
         th = (j-1)*tpi/nj
         do im = 1, mu
            cm(j,im) = cos(mim(im)*th)
            sm(j,im) = sin(mim(im)*th)
         end do
      end do
      do k = 1, nk
         ph = (k-1)*tpi/(nk*nper)
         do in = 1, nu
            cn(k,in) = cos(nin(in)*ph)
            sn(k,in) = sin(nin(in)*ph)
         end do
      end do
c
      if (lsparse) then
c
c        Bounded-memory path: project each unique mode directly from
c        the (nj,nk) field, with no dense (mu,nu) plane.
c
         do f = 1, nf
            do l = 1, nmode
               im = mmap(l)
               in = nmap(l)
               sumc = 0.
               sums = 0.
               do k = 1, nk
                  cp = cn(k,in)
                  sp = sn(k,in)
                  do j = 1, nj
                     jk = (k-1)*nj+j
                     ct = cm(j,im)
                     st = sm(j,im)
                     cc = ct*cp+st*sp
                     ss = st*cp-ct*sp
                     sumc = sumc+fin(jk,f)*cc
                     sums = sums+fin(jk,f)*ss
                  end do
               end do
               if (want_c) fc_out(l,f) = scale*sumc
               if (want_s) fs_out(l,f) = scale*sums
            end do
         end do
      else
      allocate(tc(mu,nk),ts(mu,nk))
      allocate(g1(mu,nu),g2(mu,nu))
      do f = 1, nf
c
c        Stage 1: theta transform of the real-space field.
c
         call tpr_dgemm('T','N',mu,nk,nj,1.0,cm,nj,
     &        fin(1,f),nj,0.0,tc,mu)
         call tpr_dgemm('T','N',mu,nk,nj,1.0,sm,nj,
     &        fin(1,f),nj,0.0,ts,mu)
c
c        Stage 2: phi transform, then read the unique (m,n) plane.
c
         if (want_c) then
            call tpr_dgemm('N','N',mu,nu,nk,1.0,tc,mu,cn,nk,
     &           0.0,g1,mu)
            call tpr_dgemm('N','N',mu,nu,nk,1.0,ts,mu,sn,nk,
     &           0.0,g2,mu)
            do l = 1, nmode
               fc_out(l,f) = scale*(g1(mmap(l),nmap(l))
     &              +g2(mmap(l),nmap(l)))
            end do
         end if
         if (want_s) then
            call tpr_dgemm('N','N',mu,nu,nk,1.0,ts,mu,cn,nk,
     &           0.0,g1,mu)
            call tpr_dgemm('N','N',mu,nu,nk,1.0,tc,mu,sn,nk,
     &           0.0,g2,mu)
            do l = 1, nmode
               fs_out(l,f) = scale*(g1(mmap(l),nmap(l))
     &              -g2(mmap(l),nmap(l)))
            end do
         end if
      end do
c
      deallocate(tc,ts,g1,g2)
      end if
      deallocate(cm,sm,cn,sn)
      deallocate(mim,nin,mmap,nmap)
      return
      end subroutine tpr_fourier_anl_batch

      recursive subroutine tpr_vmtobo_project(njk,lmnb,mb,nb,thb,phb,
     &     ncos,fcos,nsin,fsin,c_out,s_out)
      implicit none
      integer njk,lmnb,mb(*),nb(*),ncos,nsin
      real thb(*),phb(*),fcos(njk,*),fsin(njk,*)
      real c_out(lmnb,*),s_out(lmnb,*)
c
      integer, parameter :: nb_blk = 256
      integer jk,l,p,im,in,mu,nu,j0,nblk,ncol,ib
      integer, allocatable :: muv(:),nuv(:),mmap(:),nmap(:)
      integer, allocatable :: nptr(:),ncnt(:),mord(:)
      real, allocatable :: cmb(:,:),smb(:,:),cnb(:,:),snb(:,:)
      real, allocatable :: fw1(:,:),fw2(:,:),a1(:,:),a2(:,:)
      real sm,sn
      external tpr_dgemm
c
      if (lmnb .le. 0) return
      if (ncos .le. 0 .and. nsin .le. 0) return
      if (ncos .gt. 0) then
         do p = 1, ncos
            do l = 1, lmnb
               c_out(l,p) = 0.
            end do
         end do
      end if
      if (nsin .gt. 0) then
         do p = 1, nsin
            do l = 1, lmnb
               s_out(l,p) = 0.
            end do
         end do
      end if
      if (njk .le. 0) return
c
c     Deduplicate the absolute poloidal/toroidal mode numbers.
c
      allocate(muv(lmnb),nuv(lmnb))
      allocate(mmap(lmnb),nmap(lmnb))
      call tpr_unique_int(lmnb,mb,.true.,muv,mmap,mu)
      call tpr_unique_int(lmnb,nb,.true.,nuv,nmap,nu)
      allocate(nptr(nu+1),ncnt(nu),mord(lmnb))
      do in = 1, nu
         ncnt(in) = 0
      end do
      do l = 1, lmnb
         in = nmap(l)
         ncnt(in) = ncnt(in) + 1
      end do
      nptr(1) = 1
      do in = 1, nu
         nptr(in+1) = nptr(in) + ncnt(in)
         ncnt(in) = nptr(in)
      end do
      do l = 1, lmnb
         in = nmap(l)
         mord(ncnt(in)) = l
         ncnt(in) = ncnt(in) + 1
      end do
c
      ncol = ncos+nsin
      allocate(cmb(nb_blk,mu),smb(nb_blk,mu))
      allocate(cnb(nb_blk,nu),snb(nb_blk,nu))
      allocate(fw1(nb_blk,ncol),fw2(nb_blk,ncol))
      allocate(a1(mu,ncol),a2(mu,ncol))
c
c     Stream the (theta,phi) grid in cache-sized blocks.
c
      do j0 = 1, njk, nb_blk
         nblk = min(nb_blk,njk-j0+1)
c
         do im = 1, mu
            do jk = 1, nblk
               cmb(jk,im) = cos(muv(im)*thb(j0+jk-1))
               smb(jk,im) = sin(muv(im)*thb(j0+jk-1))
            end do
         end do
         do in = 1, nu
            do jk = 1, nblk
               cnb(jk,in) = cos(nuv(in)*phb(j0+jk-1))
               snb(jk,in) = sin(nuv(in)*phb(j0+jk-1))
            end do
         end do
c
         do in = 1, nu
c
c           Pre-multiply the field columns by cos/sin(|n|*phi).
c
            if (ncos .gt. 0) then
               do p = 1, ncos
                  do jk = 1, nblk
                     fw1(jk,p) = fcos(j0+jk-1,p)*cnb(jk,in)
                     fw2(jk,p) = fcos(j0+jk-1,p)*snb(jk,in)
                  end do
               end do
            end if
            if (nsin .gt. 0) then
               do p = 1, nsin
                  do jk = 1, nblk
                     fw1(jk,ncos+p) = fsin(j0+jk-1,p)*snb(jk,in)
                     fw2(jk,ncos+p) = fsin(j0+jk-1,p)*cnb(jk,in)
                  end do
               end do
            end if
c
c           Contract with cos/sin(|m|*theta).
c
            call tpr_dgemm('T','N',mu,ncol,nblk,1.0,cmb,nb_blk,
     &           fw1,nb_blk,0.0,a1,mu)
            call tpr_dgemm('T','N',mu,ncol,nblk,1.0,smb,nb_blk,
     &           fw2,nb_blk,0.0,a2,mu)
c
c           Scatter-add with the sign folding of the mode table.
c
            do ib = nptr(in), nptr(in+1)-1
               l = mord(ib)
               im = mmap(l)
               sm = 1.
               if (mb(l) .lt. 0) sm = -1.
               sn = 1.
               if (nb(l) .lt. 0) sn = -1.
               if (ncos .gt. 0) then
                  do p = 1, ncos
                     c_out(l,p) = c_out(l,p) + a1(im,p)
     &                    + sm*sn*a2(im,p)
                  end do
               end if
               if (nsin .gt. 0) then
                  do p = 1, nsin
                     s_out(l,p) = s_out(l,p) + sm*a2(im,ncos+p)
     &                    - sn*a1(im,ncos+p)
                  end do
               end if
            end do
         end do
      end do
c
      deallocate(fw1,fw2,a1,a2)
      deallocate(cmb,smb,cnb,snb)
      deallocate(nptr,ncnt,mord)
      deallocate(muv,nuv,mmap,nmap)
      return
      end subroutine tpr_vmtobo_project

      recursive subroutine tpr_unique_int(n,keys,use_abs,uval,map,nu)
      implicit none
      integer n,nu,keys(*),uval(*),map(*)
      logical use_abs
      integer, allocatable :: idx(:),gval(:),gfirst(:),gord(:),inv(:)
      integer i,p,q,g,tmp,kcur,kprev
c
      nu = 0
      if (n .le. 0) return
      allocate(idx(n),gval(n),gfirst(n),gord(n),inv(n))
      do i = 1, n
         idx(i) = i
      end do
c     Heap-sort the indices by signed or absolute key value.
      do i = n/2, 1, -1
         call tpr_sift_int(n,keys,use_abs,idx,i)
      end do
      do i = n, 2, -1
         tmp = idx(1)
         idx(1) = idx(i)
         idx(i) = tmp
         call tpr_sift_int(i-1,keys,use_abs,idx,1)
      end do
c     Group duplicates and track earliest input index per unique key.
      kprev = 0
      do p = 1, n
         i = idx(p)
         kcur = keys(i)
         if (use_abs) kcur = abs(kcur)
         if (p .eq. 1) then
            nu = 1
            gval(1) = kcur
            gfirst(1) = i
            kprev = kcur
         else if (kcur .ne. kprev) then
            nu = nu+1
            gval(nu) = kcur
            gfirst(nu) = i
            kprev = kcur
         else if (i .lt. gfirst(nu)) then
            gfirst(nu) = i
         end if
         map(i) = nu
      end do
c     Order unique entries by first appearance to preserve summation.
      do q = 1, nu
         gord(q) = q
      end do
      do q = nu/2, 1, -1
         call tpr_sift_int(nu,gfirst,.false.,gord,q)
      end do
      do q = nu, 2, -1
         tmp = gord(1)
         gord(1) = gord(q)
         gord(q) = tmp
         call tpr_sift_int(q-1,gfirst,.false.,gord,1)
      end do
      do q = 1, nu
         g = gord(q)
         uval(q) = gval(g)
         inv(g) = q
      end do
      do i = 1, n
         map(i) = inv(map(i))
      end do
      deallocate(idx,gval,gfirst,gord,inv)
      return
      end subroutine tpr_unique_int

      recursive subroutine tpr_sift_int(n,keys,use_abs,idx,root)
      implicit none
      integer n,keys(*),idx(*),root
      logical use_abs
      integer i,j,tmp,ki,kj
c
      i = root
      do while (2*i .le. n)
         j = 2*i
         if (j .lt. n) then
            ki = keys(idx(j))
            kj = keys(idx(j+1))
            if (use_abs) then
               ki = abs(ki)
               kj = abs(kj)
            end if
            if (kj .gt. ki) j = j+1
         end if
         ki = keys(idx(i))
         kj = keys(idx(j))
         if (use_abs) then
            ki = abs(ki)
            kj = abs(kj)
         end if
         if (ki .ge. kj) exit
         tmp = idx(i)
         idx(i) = idx(j)
         idx(j) = tmp
         i = j
      end do
      return
      end subroutine tpr_sift_int
