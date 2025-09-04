      subroutine remove_res_from_flst(flst_born_in,flst_bornres_in,flst_born_out)
      implicit none
      include 'nlegborn.h'
      integer flst_born_in(nlegborn),flst_bornres_in(nlegborn)
      integer flst_born_out(nlegbornexternal)
      integer i,j,m
c     Remove resonances from flavour structures
      flst_born_out = -1d6
      m = 1
      do i=1,nlegborn
         do j=1,nlegborn
            if(i.eq.flst_bornres_in(j)) then
               goto 11
            endif
         enddo
         if (m > nlegbornexternal) goto 11
         flst_born_out(m) = flst_born_in(i)
         m = m + 1
 11      continue
      enddo
c$$$      if (m .ne. nlegbornexternal+1) then
c$$$         write(*,*)
c$$$         stop
c$$$      endif
      end
      
      subroutine get_uub_flav(iuborn,flav_uub)
      implicit none
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_kn.h'
      include 'pwhg_st.h'
      integer iuborn,flav_vec(nlegbornexternal),flav_uub,i,ijet
      real*8 kn_cmpborn_nores(0:3,nlegborn)
      integer bnlegs_fs,rnlegs_fs,bflav_fs(nlegborn)
      real*8 yjet

c     Decide on the Sudakov depending on the flavor structure and kinematics
c     I first define a vector with the flavor information, flav_vec 
      call remove_res_from_flst(flst_born(:,iuborn),flst_bornres(:,iuborn),flav_vec)
      
c     We are dealing always with ttJ kinematics at this point,
c     no additional radiation 
c     Therefore if the initial state is gg or qqb, we know which is the UUB
      if (flav_vec(1) == 0 .and. flav_vec(2) == 0) then
         flav_uub=0             ! gg ->tt UUB
      elseif (flav_vec(1) == -flav_vec(2) .and. flav_vec(1) .gt. 0) then ! for charge-neutral processes
         flav_uub=flav_vec(1)   ! qqb->tt UUB
      elseif (flav_vec(1) .ne. -flav_vec(2) .and. flav_vec(1) .ne. 0 .and. flav_vec(2) .ne. 0) then
         print*, "ERROR: chared final states not yet implemented, go to auxiliary routines and start fixing from there."
         stop
      else
c     We are in the case qg->tt+q, need to check the kinematics
c     to decide which is the UUB. We check if the emitted parton
c     is closer (in rapidity) to the gluon or the quark
c     We first define the rapidity of the emitted parton
c     The first step is to identify the position of that parton
c     Assuming we are considering pp->QQF+F with F colourless,
c     there should be a single light parton in the FS in UB
         ijet = -1
         do i=3,nlegbornexternal
            if(abs(flav_vec(i)).le.st_nlight) then
               if(ijet.ne.-1) then
                  write(*,*) "ERROR: found more than one light parton in the final state"
                  stop
               endif
               ijet=i
            endif
         enddo

         call get_fs_particles_momenta(flst_bornlength(1),flst_born(:,1),flst_bornres(:,1),kn_cmpborn,bnlegs_fs,bflav_fs,kn_cmpborn_nores)

         yjet=0.5d0*log((kn_cmpborn_nores(0,ijet)+kn_cmpborn_nores(3,ijet))/(kn_cmpborn_nores(0,ijet)-kn_cmpborn_nores(3,ijet)))
c     Assuming we are in the CM of p1+p2 
c     the emitted parton will be closer to p1 if yjet>0, or to p2 if yjet<0
c     The UUB will be given by the flavor of the parton further away from p5
         if(yjet.gt.0) then
            flav_uub=-flav_vec(2)
         elseif(yjet.lt.0) then
            flav_uub=flav_vec(1)
         endif
      endif       

      end


      subroutine getyetaptmass(p,y,eta,pt,mass)
      implicit none
      real * 8 p(4),y,eta,pt,mass,pv
      real *8 tiny
      parameter (tiny=1.d-5)
      y=0.5d0*log((p(4)+p(3))/(p(4)-p(3)))
      pt=sqrt(p(1)**2+p(2)**2)
      pv=sqrt(pt**2+p(3)**2)
      if(pt.lt.tiny)then
         eta=sign(1.d0,p(3))*1.d8
      else
         eta=0.5d0*log((pv+p(3))/(pv-p(3)))
      endif
      mass=sqrt(abs(p(4)**2-pv**2))
      end

      subroutine getdydetadphidr(p1,p2,dy,deta,dphi,dr)
      implicit none
      include 'pwhg_math.h' 
      real * 8 p1(*),p2(*),dy,deta,dphi,dr
      real * 8 y1,eta1,pt1,mass1,phi1
      real * 8 y2,eta2,pt2,mass2,phi2
      call getyetaptmass(p1,y1,eta1,pt1,mass1)
      call getyetaptmass(p2,y2,eta2,pt2,mass2)
      dy=y1-y2
      deta=eta1-eta2
      phi1=atan2(p1(1),p1(2))
      phi2=atan2(p2(1),p2(2))
      dphi=abs(phi1-phi2)
      dphi=min(dphi,2d0*pi-dphi)
      dr=sqrt(deta**2+dphi**2)
      end


      subroutine set_yukawa_scales_QQF(muyuk)
      implicit none
      include 'PhysPars.h'
      include 'nlegborn.h'
      include 'pwhg_flst.h'
      include 'pwhg_flg.h'
      include 'pwhg_kn.h'
      real * 8 muyuk
      logical ini
      data ini/.true./
      integer whichyukawa
      save ini
      real *8 muref
      real *8 dotp
      external dotp
      logical Y_higgscale
      real * 8 pt2,p(0:3)
      real * 8 powheginput
      double precision pT_jet1, pT_jet2, dyj12, detaj12, dphij12, drj12, pjet1(4), pjet2(4)
      real*8 kn_pborn_nores(0:3,nlegborn),kn_preal_nores(0:3,nlegreal)
      integer bnlegs_fs,rnlegs_fs,bflav_fs(nlegborn),rflav_fs(nlegreal)
      external powheginput
      common/yukscaleinfo/ Y_higgscale, whichyukawa
      integer, parameter :: nlegs_uub=nlegbornexternal-1
      integer i
      logical nores
      save nores
      if(ini) then
         nores=powheginput('#nores').eq.1
         Y_higgscale=.true.
         if(powheginput('#Y_higgscale').eq.0) then
            Y_higgscale=.false.
            whichyukawa=0
            if(powheginput('#whichyukawa').ge.0)then
               whichyukawa=powheginput('#whichyukawa')
            endif
         endif
      endif
      if(nores) then
         kn_pborn_nores = kn_pborn
         kn_preal_nores = kn_preal
      else
         ! get momenta without resonance
         if (flg_btildepart.eq.'b'.or.flg_btildepart.eq.'c') then
            call get_fs_particles_momenta(flst_bornlength(1),flst_born(:,1),flst_bornres(:,1),kn_pborn,bnlegs_fs,bflav_fs,kn_pborn_nores)
         else
            call get_fs_particles_momenta(flst_reallength(1),flst_real(:,1),flst_realres(:,1),kn_preal,bnlegs_fs,bflav_fs,kn_preal_nores)
         endif
      endif
      if (.not.Y_higgscale) then
        if (ini) then
          write(*,*)""
          write(*,*) '*************************************'
          write(*,*) '          BOTTOM YUKAWA'
          if (whichyukawa.eq.0) then
            write(*,*) '    scale set to H_T^QQF/2'
          elseif (whichyukawa.eq.1) then
            write(*,*) '    scale set to m_QQF/2'
          elseif (whichyukawa.eq.2) then
            write(*,*) '    scale set to m_QQF'
          elseif (whichyukawa.eq.3) then
            write(*,*) '    scale set to H_T^QQF+jets/2'
          elseif (whichyukawa.eq.4) then
            write(*,*) '    scale set to H_T^QQF/4'
          elseif (whichyukawa.eq.5) then
             write(*,*) '   scale set to H_T^QQF+jets/4'
          else
            write(*,*) "runningscale value not allowed"
            call exit(1)
          endif
          write(*,*) '*************************************'
          write(*,*)""
          ini=.false.
        endif
        if(whichyukawa.eq.0.or.whichyukawa.eq.4)then
!     sum of QQF transverse masses, mT = sqrt(m^2 + pT^2) = sqrt(E^2 - pz^2)
          muref = 0d0
          if (flg_btildepart.eq.'b'.or.flg_btildepart.eq.'c') then
            do i=3,nlegs_uub
              muref = muref + sqrt(kn_pborn_nores(0,i)**2 - kn_pborn_nores(3,i)**2)
            enddo
          else
            do i=3,nlegs_uub
              muref = muref + sqrt(kn_preal_nores(0,i)**2 - kn_preal_nores(3,i)**2)
            enddo
          endif
          if(whichyukawa.eq.0) muref=muref/2.
          if(whichyukawa.eq.4) muref=muref/4.
        elseif(whichyukawa.eq.6)then
! CB  sum of QQF transverse masses avoiding the Higgs one
          if (flg_btildepart.eq.'b'.or.flg_btildepart.eq.'c') then
            do i=3,nlegs_uub-1
              muref = muref + sqrt(kn_pborn_nores(0,i)**2 - kn_pborn_nores(3,i)**2)
            enddo
          else
            do i=3,nlegs_uub-1
              muref = muref + sqrt(kn_preal_nores(0,i)**2 - kn_preal_nores(3,i)**2)
            enddo
         endif
         muref=muref/2.
        elseif(whichyukawa.eq.1.or.whichyukawa.eq.2)then
!     Invariant mass of the QQF system
          p(:) = 0d0
          do i=3,nlegs_uub
             if (flg_btildepart.eq.'b'.or.flg_btildepart.eq.'c') then
                p(:) = p(:) + kn_pborn_nores(:,i)
             else
                p(:) = p(:) + kn_preal_nores(:,i)
             endif
          enddo
          muref=sqrt(p(0)**2-p(1)**2-p(2)**2-p(3)**2)
          if(whichyukawa.eq.1) muref=muref/2.
        elseif(whichyukawa.eq.3.or.whichyukawa.eq.5)then
!     sum of QQF+jet transverse masses, mT = sqrt(m^2 + pT^2) = sqrt(E^2 - pz^2)
          if (flg_btildepart.eq.'b'.or.flg_btildepart.eq.'c') then
            pT_jet1 = sqrt(kn_pborn_nores(1,nlegs_uub+1)**2+kn_pborn_nores(2,nlegs_uub+1)**2)
            muref = pT_jet1
            do i=3,nlegs_uub
              muref = muref + sqrt(kn_pborn_nores(0,i)**2 - kn_pborn_nores(3,i)**2)
            enddo
          else
            pjet1(:)=(/ kn_preal_nores(1,nlegs_uub+1), kn_preal_nores(2,nlegs_uub+1), kn_preal_nores(3,nlegs_uub+1), kn_preal_nores(0,nlegs_uub+1) /)
            pjet2(:)=(/ kn_preal_nores(1,nlegs_uub+2), kn_preal_nores(2,nlegs_uub+2), kn_preal_nores(3,nlegs_uub+2), kn_preal_nores(0,nlegs_uub+2) /)
            call getdydetadphidr(pjet1,pjet2,dyj12,detaj12,dphij12,drj12)
            if(drj12 .lt. 0.4d0) then
              pT_jet1 = sqrt((kn_preal_nores(1,nlegs_uub+1)+kn_preal_nores(1,nlegs_uub+2))**2+(kn_preal_nores(2,nlegs_uub+1)+kn_preal_nores(2,nlegs_uub+2))**2)
              pT_jet2 = 0d0
            else
              pT_jet1 = sqrt(kn_preal_nores(1,nlegs_uub+1)**2+kn_preal_nores(2,nlegs_uub+1)**2)
              pT_jet2 = sqrt(kn_preal_nores(1,nlegs_uub+2)**2+kn_preal_nores(2,nlegs_uub+2)**2)
            endif
            muref = pT_jet1 + pT_jet2
            do i=3,nlegs_uub
              muref = muref + sqrt(kn_preal_nores(0,i)**2 - kn_preal_nores(3,i)**2)
            enddo
          endif
          if(whichyukawa.eq.3) muref=muref/2.
          if(whichyukawa.eq.5) muref=muref/4.
        endif
      else
        if (ini) then
          write(*,*)""
          write(*,*) '*************************************************'
          write(*,*) '              BOTTOM YUKAWA SCALE'
          write(*,*) '        set to the Higgs mass (not dynamical)'
          write(*,*) '*************************************************'
          write(*,*)""
          ini=.false.
        endif
        muref = 125d0
      endif
      muyuk=muref
      end
