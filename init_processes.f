      subroutine init_processes
      use openloops, only: set_parameter
      implicit none
      include "nlegborn.h"
      include "pwhg_flst.h"
      include "pwhg_st.h"
      include 'pwhg_ckm.h'
      include 'pwhg_physpar.h'
      include 'pwhg_res.h'
      include "pwhg_flg.h" 
      integer i, int(maxprocreal), ickm
      integer nmaxres_real,nmaxres_born,dim_integ
      real * 8 powheginput

      double precision yukmuren, yukmass, yukmur
      
cccccccYUKAWA RUNNING
      print*, 'RUNNING of Yukawa Bottom mass...'
      yukmur=125.0d0
      yukmuren=st_renfact*yukmur
      call runningYuk(yukmuren,yukmass)
      print*, 'yukmuren= ', yukmuren
      print*, 'yukmass= ', yukmass
      print*, '...done'
cccccccEND YUKAWA RUNNING
      
      do i=1,maxprocreal
         int(i)=i
      enddo

      ickm = 2   !   0,1,2 for general, ckm_cabibbo, ckm_diag
      ckm_diag = .false.
      ckm_cabibbo = .true.
      if(ickm.eq.2) then
         ckm_diag = .true.
      elseif(ickm.eq.1) then
         ckm_cabibbo = .true.
      endif

      ! determine number of light flavours
      st_nlight = 0
      do i=1,6
        if (physpar_pdgmasses(i) == 0) st_nlight=st_nlight+1
      end do

c     set electroweak and strong couplings os the Born amplitude (i.e. the powers of g and g_s)
      res_powew=1
      res_powst=4
      st_bornorder = res_powst

c     set the bornzerodamp flag to true by default (DECIDE IF YOU WANT THIS FOR THIS PROCESS)
      flg_bornzerodamp = .true.
      flg_withdamp     = .true.
      if (powheginput("#withdamp").eq.0) then
         flg_bornzerodamp = .false.
         flg_withdamp     = .false.
      end if

c     init couplings and flavour structures
      call init_couplings      
      call init_processes_born
      call init_processes_real

c$$$      if(powheginput("#nores") /= 1) then
c$$$         call build_resonance_histories
c$$$      endif

      write(*,*) ' ***********   FINAL POWHEG    ***************'
      write(*,*) ' ***********     BORN          ***************'
      do i=1,flst_nborn
         write(*,'(a,100i4)')'                  ',int(1:flst_bornlength(i))
         write(*,'(a,i3,a,100i4)')'flst_born(',i,')   =',flst_born(1:flst_bornlength(i),i)
         write(*,'(a,i3,a,100i4)')'flst_bornres(',i,')=',flst_bornres(1:flst_bornlength(i),i)
         write(*,*)
      enddo
      write(*,*) 'max flst_bornlength: ',maxval(flst_bornlength(1:flst_nborn))



c$$$      write(*,*) ' ***********     REAL          ***************'
c$$$      do i=1,flst_nreal
c$$$         write(*,'(a,100i4)')'                  ',int(1:flst_reallength(i))
c$$$         write(*,'(a,i3,a,100i4)')'flst_real(',i,')   =',flst_real(1:flst_reallength(i),i)
c$$$         write(*,'(a,i3,a,100i4)')'flst_realres(',i,')=',flst_realres(1:flst_reallength(i),i)
c$$$         write(*,*)
c$$$      enddo
c$$$      write(*,*) 'max flst_reallength: ',maxval(flst_reallength(1:flst_nreal))

      call buildresgroups(flst_nborn,nlegborn,flst_bornlength,
     1     flst_born,flst_bornres,flst_bornresgroup,flst_nbornresgroup)


c$$$      call buildresgroups(flst_nreal,nlegreal,flst_reallength,
c$$$     1     flst_real,flst_realres,flst_realresgroup,flst_nrealresgroup)

      write(*,*)
      write(*,*) '*********   SUMMARY  *********'
      write(*,*) 'set nlegborn to: ',maxval(flst_bornlength(1:flst_nborn))
c      write(*,*) 'set nlegreal to: ',maxval(flst_reallength(1:flst_nreal))

c      nmaxres_real = maxval(flst_realres(1:flst_reallength(flst_nreal),1:flst_nreal)) - 2
      nmaxres_born = maxval(flst_bornres(1:flst_bornlength(flst_nborn),1:flst_nborn)) - 2
      write(*,*) 'max number of resonances: ',max(nmaxres_real,nmaxres_born)

c     add (-1) for overall azimuthal rotation of the event around the beam axis
      dim_integ = (flst_numfinal+1)*3 - 4 + 2 + max(nmaxres_real,nmaxres_born)
      write(*,*) 'set ndiminteg to: ',dim_integ


      write(*,*) 'flst_nbornresgroup ',flst_nbornresgroup
c      write(*,*) 'flst_nrealresgroup ',flst_nrealresgroup

      write(*,*) '*********   END SUMMARY  *********'
      write(*,*)


cccccccccccccccccccccccccOpenLoops Initcccccccccccccccccccccccccccccccccc

! increase phase-space tolerance
!      call set_parameter("psp_tolerance", 0.0001)

! Coupling order: order_ew -> NLO QCD
      call set_parameter("order_ew", res_powew)

! make sure complex mass scheme is switched on
      call set_parameter("use_cms",1)

! select EW input scheme: MZ, MW, alpha (ew_scheme=2, default) VS. MZ, MW, Gmu (ew_scheme=1)
      if (powheginput('#ewscheme')>0) then
        call set_parameter("ew_scheme", powheginput('#ewscheme'))
      end if

! set number of active flavours in aS renormalization:
! if minnf_alphasrun is set to a value larger then the number of massless
! quark flavours, also the corresponding heavy quarks are assumed to contribute
! to the running of the strong coupling (above the respective thresholds).
! see: http://openloops.hepforge.org/parameters.html
      call set_parameter("minnf_alphasrun", st_nlight)

! write stability log files
      if (powheginput('#openloops-stability')>0) then
        call set_parameter("stability_log", 2)
      end if

!     bottom Yukawa
      call set_parameter("freeyuk_on",1)
      call set_parameter("yuk(5)",yukmass)
      call set_parameter("LambdaY(5)",yukmuren)
      
! Initialize OpenLooos
      call openloops_init
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


      end




      subroutine init_processes_born
        implicit none
        include "nlegborn.h"
        include "pwhg_flst.h"
        integer icounter
c     set the number of final-state paricles at the Born-level WITHOUT any resonance
        flst_bornlength = nlegbornexternal
        flst_numfinal=nlegbornexternal-2

        flst_nborn= 0 ! number of born flavour structures

!     put born flavour structures here:
        do icounter = 1,4
           flst_nborn = flst_nborn+1
           flst_born(   1,   flst_nborn)=   -icounter
           flst_born(   2,   flst_nborn)=    icounter
           flst_born(   3,   flst_nborn)=          25
           flst_born(   4,   flst_nborn)=           5
           flst_born(   5,   flst_nborn)=          -5
           flst_born(   6,   flst_nborn)=           5
           flst_born(   7,   flst_nborn)=          -5
           flst_nborn = flst_nborn+1
           flst_born(   1,   flst_nborn)=    icounter
           flst_born(   2,   flst_nborn)=   -icounter
           flst_born(   3,   flst_nborn)=          25
           flst_born(   4,   flst_nborn)=           5
           flst_born(   5,   flst_nborn)=          -5
           flst_born(   6,   flst_nborn)=           5
           flst_born(   7,   flst_nborn)=          -5
        enddo

        flst_nborn = flst_nborn+1
        flst_born(   1,   flst_nborn)=           0
        flst_born(   2,   flst_nborn)=           0
        flst_born(   3,   flst_nborn)=          25
        flst_born(   4,   flst_nborn)=           5
        flst_born(   5,   flst_nborn)=          -5
        flst_born(   6,   flst_nborn)=           5
        flst_born(   7,   flst_nborn)=          -5

        
        return
        
      end



      subroutine init_processes_real
        implicit none
        include "nlegborn.h"
        include "pwhg_flst.h"
        flst_reallength =  nlegrealexternal

        flst_nreal=  1 ! number of real flavour structures

! put real flavour structures here:
        flst_real(   1,   1)=          -1
        flst_real(   2,   1)=           1
        flst_real(   3,   1)=          25
        flst_real(   4,   1)=           5
        flst_real(   5,   1)=          -5
        flst_real(   6,   1)=           5
        flst_real(   7,   1)=          -5
        flst_real(   8,   1)=           0
        
        return
      end

      subroutine inibeta(nf,nloopin,beta0,beta1,beta2,beta3)
C..
c..   initialize beta function
C..
      implicit real*8 (a-h,o-z)
      real*8 nf
!      data z3/1.2020569031595942853997/
      real*8 beta0,beta1,beta2,beta3

      beta0 = (33 - 2*nf)/12.d0
      beta1 = (102 - (38*nf)/3.d0)/16.d0
      beta2 = (2857/2.d0 - (5033*nf)/18.d0 + (325*nf**2)/54.d0)/64.d0
      beta3 = (149753/6.d0 + (1093*nf**3)/729.d0 + 3564*z3 + nf**2
     &     *(50065/162.d0 + (6472*z3)/81.d0) - nf*(1078361/162.d0 +
     &     (6508*z3)/27.d0))/256.d0
      
      nloop=nloopin

      if (nloop.gt.4) then
         write(6,*) '-> <subroutine inibeta>:'
         write(6,*)
     &        ' - 5-loop beta function unknown. Using 4-loop instead.'
         write(6,*) '<- <subroutine inibeta>'
         nloop=4
      endif
      if (nloop.lt.4) then
         beta3 = 0d0
         if (nloop.lt.3) then
            beta2 = 0d0
            if (nloop.lt.2) then
               beta1 = 0d0
               if (nloop.lt.1) then
                  beta0=0d0
               endif
            endif
         endif
      endif
      end

C-}}}
C-{{{ subroutine inigamma:

      subroutine inigamma(nfin,nloopin,gamma0,gamma1,gamma2,gamma3)
C
C     initialize gamma function
C
      implicit real*8 (a-h,o-z)
      real*8 nf,nfin
      data z3/1.2020569031595942853997/,
     &     z5/1.0369277551433699263/,
     &     pi/3.1415926535897932381/
      real*8 gamma0,gamma1,gamma2,gamma3

      nf = nfin

      gamma0 = 1.d0
      gamma1 = (67.33333333333333d0 - (20*nf)/9.d0)/16.d0
      gamma2 = (1249.d0 - (140*nf**2)/81.d0 + 2*nf*(-20.59259259259259d0
     &     - 48*z3) +(8*nf*(-46 + 48*z3))/9.d0)/64.d0
      gamma3 = (28413.91975308642d0 + (135680*z3)/27.d0 + nf**3*(-1
     &     .3662551440329218d0 + (64*z3)/27.d0) + nf**2*(21
     &     .57201646090535d0 - (16*Pi**4)/27.d0 + (800*z3)/9.d0) - 8800
     &     *z5 + nf*(-3397.1481481481483d0 + (88*Pi**4)/9.d0 - (34192
     &     *z3)/9.d0 + (18400*z5)/9.d0))/256.d0

      nloop=nloopin

      if (nloop.gt.4) then
         write(6,*) '-> <subroutine inigamma>:'
         write(6,*)
     &        ' - 5-loop gamma function unknown. Using 4-loop instead.'
         write(6,*) '<- <subroutine inigamma>'
         nloop=4
      endif
      if (nloop.lt.4) then
         gamma3 = 0d0
         if (nloop.lt.3) then
            gamma2 = 0d0
            if (nloop.lt.2) then
               gamma1 = 0d0
               if (nloop.lt.1) then
                  gamma0 = 0d0
               endif
            endif
         endif
      endif
      end

C-}}}
C-{{{ routines for running of alphas:

C-{{{ subroutine odeint:

      SUBROUTINE odeint(ystart,nvar,x1,x2,eps,h1,hmin,nok,nbad,derivs,
     *rkqs)
c..(C) Copr. 1986-92 Numerical Recipes Software 5,".
c..   transscribed to real*8 by R. Harlander, Feb.2002
      implicit real*8 (a-z)
      INTEGER nbad,nok,nvar,KMAXX,MAXSTP,NMAX
      REAL*8 eps,h1,hmin,x1,x2,ystart(nvar),TINY
      EXTERNAL derivs,rkqs
      PARAMETER (MAXSTP=10000,NMAX=50,KMAXX=200,TINY=1.e-30)
      INTEGER i,kmax,kount,nstp
      REAL*8 dxsav,h,hdid,hnext,x,xsav,dydx(NMAX),xp(KMAXX),y(NMAX),
     *yp(NMAX,KMAXX),yscal(NMAX)
      COMMON /path/ kmax,kount,dxsav,xp,yp
      x=x1
      h=sign(h1,x2-x1)
      nok=0
      nbad=0
      kount=0
      do 11 i=1,nvar
        y(i)=ystart(i)
11    continue
      if (kmax.gt.0) xsav=x-2.*dxsav
      do 16 nstp=1,MAXSTP
        call derivs(x,y,dydx)
        do 12 i=1,nvar
          yscal(i)=dabs(y(i))+dabs(h*dydx(i))+TINY
12      continue
        if(kmax.gt.0)then
          if(dabs(x-xsav).gt.dabs(dxsav)) then
            if(kount.lt.kmax-1)then
              kount=kount+1
              xp(kount)=x
              do 13 i=1,nvar
                yp(i,kount)=y(i)
13            continue
              xsav=x
            endif
          endif
        endif
        if((x+h-x2)*(x+h-x1).gt.0.) h=x2-x
        call rkqs(y,dydx,nvar,x,h,eps,yscal,hdid,hnext,derivs)
        if(hdid.eq.h)then
          nok=nok+1
        else
          nbad=nbad+1
        endif
        if((x-x2)*(x2-x1).ge.0.)then
          do 14 i=1,nvar
            ystart(i)=y(i)
14        continue
          if(kmax.ne.0)then
            kount=kount+1
            xp(kount)=x
            do 15 i=1,nvar
              yp(i,kount)=y(i)
15          continue
          endif
          return
        endif
        if(dabs(hnext).lt.hmin) write(6,*)
     *       'stepsize smaller than minimum in odeint'
        h=hnext
16    continue
      write(6,*) 'too many steps in odeint'
c      stop
      return
      END

C-}}}
C-{{{ subroutine rkck:

      SUBROUTINE rkck(y,dydx,n,x,h,yout,yerr,derivs)
c..(C) Copr. 1986-92 Numerical Recipes Software 5,".
c..   transscribed to real*8 by R. Harlander, Feb.2002
      implicit real*8 (a-z)
      INTEGER n,NMAX
      REAL*8 h,x,dydx(n),y(n),yerr(n),yout(n)
      EXTERNAL derivs
      PARAMETER (NMAX=50)
CU    USES derivs
      INTEGER i
      REAL*8 ak2(NMAX),ak3(NMAX),ak4(NMAX),ak5(NMAX),ak6(NMAX),
     *ytemp(NMAX),A2,A3,A4,A5,A6,B21,B31,B32,B41,B42,B43,B51,B52,B53,
     *B54,B61,B62,B63,B64,B65,C1,C3,C4,C6,DC1,DC3,DC4,DC5,DC6
      PARAMETER (A2=.2,A3=.3,A4=.6,A5=1.,A6=.875,B21=.2,B31=3./40.,
     *B32=9./40.,B41=.3,B42=-.9,B43=1.2,B51=-11./54.,B52=2.5,
     *B53=-70./27.,B54=35./27.,B61=1631./55296.,B62=175./512.,
     *B63=575./13824.,B64=44275./110592.,B65=253./4096.,C1=37./378.,
     *C3=250./621.,C4=125./594.,C6=512./1771.,DC1=C1-2825./27648.,
     *DC3=C3-18575./48384.,DC4=C4-13525./55296.,DC5=-277./14336.,
     *DC6=C6-.25)
      do 11 i=1,n
        ytemp(i)=y(i)+B21*h*dydx(i)
11    continue
      call derivs(x+A2*h,ytemp,ak2)
      do 12 i=1,n
        ytemp(i)=y(i)+h*(B31*dydx(i)+B32*ak2(i))
12    continue
      call derivs(x+A3*h,ytemp,ak3)
      do 13 i=1,n
        ytemp(i)=y(i)+h*(B41*dydx(i)+B42*ak2(i)+B43*ak3(i))
13    continue
      call derivs(x+A4*h,ytemp,ak4)
      do 14 i=1,n
        ytemp(i)=y(i)+h*(B51*dydx(i)+B52*ak2(i)+B53*ak3(i)+B54*ak4(i))
14    continue
      call derivs(x+A5*h,ytemp,ak5)
      do 15 i=1,n
        ytemp(i)=y(i)+h*(B61*dydx(i)+B62*ak2(i)+B63*ak3(i)+B64*ak4(i)+
     *B65*ak5(i))
15    continue
      call derivs(x+A6*h,ytemp,ak6)
      do 16 i=1,n
        yout(i)=y(i)+h*(C1*dydx(i)+C3*ak3(i)+C4*ak4(i)+C6*ak6(i))
16    continue
      do 17 i=1,n
        yerr(i)=h*(DC1*dydx(i)+DC3*ak3(i)+DC4*ak4(i)+DC5*ak5(i)+DC6*
     *ak6(i))
17    continue
      return
      END

C-}}}
C-{{{ subroutine rkqs:

      SUBROUTINE rkqs(y,dydx,n,x,htry,eps,yscal,hdid,hnext,derivs)
c..(C) Copr. 1986-92 Numerical Recipes Software 5,".
c..   transscribed to real*8 by R. Harlander, Feb.2002
      implicit real*8 (a-z)
      INTEGER n,NMAX
      REAL*8 eps,hdid,hnext,htry,x,dydx(n),y(n),yscal(n)
      EXTERNAL derivs
      PARAMETER (NMAX=50)
CU    USES derivs,rkck
      INTEGER i
      REAL*8 errmax,h,htemp,xnew,yerr(NMAX),ytemp(NMAX),SAFETY,PGROW,
     *PSHRNK,ERRCON
      PARAMETER (SAFETY=0.9,PGROW=-.2,PSHRNK=-.25,ERRCON=1.89d-4)
      h=htry
1     call rkck(y,dydx,n,x,h,ytemp,yerr,derivs)
      errmax=0.d0
      do 11 i=1,n
        errmax=max(errmax,dabs(yerr(i)/yscal(i)))
11    continue
      errmax=errmax/eps
      if(errmax.gt.1.)then
        htemp=SAFETY*h*(errmax**PSHRNK)
        h=sign(max(dabs(htemp),0.1*dabs(h)),h)
        xnew=x+h
        if(xnew.eq.x) write(6,*) 'stepsize underflow in rkqs'
        goto 1
      else
        if(errmax.gt.ERRCON)then
          hnext=SAFETY*h*(errmax**PGROW)
        else
          hnext=5.*h
        endif
        hdid=h
        x=x+h
        do 12 i=1,n
          y(i)=ytemp(i)
12      continue
        return
      endif
      END

C-}}}
C-{{{ subroutine runalpha:

      subroutine runalpha(api0,mu0,mu,nf,nloop,verb,apiout)
C..
c..   NEEDS:  rkck.f rkqs.f odeint.f  (from Numerical Recipes)
c..   
c..   Note:  api = {\alpha_s \over \pi}
C..
c..   purpose : computes the value of api(mu) from api(mu0)
c..   method  : solving RG-equation by adaptive Runge-Kutta method
c..   uses    : odeint.for  from Numerical Recipes
C..
c..   api0  :  api(mu0)
c..   nf    :  number of flavors
c..   nloop :  number of loops
c..   verb  :  0=quiet,  1=verbose
c..   apiout:  api(mu)    
C..
      implicit real*8 (a-h,o-z)
      INTEGER KMAXX,NMAX,NVAR
      PARAMETER (KMAXX=200,NMAX=50,NVAR=1)
      INTEGER kmax,kount,nbad,nok,nrhs,verb
      REAL*8 dxsav,eps,h1,hmin,x,y,apif(NVAR),api0,apiout,pi
      real*8 mu,mu0,l0,lf,nf
c..   /path/  is for odeint.for:
      COMMON /path/ kmax,kount,dxsav,x(KMAXX),y(NMAX,KMAXX)
      common /bfunc/ beta0,beta1,beta2,beta3
      COMMON nrhs
      data pi/3.14159265358979323846264338328d0/
      EXTERNAL rhs,rkqs

      if (nloop.eq.0) then
         apiout = api0
         return
      endif

      nrhs=0

c..   integration bounds (note that log(mu^2) is the integration variable)
      l0 = 0.d0
      lf = 2.*dlog(mu/mu0)
      apif(1)=api0

c..   see documentation for odeint.for:
      eps=1.0d-8
      h1=dabs(lf-l0)/10.d0
      hmin=0.0d0
      kmax=100
      dxsav=dabs(lf-l0)/20.d0

c..   initialize beta-function (common block /bfunc/):
      call inibeta(nf,nloop,beta0,beta1,beta2,beta3)

c..   check if input values are reasonable
      dlam = mu0*dexp(-1.d0/(2.d0*beta0*api0))
      if (mu.le.dlam) then
         write(6,2001) dlam,mu,mu0,api0*pi
      endif

c..   integrate RG-equation:

      call odeint(apif,NVAR,l0,lf,eps,h1,hmin,nok,nbad,rhs,rkqs)

      if (verb.eq.1) then
         write(6,'(/1x,a,t30,i3)') 'Successful steps:',nok
         write(6,'(1x,a,t30,i3)') 'Bad steps:',nbad
         write(6,'(1x,a,t30,i3)') 'Function evaluations:',nrhs
         write(6,'(1x,a,t30,i3)') 'Stored intermediate values:',kount
      endif

c..   api(mu):
      apiout = apif(1)

 2001 format(' -> <subroutine runalpha>',/,
     &     ' - WARNING: mu-value too low.',/,
     &     ' -     Should be significantly larger than  ',1f8.3,'.',/,
     &     ' -             mu = ',1f8.3,' GeV',/,
     &     ' -            mu0 = ',1f8.3,' GeV',/,
     &     ' -        api0*pi = ',1f8.3,/,
     &     ' -     Integration might break down.',/,
     &     '<- <subroutine runalpha>'
     &     )

      END

C-}}}
C-{{{ subroutine rhs:

      subroutine rhs(logmumu0,api,ainteg)
C..
c..   RG-equation:   (d api)/(d log(mu^2)) = api*beta(api)
C..
      implicit real*8 (a-h,o-z)
      integer nrhs
      real*8 api(*),ainteg(*),logmumu0
      common /bfunc/ beta0,beta1,beta2,beta3
      COMMON nrhs
      nrhs=nrhs+1
      ainteg(1) = api(1)*(- beta0*api(1) - beta1*api(1)**2 - beta2
     &     *api(1)**3 - beta3*api(1)**4)
      end

C-}}}


cccccccccccccccRUNNING OF YUKAWA
      subroutine runningYuk(muR,massout)      
      implicit none
      include "nlegborn.h"
      include "pwhg_flst.h"
      include "pwhg_st.h"
      include 'pwhg_ckm.h'
      include 'pwhg_physpar.h'
      include 'pwhg_res.h'
      include 'pwhg_flg.h'
      include 'pwhg_math.h'
      include 'pwhg_pdf.h'
      include 'pwhg_rad.h'
      include 'pwhg_kn.h'
      real * 8 powheginput
      double precision :: muR
      double precision :: massout
      double precision alphamb, alphamR, mbmb, alphacen
      real *8 alphasfrompdf, alphaspdf
      external alphasfrompdf, alphaspdf
      double precision masscheck
      integer nloop, runif
      real *8 gamma0,gamma1,gamma2,gamma3
      real *8 beta0, beta1, beta2, beta3
      real *8 bb1, bb2, bb3, cc0,cc1,cc2,cc3
      real *8 cfunc1, cfunc2, cfunc3, cfunc4, cfuncmu0, cfuncmuf

!      print*, ''
!      print*, '+++**** YB running routine ****+++'
      runif=powheginput("YBrun_mode")
      if(runif.eq.0) then
         mbmb=4.18d0
         nloop=powheginput("YBrun_nloop")

!         print*, 'YBmode: running mode with nloop=', nloop
         
         
!         alphamR=alphasfrompdf(muR)
         alphacen=alphasfrompdf(muR/st_renfact)
         if(powheginput("YBrun_alpharun").eq.0) then

              call runalpha((0.118d0)/pi,91.1876d0,mbmb,5.0d0,nloop,0,alphamb)


         alphamb=alphamb*pi !runalpha returns api(mb) while we want alpha without pi factors
!              print*,'...running alphas from muR to 4.18 GeV     ',alphamb
              !CB(29Oct24) apply the decoupling at the pole mass
              !See PDG alphas eq.(9.4)
              alphamb=alphamb*(1d0+alphamb*alphamb*11d0/72d0/pi/pi)

c              print*,'...running alphas from mz to 4.18 GeV (via nf=5 with decoupling)     ',alphamb
              
           else
              alphamb=alphasfrompdf(mbmb)
!              print*,'...use alphas(4.18GeV) from PDFs    ',alphamb
         endif
         
         if (nloop.eq.0) then
            massout = mbmb
         endif
         call inigamma(4.0d0,nloop,gamma0,gamma1,gamma2,gamma3)
         call inibeta(4.0d0,nloop,beta0,beta1,beta2,beta3)
         bb1 = beta1/beta0
         bb2 = beta2/beta0
         bb3 = beta3/beta0
         cc0 = gamma0/beta0
         cc1 = gamma1/beta0
         cc2 = gamma2/beta0
         cc3 = gamma3/beta0
         cfunc1 = 1.d0
         cfunc2 = cc1 - bb1*cc0
         cfunc3 = 1/2.d0*((cc1-bb1*cc0)**2 + cc2 - bb1*cc1 + bb1**2*cc0 -
     &     bb2*cc0)
         cfunc4 = (1/6.d0*(cc1 - bb1*cc0)**3 + 1/2.d0*(cc1 - bb1*cc0)*(cc2 - bb1
     &     *cc1 + bb1**2*cc0 - bb2*cc0) + 1/3.d0*(cc3 - bb1*cc2 + bb1**2
     &     *cc1 - bb2*cc1 - bb1**3*cc0 + 2.0d0*bb1*bb2*cc0 - bb3*cc0))
         if (nloop.lt.4) then
            cfunc4 = 0.d0
            if (nloop.lt.3) then
               cfunc3 = 0.d0
               if (nloop.lt.2) then
                  cfunc2 = 0.d0
                  if (nloop.lt.1) then
                     cfunc1 = 0.d0
                  endif
               endif
             endif
         endif
         cfuncmu0 = cfunc1 + cfunc2*alphamb/pi +
     &   cfunc3*(alphamb/pi)**2 + cfunc4*(alphamb/pi)**3
         cfuncmuf = cfunc1 + cfunc2*alphacen/pi +
     &   cfunc3*(alphacen/pi)**2 + cfunc4*(alphacen/pi)**3
         massout = mbmb*(alphacen/alphamb)**cc0*cfuncmuf/cfuncmu0
!         print*,'YB mass at muR1 =', massout
         if(st_renfact.ne.1d0) then
         ! SCALE VARIATION USING 2-LOOP
         alphacen=alphasfrompdf(muR/st_renfact)
         call runalpha(alphacen/pi,muR/st_renfact,muR,4.0d0,2,0,alphamR)
         alphamR= alphamR*pi
         call inigamma(4.0d0,2,gamma0,gamma1,gamma2,gamma3)
         call inibeta(4.0d0,2,beta0,beta1,beta2,beta3)
         bb1 = beta1/beta0
         bb2 = beta2/beta0
         cc0 = gamma0/beta0
         cc1 = gamma1/beta0
         cc2 = gamma2/beta0
         cfunc1 = 1.d0
         cfunc2 = cc1 - bb1*cc0
         cfuncmu0 = cfunc1 + cfunc2*alphacen/pi 
         cfuncmuf = cfunc1 + cfunc2*alphamR/pi 
         massout = massout*(alphamR/alphacen)**cc0*cfuncmuf/cfuncmu0
!         print*,'YB mass at muR2 =', massout
         endif
      else
         massout=powheginput("YBrun_mbfix")
         print*,'YB mass at muR is fixed to', massout, st_renfact
      endif
         !print*,'YB mass at muR is fixed to', massout, st_renfact
!      print*,'...YB mass provided to Openloops'
!      print*, '+++****END YB routine****+++'
!      print*, ''
      
      end

