! Hill48 with Ludwik hardening, associated flow and isotropic hardening, as an Abaqus UMAT
! for solids (ntens = 6). The plane stress limit is `HillPlasticity` of the Rust code, with
! the same coefficients, angle and plastic strain.
!
! props: E, nu, Y0, K, n, s22, s33, s12, s13, s23, angle
!   Y = Y0 + K p^n is the flow curve along the rolling direction. The others are yield
!   stresses: s12, s13 and s23 in shear. Isotropic: s22 = s33 = Y0, shears Y0 / sqrt(3).
!   angle: degrees from x to the rolling direction, positive towards y. The thickness is z.
! statev(1): equivalent plastic strain p, by plastic work: s : dep = Y dp.
!
! In material axes
!   q^2 = F (s22-s33)^2 + G (s33-s11)^2 + H (s11-s22)^2
!         + 2 L s23^2 + 2 M s13^2 + 2 N s12^2 = Y^2
! CalculiX gives ln U and Cauchy stress in the frame which turns with the material, so a
! constant angle is enough. Another program must do the same (Abaqus: *ORIENTATION).
      subroutine umat(stress,statev,ddsdde,sse,spd,scd,
     &  rpl,ddsddt,drplde,drpldt,
     &  stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname,
     &  ndi,nshr,ntens,nstatv,props,nprops,coords,drot,pnewdt,
     &  celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,kstep,kinc)
      implicit none
      character*80 cmname
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,layer,kspt,
     &  kstep(*),kinc,i,j,iter
      real*8 stress(ntens),statev(nstatv),
     &  ddsdde(ntens,ntens),ddsddt(ntens),drplde(ntens),
     &  stran(ntens),dstran(ntens),time(2),celent,
     &  props(nprops),coords(3),drot(3,3),dfgrd0(3,3),dfgrd1(3,3),
     &  sse,spd,scd,rpl,drpldt,dtime,temp,dtemp,predef,dpred,
     &  pnewdt
      real*8 g,lame,y0,k,n,ff,gg,hh,angle,p0,p,q,y,slope
      real*8 a(6,6),t(6,6),d(6,6),xi(6,6),hm(6,6),trial(6),sig(6),
     &  flow(6),hn(6),l,low,high,excess,rate,beta,qrate
      logical, save :: greeted=.false.

      if(nprops.ne.11) then
         write(*,*) '*ERROR in umat_hill: 11 constants needed'
         call exit(201)
      endif
! `solve` in fe.py looks for this line: a CalculiX without the UMAT runs something else.
      if(.not.greeted) then
!$omp critical (vfm_greeting)
         if(.not.greeted) write(*,*) 'vfm umat_hill'
         greeted=.true.
!$omp end critical (vfm_greeting)
      endif

      g=props(1)/(2.d0*(1.d0+props(2)))
      lame=2.d0*g*props(2)/(1.d0-2.d0*props(2))
      y0=props(3)
      k=props(4)
      n=props(5)
! G + H = 1, F + H = (Y0/s22)^2, F + G = (Y0/s33)^2.
      hh=0.5d0*(1.d0+(y0/props(6))**2-(y0/props(7))**2)
      gg=1.d0-hh
      ff=(y0/props(6))**2-hh
! Half the second derivative of q^2: q^2 = s a s, and a s is the direction of the plastic
! strain with engineering shear.
      a=0.d0
      a(1,1)=gg+hh
      a(2,2)=ff+hh
      a(3,3)=ff+gg
      a(1,2)=-hh
      a(1,3)=-gg
      a(2,3)=-ff
      a(2,1)=a(1,2)
      a(3,1)=a(1,3)
      a(3,2)=a(2,3)
      do i=1,3
         a(i+3,i+3)=(y0/props(i+7))**2
      enddo

! Stress in material axes is t times stress. The work of strain with engineering shear is
! the same in both, so strain there is t^-T times strain, and the stiffness turns back as
! t^-1 d t^-T.
      angle=props(11)*acos(-1.d0)/180.d0
      call turn(cos(angle),sin(angle),t)
      trial=matmul(t,stress)
      call turn(cos(angle),-sin(angle),t)
! From here t = t^-1.
      d=0.d0
      do i=1,3
         do j=1,3
            d(i,j)=lame
         enddo
         d(i,i)=lame+2.d0*g
         d(i+3,i+3)=g
      enddo
      trial=trial+matmul(d,matmul(transpose(t),dstran))

      p0=statev(1)
      sig=trial
      q=sqrt(max(0.d0,dot_product(sig,matmul(a,sig))))
      call ludwik(y0,k,n,p0,y,slope)
      if(q.le.y) then
         ddsdde=d
         stress=matmul(t,sig)
         call turnback(t,ddsdde)
         return
      endif

! Backward Euler: (1 + l d a) sig = trial, p = p0 + l q, q = Y(p), for l > 0. q falls and p
! grows with l, so the root is unique. Newton within a bracket, halved in orders of
! magnitude: at first yield the slope of the law is infinite and the root may be tiny.
      l=0.d0
      low=0.d0
      high=-1.d0
      do iter=1,300
         call inverse(l,g,a,xi)
         sig=matmul(xi,trial)
         flow=matmul(a,sig)
         q=sqrt(dot_product(sig,flow))
         p=p0+l*q
         call ludwik(y0,k,n,p,y,slope)
         excess=q-y
         if(abs(excess).le.1.d-11*y) exit
         if(excess.gt.0.d0) then
            low=l
         else
            high=l
         endif
         if(high.gt.0.d0.and.high-low.le.1.d-15*high) exit
         hn=matmul(xi,matmul(d,flow))
         qrate=-dot_product(flow,hn)/q
         rate=qrate-slope*(q+l*qrate)
         l=l-excess/rate
         if(.not.(l.gt.low.and.(high.lt.0.d0.or.l.lt.high))) then
            if(high.lt.0.d0) then
               l=2.d0*low+1.d0/props(1)
            elseif(low.eq.0.d0) then
               l=1.d-3*high
            else
               l=sqrt(low*high)
            endif
         endif
      enddo
      if(iter.gt.300) then
! Asks for a smaller increment.
         pnewdt=0.25d0
      endif
      statev(1)=p

! Consistent tangent, symmetric. hm = (1 + l d a)^-1 d.
      hm=matmul(xi,d)
      hn=matmul(hm,flow)
      beta=slope*q*q/(1.d0-slope*l)
      do i=1,6
         do j=1,6
            ddsdde(i,j)=hm(i,j)-hn(i)*hn(j)/
     &           (dot_product(flow,hn)+beta)
         enddo
      enddo
      stress=matmul(t,sig)
      call turnback(t,ddsdde)

      contains

! Y and its slope. At p = 0 the slope is infinite for n < 1: it is that of a tiny strain.
      subroutine ludwik(y0,k,n,p,y,slope)
      real*8 y0,k,n,p,y,slope
      y=y0
      if(p.gt.0.d0) y=y0+k*p**n
      slope=k*n*max(p,1.d-30)**(n-1.d0)
      end subroutine

! Stress components (11, 22, 33, 12, 13, 23) in axes turned about z from x towards y.
      subroutine turn(c,s,t)
      real*8 c,s,t(6,6)
      t=0.d0
      t(1,1)=c*c
      t(1,2)=s*s
      t(1,4)=2.d0*s*c
      t(2,1)=s*s
      t(2,2)=c*c
      t(2,4)=-2.d0*s*c
      t(3,3)=1.d0
      t(4,1)=-s*c
      t(4,2)=s*c
      t(4,4)=c*c-s*s
      t(5,5)=c
      t(5,6)=s
      t(6,5)=-s
      t(6,6)=c
      end subroutine

      subroutine turnback(t,d)
      real*8 t(6,6),d(6,6)
      d=matmul(t,matmul(d,transpose(t)))
      end subroutine

! (1 + l d a)^-1. Rows of a for normal components add up to zero, so d a = 2 g a there.
      subroutine inverse(l,g,a,xi)
      real*8 l,g,a(6,6),xi(6,6),m(3,3),det
      integer i,j
      m=2.d0*g*l*a(1:3,1:3)
      do i=1,3
         m(i,i)=m(i,i)+1.d0
      enddo
      det=m(1,1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2))
     &   -m(1,2)*(m(2,1)*m(3,3)-m(2,3)*m(3,1))
     &   +m(1,3)*(m(2,1)*m(3,2)-m(2,2)*m(3,1))
      xi=0.d0
      do i=1,3
         do j=1,3
! Cofactors with cyclic indices; m is symmetric.
            xi(i,j)=(m(mod(i,3)+1,mod(j,3)+1)
     &              *m(mod(i+1,3)+1,mod(j+1,3)+1)
     &              -m(mod(i,3)+1,mod(j+1,3)+1)
     &              *m(mod(i+1,3)+1,mod(j,3)+1))/det
         enddo
         xi(i+3,i+3)=1.d0/(1.d0+l*g*a(i+3,i+3))
      enddo
      end subroutine
      end
