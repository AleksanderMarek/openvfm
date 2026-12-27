! Yld2000-2D whose shape changes with plastic work (differential work hardening), with
! Ludwik hardening and associated flow, as an Abaqus UMAT for solids (ntens = 6). As
! umat_yld2000.f, which it equals if the alphas are constant, but the alphas are functions
! of the equivalent plastic strain p.
!
! props: E, nu, Y0, K, n, a, s13, s23, angle, N,
!   then N values of p, 8 N alphas (alpha_1..alpha_8 at the first p, ...), and 8 N slopes
!   d alpha / d ln p in the same order.
!   Between the knots the alphas are cubic in ln p, and constant before the first and after
!   the last. The others are those of umat_yld2000.f: a is the exponent, s13 and s23 yield
!   stresses in shear through the thickness, isotropic Y0 / sqrt(3), angle from x to the
!   rolling direction in degrees. `EvolvingYld2000` in evolving.py writes them.
! statev(1): p. The criterion has degree one in stress and the flow is associated, so
!   s : dep = seq dp = Y dp, whatever the alphas do. Plastic work is therefore a function of
!   p alone, and alphas at equal p are alphas at equal plastic work.
!
! The criterion for solids and the frame are those of umat_yld2000.f:
!   seq^2 = f(t; alpha(p))^2 + (Y0/s13)^2 s13^2 + (Y0/s23)^2 s23^2 = Y(p)^2
!   t = (s11 - s33, s22 - s33, s12)
!
! Backward Euler: s + l d grad(seq^2/2) = trial with alphas and Y at the end, and
! l = (p - p0) / Y(p). The unknown of the outer iteration is dp = p - p0.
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
      real*8 g,lame,y0,k,n,ea,angle,p0,p,q,y,slope,third
      real*8 rot(6,6),d(6,6),hm(6,6),trial(6),sig(6),flow(6),hn(6)
      real*8 lin(3,3,2),c(3,3),ci(3,3),b(3,6),bd(3,6),t(3),tt(3),
     &  m(3),h(3,3),gi(3,3),mid(3,3),rate(3),thick(2),shear(2),
     &  l,low,high,excess,step,dp,qrate,alpha(8),rise(8),fa,ma(3),
     &  lrate,hv(6),v(6)
      logical ok
      integer knots
      logical, save :: greeted=.false.

      knots=nint(props(10))
      if(nprops.ne.10+17*knots.or.knots.lt.2) then
         write(*,*) '*ERROR in umat_evolving: 10+17N constants'
         call exit(201)
      endif
! `solve` in fe.py looks for this line: a CalculiX without the UMAT runs something else.
      if(.not.greeted) then
!$omp critical (vfm_greeting)
         if(.not.greeted) write(*,*) 'vfm umat_evolving'
         greeted=.true.
!$omp end critical (vfm_greeting)
      endif

      g=props(1)/(2.d0*(1.d0+props(2)))
      lame=2.d0*g*props(2)/(1.d0-2.d0*props(2))
      y0=props(3)
      k=props(4)
      n=props(5)
      ea=props(6)
      thick(1)=(y0/props(7))**2
      thick(2)=(y0/props(8))**2
      third=1.d0/3.d0
! Stress in material axes, as in umat_hill.f. From here rot turns back.
      angle=props(9)*acos(-1.d0)/180.d0
      call turn(cos(angle),sin(angle),rot)
      trial=matmul(rot,stress)
      call turn(cos(angle),-sin(angle),rot)
      d=0.d0
      do i=1,3
         do j=1,3
            d(i,j)=lame
         enddo
         d(i,i)=lame+2.d0*g
         d(i+3,i+3)=g
      enddo
      trial=trial+matmul(d,matmul(transpose(rot),dstran))

! t = b s, and c = b d b^T is the stiffness which t sees, ci its inverse.
      b=0.d0
      b(1,1)=1.d0
      b(1,3)=-1.d0
      b(2,2)=1.d0
      b(2,3)=-1.d0
      b(3,4)=1.d0
      bd=matmul(b,d)
      c=matmul(bd,transpose(b))
      ci=0.d0
      ci(1,1)=third/g
      ci(2,2)=third/g
      ci(1,2)=-0.5d0*third/g
      ci(2,1)=ci(1,2)
      ci(3,3)=1.d0/g

      p0=statev(1)
      call shape(p0,alpha,rise)
      call transform(alpha)
      tt=matmul(b,trial)
      q=sqrt(value(tt)**2+thick(1)*trial(5)**2+thick(2)*trial(6)**2)
      call ludwik(p0,y,slope)
      if(q.le.y) then
         ddsdde=d
         stress=matmul(rot,trial)
         call turnback(rot,ddsdde)
         return
      endif

! For a given dp the alphas, Y and l are known, and stress is the minimum of a convex
! function: `closest` finds t, and the two shears follow in closed form. seq - Y falls with
! dp as long as the material hardens: Newton within a bracket, halved in orders of
! magnitude, since at first yield the slope of the law is infinite and dp may be tiny.
      t=tt
      dp=(q-y)/(3.d0*g)
      low=0.d0
      high=-1.d0
      ok=.true.
      do iter=1,300
         p=p0+dp
         call ludwik(p,y,slope)
         call shape(p,alpha,rise)
         call transform(alpha)
         l=dp/y
         call closest(tt,l,t,m,h,gi,ok)
         if(.not.ok) exit
         do i=1,2
            shear(i)=trial(4+i)/(1.d0+l*g*thick(i))
         enddo
         q=value(t)
         call along(t,alpha,rise,fa,ma)
! d(f)/dp at constant t is fa; seq^2 = f^2 + shears.
         fa=fa*q
         q=sqrt(q*q+thick(1)*shear(1)**2+thick(2)*shear(2)**2)
         fa=fa/q
         excess=q-y
         if(abs(excess).le.1.d-11*y) exit
         if(excess.gt.0.d0) then
            low=dp
         else
            high=dp
         endif
         if(high.gt.0.d0.and.high-low.le.1.d-15*high) exit
         lrate=(1.d0-l*slope)/y
         rate=-matmul(gi,m*lrate+l*ma)
         qrate=dot_product(m,rate)
         do i=1,2
            qrate=qrate-lrate*g*(thick(i)*shear(i))**2
     &           /(1.d0+l*g*thick(i))
         enddo
         step=qrate/q+fa-slope
         if(step.lt.0.d0) dp=dp-excess/step
         if(.not.(step.lt.0.d0.and.dp.gt.low
     &        .and.(high.lt.0.d0.or.dp.lt.high))) then
            if(high.lt.0.d0) then
               dp=2.d0*low+1.d-12
            elseif(low.eq.0.d0) then
               dp=1.d-3*high
            else
               dp=sqrt(low*high)
            endif
         endif
      enddo
      if(.not.ok.or.iter.gt.300) then
! Asks for a smaller increment.
         pnewdt=0.25d0
         ddsdde=d
         call turnback(rot,ddsdde)
         return
      endif
      statev(1)=p

! Gradient of seq^2 / 2 with respect to all six components.
      flow=matmul(m,b)
      do i=1,2
         flow(4+i)=thick(i)*shear(i)
      enddo
      sig=trial-l*matmul(d,flow)

! Consistent tangent. hm = (d^-1 + l A)^-1, A the second derivatives of
! seq^2 / 2, which act through b only: hm = d - (b d)^T ci (c - gi) ci (b d).
! With v = d(l grad)/dp at constant stress, ds = hm (de - v dp), and seq = Y gives dp. If
! the alphas change, v is not parallel to grad and the tangent is not symmetric. CalculiX
! takes its symmetric part.
      mid=matmul(ci,matmul(c-gi,ci))
      hm=d-matmul(transpose(bd),matmul(mid,bd))
      do i=1,2
         hm(4+i,4+i)=g/(1.d0+l*g*thick(i))
      enddo
      hn=matmul(hm,flow)
      v=(1.d0-l*slope)/y*flow+l*matmul(ma,b)
      hv=matmul(hm,v)
      do i=1,6
         do j=1,6
            ddsdde(i,j)=hm(i,j)-hv(i)*hn(j)/
     &           (dot_product(flow,hv)+q*(slope-fa))
         enddo
      enddo
      stress=matmul(rot,sig)
      call turnback(rot,ddsdde)

      contains

! The alphas at p, and their slopes by p.
      subroutine shape(p,alpha,rise)
      real*8 p,alpha(8),rise(8),x,u,w,left,right
      integer at,i,j
      rise=0.d0
      if(p.le.props(11)) then
         alpha=props(11+knots:18+knots)
         return
      elseif(p.ge.props(10+knots)) then
         alpha=props(3+9*knots:10+9*knots)
         return
      endif
      at=1
      do while(p.gt.props(11+at))
         at=at+1
      enddo
      x=log(props(11+at)/props(10+at))
      u=log(p/props(10+at))/x
      w=1.d0-u
      do i=1,8
         j=10+knots+8*(at-1)+i
         left=x*props(8*knots+j)
         right=x*props(8*knots+j+8)
         alpha(i)=w*w*(1.d0+2.d0*u)*props(j)
     &        +u*u*(1.d0+2.d0*w)*props(j+8)+u*w*(w*left-u*right)
         rise(i)=(6.d0*u*w*(props(j+8)-props(j))
     &        +w*(w-2.d0*u)*left+u*(u-2.d0*w)*right)/(x*p)
      enddo
      end subroutine

! L' and L'', by component of X.
      subroutine transform(alpha)
      real*8 alpha(8)
      lin=0.d0
      lin(1,1,1)=2.d0*third*alpha(1)
      lin(1,2,1)=-third*alpha(1)
      lin(2,1,1)=-third*alpha(2)
      lin(2,2,1)=2.d0*third*alpha(2)
      lin(3,3,1)=alpha(7)
      lin(1,1,2)=ninth(alpha,-2.d0,2.d0,8.d0,-2.d0)
      lin(1,2,2)=ninth(alpha,1.d0,-4.d0,-4.d0,4.d0)
      lin(2,1,2)=ninth(alpha,4.d0,-4.d0,-4.d0,1.d0)
      lin(2,2,2)=ninth(alpha,-2.d0,8.d0,2.d0,-2.d0)
      lin(3,3,2)=alpha(8)
      end subroutine

      real*8 function ninth(alpha,a3,a4,a5,a6)
      real*8 alpha(8),a3,a4,a5,a6
      ninth=(a3*alpha(3)+a4*alpha(4)+a5*alpha(5)+a6*alpha(6))/9.d0
      end function

! Slopes by p at constant t: fa of f, ma of the gradient of f^2 / 2. By central
! differences along the slope of the alphas; they steer the iteration and the tangent only.
      subroutine along(t,alpha,rise,fa,ma)
      real*8 t(3),alpha(8),rise(8),fa,ma(3),e,f1,f2,m1(3),m2(3),
     &  h1(3,3)
      fa=0.d0
      ma=0.d0
      if(maxval(abs(rise)).eq.0.d0) return
      e=1.d-6/maxval(abs(rise))
      call transform(alpha+e*rise)
      call derivatives(t,f2,m2,h1)
      call transform(alpha-e*rise)
      call derivatives(t,f1,m1,h1)
      call transform(alpha)
      fa=(f2-f1)/(2.d0*e)
      ma=(m2-m1)/(2.d0*e)
      end subroutine

! Y and its slope. At p = 0 the slope is infinite for n < 1: it is that of a tiny strain.
      subroutine ludwik(p,y,slope)
      real*8 p,y,slope
      y=y0
      if(p.gt.0.d0) y=y0+k*p**n
      slope=k*n*max(p,1.d-30)**(n-1.d0)
      end subroutine

! Mean and radius of the principal values of X = L t, and half the difference of X11, X22.
      subroutine principal(which,t,x,mean,half,radius)
      integer which
      real*8 t(3),x(3),mean,half,radius
      x=matmul(lin(:,:,which),t)
      mean=0.5d0*(x(1)+x(2))
      half=0.5d0*(x(1)-x(2))
      radius=sqrt(half*half+x(3)*x(3))
      end subroutine

! f of the header. The three terms are 2 r' and 3 m'' -+ r'' for mean m and radius r.
      real*8 function value(t)
      real*8 t(3),x(3),m1,h1,r1,m2,h2,r2,v(3),largest
      call principal(1,t,x,m1,h1,r1)
      call principal(2,t,x,m2,h2,r2)
      v(1)=2.d0*r1
      v(2)=abs(3.d0*m2-r2)
      v(3)=abs(3.d0*m2+r2)
      largest=maxval(v)
      value=0.d0
      if(largest.gt.0.d0) value=largest
     &     *(0.5d0*sum((v/largest)**ea))**(1.d0/ea)
      end function

! f, and the gradient and second derivatives of f^2 / 2. f^a depends on the mean m and
! radius r of each tensor. Where r = 0 the direction of its gradient is not defined, but
! f^a rises with r^2 there, so gradient and second derivatives have limits: (d/dr) / r
! goes to the second derivative by r.
      subroutine derivatives(t,f,m,h)
      real*8 t(3),f,m(3),h(3,3),unit(3),x(3),mean,half,r
      real*8 fm,fr,fmm,fmr,frr,round,v,w,s,gx(3),hx(3,3),grad(3),
     &  hess(3,3),dm(3),dr(3),e(3,3)
      integer which,i,j
      f=value(t)
      unit=(/1.d0,0.d0,0.d0/)
      if(f.gt.0.d0) unit=t/f
      if(f.eq.0.d0) unit=unit/value(unit)
      grad=0.d0
      hess=0.d0
      do which=1,2
         call principal(which,unit,x,mean,half,r)
         fm=0.d0
         fmm=0.d0
         fmr=0.d0
         if(which.eq.1) then
            w=0.5d0*ea*(2.d0*r)**(ea-2.d0)
            fr=4.d0*w*r
            frr=4.d0*(ea-1.d0)*w
         else
            fr=0.d0
            frr=0.d0
            do i=-1,1,2
               s=dble(i)
               v=3.d0*mean+s*r
               w=0.5d0*ea*abs(v)**(ea-2.d0)
               fm=fm+3.d0*w*v
               fr=fr+s*w*v
               fmm=fmm+9.d0*(ea-1.d0)*w
               fmr=fmr+3.d0*s*(ea-1.d0)*w
               frr=frr+(ea-1.d0)*w
            enddo
         endif
         dm=(/0.5d0,0.5d0,0.d0/)
         dr=(/0.5d0,-0.5d0,0.d0/)
         if(r.gt.0.d0) dr=(/0.5d0*half/r,-0.5d0*half/r,x(3)/r/)
         round=frr
         if(r.gt.1.d-7*abs(mean)) round=fr/r
! r^2 = half^2 + x3^2: second derivatives of r times r are e - dr dr.
         e=0.d0
         e(1,1)=0.25d0
         e(2,2)=0.25d0
         e(1,2)=-0.25d0
         e(2,1)=-0.25d0
         e(3,3)=1.d0
         gx=fm*dm+fr*dr
         do i=1,3
            do j=1,3
               hx(i,j)=fmm*dm(i)*dm(j)+frr*dr(i)*dr(j)
     &              +fmr*(dm(i)*dr(j)+dr(i)*dm(j))
     &              +round*(e(i,j)-dr(i)*dr(j))
            enddo
         enddo
         grad=grad+matmul(gx,lin(:,:,which))
         hess=hess+matmul(transpose(lin(:,:,which)),
     &        matmul(hx,lin(:,:,which)))
      enddo
! With f^a = 1 at `unit`: grad f = grad(f^a) / a, and f times its second derivatives.
      grad=grad/ea
      do i=1,3
         do j=1,3
            h(i,j)=hess(i,j)/ea+(2.d0-ea)*grad(i)*grad(j)
         enddo
      enddo
      m=f*grad
      end subroutine

! Minimum of (t - tt)^T ci (t - tt) / 2 + l f(t)^2 / 2, starting from t, by damped Newton.
! Also the derivatives of f^2 / 2 there, and gi = (ci + l h)^-1.
      subroutine closest(tt,l,t,m,h,gi,ok)
      real*8 tt(3),l,t(3),m(3),h(3,3),gi(3,3),f,r(3),step(3),new(3),
     &  before,length,change,descent
      integer i
      logical ok,last
      ok=.false.
      last=.false.
      do i=1,200
         call derivatives(t,f,m,h)
         call inverse(ci+l*h,gi)
         if(last) then
            ok=all(t.eq.t)
            return
         endif
         r=matmul(ci,t-tt)+l*m
         step=-matmul(gi,r)
         change=dot_product(step,step)
         length=1.d0
! Close to the minimum the cost is flat to rounding, and full steps are safe.
         if(change.gt.1.d-12*dot_product(tt,tt)) then
            before=cost(tt,l,t)
            descent=dot_product(r,step)
            do while(length.gt.1.d-12)
               new=t+length*step
               if(cost(tt,l,new).le.before+1.d-4*length*descent) exit
               length=0.5d0*length
            enddo
         endif
         t=t+length*step
         last=change.le.1.d-26*dot_product(tt,tt)
      enddo
      end subroutine

      real*8 function cost(tt,l,t)
      real*8 tt(3),l,t(3)
      cost=0.5d0*(dot_product(t-tt,matmul(ci,t-tt))+l*value(t)**2)
      end function

! Of a symmetric positive definite matrix.
      subroutine inverse(a,b)
      real*8 a(3,3),b(3,3),det
      integer i,j
      do i=1,3
         do j=1,3
            b(i,j)=a(mod(i,3)+1,mod(j,3)+1)
     &             *a(mod(i+1,3)+1,mod(j+1,3)+1)
     &            -a(mod(i,3)+1,mod(j+1,3)+1)
     &             *a(mod(i+1,3)+1,mod(j,3)+1)
         enddo
      enddo
      det=dot_product(a(1,:),b(1,:))
      b=b/det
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
      end
