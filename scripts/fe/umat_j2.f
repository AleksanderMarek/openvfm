! Von Mises plasticity with linear hardening as an Abaqus UMAT for solids (ntens = 6),
! an example to start from and a test of build_ccx.sh.
! props: E, nu, Y0, H. statev(1): equivalent plastic strain.
      subroutine umat(stress,statev,ddsdde,sse,spd,scd,
     &  rpl,ddsddt,drplde,drpldt,
     &  stran,dstran,time,dtime,temp,dtemp,predef,dpred,cmname,
     &  ndi,nshr,ntens,nstatv,props,nprops,coords,drot,pnewdt,
     &  celent,dfgrd0,dfgrd1,noel,npt,layer,kspt,kstep,kinc)
      implicit none
      character*80 cmname
      integer ndi,nshr,ntens,nstatv,nprops,noel,npt,layer,kspt,
     &  kstep,kinc,i,j
      real*8 stress(ntens),statev(nstatv),
     &  ddsdde(ntens,ntens),ddsddt(ntens),drplde(ntens),
     &  stran(ntens),dstran(ntens),time(2),celent,
     &  props(nprops),coords(3),drot(3,3),dfgrd0(3,3),dfgrd1(3,3),
     &  sse,spd,scd,rpl,drpldt,dtime,temp,dtemp,predef,dpred,
     &  pnewdt
      real*8 g,lame,y,h,p,q,dep,dev(6),keep,along

      g=props(1)/(2.d0*(1.d0+props(2)))
      lame=2.d0*g*props(2)/(1.d0-2.d0*props(2))
      h=props(4)
      y=props(3)+h*statev(1)

      ddsdde=0.d0
      do i=1,3
         do j=1,3
            ddsdde(i,j)=lame
         enddo
         ddsdde(i,i)=lame+2.d0*g
         ddsdde(i+3,i+3)=g
      enddo
      stress=stress+matmul(ddsdde,dstran)

      p=(stress(1)+stress(2)+stress(3))/3.d0
      dev=stress
      dev(1:3)=dev(1:3)-p
      q=sqrt(1.5d0*(sum(dev(1:3)**2)+2.d0*sum(dev(4:6)**2)))
      if(q.le.y) return

      dep=(q-y)/(3.d0*g+h)
      statev(1)=statev(1)+dep
      keep=1.d0-3.d0*g*dep/q
      stress=keep*dev
      stress(1:3)=stress(1:3)+p

! Consistent tangent.
      along=9.d0*g*g*(dep/q-1.d0/(3.d0*g+h))/(q*q)
      do i=1,6
         do j=1,6
            ddsdde(i,j)=along*dev(i)*dev(j)
         enddo
      enddo
      do i=1,3
         do j=1,3
            ddsdde(i,j)=ddsdde(i,j)+lame+2.d0*g*(1.d0-keep)/3.d0
         enddo
         ddsdde(i,i)=ddsdde(i,i)+2.d0*g*keep
         ddsdde(i+3,i+3)=ddsdde(i+3,i+3)+g*keep
      enddo
      end
