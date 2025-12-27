!gfortran -c errfun.f90 rho_k.f90 && gfortran errfun.o rho_k.o
program correlation
use errfun
implicit none
complex*16 jj,E1,E2,E12,KK,WW,rho,rho_k
complex*16, allocatable :: KpW(:,:), IK(:,:)
real*8 rh0,L,pi,beta,fd1,fd2,x0,xf,k,dk,w_k,err
real*8 q,w,fd,w1,w2,q1,q2,g,h,x,dx,t,Gp,mu,vare,w_x
real*8, allocatable :: quad_w(:), quad_x(:), II(:,:)
real*8, allocatable :: quad1_w(:), quad1_x(:), quadx_w(:), quadx_x(:)
real*8, allocatable :: quad2_w(:), quad2_x(:)
real*8, allocatable :: quad3_w(:), quad3_x(:)
integer N,jk,i,j,m,ix,quad_order,io,quad2_order
integer quadx_order

!eps0 = epsilon(1.)
err = 0.06447d0 * eps0

quad_order=0
open(1,file='quadrature_x.txt')
do 
read(1,*,iostat=io)
if(io.ne.0) exit
quad_order = quad_order + 1
enddo
close(1)


quad2_order=0
open(1,file='quadrature2_x.txt')
do
read(1,*,iostat=io)
if(io.ne.0) exit
quad2_order = quad2_order + 1
enddo
close(1)

quadx_order=0
open(1,file='quadraturex_x.txt')
do
read(1,*,iostat=io)
if(io.ne.0) exit
quadx_order = quadx_order + 1
enddo
close(1)


!!!!number of particles
!N = quad_order
!print*, 'N=', N

allocate(quad_w(quad_order)); allocate(quad_x(quad_order))
allocate(II(quad_order,quad_order)); allocate(KpW(quad_order,quad_order))
allocate(IK(quad_order,quad_order))

!allocate(quad1_w(quad_order)); allocate(quad1_x(quad_order))
allocate(quad2_w(quad2_order)); allocate(quad2_x(quad2_order))
!allocate(quad3_w(quad_order)); allocate(quad3_x(quad_order))

pi=acos(-1.d0); jj = cmplx(0.d0,1.d0)

h=2.
t=0.
beta=1.
mu=h


open(20,file='./data/rho_k_t0_b1.dat')

!print*, erf_zag(exp(1.+jj),err)

print*, 't=',t
print*, 'beta=',beta

!print*, x_min, x_max

open(10, file='quadrature_w.txt')
open(11, file='quadrature_x.txt')

!open(12, file='quadrature1_w.txt')
!open(13, file='quadrature1_x.txt')
open(14, file='quadrature2_w.txt')
open(15, file='quadrature2_x.txt')
!open(16, file='quadrature3_w.txt')
!open(17, file='quadrature3_x.txt')



do i=1,quad_order
read(10,*) quad_w(i)
read(11,*) quad_x(i)
!read(12,*) quad1_w(i)
!read(13,*) quad1_x(i)
!read(14,*) quad2_w(i)
!read(15,*) quad2_x(i)
!read(16,*) quad3_w(i)
!read(17,*) quad3_x(i)
do j=1,quad_order
if (i.eq.j) II(i,j)=1.
if (i.ne.j) II(i,j)=0.
enddo 
enddo 

do i=1,quad2_order
read(14,*) quad2_w(i)
read(15,*) quad2_x(i)
enddo



!print*, quad_w, quad_x

close(10); close(11)
!close(12); close(13)
!close(14); close(15)
!close(16); close(17)


allocate(quadx_w(quadx_order)); allocate(quadx_x(quadx_order))
open(10, file='quadraturex_w.txt')
open(11, file='quadraturex_x.txt')
do i=1,quadx_order
read(10,*) quadx_w(i)
read(11,*) quadx_x(i)
enddo
close(10);close(11)




print*, 'enter N'
read(*,*) N

rh0=0.
do i=1, quad_order
q = quad_x(i); w = quad_w(i)
fd = 1./(1.+exp(beta*(q**2. -h)))
rh0 = rh0 + fd*w
enddo

rh0 = rh0/2./pi

L = ceiling(N/rh0)


print*, 'N=', N, 'L=', L


print*, 'N=', N, 'rho=', rh0

!if(N.ne.quad_order) then
!        print*, 'N IS DIFFERENT FROM QUAD_ORDER YOU MOTHER FUCKER!'
!        stop
!endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!DYNAMIC CF!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (t.ne.0.) then 

        k = 0d0; dk = 0.1d0
        do while (k.le.10d0) 

        rho_k=0.
        do ix=1, quadx_order
        x = quadx_x(ix); w_x = quadx_w(ix)
        if(x.lt.0d0) x = -x


do i=1, quad_order
do j=1, quad2_order
q1 = quad_x(i); w1 = quad_w(i)
q2 = quad2_x(j); w2 = quad2_w(j)


E1 = -jj*pi*exp(jj*t*q1**2. -jj*x*q1)*erf_zag((x-2.*q1*t)/2. *sqrt(jj/t),err)
E2 = -jj*pi*exp(jj*t*q2**2. -jj*x*q2)*erf_zag((x-2.*q2*t)/2. *sqrt(jj/t),err)

!print*, e1,e2

if (q1.ne.q2) KK = exp(jj*x*(q1+q2)/2. -jj*t*(q1**2.+q2**2.)/2.)*(E1-E2)/(q1-q2)/pi**2. 
if (q1.eq.q2) stop 

WW = -exp(jj*x*(q1+q2)/2. -jj*t*(q1**2.+q2**2.)/2.)*E1*E2/2./pi**3.

fd1 = 1./(1.+exp(beta*(q1**2. -mu))); fd2 = 1./(1.+exp(beta*(q2**2. -mu)))

!print*, KK, WW

!fd1=1.;fd2=1.
!w1=1.;w2=1.

KpW(i,j) = II(i,j) + sqrt(w1*fd1)*(KK+WW)*sqrt(w2*fd2)
IK(i,j) = II(i,j) + sqrt(w1*fd1)*KK*sqrt(w2*fd2)
enddo
enddo

!print*, KpW

Gp = exp(-jj*x**2./4./t) *sqrt(pi/(-jj*t))
!Gp = 0.

rho = exp(jj*h*t)* ((Gp/2./pi-1)*det(IK) + det(KpW))

if(quadx_x(ix).gt.0d0) rho_k = rho_k + exp(-jj*k*x)*rho*w_x
if(quadx_x(ix).lt.0d0) rho_k = rho_k + exp(jj*k*x)*rho*w_x
!rho_k = rho_k + exp(-jj*k*x)*rho*w_x
enddo

print*, k, rho_k
        write(20,*) k, real(rho_k), aimag(rho_k), abs(rho_k)
        k = k+dk
enddo
endif








!!!!!!!!!!!!!!!!!!!!!!!!!!!!STATIC CF!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (t.eq.0.) then 

        k = 0d0; dk = 0.1d0
        do while (k.le.10d0) 

        rho_k=0.
        do ix=1, quadx_order
        x = quadx_x(ix); w_x = quadx_w(ix)
        if(x.lt.0d0) x = -x

do i=1, quad_order
do j=1, quad_order
q1 = quad_x(i); w1 = quad_w(i)
q2 = quad_x(j); w2 = quad_w(j)

if (q1.ne.q2) KK = sin(x*(q1-q2)/2.)/(q1-q2)
if (q1.eq.q2) KK = x/2.
KK = -2.*KK/pi

WW = exp(-jj*x*(q1+q2))/(2.*pi)

fd1 = 1./(1.+exp(beta*(q1**2. -mu))); fd2 = 1./(1.+exp(beta*(q2**2. -mu)))

!print*, KK, WW
KpW(i,j) = II(i,j) + sqrt(w1*fd1)*(KK+WW)*sqrt(w2*fd2)
IK(i,j) = II(i,j) + sqrt(w1*fd1)*KK*sqrt(w2*fd2)
enddo
enddo

!print*, KpW

rho = det(KpW)-det(IK)

!print*, 'x=',x, 'rho_x=',rho

if(quadx_x(ix).gt.0d0) rho_k = rho_k + exp(-jj*k*x)*rho*w_x
if(quadx_x(ix).lt.0d0) rho_k = rho_k + exp(jj*k*x)*rho*w_x
!rho_k = rho_k + exp(-jj*k*x)*rho*w_x
enddo

print*, k, rho_k
        write(20,*) k, real(rho_k), aimag(rho_k), abs(rho_k)
        k = k+dk
enddo
endif





close(20)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!DETERMINANT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
contains
complex*16 function det(aa)
implicit none
complex*16 aa(:,:),tmp,c(size(aa,dim=1),size(aa,dim=2)),maxx
integer i,j,k,l,n,m,num(size(aa,dim=1))
n=size(aa,dim=1)
det=1.
do k=1,n
maxx=aa(k,k);num(k)=k;
do i=k+1,n
if(abs(maxx)<abs(aa(i,k))) then
maxx=aa(i,k)
num(k)=i
endif
enddo
if (num(k)/=k) then
do l=k,n
tmp=aa(k,l)
aa(k,l)=aa(num(k),l)
aa(num(k),l)=tmp
enddo
det=-1.*det
endif
do m=k+1,n
c(m,k)=aa(m,k)/aa(k,k)
do l=k,n
aa(m,l)=aa(m,l)-c(m,k)*aa(k,l)
enddo
enddo !There we made matrix triangular!
enddo

do i=1,n
det=det*aa(i,i)
enddo
return
end function
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end program
