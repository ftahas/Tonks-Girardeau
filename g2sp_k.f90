program correlation
implicit none
complex*16 jj,g2sp,g2sp_k, norm
real*8 pi,beta,fd,xf,cp,OMEGA,O_num1,O_num2,O_deno,fd1,fd2,prod3
real*8 h,x,dx,t,w,q,rho,ef,w2sp,k2sp,h1,h2,prod1,prod2,q1,q2,w1,w2
real*8 L,kF,dk,k,w_x,S
real*8, allocatable :: muS(:), lambdaS(:), quad_w(:), quad_x(:), II(:,:)
real*8, allocatable ::  quad2_w(:), quad2_x(:), quadx_w(:), quadx_x(:)
real*8, allocatable :: ff(:),ff2(:)
integer ix,i1,N,i,j,m,quad_order,io,co,quadx_order
logical random


quad_order=0
open(1,file='quadrature_x.txt')
do 
read(1,*,iostat=io)
if(io.ne.0) exit
quad_order = quad_order + 1
enddo
close(1)

print*, 'quad_order=', quad_order
!print*, 'quad_order-1=', quad_order-1

quadx_order=0
open(1,file='quadraturex_x.txt')
do
read(1,*,iostat=io)
if(io.ne.0) exit
quadx_order = quadx_order + 1
enddo
close(1)


allocate(quad_w(quad_order)); allocate(quad_x(quad_order))
allocate(II(quad_order,quad_order))


allocate(quadx_w(quadx_order)); allocate(quadx_x(quadx_order))

allocate(quad2_w(quad_order-1)); allocate(quad2_x(quad_order-1))

pi=acos(-1.d0); jj = cmplx(0.d0,1.d0)

cp=2d0
t=0d0
beta=1d0

open(20,file='./data/g2sp_k_t0_b1.dat')

print*, 't=',t
print*, 'beta=',beta

open(10, file='quadrature_w.txt')
open(11, file='quadrature_x.txt')
open(12, file='quadrature2_w.txt')
open(13, file='quadrature2_x.txt')

do i=1,quad_order
read(10,*) quad_w(i)
read(11,*) quad_x(i)
do j=1,quad_order
if (i.eq.j) II(i,j)=1.
if (i.ne.j) II(i,j)=0.
enddo 
enddo 

do i=1,quad_order-1
read(12,*) quad2_w(i)
read(13,*) quad2_x(i)
enddo


close(10); close(11);close(12);close(13)



open(10, file='quadraturex_w.txt')
open(11, file='quadraturex_x.txt')
do i=1,quadx_order
read(10,*) quadx_w(i)
read(11,*) quadx_x(i)
enddo
close(10);close(11)


rho=0.
do i=1, quad_order
q = quad_x(i); w = quad_w(i)
fd = 1./(1.+exp(beta*(q**2. -cp)))
rho = rho + fd*w
enddo

rho = rho/2./pi



print*, 'enter the number of particles'
read(*,*) N
N = N+1

L = ceiling(N/rho)


print*, 'N=', N, 'L=', L

!N = quad_order

!print*, N-1, quad_order-1

allocate(muS(N)); allocate(lambdaS(N-1))

open(30,file='lambdaS.txt')
open(40,file='muS.txt')

open(10, file='quadrature_w.txt')
open(11, file='quadrature_x.txt')
open(12, file='quadrature2_w.txt')
open(13, file='quadrature2_x.txt')

!QUADRATURE2 IS FOR THE GS OF N-1 PARTICLES (LAMBDA), WHERE QUADRATURE IS FOR N PARTICLES (MU)


do i=1,N-1
read(30,*) lambdaS(i)
enddo

do i=1,N
read(40,*) muS(i)
enddo

!print*,lambdaS
!print*, mus

close(30); close(40)
close(10); close(11);close(12);close(13)

kF = lambdaS(N-1) !FERMI MOMENTUM
eF = kF**2. !FERMI ENERGY

print*, 'kF=', kF



!!!!!!!!!!!!!!!!!!RANDOM RAPIDITIES!!!!!!!!!!!!!!!!!!!!!!!!
random = .false.

print*, random
if (random.eqv..false.) goto 100


if( mod(N,2) .eq. 0) then 
        do i=1,N/2
        muS(i) = -kF*rand()
        muS(i+N/2) = -muS(i)
        enddo

        do i=1,(N-2)/2
        lambdaS(i) = -kF*rand()
        lambdaS(i+N/2) = -lambdaS(i)
        enddo
        lambdaS(N/2)=0.

elseif( mod(N,2) .eq. 1) then 
        do i=1,N-1/2
        muS(i) = -kF*rand()
        muS(i+N/2) = -muS(i)
        enddo
        muS((N+1)/2) = 0. 

        do i=1,(N-1)/2
        lambdaS(i) = -kF*rand()
        lambdaS(i+N/2) = -lambdaS(i)
        enddo
endif


!print*, lambdaS, muS

100 continue


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!OMEGA!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
O_num1 = 0.
do i=1,N-1
do j=1,N-1
if(i.gt.j) O_num1 = O_num1 + 2.*log(abs(lambdaS(i)-lambdaS(j)))
enddo
enddo

O_num2 = 0.
do i=1,N
do j=1,N
if(i.gt.j) O_num2 = O_num2 + 2.*log(abs(muS(i)-muS(j)))
enddo
enddo

O_deno = 0.
do i=1,N-1
do j=1,N
if(lambdaS(i).ne.muS(j)) O_deno = O_deno + 2.*log(abs(lambdaS(i)-muS(j)))
enddo
enddo

OMEGA = log(1./2.) + (2.*N -1.)*log(2./L) +O_num1 +O_num2 -O_deno
OMEGA = exp(OMEGA)
print*, 'O_num1=', O_num1, 'O_num2=', O_num2, 'O_num3=', O_deno,'OMEGA=', omega
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!PRODUCT AS INTEGRALS TESTING!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
prod1=1.
do i=1,N-1
do j=1,N-1
if(i.ne.j) then
        prod1 = prod1*(lambdaS(i)-lambdaS(j))
endif
enddo
enddo


prod2=1.
do i=1, quad_order
do j=1, quad_order-1
q1 = quad_x(i); w1 = quad_w(i)
q2 = quad2_x(j); w2 = quad2_w(j)
fd1 = 1./(1.+exp(beta*(q1**2. -cp)))
fd2 = 1./(1.+exp(beta*(q2**2. -cp)))
prod2 = prod2 + fd1*fd2*log(abs(q1-q2))*w1*w2
enddo
enddo

prod2 = (L/(2.*pi))**2. *prod2 


prod3 = 0.
do i=1, N-1
do j=1, N-1
if(i.ne.j) prod3 = prod3 + log(abs(lambdaS(i)-lambdaS(j)))
enddo
enddo
prod3 = exp(prod3)

print*, 'prod1=', prod1, 'prod2=', prod2, 'prod3=', prod3
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!




!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!FORM FACTORS!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
allocate(ff(N*(N-1)/2))
allocate(ff2(N*(N-1)/2))
i1=1
do i=1,N
do j=1,N
if(i.lt.j) then
        h1 = muS(i); h2 = muS(j)
        ff(i1)=1.
        do m=1,N-1
        ff(i1) = ff(i1)*((lambdaS(m)-h1)*(lambdaS(m)-h2))**2.
        enddo
        do m=1,N
        if(muS(m).ne.h1) ff(i1) = ff(i1)/((muS(m)-h1))**2.
        if(muS(m).ne.h2) ff(i1) = ff(i1)/((muS(m)-h2))**2.
        enddo
        ff(i1) = ff(i1)*(h1-h2)**2.
        i1=i1+1
endif
enddo
enddo
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!print*, ff


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!FORM FACTORS v2!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
i1=1
do i=1,N
do j=1,N
if(i.lt.j) then
        h1 = muS(i); h2 = muS(j)
        ff2(i1)=0.
        do m=1,N-1
        ff2(i1) = ff2(i1) +2.*log(abs(lambdaS(m)-h1)) +2.*log(abs(lambdaS(m)-h2))
        enddo
        do m=1,N
        if(muS(m).ne.h1) ff2(i1) = ff2(i1) -2.*log(abs(muS(m)-h1))
        if(muS(m).ne.h2) ff2(i1) = ff2(i1) -2.*log(abs(muS(m)-h2))
        enddo
        ff2(i1) = ff2(i1) +2.*log(abs(h1-h2))
        i1=i1+1
endif
enddo
enddo

ff2=exp(ff2)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!print*, ff

!print*, 'DIFFERENCE:', ff-ff2
ff = ff2



!omega = 413./4.6

!omega = 1.d0

S = 0.368284 !ENTROPY DENSITY

k = 0.; dk = 1d-1 !; kf = muS(N)
        do while (k.le.10.)

        g2sp_k=0.
        do ix=1, quadx_order
        x = quadx_x(ix); w_x = quadx_w(ix)
        if(x.lt.0d0) x = -x
      
i1=0; g2sp = 0.
do i=1,N
do j=1,N
if(i.lt.j) then
        i1 = i1+1
        h1 = muS(i); h2 = muS(j)
        w2sp = 2.*ef -h1**2. -h2**2.
        k2sp = -h1-h2
        g2sp = g2sp +exp(jj*w2sp*t-jj*k2sp*x)*ff(i1)!*OMEGA
endif
enddo
enddo
g2sp = g2sp*exp(L*S)*OMEGA
!print*, 'i1=',i1

!print*, 'x=',x,'g2sp_x=',g2sp


!if(quadx_x(ix).gt.0d0) g2sp_k = g2sp_k + exp(-jj*k*x)*g2sp*w_x
!if(quadx_x(ix).lt.0d0) g2sp_k = g2sp_k + exp(jj*k*x)*g2sp*w_x

g2sp_k = g2sp_k + exp(jj*k*x)*g2sp*w_x
enddo

if(k.eq.0.) norm = g2sp

g2sp = g2sp/norm

print*, 'k=',k,'g2sp_k=',g2sp_k
        write(20,*) k, real(g2sp_k), aimag(g2sp_k), abs(g2sp_k)
        k=k+dk
enddo

close(20)

end program
