program correlation
implicit none
complex*16 jj,g2sp
real*8 pi,beta,fd,xf,cp,OMEGA,O_num1,O_num2,O_deno,fd1,fd2,prod3
real*8 h,x,dx,t,w,q,rho,ef,w2sp,k2sp,h1,h2,prod1,prod2,q1,q2,w1,w2
real*8 L,kF,S
real*8, allocatable :: muS(:), lambdaS(:), quad_w(:), quad_x(:), II(:,:)
real*8, allocatable ::  quad2_w(:), quad2_x(:)
real*8, allocatable :: ff(:),ff2(:), p(:,:), h(:,:)
integer i1,N,i,j,m,quad_order,io,co,mph,lmax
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




allocate(quad_w(quad_order)); allocate(quad_x(quad_order))
allocate(II(quad_order,quad_order))



allocate(quad2_w(quad_order-1)); allocate(quad2_x(quad_order-1))

pi=acos(-1.d0); jj = cmplx(0.d0,1.d0)

L = 500.
cp=2.
t=0.
beta=1.

open(20,file='./data/g2sp_t0_b1.dat')

print*, 't=',t
print*, 'beta=',beta


print*, 'Enter number of particle-hole excitations'
read(*,*) mph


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

rho=0.
do i=1, quad_order
q = quad_x(i); w = quad_w(i)
fd = 1./(1.+exp(beta*(q**2. -cp)))
rho = rho + fd*w
enddo

rho = L/2./pi *rho

N = floor(rho)

print*, 'N=', N, 'rho=', rho

!N = quad_order

if(N.ne.quad_order) print*, 'N IS DIFFERENT FROM QUAD_ORDER YOU MORRON'

!print*, N-1, quad_order-1

allocate(muS(N)); allocate(lambdaS(N-1))

open(30,file='lambdaS.dat')
open(40,file='muS.dat')

open(10, file='quadrature_w.txt')
open(11, file='quadrature_x.txt')
open(12, file='quadrature2_w.txt')
open(13, file='quadrature2_x.txt')

!QUADRATURE2 IS FOR THE GS OF N-1 PARTICLES (LAMBDA), WHERE QUADRATURE IS FOR FOR N PARTICLES (MU)





!!!!!!!!!!!!!!!!!!!!!!!!!SIZE OF ALLOWED SLOTS AFTER THE FERMI EDGE!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
lmax = 10
allocate(p(mph,lmax+1))
allocate(h(mph+2,N))
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!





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
!if(lambdaS(i).ne.muS(j)) 
O_deno = O_deno + 2.*log(abs(lambdaS(i)-muS(j)))
enddo
enddo

OMEGA = log(1./2.) + (2.*(N-1) -1.)*log(2./L) +O_num1 +O_num2 -O_deno
OMEGA = exp(OMEGA)
print*, 'O_num1=', O_num1, 'O_num2=', O_num2, 'O_num3=', O_deno,'OMEGA=', omega, 'Log(Omega)/L', log(omega)/L
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!stop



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

!stop

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!FORM FACTORS v2!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
i1=1


hole_term_num = 0.
do i=1,N
do a=1,mph+2
do j=1,N-1
h(a,i) = muS(i)
hole_term_num = hole_term_num + log(abs(lambaS(j)-h(a,i)))
enddo
do j=1,N
if (muS(j).ne.h(a,i)) hole_term_deno = hole_term_deno + log(abs(muS(j)-h(a,i)))
enddo
hole_term_num = exp(2.*hole_term_num)
hole_term_deno = exp(2.*hole_term_deno)

hole_term = hole_term + log(abs(hole_term_num/hole_term_deno))
enddo
hole_term = exp(hole_term)


particle_term_num = 0.
do a=3,mph+2
do j=1,N
particle_term_num = particle_term_num + log(abs(muS(j)-p(a)))
enddo
do j=1,N-1
particle_term_deno = particle_term_deno + log(abs(lambdaS(j)-p(a)))
enddo
particle_term_num = exp(2.*particle_term_num)
particle_term_deno = exp(2.*particle_term_deno)

particle_term = particle_term + log(abs(particle_term_num/particle_term_deno))
enddo
particle_term = exp(particle_term)


mix_hole = 0.
do a=1, mph+2
do b=1, mph+2
if (h(a).ne.h(b)) mix_hole = mix_hole + log(abs(h(a)-h(b))) 
enddo
enddo
mix_hole = exp(mix_hole)

mix_particle = 0.
do a=3, mph+2
do b=3, mph+2
mix_particle = mix_particle + log(abs(p(a)-p(b)))
enddo
enddo
mix_particle = exp(mix_particle)


mix_mix = 0.
do a=1, mph+2
do b=3, mph+2
mix_mix = mix_mix + log(abs(h(a)-p(b)))
enddo
enddo
mix_mix = exp(mix_mix)


ff = hole_term*particle_term*mix_hole*mix_particle/mix_mix *OMEGA









!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!print*, ff

print*, 'DIFFERENCE:', ff-ff2
!ff = ff2


!stop

x = 0.;xf=20.
dx = 1d-1

do while(x.le.xf)
g2sp = 0.


!omega = 1d0
!omega = 413./462.

S = 0.368284 !ENTROPY, FROM MATHEMATICA
i1=0
do i=1,N
do j=1,N
if(i.lt.j) then
        i1 = i1+1
        h1 = muS(i); h2 = muS(j)
        w2sp = 2.*ef -h1**2. -h2**2.
        k2sp = -h1-h2
        g2sp = g2sp +exp(-jj*w2sp*t+jj*k2sp*x)*ff(i1)*OMEGA
endif
enddo
enddo

!print*, i1
!stop


g2sp = g2sp*0.41302385293395827/3.47663349346961105d-71!*exp(L*S)

print*, 'x=',x,'g2sp=',g2sp
        write(20,*) x, real(g2sp), aimag(g2sp), abs(g2sp)
        x=x+dx

enddo

close(20)

end program
