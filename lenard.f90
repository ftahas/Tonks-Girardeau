program correlation
implicit none
complex*16 jj,rho,V1,V2
complex*16, allocatable :: IV12(:,:), IV1(:,:)
real*8 L,pi,x0,xf
real*8 w1,w2,q1,q2,g,x,dx
real*8, allocatable :: II(:,:)
integer N,i,j,m

N = 226
L = 500d0

allocate(II(N,N))
allocate(IV12(N,N))
allocate(IV1(N,N))

pi=acos(-1.d0); jj = cmplx(0.d0,1.d0)

open(20,file='./data/lenard.dat')

do i=1, N
do j=1, N
if (i.eq.j) II(i,j)=1.
if (i.ne.j) II(i,j)=0.
enddo 
enddo

!write(*,*) 'Enter x0 and xf'
!read(*,*) x0, xf

x = 0.; xf = L
do while (x.le.xf)
if (abs(x) .lt. 1d0) dx = 1d-1
!if (abs(x) .ge. 7d-1 .and. abs(x) .le. 2.d0) dx = 1d-1
if (abs(x) .ge. 1d0) dx = 1d-1


do i=1, N
do j=1, N
q1 = 2.*pi*(i-(N+1)/2.)/L
q2 = 2.*pi*(j-(N+1)/2.)/L

if (q1.ne.q2) V1 = -4./L *sin(x*(q1-q2)/2.)/(q1-q2)
if (q1.eq.q2) V1 = -2.*x/L

V2 = exp(-jj*x*(q1+q2)/2.)/L


IV12(i,j) = II(i,j) + V1 + V2
IV1(i,j) = II(i,j) + V1
enddo
enddo

rho = det(IV12)-det(IV1)

print*, x, rho
        write(20,*) x, real(rho), aimag(rho), abs(rho)
        x=x+dx
enddo

close(20)

!100 continue 

!print*, rho0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!DETERMINANT!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
contains
complex*16 function det(aa)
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
