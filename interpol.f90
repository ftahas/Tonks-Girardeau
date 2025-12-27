program interpolation
implicit none
real*8, allocatable :: inter_x(:), inter_y(:)
integer io,order, i


order=0
open(1,file='./data/interpol_x.txt')
do 
read(1,*,iostat=io)
if(io.ne.0) exit
order = order + 1
enddo
close(1)

allocate(inter_y(order)); allocate(inter_x(order))

open(10, file='./data/interpol_x.txt')
open(11, file='./data/interpol_y.txt')


do i = 1,order
read(10,*) inter_x(i)
read(11,*) inter_y(i)
enddo


open(20, file='./data/interpol.txt')


do i=1,order
write(20,*) inter_x(i),inter_y(i)
enddo



end program
