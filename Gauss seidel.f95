program GaussSidel
implicit none
real:: TOL,s1,s2
integer::n,m,i,j,k,h,g
real,allocatable,dimension(:,:)::Ja
real,allocatable,dimension(:,:)::yold
real,allocatable,dimension(:,:)::y
real,allocatable,dimension(:,:)::x
real,allocatable,dimension(:,:)::F
real,allocatable,dimension(:,:)::del
TOL=10E-6
n=3
allocate(Ja(n,n))
allocate(yold(n,1))
allocate(y(n,1))
allocate(x(n,1))
allocate(F(n,1))
allocate(del(n,1))
x(1,1)=0.1
x(2,1)=0.1
x(3,1)=-0.1
yold=0
y=0
m=100
g=100
!===================================
h=1
do while (h<g)
Ja(1,1)=3
Ja(1,2)=x(3,1)*sin(x(2,1)*x(3,1))
Ja(1,3)=x(2,1)*sin(x(2,1)*x(3,1))
Ja(2,1)=2*x(1,1)
Ja(2,2)=-162*(x(2,1)+0.1)
Ja(2,3)=cos(x(3,1))
Ja(3,1)=-x(2,1)*(exp(-x(1,1)*x(2,1)))
Ja(3,2)=-x(1,1)*(exp(-x(1,1)*x(2,1)))
Ja(3,3)=20

F(1,1)=-((3*x(1,1))-(cos(x(2,1)*x(3,1)))-0.5)
F(2,1)=-((x(1,1)**2)-(81*((x(2,1)+0.1)**2))+(sin(x(3,1))+1.06))
F(3,1)=-((exp(-x(1,1)*x(2,1)))+(20*x(3,1))+(((10*3.14)-3)/3))

k=1
do while (k<m)
do i=1,n
s1=0
s2=0
do j=1,i-1
s1=s1+(Ja(i,j)*y(j,1))
end do
do j=i+1,n
s2=s2+(Ja(i,j)*yold(j,1))
end do
y(i,1)=(-s1-s2+F(i,1))/(Ja(i,i))
end do
do i=1,n
del(i,1)=(abs((y(i,1)-yold(i,1))))
end do
if (MAXVAL(del)<TOL) then
exit
else
k=k+1  
do i=1,n
yold(i,1)=y(i,1)
end do
end if
end do
do i=1,n
x(i,1)=x(i,1)+y(i,1)
end do
if (MAXVAL(y)<TOL) then
exit
else
h=h+1  
end if 
end do
print*,x
end program GaussSidel