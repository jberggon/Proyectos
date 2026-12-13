clear
clc
%Práctica de EOFI
%Datos
a=1;
b=2;
vo=50;
dx=0.01;
dy=0.01;
y=0:dy:b;
x=0:dx:a;
[X,Y]=meshgrid(x,y);
%Prealojamos el potencial
V=zeros(length(y),length(x));
V(1,:)=vo;
V_ana=zeros(size(V));
%Hay que restar el siguiente y el anteriror
M1=4*vo/(pi*sinh(pi*b/a));
V_ana1= M1*sin((pi/a)*X).*sinh(pi*Y/a);
M2=4*vo/(3*pi*sinh(3*pi*b/a));
V_ana2=V_ana1 + M2*sin(3*pi*X/a).*sinh(3*pi*Y/a);
n=3;
while max(max(abs(V_ana1-V_ana2)))>=0.01
   n=n+1;
   if mod(n,2)~=0
   Mn=4*vo/(n*pi*sinh(n*pi*b/a));
   V_ana1= V_ana2;
   V_ana2=V_ana1 + Mn*sin((n*pi/a)*X).*sinh((n*pi/a)*Y);
   for i=length(y)-1:-1:2 %Porque el potencial en los laterales es 0
       for j=length(x)-1:-1:2 %Porque el potencial de arriba y abajo
            V(i,j)=(V(i+1,j)+V(i-1,j)+V(i,j+1)+V(i,j-1))*0.25;
       end
  end
  end
end
disp(n)
disp(abs(max(max(V_ana2)-max(max(V)))))
figure
xlabel('Coordenada X')
ylabel('Coordenada Y')
surf(X,Y,V)
figure(2)
xlabel('Coordenada X')
ylabel('Coordenada Y')
surf(X,Y,V_ana2)
