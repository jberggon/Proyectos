%Práctica 2 de EOF I
clear
clc
C=1e-6;
fo=2500;
w=2*pi*fo;
%Apartado a)
L=1/(w^2*C);
%Apartado b)
f=0:3:10^5;
w=2*pi*f;
s=1i*w;
%Filtro de calidad
R=10;
%Fase
H=(R.*s/L)./(s.^2+R.*s/L+1/(L*C));
figure(1)
phi=atan((L*(1/(L*C)-f.^2)./(R.*f)));
plot(f,phi,LineWidth=2,color='blue')
grid on
title('Fase del filto de alta calidad')
xlabel('Frecuencia (Hz)')
ylabel('Fase (rad)')
xscale('log')
%Módulo
figure(2)
plot(f,abs(H),LineWidth=2,color='red')
grid on
title('Módulo del filto de alta calidad')
xlabel('Frecuencia (Hz)')
ylabel('Módulo (dB)')
xscale('log')
yscale('log')
%Filtro de calidad baja
R=100;
%Fase
H=(R.*s/L)./(s.^2+R.*s/L+1/(L*C));
figure(3)
phi=atan((L*(1/(L*C)-f.^2)./(R.*f)));
plot(f,phi,LineWidth=2,color='blue')
grid on
title('Fase del filto de baja calidad')
xlabel('Frecuencia (Hz)')
ylabel('Fase (rad)')
xscale('log')
%Módulo
figure(4)
plot(f,abs(H),LineWidth=2,color='red')
grid on
title('Módulo del filto de baja calidad')
xlabel('Frecuencia (Hz)')
ylabel('Módulo (dB)')
xscale('log')
yscale('log')
%Apartado 4)
fs=100000;
t=0:1/fs:0.05;
%Señal de entrada
Vo=sin(2*pi*fo*t);
%Señal de interferencia:
V1=0.6*sin(2*pi*50*t);
%Ruido blanco
V2=0.4*randn(size(t));
%Señal de entrada total
Ventrada=V2+V1+Vo;
faxis=linspace(0,fs/2,floor(length(t)/2)+1);
s=1i*2*pi*faxis;
ffentrada=fft(Ventrada);
R=10;
H=(R.*s/L)./(s.^2+R.*s/L+1/(L*C));
ffsalida=ffentrada(1:length(ffentrada)/2+1).*H;
Vsalida=real(ifft(ffsalida));
figure(5)
plot(t,Ventrada,LineWidth=2,color='black')
grid on
title('Señal de entrada')
xlabel('Tiempo (s)')
ylabel('Tensión (V)')
figure(6)
plot(t(1:length(t)/2+1),Vsalida,LineWidth=2,color='black')
grid on
title('Tensión total de la red')
xlabel('Tiempo (s)')
ylabel('Tensión (V)')
%Apartado 5)
figure(7)
hold on
plot(faxis,abs(ffentrada(1:length(ffentrada)/2+1)))
plot(faxis,abs(ffsalida(1:length(ffentrada)/2+1)))
legend('Entrada','Salida')
grid on
title('Análisis espectral')
