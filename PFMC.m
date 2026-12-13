clear
clc
%Práctica computacional de cuántica
%EXPLICAR EL SENTIDO FISICO DE LA INVERSION DE POBLACIOOOOOON
%Apartado a)%
%Ecuaciones diferenciales
function dpsidt=sistema(tau,G,lambda,Delta)
    %Variables iniciales
    cg=G(1);
    ce=G(2);
    %Sistema de ecuaciones 
    dcgdt=(1i/2)*cg+1i*lambda*cos(Delta*tau)*ce;
    dcedt=(-1i/2)*ce+1i*lambda*cos(Delta*tau)*cg;
    dpsidt=[dcgdt; dcedt];
end

%Datos
lambda=0.01;
Delta=1;
w0=1;
T=3*(2*pi/(lambda*w0));
to=[0 T*w0];
psio=[1 0];

%Resolución
[t,Psi_RK45]=ode45(@(t,G)sistema(t,G,lambda,Delta),to,psio);

%Coeficientes de probabilidad
cg=Psi_RK45(:,1);
ce=Psi_RK45(:,2);

%Densidades de probabilidad en cada instante
Pg_RG45=abs(cg).^2;
Pe_RG45=abs(ce).^2;

%%%%%%%%%%%%%%% APROXIMACIÓN RWA %%%%%%%%%%%%%%
w=w0*Delta;
delta=w-w0;
Omega=lambda*w0;
OmegaR=sqrt(Omega.^2+delta.^2);
alfa=psio(1);
beta=psio(2);
cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

PgRWA=abs(cgRWA).^2;
PeRWA=abs(ceRWA).^2;


%Representación gráfica
figure
hold on
grid on
title(sprintf('Probabilidad numerica y aproximacion RWA para $\\lambda = %.2f$ y $\\Delta=%.2f$', lambda,Delta), ...
      'Interpreter','latex')
plot(t,Pg_RG45,linewidth=2,Color='#FFC5D3')
plot(t,Pe_RG45,linewidth=2,Color='b')
plot(t,Pg_RG45+Pe_RG45,linewidth=2,Color='r')
plot(t,PgRWA,linewidth=2,Color='k',LineStyle='--')
plot(t,PeRWA,linewidth=2,Color='y',LineStyle='--')
plot(t,PgRWA+PeRWA,Linewidth=2,Color='#FFA500',LineStyle='--')
xlabel('Tiempo')
ylabel('Probabilidad')
legend('Probabilidad numérica en g','Probabilidad numérica en e','Suma de probabilidades numéricas', 'Probabilidad RWA en g','Probabilidad RWA en e','Suma de probabilidades en RWA')

%Errores
% Cálculo de errores entre la solución exacta y la aproximación RWA
errorPg = abs(Pg_RG45 - PgRWA);
errorPe = abs(Pe_RG45 - PeRWA);
% Representación gráfica de los errores
figure
subplot(2,1,1)
plot(t,errorPg,'LineWidth',2)
title('Comparación del error numérico con la aproximación RWA en el estado fundamental.')
grid on
xlabel('Tiempo')
ylabel('Error en P_g')
subplot(2,1,2)
plot(t,errorPe,'LineWidth',2)
grid on
title('Comparacion del error numerico con la aproximacion RWA en el estado excitado.','interpreter','latex')
xlabel('Tiempo')
ylabel('Error en P_e')

%Inversiones
figure
hold on
grid on
title('Inversión')
plot(t,PeRWA-PgRWA,linewidth=2)
plot(t,Pe_RG45-Pg_RG45,linewidth=2)
legend('Inversión con RWA','Inversión con RG45')
xlabel('Tiempo')

%Apartado b) aumento de la intensidad
lambda2=[0.05,0.1,0.2,0.3];
for i=1:length(lambda2)
    T=3*(2*pi/(lambda2(i)*w0));
    to=[0 T*w0];
    [tb,Psi]=ode78(@(t,G)sistema(t,G,lambda2(i),Delta),to,psio);
    cgb = Psi(:,1).'; %vector fila
    ceb = Psi(:,2).';
    T = tb.';
    Pgb=abs(cgb).^2;
    Peb=abs(ceb).^2;

    figure(4)
    subplot(2,2,i)
    hold on
    grid on
     title(sprintf('Probabilidades para $\\lambda = %.2f$', lambda2(i)), ...
      'Interpreter','latex')
    plot(T, Pgb, 'LineWidth',2,Color='r')
    plot(T, Peb, 'LineWidth', 2,Color='b')
    plot(T,Peb+Pgb,LineWidth=2)
    xlabel('Tiempo')
    ylabel('Probabilidad')

    %Análisis de onda rotante
    Omega=lambda2(i)*w0;
    OmegaR=sqrt(Omega.^2+delta.^2);
    t=T;
    cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
    ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

    PgRWA=abs(cgRWA).^2;
    PeRWA=abs(ceRWA).^2;

    plot(T, PgRWA,'LineWidth',2,Color='k')
    plot(T, PeRWA, 'LineWidth', 2,Color='#006400')
    if i==2
    legend('Probabilidad en g (P_g)','Probabilidad en e (P_e)','P_e+P_g','P_g con RWA','P_e con RWA','Location','eastoutside')
    end
    % Comparación de errores entre la solución exacta y la aproximación RWA
    errorGround = abs(Pgb - PgRWA);
    errorExcited = abs(Peb - PeRWA);
    figure(5)
    subplot(2,2,i)
    hold on
    grid on
    plot(T, errorGround, 'LineWidth', 2)
    plot(T, errorExcited, 'LineWidth', 2)
    xlabel('Tiempo')
    ylabel('Error')
    title(sprintf('Error para $\\lambda = %.2f$', lambda2(i)), ...
      'Interpreter','latex')
    legend('Error en g','Error en e')


    %Inversiones
    figure
    hold on
    grid on
    title(sprintf('Inversion para $\\lambda = %.2f$', lambda2(i)), ...
      'Interpreter','latex')
    plot(t,PeRWA-PgRWA,linewidth=2)
    plot(t,Peb-Pgb,linewidth=2)
    legend('Inversión con RWA','Inversión con RG45')
    xlabel('Tiempo')
end


% %Apartado c) Corrimiento de Bloch Siegert
% lambda=0.1;
% int=0.9:0.02:1.1;
% figure
% hold on
% grid on
% for i=1:length(int)
%     Delta=int(i);
%     [tc,Psi]=ode45(@(t,G)sistema(t,G,lambda,Delta),to,psio);
%     PgCorr(i)=abs(Psi(end,1)).^2;
%     PeCorr(i)=abs(Psi(end,2)).^2;
% 
%     plot(tc,)
% end

%Aparatdo d) fuera de resonancia
lambda=0.05;
Delta=[8 12 15]./10;

for i=1:length(Delta)
    %Resolución
    T=3*(2*pi/(lambda*w0));
    to=[0 T*w0];
    [t,Psi]=ode45(@(t,G)sistema(t,G,lambda,Delta(i)),to,psio);

    %Coeficientes de probabilidad
    cg=Psi(:,1);
    ce=Psi(:,2);

    %Densidades de probabilidad en cada instante
    Pg=abs(cg).^2;
    Pe=abs(ce).^2;

    %%%%%%%%%%%%%%% APROXIMACIÓN RWA %%%%%%%%%%%%%%
    w=w0*Delta(i);
    delta=w-w0;
    Omega=lambda*w0;
    OmegaR=sqrt(Omega.^2+delta.^2);
    alfa=psio(1);
    beta=psio(2);
    cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
    ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

    PgRWA=abs(cgRWA).^2;
    PeRWA=abs(ceRWA).^2;


    %Representación gráfica
    figure(28+i)

    hold on
    grid on
    title(sprintf('Probabilidades en g para \\lambda = 0.05 \\Delta = %.1f', Delta(i)))
    plot(t,Pg,linewidth=2,Color='#FFC5D3')
    plot(t,PgRWA,linewidth=2,Color='#800080',LineStyle='--')
    xlabel('Tiempo')
    ylabel('Probabilidad')
    legend('P_g num','P_g RWA')

    figure(31+i)
    hold on
    grid on
    title(sprintf('Probabilidades en e para \\lambda = 0.05 \\Delta = %.1f', Delta(i)))
    plot(t,Pe,linewidth=2,Color='b')
    plot(t,PeRWA,linewidth=2,Color='k',LineStyle='--')
    xlabel('Tiempo')
    ylabel('Probabilidad')
    legend('P_e num','P_e en RWA')
    % Errores entre la solución numérica y la aproximación RWA
    errorGround = abs(Pg - PgRWA);
    errorExcited = abs(Pe - PeRWA);

    figure
    hold on
    grid on
    title(sprintf('Errores para \\Delta = %.1f', Delta(i)))
    plot(t,errorGround,'LineWidth',2)
    plot(t,errorExcited,'LineWidth',2)
    xlabel('Tiempo')
    ylabel('Error')
    legend('Error en g','Error en e')

    %Inversiones
    figure
    hold on
    grid on
    title(sprintf('Inversión para \\Delta = %.1f', Delta(i)))
    plot(t,PeRWA-PgRWA,linewidth=2)
    plot(t,Pe-Pg,linewidth=2)
    legend('Inversión con RWA','Inversión con RG45')
    xlabel('Tiempo')

end

%Apartado e) colapso de RWA (Régimen ultrafuerte)
lambda=0.5;
Delta=1;
T=6*(2*pi/(lambda*w0));
to=[0 T*w0];
%Resolución
[t,Psi]=ode45(@(t,G)sistema(t,G,lambda,Delta),to,psio);

%Coeficientes de probabilidad
cg=Psi(:,1);
ce=Psi(:,2);

%Densidades de probabilidad en cada instante
Pg=abs(cg).^2;
Pe=abs(ce).^2;

%%%%%%%%%%%%%%% APROXIMACIÓN RWA %%%%%%%%%%%%%%
w=w0*Delta;
delta=w-w0;
Omega=lambda*w0;
OmegaR=sqrt(Omega.^2+delta.^2);
alfa=psio(1);
beta=psio(2);
cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

PgRWA=abs(cgRWA).^2;
PeRWA=abs(ceRWA).^2;


%Representación gráfica
figure
hold on
grid on
title(sprintf('Probabilidades para \\lambda = %.1f, \\Delta=%.f', lambda,Delta))
plot(t,Pg,linewidth=2,Color='#FFC5D3')
plot(t,Pe,linewidth=2,Color='b')
plot(t,Pg+Pe,linewidth=2,Color='r')
plot(t,PgRWA,linewidth=2,Color='#800080',LineStyle='--')
plot(t,PeRWA,linewidth=2,Color='y',LineStyle='--')
plot(t,PgRWA+PeRWA,Linewidth=2,Color='k',LineStyle='--')
xlabel('Tiempo')
ylabel('Probabilidad')
legend('Probabilidad numérica en g','Probabilidad numérica en e','Suma de probabilidades numéricas', 'Probabilidad RWA en g','Probabilidad RWA en e','Suma de probabilidades en RWA')

%Análisis del error
figure
hold on
grid on
title(sprintf('Errores en g para \\lambda = %.1f, \\Delta=%.f', lambda,Delta))
plot(t,abs(Pg-PgRWA),linewidth=2,Color='k')
xlabel('Tiempo')
ylabel('Error')

figure
hold on
grid on
title(sprintf('Errores en e para \\lambda = %.1f, \\Delta=%.f', lambda,Delta))
plot(t,abs(Pe-PeRWA),linewidth=2,Color='k')
xlabel('Tiempo')
ylabel('Error')

%Inversiones
figure
hold on
grid on
title(sprintf('Inversión para \\lambda = %.1f, \\Delta=%.f', lambda,Delta))
plot(t,PeRWA-PgRWA,linewidth=2)
plot(t,Pe-Pg,linewidth=2)
legend('Inversión con RWA','Inversión con RG45')
xlabel('Tiempo')

%%%%%%%%%% MÉTODOS NUMÉRICOS %%%%%%%%
function [t,x] = euler_simplectico(a,b,x0,t)
    x = complex(zeros(2,length(t)));
    x(:,1) = x0(:);
    dt = t(2)-t(1);
    for i = 1:length(t)-1
        c0 = b(x(1,i),0,t(i));
        c1 = b(x(1,i),1,t(i))-c0;
        x(2,i+1) = (x(2,i)+dt*c0)/(1-dt*c1);
        x(1,i+1) = x(1,i)+dt*a(x(1,i),x(2,i+1),t(i));
    end
end

%%%%%% RWA %%%%%
lambda=0.01;
w=w0*Delta;
delta=w-w0;
Omega=lambda*w0;
OmegaR=sqrt(Omega.^2+delta.^2);
T=3*(2*pi/(lambda*w0));
to=[0 T*w0];

figure
hold on
grid on
title('RWA vs RG45')
xlabel("Tiempo")

%Resolución con ODE 45
[t,Psi_RK45]=ode45(@(t,G)sistema(t,G,lambda,Delta),to,psio);

%Coeficientes de probabilidad
cg=Psi_RK45(:,1);
ce=Psi_RK45(:,2);

%Densidades de probabilidad en cada instante
Pg_RG45=abs(cg).^2;
Pe_RG45=abs(ce).^2;

alfa=psio(1);
beta=psio(2);
cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

PgRWA=abs(cgRWA).^2;
PeRWA=abs(ceRWA).^2;


% RG45 VS RWA
plot(t,Pg_RG45,linewidth=2,Color='#FFC5D3')
plot(t,Pe_RG45,linewidth=2,Color='b')
plot(t,PgRWA,linewidth=2,Color='k',LineStyle='--')
plot(t,PeRWA,linewidth=2,Color='y',LineStyle='--')
legend('P_g con RK45','P_e con RK45', 'P_g con RWA','P_e con RWA')
xlabel("Tiempo")
figure
hold on
grid on
title('Error RWA vs RG45')
plot(t,abs(Pg_RG45-PgRWA))
xlabel("Tiempo")

%RG78 VS RWA
figure
hold on
grid on
title('RWA vs RG78')
xlabel("Tiempo")

%Resolución con ODE 78
[t,Psi_RK78]=ode78(@(t,G)sistema(t,G,lambda,Delta),to,psio);

%Coeficientes de probabilidad
cg=Psi_RK78(:,1);
ce=Psi_RK78(:,2);

%Densidades de probabilidad en cada instante
Pg_RG78=abs(cg).^2;
Pe_RG78=abs(ce).^2;

cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

PgRWA=abs(cgRWA).^2;
PeRWA=abs(ceRWA).^2;

plot(t,Pg_RG78,linewidth=2,Color='#FFC5D3')
plot(t,Pe_RG78,linewidth=2,Color='b')
plot(t,PgRWA,linewidth=2,Color='k',LineStyle='--')
plot(t,PeRWA,linewidth=2,Color='y',LineStyle='--')
legend('P_g con RK78','P_e con RK78', 'P_g con RWA','P_e con RWA')
figure
hold on
grid on
title('Error RWA vs RG78')
plot(t,abs(Pg_RG78-PgRWA))
xlabel("Tiempo")

%Euler Simpléctico Vs RWA
%Resolución con Euler Simpléctico
a = @(cg,ce,t) (1i/2)*cg + 1i*lambda*cos(Delta*t)*ce;
b = @(cg,ce,t) (-1i/2)*ce + 1i*lambda*cos(Delta*t)*cg;
t = 0:0.001:T;
psio = [1;0];
[~,Psi_simp] = euler_simplectico(a,b,psio,t);[~,Psi_simp]=euler_simplectico(a,b,psio,t);

cg_simp=abs(Psi_simp(1,:)).^2;
ce_simp=abs(Psi_simp(2,:)).^2;

cgRWA=(cos(OmegaR*t/2)+1i*delta/OmegaR*sin(OmegaR*t/2))*alfa+1i*Omega/OmegaR*sin(OmegaR*t/2)*beta;
ceRWA=1i*Omega/OmegaR*sin(OmegaR*t/2)*alfa+(cos(OmegaR*t/2)-1i*sin(OmegaR*t/2)*delta/OmegaR)*beta;

PgRWA=abs(cgRWA).^2;
PeRWA=abs(ceRWA).^2;

figure
hold on
grid on
title('RWA vs Euler Simpléctico')
plot(t,cg_simp,LineWidth=2)
plot(t,ce_simp,LineWidth=2)
plot(t,PgRWA,linewidth=2,Color='k',LineStyle='--')
plot(t,PeRWA,linewidth=2,Color='y',LineStyle='--')
legend('P_g con E. Simpléctico','P_e con E. Simpléctico', 'P_g con RWA','P_e con RWA')
xlabel("Tiempo")

figure
hold on
grid on
title('Error RWA vs Euler Simpléctico')
plot(t,abs(cg_simp-PgRWA))
xlabel("Tiempo")