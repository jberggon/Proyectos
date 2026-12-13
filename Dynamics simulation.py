import numpy as np
from matplotlib import pyplot as plt
from scipy.constants import Avogadro as Na

def cubo (rhor, n,t,dt,T0):
    N = n**3
    speed=np.random.randn(N,3)
    arst = np.cbrt(N/rhor)
    sep = arst/n
    poseje, posfin, Ek, Ep, T,P,Pcola = [], [], np.zeros_like(t), np.zeros_like(t), np.zeros_like(t),np.zeros_like(t),np.zeros_like(t)
    for i in range(n):
        poseje.append(i*sep)
    for x in poseje:
        for y in poseje:
            for z in poseje:
                posi = (x,y,z)
                posfin.append(posi)
    posfin = np.array(posfin)
    VCM = np.mean(speed, axis=0)
    velocidades=np.zeros((N,3,2))
    velocidades[:,:,0]=speed -VCM
    a=np.zeros_like(velocidades)
    reaccion=np.zeros_like(velocidades)
    posicion=np.zeros((N,3,len(t)))
    posicion[:,:,0]=posfin
   
    for i in range(N):
        for j in range(i+1, N): 
            rij=posicion[i,:,0]-posicion[j,:,0]
            rij-=arst*np.round(rij/arst)
            distancia=np.linalg.norm(rij)
            if distancia<=2.5 and 1e-6<distancia:
                #Aceleración inicial
                a[i,:,0]+=(48*((1/distancia)**7-0.5*(1/distancia)**4))*(rij)
                a[j,:,0]-=(48*((1/distancia)**7-0.5*(1/distancia)**4))*(rij)
    #Verlet
    for i in range(1,len(t)): #empezamos en uno para considerar el instante t=0  #for temporal
        suma=0
        if i!=1:
            #0---> anterior. 1---> actual
            a[:,:,0]=a[:,:,1]
            a[:,:,1]=np.zeros((N,3))
            velocidades[:,:,0]=velocidades[:,:,1]
            velocidades[:,:,1]=np.zeros((N,3))
            
            posicion[:,:,0]=posicion[:,:,1]
            posicion[:,:,1]=np.zeros((N,3))
            
            reaccion[:,:,0]=reaccion[:,:,1]
            reaccion[:,:,1]=np.zeros((N,3))
        #v2 es la velocidad en el instante intermedio
        v2=velocidades[:,:,0]+0.5*dt*a[:,:,0]
        posicion[:,:,1]=posicion[:,:,0]+dt*v2
        posicion[:,:,1]-=arst*(np.round(posicion[:,:,1]/arst))
        diferencia=posicion[:, np.newaxis, :, 1] - posicion[np.newaxis, :, :, 1]
        diferencia-=arst*(np.round(diferencia/arst))
        distancia=np.sum(diferencia**2,axis=2)
        mask=(distancia<2.5)&(1e-12<distancia)
        aj1=(1/distancia)**7
        aj2=0.5*(1/distancia)**4
        modulo=(48*(aj1-aj2))/distancia
        modulo[~mask]=0
        a[:,:,1]=np.sum(modulo[:,:,np.newaxis]*diferencia,axis=1)
        velocidades[:,:,1]=v2 + 0.5*dt*a[:,:,1]
        F=modulo[:,:,np.newaxis]*diferencia
        obj=F*diferencia
        obj[np.diag_indices(N)]=0
        suma=np.sum(obj[np.triu_indices(N)])*0.5
        Ek[i]=0.5*(np.sum(velocidades[:,:,1]**2))
        T[i]=(2/(3*N))*Ek[i]
        Pcola[i]=N*T[i]/(arst**3)+suma/(3*(arst**3))+((16*np.pi*rhor**2)/3)*((2/3)*(1/(2.5**9))-(1/(2.5**3)))
        P[i]=N*T[i]/(arst**3)+suma/(3*(arst**3))
        
        if i<=1000 and T[i]>1e-6:
            velocidades[:,:,1]*=np.sqrt(T0/T[i])
        pront=np.zeros_like(distancia)
        pront[mask]=((1/distancia[mask])**6-(1/distancia[mask])**3)
        pront[np.diag_indices(N)] = 0
        #probar a cambiar la energia
        Ep[i]=2*np.sum(pront)
    Et=Ep+Ek
    #--------- Visualización gráfica ----------#
    
    fig, ax = plt.subplots(2, 2, figsize=(14.5, 10), sharex='col',constrained_layout=True)
    #Gráfico de la energía cinética
    ax[0,0].plot(t,Ek,label='Energía cinética')
    ax[0,0].grid(True)
    ax[0,0].set_ylim(0,max(Ek[10:]))
    ax[0,0].set_title(f'Evolución de la energía cinética del argón con N={N}, dt={dt} y {len(t)} pasos.')
    ax[0,0].set_ylabel('Energía')
    ax[0,0].legend()


    #Gráfico de la energía potencial y total
    ax[0,1].plot(t,Ep,label='Energía potencial')
    ax[0,1].plot(t,Et,label='Energía total')
    ax[0,1].grid(True)
    ax[0,1].set_title(f'Evolución de la energía potencial y total con N={N}, dt={dt} y {len(t)} pasos.')
    ax[0,1].set_ylabel('Energía')
    ax[0,1].legend()


    #Gráfico de la temperatura
    ax[1,0].plot(t,T,label='Temperatura')
    Tprod=np.sum(T[1000:])/len(T[1000:])
    ax[1,0].plot([t[0],t[-1]],[Tprod,Tprod],label='Temperatura promedia')
    ax[1,0].grid(True)
    ax[1,0].set_ylim(0,Tprod+max(T[10:]))
    ax[1,0].set_title(f'Evolución de la temperatura del argón con N={N}, dt={dt} y {len(t)} pasos.')
    ax[1,0].set_xlabel('Tiempo (s)')
    ax[1,0].set_ylabel('Temperatura')
    ax[1,0].legend()
    #Gráfico de la presión
    ax[1,1].plot(t,P,label='Presión sin ajustar')
    ax[1,1].plot(t,Pcola,label='Presión ajustada')
    Pprod=np.sum(P[1000:])/len(P[1000:])
    Pprodcola=np.sum(Pcola[1000:])/len(Pcola[1000:])
    ax[1,1].plot([t[0],t[-1]],[Pprod,Pprod],label='Presión promedia sin ajuste')
    ax[1,1].plot([t[0],t[-1]],[Pprodcola,Pprodcola],label='Presión promedia ajustada')
    ax[1,1].grid(True)
    ax[1,1].set_title(f'Evolución de la presión del argón con N={N}, dt={dt} y {len(t)} pasos.')
    ax[1,1].set_xlabel('Tiempo (s)')
    ax[1,1].set_ylabel('Presión')
    ax[1,1].legend()
    plt.show()
    return Tprod,Pprod,Pprodcola


#--------- Datos y plot ----------#
rho=1395; n=6; sigma=3.4*10**(-10);
A=0.039948; Plj=41.9*10**(6)
nat=Na*rho/A
paso=10000; dt=0.005

t=np.arange(0,dt*paso,dt)
rholj=nat*sigma**3; Tolj=120/119.8

DatosLJ=[]
T,P,P2=cubo(rholj,n,t,dt,Tolj)
DatosLJ=[T,P,P2]
Datosund=[T*119.8,P*41.9e6,P2*41.9e6]
print('Datos en unidades LJ: ')
print(np.array(DatosLJ))
print('Datos dimensionales: ')
print(np.array(Datosund))



