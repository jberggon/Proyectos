import numpy as np
from matplotlib import pyplot as plt
from matplotlib.animation import FuncAnimation
from scipy.integrate import solve_ivp
m1,m2,m3=1,0.05,0.001
def sistem(t, u):
    G=1
    # Initial conditions
    x1,y1=u[0:2]
    x2,y2=u[2:4]
    x3,y3=u[4:6]
    vx1,vy1=u[6:8]
    vx2,vy2=u[8:10]
    vx3,vy3=u[10:12]
    # Masses
    m1,m2,m3=1,0.05,0.001
    # First order derivatives
    dx1dt = vx1
    dy1dt=vy1
    dx2dt=vx2
    dy2dt=vy2
    dx3dt=vx3
    dy3dt=vy3
    r1 = np.array([x1, y1])
    r2 = np.array([x2, y2])
    r3 = np.array([x3, y3])
    
    # Second order derivatives
    dvx1dt=-G*m2*(x1-x2)/(np.linalg.norm(r1-r2))**3-G*m3*(x1-x3)/(np.linalg.norm(r1-r3))**3
    dvy1dt=-G*m2*(y1-y2)/(np.linalg.norm(r1-r2))**3-G*m3*(y1-y3)/(np.linalg.norm(r1-r3))**3
    dvx2dt=-G*m1*(x2-x1)/(np.linalg.norm(r2-r1))**3-G*m3*(x2-x3)/(np.linalg.norm(r2-r3))**3
    dvy2dt=-G*m1*(y2-y1)/(np.linalg.norm(r2-r1))**3-G*m3*(y2-y3)/(np.linalg.norm(r2-r3))**3
    dvx3dt=-G*m1*(x3-x1)/(np.linalg.norm(r3-r1))**3-G*m2*(x3-x2)/(np.linalg.norm(r3-r2))**3
    dvy3dt=-G*m1*(y3-y1)/(np.linalg.norm(r3-r1))**3-G*m2*(y3-y2)/(np.linalg.norm(r3-r2))**3

    return [dx1dt,dy1dt,dx2dt,dy2dt,dx3dt,dy3dt,
        dvx1dt,dvy1dt,dvx2dt,dvy2dt,dvx3dt,dvy3dt]


# Initial conditions and time interval
u0 = np.array([0,0,1,0,4,0,0,-np.sqrt(2)/2,0,np.sqrt(2)/2,np.sqrt(2)/2,0])
t_eval = np.linspace(0, 10, 1000)

# Resolution of the ODE's using RK45
sol = solve_ivp(sistem,[t_eval[0],t_eval[-1]],u0,t_eval=t_eval)
#Positions
x1 = sol.y[0]
y1 = sol.y[1]
x2 = sol.y[2]
y2 = sol.y[3]
x3 = sol.y[4]
y3 = sol.y[5]
#Speeds
vx1 = sol.y[6]
vy1 = sol.y[7]
vx2 = sol.y[8]
vy2 = sol.y[9]
vx3 = sol.y[10]
vy3 = sol.y[11]
s=np.array(sol.y[:,6:9])

#Graphical solutions
fig, ax = plt.subplots(figsize=(8, 8))

ax.set_xlabel("x")
ax.set_ylabel("y")
ax.grid()

p1,=ax.plot([],[],'o',markersize=10,label="Body 1")
p2,=ax.plot([],[],'o',markersize=10,label="Body 2")
p3,=ax.plot([],[],'o',markersize=10,label="Body 3")
ax.legend()

# Graph limits
xmin=min(np.hstack([x1,x2,x3]))
xmax=max(np.hstack([x1,x2,x3]))
ymin=min(np.hstack([y1,y2,y3]))
ymax=max(np.hstack([y1,y2,y3]))
ax.set_xlim(xmin,xmax)
ax.set_ylim(ymin,ymax)

def animation(i):
    p1.set_data([x1[i]], [y1[i]])
    p2.set_data([x2[i]], [y2[i]])
    p3.set_data([x3[i]], [y3[i]])
    ax.set_title("Dynamical evolution")
    return p1, p2, p3

anime = FuncAnimation(fig,animation,frames=len(t_eval),interval=10,blit=True)
plt.show()
'''

#Momentum analysis
v1,v2,v3=np.sqrt(vx1**2+vy1**2),np.sqrt(vx2**2+vy2**2),np.sqrt(vx3**2+vy3**2)
p=np.array([m1*v1.T,m2*v2.T,m3*v3.T])
fig2, ax = plt.subplots(figsize=(8, 8))
print(np.shape(p))
for i in range(0,3):
    ax.plot(t_eval,p[i,:])
plt.show()
'''