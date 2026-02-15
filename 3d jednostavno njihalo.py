import numpy as np
from math import sin
from math import cos
from math import floor
from math import ceil
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from matplotlib.animation import FuncAnimation
from matplotlib import style
from vpython import sphere, cylinder, vector, color, rate, scene
from vpython import *
def N_Pendulum(N,t_uk,I,L=1,M=1,g=9.81):
    m = M
    l = L/N
    def angular_acceleration0(N):
        theta0 = np.zeros(N)
        phi0 = np.zeros(N)
        omega0 = np.zeros(N)
        phiomega0 = np.zeros(N)
        alfa0 = np.zeros(2*N)
        for i in range(N):
            theta0[i] = np.pi/6+np.pi/8*i
            phi0[i] = 0
            omega0[i] = -3 + i*0.5
            phiomega0[i] = 0
        A = np.zeros((2*N,2*N))
        B = np.zeros(2*N)
        for i in range(N):
            suma1  = 0
            suma2 = 0
            for j in range(N):
                Ci = cos(theta0[i])
                Cj = cos(theta0[j])
                Cij = cos(phi0[i]-phi0[j])
                Si = sin(theta0[i])
                Sj = sin(theta0[j])
                Sij = sin(phi0[i]-phi0[j])
                wt = omega0[j]
                wp = phiomega0[j]
                ki = (N-i)*m*l
                kj = (N-j)*m*l
                if j <= i:
                    om1 = ki*(Si*Cj-Ci*Sj*Cij)*(wt**2)
                    om2 = -ki*Ci*Sj*Cij*(wp**2)
                    cor1 = 2*ki*Ci*Cj*Sij*wp*wt
                    suma1 += (om1 + om2 + cor1)
                    A[i][j] = ki*(Ci*Cj*Cij+Si*Sj)
                    A[i][j+N] = ki*Ci*Sj*Sij
                    om3 = ki*Si*Sj*Sij*(wt**2)
                    om4 = ki*Si*Sj*Sij*(wp**2)
                    cor2 = 2*ki*Si*Cj*Cij*wp*wt
                    suma2 += (om3 + om4 + cor2)
                    A[i+N][j] = -ki*Si*Cj*Sij
                    A[i+N][j+N] = ki*Si*Sj*Cij
                if j > i:
                    om1 = kj*(Si*Cj-Ci*Sj*Cij)*(wt**2)
                    om2 = -kj*Ci*Sj*Cij*(wp**2)
                    cor1 = 2*kj*Ci*Cj*Sij*wp*wt
                    suma1 += (om1 + om2 + cor1)
                    A[i][j] = kj*(Ci*Cj*Cij+Si*Sj)
                    A[i][j+N] = kj*Ci*Sj*Sij
                    om3 = kj*Si*Sj*Sij*(wt**2)
                    om4 = kj*Si*Sj*Sij*(wp**2)
                    cor2 = 2*kj*Si*Cj*Cij*wp*wt
                    suma2 += (om3 + om4 + cor2)
                    A[i+N][j] = -kj*Si*Cj*Sij
                    A[i+N][j+N] = kj*Si*Sj*Cij
            B[i] = - (suma1 + (N-i)*m*g*sin(theta0[i]))
            B[i+N] = - suma2
        alfa0 = np.linalg.inv(A).dot(B)
        thetalfa0 = np.zeros(N)
        phialfa0 = np.zeros(N)
        for i in range(N):
            thetalfa0[i] = alfa0[i]
            phialfa0[i] = alfa0[i+N]
        return theta0, phi0, omega0, phiomega0, thetalfa0, phialfa0
    def angular_acceleration(N,theta0,phi0,omega0,phiomega0,M=1,g=9.81):
        alfa = np.zeros(2*N)
        A = np.zeros((2*N,2*N))
        B = np.zeros(2*N)
        for i in range(N):
            suma1  = 0
            suma2 = 0
            for j in range(N):
                Ci = cos(theta0[i])
                Cj = cos(theta0[j])
                Cij = cos(phi0[i]-phi0[j])
                Si = sin(theta0[i])
                Sj = sin(theta0[j])
                Sij = sin(phi0[i]-phi0[j])
                wt = omega0[j]
                wp = phiomega0[j]
                ki = (N-i)*m*l
                kj = (N-j)*m*l
                if j <= i:
                    om1 = ki*(Si*Cj-Ci*Sj*Cij)*(wt**2)
                    om2 = -ki*Ci*Sj*Cij*(wp**2)
                    cor1 = 2*ki*Ci*Cj*Sij*wp*wt
                    suma1 += (om1 + om2 + cor1)
                    A[i][j] = ki*(Ci*Cj*Cij+Si*Sj)
                    A[i][j+N] = ki*Ci*Sj*Sij
                    om3 = ki*Si*Sj*Sij*(wt**2)
                    om4 = ki*Si*Sj*Sij*(wp**2)
                    cor2 = 2*ki*Si*Cj*Cij*wp*wt
                    suma2 += (om3 + om4 + cor2)
                    A[i+N][j] = -ki*Si*Cj*Sij
                    A[i+N][j+N] = ki*Si*Sj*Cij
                if j > i:
                    om1 = kj*(Si*Cj-Ci*Sj*Cij)*(wt**2)
                    om2 = -kj*Ci*Sj*Cij*(wp**2)
                    cor1 = 2*kj*Ci*Cj*Sij*wp*wt
                    suma1 += (om1 + om2 + cor1)
                    A[i][j] = kj*(Ci*Cj*Cij+Si*Sj)
                    A[i][j+N] = kj*Ci*Sj*Sij
                    om3 = kj*Si*Sj*Sij*(wt**2)
                    om4 = kj*Si*Sj*Sij*(wp**2)
                    cor2 = 2*kj*Si*Cj*Cij*wp*wt
                    suma2 += (om3 + om4 + cor2)
                    A[i+N][j] = -kj*Si*Cj*Sij
                    A[i+N][j+N] = kj*Si*Sj*Cij
            B[i] = - (suma1 + (N-i)*m*g*sin(theta0[i]))
            B[i+N] = - suma2
        alfa = np.linalg.inv(A).dot(B)
        thetalfa = np.zeros(N)
        phialfa = np.zeros(N)
        for i in range(N):
            thetalfa[i] = alfa[i]
            phialfa[i] = alfa[i+N]
        return thetalfa, phialfa
    def N_Pendulum_RK4(N,t_uk,I):
        dt = t_uk/I
        t = []
        theta0,phi0,omega0,phiomega0,thetalfa0,phialfa0 = angular_acceleration0(N)
        theta1 = theta0
        phi1 = phi0
        omega1 = omega0
        phiomega1 = phiomega0
        alfa1 = thetalfa0
        phialfa1 = phialfa0
        THETA = np.zeros((I,N))
        PHI = np.zeros((I,N))
        OMEGA = np.zeros((I,N))
        PHIOMEGA = np.zeros((I,N))
        for i in range(I):
            t.append(dt*i)
            kthv1 = np.zeros(N)
            kthv2 = np.zeros(N)
            kthv3 = np.zeros(N)
            kthv4 = np.zeros(N)
            kphv1 = np.zeros(N)
            kphv2 = np.zeros(N)
            kphv3 = np.zeros(N)
            kphv4 = np.zeros(N)
            kthx1 = np.zeros(N)
            kthx2 = np.zeros(N)
            kthx3 = np.zeros(N)
            kthx4 = np.zeros(N)
            kphx1 = np.zeros(N)
            kphx2 = np.zeros(N)
            kphx3 = np.zeros(N)
            kphx4 = np.zeros(N)
            theta2 = np.zeros(N)
            phi2 = np.zeros(N)
            omega2 = np.zeros(N)
            phiomega2 = np.zeros(N)
            theta3 = np.zeros(N)
            phi3 = np.zeros(N)
            omega3 = np.zeros(N)
            phiomega3 = np.zeros(N)
            theta4 = np.zeros(N)
            phi4 = np.zeros(N)
            omega4 = np.zeros(N)
            phiomega4 = np.zeros(N)
            for j in range(N):
                kthv1[j] = alfa1[j]
                kphv1[j] = phialfa1[j]
                kthx1[j] = omega1[j]
                kphx1[j] = phiomega1[j]
                theta2[j] = theta1[j]+kthx1[j]*dt/2
                phi2[j] = phi1[j]+kphx1[j]*dt/2
                omega2[j] = omega1[j]+kthv1[j]*dt/2
                phiomega2[j] = phiomega1[j]+kphv1[j]*dt/2
            alfa2, phialfa2 = angular_acceleration(N,theta2,phi2,omega2,phiomega2)
            for j in range(N):
                kthv2[j] = alfa2[j]
                kphv2[j] = phialfa2[j]
                kthx2[j] = omega2[j]
                kphx2[j] = phiomega2[j]
                theta3[j] = theta1[j]+kthx2[j]*dt/2
                phi3[j] = phi1[j]+kphx2[j]*dt/2
                omega3[j] = omega1[j]+kthv2[j]*dt/2
                phiomega3[j] = phiomega1[j]+kphv2[j]*dt/2
            alfa3, phialfa3 = angular_acceleration(N,theta3,phi3,omega3,phiomega3)
            for j in range(N):
                kthv3[j] = alfa3[j]
                kphv3[j] = phialfa3[j]
                kthx3[j] = omega3[j]
                kphx3[j] = phiomega3[j]
                theta4[j] = theta1[j]+kthx3[j]*dt
                phi4[j] = phi1[j]+kphx3[j]*dt
                omega4[j] = omega1[j]+kthv3[j]*dt
                phiomega4[j] = phiomega1[j]+kphv3[j]*dt
            alfa4, phialfa4 = angular_acceleration(N,theta4,phi4,omega4,phiomega4)
            for j in range(N):
                kthv4[j] = alfa4[j]
                kphv4[j] = phialfa4[j]
                kthx4[j] = omega4[j]
                kphx4[j] = phiomega4[j]
                OMEGA[i][j] = omega1[j] + dt*(kthv1[j]+2*kthv2[j]+2*kthv3[j]+kthv4[j])/6
                PHIOMEGA[i][j] = phiomega1[j] + dt*(kphv1[j]+2*kphv2[j]+2*kphv3[j]+kphv4[j])/6
                THETA[i][j] = theta1[j] + dt*(kthx1[j]+2*kthx2[j]+2*kthx3[j]+kthx4[j])/6
                PHI[i][j] = phi1[j] + dt*(kphx1[j]+2*kphx2[j]+2*kphx3[j]+kphx4[j])/6
            theta1 = np.zeros(N)
            phi1 = np.zeros(N)
            omega1 = np.zeros(N)
            phiomega1 = np.zeros(N)
            alfa1 = np.zeros(N)
            phialfa1 = np.zeros(N)
            theta1 = THETA[i,:]
            phi1 = PHI[i,:]
            omega1 = OMEGA[i,:]
            phiomega1 = PHIOMEGA[i,:]
            alfa1, phialfa1 = angular_acceleration(N,theta1,phi1,omega1,phiomega1)
        return THETA,PHI,OMEGA,PHIOMEGA,t
    T,P,O,PO,vrijeme = N_Pendulum_RK4(N,t_uk,I)
    return T,P,O,PO,vrijeme

#rješavanje, redak ispod se unosi broj njihala i po potrebi se maknu skale s redaka koje crtaju putanje točkastih tijela i niti

broj_njihala = int(input("Unesite broj njihala: "))
t = 20
it = 20000
T,P,O,PO,t = N_Pendulum(broj_njihala,t,it) #t je ukupno vrijeme promatranja, it je broj iteracija, dt = t/it
theta1 = T[:,0]
phi1 = P[:,0]
omega1 = O[:,0]
phiomega1 = PO[:,0]
theta2 = T[:,1]
phi2 = P[:,1]
omega2 = O[:,1]
phiomega2 = PO[:,1]
theta3 = T[:,2]
phi3 = P[:,2]
omega3 = O[:,2]
phiomega3 = PO[:,2]
theta4 = T[:,3]
phi4 = P[:,3]
omega4 = O[:,3]
phiomega4 = PO[:,3]
theta5 = T[:,4]
phi5 = P[:,4]
omega5 = O[:,4]
phiomega5 = PO[:,4]
theta6 = T[:,5]
phi6 = P[:,5]
theta6 = T[:,5]
phi6 = P[:,5]
theta7 = T[:,6]
phi7 = P[:,6]
theta7 = T[:,6]
phi7 = P[:,6]
theta8 = T[:,7]
phi8 = P[:,7]
theta8 = T[:,7]
phi8 = P[:,7]
theta9 = T[:,8]
phi9 = P[:,8]
theta9 = T[:,8]
phi9 = P[:,8]
theta10 = T[:,9]
phi10 = P[:,9]
theta10 = T[:,9]
phi10 = P[:,9]
theta11 = T[:,10]
phi11 = P[:,10]
theta11 = T[:,10]
phi11 = P[:,10]
x1 = []
x2 = []
x3 = []
x4 = []
x5 = []
x6 = []
x7 = []
x8 = []
x9 = []
x10 = []
x11 = []
y1 = []
y2 = []
y3 = []
y4 = []
y5 = []
y6 = []
y7 = []
y8 = []
y9 = []
y10 = []
y11 = []
z1 = []
z2 = []
z3 = []
z4 = []
z5 = []
z6 = []
z7 = []
z8 = []
z9 = []
z10 = []
z11 = []
l = 0.5
for i in range(len(theta1)):
    x1.append(l*sin(theta1[i])*cos(phi1[i]))
    x2.append(x1[i] + l*sin(theta2[i])*cos(phi2[i]))
    x3.append(x2[i] + l*sin(theta3[i])*cos(phi3[i]))
    x4.append(x3[i] + l*sin(theta4[i])*cos(phi4[i]))
    x5.append(x4[i] + l*sin(theta5[i])*cos(phi5[i]))
    x6.append(x5[i] + l*sin(theta6[i])*cos(phi6[i]))
    x7.append(x6[i] + l*sin(theta7[i])*cos(phi7[i]))
    x8.append(x7[i] + l*sin(theta8[i])*cos(phi8[i]))
    x9.append(x8[i] + l*sin(theta9[i])*cos(phi9[i]))
    x10.append(x9[i] + l*sin(theta10[i])*cos(phi10[i]))
    x11.append(x10[i] + l*sin(theta11[i])*cos(phi11[i]))
    y1.append(l*sin(theta1[i])*sin(phi1[i]))
    y2.append(y1[i]+l*sin(theta2[i])*sin(phi2[i]))
    y3.append(y2[i]+l*sin(theta3[i])*sin(phi3[i]))
    y4.append(y3[i]+l*sin(theta4[i])*sin(phi4[i]))
    y5.append(y4[i]+l*sin(theta5[i])*sin(phi5[i]))
    y6.append(y5[i]+l*sin(theta6[i])*sin(phi6[i]))
    y7.append(y6[i]+l*sin(theta7[i])*sin(phi7[i]))
    y8.append(y7[i]+l*sin(theta8[i])*sin(phi8[i]))
    y9.append(y8[i]+l*sin(theta9[i])*sin(phi9[i]))
    y10.append(y9[i]+l*sin(theta10[i])*sin(phi10[i]))
    y11.append(y10[i]+l*sin(theta11[i])*sin(phi11[i]))
    z1.append(-l*cos(theta1[i]))
    z2.append(z1[i]-l*cos(theta2[i]))
    z3.append(z2[i]-l*cos(theta3[i]))
    z4.append(z3[i]-l*cos(theta4[i]))
    z5.append(z4[i]-l*cos(theta5[i]))
    z6.append(z5[i]-l*cos(theta6[i]))
    z7.append(z6[i]-l*cos(theta7[i]))
    z8.append(z7[i]-l*cos(theta8[i]))
    z9.append(z8[i]-l*cos(theta9[i]))
    z10.append(z9[i]-l*cos(theta10[i]))
    z11.append(z10[i]-l*cos(theta11[i]))
pivot = vector(0,0,0)
scene = canvas(title='Custom Resolution Example',
               width=1280,  # width in pixels
               height=1500,  # height in pixels
               background=color.black)
scene.up = vector(0,0,1)
scene.forward = vector(0,1,0)
bob1 = sphere(pos = vector(x1[0],y1[0],z1[0]), radius = 0.05, color = color.red, make_trail=False)
bob2 = sphere(pos = vector(x2[0],y2[0],z2[0]), radius = 0.05, color = color.green, make_trail=False)
bob3 = sphere(pos = vector(x3[0],y3[0],z3[0]), radius = 0.05, color = color.yellow, make_trail=False)
bob4 = sphere(pos = vector(x4[0],y4[0],z4[0]), radius = 0.05, color = color.red, make_trail=False)
bob5 = sphere(pos = vector(x5[0],y5[0],z5[0]), radius = 0.05, color = color.red, make_trail=False)
bob6 = sphere(pos = vector(x6[0],y6[0],z6[0]), radius = 0.05, color = color.red, make_trail=False)
bob7 = sphere(pos = vector(x7[0],y7[0],z7[0]), radius = 0.05, color = color.green, make_trail=False)
bob8 = sphere(pos = vector(x8[0],y8[0],z8[0]), radius = 0.05, color = color.yellow, make_trail=False)
bob9 = sphere(pos = vector(x9[0],y9[0],z9[0]), radius = 0.05, color = color.red, make_trail=False)
bob10 = sphere(pos = vector(x10[0],y10[0],z10[0]), radius = 0.05, color = color.red, make_trail=False)
bob11 = sphere(pos = vector(x11[0],y11[0],z11[0]), radius = 0.05, color = color.red, make_trail=False)
rod1 = cylinder(pos=pivot,axis=bob1.pos - pivot,radius=0.01,color=color.white)
rod2 = cylinder(pos=bob1.pos,axis=bob2.pos - bob1.pos,radius=0.01,color=color.white)
rod3 = cylinder(pos=bob2.pos,axis=bob3.pos - bob2.pos,radius=0.01,color=color.white)
rod4 = cylinder(pos=bob3.pos,axis=bob4.pos - bob3.pos,radius=0.01,color=color.white)
rod5 = cylinder(pos=bob4.pos,axis=bob5.pos - bob4.pos,radius=0.01,color=color.white)
rod6 = cylinder(pos=bob5.pos,axis=bob6.pos - bob5.pos,radius=0.01,color=color.white)
rod7 = cylinder(pos=bob6.pos,axis=bob7.pos - bob6.pos,radius=0.01,color=color.white)
rod8 = cylinder(pos=bob7.pos,axis=bob8.pos - bob7.pos,radius=0.01,color=color.white)
rod9 = cylinder(pos=bob8.pos,axis=bob9.pos - bob8.pos,radius=0.01,color=color.white)
rod10 = cylinder(pos=bob9.pos,axis=bob10.pos - bob9.pos,radius=0.01,color=color.white)
rod11 = cylinder(pos=bob10.pos,axis=bob11.pos - bob10.pos,radius=0.01,color=color.white)
for i in range(len(x1)):
    rate(300)
    bob1.pos = vector(x1[i],y1[i],z1[i])
    rod1.axis = bob1.pos - pivot
    bob2.pos = vector(x2[i],y2[i],z2[i])
    rod2.pos = bob1.pos
    rod2.axis = bob2.pos - bob1.pos
    bob3.pos = vector(x3[i],y3[i],z3[i])
    rod3.pos = bob2.pos
    rod3.axis = bob3.pos - bob2.pos
#    if i%1000 == 0:
#        scene.capture(f"frame_{i:04d}.png")
    bob4.pos = vector(x4[i],y4[i],z4[i])
    rod4.pos = bob3.pos
    rod4.axis = bob4.pos - bob3.pos
    bob5.pos = vector(x5[i],y5[i],z5[i])
    rod5.pos = bob4.pos
    rod5.axis = bob5.pos - bob4.pos
    bob6.pos = vector(x6[i],y6[i],z6[i])
    rod6.pos = bob5.pos
    rod6.axis = bob6.pos - bob5.pos
    bob7.pos = vector(x7[i],y7[i],z7[i])
    rod7.pos = bob6.pos
    rod7.axis = bob7.pos - bob6.pos
    bob8.pos = vector(x8[i],y8[i],z8[i])
    rod8.pos = bob7.pos
    rod8.axis = bob8.pos - bob7.pos
    bob9.pos = vector(x9[i],y9[i],z9[i])
    rod9.pos = bob8.pos
    rod9.axis = bob9.pos - bob8.pos
    bob10.pos = vector(x10[i],y10[i],z10[i])
    rod10.pos = bob9.pos
    rod10.axis = bob10.pos - bob9.pos
    bob11.pos = vector(x11[i],y11[i],z11[i])
    rod11.pos = bob10.pos
    rod11.axis = bob11.pos - bob10.pos
theta0 = theta1[0]
phi0 = phi1[0]
omega0 = omega1[0]
phiomega0 = phiomega1[0]
plt.subplot(2,2,1)
plt.plot(t, theta1, label=r"$\theta_1$(t)")
plt.plot(t, theta2, label=r"$\theta_2$(t)")
#plt.plot(t, theta3, label=r"$\theta_3$(t)")
plt.legend(loc="upper right")
plt.xlabel("t [s]",fontsize=15)
plt.ylabel(r"$\theta$ [rad]",fontsize=15)
plt.title(r"a) $\theta$,$t$ graf",fontsize=15)
plt.subplot(2,2,2)
plt.plot(t,omega1,label=r"$\dot{\theta}_1$(t)")
plt.plot(t,omega2,label=r"$\dot{\theta}_2$(t)")
#plt.plot(t,omega3,label=r"$\dot{\theta}_3$(t)")
plt.legend(loc="upper right")
plt.xlabel("t [s]",fontsize=15)
plt.ylabel(r"$\dot{\theta}$ [rad/s]",fontsize=15)
plt.title(r"b) $\dot{\theta}$,t graf",fontsize=15)
plt.subplot(2,2,3)
plt.plot(t, phi1, label=r"$\varphi_1$(t)")
plt.plot(t, phi2, label=r"$\varphi_2$(t)")
#plt.plot(t, phi3, label=r"$\varphi_3$(t)")
plt.legend(loc="upper right")
plt.xlabel("t [s]",fontsize=15)
plt.ylabel(r"$\varphi$ [rad]",fontsize=15)
plt.title(r"c) $\varphi$,$t$ graf",fontsize=15)
plt.subplot(2,2,4)
plt.plot(t, phiomega1, label=r"$\dot{\varphi}_1$(t)")
plt.plot(t, phiomega2, label=r"$\dot{\varphi}_2$(t)")
#plt.plot(t, phiomega3, label=r"$\dot{\varphi}_3$(t)")
plt.legend(loc="upper right")
plt.xlabel("t [s]",fontsize=15)
plt.ylabel(r"$\dot{\varphi}$ [rad/s]",fontsize=15)
plt.title(r"d) $\dot{\varphi}$,$t$ graf",fontsize=15)
plt.tight_layout()
plt.show()
theta00 = theta2[0]
#phi00 = phi2[0]
#omega00 = omega2[0]
#phiomega00 = phiomega2[0]
plt.subplot(2,2,1)
plt.plot(t, theta2)
plt.ylabel(r"$\theta_2$ [rad]")
plt.title(r"a) $\theta_2$,$t$ graf")
plt.subplot(2,2,2)
plt.plot(t,omega2)
plt.ylabel(r"$\dot{\theta}_2$ [rad/s]")
plt.title(r"b) $\dot{\theta}_2$,t graf")
plt.subplot(2,2,3)
plt.plot(t, phi2)
plt.xlabel("t [s]")
plt.ylabel(r"$\varphi_2$ [rad]")
plt.title(r"c) $\varphi_2$,$t$ graf")
plt.subplot(2,2,4)
plt.plot(t, phiomega2)
plt.xlabel("t [s]")
plt.ylabel(r"$\dot{\varphi}_2$ [rad/s]")
plt.title(r"d) $\dot{\varphi}_2$,$t$ graf")
plt.suptitle(r"3D četverostruko njihalo ($\theta_{20}$ = $\frac{\pi}{4}$, $\dot{\theta}_{20}$ = 1 $s^{-1}$, $\varphi_{20}$ = 0, $\dot{\varphi}_{20}$ = 5 $s^{-1}$)")
plt.show()
#theta00 = theta2[0]
#phi00 = phi2[0]
#omega00 = omega2[0]
#phiomega00 = phiomega2[0]
#plt.subplot(2,2,1)
#plt.plot(t, theta3)
#plt.ylabel(r"$\theta_3$ [rad]")
#plt.title(r"a) $\theta_3$,$t$ graf")
#plt.subplot(2,2,2)
#plt.plot(t,omega3)
#plt.ylabel(r"$\dot{\theta}_3$ [rad/s]")
#plt.title(r"b) $\dot{\theta}_3$,t graf")
#plt.subplot(2,2,3)
#plt.plot(t, phi3)
#plt.xlabel("t [s]")
#plt.ylabel(r"$\varphi_3$ [rad]")
#plt.title(r"c) $\varphi_3$,$t$ graf")
#plt.subplot(2,2,4)
#plt.plot(t, phiomega3)
#plt.xlabel("t [s]")
#plt.ylabel(r"$\dot{\varphi}_3$ [rad/s]")
#plt.title(r"d) $\dot{\varphi}_3$,$t$ graf")
#plt.suptitle(r"3D četverostruko njihalo ($\theta_{30}$ = $\frac{3\pi}{8}$, $\dot{\theta}_{30}$ = 1.5 $s^{-1}$, $\varphi_{30}$ = 0, $\dot{\varphi}_{30}$ = 6 $s^{-1}$)")
#plt.show()
#theta00 = theta2[0]
#phi00 = phi2[0]
#omega00 = omega2[0]
#phiomega00 = phiomega2[0]
#plt.subplot(2,2,1)
#plt.plot(t, theta4)
#plt.ylabel(r"$\theta_4$ [rad]")
#plt.title(r"a) $\theta_4$,$t$ graf")
#plt.subplot(2,2,2)
#plt.plot(t,omega4)
#plt.ylabel(r"$\dot{\theta}_4$ [rad/s]")
#plt.title(r"b) $\dot{\theta}_4$,t graf")
#plt.subplot(2,2,3)
#plt.plot(t, phi4)
#plt.xlabel("t [s]")
#plt.ylabel(r"$\varphi_4$ [rad]")
#plt.title(r"c) $\varphi_4$,$t$ graf")
#plt.subplot(2,2,4)
#plt.plot(t, phiomega4)
#plt.xlabel("t [s]")
#plt.ylabel(r"$\dot{\varphi}_4$ [rad/s]")
#plt.title(r"d) $\dot{\varphi}_4$,$t$ graf")
#plt.suptitle(r"3D četverostruko njihalo ($\theta_{40}$ = $\frac{\pi}{2}$, $\dot{\theta}_{40}$ = 2 $s^{-1}$, $\varphi_{40}$ = 0, $\dot{\varphi}_{40}$ = 7 $s^{-1}$)")
#plt.show()
#plt.plot(t, theta2)
#plt.xlabel("t [s]")
#plt.ylabel("θ2 [rad]") 
#plt.subplot(broj_njihala,2,4)
#plt.plot(t, phi2)
#plt.xlabel("t [s]")
#plt.ylabel("φ2 [rad]") 
#plt.subplot(broj_njihala,2,5)
#plt.plot(t, theta3)
#plt.xlabel("t [s]")
#plt.ylabel("θ3 [rad]") 
#plt.subplot(broj_njihala,2,6)
#plt.plot(t, phi3)
#plt.xlabel("t [s]")
#plt.ylabel("φ3 [rad]") 
#plt.show()
#plt.plot(t, theta4)
#plt.show()
#plt.plot(t, phi4)
#plt.show()
#plt.plot(t, theta5)
#plt.show()
#plt.plot(t, phi5)

