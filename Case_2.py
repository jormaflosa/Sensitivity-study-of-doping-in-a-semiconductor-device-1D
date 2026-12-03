import numpy as np
import matplotlib.pyplot as plt
import random

L0 = 1e-4           
N0 = 1e12           
T0 = 1e-10  

eps = 1.0536e-12    # Permitividad dieléctrica (As / V*cm)
e_charge = 1.6022e-19 # Carga elemental (As)
kB = 1.380649e-23   # Constante de Boltzmann (J/K)
T_kelvin = 300.0    # Temperatura (K)
UT = (kB*T_kelvin)/e_charge  # Voltaje térmico (~0.02585 V)
ni_fis = 9.65e9   # Concentración intrínseca (cm^-3)

coef_poisson=eps/(e_charge*N0*(L0**2))

# Parámetros de transporte físicos--adimensionalizados
mu_fis = 1.45e3     # cm^2 / (V*s)
D_fis = mu_fis * UT # ~37.48 cm^2 / s

mu_adim = mu_fis*T0/(L0**2)  
D_adim = D_fis*T0/(L0**2)    


def nd(x,delta):
    n=1000*(2*x**2-2*x+1)
    return (1+delta)*n



def mu(x, delta):
    return mu_adim

def D(x, delta):
    return D_adim

def iphi(x, delta=0.0):
    n_borde_fis=N0*nd(x, delta)
    return UT*np.log(n_borde_fis / ni_fis)

def dphi(t_adim, delta=0.0):
    t_fis=t_adim*T0
    return iphi(1.0, delta)-0.5*np.sin((np.pi*t_fis)/1e-10)

def f(x,t):
    f=0
    return f

def g(x,t,delta):
    g=nd(x,delta)
    return g

def N(n):
    N=coef_poisson*(np.diag(np.full(n-1,2))-np.diag(np.ones(n-2),1)-np.diag(np.ones(n-2),-1))
    return N

def r1(t,h,n,u_0,u_1,m,delta):
    x_i=h
    if t==0:
        j=0
        m=np.zeros((n-1,1))
        while j < n-1:
            m[j] = nd(x_i,delta)
            x_i=x_i+h
            j=j+1
    x_i=h
    r=np.zeros((n-1,1))
    i=0
    while i < n-1:
        carga=(g(x_i,t,delta)-m[i])*(h**2)
        if i==0:
            r[i]=carga+coef_poisson*u_0
        elif i == n-2:
            r[i]=carga+coef_poisson*u_1
        else:
            r[i]=carga
        i=i+1
        x_i=x_i+h
    return r

def qmas(h,m,i):
    q=(m[i+1]-m[i])/h
    return float(q.item())

def qmen(h,m,i):
    q=(m[i]-m[i-1])/h
    return float(q.item())

def B(l,n,s,h,delta):  
    x_i=h  
    i=1
    B=np.empty((0, n-1))
    while i<=n-1:
        a=mu(x_i+h/2,delta)*((qmas(h,s,i)/2)-((abs(qmas(h,s,i)))/2))
        b=mu(x_i+h/2,delta)*((qmas(h,s,i)/2)+((abs(qmas(h,s,i)))/2))
        c=mu(x_i-h/2,delta)*((qmen(h,s,i)/2)-((abs(qmen(h,s,i)))/2))
        d=mu(x_i-h/2,delta)*((qmen(h,s,i)/2)+((abs(qmen(h,s,i)))/2))
        A=[]
        j=1
        while j<=n-1:
            if j==i:
                A.append(((h**2)/l)+(h*b-h*c)+D(x_i,delta)+D(x_i,delta))
            elif j==i+1:
                A.append(h*a-D(x_i,delta))
            elif j>i+1:
                A.append(0)
            elif j==i-1:
                A.append(-h*d-D(x_i,delta))
            elif j<i-1:
                A.append(0)
            j=j+1
        i=i+1
        x_i=x_i+h
        B = np.vstack([B, A])
    return(B)

def r2(t,h,l,n,m,u_0,u_1,s,delta):
    x_i=h
    if t==tiempos[1]:
        j=0
        m=np.zeros((n-1,1))
        while j<n-1:
            m[j]=nd(x_i,delta)
            x_i=x_i+h
            j=j+1
    x_i=h
    r=np.zeros((n-1,1))
    i=0
    while i<n-1:
        d=mu(x_i-h/2,delta)*((qmen(h,s,i+1)/2)+((abs(qmen(h,s,i+1)))/2))
        a=mu(x_i+h/2,delta)*((qmas(h,s,i+1)/2)-((abs(qmas(h,s,i+1)))/2))
        if i==0:
            r[i]=(h**2)*(f(x_i,t)+m[i]*((1)/l))+(u_0*((h*d)+D(x_i,delta)))
        elif i==n-2:
            r[i]=(h**2)*(f(x_i,t)+m[i]*((1)/l))+u_1*(D(x_i,delta)-h*a)
        else:
            r[i]=(h**2)*(f(x_i,t)+m[i]*((1)/l))
        i=i+1
        x_i=x_i+h
    return r


def DD(p,n,u_0,u_1):
    A=np.zeros((n+1,1))
    A[0,0]=u_0
    A[n,0]=u_1
    i=1
    while i<=n-1:
        A[i,0]=p[i-1,0]
        i=i+1
    return(A)

#Parametros usados en el artículo
#delta=[-0.2059610072254993, -0.1737729067748575, -0.11807438854519117, -0.09401275856316466, -0.08862029063198051, -0.08061529471145845, -0.06873709630622893, -0.044049672872329054, 
# -0.04073975983104569, -0.028509666425102012, -0.024013706339449478, -0.016451293056769633, -0.011255298884582201, -0.011086763657356596, -0.00996208812805984, -0.003683086237646306, 
# 0, 0.0036793689742616953, 0.013690839532653707, 0.023779881009332468, 0.02667155115530472, 0.0355831739500238, 0.04231172475137438, 0.044028859554038347, 0.044462993232529294, 
# 0.0640069569545167, 0.06559169779016658, 0.07316197077541005, 0.0777501943618572, 0.09573777397221221, 0.09611983200815938, 0.09968566922120366, 0.1004914301788209, 0.10604810288641187, 
# 0.10804854504958837, 0.11237603360102214, 0.11546967315822432, 0.11558075881261927, 0.11820820865206372, 0.1255794646778607, 0.12817832978191715, 0.14897786767528018]

delta=[]
for a in range(41):
    delta.append(0.1*random.normalvariate(0, 1))
n=int(input("Número de divisiones: "))
print(f"El número de nodos es: {n+1}")
x_nodos=np.linspace(0, 1, n+1)
h=1/n
Tf=0.1
l=1/n
k=int(Tf/l)
j=1
tiempos = [j*l for j in range(k+1)]
historial_soluciones1 = []
historial_soluciones2 = []
fig, axs = plt.subplots(1, 3, figsize=(18, 5))
#Tabla comparativa
#delta=[0.1]
delta.append(0)
delta=sorted(delta)
print(delta)
#Solución 
for v in delta:
    eta_0=nd(0.0, v)
    eta_1=nd(1.0, v)
    phi_0=iphi(0.0, v)
    #Solver
    j=0
    while j<np.size(tiempos)-1:
        phi_1 = dphi(tiempos[j], v)
        if j==0:
            p=np.linalg.solve(N(n),r1(0,h,n,phi_0,phi_1,0,v))
            s=DD(p,n,phi_0,phi_1)
            e=np.linalg.solve(B(l,n,s,h,v),r2(tiempos[1],h,l,n,0,eta_0,eta_1,s,v))
            w=DD(e,n,eta_0,eta_1)
        else:
            p=np.linalg.solve(N(n),r1(tiempos[j],h,n,phi_0,phi_1,e,v))
            s=DD(p,n,phi_0,phi_1)
            e=np.linalg.solve(B(l,n,s,h,v),r2(tiempos[j+1],h,l,n,e,eta_0,eta_1,s,v))
            w=DD(e,n,eta_0,eta_1)
        j=j+1
    phi_1=dphi(tiempos[j],v)
    p=np.linalg.solve(N(n),r1(tiempos[j],h,n,phi_0,phi_1,e,v))
    s=DD(p,n,phi_0,phi_1)
    i=0
    E=np.zeros((n+1,1))
    E[i,0]=(-(-3*s[i]+4*s[i+1]-s[i+2])/(2*h)).item()
    i=1
    while i<np.size(s)-1:
        E[i,0]=(-(s[i+1]-s[i])/h).item()
        i=i+1
    E[i,0]=(-(3*s[i]-4*s[i-1]+s[i-2])/(2*h)).item()

    if v==0:
        solucion_original1=w
        solucion_original2=s
        campoe=E
    else:
        axs[0].plot(x_nodos, w, color='blue', label=f"Solución númerica de etha en delta={v}")
        axs[1].plot(x_nodos, s, color='blue', label=f"Solución númerica de phi en delta={v}")
        axs[2].plot(x_nodos, E, color='blue', label=f"Solución númerica de E en delta={v}")
    historial_soluciones1.append(w.copy())
    historial_soluciones2.append(s.copy())

axs[0].plot(x_nodos, solucion_original1, color='red', linewidth=2)
axs[1].plot(x_nodos, solucion_original2, color='red', linewidth=2)
axs[2].plot(x_nodos, campoe, color='red', linewidth=2)

axs[0].set_title(r'Solución $\eta$')
axs[0].set_xlabel(r'$x$ ($\mu$m)')
axs[0].set_ylabel(r'$\eta$ ($10^{12}$ cm$^{-3}$)')
axs[0].grid(True)

axs[1].set_title(r'Solución $\varphi$')
axs[1].set_xlabel(r'$x$ ($\mu$m)')
axs[1].set_ylabel(r'$\varphi$ (V)')
axs[1].grid(True)

axs[2].set_title(r'Solución $E$')
axs[2].set_xlabel(r'$x$ ($\mu$m)')
axs[2].set_ylabel(r'$E$ (V/$\mu$m)')
axs[2].grid(True)

historial_errores = []
for v in historial_soluciones1:
    numerador = np.linalg.norm(v-solucion_original1)
    denominador = np.linalg.norm(solucion_original1)
    error_actual_eta= numerador / denominador
    historial_errores.append(error_actual_eta)
plt.figure()
plt.plot(delta, historial_errores, '-o', color='blue', label='Error relativo de eta')
plt.xlabel('Magnitud de la perturbación ($\delta$)')
plt.ylabel('Error relativo $\eta$')
plt.title('Sensibilidad del sistema ante perturbaciones')
plt.grid(True)  

historial_errores2=[]
for v in historial_soluciones2:
    numerador = np.linalg.norm(v-solucion_original2)
    denominador = np.linalg.norm(solucion_original2)
    error_actual_eta= numerador / denominador
    historial_errores2.append(error_actual_eta)
plt.figure()
plt.plot(delta, historial_errores2, '-o', color='blue', label='Error relativo de phi')
plt.xlabel('Magnitud de la perturbación ($\delta$)')
plt.ylabel('Error relativo $\phi$')
plt.title('Sensibilidad del sistema ante perturbaciones')
plt.grid(True)  

    
    
    
plt.tight_layout()
plt.show()