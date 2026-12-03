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
UT = (kB*T_kelvin)/e_charge  # Voltaje térmico (~0.025 V)
ni_fis = 1e10   # Concentración intrínseca (cm^-3)

coef_poisson=eps/(e_charge*N0*(L0**2))

# Parámetros de transporte físicos--adimensionalizados
mu_fis = 1e3     # cm^2 / (V*s)
D_fis = mu_fis * UT # ~37.48 cm^2 / s

mu_adim = mu_fis*T0/(L0**2)  
D_adim = D_fis*T0/(L0**2)    




def nd(x,delta):
    n_min = 10   # Región de baja concentración (fondo del canal)
    n_max = 100  # Región de alta concentración en los contactos (cm^-3)
    # Transición suave en el centro (x = 0.5)
    sigma = 0.05
    n = n_min + (n_max - n_min) * 0.5 * (1 + np.tanh((x - 0.5) / sigma))
    return (1+delta)*n


def mu(x, delta):
    return mu_adim

def D(x, delta):
    return D_adim

def iphi(x, delta=0.0):
    n_borde_fis=N0*nd(x, delta)
    return UT*np.log(n_borde_fis / ni_fis)

def dphi(x, delta=0.0):
    return iphi(1.0)+0.3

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
        while j<n-1:
            m[j]=nd(x_i,delta)
            x_i=x_i+h
            j=j+1
    x_i=h
    r=np.zeros((n-1,1))
    i=0
    while i<n-1:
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
#delta=[-0.21641862551228075, -0.12317801575372295, -0.11573646636830658, -0.1148412955586212, -0.09238547624506233, -0.08882341708764563, -0.08542258187206085, -0.08049018285585698, 
# -0.06730060528874746, -0.05398139527532858, -0.04567790626709868, -0.039320267608230125, -0.03288246016153858, -0.0314699105217718, -0.009372746690111204, -0.005070158619971385, 
# -0.003833920611335092, 0, 0.00929308902367171, 0.023609356406675792, 0.025179963834828362, 0.02927337003782529, 0.0353457920679987, 0.03946879740773019, 0.044532210814721, 
# 0.048084730324546826, 0.04836751994358455, 0.06310494976762614, 0.06314410808899427, 0.06465600662480825, 0.07434099739087695, 0.08044557740399377, 0.0857035808081977, 0.10400453107256656, 
# 0.10901214659487352, 0.12029453355916529, 0.1316873845358073, 0.168670850497798, 0.18436411286935298, 0.19278557228519816, 0.19396262686161483, 0.3231242453786114]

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
    eta_0=nd(0.0, 0)
    eta_1=nd(1.0, 0)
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