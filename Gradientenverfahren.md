# Inhaltsverzeichnis

- [Mathematische Formulierung](#mathematische-formulierung)
- [Least Squares](#least-squares)
- [Numerische Beispiele](#numerische-beispiele)

# Mathematische Formulierung
Die Grundlagen finden sich im Abschnitt zu 
[Optimierungsprobleme](https://github.com/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/wiki/Newton-Verfahren#optimierungsprobleme).
Wir formulieren das Abstiegsverfahren

$$
x_{k+1} = x_{k} + \alpha_{j}\,\nabla f(x_{k})
$$

mit der Armijo‑Schrittweite $\alpha_j$, die die Armijo‑Bedingung erfüllt

$$
f(x_k - \alpha_j \nabla f(x_k)) \le f(x_k) - c \cdot \alpha_j\,\lVert \nabla f(x_k)\rVert^2
$$

> Wir definieren $\varphi(\alpha) := f(x + \alpha \cdot s)$ und bezeichnen $a$ als Abstiegsrichtung in $x$, falls gilt 
> 
> $$
> \varphi'(\alpha) = \nabla f(x + \alpha \cdot s)^T \cdot s |_{\alpha = 0} = \varphi'(0) = \nabla f(x)^T \cdot s < 0
> $$
> 
> Wir suchen die Richtung $s$ des steilsten Abstiegs, d.h. $\min_{\lVert \nabla d \rVert = 1} \nabla f(x)^T \cdot d$ und erhalten als Lösung:
> 
> $$
> |\langle \nabla f(x), d \rangle | \leq \lVert \nabla f(x) \rVert \cdot \underbrace{\lVert d \rVert}_{= 1} = \lVert \nabla f(x) \rVert \Rightarrow \min_{\lVert {\color{red}d} \rVert = 1} \nabla f(x)^T \cdot \left[ {\color{red} - \frac{\nabla f(x)}{\lVert \nabla f(x) \rVert}} \right] = - \lVert \nabla f(x) \rVert 
> $$
> 
> Für die Abstiegsrichtung $s = -\nabla f(x)$ erhalten wir somit
> 
> $$
> \varphi(\alpha):= f \left(x - \alpha \cdot \nabla f(x) \right) \Rightarrow \varphi'(\alpha) = - \nabla f \left(x - \alpha \cdot \nabla f(x) \right)^T \cdot \nabla f(x) \Rightarrow \varphi'(0) =  - \nabla f(x)^T \cdot \nabla f(x)
> $$
> 
> Eine Taylorentwicklung von $\varphi$ liefert die Armijo-Bedingung für ein  < c <1$
> 
> $$
> \varphi(\alpha) = \varphi(0) - \alpha \cdot \varphi'(0) + \mathsf{O}(\alpha^2) \approx f(x) - \alpha \cdot \lVert \nabla f(x_k)\rVert^2 \Rightarrow f \left[ x - \alpha \cdot \nabla f(x) \right] \leq f(x) - c \cdot \alpha \cdot \lVert \nabla f(x_k)\rVert^2
> $$


Ein Template um das Gradientenvefahren an konkreten Funktionen auszuprobieren ist zu finden in [Gradientenverfahren.py](https://github.com/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/blob/main/Optimization/Gradientenverfahren.py)

## Erste Implementierung
Für allgemeine mathematische Probleme implementieren wir unser Verfahren mittels
```python
def steepestdescent(x,f,gradf):
    d = (-1)*gradf(x)
    N = 0
    x_min = x 
    while (norm(d) > EPSILON):
        d = (-1)*gradf(x_min)
        sigma = armijo(x_min,d,f,gradf) 
        x_min = x_min + sigma*d
        N = N+ 1
        if N > MAXIT:
            break
```

und nutzen die Schrittweitensteuerung mittels
```python
def armijo(x,d,f,gradf):
    sigma = 1.0 
    phi = GAMMA*gradf(x).dot(d)
    while (f((x+sigma*d)) > f(x)+ sigma*phi):
        sigma = BETA*sigma
    return sigma
```

# Least Squares

Wir betrachten nun die Anwendung als Parameterschätzung. Als Testumgebung sei die logistischen Gleichung 

$$
\frac{dx}{dt} = f(x(t)) = r \cdot x(t) \cdot \left(1 - \frac{K}{x(t)} \right), \quad x(0) = x_0
$$

und die gegebenen Messdaten $(t_i,x_i)$. Wir fassen die Parameter ${\color{red}\theta}=(x_0,r,K)$ zusammen und bezeichnen mit $x(t,{\color{red}\theta})$ die explizite Lösung der ODE. 
Ziel ist den Parameter ${\color{red}\theta}$ zu finden, der die Summe $\sum_{i=1}^{n} (x_i - x(t_i, {\color{red}\theta }))^2$ minimiert.

$$
\min_{{\color{red}\theta}} L({\color{red}\theta}) =
\min_{{\color{red}\theta}}
\sum_{i=1}^{n} (x_i - x(t_i, {\color{red}\theta }))^2 \Rightarrow \nabla L({\color{red}\theta }) = 2 \cdot \sum_{i=1}^{n} (x_i - x(t_i, {\color{red}\theta })) \cdot \frac{\partial x(t_i, {\color{red}\theta })}{\partial {\color{red}\theta}}
$$

Wir generieren uns folgende verrauschte Testdaten:

```python
import numpy as np
def logistische_funktion(t, r, K, x0):
    A = (K - x0) / x0
    return K / (1 + A * np.exp(-r * t))
num_test_data = 100
x0 , r , K = 1, 0.5, 10 
t_data = np.linspace(0,10, num_test_data) 
x = logistische_funktion(t_data, r, K, x0)
# Verrauschen der Daten 
x_data = x + np.random.normal(0,0.5, num_test_data) #Normalverteilung mit Erwartungswert 0 und std 0.5
data = np.column_stack((t_data, x_data))
np.savetxt('testdaten.csv', data, delimiter=',', header='t_data,x_data', comments='')
```

## Analytische Lösung der ODE

Für die analytische Lösung der ODE erhalten wir:

$$
\frac{dx}{dt} = r \cdot x(t) \cdot \left(1 - \frac{K}{x(t)} \right) \Rightarrow 
x(t,{\color{red}x_0, r,K}) 
= \frac{{\color{red}K}}{1 + \left(\frac{{\color{red}K} - {\color{red}x_0}}{{\color{red}x_0}}\right) e^{-{\color{red}r} \cdot t}}
$$

```python
def x_analytic(self, x0, r, K):
    A = (K - x0) / x0
    exp_arg = np.clip(-r*self.t_data, -50.0, 50.0)
    return K/(1 + A*np.exp(exp_arg))
```

Die partiellen Ableitungen der Funktion $f$ können explizit berechnet werden: $\left(A:= \frac{K - x_0}{x_0}\right)$

$$
\begin{align*}
\frac{\partial x}{\partial x_0} 
&= \frac{K \cdot e^{-r t} \cdot \frac{\partial A}{\partial x_0}}{(1 + A e^{-r t})^2} 
= \frac{-K^2 \cdot e^{-r t}}{x_0^2 (1 + A e^{-r t})^2} 
\\
\frac{\partial x}{\partial r} 
&= \frac{K \cdot A \cdot t \cdot e^{-r t}}{(1 + A e^{-r t})^2} 
\\
\frac{\partial x}{\partial K} 
&= \frac{1}{1 + A e^{-r t}} - \frac{K \cdot e^{-r t} \cdot \frac{1}{x_0}}{(1 + A e^{-r t})^2}
= \frac{1}{1 + A e^{-r t}} - \frac{K \cdot e^{-r t}}{x_0 (1 + A e^{-r t})^2}
\end{align*}
$$

```python
def dx_dx0(self,x0,r,K):
    A = (K - x0) / x0
    return (K**2 * np.exp(-r*self.t_data)) / (x0**2 * (1 + A * np.exp(-r*self.t_data))**2)

def dx_dr(self,x0,r,K):
    A = (K - x0) / x0
    return K * A * self.t_data * np.exp(-r*self.t_data) / (1 + A * np.exp(-r*self.t_data))**2

def dx_dK(self,x0,r,K):
    A = (K - x0) / x0
    term1 = 1/(1 + A * np.exp(-r*self.t_data))
    term2 = K * np.exp(-r*self.t_data) / (x0 * (1 + A * np.exp(-r*self.t_data))**2)
    return term1 - term2
```

Die mathematische Formulierung des Gradientenschrittes lautet:

$$
\begin{bmatrix}
x_0^{n+1}\\
r^{n+1}\\
K^{n+1}
\end{bmatrix}
=\begin{bmatrix} 
x_0^{n}\\
r^{n}\\
K^{n}
\end{bmatrix} - \alpha_{j}
\begin{bmatrix} 
L_{x_0}^{n}\\
L_{r}^{n}\\
L_{K}^{n}
\end{bmatrix}=\begin{bmatrix} 
x_0^{n}\\
r^{n}\\
K^{n}
\end{bmatrix} - \alpha_{j} \cdot \left[ 2 \sum_{i=1}^{n} (x_i - x(t_i,{\color{red}\theta}))) \right] \cdot
\begin{bmatrix} 
\partial_{x_{0}} x(t_i,{\color{red}\theta}) \\
\partial_{r} x(t_i,{\color{red}\theta})\\
\partial_{K} x(t_i,{\color{red}\theta})
\end{bmatrix}
$$

Eine simple Implementierung ohne Schrittweitensteuerung und Abbruchbedingung ist nachfolgend implementiert.
```python
# Schrittweite naiv
alpha = 1e-3
MAX_Iter = int(1e5)
start_x0 = 2.0
start_K = 12.0
start_r = 1.0
theta = np.array([start_x0, start_r, start_K])

def L(x0,r,k,t_data,x_data):
    simulate_x = x(t_data, r, k, x0)
    return np.sum((x_data - simulate_x)**2)

def gradL(x0,r,k,t_data,x_data):
    simulate_x = x(t_data, r, k, x0)
    residuals = x_data - simulate_x
    # Innere Ableitungen
    dL_dx0 = -2 * np.sum(residuals * dx_dx0(t_data, x0, k, r))
    dL_dK = -2 * np.sum(residuals * dx_dK(t_data, x0, k, r))
    dL_dr = -2 * np.sum(residuals * dx_dr(t_data, x0, k, r))
    return np.array([dL_dx0, dL_dr, dL_dK])

for i in range(MAX_Iter):
    #*theta = Entpacken der Parameter
    grad = gradL(*theta, t_data, x_data) 
    theta_new = theta - alpha * grad
```

## Numerische Lösung der ODE

Zur ODE $x'(t; {\color{red}\theta}) = f(t,x(t;{\color{red}\theta}))$ bezeichnen wir die Sensitivität bzgl. ${\color{red}\theta}$ als 
$S_{{\color{red}\theta}}(t) := \frac{\partial x}{\partial {\color{red}\theta}}$

$$
\frac{\partial}{\partial {\color{red}\theta}} \frac{dx}{dt} = \frac{\partial f}{\partial {\color{red}\theta}}  
\Rightarrow 
\frac{d}{dt} \frac{\partial x}{\partial {\color{red}\theta}}
= f_x \cdot \frac{\partial x}{\partial {\color{red}\theta}} + f_{{\color{red}\theta}}
\Rightarrow 
\frac{d}{dt} S_{{\color{red}\theta}} 
= f_x \cdot S_{{\color{red}\theta}}(t) + f_{{\color{red}\theta}} 
, \quad S_{{\color{red}\theta}}(t_0) = \frac{\partial x_0}{\partial {\color{red}\theta}}
$$

Ableitung der Systemdynamik $f$ nach dem Zustand ${\color{green}x}$

$$
\frac{\partial f}{\partial {\color{green}x}}(t, {\color{red}\theta}) 
= \frac{\partial}{\partial {\color{green}x}} \left[ r \cdot x(t) \cdot \left(1 - \frac{K}{x(t)} \right)  \right]
= r \cdot \left( 1 - \frac{x}{K} \right) - rx \cdot \frac{1}{K} = - \frac{2 {\color{red}r}}{{\color{red}K}} \cdot x(t,{\color{red}\theta}) + {\color{red}r}
$$

Wir nutzen das simple Eulerverfahren zur Diskretisierung unserer Differentialgleichungen:

$$
x(t+h)=x(t)+h \cdot x'(t)+\mathcal{O}(h^2) \approx x(t)+h \cdot f(t,x(t)) \Rightarrow x_{i+1}=x_{i}+h \cdot f(x_i)
$$

```python
def x_simulate(self, x0, r, K):
    x_simulated = np.zeros(self.Num_Steps)
    x_simulated[0] = x0 
    # Euler Verfahren: x' = r*x*(1-x/K) -> x_{n+1} = x_n + r*x_n*(1-x_n/K)*h
    for i in range(1, self.Num_Steps):
        x_simulated[i] = x_simulated[i-1] + r * x_simulated[i-1] * (1 - x_simulated[i-1]/K) * self.h
    return x_simulated

def S_x0(self,x0, r, K, x_grid):
    S_x0 = np.zeros(self.Num_Steps)
    S_x0[0] = 1.0
    # Euler Verfahren 
    for i in range(1, self.Num_Steps):
        S_x0[i] = S_x0[i-1] + (-2*r/K * x_grid[i-1] +r) * S_x0[i-1] * self.h
    return S_x0

def S_r(self,x0, r, K, x_grid):
    S_r = np.zeros(self.Num_Steps)
    S_r[0] = 0.0
    # Euler Verfahren 
    for i in range(1, self.Num_Steps):
        S_r[i] = S_r[i-1] + (-2*r/K * x_grid[i-1] +r) * S_r[i-1] * self.h + x_grid[i-1] * (1 - x_grid[i-1]/K) * self.h
    return S_r

def S_K(self,x0, r, K, x_grid):
    S_K = np.zeros(self.Num_Steps)
    S_K[0] = 0.0
    # Euler Verfahren 
    for i in range(1, self.Num_Steps):
        S_K[i] = S_K[i-1] + (-2*r/K * x_grid[i-1] +r) * S_K[i-1] * self.h + r/K**2 * x_grid[i-1]**2 * self.h
    return S_K
```

Berechnung der Loss-Function $L$ basierend auf den Messdaten $(t_i,x_i)$

$$
L({\color{red}\theta}) = \sum_{i=1}^n (x(t_i, {\color{red}\theta}) - x_{i})^2 
\Rightarrow 
\nabla L({\color{red}\theta}) 
= 2 \cdot \sum_{i=1}^n (x(t_i, {\color{red}\theta}) - x_{i}) \cdot S_{{\color{red}\theta}}(t_i)
$$

```python
def L(self, x0,r,K):
    x_values = self.x_simulate(x0, r, K)
    return np.sum((self.x_data - x_values)**2)
    
def gradL(self, x0,r,K):
    x_values = self.x_simulate(x0, r, K)
    residuals = self.x_data - x_values
    dL_dx0 = -2 * np.sum(residuals * self.S_x0(x0, r, K, x_values))
    dL_dr = -2 * np.sum(residuals * self.S_r(x0, r, K, x_values))
    dL_dK = -2 * np.sum(residuals * self.S_K(x0, r, K, x_values))
    return np.array([dL_dx0, dL_dr, dL_dK])
```

Die mathematische Formulierung des Gradientenschrittes lautet:

$$
\begin{bmatrix}
x_0^{n+1}\\
r^{n+1}\\
K^{n+1}
\end{bmatrix}
=\begin{bmatrix} 
x_0^{n}\\
r^{n}\\
K^{n}
\end{bmatrix} - \alpha_{j} \cdot \left[ 2 \sum_{i=1}^{n} (x_i - x(t_i,{\color{red}\theta}))) \right] \cdot
\begin{bmatrix} 
\partial_{x_{0}} S(t_i,{\color{red}\theta}) \\
\partial_{r} S(t_i,{\color{red}\theta})\\
\partial_{K} S(t_i,{\color{red}\theta})
\end{bmatrix}
$$

Wir nutzen nun die Implementierung des Verfahrens mit Armijo-Schrittweitensteuerung und Abbruchbedingung.

```python
def armijo_step(self, theta,grad, L,c=1e-4, beta=0.5):
    alpha = 1.0
    L_current = L(*theta)
    while True:
        theta_new = theta - alpha * grad
        L_new = L(*theta_new)
        if L_new < L_current - c * alpha * np.linalg.norm(grad)**2:
            break
        alpha = alpha * beta 
    return alpha

theta = initial_params.copy()
for i in range(MAX_ITER):
    grad = self.gradL(*theta) 
    alpha = self.armijo_step(theta, grad, self.L)
    if np.linalg.norm(grad) < TOL_GRAD:
        break
    theta_new = theta - alpha * grad
    if np.abs(self.L(*theta_new) - self.L(*theta)) < TOL_L:
        break
    theta = theta_new
    return theta
```
[Zum Ordner](https://github.com/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/tree/main/Optimization)

# Numerische Beispiele

Wir nutzen die verrauschten Testdaten und den Startvektor ${\color{orange}x_0 = 2.0, r=2.0, K=15.0}$. 
Wir sehen wie stark die Lösungsfunktion mit diesen Parametern von den Datenpunkten abweicht. Das Gradientenverfahren mittels der analytischen Lösung und der Sensitivitäten sehen wir im zweiten Plot. Das Gradientenverfahren mittels der analytischen Funktion ist hier sehr viel instabiler trotz der analytischen Lösung der ODE. 


<img width="543" height="413" alt="output1" src="https://github.com/user-attachments/assets/87cd9a65-4ad7-42e3-93e9-e67be7c1012e" />
<img width="543" height="413" alt="output2" src="https://github.com/user-attachments/assets/1d21408f-1215-4658-9de6-5df1f649005d" />

### Vergleich

Die wahren Parameter waren ${\color{red}x_0 = 1.0, r=0.5, K=10.0}$. Zur Berechnung der Loss-Function verwenden wir im Programm entweder die analytische Auswertung der ODE oder die Diskretisierung. Daher berechnen wir nachfolgend die Loss-Function der wahren Parameter mit der Methode die das Gradientenverfahren benutz hat. 

* Für das analytische Modell:

$$
\begin{align*}
{\color{red} x_0 = 1.0, r=0.5, K=10.0} &\Rightarrow L = {\color{red}19.57}
\\
{\color{green} x_0 = 1.318, r = 0.332, K = 15.0} &\Rightarrow L = {\color{green}57.4}
\end{align*}
$$

* Für das numerische Modell:

$$
\begin{align*}
{\color{red} x_0 = 1.0, r=0.5, K=10.0} &\Rightarrow L = {\color{red}19.988}
\\
{\color{blue}x_0 = 0.86, r = 0.568, K= 9.46} &\Rightarrow L = {\color{blue}19.69}
\end{align*}
$$

Die Dateien finden sich direkt im [Ordner Optimization](https://github.com/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/tree/main/Optimization)


