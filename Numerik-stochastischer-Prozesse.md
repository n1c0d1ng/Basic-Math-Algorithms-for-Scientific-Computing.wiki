# Inhaltsverzeichnis

- [Brownsche Bewegung](#brownsche-bewegung)
- [Spezielle SDEs](#spezielle-sdes)
- [Simulation von SDEs](#simulation-von-sdes)
- [Parameterschätzung bei SDEs](#parameterschätzung-bei-sdes)


# Brownsche Bewegung

Eine Brownsche Bewegung $(W_t)_{t \ge 0}$ ist ein stochastischer Prozess mit folgenden Eigenschaften:

*  $W_0 = 0$ fast sicher.
*  Für $0 \leq t_0 < t_1 < \dots < t_n$ sind die Zuwächse $W_{t_1} - W_{t_0},\; W_{t_2} - W_{t_1},\; \dots,\; W_{t_n} - W_{t_{n-1}}$ unabhängig.
*  Für $s > 0$ gilt $W_{t} - W_s \sim \mathcal{N}(0,t- s)$
*  Mit Wahrscheinlichkeit $1$ ist $t \mapsto W_t(\omega)$ stetig und nicht differenzierbar

### Quadratische Variation

Für einen Prozess $X_t$ auf dem Intervall $[0,T]$ ist die quadratische Variation definiert als:

$$
[X]_T := \lim_{n \to \infty} \sum_{i=0}^{n-1} \left( X_{t_{i+1}} - X_{t_i} \right)^2 , \quad 0 = t_0 < t_1 < \dots < t_n = T
$$

> Sei $f:[0,T] \to \mathbb{R}$ differenzierbar und deterministisch
> 
> $$
> \sum_{i=0}^{n-1} \left( \underbrace{f(t_{i+1}) -f(t_i)}_{f'(s_i) (t_{i+1} -t_i)} \right)^2 \leq \max_{s \in (0,T)} f'(s)^2 \cdot \sum_{i=0}^{n-1} >\left( \underbrace{ t_{i+1} -t_i}_{= \frac{T}{n}} \right)^2 = f'(s)^2 \cdot n \cdot \frac{T^2}{n^2} \rightarrow 0
> $$

Für die Quadratische Variation der Brownschen Bewegung gilt $[W_T]_T = T$ und wir schreiben $(dW_t)^2 = dt$.

> Es gilt mit dem Gesetz der großen Zahlen:
> 
> $$
> \sum_{i=0}^{n-1} \left( \underbrace{W_{\frac{(i+1)T}{n}} - W_{\frac{iT}{n}}}_{X_i \thicksim \textsf{N}\left(0, \frac{T}{n} \right)} \right)^2 =
> \sum_{i=0}^{n-1} \underbrace{X_i^2}_{Y_i} = n \cdot \left( \frac{1}{n} \sum_{i=0}^{n-1} Y_i \right) \rightarrow n \cdot \underbrace{\textsf{E}[Y_i]}_{\frac{T}{n}} = T
> $$

# Stochastische Integration

### Ito-Isommetrie

Sei $f:[0,\infty) \times \Omega \to \mathbb{R}$ eine Zufallsvariable, dann gilt  

$$
\begin{align*}
\mathsf{E}\left[ \int_{a}^{b} f_{t}(\omega) \mathrm{d}W_{t} \right] = 0 \quad \mathsf{E}\left[ \left(\int_{a}^{b} f_{t}(\omega) \mathrm{d}W_{t} \right)^{2} \right] = \int_{a}^{b} \mathsf{E}\left[ f_{t}(\omega)^{2} \right] dt
\end{align*}
$$

Im Fall $f:\mathbb{R} \to \mathbb{R}$ gilt $\int_{0}^{t} f(s) \mathrm{d}W_{s} \thicksim \mathsf{N} \left(0, \int_{0}^{t} f(s)^{2}  ds \right)$

Wir approximieren das Integral durch eine Summe über kleine Zeitschritte $\Delta t$:
> 
> $$
> \begin{align*}
> \int_0^T f(t) \, dW_t \approx \sum_{i=0}^{n-1} f(t_i) \cdot \Delta W_i, \quad \Delta W_i := W_{t_{i+1}} - W_{t_i} \sim \mathsf{N}(0, \Delta t := t_{i+1} - t_i)
> \end{align*}
> $$
> 
> Jetzt betrachten wir das Quadrat:
> 
> $$
> \begin{align*}
> \left( \sum_{i=0}^{n-1} f(t_i) \cdot \Delta W_i \right)^2
> = \sum_{i=0}^{n-1} f(t_i)^2 \cdot (\Delta W_i)^2 + \sum_{i \neq j} f(t_i) f(t_j) \cdot \Delta W_i \Delta W_j
> \end{align*}
> $$
> 
> Jetzt nehmen wir den Erwartungswert:
> 
> $$
> \begin{align*}
> \mathsf{E} \left[ \left( \sum_{i=0}^{n-1} f(t_i) \cdot \Delta W_i \right)^2 \right]
> = \sum_{i=0}^{n-1} f(t_i)^2 \cdot \Delta t 
> \approx \int_0^T f(t)^2 \, dt , 
> \quad \mathsf{E}[\Delta W_i \Delta W_j] = 0, \quad i \neq j
> \end{align*}
> $$

### Ito-Formel

Sei $X_{t}$ gegeben durch 

$$
\begin{align*}
\mathrm{d}X_t = \mu(t, X_t)\,\mathrm{d}t + \sigma(t, X_t)\,\mathrm{d}W_t \quad X_0 = x_0 ,  
\end{align*}
$$

dann gilt für jede differenzierbare Funktion $f:[0,\infty) \times \mathbb{R} \to \mathbb{R}$:

$$
\begin{align*}
\mathrm{d}f(t, X_t) = \left( \frac{\partial f}{\partial t} + \mu \frac{\partial f}{\partial x} + \frac{1}{2} \sigma^2 \frac{\partial^2 f}{\partial x^2} \right)\mathrm{d}t + \sigma \frac{\partial f}{\partial x} \,\mathrm{d}W_t
\end{align*}
$$

> Wir betrachten eine glatte Funktion $f(t, x)$ und wenden eine stochastische Taylorentwicklung bis zur zweiten Ordnung an:
> 
> $$
> \begin{align*}
> \mathrm{d}f(t, X_t) = \frac{\partial f}{\partial t}(t, X_t)\,\mathrm{d}t + \frac{\partial f}{\partial x}(t, X_t)\,\mathrm{d}X_t + \frac{1}{2} \frac{\partial^2 f}{\partial x^2}(t, X_t)\,(\mathrm{d}X_t)^2.
> \end{align*}
> $$
> 
> Einsetzen von $\mathrm{d}X_t$ ergibt:
> 
> $$
> \begin{align*}
> \mathrm{d}X_t = \mu\,\mathrm{d}t + \sigma\,\mathrm{d}W_t \quad \Rightarrow \quad (\mathrm{d}X_t)^2 = \mu^2\,(\mathrm{d}t)^2 + 2\mu\sigma\,\mathrm{d}t\,\mathrm{d}W_t + \sigma^2\,(\mathrm{d}W_t)^2.
> \end{align*}
> $$
> 
> Mit den stochastischen Rechenregeln
> 
> $$
> \begin{align*}
> (\mathrm{d}t)^2 = 0, \quad \mathrm{d}t\,\mathrm{d}W_t = 0, \quad (\mathrm{d}W_t)^2 = \mathrm{d}t \Rightarrow (\mathrm{d}X_t)^2 = \sigma^2\,\mathrm{d}t.
> \end{align*}
> $$


# Spezielle SDEs

## Geometrische Prozesse

Sei $X_t$ definiert durch

$$
dX_{t} =  a(t) \cdot X_{t} dt + b(t) \cdot X_{t} dW_t \quad X_0 = x_0
$$

Die explizite Lösung des Prozesses und der Erwartungswert sind gegeben durch:

$$
X_{t} = x_{0} \cdot \exp
\left( \int_{0}^{t} a(s) - \frac{b(s)^{2}}{2} ds \right) 
\cdot \exp\left(\int_{0}^{t}  b(s) \mathrm{d}W_{s}\right) 
\quad
\mathsf{E}
\left[ X_{t} \right] =  x_0 \exp\left(\int_0^t a(s) ds \right)
$$

> Wir setzen $f(x):= \log(x)$, dann gilt
> 
> $$
> f_t = 0, \quad f_x = \frac{1}{x} , \quad f_{xx} = -\frac{1}{x^2}
> $$
> 
> Die Ito-Formel liefert: $df = (f_t + \mu \cdot f_x + \frac{1}{2} \sigma^2 f_{xx}) dt + f_x \sigma dW_t$ mit $\mu = a(t) \cdot X_{t}$ und $\sigma = b(t) \cdot X_{t}$
> 
> $$
> \begin{align*}
> df(t,X_t) 
> &= f_{t} + \left[ {\color{green}\mu}(t,X_t)  f_{x} + \frac{1}{2} {\color{red}\sigma}(t,X_t) f_{xx} \right] dt  + {\color{red}\sigma}(t,X_t) f_{x} \mathrm{d}W_{t} \\
> d \log(X_t)
> &=
> \left[{\color{green}a(t) X(t)} \cdot \frac{1}{X_t} + \frac{1}{2} ({\color{red}b(t)X(t)})^2 \cdot \left(- \frac{1}{X_t^2} \right) \right] dt + {\color{red}b(t)X(t)} \cdot \frac{1}{X_t} dW_t \\
> \mathrm{d}\log(X_t) &= \left[ a(t) - \frac{1}{2} b(t)^2 \right] dt + b(t) dW_t \\
> \log(X_t) &= \log(x_0) + \int_0^t a(s) - \frac{1}{2} b(s)^2 ds + \int_0^t b(s) dW_s \\
> \Rightarrow X_t &= x_0 \cdot \exp\left[ \int_0^t a(s) - \frac{1}{2} b(s)^2 ds \right] \cdot \left[ \int_0^t b(s) dW_s \right]
> \end{align*}
> $$
> 
> Wir setzen $m(t):= \mathsf{E}\left[X_{t}\right]$ und schreiben die SDE in er Integraldarstellung und bilden den Erwartungswert:
> 
> $$
> X_t = x_0 + \int_0^t a(s) \cdot X_{s} ds + \int_0^t b(s) \cdot X_{s} dW_s 
> \Rightarrow
> \mathsf{E}\left[X_{t}\right] = x_0 + \int_0^t a(s) \cdot \mathsf{E}\left[X_{s}\right] ds 
> + 
> \mathsf{E}\left[ \int_0^t b(s) \cdot X_{s} dW_s \right]
> $$
> 
> Ableiten nach $t$ liefert mit $\mathsf{E}\left[ \int_0^t b(s) \cdot X_{s} dW_s \right] = 0$ aufgrund der Ito-Isomtrie die Formel für die Erwartungswertfunktion:
> 
> $$
> m'(t) = a(t) m(t) 
> \Rightarrow
> m(t) = m(0) \cdot \exp\left[\int_0^t a(s) ds \right]
> $$


## Lineare Prozesse

Sei $X_t$ ein Prozess gegeben durch die SDE:

$$
d X_t = {\color{blue}\alpha}(t) \cdot X_t + {\color{orange}\beta}(t) + {\color{red}\sigma}(t,W_t) dW_t , \quad X_0 = x_0
$$

Dann gilt die Formel:

$$
\begin{align*}
X_{t} 
= x_{0} e^{A(t)} + e^{A(t)} \cdot \left[ \int_{0}^{t} e^{-A(s)} {\color{orange}\beta}(s) ds +  \int_{0}^{t} e^{-A(s)} \cdot \{\color{red}\sigma}(s,W_s) \mathrm{d}W_{s} \right]
\quad 
A(t)=\int_{0}^{t} {\color{blue}\alpha}(s) ds
\end{align*}
$$

> Wir setzen $f(t,x):=x \cdot e^{-A(t)}$, dann gilt:
> 
> $$
> f_t = -f(t,x) \alpha(t), \quad f_x = e^{-A(t)}, \quad f_{xx}=0
> $$
> 
> Die Ito-Formel liefert: $df = (f_t + \mu \cdot f_x + \frac{1}{2} \sigma^2 f_{xx}) dt + f_x \sigma dW_t$ mit $\mu = \alpha \cdot X + \beta$:
> 
> $$
> \begin{align*}
> df(t,X_t) 
> &= f_{t} + {\color{green}\mu}(t,X_t)  f_{x}  dt  + {\color{red}\sigma}(t,W_t) f_{x} \mathrm{d}W_{t} \\
> X_t e^{-A(t)} 
> &= x_0 + \int_{0}^{t}  \underbrace{-X_s  e^{-A(s)} \alpha(s)}_{= f_t} +  {\color{green}\alpha(s) X_s} e^{-A(s)} + {\color{green}\beta(s)}  e^{-A(s)}  ds  + \int_{0}^{t} {\color{red}\sigma}(s,W_s) e^{-A(s)} \mathrm{d}W_{s}
> \end{align*}
> $$

# Simulation von SDEs

Wir bezeichnen im Folgenden $\Delta W_i := W_{t_{i+1}}-W_{t_i} \sim \mathsf{N}(0, \Delta t)$ und $\Delta t := t_{i+1}- t_i$ und wollen die SDE diskretisieren

$$
dX_t = \mu(t,X_t) dt + \sigma(t,X_t) dW_t
$$

## Euler-Maruyama-Verfahren

$$
X_{t_{i+1}} = X_{t_i} + \mu_i \cdot \Delta t + \sigma_i \cdot \Delta W_i
$$

> Anwendung der Taylorentwicklung auf $\sigma(t,X_t)$ liefert
> 
> $$
> \begin{align*}
> \int_{t_i}^{t_{i+1}} \sigma(t,X_t) \dW_t
> &= \int_{t_i}^{t_{i+1}} \sigma(t_i,X_{t_i}) + \sigma_t \Delta t + \sigma_x \Delta x \dW_t \\
> &= 
>  \int_{t_i}^{t_{i+1}} \sigma(t_i,X_{t_i}) + \sigma_t (t-t_i) \dW_t
>  +
>   \sigma_x  \int_{t_i}^{t_{i+1}} X_{t} - X_{t_{i}} \dW_t \\
> &= \sigma(t_i,X_{t_i}) \Delta W_i + \sigma_t \int_{t_i}^{t_{i+1}} (t-t_i) \dW_t + \sigma_x  \int_{t_i}^{t_{i+1}} X_{t} - X_{t_{i}} \dW_t
> \end{align*}
> $$
> 
> Weiter gilt für $X_t - X_{t_i}$:
> 
> $$
> \begin{align*}
> X_t - X_{t_i} \approx \mu(t_i, X_{t_i})(t - t_i) + \sigma(t_i, X_{t_i})(W_t - W_{t_i})
> \end{align*}
> $$

```python
import numpy as np
# Parameter
mu, sigma, S0, T, N = 0.5, 1.0, 1.0, 1.0, 10
dt = T / N
t = np.linspace(0, T, N+1)
Z = np.random.normal(0, 1, N)
dW = np.sqrt(dt) * Z

# Euler-Maruyama-Verfahren
S_euler = np.zeros(N+1)
S_euler[0] = S0
for i in range(1, N+1):
    S_euler[i] = S_euler[i-1] + mu * S_euler[i-1] * dt + sigma * S_euler[i-1] * dW[i-1]
```

## Milstein-Verfahren

$$
X_{t_{i+1}} 
= X_{t_i} + \mu_i \cdot \Delta t + \sigma_i \cdot \Delta W_i + {\color{red}\frac{1}{2} \sigma_i \cdot \partial_x \sigma_i \cdot \left((\Delta W_i)^2 - \Delta t \right)} 
$$

> Für das Itō-Integral gilt:
> 
> $$
> \begin{align*}
> \int_{t_i}^{t_{i+1}} (W_t - W_{t_i}) \, dW_t 
> &= \int_{t_i}^{t_{i+1}} W_t  \dW_t - W_{t_i} \int_{t_i}^{t_{i+1}} 1 \dW_t \\
> &= \frac{1}{2} \left[W_{t_{i+1}}^2 - W_{t_i}^2 + t_{i+1} - t_i \right] - W_{t_i} \cdot (W_{t_{i+1}} - W_{t_i}) \\
> &= \frac{1}{2} \left(\underbrace{ W_{t_{i+1}}^2 - 2 W_{t_i} \cdot W_{t_{i+1}} + W_{t_i}^2}_{(W_{t_{i+1}}^2 -  W_{t_i})^2 = (\Delta W_i)^2} \right) + \frac{1}{2} \cdot \left(\underbrace{t_{i+1} - t_i}_{\Delta t} \right) 
> \end{align*}
> $$
> 
> Anwendung der Itō-Formel auf $f(W_t) = W_t^2$ liefert 
> 
> $$
> \begin{align*}
> \mathrm{d}f(W_t) 
> =& 
> f'(W_t) \dW_t + \frac{1}{2} \underbrace{f''(W_t)}_{= 2} \underbrace{(\dW_t)^2}_{= \dt}  \Rightarrow W_t^2 = \int_0^t 2W_s \dW_s + \underbrace{\int_0^t 1 \ds}_{t} \\
> \Rightarrow 
> \int_a^b W_t \dW_t &= \frac{1}{2} W_b^2 - \frac{b}{2} - \frac{1}{2} W_a^2 + \frac{a}{2}
> = \frac{1}{2} \left[W_b^2 - W_a^2 + a -b \right]
> \end{align*}
> $$
> 
> Für den deterministischen Integranden gilt mit der Ito-Isometrie:
> 
> $$
> \begin{align*}
> \orange{Y_i} := \int_{t_i}^{t_{i+1}} (t - t_i) \dW_t \sim \mathcal{N}\left(0, \frac{1}{3} \Delta t^3 \right)
> \end{align*}
> $$
> 
> Wir erhalten somit
> 
> $$
> \begin{align*}
> \int_{t_i}^{t_{i+1}} \sigma(t,X_t) \dW_t 
> &= \sigma_i \Delta W_i + \sigma_t  \cdot \orange{Y_i} + \frac{\partial \sigma_i}{\partial x} \cdot \left[ \mu_i \cdot \orange{Y_i}  + \sigma_i \frac{1}{2}((\Delta W_i)^2 - \Delta t) \right] \\
> &\approx \sigma_i \Delta W_i + \rot{\frac{\partial \sigma_i}{\partial x} \cdot \sigma_i \frac{1}{2}((\Delta W_i)^2 - \Delta t)}, \quad (\Delta t \to 0)
> \end{align*}
> $$

```python
S_milstein = np.zeros(N+1)
S_milstein[0] = S0
for i in range(N):
    S_milstein[i+1] = (
        S_milstein[i]
        + mu * S_milstein[i] * dt
        + sigma * S_milstein[i] * dW[i]
        + (1/2) * sigma *  S_milstein[i] * sigma * (dW[i]**2 - dt)
    )
```


## Beispiel: Black Scholes Modell

Ein Aktienkurs $S_t$ folge der SDE:

$$
dS_t = r S_t dt + \sigma S_t dW_t, \quad S_0 = s_0
$$

Wir betrachten die Funktion $V(S,t)$, die den Preis einer europäischen Call-Option mit
Auszahlung $g(S_T)$ zum Zeitpunkt $T$ darstellt. 

$$
V(S,t) = \mathsf{E}\left[ e^{-r(T-t)} g(S_T) \mid S_t = S \right] = \mathsf{E}\left[ e^{-r(T-t)} \cdot \max(S_T -K, 0) \mid S_t = S \right]
$$

```python
import numpy as np
# M: Diskretisierungspunkte, N: Anzahl simulierter Pfade

def mc_call(S0, K, r, sigma, T, N=1e5):
    Z = np.random.normal(0, 1,int(N)) 
    ST = S0 * np.exp((r - 0.5*sigma**2)*T + sigma*np.sqrt(T)*Z)
    payoff = np.exp(-r*T) * np.maximum(ST - K, 0)
    return payoff.mean()

def mc_call_euler(S0, r, K, sigma, T, N=1e5, M=252):
    dt = T / int(M)
    S = np.zeros(M+1)
    payoff = np.zeros(int(N))
    S[0] = S0
    Z = np.random.normal(0, 1, (int(N), int(M))) 
    for i in range(int(N)): # für jeden Pfad
        for j in range(1, int(M)+1): # für jeden Zeitschritt
            S[j] = S[j-1] + r * S[j-1] * dt + sigma * S[j-1] * np.sqrt(dt) * Z[i,j-1]
        payoff[i] = np.exp(-r*T) * np.maximum(S[M] - K, 0)
    return payoff.mean()

# Beispiel:
preis = mc_call(S0=100, K=100, r=0.03, sigma=0.2, T=1.0, N=1e5)
print(f"Preis mittels expliziter Formel  ={preis:.4f}")

# Beispiel:
preis = mc_call_euler(S0=100, K=100, r=0.03, sigma=0.2, T=1.0, N=1e4)
print(f"Preis mittels Euler-Maruyama  ={preis:.4f}")
```

# Parameterschätzung bei SDEs

Wir betrachten die diskretisierte SDE $X_{i+1} = X_i - \lambda (X_i - \mu)\Delta t + \sigma \sqrt{\Delta t} \cdot \varepsilon_i$
mit $\varepsilon_i \sim \mathcal{N}(0,1)$


* Berechne die Inkremente $\Delta X_i$

* Gleichungen aufstellen

$$
Y_i := \frac{\Delta X_i}{\Delta t} = \underbrace{ -\lambda X_i + \lambda \mu}_{a \cdot X_i + b} + \underbrace{\frac{\sigma}{\sqrt{\Delta t}} \epsilon_i}_{\textsf{Fehler}}
$$

* Minimierung des quadratischen Fehlers

$$
\min_{a,b} \sum_{i=1}^n \left(Y_i - a X_i - b \right)^2 \Rightarrow  \mathbf{A}^T \mathbf{A} \begin{pmatrix} a \\ b \end{pmatrix} = \mathbf{A}^T \mathbf{Y} \quad 
\textbf{A} = 
\begin{pmatrix}
X_1 & 1 \\
X_2 & 1 \\
\vdots & \vdots \\
X_n & 1
\end{pmatrix}
\quad
\textbf{Y} =
\begin{pmatrix}
Y_1 \\
Y_2 \\
\vdots \\
Y_n
\end{pmatrix}
$$

* Wir erhalten somit

$$
\lambda = -a \quad \mu = \frac{b}{\lambda}
$$

```python
import numpy as np

# Parameter des OU-Prozesses
lambda_true = 1.5
mu_true = 2.0
sigma_true = 0.5
x0 = 1.5
dt = 0.01
n = 10000

# Simulation von dX = -lambda (X - mu) dt + sigma dW
np.random.seed(42)
X = np.zeros(n)
X[0] = x0
for i in range(1, n):
    drift = -lambda_true * (X[i-1] - mu_true) * dt
    diffusion = sigma_true * np.sqrt(dt) * np.random.randn()
    X[i] = X[i-1] + drift + diffusion

# X[1:] = [x1 x2 .. x(n-1)] x[:-1] = [x0 x1 .. xn]
dX = X[1:] - X[:-1]
Y = dX / dt     # Eine Komponente weniger als X
X_reg = X[:-1]  #Länge passt zu Y
A = np.column_stack([X_reg, np.ones_like(X_reg)]) # A= (x 1)
# Lösen des Normalengleichungssystems
a, b = np.linalg.solve(A.T @ A, A.T @ Y)  

# Rückrechnung der OU-Parameter
lambda_hat = -a
mu_hat = b / lambda_hat

# Ausgabe
print(f"Geschätzte Parameter:")
print(f"λ ≈ {lambda_hat:.4f}")
print(f"μ ≈ {mu_hat:.4f}")
```
