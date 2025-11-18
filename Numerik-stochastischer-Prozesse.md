# Inhaltsverzeichnis

- [Mathematische Formulierung](#mathematische-formulierung)
- [Spezielle SDEs](#spezielle-sdes)
- [Simulation von SDEs](#simulation-von-sdes)
- [Parameterschätzung bei SDEs](#parameterschätzung-bei-sdes)


# Mathematische Grundlagen

## Brownsche Bewegung

## Stochastische Integration

### Ito-Isommetrie

Sei $f:[0,\infty) \times \Omega \to \mathbb{R}$ eine Zufallsvariable, dann gilt  

$$
\begin{align*}
\mathsf{E}\left[ \int_{a}^{b} f_{t}(\omega) \mathrm{d}W_{t} \right] = 0 \quad \mathsf{E}\left[ \left(\int_{a}^{b} f_{t}(\omega) \mathrm{d}W_{t} \right)^{2} \right] = \int_{a}^{b} \mathsf{E}\left[ f_{t}(\omega)^{2} \right] dt
\end{align*}
$$

Im Fall $f:\mathbb{R} \to \mathbb{R}$ gilt $\int_{0}^{t} f(s) \mathrm{d}W_{s} \thicksim \mathsf{N} \left(0, \int_{0}^{t} f(s)^{2}  ds \right)$

### Beweis
Wir approximieren das Integral durch eine Summe über kleine Zeitschritte $\Delta t$:

$$
\begin{align*}
\int_0^T f(t) \, dW_t \approx \sum_{i=0}^{n-1} f(t_i) \cdot \Delta W_i, \quad \Delta W_i := W_{t_{i+1}} - W_{t_i} \sim \mathsf{N}(0, \Delta t := t_{i+1} - t_i)
\end{align*}
$$

Jetzt betrachten wir das Quadrat:

$$
\begin{align*}
\left( \sum_{i=0}^{n-1} f(t_i) \cdot \Delta W_i \right)^2
= \sum_{i=0}^{n-1} f(t_i)^2 \cdot (\Delta W_i)^2 + \sum_{i \neq j} f(t_i) f(t_j) \cdot \Delta W_i \Delta W_j
\end{align*}
$$

Jetzt nehmen wir den Erwartungswert:

$$
\begin{align*}
\mathsf{E} \left[ \left( \sum_{i=0}^{n-1} f(t_i) \cdot \Delta W_i \right)^2 \right]
= \sum_{i=0}^{n-1} f(t_i)^2 \cdot \Delta t 
\approx \int_0^T f(t)^2 \, dt , 
\quad \mathsf{E}[\Delta W_i \Delta W_j] = 0, \quad i \neq j
\end{align*}
$$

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

### Beweis:
Wir betrachten eine glatte Funktion $f(t, x)$ und wenden eine stochastische Taylorentwicklung bis zur zweiten Ordnung an:

$$
\begin{align*}
\mathrm{d}f(t, X_t) = \frac{\partial f}{\partial t}(t, X_t)\,\mathrm{d}t + \frac{\partial f}{\partial x}(t, X_t)\,\mathrm{d}X_t + \frac{1}{2} \frac{\partial^2 f}{\partial x^2}(t, X_t)\,(\mathrm{d}X_t)^2.
\end{align*}
$$

Einsetzen von $\mathrm{d}X_t$ ergibt:

$$
\begin{align*}
\mathrm{d}X_t = \mu\,\mathrm{d}t + \sigma\,\mathrm{d}W_t \quad \Rightarrow \quad (\mathrm{d}X_t)^2 = \mu^2\,(\mathrm{d}t)^2 + 2\mu\sigma\,\mathrm{d}t\,\mathrm{d}W_t + \sigma^2\,(\mathrm{d}W_t)^2.
\end{align*}
$$

Mit den stochastischen Rechenregeln

$$
\begin{align*}
(\mathrm{d}t)^2 = 0, \quad \mathrm{d}t\,\mathrm{d}W_t = 0, \quad (\mathrm{d}W_t)^2 = \mathrm{d}t \Rightarrow (\mathrm{d}X_t)^2 = \sigma^2\,\mathrm{d}t.
\end{align*}
$$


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

### Beweis

Wir setzen $f(x):= \log(x)$, dann gilt

$$
f_t = 0, \quad f_x = \frac{1}{x} , \quad f_{xx} = -\frac{1}{x^2}
$$

Die Ito-Formel liefert: $df = (f_t + \mu \cdot f_x + \frac{1}{2} \sigma^2 f_{xx}) dt + f_x \sigma dW_t$ mit $\mu = a(t) \cdot X_{t}$ und $\sigma = b(t) \cdot X_{t}$

$$
\begin{align*}
df(t,X_t) 
&= f_{t} + {\color{green}\mu}(t,X_t)  f_{x}  dt  + {\color{red}\sigma}(t,W_t) f_{x} \mathrm{d}W_{t} \\
d \log(X_t)
&=
\left[{\color{green}a(t) X(t)} \cdot \frac{1}{X_t} + \frac{1}{2} ({\color{red}b(t)X(t)})^2 \cdot \left(- \frac{1}{X_t^2} \right) \right] dt + {\color{red}b(t)X(t)} \cdot \frac{1}{X_t} dW_t \\
\mathrm{d}\log(X_t) &= \left[ a(t) - \frac{1}{2} b(t)^2 \right] dt + b(t) dW_t \\
\log(X_t) &= \log(x_0) + \int_0^t a(s) - \frac{1}{2} b(s)^2 ds + \int_0^t b(s) dW_s \\
\Rightarrow X_t &= x_0 \cdot \exp\left[ \int_0^t a(s) - \frac{1}{2} b(s)^2 ds \right] \cdot \left[ \int_0^t b(s) dW_s \right]
\end{align*}
$$

Wir setzen $m(t):= \mathsf{E}\left[X_{t}\right]$ und schreiben die SDE in er Integraldarstellung und bilden den Erwartungswert:

$$
X_t = x_0 + \int_0^t a(s) \cdot X_{s} ds + \int_0^t b(s) \cdot X_{s} dW_s 
\Rightarrow
\mathsf{E}\left[X_{t}\right] = x_0 + \int_0^t a(s) \cdot \mathsf{E}\left[X_{s}\right] ds 
+ 
\mathsf{E}\left[ \int_0^t b(s) \cdot X_{s} dW_s \right]
$$

Ableiten nach $t$ liefert mit $\mathsf{E}\left[ \int_0^t b(s) \cdot X_{s} dW_s \right] = 0$ aufgrund der Ito-Isomtrie die Formel für die Erwartungswertfunktion:

$$
m'(t) = a(t) m(t) 
\Rightarrow
m(t) = m(0) \cdot \exp\left[\int_0^t a(s) ds \right]
$$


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

### Beweis

Wir setzen $f(t,x):=x \cdot e^{-A(t)}$, dann gilt:

$$
f_t = -f(t,x) \alpha(t), \quad f_x = e^{-A(t)}, \quad f_{xx}=0
$$

Die Ito-Formel liefert: $df = (f_t + \mu \cdot f_x + \frac{1}{2} \sigma^2 f_{xx}) dt + f_x \sigma dW_t$ mit $\mu = \alpha \cdot X + \beta$:

$$
\begin{align*}
df(t,X_t) 
&= f_{t} + {\color{green}\mu}(t,X_t)  f_{x}  dt  + {\color{red}\sigma}(t,W_t) f_{x} \mathrm{d}W_{t} \\
X_t e^{-A(t)} 
&= x_0 + \int_{0}^{t}  \underbrace{-X_s  e^{-A(s)} \alpha(s)}_{= f_t} +  {\color{green}\alpha(s) X_s} e^{-A(s)} + {\color{green}\beta(s)}  e^{-A(s)}  ds  + \int_{0}^{t} {\color{red}\sigma}(s,W_s) e^{-A(s)} \mathrm{d}W_{s}
\end{align*}
$$

# Simulation von SDEs

## Euler-Maruyama-Verfahren

## Milstein-Verfahren

## Beispiel: Black Scholes Modell

# Parameterschätzung bei SDEs
