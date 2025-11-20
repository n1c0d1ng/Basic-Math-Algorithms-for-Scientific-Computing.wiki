# Inhaltsverzeichnis

- [Mathematische Formulierung](#mathematische-formulierung)
- [Anfangswertprobleme](#Anfangswertprobleme)
- [Randwertprobleme](#randwertprobleme)
- [Numerische Beispiele](#numerische-beispiele)

# Gewöhnliche Differentialgleichungen


## Gleichungen 1. Ordnung

Wir bezeichnen eine Gleichung der Form $F(t,x(t), x'(t)) = 0$ als eine Differentialgleichung 1. Ordnung. Falls sich die Gleichung nach $x'(t)$ auflösen lässt handelt es sich um eine explizite Differentialgleichung und wir schreiben 

$$
f:[t_0, \infty) \times \mathbb{R} \to \mathbb{R} \quad  \frac{d x(t)}{dt} = f(t, x(t))
$$

### Lineare Gleichungen

Die Lösung einer linearer Gleichung $x'(t) = a(t) x(t) + b(t)$ mit $x({\color{green}t_0}) = x_{0}$ ist gegeben durch

$$
x(t) = x_{0} \cdot e^{{\color{red}A}(t)} + e^{{\color{red}A}(t)} \cdot \int_{{\color{green}t_0}}^{t} b(s) \cdot e^{-{\color{red}A}(s)} ds 
\quad
{\color{red}A}(t) = \int_{{\color{green}t_0}}^t a(s) ds
$$


> Für den homogenen Fall $b(t) = 0$ erhalten wir
> 
> $$
> x'(t) = a(t) \cdot x(t) \Rightarrow x(t) = C \cdot e^{A(t)}, \quad C \in \mathbb{R}
> $$
> 
> Um eine spezielle Lösung der inhomogenen Gleichung zu erhalten verwenden wir den Ansatz $x(t) = C(t)e^{A(t)}$. Mit der Produktregel erhalten wir
> 
> $$
> x'(t) = C'(t) \cdot e^{A(t)} + C(t) \cdot A'(t) \cdot e^{A(t)} = \underbrace{C'(t) \cdot e^{A(t)}}_{= b(t)} +  a(t) \cdot \underbrace{C(t) \cdot e^{A(t)}}_{= x(t)} \Rightarrow C'(t) = b(t) \cdot e^{-A(t)}
> $$
> 
> Integration liefert die Lösung für $C(t)$
> 
> $$
> C(t) - C(t_0) = \int_{t_0}^{t} b(s) \cdot e^{-A(s)} ds
> $$
> 
> Da wir nur eine spezielle Lösung suchen setzen wir $C(t_0) = 0$. Wir erhalten $x(t)$ als Summe der homogenen und der speziellen Lösung
> 
> $$
> x(t) = x_0 \cdot e^{A(t)} + e^{A(t)} \cdot \int_{t_0}^{t} b(s) \cdot e^{-A(s)} ds 
> $$

### Trennbare Gleichungen

Wir bezeichnen Gleichung $x'(t) = f(t,x(t)) = g(x(t)) \cdot h(t)$ als trennbar. Die Lösung ist gegeben durch die Integration

$$
\frac{dx}{dt} = g(x)h(t) \Rightarrow \int \frac{dx}{g(x)} = \int h(t) dt 
$$

> Wir betrachten das Anfangswertproblem $x'(t) = t \cdot x(t)$, $x({\color{green}0}) = 1$. Die Gleichung ist trennbar und wir schreiben $x'(t) = \frac{dx}{dt}$
> 
> $$
> x'(t) = \frac{dx}{dt} = t \cdot x \Rightarrow \int \frac{dx}{x} = \int t dt \Rightarrow \log(x) = \frac{1}{2} t^2 + C \Rightarrow x(t) = e^C \cdot e^{\frac{1}{2} t^2} \Rightarrow x({\color{green}0}) = e^C \cdot e^{{\color{green}0}} = 1 \Rightarrow e^C = 1
> $$


## Gleichungen 2. Ordnung

Wir bezeichnen die Gleichung als linear, falls gilt $x''(t) = p(t) x'(t) + q(t) x(t) + r(t)$.

### Autonome Gleichungen

Wir bezeichnen die lineare Gleichung $x''(t) = f(x(t),x'(t)) = p x'(t) + q x(t) + r \quad p,q, r \in \mathbb{R}$ als autonome Gleichung.


Die Lösung der homogenen Gleichung

$$
\begin{align*}
x''(t) - p x'(t) - q x(t) = 0
\end{align*}
$$

ist gegeben durch

$$
\begin{align*}
\lambda^2  - &p \lambda - q = 0 \Rightarrow \lambda_{\rot{1},\blau{2}} = \frac{p}{2} \pm \sqrt{\left(\frac{p}{2}\right)^2 +q} \\
x(t) &= 
C_{1} \cdot  \rot{e^{\lambda_{1} \cdot t}} + C_{2} \cdot \left[ \underbrace{\blau{e^{\lambda_{2} \cdot t}}}_{\textsf{falls } \lambda_1 \neq \lambda_2} + \underbrace{\blau{t \cdot e^{\lambda_{2} \cdot t}}}_{\textsf{falls } \lambda_1 = \lambda_2} \right]
\end{align*}
$$

Seien $\rot{x_1}, \blau{x_2}$ die Lösungen der homogenen Gleichung, dann ist die Lösung der inhomogenen Gleichung

$$
\begin{align*}
x''(t) - p x'(t) - q x(t) = \dunkelgelb{r(t)}
\end{align*}
$$

gegeben durch 

$$
\begin{align*}
x(t) 
&= C_1 \rot{x_1}(t) + C_2 \blau{x_2}(t) + \rot{x_{1}}(t) \cdot \int \frac{-x_{2}(t) \cdot \dunkelgelb{r(t)}}{W(t)} \dt + \blau{x_{2}}(t) \int \frac{x_{1}(t) \cdot \dunkelgelb{r(t)}}{W(t)} \dt \\
W(t) 
&= x_{1}(t)x_{2}'(t) - x_{2}(t)x_{1}'(t)
\end{align*}
$$

### Reduzierbare Gleichungen

Wir bezeichnen die lineare Gleichung $x''(t) = f(t,x'(t)) = p(t) x'(t)  + r(t)$ als reduzierbare Gleichung. 
Die Lösung der Gleichung

$$
x''(t) = p(t) x'(t)  + r(t), \quad x(t_0) = x_0, x'(t_0) = y_0
$$

ist gegeben durch die Substitution $y(t) = x'(t)$

$$
\begin{align*}
y'(t) &= \lila{p}(t)y(t) + r(t) \Rightarrow 
y(t) = y_0 e^{\lila{P}(t)}  + e^{\lila{P}(t)} \int_{t_0}^t e^{-\lila{P}(s)} \cdot r(s) \ds \\
x'(t) &= y(t) \Rightarrow 
x(t) = x_0 + \int_{t_0}^t y(s) \ds
\end{align*}
$$

### Variationsprobleme

Wir bezeichnen die lineare Gleichung $x''(t) = f(t,x(t)) = q(t) x(t) + r(t)$ als konservative Gleichung. Die Lösung ist die Lösung des Optimierungsproblems

$$
x(t) = argmin_{x} \int_{t_0}^{t_f} \frac{1}{2} x'(t)^2 - \frac{1}{2}q(t)x(t)^2 + r(t)x(t) dt 
$$

Sei $J:C^{2}([a,b])  \to \mathbb{R}$ ein Funktional ($C^{2}([t_0,t_f])$ ist der Raum der zweimal differenzierbaren Funktionen) 

$$
J[x(t)] =  \int_{t_0}^{t_f} F(t,x(t),x'(t)) \dt 
$$

Sei $x^*(t)$ die Funktion die das Funktional $J$ minimiert

$$
x^* (t) = \textsf{argmin } J[x(t)] 
$$

dann bezeichnen wir $x^*$ als Minimum von $J$.


$$
J[x(t)] = \int_{t_0}^{t_f} L(t,x(t),x'(t)) \mathrm{d}t
$$

weiter besitzt $J$ ein Extremum in $x^*$ so erfüllt es die folgende Gleichung

$$
\nabla J[x(t)] = \frac{\partial L}{\partial x} - \frac{\mathrm{d}}{\mathrm{d}t} \frac{\partial L}{\partial x'} = 0
$$

### Nichtlineare Gleichungen

Wir betrachten die autonome Gleichung

$$
x''(t) = f(x(t),x'(t)) = f_1(\hellblau{x}(t)) \cdot f_2 (\dunkelgelb{x'}(t))
$$

dann gilt mit $x'(t) = z(x(t))$  

$$
\begin{align*}
\underbrace{\frac{\mathrm{d}z}{\dx} \cdot \rot{\frac{\mathrm{d}x}{\dt}}}_{\frac{\mathrm{d}}{\dt} z(x(t))} &= \underbrace{f_1(x(t)) \cdot f_2 (\gruen{x'(t)})}_{f(x(t),x'(t))}   
\Rightarrow 
\int \frac{\rot{z}}{f_2 (\gruen{z})} \dz = \int f_1 (x) \dx
\end{align*}
$$


> Wir betrachten folgendes Anfangswertproblem
> 
> $$
> x''(t) = - \frac{1}{5} \cdot \frac{x'(t)^{2}}{x(t)}, \quad x(0) =x'(0) = 1
> $$
> 
> Durch die Substitution $z(x(t)) =x'(t)$ erhalten wir 
> 
> $$
> \begin{align*}
> z'(x(t)) \cdot x'(t) 	&=  - \frac{1}{5} \cdot \frac{z(x(t))^{2}}{x(t)} \\
> \frac{\dz}{\dx} \cdot z	&= - \frac{1}{5} \cdot \frac{z^2}{x} \Rightarrow \frac{1}{z} \dz = -\frac{1}{5} \cdot \frac{1}{x} \dx
> \end{align*}
> $$
> 
> Integration der Gleichung  liefert
> 
> $$
> \begin{align*}
> \int \frac{1}{z} \dz 	&= \int -\frac{1}{5} \cdot \frac{1}{x} \dx \\
> \log(z) 				&= -\frac{1}{5} \log(x) + C \\
> z						&= \rot{K} \cdot \left(x^{-\frac{1}{5}} \right) \quad \rot{K = e^C}
> \end{align*}
> $$
> 
> Auswertung im Punkt $t=0$ mit $z(x(0) = 1) = x'(0) = 1$
> 
> $$
> z(x(0)=1) = K \cdot \left(x(0)^{-\frac{1}{5}} \right) = 1 \Rightarrow K = 1
> $$
> 
> Integration  $z(x(t)) = x'(t) = x(t)^{-\frac{1}{5}}$ liefert
> 
> $$
> \begin{align*}
> \int x^{\frac{1}{5}} \dx 			&= \int 1 \dt \\
> \frac{5}{6} \cdot x^{\frac{6}{5}} 	&= t + C \\
> x(t)								&= \left( \frac{6}{5} \cdot t + \frac{6}{5} \cdot C \right)^{\frac{5}{6}}
> \end{align*}
> $$
> 
> Auswertung in $t=0$ mit $x(0) = 1$
> 
> $$
> x(0) = \left( \frac{6}{5} \cdot C \right)^{\frac{5}{6}} = 1 \Rightarrow C= \frac{5}{6}
> $$

# Anfangswertprobleme
 
[[Gradientenverfahren]]

[Least Squares in Gradientenverfahren](/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/wiki/Gradientenverfahren#least-squares)




## Euler-Verfahren

## Runge-Kutta-Verfahren

# Randwertprobleme

## Sensitivitätsgleichung

# Numerische Beispiele