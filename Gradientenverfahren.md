> **Satz (Bezeichnung).** Aussage des Satzes kurz und präzise.
>
> _Bemerkung._ ggf. kleine Anmerkung.
>
> **Beweis.**  
> Hier steht der Beweistext. Mathematische Formeln als Inline‑LaTeX: $a^2+b^2=c^2$ (wird im Wiki nicht gerendert).



### Gradientenverfahren
Wir formulieren das Abstiegsverfahren

$$x_{k+1} = x_{k} + \alpha_{j} \cdot \nabla  f(x_{k})
$$

mit der Armijo-Schrittweite $\alpha_j$ die die Armijo-Bedingung erfüllt 

$$ f(x_i - \alpha_j \nabla f(x_k)) \leq f(x_k) - c \cdot \alpha_j \cdot \lVert \nabla f(x_k) \rVert $$

<details>
<summary><strong>Beweis</strong></summary>

dann ist die Lösung des Minimierungsproblem gegeben durch
%
$$
\min_{\norm{d}_{2} = 1} \nabla f(x)^{T} \cdot d \Rightarrow d = - \frac{\nabla f(x)}{\norm{\nabla f(x)}_{2}}  \Rightarrow \textbf{s} = -\lambda \cdot \nabla f(\textbf{x}), \lambda >0
$$

Wir setzen $\varphi(\alpha) =  f(x + \alpha \cdot (-\nabla f(x))$ setzen und $\varphi'(0) = \nabla f(x) \cdot (-\nabla f(x)) = - \norm{\nabla f(x)}^2$

Sei $f:U \subset \mathbb{R}^{n} \to \mathbb{R}$ differenzierbar auf der offenen Menge $U$. Weiter sei $\alpha \in (0,1)$ und $\textbf{s} \in  \mathbb{R}^{n}$ eine Abstiegsrichtung von $f$ in $\textbf{x}$, dann gibt es ein $\bar{\sigma} > 0$ mit 

\begin{align*}
f(\textbf{x} + \sigma \cdot \textbf{s}) - f(\textbf{x}) \leq \sigma \cdot \alpha \cdot \nabla f(\textbf{x})^{T} \cdot \textbf{s} \quad \forall \sigma \in [0, \bar{\sigma}]
\end{align*}


Für $\sigma = 0$ ist die Ungleichung erfüllt. Sei also $\sigma > 0$, so klein gewählt, dass $x+ \sigma \cdot s \in U$ gilt und 
%&= 
\begin{align*}
\underbrace{\lim_{\sigma \to 0}  \frac{f(x+\sigma \cdot s) -f(x)}{\sigma}}_{= \nabla f(x)^{T} \cdot s} - \alpha \cdot \nabla f(x)^{T} \cdot s  &= \underbrace{(1-\alpha)}_{> 0} \cdot  \underbrace{\nabla f(x)^{T} \cdot s }_{< 0} < 0 
\end{align*}
%
Daher können wir $\bar{\sigma}$ so klein wählen, dass die behauptete Ungleichung für alle $\sigma < \bar{\sigma}$ erfüllt ist.
</details>