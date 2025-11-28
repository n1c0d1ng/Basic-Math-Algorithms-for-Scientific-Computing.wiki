# Inhaltsverzeichnis

- [Mehrdimensionale Analysis](#mehrdimensionale-analysis)
- [Lösung von Optimierungsproblemen](#lösung-von-optimierungsproblemen)
- [Numerische Beispiele](#numerische-beispiele)

# Mehrdimensionale Analysis

Sei $F:\mathbb{R}^{n} \to \mathbb{R}^{m}$ eine Funktion, man sagt $F$ ist differenzierbar im Punkt $a \in \mathbb{R}^{n}$, wenn es eine lineare Abbildung $L:\mathbb{R}^{n} \to \mathbb{R}^{m}$ gibt sodass gilt: 

$$
\lim_{\lVert h \rVert \to 0} \frac{\lVert F(a+h) - F(a) - L(h) \rVert}{\lVert h \rVert} = 0
$$

Die lineare Abbildung $L:\mathbb{R}^{n} \to \mathbb{R}^{m}$ wird durch die Jacobi-Matrix $D_F:\mathbb{R}^{n} \to :\mathbb{R}^{m \times n}$ dargestellt 

$$
L(h) =  
\begin{pmatrix} 
\frac{\partial F_1}{\partial x_1}(a) &  \frac{\partial F_1}{\partial x_2}(a) & \cdots & \frac{\partial F_1}{\partial x_n}(a) \\ 
\frac{\partial F_2}{\partial x_1}(a) &  \frac{\partial F_2}{\partial x_2}(a) & \cdots & \frac{\partial F_2}{\partial x_n}(a) \\
\vdots & \vdots & \ddots & \vdots \\
\frac{\partial F_m}{\partial x_1}(a) &  \frac{\partial F_m}{\partial x_2}(a) & \cdots & \frac{\partial F_m}{\partial x_n}(a)
\end{pmatrix}
\cdot h
= D_F (a) \cdot h 
$$

In Analogie zum eindimensionalen Fall setzen wir ${\color{red}F'(a) = D_F (a)}$

## Skalarfelder

Sei $f:\mathbb{R}^{n} \to \mathbb{R}$, dann bezeichnen wir $f$ als partiell nach $x_{i}$ im Punkt $\textbf{a} \in \mathbb{R}^{n}$ differenzierbar, wenn der folgende Grenzwert existiert

$$
\frac{\partial f}{\partial x_{i}}(\textbf{a}) := \lim_{h \to 0} \frac{f(a_{1}, \cdots, a_{i} + h, \cdots , a_{n}) - f(a_{1} , \cdots , a_{n})}{h}
$$

### Gradient

Wir bezeichnen den Vektor, der alle partiellen Ableitungen enthält, als Gradient $\nabla f$ von $f$ im Punkt $x$. 
Für die Jacobi-Matrix $D_f:\mathbb{R}^{n} \to \mathbb{R}^{1 \times n}$ gilt 

$$
\begin{align*}
\nabla f(x) = 
\begin{pmatrix}
\frac{\partial f}{\partial x_{1}} (x) \\
\vdots \\
\frac{\partial f}{\partial x_{n}} (x)
\end{pmatrix}
\Rightarrow 
D_f (x) = \nabla f(x)^T
\end{align*}
$$

### Hesse-Matrix

Falls $f$ zweimal differenzierbar ist, dann definieren wir die Hesse-Matrix $H_f (x): \mathbb{R}^{n} \to \mathbb{R}^{n \times n}$ als die Jacobi-Matrix von $D_f$

$$
\begin{align*}
H = \begin{pmatrix} \frac{\partial^{2} f}{\partial x_{1} \partial x_{1}} & \frac{\partial^{2} f}{\partial x_{1} \partial x_{2}} & \cdots & \frac{\partial^{2} f}{\partial x_{1} \partial x_{n}} \\ 
\frac{\partial^{2} f}{\partial x_{2} \partial x_{1}} & \frac{\partial^{2} f}{\partial x_{2} \partial x_{2}} & \cdots & \frac{\partial^{2} f}{\partial x_{2} \partial x_{n}} \\ 
\vdots	& & \ddots & \\
\frac{\partial^{2} f}{\partial x_{n} \partial x_{1}} & \frac{\partial^{2} f}{\partial x_{n} \partial x_{2}} & \cdots & \frac{\partial^{2} f}{\partial x_{n} \partial x_{n}} \\			
\end{pmatrix}
\quad \text{ mit } \quad \frac{\partial^{2} f}{\partial x_{i} \partial x_{j}} = \frac{\partial^{2} f}{\partial x_{j} \partial x_{i}}
\end{align*}
$$

Sei $A \in \mathbb{R}^{n \times n}$ eine Matrix und $\langle  \cdot , \cdot \rangle$ das Skalarprodukt. Dann bezeichnen wir die Matrix A als positiv definit, falls 

$$
\langle \textbf{x}, A \textbf{x} \rangle > 0 \quad \forall \textbf{x} \in \mathbb{R}^{n}, \quad \textbf{x} \neq \textbf{0}
$$

gilt. Gilt nur $\geq$, so bezeichnen wir die Matrix als positiv semidefinit.

## Vektorfelder

Zu $F:\mathbb{R}^n \to \mathbb{R}^{n}$ differenzierbar berechnen wir die Lösung des nichtlinearen Gleichungssystems $F(x) = 0$. 

> Sei $x_k$ bereits berechnet und gelte $F(x_k + d_k) = 0$ dann ist das äquivalent zu $x = x_k +d_k$. Wir verwenden die Taylorentwicklung
> 
> $$
> 0 = F(x_k +d_k) = F(x_k) + D_F (x_k) \cdot d_k + O(\lVert d \rVert^2) \approx F(x_k) + D_F (x_k) \cdot d_k 
> \Rightarrow -D_{F}^{-1} (x_k) F(x_k) = d_k
> $$
> 
> Wir setzen somit $x_{k+1} = x_k + d_k$ und wiederholen diese Iteration bis zur Konvergenz. 


# Lösung von Optimierungsproblemen
Wir sagen $f:U \subset \mathbb{R}^{n} \to \mathbb{R}$ hat ein lokales Minimum in $x \in U$ offen, wenn es ein $\epsilon > 0$ gibt, sodass

$$
f(x) \leq f(s) \quad \forall s \in B_{\epsilon}(x) 
= \left\lbrace z \in \mathbb{R}^{n}: \lVert x-s \rVert  < \epsilon \right\rbrace
$$


Besitze $f$ ein lokales Extremum in $x$, dann gilt schon $\nabla f(x) = 0$. 

> Wir beweisen zunächst den Fall $n=1$ mit $U = (a,b)$ und $s \in (x-\epsilon, x + \epsilon)$. Wir nehmen an, dass
> $f$ in $x$ ein lokales Minimum besitzt, d.h.
> 
> $$
> f(x) \leq f(s) \Leftrightarrow f(s) - f(x)  \geq 0  \quad \forall s \in \underbrace{(x-\epsilon, x + \epsilon)}_{B_{\epsilon}(x)} \subset \underbrace{(a,b)}_{U}
> $$
> 
> Da $f$ differenzierbar ist gilt
> 
> $$
> f'(x) = \lim_{s \to x} \frac{f(s) - f(x)}{s-x} = \underbrace{\lim_{s \nearrow  x} \frac{f(s) - f(x)}{s-x}}_{\leq 0} = \underbrace{\lim_{s \searrow  x} \frac{f(s) - f(x)}{s-x}}_{\geq 0} \Rightarrow f'(x) = 0
> $$
> 
> Für den Fall $n>1$ definieren wir $g:\mathbb{R} \to \mathbb{R}$ mit $h \in \mathbb{R}^{n}$ beliebig 
> 
> $$
> g(t) := f(x + t \cdot h) \Rightarrow g'(0) = \nabla f(x)^T \cdot h = 0 \Rightarrow \nabla f(x) = 0
> $$
> 
> da $g$ ein lokales Minimum in $0$ besitzt und $h$ beliebig gewählt wurde.


Sei $f:\mathbb{R}^n \to \mathbb{R}$ zweimal differenzierbar mit $\nabla f:\mathbb{R}^n \to \mathbb{R}^n$, dann gilt für die Lösung des Minimierungsproblems

$$
\min_x f(x) \Rightarrow F(x):= \nabla f(x) = 0 \Rightarrow D_F = H_f 
$$

Die Newton-Iteration zur Lösung des Minimierungsproblems ist gegeben durch sukzessives lösen linearer Gleichungssysteme

$$
-H_{f}^{-1} (x_k) \nabla f(x_k) = d_k \Leftrightarrow H_{f}(x_k) d_k = - \nabla f(x_k), \quad x_{k+1} = x_k + d_k
$$

Der Newtonschritt erfordert die Lösung eines linearen GLeichungssystems. Wir können hier die besondere symmetrische Struktur der Hesse-Matrix ausnutzen.
Alternativ lässt es sich mit den Methoden aus der
[linearen Algebra](https://github.com/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/wiki/Algorithmische-lineare-Algebra#matrizen-und-lineare-gleichungssysteme) lösen. 

```cpp
Matrix NewtonMethod(
    const Matrix &start, 
    std::function<double(const Matrix&)> func, 
    std::function<Matrix(const Matrix&)> grad, 
    std::function<Matrix(const Matrix&)> hess
) {
    Matrix x = start;
    int maxIterations = 100;
    double epsilon = 1e-6;

    for (int i = 0; i < maxIterations; ++i) {
        Matrix gradient = grad(x);
        if (gradient.normVector() < epsilon) {
            std::cout << "Newton-Verfahren konvergiert nach " << i << " Iterationen.\n";
            return x;
        }
        Matrix hessian = hess(x);
        Matrix p = CG_Verfahren(hessian, (-1) * gradient);
        x = x + p;
    }
    std::cout << "Warnung: Maximale Iterationszahl erreicht, keine Konvergenz!\n";
    return x;
}
```

### CG-Verfahren

Ausgehend auf dem [[Gradientenverfahren]] betrachten wir das Minimierungsproblem

$$
\min_x f(x) = \min_x \frac{1}{2} x^T A x - b^T x \Leftrightarrow Ax = b 
$$

für eine symmetrische und positiv definite Matrix $A \in \mathbb{R}^{n \times n}$.

> Für den Gradientenschritt gilt
> 
> $$
> x_{k+1} = x_k + \alpha_k \cdot d_k , \qquad d_k = - \nabla f(x_k) = - Ax_k + b \Rightarrow r_k := b - A x_k
> $$
> 
> Auswertung der Funktion im Punkt $x_{k+1} = x_k + \alpha_k \cdot d_k$:
> 
> $$
> \begin{align*}
> f(x_k + \alpha_k \cdot d_k) &= \frac{1}{2}  \langle x_k + \alpha_k \cdot d_k , A (x_k + \alpha_k \cdot d_k)  \rangle  -  \langle b, x_k + \alpha_k \cdot d_k \rangle \\
> &= \frac{1}{2} \langle x_k, A x_k  \rangle +  \frac{\alpha_k^2}{2} \cdot \langle d_k , A d_k \rangle +  \alpha_k \langle x_k  , A d_k \rangle -  \langle b, x_k \rangle - \alpha_k \cdot  \langle b, d_k \rangle
> \end{align*}
> $$
> 
> Ableiten bzgl. $\alpha_k$ und $ setzen liefert mit $A x_k - b = -r_k$
> 
> $$
> 0 = \frac{d}{d \alpha_k} f(x_k + \alpha_k \cdot d_k) = \alpha_k \cdot \langle d_k , A d_k \rangle + \underbrace{\langle d_k , A x_k \rangle - \langle d_k , b \rangle}_{\langle d_k , A x_k - b \rangle} 
> \Rightarrow {\color{red}\alpha_k = \frac{\langle d_k, r_k \rangle}{\langle d_k , A d_k \rangle}}
> $$
> 
> Wir wählen $d_{k+1} \in \text{span} \lbrace r_{k+1} , d_{k} \rbrace$ und $\langle d_{k+1}, A d_k \rangle = 0$ und erhalten
> 
> $$
> d_{k+1} = r_{k+1} + \beta_k \cdot d_{k} \Rightarrow  0 = \langle r_{k+1} + \beta_k \cdot d_{k}, A d_k \rangle = 
> \langle r_{k+1}, A d_k \rangle + \beta_k \cdot  \langle d_{k}, A d_k \rangle
> \Rightarrow {\color{red}\beta_k = - \frac{\langle r_{k+1}, A d_k \rangle}{ \langle d_{k}, A d_k \rangle}}
> $$
> 
> Für das Residuum $r_k = b - Ax_k$ berechnen wir die Rekursionsformel: 
> 
> $$
> r_{k+1}= b - A x_{k+1} = b - A (x_k + \alpha_k d_k) = \underbrace{b - Ax_k}_{r_k} - \alpha_k A d_k \Rightarrow  {\color{red}r_{k+1}= r_k - \alpha_k A d_k} 
> $$

Der Algorithmus lässt sich somit formulieren durch: 

1. Startpunkt: $x_0 = 0$, $r_0 = b - A x_0$ $d_0 = r_0$
2. Update der Lösung: ${\color{green}q_k= A d_k}$

$$
x_{k+1} = x_k + \alpha_k \cdot d_k \quad \alpha_k = \frac{\langle d_k, r_k \rangle}{\langle d_k , {\color{green}q_k} \rangle} 
$$ 
 
3. Update des Residuums:
 
$$
r_{k+1}= r_k - \alpha_k {\color{green}q_k}
$$

4. Neue Abstiegsrichtung berechnen

$$
d_{k+1} = r_{k+1} + \beta_k \cdot d_k \qquad  \beta_k = - \frac{\langle r_{k+1}, {\color{green}q_k} \rangle}{ \langle d_{k}, {\color{green}q_k} \rangle}
$$ 

```cpp
Matrix CG_Verfahren(const Matrix &A, const Matrix &b)
{
    Matrix r = b; // Anfangsresiduum r = b - Ax, hier A*x=0
    Matrix d = r; // Anfangsrichtung d = r

    int maxIterations = 1e3;
    double epsilon = 1e-10;

    // 1 Startpunkt: x0 = 0
    Matrix x = Matrix(A.rows, 1);
    Matrix residuum = b;  // r_0 = b
    Matrix dk = residuum; // d_0 = r_0

    for (int k = 0; k < maxIterations; k++)
    {
        // 2 Update der Lösung qk = A d_k
        Matrix qk = A.Multiply(dk);
        // alpha_k = dk*rk / dk*qk
        double alpha = dot(dk, residuum) / dot(dk, qk);
        // Iterationsschritt: x_k+1 = x_k + alpha_k * d_k
        x = x + alpha * dk;
        // 3 Update des Residuums rk+1 = rk - alpha_k * qk
        residuum = residuum - (alpha * qk);
        if (residuum.normVector() < epsilon)
        {
            return x;
        }
        // beta_k = - (rk+1 * qk) / (dk * qk)
        double beta = -(dot(residuum, qk)) / (dot(dk, qk));
        // 4 Berechnung des neuen Suchvektors dk+1 = rk+1 + beta_k * dk
        dk = residuum + beta * dk;
    }
    std::cout << "Warnung: Maximale Iterationszahl erreicht, keine Konvergenz!\n";
    return x;
};
```

## Newtonartige Verfahren 

### SQP Verfahren

## Quasi-Newton Verfahren

### BFGS Verfahren

# Numerische Beispiele

Wir betrachten als Testfunktion die sogenannte Rosenbrock Funktion $f:\mathbb{R}^2 \to \mathbb{R}$ 

$$
f(x,y) :=  (1 - x)^2 + 100 \cdot (y - x^2)^2 
$$

diese ist besonders schlecht für Optimierungsalgorithmen und daher ein guter Benchmark. Für die analytische Betrachtung gilt 

$$
\begin{align*}
\nabla f(x,y) = 
\begin{bmatrix} 
-2 \cdot (1 - x) - 400 \cdot x \cdot (y - x^2) \\ 
200 \cdot (y - x^2) 
\end{bmatrix}
\qquad
H_f (x,y)
\begin{bmatrix} 
2 - 400 \cdot (y - x^2) + 800 \cdot x^2 & -400 \cdot x \\
-400 \cdot x & 200
\end{bmatrix}
\end{align*}
$$

Wir vergleichen das Newtonverfahren angewendet auf die Rosenbrock-Funktion mit dem [[Gradientenverfahren]]

$$
H_f (x_{k},y_{k})
\cdot d_k 
= - \nabla f(x_k ,y_k) 
\Rightarrow 
\begin{bmatrix} x_{k+1} \\ 
y_{k+1} 
\end{bmatrix} = 
\begin{bmatrix} x_{k} \\ 
y_{k} 
\end{bmatrix} + d_k
\qquad
\begin{bmatrix} x_{k+1} \\ 
y_{k+1} 
\end{bmatrix} =
\begin{bmatrix} x_{k} \\ 
y_{k} 
\end{bmatrix} -
\alpha_k \cdot \nabla f(x_k , y_k)
$$


```cpp
Matrix GradientDescent(
    const Matrix &start, 
    std::function<double(const Matrix&)> func, 
    std::function<Matrix(const Matrix&)> grad
) {
    Matrix x = start;
    int maxIterations = 1e6;
    double epsilon = 1e-6;

    for (int i = 0; i < maxIterations; ++i) {
        Matrix gradient = grad(x);
        if (gradient.normVector() < epsilon) {
            std::cout << "Gradientenverfahren konvergiert nach " << i << " Iterationen.\n";
            return x;
        }
        // Armijo Schrittweitenregel: nabla f(x - alpha * grad) < nabla f(x) - c * alpha * ||grad||^2
        double alpha = 1.0;
        double c = 1e-4;
        while (func(x - alpha * gradient) > func(x) - c * alpha * dot(gradient, gradient)) {
            alpha *= 0.5; // Schrittweite verkleinern
            if (alpha < 1e-10) {
                break; // Vermeidung zu kleiner Schrittweiten
            }
        }
        x = x - alpha * gradient;
    }
    std::cout << "Warnung: Maximale Iterationszahl erreicht, keine Konvergenz!\n";
    return x;
}
```

Wir nutzen den Startwert $(x_0 , y_0) = (-10.2 , 5.0)$ und wollen den Zielwert $(x^* , y^*) = (1.0 , 1.0)$ erreichen. So benötigen wir folgende Anzahl:

$$
\text{Iterationen Newtonverfahren: } 5 \qquad \text{Iterationen Gradientenverfahren: } 24534
$$

wobei wir in jedem Gradientenschritt eine Armijo-Line-Search ausführen müssen und in jedem Newtonschritt ein Gleichungssystem lösen müssen.