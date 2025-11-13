## Inhaltsverzeichnis

- [Gradientenverfahren](#gradientenverfahren)
- [Least Squares](#least-squares)

## Gradientenverfahren
Wir formulieren das Abstiegsverfahren

$$
x_{k+1} = x_{k} + \alpha_{j}\,\nabla f(x_{k})
$$

mit der Armijo‑Schrittweite $\alpha_j$, die die Armijo‑Bedingung erfüllt

$$
f(x_k - \alpha_j \nabla f(x_k)) \le f(x_k) - c\,\alpha_j\,\lVert \nabla f(x_k)\rVert
$$

## Least Squares

Zu gegebenen Daten $(t_i,x_i)$ betrachten wir das Minimierungsproblem

$$
\min
\sum_{i=1}^{n} (x_i - f(t_i, {\color{red}\theta }))^2 \Rightarrow \nabla L({\color{red}\theta }) = 2 \cdot \sum_{i=1}^{n} (x_i - f(t_i, {\color{red}\theta })) \cdot \frac{\partial f(t_i, {\color{red}\theta })}{\partial {\color{red}\theta }}
$$