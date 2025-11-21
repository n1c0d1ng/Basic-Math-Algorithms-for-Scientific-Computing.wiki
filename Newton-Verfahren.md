# Inhaltsverzeichnis

- [Mathematische Formulierung](#mathematische-formulierung)
- [Lösung von Optimierungsproblemen](#lösung-von-optimierungsproblemen)
- [Numerische Beispiele](#numerische-beispiele)

# Mathematische Formulierung

Zu $F:\mathbb{R}^n \to \mathbb{R}^{n}$ differenzierbar berechnen wir die Lösung des nichtlinearen Gleichungssystems $F(x) = 0$. 

> Sei $x_k$ bereits berechnet und gelte $F(x_k + d_k) = 0$ dann ist das äquivalent zu $x = x_k +d_k$. Wir verwenden die Taylorentwicklung
> 
> $$
> 0 = F(x_k +d_k) = F(x_k) + D_F (x_k) \cdot d_k + O(\lVert d \rVert^2) \approx F(x_k) + D_F (x_k) \cdot d_k 
> \Rightarrow -D_{F}^{-1} (x_k) F(x_k) = d_k
> $$
> 
> Wir setzen somit $x_{k+1} = x_k + d_k$ und wiederholen diese Iteration bis zur Konvergenz. 

## Anwendung auf skalare Probleme

# Lösung von Optimierungsproblemen

## Newtonartige Verfahren 

### SQP Verfahren

## Quasi-Newton Verfahren

### BFGS Verfahren

# Numerische Beispiele