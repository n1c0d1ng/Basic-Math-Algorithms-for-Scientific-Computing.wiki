# Inhaltsverzeichnis

- [Mathematische Formulierung](#mathematische-formulierung)
- [Numerische Beispiele](#numerische-beispiele)

# Mathematische Formulierung
Gegeben sei ein Wahrscheinlichkeitsraum $(\Omega, \mathcal{A}, P)$ und eine Zufallsvariable $X:\Omega \to \mathbb{R}$ mit $X \sim \mathcal{U}([a,b])$. Bezeichne $f$ die Dichtefunktion von $X$, dann gilt:

$$
P(X \leq t) = \int_{-\infty}^{t} {\color{red}f(x)}  dx = \int_{a}^{t} {\color{red}\frac{1}{b-a}}  dx, \quad f(x) = 
\begin{cases} 
0, & x < a 
\\ 
\frac{1}{b-a}, & a \leq x \leq b 
\\ 
0, & x > b 
\end{cases}
$$

Mit $P(X \leq a) = 0$ und $P(X \leq b) = 1$. 

### Definition: Erwartungswert
Für den Erwartungswert einer stetigen Zufallsvariablen $X:\Omega \to \mathbb{R}$ mit der Dichtefunktion $f$, definieren wir

$$
\mathsf{E}\left[ X \right] = \int_{\mathbb{R}} x \cdot f(x) dx
$$

### Gesetz der großen Zahlen
Sei $(X_i)_{i=1, \cdots, n}$ eine Folge von Zufallsvariablen, die unabhängig und identisch verteilt sind. Dann gilt 

$$
\lim_{n \to \infty} P\left[ \frac{1}{n} \sum_{i=1}^{n} X_i = \mathsf{E}\left[ X_1 \right] \right] = 1
\Rightarrow
\frac{1}{n} \sum_{i=1}^{n} X_i \rightarrow \mathsf{E}\left[ X_1 \right], \quad \text{fast sicher}
$$

Sei also $X \sim \mathcal{U}([a,b])$ mit Dichtefunktion $f$ und sei $g:[a,b] \to \mathbb{R}$ integrierbar, so gilt 

$$
\mathsf{E}\left[ g(X) \right] = \int_a^b g(x) \cdot {\color{red}f(x)} dx = \mathsf{E}\left[ g(X) \right] = \int_a^b g(x) \cdot {\color{red}\frac{1}{b-a}} dx
\Rightarrow
(b-a) \cdot \mathsf{E}\left[ g(X) \right] = \int_a^b g(x) dx
$$

### Formulierung des Algorithmus
Gegeben seien Samples von $X \sim \mathcal{U}([a,b])$, d.h. Datenpunkte $(x_1, x_2, \cdots , x_n)$ so gilt für das Integral einer beliebigen Funktion $g:[a,b] \to \mathbb{R}$ 

$$
\frac{{\color{red}b-a}}{n} \cdot \sum_{i=1}^{n} g(x_i) 
\approx
{\color{red}(b-a)} \cdot \mathsf{E}\left[ g(X) \right]
= \int_a^b g(x) dx
$$


# Numerische Beispiele

Wir demonstrieren das anhand der Berechnung des Integrals $\int_1^2 x^2 dx$ numerisch mittels Monte Carlo. Wir definieren dazu die zu integrierende Funktion $f:[1,2] \to \mathbb{R}$ mit $f(x) = x^2$

```python
import random
def g(x):
    return x*x

Sample_Size = 1e5
width = 2-1
samples = []
integral = 0.0
for _ in range(Sample_Size):
    x = random.uniform(1, 2)
    integral += 1*g(x)
integral = integral/Sample_Size
```

Eine vollständige Implementierung findet sich unter [Monte Carlo Methoden](https://github.com/n1c0d1ng/Basic-Math-Algorithms-for-Scientific-Computing/tree/main/Monte_Carlo)