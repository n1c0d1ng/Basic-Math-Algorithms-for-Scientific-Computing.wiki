# Inhaltsverzeichnis

- [Vektorräume und lineare Abbildungen](#vektorräume-und-lineare-abbildungen)
- [Matrizen und lineare Gleichungssysteme](#matrizen-und-lineare-gleichungssysteme)
- [Iterative Lösungsverfahren](#iterative-lösungsverfahren)
- [QR Algorithmus](#QR-Algorithmus)
- [Eigenwertproblem](#eigenwertproblem)

# Vektorräume und lineare Abbildungen

Die Menge der Vektoren $V$ zusammen mit der Verknüpfung $+$ und $\cdot$ über dem Körper $\mathbb{R}$ bildet einen Vektorraum, falls 

Axiome der Vektoraddition $+:V \times V \to V$
 * Kommutativität $\textbf{v}+ \textbf{w} = \textbf{w}+ \textbf{v}$ für alle $\textbf{v},\textbf{w} \in V$
 * Assoziativität $\textbf{z}+ (\textbf{v}+\textbf{w}) = (\textbf{z}+\textbf{v}) + \textbf{w}$ für alle $\textbf{v},\textbf{w},\textbf{z} \in V$
 * Existenz neutrales Element $\textbf{v}+\textbf{0}_{V} = \textbf{v}$ für jedes $\textbf{v} \in V$
 * Existenz inverses Element $\textbf{v} + (-\textbf{v}) = \textbf{0}_{V}$

Axiome der skalaren Multiplikation $\cdot: \mathbb{R} \times V \to V$
 * Distributivität für Skalare $(a+b) \cdot \textbf{v} = a \cdot \textbf{v}+ b \cdot \textbf{v}$
 * Distributivität für Vektoren $a \cdot (\textbf{v}+\textbf{w}) = a \cdot \textbf{v} + a \cdot \textbf{w}$ 
 * Assoziavgesetz für Skalare  $(a \cdot b) \cdot \textbf{v} = a \cdot (b \cdot \textbf{v})$
 * Existenz neutrales Element $1 \cdot \textbf{v} = \textbf{v}$

für alle $\textbf{v},\textbf{w},\textbf{z} \in V$ und alle $a,b \in \mathbb{R}$ gilt.

### Euklidischer Vektorraum

Seien $\vec{v}, \vec{u} \in \mathbb{R}^{n}$, so identifizieren wir diese Elemente durch ein Tupel von Elementen aus $\mathbb{R}$

$$
\vec{u} = \begin{pmatrix} u_{1} & u_{2}  &\ldots  & u_{n} \end{pmatrix} \quad u_{i} \in \mathbb{R}.
$$

* Wir definieren die Addition $\vec{u}+ \vec{v} \in \mathbb{R}^{n}$ durch

$$
\vec{u} + \vec{v} = \begin{pmatrix} u_{1}+v_{1}  & u_{2} + v_{2}  & \ldots  &  u_{n} + v_{n} \end{pmatrix}
$$

* Wir definieren die skalare Multiplikation $s \cdot \vec{u}$ durch

$$
s \cdot \vec{u} = \begin{pmatrix} s \cdot u_{1} &  s \cdot u_{2}  &\ldots  & s \cdot u_{n} \end{pmatrix}
$$

### Untervektorraum
$V$ ein Vektorraum, dann bezeichnen wir $U \subseteq V$ als Untervektorraum von $V$, falls folgende Eigenschaften erfüllt sind.

* Sei $u \in U$ dann gilt $u \in V$
* Für alle $u,v \in U$ gilt $u+v \in U$
* Für jedes $u \in U$ und $p \in \mathbb{R}$ gilt $p \cdot u \in U$
* Der Nullvektor ist in $U$ enthalten, $0_{V} \in U$

Insbesondere ist $U$ damit auch ein Vektorraum.

### Linearkombination

Sei $V$ ein Vektorraum und $v_{1}, \ldots, v_{n} \in V$. 
Weiter sind $\lambda_{1} , \ldots, \lambda_{n} \in \mathbb{R}$ dann bezeichnet 

$$\sum_{i=1}^{n} \lambda_{i} \cdot \textbf{v}_{i} \in V$$

eine Linearkombination der Vektoren $(v_i)_{i=1, \cdots , n}$. 
Seien $U = \lbrace u_1 , \cdots , u_n \rbrace$ Vektoren in $V$, dann bezeichnen wir alle möglichen Linearkombinationen der Vektoren als deren Spann:

$$
\mathrm{span}(U) = \mathrm{span}\lbrace u_{1}, \ldots, u_{n} \rbrace = \left\lbrace \sum_{i=1}^{n} \lambda_{i} \cdot u_{i}, \quad \lambda_{i} \in \mathbb{R} \right\rbrace
$$

Falls jedes $\textbf{v} \in V$ im Spann von $U$ enthalten ist, so bezeichnen wir $U$ als Erzeugendensystem von $V$. 

### Lineare Unabhängigkeit 
Seien $v_{1} , \ldots, v_{n} \in V$ gegeben, dann nennen wir diese Vektoren linear unabhängig, falls

$$
0_{V} = \sum_{i=1}^{n} \lambda_{i} \cdot v_{i}  \Leftrightarrow \lambda_{i} = 0 \quad \forall i=1, \ldots, n.
$$

Falls dies nicht zutrifft, so bezeichnen wir die Vektoren als linear abhängig.

### Basis des Vektorraums

Sei $V$ ein Vektorraum und $U$ ein Erzeugendensystem von $V$. Weiter seien die Elemente von $U$ ${\color{red}\text{linear unabhängig}}$ dann nennen wir $U$ eine Basis von $V$.
Die Darstellung jedes Elements $v \in V$ als Linearkombination der Vektoren aus $U$ ist damit eindeutig.

## Lineare Abbildungen
Seien $U,V$ zwei Vektorräume und $f:U \to V$ eine Abbildung mit der Eigenschaft

$$
f(\alpha \cdot x+ \beta \cdot y) = \alpha \cdot f(x) + \beta \cdot f(y) \quad \forall x,y \in U \quad \forall \alpha, \beta \in \mathbb{R}
$$

dann bezeichnen wir $f$ als linear.

### Eigenschaften linearer Abbildungen

Seien $U,V,W$ Vektorräume und $g:U \to V$ und $f: V \to W$ zwei lineare Abbildungen dann gilt

* Nullelemente werden auf Nullelemente abgebildet: $f(0_{V}) = 0_{W}$ und $g(0_{U}) = 0_{V}$
* Die Abbildung $f \circ g: U \to W$ mit $(f \circ g) (u) = f(g(u))$ ist linear.

### Kern einer linearen Abbildung
Sei $f:U \to V$ linear dann bezeichnen wir den Kern der Abbildung als $\textsf{Kern}(f) := \left\lbrace u \in U: f(u) = 0_{V} \right\rbrace$
Es gilt $\textsf{Kern}(f) \subseteq U$ ist ein Untervektorraum von $U$.

> Seien also $x,y \in \textsf{Kern}(f)$ und $\lambda_1 , \lambda_2 \in \mathbb{R}$ dann folgt mit der Linearität von $f$:
> 
> $$ f(\lambda_1 \cdot x + \lambda_2 \cdot y) = \lambda_1 \cdot f(x) + \lambda_2 \cdot f(y) =  \lambda_1 \cdot 0_{V} + \lambda_2 \cdot 0_{V} = 0_{V} \Rightarrow  \lambda_1 \cdot x + \lambda_2 \cdot y \in \textsf{Kern}(f) $$

### Kriterium für Injektivität
Die lineare Abbildung $f:U \to V$ ist genau dann injektiv, wenn $\textsf{Kern}(f) = 0_{V}$ gilt.

> Wir müssen jeweils zwei Richtungen zeigen.
> * Sei $f$ injektiv und $f(0_{U}) = 0_{V}$, dann gilt für zwei Elemente $\vec{a}, \vec{b} \in \textsf{Kern}(f)$
> 
> $$ 0_{V} = f(\vec{a}) = f(\vec{b}) \Rightarrow \vec{a} = \vec{b} \Rightarrow 0_{U} = \vec{a} = \vec{b} $$
> 
> * Sei nun $\textsf{Kern}(f) = \{ 0_{U} \}$ und $\vec{a},\vec{b} \in V$ mit $f(\vec{a}) = f(\vec{b})$ gegeben, dann gilt
> 
> $$ f(\vec{a} -\vec{b}) = f(\vec{a}) - f(\vec{b}) = 0_{V} \Rightarrow \vec{a} - \vec{b} \in \textsf{Kern}(f) \Rightarrow \vec{a} = \vec{b} $$
> 
> Somit folgt schon, dass $f$ injektiv ist.

### Bild einer linearen Abbildung
Sei $f:U \to V$  linear dann bezeichnen wir das Bild der Abbildung als $\textsf{Im}(f) := \left\lbrace f(u) \in V: u \in U \right\rbrace$. Das Bild von $f$ ein Untervektorraum von $V$.

> Seien $\vec{x},\vec{y} \in \textsf{Bild}(f)$, dann gibt es $\vec{u},\vec{v} \in U$ mit $f(\vec{u}) = \vec{x}$ und $f(\vec{v}) = \vec{y}$. Sei weiter $\lambda \in \mathbb{R}$, dann gilt 
> 
> $$ \lambda \cdot \vec{x} + \vec{y} = \lambda \cdot f(\vec{u}) + f(\vec{v}) =  f(\lambda \cdot \vec{u}) + f(\vec{v}) =f(\lambda \cdot \vec{u} + \vec{v}) $$
> 
> Somit besitzt $\lambda \cdot \vec{x} + \vec{y}$ ein Urbild unter $f$ und liegt somit im Bild von $f$.

### Kriterium für Surjektivität
Sei $f:U \to V$ eine lineare Abbildung. Dann ist $f$ genau dann surjektiv, wenn die Dimension des Bildes von $f$ gleich der Dimension von $V$ ist

$$
f  \textsf{ ist surjektiv} \Leftrightarrow \dim(\textsf{Bild}(f)) = \dim(V)
$$

> Wir müssen wieder zwei Richtungen zeigen. 
> * Sei $f$ surjektiv, dann besitzt jedes $v \in V$ ein Urbild in $U$ 
> 
> $$ \textsf{Bild}(f)= \{ v \in V: \exists u \in U: f(u) = v \} = U $$
> 
> da $f$ surjektiv ist, sind die Mengen und damit auch die Dimensionen gleich
> 
> * Sei nun $\dim(\textsf{Bild}(f)) = \dim(V) = \rot{n}$, dann gibt es für jeden Vektor 
> 
> $$ f(u) = f \left( \sum_{i=1}^{\rot{n}} \lambda_{i} u_{i} \right) = \sum_{i=1}^{\rot{n}} \lambda_{i} f(u_{i}) = \sum_{i=1}^{\rot{n}} \lambda_{i} v_{i} = v $$
> 
> Somit gibt es für jeden Vektor $v$ genau ein Urbild und $f$ ist surjektiv.

### Dimensionsformel
Sei $f:U \to V$ linear, dann gilt

$$
\dim(\textsf{Kern}(f)) + \dim(\textsf{Bild}(f)) = \dim(U).
$$

# Matrizen und lineare Gleichungssysteme

```cpp
#include <vector>

class Matrix {    
    public:
    int rows;
    int cols;
    std::vector<std::vector<double>> data;
    Matrix(int m, int n):
        // Initialisierungsliste
        rows(m),
        cols(n), 
        data(m, std::vector<double>(n)) 
        {
        // Initialisierung der Matrix mit Nullen
    }
};
```

###  Matrizenprodukt
Seien $A \in  \mathbb{R}^{{\color{blue}n} \times {\color{red}m}}$ und $B \in \mathbb{R}^{{\color{red}m} \times {\color{green}p}}$. Das Produkt $A \cdot B \in \mathbb{R}^{{\color{blue}n} \times {\color{green}p}}$ berechnet sich nach der folgenden Formel

$$
(A \cdot B)_{{\color{blue}i}{\color{green}j}} = \sum_{k=1}^{{\color{red}m}} a_{{\color{blue}i}k} \cdot b_{k{\color{green}j}}
$$

```cpp
Matrix Matrix::Multiply(const Matrix& other) const {
    if (cols != other.rows) {
        std::cout<< "Das Matrizenprodukt existiert nicht.\n";
    }
    Matrix result(rows, other.cols);
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < other.cols; ++j) {
            for (int k = 0; k < cols; ++k) {
                result.data[i][j] += data[i][k] * other.data[k][j];
            }
        }
    }
    return result;
}
```

Die Transponierte des Produktes berechnet sich zu $(A \cdot B)^{T} = B^{T} \cdot A^{T}$.

### Hauptsatz über lineare Abbildungen
Sei $f:\mathbb{R}^{m} \to \mathbb{R}^{n}$ eine lineare Abbildung, dann existiert eine Matrix $A \in \mathbb{R}^{n \times m}$ so, dass die Beziehung 

$$
f(\textbf{u}) = \textbf{v} \Leftrightarrow A \cdot \textbf{u} = \textbf{v} 
$$

gilt. Wir bezeichnen die Matrix $A$ auch als darstellende Matrix der linearen Abbildung $f$. Umgekehrt können wir jede Matrix $A$ als lineare Abbildung auffassen. 

## Gaußsches Eliminationsverfahren

Sei $A \textbf{x} = \textbf{b}$ ein lineares Gleichungssystem. Die folgenden Umformungenschritte verändern die Lösungsmenge des Gleichungssystems nicht


*  Vertauschung von Zeilen und Spalten 
*  Multiplikation einer Zeile oder Spalte mit einer Zahl $\lambda \neq 0$
*  Addition einer Zeile mit dem vielfachen einer anderen Zeile  

```text
Matrix $A = (a_{ij}) = (a_{ij}^{(1)}) \in \mathbb{R}^{m \times n}$ und Vektor $\textbf{b} =(b_{i}) =(b_{i}^{(1)}) \in \mathbb{R}^{n}$ \ \\

Setze $k=1$

Wähle ein Pivotelement, d.h. ein $a_{ij}^{(k)} \neq 0$, $i \in \{ k,\ldots,m \}$, $j \in \{ k,\ldots,n \}$. Ist dies nicht möglich, weil alle $a_{ij}^{(k)} = 0$ sind oder $k>\min(m,n)$, so bricht das Verfahren ab. 

Tausche die Zeilen und Spalten der Matrix so, dass das Pivotelement nun gleich $a_{kk}^{(k)}$ ist, d.h. tausche die $i-$te mit der $k-$ten Zeile und die $j-$te mit der $k-$ten Spalte. 

Für $i = k+1, k+2, \ldots, m$ setze

$$
a_{ij}^{(k+1)} \leftarrow a_{ij}^{(k)} - \frac{a_{ik}^{(k)}}{a_{kk}^{(k)}} \cdot a_{kj}^{(k)} \quad j =k,\ldots, n \\
b_{i}^{(k+1)}  \leftarrow b_{i}^{(k)} -  \frac{a_{ik}^{(kk)}}{a_{kk}^{(k)}} \cdot b_{k}^{(k)}
$$

Setze $k = k+1$ und gehe zu Schritt 2
```
## LU-Zerlegung

```cpp
std::pair<Matrix, Matrix> Matrix::LUDecomposition() const {
    // Implementierung der LU-Zerlegung
    Matrix L(rows, cols);
    Matrix U(rows, cols);

    for (int i = 0; i < rows; ++i) {
        // U_ij = A_ij - sum_{k=0}^{i-1} L_ik * U_kj
        for (int j = i; j < cols; ++j) {
            U.data[i][j] = data[i][j];
            for (int k = 0; k < i; ++k) {
                U.data[i][j] -= L.data[i][k] * U.data[k][j];
            }
        }
        // L_ji = (A_ji - sum_{k=0}^{i-1} L_jk * U_ki) / U_ii
        // L_ii = 1
        for (int j = i; j < rows; ++j) {
            if (i == j)
                L.data[i][i] = 1; 
            else {
                L.data[j][i] = data[j][i];
                for (int k = 0; k < i; ++k) {
                    L.data[j][i] -= L.data[j][k] * U.data[k][i];
                }
                L.data[j][i] /= U.data[i][i];
            }
        }
    }
    return std::make_pair(L, U);
};
```

```cpp
Matrix Matrix::LinSolve(const Matrix& b) const {
    // Implementierung der Lösung eines linearen Gleichungssystems Ax = b
    // mittels LU-Zerlegung und Vorwärts-/Rückwärtseinsetzen
    auto [L, U] = LUDecomposition();
    Matrix y(rows, 1);
    Matrix x(rows, 1);

    // Vorwärtseinsetzen Ly = b
    for (int i = 0; i < rows; ++i) {
        y.data[i][0] = b.data[i][0];
        for (int j = 0; j < i; ++j) {
            y.data[i][0] -= L.data[i][j] * y.data[j][0];
        }
    }

    // Rückwärtseinsetzen Ux = y
    for (int i = rows - 1; i >= 0; --i) {
        x.data[i][0] = y.data[i][0];
        for (int j = i + 1; j < cols; ++j) {
            x.data[i][0] -= U.data[i][j] * x.data[j][0];
        }
        x.data[i][0] /= U.data[i][i];
    }
    return x;
};
```

##  Jacobi Verfahren

```cpp
Matrix Matrix::JacobiIteration(const Matrix& other) const {
    // Implementierung der Jacobi-Iteration
    Matrix result(rows, other.cols);
    int iterations = 0;
    int maxIterations = std::pow(10, 6);
    double epsilon = 1e-5;
    Matrix x_old(rows, 1); // Initalisiert als Nullvektor
    double norm = 1.0;

    if (isSquare() == false) {
        std::cout << "Jacobi-Iteration erfordert ein quadratisches Problem.\n";
        return Matrix(rows, 0); // Fehlerhafte Matrix zurückgeben
    }

    while ((norm > epsilon) && (iterations < maxIterations)) {
    
        for (int i=0; i < rows; i++) {
            double sum = 0.0;
            for (int j=0; j < cols; j++) {
                if (j != i) {
                    sum += data[i][j] * x_old.data[j][0];
                }
            }
            result.data[i][0] = (other.data[i][0] - sum) / data[i][i];
        }
        norm = 0.0;
        for (int i = 0; i < rows; ++i) {
            norm += std::pow(result.data[i][0] - x_old.data[i][0], 2);
        }
        norm = std::sqrt(norm); 
        x_old = result;
        iterations ++;
    }
    return result;
};
```

# QR Algorithmus

# Eigenwertproblem

## Potenzmethode

## QR-Iteration


***
