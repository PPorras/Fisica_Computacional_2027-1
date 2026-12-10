# Unidad 14 — Integración de Monte Carlo

## Temas
- **Física computacional:** números aleatorios: qué significa
  "aleatorio" para una computadora (números pseudoaleatorios), el
  generador lineal congruencial, su periodo, pruebas de calidad (pares
  de números consecutivos y la prueba de equidistribución) y el módulo
  `random` de Python; un repaso de probabilidad (variables aleatorias,
  densidad de probabilidad, valor esperado y varianza); la cuadratura de
  Monte Carlo: media y varianza poblacionales, la media muestral y su
  varianza, la corrección de Bessel y la receta práctica con su barra
  de error; qué significa la barra de error; integrales con función de
  peso, el muestreo por transformada inversa y el muestreo por
  importancia; Monte Carlo en muchas dimensiones (el volumen de una
  esfera en $d$ dimensiones); cadenas de Markov, balance detallado y el
  algoritmo de Metropolis; termalización, el tamaño del paso y la
  autocorrelación.
- **Proyecto:** Monte Carlo cuántico variacional, en
  [`simulaciones/monte_carlo_variacional/`](../../simulaciones/monte_carlo_variacional/).
- La mayor parte de este material se ha tomado de las secciones 7.7 y
  7.8 de [1]. Es la continuación de la
  [unidad 12](../12_integrales/), cuyas notas terminan con la
  "maldición de la dimensión".

## Notación

Igual que en las unidades anteriores, los índices van de $0$ a $n-1$,
como en Python. En esta unidad:

- $n$ es el **número de muestras** (de puntos donde se evalúa la
  función). En varias dimensiones se le llama $y$, como en la unidad
  12, para no confundirlo con el número de puntos por variable.
- $d$ es el **número de dimensiones** (de variables de integración).
- Una letra mayúscula, como $X$, es una **variable aleatoria**; la
  minúscula, como $x$, es un valor concreto que tomó (una
  **realización**). Por ejemplo, "$X$ es el resultado de tirar un dado"
  y "salió $x = 4$".
- $E[\cdot]$ es el **valor esperado** y $V[\cdot]$ la **varianza**
  (no confundir con el volumen $V$, que aparece más adelante: el
  contexto los distingue).
- Una barra encima es un **promedio aritmético** de $n$ valores:
  $`\bar{f} = \frac{1}{n}\sum_{i=0}^{n-1} f(X_i)`$.

## Motivación: ¿por qué números aleatorios?

La unidad 12 terminó con una mala noticia. Una regla de cuadratura con
error $`O(n^{-p})`$ en una dimensión, usada en $d$ dimensiones con $n$
puntos por variable, necesita $`y = n^d`$ evaluaciones y tiene un
error

```math
E = O\left(y^{-p/d}\right).
```

En muchas dimensiones, duplicar el esfuerzo casi no mejora nada: es la
**maldición de la dimensión**. Y en física las integrales en muchas
dimensiones son lo normal:

- La **función de partición** clásica de $N$ partículas,
  $`Z = \int e^{-H(\mathbf{r}, \mathbf{p})/k_B T}\, d^{3N}r\, d^{3N}p`$,
  es una integral en $6N$ dimensiones. Con $N = 100$ partículas son
  600 dimensiones; ni siquiera dos puntos por variable caben en
  ninguna computadora ($`2^{600} \approx 10^{180}`$).
- En mecánica cuántica, el valor esperado de la energía de $n_p$
  partículas en tres dimensiones,
  $`\langle \psi | \hat{H} | \psi \rangle`$, es una integral en $3n_p$
  dimensiones. El proyecto de esta unidad calcula una en 12
  dimensiones (cuatro partículas).

El **método de Monte Carlo** (llamado así por el casino de Mónaco)
evalúa la función en puntos elegidos **al azar** y promedia. Su error
baja como

```math
E \propto y^{-1/2}
```

**sin importar la dimensión**. En una dimensión esto es malísimo
(Simpson baja como $`y^{-4}`$), pero en diez dimensiones ya es mejor
que Simpson ($`y^{-4/10}`$), y en cien no tiene competencia. Para
llegar ahí hacen falta dos ingredientes: una forma de producir números
al azar con una computadora, y un poco de probabilidad para entender
qué significa el error de un resultado que depende del azar.

## Números aleatorios

### ¿Qué es "aleatorio"?

Definir "aleatorio" es más difícil de lo que parece. Los dígitos de
$\pi$ son, para casi cualquier propósito práctico, aleatorios:

```math
3.14159265358979323846264338327950\ldots
```

Y sin embargo, si uno busca patrones, los encuentra: el primer par de
dígitos que se repite es 26, y su segunda aparición está en medio de
una curiosa simetría: 79, 32, 38 aparecen y luego 38, 32, 79 en orden
inverso. ¿Es un patrón o una casualidad? Buscar patrones "a ojo"
termina fácilmente en numerología; por eso hacen falta **pruebas
cuantitativas** de aleatoriedad (más abajo veremos dos).

Una computadora es (o debería ser) **determinista**: con los mismos
datos de entrada da siempre el mismo resultado. Así que no puede
producir números verdaderamente aleatorios; lo que produce son números
**pseudoaleatorios**: una sucesión donde cada número se calcula a
partir del anterior con una fórmula, pero que "parece" aleatoria para
quien no conoce la fórmula. Si la sucesión es buena, se omite el
"pseudo" y se habla simplemente de números aleatorios.

### El generador lineal congruencial

#### Enteros

Un **generador lineal congruencial** (LCG, por sus siglas en inglés)
produce enteros entre $0$ y $m - 1$ con la regla

```math
u_i = (p\, u_{i-1} + c) \bmod m,
```

donde $p$, $c$ y $m$ son enteros fijos y "$\bmod m$" es el residuo de
dividir entre $m$ (el operador `%` de Python). El primer número, $`u_0`$,
se llama la **semilla**: con la misma semilla se obtiene siempre la
misma sucesión.

Por ejemplo, con $p = 4$, $c = 1$, $m = 15$ y semilla $`u_0 = 5`$:

```math
\begin{aligned}
u_1 &= (4 \times 5 + 1) \bmod 15 = 21 \bmod 15 = 6, \\
u_2 &= (4 \times 6 + 1) \bmod 15 = 10, \\
u_3 &= (4 \times 10 + 1) \bmod 15 = 11, \\
u_4 &= (4 \times 11 + 1) \bmod 15 = 0, \\
u_5 &= (4 \times 0 + 1) \bmod 15 = 1, \\
u_6 &= (4 \times 1 + 1) \bmod 15 = 5.
\end{aligned}
```

En cuanto aparece un número repetido (el 5), todo lo que sigue se
repite: la fórmula solo depende del número anterior. La sucesión es
$5, 6, 10, 11, 0, 1, 5, 6, \ldots$ y su **periodo** es 6.

Un LCG no puede tener un periodo mayor que $m$: solo hay $m$ enteros
distintos entre $0$ y $m - 1$, así que tarde o temprano uno se repite.
Por eso se usa un $m$ grande, típicamente una potencia de 2 (como
$`2^{32}`$). Pero un $m$ grande no basta: el periodo depende también
de $p$, $c$ y a veces de la semilla. La parte 2 de
`numeros_aleatorios.py` lo muestra con $m = 16$:

| $p$ | $c$ | semilla | periodo |
|----:|----:|--------:|--------:|
| 5   | 3   | 0 o 7   | 16 (el máximo) |
| 5   | 0   | 1       | 4       |
| 3   | 0   | 1       | 4       |
| 4   | 1   | 0       | 1: $0, 1, 5, 5, 5, \ldots$ |

El último caso se queda atorado en 5, porque
$`(4 \times 5 + 1) \bmod 16 = 5`$. (Hay un teorema, de Hull y
Dobell, que dice exactamente cuándo se alcanza el periodo máximo $m$;
el primer renglón lo cumple.)

#### Floats

Casi siempre se necesitan floats en $[0, 1)$, no enteros. Basta con
dividir entre $m$:

```math
r_i = \frac{u_i}{m}.
```

Como $`u_i \le m - 1`$, nunca se obtiene exactamente 1. Con el ejemplo
anterior, la sucesión es
$`0.3333, 0.4, 0.6667, 0.7333, 0.0, 0.0667, 0.3333, \ldots`$ Para
floats en $[a, b)$ se transforma:

```math
x_i = a + (b - a)\, r_i.
```

Por ejemplo, en $[-1, 1)$: $`x_i = 2 r_i - 1`$.

En `fiscomp/montecarlo.py`, la clase `GeneradorLCG(p, c, m, semilla)`
tiene el método `entero()`, que avanza un paso, y los métodos
`random()` y `uniform(a, b)`, con los mismos nombres que los del módulo
`random` de Python (más abajo), así que se puede usar en su lugar.

### Pruebas de calidad

Un periodo largo es necesario pero no suficiente: también hace falta
que no haya **correlaciones** entre los números. La sucesión
$1, 2, 3, 4, \ldots$ tiene periodo infinito y es perfectamente
predecible. Más sutil: en $`u_0, 101 - u_0, u_1, 101 - u_1, \ldots`$
cada número de un par determina al siguiente.

#### Pares de números consecutivos

Una prueba visual es graficar los pares $`(r_{i-1}, r_i)`$: si los
números consecutivos son independientes, los puntos llenan el cuadrado
uniformemente; si hay un patrón, algo anda mal. La figura de
`graficar_pares.gp` usa 1000 pares de tres generadores, con semilla
314159:

- "malo": $`u_i = [(2^{18} + 1) u_{i-1} + 7] \bmod 2^{32}`$;
- "bueno": el mismo, con $`p = 1\,812\,433\,253`$;
- el generador de Python, `random.Random(314159)`.

Los pares del malo caen todos en **dos bandas**; los otros dos no
muestran ningún patrón visible. (¿Por qué el malo? Con
$`p = 2^{18} + 1`$, $`p\,u = 2^{18} u + u`$, así que $`r_i - r_{i-1}`$
es, salvo la parte entera, $`2^{18} r_{i-1}`$ más algo muy pequeño: un
número que solo depende de unos cuantos bits de $`u_{i-1}`$.)

#### La prueba de equidistribución

Una prueba cuantitativa (problema 7.32 de [1]): se reparten $n$
números en $`n_b`$ cajas iguales de $[0, 1)$, se cuentan cuántos caen
en cada caja, $`n_j`$, y se calcula

```math
\chi^2 = \frac{n_b}{n}\sum_{j=0}^{n_b-1}\left(n_j - \frac{n}{n_b}\right)^2.
```

Si los números son realmente uniformes e independientes, $`\chi^2`$
vale, en promedio, $`n_b - 1`$ (el número de "grados de libertad": los
$`n_j`$ suman $n$, así que solo $`n_b - 1`$ son independientes), con
una dispersión de $`\sqrt{2(n_b - 1)}`$. **Un $`\chi^2`$ demasiado
grande indica que los números no son uniformes; uno demasiado pequeño,
que son "demasiado uniformes" para ser aleatorios.** La misma prueba
con los pares $`(r_{i-1}, r_i)`$ en $`n_b \times n_b`$ cuadritos es la
**prueba serial**. Con $`n = 10^5`$ y $`n_b = 10`$ (parte 4 de
`numeros_aleatorios.py`):

| generador | sueltos (esperado $`9 \pm 4.2`$) | pares (esperado $`99 \pm 14`$) |
|-----------|------:|------:|
| malo      | 0.08  | 244.6 |
| bueno     | 8.14  | 93.7  |
| Python    | 6.31  | 79.3  |

El malo **pasa** la prueba con números sueltos de forma sospechosa
($`\chi^2 = 0.08`$: cada caja tiene casi exactamente $`10^4`$
números, algo que una sucesión aleatoria casi nunca hace), y **falla**
la prueba serial por mucho. Ninguna prueba sola basta: hay baterías
enteras de pruebas para certificar un generador.

### Números aleatorios en Python

Para trabajo serio no se usa un generador propio sino uno probado. El
módulo `random` de Python usa el algoritmo **Mersenne Twister**, con
muy buenas propiedades estadísticas y periodo $`2^{19937} - 1`$ (un
primo de Mersenne, de ahí el nombre):

```python
>>> import random
>>> random.seed(314159)
>>> random.random()
0.19236379321481523
>>> random.random()
0.2868424512347926
>>> random.uniform(-1, 1)    # float uniforme en [-1, 1)
```

`random.seed()` fija la semilla y cada llamada a `random.random()` da
un nuevo número en $[0, 1)$. Estas funciones usan un generador
**global**, compartido por todo el programa: si una función cambia la
semilla, cambia los números que ve cualquier otra. Por eso, en
`fiscomp/montecarlo.py` cada función crea su **propio** generador:

```python
generador = random.Random(semilla)
x = generador.uniform(a, b)
```

`random.Random(semilla)` es un objeto (unidad 07) con su propio
estado; dos objetos con la misma semilla dan la misma sucesión, sin
importar lo que haga el resto del programa. Así cada cálculo es
**reproducible**: con la misma semilla da exactamente el mismo
resultado, lo que permite depurar y comparar. Para obtener resultados
independientes, se cambia la semilla.

## Un repaso de probabilidad

Para entender el error de Monte Carlo hace falta un poco de
probabilidad. (El apéndice C.3 de [1] tiene más detalle.)

Una **variable aleatoria continua** $X$ se describe con su **densidad
de probabilidad** $P(x) \ge 0$: la probabilidad de que $X$ caiga entre
$x$ y $x + dx$ es $`P(x)\, dx`$, y

```math
\int_{-\infty}^{\infty} P(x)\, dx = 1.
```

Por ejemplo, la densidad **uniforme** en $[a, b]$ es
$`P(x) = 1/(b - a)`$ dentro del intervalo y $0$ fuera.

El **valor esperado** (o media) de una función de $X$ es

```math
E[f(X)] = \int_{-\infty}^{\infty} P(x)\, f(x)\, dx,
```

y su **varianza** mide qué tanto se aleja $f(X)$ de su media:

```math
V[f(X)] = E\left[\left(f(X) - E[f(X)]\right)^2\right] = E[f^2(X)] - E[f(X)]^2.
```

La raíz cuadrada de la varianza es la **desviación estándar**.

Dos reglas que usaremos, para variables aleatorias $`X_0, X_1, \ldots`$
y una constante $c$:

```math
E\left[\sum_i X_i\right] = \sum_i E[X_i], \qquad E[c X] = c\, E[X], \qquad V[c X] = c^2\, V[X].
```

Y, si las $`X_i`$ son **independientes** (el valor de una no da
información sobre las otras),

```math
V\left[\sum_i X_i\right] = \sum_i V[X_i].
```

(La regla del valor esperado vale siempre; la de la varianza, solo con
variables independientes. Esta diferencia será importante con el
algoritmo de Metropolis.)

## Cuadratura de Monte Carlo

### Media y varianza poblacionales

Tomemos $X$ uniforme en $[a, b]$, $`P(x) = 1/(b - a)`$. Entonces

```math
\mu_f \equiv E[f(X)] = \frac{1}{b-a}\int_a^b f(x)\, dx.
```

¡Salvo el factor $`1/(b - a)`$, es la integral que queremos calcular!
A $`\mu_f`$ se le llama la **media poblacional**. Igualmente, la
**varianza poblacional** es

```math
\sigma_f^2 \equiv V[f(X)] = \frac{1}{b-a}\int_a^b f^2(x)\, dx - \left(\frac{1}{b-a}\int_a^b f(x)\, dx\right)^2.
```

Las dos son **desconocidas** (por eso queremos integrar). La idea de
Monte Carlo es **estimarlas** con muestras al azar.

### La media muestral y su varianza

Sean $`X_0, X_1, \ldots, X_{n-1}`$ variables aleatorias
**independientes e idénticamente distribuidas** (IID), todas uniformes
en $[a, b]$; a cada $`X_i`$ le llamaremos una **muestra**. La **media
muestral** es

```math
\bar{f} = \frac{1}{n}\sum_{i=0}^{n-1} f(X_i).
```

Ojo: $`\bar{f}`$ es **otra variable aleatoria** (con otras muestras da
otro valor), mientras que $`\mu_f`$ es un número fijo. ¿Qué tiene que
ver una con otra? Su valor esperado es, con las reglas del repaso,

```math
E[\bar{f}] = \frac{1}{n}\sum_{i=0}^{n-1} E[f(X_i)] = \frac{1}{n}\, n\, \mu_f = \mu_f.
```

En promedio, la media muestral da la media poblacional: se dice que es
un **estimador insesgado**. Además (ley de los grandes números), al
crecer $n$ es cada vez más probable que $`\bar{f}`$ esté cerca de
$`\mu_f`$. ¿Qué tan cerca? Eso lo dice su varianza; como las muestras
son independientes,

```math
\sigma_{\bar{f}}^2 \equiv V[\bar{f}] = \frac{1}{n^2}\sum_{i=0}^{n-1} V[f(X_i)] = \frac{1}{n^2}\, n\, \sigma_f^2 = \frac{\sigma_f^2}{n},
\qquad\text{es decir,}\qquad
\sigma_{\bar{f}} = \frac{\sigma_f}{\sqrt{n}}.
```

**La desviación estándar de la media muestral baja como
$`1/\sqrt{n}`$**: para reducirla a la mitad hay que cuadruplicar $n$.
Esta es la ley del error de Monte Carlo, y la deducción no usó en
ningún momento que $X$ fuera de una dimensión.

Falta un detalle: $`\sigma_f^2`$ también es desconocida. Se estima con
la varianza de las mismas muestras,

```math
\overline{f^2} - \bar{f}^2 = \frac{1}{n}\sum_{i=0}^{n-1} f^2(X_i) - \left(\frac{1}{n}\sum_{i=0}^{n-1} f(X_i)\right)^2.
```

Se puede demostrar (problema 7.34 de [1]) que su valor esperado no es
$`\sigma_f^2`$ sino $`\frac{n-1}{n}\sigma_f^2`$: está un poco sesgada
hacia abajo, porque $`\bar{f}`$ se calculó con los mismos datos y
"se acerca" a ellos. Multiplicarla por $`n/(n-1)`$ (la **corrección de
Bessel**) la vuelve insesgada, y entonces

```math
\sigma_{\bar{f}}^2 = \frac{\sigma_f^2}{n} \approx \frac{1}{n}\,\frac{n}{n-1}\left(\overline{f^2} - \bar{f}^2\right) = \frac{\overline{f^2} - \bar{f}^2}{n-1}.
```

Cuidado con los nombres, que se parecen mucho: la **varianza
muestral** (estima $`\sigma_f^2`$, la dispersión de los valores de
$`f`$) no es lo mismo que la **varianza de la media muestral**
($`\sigma_{\bar{f}}^2`$, la incertidumbre de $`\bar{f}`$).

### La receta práctica

Juntando todo, como $`\int_a^b f\, dx = (b - a)\mu_f`$:

```math
\int_a^b f(x)\, dx \approx (b-a)\,\bar{f} \pm (b-a)\sqrt{\frac{\overline{f^2} - \bar{f}^2}{n-1}},
```

con $`X_0, \ldots, X_{n-1}`$ uniformes en $[a, b]$. El primer término
es la estimación de la integral y el segundo su **barra de error**.
Comparada con la regla del rectángulo, es una suma de rectángulos de
ancho $`(b - a)/n`$, pero con alturas $`f(X_i)`$ en puntos al azar.

¿Qué significa el "$\pm$"? Por el **teorema del límite central**,
para $n$ grande $`\bar{f}`$ tiene una distribución gaussiana (sin
importar la distribución de las $`X_i`$), siempre que $`\sigma_f`$ sea
finita. Entonces, si se repitiera el cálculo muchas veces con muestras
distintas, el valor exacto quedaría dentro de $\pm 1$ barra en el 68%
de los casos y dentro de $\pm 2$ barras en el 95%. Es decir: **una
diferencia de una o dos barras con el valor exacto es normal**; de
cinco barras ya no.

### Implementación

En `fiscomp/montecarlo.py`:

- `media_y_error(valores)` regresa $`(\bar{f}, \sigma_{\bar{f}})`$ de
  una lista de valores, con la fórmula de arriba (si por redondeo la
  varianza sale negativa, el error es 0).
- `montecarlo(f, a, b, n, semilla)` evalúa $f$ en $n$ puntos uniformes
  y regresa `(valor, error)`. Tiene la misma interfaz `(f, a, b, n)`
  que las reglas de `fiscomp/integrales.py`: se puede intercambiar con
  ellas.

### Resultados

La parte 1 de `montecarlo_una_dimension.py` integra el potencial de la
varilla de la unidad 12,
$`\int_0^1 dx/\sqrt{x^2 + 1} = \ln(1 + \sqrt{2}) = 0.88137358702`$:

| $n$ | uniforme | barra | $\lvert$error$\rvert$/barra |
|----:|---------:|------:|----:|
| $`10^2`$ | 0.873249056 | 0.009779637 | 0.83 |
| $`10^3`$ | 0.883232669 | 0.002891009 | 0.64 |
| $`10^4`$ | 0.881305446 | 0.000929573 | 0.07 |
| $`10^5`$ | 0.881143492 | 0.000293146 | 0.78 |
| $`10^6`$ | 0.881328761 | 0.000092622 | 0.48 |

Al multiplicar $n$ por 10, la barra se divide entre
$`\sqrt{10} \approx 3.16`$, y el error real es siempre de menos de una
barra. Pero con un millón de puntos solo hay 4 cifras correctas;
Gauss–Legendre con 10 puntos tiene un error de $`10^{-14}`$ (parte 5).
**En una dimensión, Monte Carlo no compite.**

La parte 2 pone a prueba la interpretación de la barra: repite el
cálculo 2000 veces con $n = 100$, cada vez con otra semilla. El valor
exacto cae dentro de $\pm 1$ barra en el 66.5% de los casos y dentro
de $\pm 2$ en el 94.5% (las predicciones gaussianas son 68.3% y
95.4%). La desviación estándar de los 2000 resultados, 0.0095,
coincide con la barra promedio, 0.0092: la barra mide de verdad la
dispersión de los resultados.

## Más allá de la distribución uniforme

### Funciones de peso

Nada en la deducción anterior dependía de que las $`X_i`$ fueran
uniformes. Si son IID con una densidad $w(x)$ en $[a, b]$ (positiva y
con $`\int_a^b w\, dx = 1`$), entonces
$`E[f(X)] = \int_a^b w(x) f(x)\, dx`$ y todo el argumento se repite
igual:

```math
\int_a^b w(x)\, f(x)\, dx \approx \bar{f} \pm \sqrt{\frac{\overline{f^2} - \bar{f}^2}{n-1}},
\qquad X_i \text{ distribuidas según } w.
```

A $w$ se le llama **función de peso**, como en las cuadraturas
gaussianas de la unidad 12. El caso uniforme es $`w = 1/(b - a)`$, que
devuelve la receta anterior. (En [1] la función de peso se normaliza
con $`\int_a^b w\, dx = b - a`$ en vez de 1; es lo mismo salvo ese
factor.)

Pero, ¿cómo se producen números distribuidos según $w$, si el
generador solo da números uniformes?

### Muestreo por transformada inversa

Se define la **función de distribución acumulada**

```math
g(x) = \int_a^x w(x')\, dx',
```

que crece de $g(a) = 0$ a $g(b) = 1$. Con el cambio de variable
$u = g(x)$, $`du = w(x)\, dx`$:

```math
\int_a^b w(x)\, f(x)\, dx = \int_0^1 f\left(g^{-1}(u)\right) du.
```

La integral de la derecha ya no tiene peso: se calcula con números
$`U_i`$ uniformes en $[0, 1)$. Dicho de otra forma: **si $`U`$ es
uniforme en $[0, 1)$, entonces $`X = g^{-1}(U)`$ está distribuida
según $w$.** Esto se llama **muestreo por transformada inversa**.

Ejemplo (ec. 7.197 de [1]):

```math
I = \int_1^3 e^{-x} \sin x\, dx.
```

Con muestras uniformes se desperdician puntos donde $`e^{-x}`$ ya es
pequeño. Mejor: $`w(x) = e^{-x}/Z`$, con
$`Z = \int_1^3 e^{-x} dx = e^{-1} - e^{-3}`$, y $`f(x) = Z \sin x`$.
Entonces

```math
g(x) = \frac{e^{-1} - e^{-x}}{Z}
\qquad\Longrightarrow\qquad
g^{-1}(u) = -\ln\left(e^{-1} - Z u\right),
```

y la integral es el promedio de $`Z \sin X_i`$ con
$`X_i = -\ln(e^{-1} - Z U_i)`$. La parte 3 de
`montecarlo_una_dimension.py` lo compara con el muestreo uniforme
(exacta: 0.27529442931):

| $n$ | uniforme | barra | exponencial | barra |
|----:|---------:|------:|------------:|------:|
| $`10^2`$ | 0.260640718 | 0.018910824 | 0.266168690 | 0.006905525 |
| $`10^3`$ | 0.277731800 | 0.005964904 | 0.277161102 | 0.001787029 |
| $`10^4`$ | 0.275438446 | 0.001908345 | 0.274952146 | 0.000584466 |
| $`10^5`$ | 0.274873375 | 0.000602235 | 0.275159407 | 0.000183887 |

Las muestras exponenciales dan una barra 3.3 veces menor con el mismo
$n$ (equivale a usar 11 veces más muestras uniformes).

### Muestreo por importancia

El truco anterior funciona aunque el integrando no traiga un peso: uno
lo inventa. Para cualquier $w > 0$ normalizada,

```math
\int_a^b f(x)\, dx = \int_a^b w(x)\, \frac{f(x)}{w(x)}\, dx
\approx \frac{1}{n}\sum_{i=0}^{n-1} \frac{f(X_i)}{w(X_i)},
\qquad X_i = g^{-1}(U_i).
```

Esto es el **muestreo por importancia**. ¿Para qué sirve? La barra de
error depende de la varianza del integrando efectivo, $f/w$. Si $w$ se
parece a $f$, el cociente $f/w$ casi no varía y la varianza es
pequeña. (En el extremo, $w = f/I$ daría $f/w = I$ constante y varianza
cero... pero para eso habría que conocer $I$.) Los puntos se
concentran donde $f$ es grande, que es donde más "importan".

Ejemplo: en el potencial de la varilla, $`f(x) = 1/\sqrt{x^2+1}`$ baja
de 1 a 0.71 en $[0, 1]$. Se elige un peso lineal,

```math
w(x) = c_0 + c_1 x,
```

con dos condiciones: que $f(0)/w(0) = f(1)/w(1)$ (que $w$ siga a $`f`$)
y que $`\int_0^1 w\, dx = 1`$. Resolviendo:

```math
c_0 = 4 - 2\sqrt{2}, \qquad c_1 = -6 + 4\sqrt{2}.
```

Ahora $f/w$ solo varía entre 0.85 y 0.89. La acumulada es
$`g(x) = c_0 x + c_1 x^2/2`$, una cuadrática; de sus dos raíces se
toma la que manda $[0, 1)$ en $[0, 1)$:

```math
g^{-1}(u) = \frac{-c_0 + \sqrt{2 c_1 u + c_0^2}}{c_1}.
```

En `fiscomp/montecarlo.py`, `montecarlo_importancia(f, w, g_inversa,
n, semilla)` recibe las tres funciones (los límites $a$, $b$ quedan
"escondidos" en `g_inversa`). Resultados (parte 1 del script):

| $n$ | importancia | barra | $\lvert$error$\rvert$/barra |
|----:|------------:|------:|----:|
| $`10^2`$ | 0.880968825 | 0.001436065 | 0.28 |
| $`10^3`$ | 0.881823538 | 0.000427527 | 1.05 |
| $`10^4`$ | 0.881321410 | 0.000136873 | 0.38 |
| $`10^5`$ | 0.881353268 | 0.000043528 | 0.47 |
| $`10^6`$ | 0.881373240 | 0.000013777 | 0.03 |

La barra es unas 7 veces menor que con muestreo uniforme: lo mismo que
usar 50 veces más puntos. La figura de `graficar_montecarlo.gp`
muestra las cuatro barras (varilla y $`e^{-x}\sin x`$, cada una con y
sin peso) contra $n$ en escala log-log: **cuatro rectas de pendiente
$-1/2$**. El muestreo por importancia baja la recta, pero no cambia su
pendiente.

¿Por qué no un $w$ cuadrático, que siga mejor a $f$? Porque entonces
$g$ sería cúbica y habría que invertirla (y escoger la raíz correcta).
Cada mejora de $w$ complica la inversión, y en varias dimensiones el
método deja de ser práctico. La solución, más abajo, es el algoritmo
de Metropolis.

## Monte Carlo en muchas dimensiones

### Muestreo uniforme

Todo lo anterior se generaliza sin cambios a $d$ dimensiones. Con
$`\mathbf{x} = (x_0, x_1, \ldots, x_{d-1})`$, una región de volumen
$V$ y $y$ muestras $`\mathbf{X}_i`$ uniformes en ella,

```math
\int f(\mathbf{x})\, d^d x \approx V\bar{f} \pm V\sqrt{\frac{\overline{f^2} - \bar{f}^2}{y-1}}.
```

Cada $`\mathbf{X}_i`$ son $d$ números uniformes, independientes de los
de las demás muestras. La barra baja como $`1/\sqrt{y - 1}`$: depende
del número de muestras, **no de la dimensión**. En
`fiscomp/montecarlo.py`, `montecarlo_multidimensional(f, a, b, d, n,
semilla)` integra sobre el hipercubo $`[a, b]^d`$; $f$ recibe una lista
de $d$ floats.

Ejemplo: el **volumen de la esfera unitaria en $d$ dimensiones** (que
aparece, por ejemplo, al contar estados en mecánica estadística). Es
la integral sobre $`[-1, 1]^d`$ de la función que vale 1 dentro de la
esfera ($`x_0^2 + \cdots + x_{d-1}^2 \le 1`$) y 0 fuera. El valor
exacto se obtiene con $`V_d = (2\pi/d) V_{d-2}`$, $`V_0 = 1`$,
$`V_1 = 2`$. La parte 1 de `muchas_dimensiones.py` lo calcula con unas
$`10^5`$ evaluaciones, con una malla de puntos medios ($`n`$ puntos por
variable, $`n^d \approx 10^5`$) y con Monte Carlo:

| $d$ | malla | exacto | malla | error rel. | Monte Carlo | error rel. |
|---:|------:|-------:|------:|-----------:|------------:|-----------:|
| 2  | $`316^2`$ | 3.14159 | 3.14277 | $`3.7 \times 10^{-4}`$ | $`3.137 \pm 0.005`$ | $`1.4 \times 10^{-3}`$ |
| 3  | $`46^3`$  | 4.18879 | 4.20021 | $`2.7 \times 10^{-3}`$ | $`4.180 \pm 0.013`$ | $`2.0 \times 10^{-3}`$ |
| 4  | $`18^4`$  | 4.93480 | 5.07392 | $`2.8 \times 10^{-2}`$ | $`4.913 \pm 0.023`$ | $`4.5 \times 10^{-3}`$ |
| 6  | $`7^6`$   | 5.16771 | 5.56884 | $`7.8 \times 10^{-2}`$ | $`5.033 \pm 0.054`$ | $`2.6 \times 10^{-2}`$ |
| 8  | $`4^8`$   | 4.05871 | 9.00000 | 1.2 | $`4.03 \pm 0.10`$ | $`7.2 \times 10^{-3}`$ |
| 10 | $`3^{10}`$ | 2.55016 | 3.48565 | 0.37 | $`2.43 \pm 0.16`$ | $`4.8 \times 10^{-2}`$ |

En dos dimensiones gana la malla; desde $d = 4$ gana Monte Carlo, y
con $d = 8$ la malla (¡4 puntos por variable!) da un resultado sin
sentido. La barra relativa de Monte Carlo sí crece con $d$, pero por
otra razón: la esfera ocupa una fracción cada vez menor del cubo
($`V_{10}/2^{10} = 0.25\%`$), así que casi todas las muestras caen
fuera y aportan poco. El $`1/\sqrt{y}`$ es universal, pero el
**prefactor** (la $`\sigma_f`$) puede depender del problema y de $d$.

### Muestreo con peso: el problema

El muestreo uniforme desperdicia muestras donde el integrando es
pequeño, y en muchas dimensiones eso es casi todo el espacio. Con un
peso $w(\mathbf{x})$ normalizado,

```math
\int w(\mathbf{x})\, f(\mathbf{x})\, d^d x \approx \bar{f} \pm \sqrt{\frac{\overline{f^2} - \bar{f}^2}{y-1}},
\qquad \mathbf{X}_i \text{ distribuidas según } w.
```

(Sin el volumen $V$: la integral es sobre todo el espacio.) Pero ahora
la transformada inversa requiere integrar $w$ en $d$ dimensiones e
invertir un sistema de $d$ ecuaciones no lineales, con muchas raíces.
No es práctico. Lo que sí funciona es construir las muestras **una a
partir de la anterior**.

### Cadenas de Markov y balance detallado

Una **cadena de Markov** es una sucesión de muestras
$`\mathbf{X}_0, \mathbf{X}_1, \ldots`$ donde cada una se produce a
partir de la anterior, y solo de la anterior (no de las que vinieron
antes). También se le llama **caminata aleatoria**: un "caminante" que
da pasos al azar. A diferencia de antes, **las muestras ya no son
independientes**. Lo útil es que se puede construir la cadena para que,
después de muchos pasos, las muestras queden distribuidas según la $w$
que uno quiera.

Sea $`T(\mathbf{x} \to \mathbf{y})`$ la **probabilidad de
transición**: la densidad de probabilidad de ir a $\mathbf{y}$
estando en $\mathbf{x}$. Una condición suficiente para que $w$ sea la
distribución de equilibrio de la cadena es el **balance detallado**:

```math
w(\mathbf{x})\, T(\mathbf{x} \to \mathbf{y}) = w(\mathbf{y})\, T(\mathbf{y} \to \mathbf{x}).
```

En palabras: en equilibrio, es igual de probable estar en $\mathbf{x}$
y saltar a $\mathbf{y}$ que estar en $\mathbf{y}$ y saltar a
$\mathbf{x}$. ¿Por qué basta? Si $`P_i(\mathbf{x})`$ es la
distribución de la muestra $i$, la probabilidad de estar cerca de
$\mathbf{x}$ cambia por lo que llega menos lo que se va:

```math
P_i(\mathbf{x}) = P_{i-1}(\mathbf{x}) + \int \left[P_{i-1}(\mathbf{y})\, T(\mathbf{y} \to \mathbf{x}) - P_{i-1}(\mathbf{x})\, T(\mathbf{x} \to \mathbf{y})\right] d^d y.
```

Primero, $w$ es un **punto fijo**: si $`P_{i-1} = w`$, el integrando
es cero por el balance detallado y $`P_i = w`$. Una vez en equilibrio,
la cadena se queda ahí (como el punto fijo de la unidad 11).

Segundo, la cadena **se acerca** a $w$. Dividiendo entre
$`w(\mathbf{x})`$ y usando el balance detallado,

```math
\frac{P_i(\mathbf{x})}{w(\mathbf{x})} = \frac{P_{i-1}(\mathbf{x})}{w(\mathbf{x})} + \int T(\mathbf{x} \to \mathbf{y}) \left[\frac{P_{i-1}(\mathbf{y})}{w(\mathbf{y})} - \frac{P_{i-1}(\mathbf{x})}{w(\mathbf{x})}\right] d^d y.
```

Si el cociente "real entre deseado" en $\mathbf{x}$ es mayor que en los
demás puntos, el corchete es negativo y el cociente baja; si es menor,
sube. En los dos casos se acerca a 1. (Hacen falta dos condiciones
técnicas: que desde cualquier punto se pueda llegar, eventualmente,
cerca de cualquier otro, y que la cadena no sea periódica.)

### El algoritmo de Metropolis

¿Cómo se construye una $T$ con balance detallado? El algoritmo de
**Metropolis–Hastings** la separa en dos partes:

```math
T(\mathbf{x} \to \mathbf{y}) = \pi(\mathbf{x} \to \mathbf{y})\, \alpha(\mathbf{x} \to \mathbf{y}),
```

donde $\pi$ es la probabilidad de **proponer** el paso y $\alpha$ la de
**aceptarlo**. Si el paso se rechaza, el caminante se queda donde
estaba. Se elige

```math
\alpha(\mathbf{x} \to \mathbf{y}) = \min\left[1, R(\mathbf{x} \to \mathbf{y})\right],
\qquad
R(\mathbf{x} \to \mathbf{y}) = \frac{w(\mathbf{y})\, \pi(\mathbf{y} \to \mathbf{x})}{w(\mathbf{x})\, \pi(\mathbf{x} \to \mathbf{y})}.
```

Comprobemos el balance detallado. Como
$`R(\mathbf{x} \to \mathbf{y})\, R(\mathbf{y} \to \mathbf{x}) = 1`$,
uno de los dos es menor que 1 y el otro mayor. Si
$`R(\mathbf{x} \to \mathbf{y}) < 1`$, entonces
$`\alpha(\mathbf{x} \to \mathbf{y}) = R(\mathbf{x} \to \mathbf{y})`$ y
$`\alpha(\mathbf{y} \to \mathbf{x}) = 1`$, así que

```math
w(\mathbf{x})\, \pi(\mathbf{x} \to \mathbf{y})\, \alpha(\mathbf{x} \to \mathbf{y})
= w(\mathbf{x})\, \pi(\mathbf{x} \to \mathbf{y})\, \frac{w(\mathbf{y})\, \pi(\mathbf{y} \to \mathbf{x})}{w(\mathbf{x})\, \pi(\mathbf{x} \to \mathbf{y})}
= w(\mathbf{y})\, \pi(\mathbf{y} \to \mathbf{x})\, \alpha(\mathbf{y} \to \mathbf{x}).
```

El caso $R > 1$ es igual, empezando por el otro lado.

Si la propuesta es **simétrica**,
$`\pi(\mathbf{x} \to \mathbf{y}) = \pi(\mathbf{y} \to \mathbf{x})`$,
queda $`R = w(\mathbf{y})/w(\mathbf{x})`$: es el algoritmo de
**Metropolis** original. Lo notable es que **solo hacen falta cocientes
de $w$**: la constante de normalización (que en muchas dimensiones
sería otra integral imposible) se cancela. No hay cambios de variable
ni inversiones.

**La receta** (para muestrear $w(\mathbf{x})$ en $d$ dimensiones):

0. Empezar en un punto $`\mathbf{X}_0`$, de preferencia donde $w$ no
   sea muy pequeña.
1. Proponer un paso uniforme en un cubo de lado $2\theta$:
   $`\mathbf{Y} = \mathbf{X}_{i-1} + \theta\, \mathbf{U}`$, con
   $\mathbf{U}$ un vector de $d$ números uniformes en $[-1, 1)$. Esta
   propuesta es simétrica.
2. Calcular $`\alpha = \min[1, w(\mathbf{Y})/w(\mathbf{X}_{i-1})]`$.
3. Sacar $Q$ uniforme en $[0, 1)$. Si $Q < \alpha$, aceptar
   ($`\mathbf{X}_i = \mathbf{Y}`$); si no, rechazar
   ($`\mathbf{X}_i = \mathbf{X}_{i-1}`$). (Así el paso se acepta con
   probabilidad $\alpha$. Si $\alpha = 1$, se acepta siempre.)
4. Cada $`n_m`$ pasos, "medir" $`f(\mathbf{X}_i)`$.
5. Repetir desde 1 hasta tener $y$ medidas; la integral es su promedio.

Los números aleatorios aparecen dos veces por paso: para proponer y
para decidir. Y $w$ se evalúa una sola vez por paso (en el punto
propuesto; el valor en el punto actual se guarda).

### Implementación

En `fiscomp/montecarlo.py`:

- `caminata_metropolis(f, w, x0, theta, n_medidas, cada, semilla)` da
  `n_medidas * cada` pasos y regresa `(medidas, aceptacion)`: la lista
  de las medidas $`f(\mathbf{X}_i)`$ y la fracción de pasos aceptados.
  Los puntos son listas de $d$ floats. Si $`w(\mathbf{Y}) = 0`$ el paso
  se rechaza siempre: así se impone un dominio (por ejemplo $`x \ge 0`$).
  Se compara con `<` y no con `<=` para que un paso con $w = 0$ no se
  acepte nunca (con `<=` se aceptaría si el generador diera exactamente
  0.0).
- `metropolis(...)`, con los mismos argumentos, aplica `media_y_error`
  a las medidas y regresa `(valor, error, aceptacion)`.

Separarlas permite usar la caminata para otras cosas (histogramas,
autocorrelaciones) sin repetir el código.

### Un ejemplo en una dimensión

Antes de usar un método nuevo en un problema difícil, conviene probarlo
en uno conocido (problema 7.40 de [1]):

```math
\int_0^\infty x^2 e^{-x}\, dx = 2,
```

con $`w(x) = e^{-x}`$ para $x \ge 0$ (y $w = 0$ para $`x < 0`$) y
$`f(x) = x^2`$.

**¿Muestrea $w$?** La parte 2 de `muchas_dimensiones.py` empieza el
caminante muy lejos, en $`x_0 = 30`$, con $\theta = 3$. La figura de
`graficar_metropolis.gp` (izquierda) muestra que tarda unos 40 pasos
en bajar a la región donde $w$ es grande: es la **termalización**
(*burn-in*), y esos primeros pasos se descartan. A la derecha, el
histograma normalizado de $`10^5`$ posiciones coincide con
$`e^{-x}`$.

**El tamaño del paso.** La parte 3 calcula la integral con
$`10^4`$ medidas, una cada 100 pasos, para varios $\theta$:

| $\theta$ | aceptación | integral | barra | $\lvert$error$\rvert$/barra |
|---------:|-----------:|---------:|------:|----:|
| 0.1  | 95.0% | 1.68229 | 0.03505 | 9.1 |
| 0.5  | 78.5% | 1.96139 | 0.04582 | 0.8 |
| 1.0  | 63.1% | 1.96931 | 0.04632 | 0.7 |
| 3.0  | 31.6% | 1.96765 | 0.04436 | 0.7 |
| 10.0 | 10.0% | 2.00592 | 0.04624 | 0.1 |
| 30.0 | 3.3%  | 2.02632 | 0.04526 | 0.6 |

Con $\theta = 0.1$ el resultado está a **9 barras** del exacto. Con
pasos tan cortos casi todo se acepta, pero el caminante apenas se
mueve: 100 pasos no le alcanzan para "olvidar" dónde estaba, las
medidas siguen correlacionadas y la fórmula de la barra (que supone
independencia) la subestima. Con $\theta$ muy grande pasa lo
contrario: casi todo se rechaza y el caminante se queda quieto.
La regla práctica es elegir $\theta$ para que se acepte **entre el 15%
y el 50%** de los pasos (en muchas dimensiones, el óptimo teórico para
pasos gaussianos es 23.4%).

### Autocorrelación

¿Cada cuántos pasos medir? La **función de autocorrelación**
(problema 7.46 de [1]) mide qué tanto se parece la medida $i$ a la
$i + k$:

```math
C(k) = \frac{\overline{f f_k} - \bar{f}^2}{\overline{f^2} - \bar{f}^2},
\qquad
\overline{f f_k} = \frac{1}{y-k}\sum_{i=0}^{y-k-1} f(\mathbf{X}_i)\, f(\mathbf{X}_{i+k}).
```

$C(0) = 1$, y $C(k) \to 0$ cuando las medidas separadas por $k$ pasos
ya son independientes. El **tiempo de autocorrelación**

```math
\tau = 1 + 2\sum_{k \ge 1} C(k)
```

dice cuántos pasos "valen" una medida independiente: $y$ medidas
correlacionadas tienen la información de $y/\tau$ independientes, y la
barra verdadera es $`\sqrt{\tau}`$ veces la ingenua. (En [1] la suma
empieza en $k = 0$, lo que da $\tau = 3$ para medidas independientes
en vez de 1; aquí se usa la definición estándar.)

La parte 4 de `muchas_dimensiones.py` mide en cada paso ($`10^5`$
pasos) y calcula $C(k)$ hasta $k = 100$ (figura de
`graficar_autocorrelacion.gp`):

| $\theta$ | aceptación | $C(1)$ | $C(10)$ | $C(100)$ | $\tau$ | integral | barra ingenua | barra $\times \sqrt{\tau}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 86.0% | 0.992 | 0.924 | 0.497 | 143 | 1.598 | 0.010 | 0.12 |
| 3   | 31.6% | 0.796 | 0.114 | 0.007 | 9.0 | 1.959 | 0.013 | 0.040 |
| 30  | 3.4%  | 0.950 | 0.617 | 0.025 | 47  | 2.155 | 0.015 | 0.10 |

Con $\theta = 3$, $C(k)$ cae a cero en unos 20 pasos y la barra
corregida (0.040) explica bien la diferencia con el exacto. Con
$\theta = 0.3$, $C(100)$ todavía vale 0.5: $\tau$ está subestimado (la
suma debería seguir) y medir cada 100 pasos no basta, que es lo que
pasaba con $\theta = 0.1$ en la tabla anterior. Medir cada $`n_m`$
pasos, con $`n_m`$ mayor que el tiempo de autocorrelación, se llama
**adelgazar** (*thinning*) la cadena; la alternativa es medir en cada
paso y corregir la barra con $\tau$ (o agrupar las medidas en bloques).

## Para pensar

- Reproduzcan la tabla de periodos con $m = 16$ para todos los $p$ y
  $c$ entre 0 y 15. ¿Cuántas combinaciones dan periodo 16? Comparen con
  las condiciones del teorema de Hull–Dobell: $c$ y $m$ sin factores
  comunes, $p - 1$ divisible entre todos los factores primos de $m$, y
  entre 4 si $m$ lo es.
- La parte 2 de `montecarlo_una_dimension.py` usa $n = 100$. Repitan
  con $n = 5$: ¿siguen cayendo el 68% de los resultados dentro de una
  barra? (Pista: con tan pocas muestras, la barra estimada también
  fluctúa mucho y el teorema del límite central todavía no aplica.)
- Calculen $`\int_0^1 dx/\sqrt{x}`$ = 2 con muestreo uniforme. La
  integral es finita, pero $`\int_0^1 f^2\, dx`$ no: la varianza
  poblacional es infinita. ¿Qué pasa con la barra al crecer $n$? ¿Y con
  el error real? Luego usen muestreo por importancia con
  $`w(x) = 1/(2\sqrt{x})`$, cuya acumulada es $`g(x) = \sqrt{x}`$.
- Problema 7.37 de [1]: el método de Box–Muller produce dos números
  gaussianos a partir de dos uniformes:
  $`x_0 = \sqrt{-2\ln u_0}\cos(2\pi u_1)`$,
  $`x_1 = \sqrt{-2\ln u_0}\sin(2\pi u_1)`$. Hagan un histograma y
  compárenlo con $`e^{-x^2/2}/\sqrt{2\pi}`$.
- Problema 7.38 de [1]: la integral en cinco dimensiones
  $`\int_{-1}^1 \left(\frac{2 + u + v}{5 + w + x}\right)^y du\, dv\, dw\, dx\, dy`$
  vale 40.7444018263. Calcúlenla con Gauss–Legendre en cada variable
  (con $`n = 2, \ldots, 14`$, es decir hasta $`14^5 \approx 5 \times 10^5`$
  evaluaciones) y con Monte Carlo ($`y = 10^3, \ldots, 10^6`$). ¿Por
  qué Gauss–Legendre converge tan lento? (Pista: ¿qué pasa cuando
  $u = v = -1$ y $y < 0$?) ¿Es finita la varianza poblacional?
- Problema 7.42 de [1]: muestreen con Metropolis el promedio de dos
  gaussianas, una centrada en 4 y otra en 6, muy angostas. Con
  $\theta$ pequeño, ¿qué pasa si empiezan en $x_0 = 3$? ¿Y en
  $x_0 = 7$?
- Modifiquen `caminata_metropolis` para proponer pasos con media 1 en
  vez de 0 (no simétricos) y comprueben que el resultado es incorrecto,
  a menos que se incluya el cociente
  $`\pi(\mathbf{y} \to \mathbf{x}) / \pi(\mathbf{x} \to \mathbf{y})`$
  (problema 7.43 de [1]).

## Contenido

- [`fiscomp/montecarlo.py`](../../fiscomp/montecarlo.py): la clase
  `GeneradorLCG`; `media_y_error`; la integración de Monte Carlo
  uniforme `montecarlo`, con muestreo por importancia
  `montecarlo_importancia` y en muchas dimensiones
  `montecarlo_multidimensional`; y el algoritmo de Metropolis,
  `caminata_metropolis` y `metropolis`.
- [`numeros_aleatorios.py`](numeros_aleatorios.py): el LCG del ejemplo
  a mano; periodos con $m = 16$; los pares de números consecutivos de
  tres generadores (guarda los datos de la figura); las pruebas de
  $`\chi^2`$ con números sueltos y con pares; y el módulo `random` de
  Python.
- [`graficar_pares.gp`](graficar_pares.gp): los pares
  $`(r_{i-1}, r_i)`$ de los tres generadores (después de correr
  `numeros_aleatorios.py`).
- [`montecarlo_una_dimension.py`](montecarlo_una_dimension.py): el
  potencial de la varilla con muestreo uniforme y por importancia; 2000
  repeticiones para interpretar la barra de error;
  $`e^{-x}\sin x`$ con muestras exponenciales; la barra contra $n$
  (guarda los datos de la figura); y la comparación con Simpson y
  Gauss–Legendre.
- [`graficar_montecarlo.gp`](graficar_montecarlo.gp): la barra de
  error contra $n$ en escala log-log (después de correr
  `montecarlo_una_dimension.py`).
- [`muchas_dimensiones.py`](muchas_dimensiones.py): el volumen de la
  esfera en $d = 2, \ldots, 10$ dimensiones (malla contra Monte Carlo);
  la termalización y el histograma de una caminata de Metropolis; la
  integral de $`x^2 e^{-x}`$ contra $\theta$; y la autocorrelación.
  Guarda en `datos/` los datos de las figuras.
- [`graficar_metropolis.gp`](graficar_metropolis.gp): la termalización
  y el histograma de la caminata (después de correr
  `muchas_dimensiones.py`).
- [`graficar_autocorrelacion.gp`](graficar_autocorrelacion.gp): $C(k)$
  para tres valores de $\theta$ (después de correr
  `muchas_dimensiones.py`).

Se corren desde la raíz del repositorio (con el `.venv` activado), por
ejemplo `python3 unidades/14_monte_carlo/numeros_aleatorios.py`. Cada
script tarda entre unos segundos y medio minuto: en Python puro, sin
NumPy, un millón de evaluaciones toman algunos segundos. Los `.gp` se
corren desde la carpeta de la unidad, por ejemplo
`gnuplot graficar_pares.gp`.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
