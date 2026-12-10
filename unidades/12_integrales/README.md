# Unidad 12 — Integrales

## Temas
- **Física computacional:** integración numérica (cuadratura);
  ejemplos de física (el potencial de una varilla cargada, la
  distribución de Maxwell–Boltzmann y la función error, la función de
  partición de un gas); el problema a resolver: aproximar una integral
  por una suma de pesos por valores de la función; métodos cerrados,
  abiertos y semiabiertos; las reglas de Newton–Cotes: la regla del
  rectángulo, la del punto medio, la del trapecio y la de Simpson, sus
  fórmulas compuestas y su análisis de error; integrar un polinomio
  interpolante (polinomios de Lagrange); el error del trapecio a todos
  los órdenes (fórmula de Euler–Maclaurin); un resumen de las reglas
  de Newton–Cotes; la integración adaptativa (duplicar el número de
  paneles para estimar el error); la extrapolación de Richardson y la
  integración de Romberg; la cuadratura de Gauss–Legendre: el caso de
  dos puntos, los nodos (raíces de los polinomios de Legendre), los
  pesos, su error y el cambio de intervalo; otras cuadraturas
  gaussianas; las complicaciones: funciones periódicas, singularidades,
  intervalos infinitos e integrales en varias dimensiones (la
  "maldición de la dimensión"); qué método usar.
- La mayor parte de este material se ha tomado de las secciones 7.1 a
  7.6 de [1]. El método de Monte Carlo (sección 7.7 de [1]) y el
  proyecto de Monte Carlo cuántico variacional (sección 7.8 de [1])
  están en la [unidad 14](../14_monte_carlo/).

## Notación

Igual que en las unidades anteriores, los índices van de $0$ a $n-1$,
como en Python. En esta unidad:

- $n$ es el **número de puntos** (abscisas) y $N = n - 1$ el **número
  de paneles** (subintervalos). "Panel" y "subintervalo" son
  sinónimos.
- $h$ es el ancho de un panel.
- $I$ es el valor exacto de la integral y $`I_N`$ su aproximación con
  $N$ paneles.
- $E$ es el **error absoluto** de una regla, definido como "exacto
  menos aproximado":

```math
E = I - (\text{aproximación}).
```

  ¡Cuidado! Es el signo contrario al de la unidad 06, donde el error
  absoluto era "aproximado menos exacto". Se usa este signo porque así
  la integral es "aproximación más error", que es la forma en que se
  escriben todas las fórmulas de esta unidad.

## Motivación: ejemplos de física

La integración numérica, también llamada **cuadratura**, es uno de los
problemas más agradecidos de la física computacional: casi siempre
"echarle más puntos al problema" mejora el resultado, y es común
calcular una integral definida con un error del orden del épsilon de
la máquina. Tres ejemplos de por qué hace falta:

### El potencial de una varilla cargada

El potencial electrostático a una distancia $d$ de (un extremo de) una
varilla de largo $a$ con densidad lineal de carga uniforme $`\lambda`$
es

```math
V = \int \frac{k\,dq}{r} = \int_0^a \frac{k\lambda\,dx}{\sqrt{x^2 + d^2}}.
```

Con el cambio de variable $y = x/d$ y tomando $a/d = 1$, el problema
se reduce a calcular

```math
\Phi = \int_0^1 \frac{dx}{\sqrt{x^2 + 1}},
```

donde volvimos a llamar $x$ a la variable de integración. Esta
integral sí se puede hacer analíticamente (con $`x = \tan\theta`$ y
después $`w = \tan\theta + \sec\theta`$):

```math
\Phi = \ln\left(x + \sqrt{x^2 + 1}\right)\Big|_0^1 = \ln\left(1 + \sqrt{2}\right) \approx 0.881\,373\,587\,019\,543.
```

Justamente porque conocemos la respuesta, **esta es la integral de
ejemplo de toda la unidad**: con ella podemos medir el error real de
cada método.

### La distribución de Maxwell–Boltzmann

La probabilidad de que una partícula de un gas ideal en una dimensión
tenga velocidad entre $-A$ y $A$ es

```math
I = \int_{-A}^{A} \sqrt{\frac{\beta m}{2\pi}}\, e^{-\beta m v_x^2/2}\, dv_x
  = \frac{1}{\sqrt{2\pi}} \int_{-A\sqrt{\beta m}}^{A\sqrt{\beta m}} e^{-x^2/2}\, dx,
```

con $`\beta = 1/k_B T`$. Esta integral **no** se puede escribir con
funciones elementales: es la definición de la función error,
$`\text{erf}(A\sqrt{\beta m/2})`$. Vale la pena repetirlo: la integral
indefinida de una simple gaussiana no tiene una fórmula con funciones
elementales. (Si $`A \to \infty`$, en cambio, la integral sí se puede
hacer y vale 1; ver el problema 7.1 de [1].)

### La función de partición de un gas

La parte de interacción de la función de partición clásica de un gas
de $n$ átomos es

```math
Z = \int d^3 r_0\, d^3 r_1 \cdots d^3 r_{n-1}\, e^{-\beta V(\mathbf{r}_0, \mathbf{r}_1, \ldots, \mathbf{r}_{n-1})},
```

una integral en $3n$ dimensiones. Aquí fallan tanto el cálculo
analítico como los métodos de esta unidad, salvo para $n$ muy chica;
la solución (el método de Monte Carlo) es el tema de la
[unidad 14](../14_monte_carlo/). Al final de esta veremos por qué.

## El problema a resolver

Queremos calcular $`\int_a^b f(x)\,dx`$, el área bajo la curva de
$f$ entre $a$ y $b$. En su forma más básica, la integración numérica
**aproxima la integral por una suma**:

```math
\int_a^b f(x)\, dx \approx \sum_{i=0}^{n-1} c_i\, f(x_i).
```

Los $`x_i`$ se llaman **abscisas** o **nodos**, y los $`c_i`$
**pesos**. Hay $n$ nodos y $n$ pesos. Todos los métodos de esta unidad
tienen esta forma; lo que cambia es cómo se escogen los nodos y los
pesos.

Una primera clasificación:

- Métodos **cerrados**: los extremos $a$ y $b$ están entre los nodos
  (el trapecio, Simpson).
- Métodos **abiertos**: ni $a$ ni $b$ son nodos (el punto medio,
  Gauss).
- Métodos **semiabiertos**: uno de los dos extremos es nodo y el otro
  no (el rectángulo).

Si la función tiene una singularidad en un extremo (por ejemplo
$`1/\sqrt{x}`$ en $`x = 0`$), un método cerrado ni siquiera se puede
usar: hay que evaluar $f$ justo ahí. Uno abierto sí.

La clasificación más importante, sin embargo, es otra:

- **Métodos de Newton–Cotes**: suman áreas de figuras sencillas
  (rectángulos, trapecios, ...) sobre una malla de puntos **igualmente
  espaciados**. Son útiles (si no es que obligatorios) cuando $f$ ya
  se conoce solo en una tabla de puntos equiespaciados, por ejemplo
  datos de un experimento.
- **Cuadratura gaussiana**: escoge nodos **no equiespaciados** para
  ganar precisión. Necesita muchas menos evaluaciones de $f$, lo que
  importa cuando evaluar $f$ es caro.

Igual que con las derivadas (unidad 08), estudiaremos con cuidado el
error de cada método. Eso permite, además, estimar el error **sin
conocer la respuesta**, que es la situación normal en la práctica: es
la idea de la integración adaptativa y de la de Romberg.

## Reglas de Newton–Cotes

### La malla

Como en la unidad 08, usamos una malla de $n$ puntos igualmente
espaciados entre $a$ y $b$:

```math
x_i = a + i h, \qquad h = \frac{b - a}{n - 1}, \qquad i = 0, 1, \ldots, n-1.
```

Son $n$ puntos y $N = n - 1$ paneles de ancho $h$. Para cada regla
haremos tres cosas:

1. La versión para un problema chico: la integral sobre un solo panel
   (o sobre dos), $`\int_{x_i}^{x_{i+1}} f(x)\,dx`$, con su
   interpretación gráfica.
2. La **fórmula compuesta**: la suma de las integrales de todos los
   paneles, que aproxima $`\int_a^b f(x)\,dx`$.
3. El **error** de la fórmula compuesta.

### Regla del rectángulo

La regla más sencilla posible: en cada panel se aproxima $f$ por una
**constante**, su valor en el extremo izquierdo, y el área bajo la
curva se aproxima por el área de un rectángulo de ancho $h$ y altura
$`f(x_i)`$:

```math
\int_{x_i}^{x_{i+1}} f(x)\, dx \approx h\, f(x_i).
```

(Si se usa el extremo derecho, $`f(x_{i+1})`$, es la regla del
rectángulo "por la derecha".) La fórmula compuesta es la suma sobre
los $n - 1$ paneles:

```math
\int_a^b f(x)\, dx = \sum_{i=0}^{n-2} \int_{x_i}^{x_{i+1}} f(x)\, dx
\approx h f(x_0) + h f(x_1) + \cdots + h f(x_{n-2}).
```

En el lenguaje de los pesos, $`c_i = h\{1, 1, \ldots, 1, 0\}`$: todos
valen $h$ salvo el del último punto, $b$, que vale cero. Es una regla
semiabierta.

La fórmula se parece a la definición de la integral de Riemann; la
diferencia es que $h$ está fija por $n$ y nunca tomamos el límite
$`h \to 0`$. Es lo mismo que pasaba con la diferencia hacia adelante en
la unidad 08, que es la definición de la derivada sin el límite. Una
diferencia importante: allá hacer $h$ chica producía cancelación
catastrófica; aquí, como veremos, eso **no** pasa (o pasa muchísimo
menos).

#### Error

Desarrollamos $f$ en serie de Taylor alrededor de $`x_i`$ y nos
detenemos en primer orden, con el residuo en la forma de Lagrange:

```math
f(x) = f(x_i) + (x - x_i) f'(\xi_i),
```

con $`\xi_i`$ entre $`x_i`$ y $x$. Para integrar de $`x_i`$ a
$`x_{i+1}`$ conviene cambiar a la variable $`u = (x - x_i)/h`$, que va
de 0 a 1, con $`dx = h\,du`$:

```math
\int_{x_i}^{x_{i+1}} f(x)\, dx = h \int_0^1 \left[f(x_i) + h u\, f'(\xi_i)\right] du
= h f(x_i) + \frac{1}{2} h^2 f'(\xi_i).
```

(Estrictamente, $`\xi_i`$ depende de $x$; como $`x - x_i \ge 0`$ en
todo el panel, el teorema del valor medio para integrales permite
sacar $`f'`$ de la integral evaluada en algún punto del panel, que
seguimos llamando $`\xi_i`$.) El primer término es la regla del
rectángulo, así que el error en un panel es

```math
E_i = \frac{1}{2} h^2 f'(\xi_i).
```

El error de la fórmula compuesta es la suma de los errores de los
$n - 1$ paneles:

```math
E = \sum_{i=0}^{n-2} E_i = \frac{1}{2} h^2 \left[f'(\xi_0) + \cdots + f'(\xi_{n-2})\right]
= \frac{n-1}{2} h^2 \left[\frac{f'(\xi_0) + \cdots + f'(\xi_{n-2})}{n-1}\right]
= \frac{n-1}{2} h^2 f'(\xi).
```

En el tercer paso multiplicamos y dividimos por $n - 1$, el número de
términos; en el cuarto usamos que el promedio de los $`f'(\xi_i)`$ es
el valor de $`f'`$ en algún punto $`\xi`$ entre $a$ y $b$ (teorema del
valor intermedio). Como $(n-1)h = b - a$:

```math
E = \frac{b-a}{2}\, h f'(\xi).
```

Dos observaciones que se repetirán en todas las reglas:

- Sería un error concluir que $E = ch$ con $c$ constante, porque
  $`\xi`$ (y por lo tanto $`f'(\xi)`$) depende de $h$. Lo correcto es
  decir que el error **principal** es $O(h)$.
- El error de la fórmula compuesta, $O(h)$, es un orden peor que el de
  un panel, $`O(h^2)`$: al sumar $`n - 1 \propto 1/h`$ paneles se pierde
  una potencia de $h$.

Un truco útil para comprobar estas fórmulas: $`(b - a) f'(\xi)`$ es
$b - a$ por el promedio de $`f'`$, es decir, la integral de $`f'`$:

```math
(b-a)\, f'(\xi) \approx \int_a^b f'(x)\, dx = f(b) - f(a).
```

Así el error del rectángulo es aproximadamente $`\frac{h}{2}[f(b) - f(a)]`$,
que se puede calcular. Lo mismo vale para las demás reglas con la
derivada que corresponda.

### Regla del punto medio

Igual que el rectángulo, pero la altura es el valor de $f$ en el
**punto medio** del panel:

```math
\int_{x_i}^{x_{i+1}} f(x)\, dx \approx h\, f\!\left(x_i + \frac{h}{2}\right).
```

Es una regla abierta. Su fórmula compuesta necesita $f$ en los puntos
$`x_i + h/2`$, que **no** están en la malla: si solo tenemos una tabla
de valores $`(x_i, f(x_i))`$, no se puede usar. Su error en un panel
y su error compuesto son

```math
E_i = \frac{1}{24} h^3 f''(\xi_i), \qquad E = \frac{b-a}{24}\, h^2 f''(\xi).
```

¡Con la misma forma (un rectángulo) que la regla anterior, el error es
$`O(h^2)`$ en lugar de $O(h)$! El análisis de error y la
implementación se dejan como ejercicio (problema 7.2 de [1]:
desarrollen en Taylor alrededor de $`x_i + h/2`$ hasta segundo
orden).

### Integrar un polinomio interpolante

El rectángulo y el punto medio aproximan $f$ por una constante en
cada panel. El paso natural es aproximarla por una recta, una
parábola, una cúbica, ... e integrar ese polinomio. Para eso hace
falta saber construir el polinomio que pasa por unos puntos dados:
el problema de la **interpolación**, que se estudia a fondo en el
capítulo 6 de [1]. Aquí basta con lo siguiente.

Por $q$ puntos $`(x_j, f(x_j))`$, $`j = 0, 1, \ldots, q-1`$, con las
$`x_j`$ distintas, pasa un único polinomio de grado a lo más $q - 1$
(por dos puntos pasa una recta; por tres, una parábola). Se puede
escribir en la **forma de Lagrange**:

```math
p(x) = \sum_{j=0}^{q-1} f(x_j)\, L_j(x), \qquad
L_j(x) = \prod_{k=0,\, k\ne j}^{q-1} \frac{x - x_k}{x_j - x_k}.
```

Los $`L_j(x)`$ se llaman **polinomios cardinales**. Cada uno es de
grado $q - 1$ y cumple

```math
L_j(x_k) = \delta_{jk} = \begin{cases} 1 & \text{si } j = k, \\ 0 & \text{si } j \ne k, \end{cases}
```

porque en el producto aparece el factor $`(x_k - x_k) = 0`$ si
$`k \ne j`$, y todos los factores valen 1 si $x = x_j$. Por eso
$`p(x_k) = f(x_k)`$: el polinomio sí pasa por los puntos. Por ejemplo,
para dos puntos,

```math
p(x) = f(x_0)\, \frac{x - x_1}{x_0 - x_1} + f(x_1)\, \frac{x - x_0}{x_1 - x_0},
```

que es la recta que pasa por $`(x_0, f(x_0))`$ y $`(x_1, f(x_1))`$.

El **error de la interpolación** es (ec. 6.38 de [1])

```math
f(x) - p(x) = \frac{f^{(q)}(\zeta)}{q!} \prod_{j=0}^{q-1} (x - x_j),
```

con $`\zeta`$ en algún punto del intervalo que contiene a los nodos y a
$x$. En particular, si $f$ es un polinomio de grado menor que $q$, su
derivada $q$-ésima es cero y $p = f$ exactamente.

Volviendo a la integral: en un **intervalo elemental** de $q$ puntos
$`x_i, x_{i+1}, \ldots, x_{i+q-1}`$ (es decir, de $q - 1$ paneles),
aproximamos $f$ por su polinomio interpolante e integramos:

```math
\int_{x_i}^{x_{i+q-1}} f(x)\, dx \approx \int_{x_i}^{x_{i+q-1}} p(x)\, dx
= \sum_{j=0}^{q-1} f(x_{i+j}) \int_{x_i}^{x_{i+q-1}} L_{i+j}(x)\, dx
= \sum_{j=0}^{q-1} w_{i+j}\, f(x_{i+j}),
```

con los **pesos del intervalo elemental**

```math
w_{i+j} = \int_{x_i}^{x_{i+q-1}} L_{i+j}(x)\, dx.
```

Lo importante: **los pesos dependen solo de los polinomios
cardinales, no de $f$**. Se calculan una vez y sirven para cualquier
función. Con $q = 2$ sale la regla del trapecio, con $q = 3$ la de
Simpson.

Usar polinomios de grado alto en una malla equiespaciada da problemas
serios (el fenómeno de Runge, capítulo 6 de [1]); por eso no se usa un
solo polinomio en todo $[a, b]$, sino uno de grado bajo en cada
intervalo elemental, y luego se suman.

### Regla del trapecio

Con $q = 2$ (un panel, dos puntos) los polinomios cardinales son

```math
L_i(x) = \frac{x - x_{i+1}}{x_i - x_{i+1}} = -\frac{x - x_{i+1}}{h}, \qquad
L_{i+1}(x) = \frac{x - x_i}{x_{i+1} - x_i} = \frac{x - x_i}{h},
```

y los pesos (con $`x_{i+1} = x_i + h`$)

```math
w_i = -\frac{1}{h}\int_{x_i}^{x_{i+1}} (x - x_{i+1})\, dx = \frac{h}{2}, \qquad
w_{i+1} = \frac{1}{h}\int_{x_i}^{x_{i+1}} (x - x_i)\, dx = \frac{h}{2}.
```

La regla del trapecio para un panel es el área del trapecio bajo la
recta que une $`(x_i, f(x_i))`$ con $`(x_{i+1}, f(x_{i+1}))`$:

```math
\int_{x_i}^{x_{i+1}} f(x)\, dx \approx \frac{h}{2}\left[f(x_i) + f(x_{i+1})\right].
```

Los pesos suman $h$, el ancho del intervalo elemental. Eso no es
casualidad: para cualquier regla de Newton–Cotes los pesos suman el
ancho del intervalo elemental (problema 7.3 de [1]: tomen $`f(x) = 1`$).

En la fórmula compuesta, cada punto interior pertenece a dos paneles y
aparece dos veces con peso $h/2$:

```math
\int_a^b f(x)\, dx \approx \frac{h}{2} f(x_0) + h f(x_1) + h f(x_2) + \cdots + h f(x_{n-2}) + \frac{h}{2} f(x_{n-1}).
```

Es decir, $`c_i = h\{\tfrac{1}{2}, 1, \ldots, 1, \tfrac{1}{2}\}`$. Es una
regla cerrada. Ojo con la notación: $`w`$ son los pesos de un
intervalo elemental y $`c`$ los de la fórmula compuesta.

#### Error

Integramos el error de interpolación con $q = 2$:

```math
E_i = \int_{x_i}^{x_{i+1}} \frac{f''(\zeta_i)}{2}\, (x - x_i)(x - x_{i+1})\, dx
= \frac{f''(\xi_i)}{2} \int_{x_i}^{x_{i+1}} (x - x_i)(x - x_{i+1})\, dx
= -\frac{1}{12} h^3 f''(\xi_i).
```

Otra vez usamos el teorema del valor medio para integrales, que vale
porque $`(x - x_i)(x - x_{i+1})`$ no cambia de signo en el panel (es
$`\le 0`$). La integral que queda vale $`-h^3/6`$ (háganla con
$`u = (x - x_i)/h`$). Sumando los $n - 1$ paneles, igual que con el
rectángulo,

```math
E = -\frac{b-a}{12}\, h^2 f''(\xi).
```

Observaciones:

- El error contiene una segunda derivada: el trapecio es **exacto
  para polinomios de grado 1** (rectas), lo cual no sorprende.
- El error es $`O(h^2)`$, del mismo orden que el del punto medio. De
  hecho, el del punto medio es la mitad (y de signo contrario): con
  una figura más burda (un rectángulo) el punto medio es más preciso,
  a cambio de no usar los valores de $f$ en la malla.
- El signo: si $f'' > 0$ (función convexa), $E < 0$, es decir, el
  trapecio da un valor mayor que el exacto. Hagan un dibujo: la recta
  queda por encima de la curva.

### El error del trapecio más allá del primer término

Igual que antes, sería un error concluir que $`E = c h^2`$ con $c$
constante. ¿Podemos decir algo más preciso? Sí, y será la base de la
integración de Romberg. La **fórmula de Euler–Maclaurin** (que viene
de los números de Bernoulli; ver el problema 2.21 de [1], o el
problema 7.6 de [1] para una deducción "a mano") da el error del
trapecio compuesto a todos los órdenes:

```math
E = -\frac{h^2}{12}\left[f'(b) - f'(a)\right]
+ \frac{h^4}{720}\left[f'''(b) - f'''(a)\right]
- \frac{h^6}{30\,240}\left[f^{(5)}(b) - f^{(5)}(a)\right]
+ \frac{h^8}{1\,209\,600}\left[f^{(7)}(b) - f^{(7)}(a)\right] - \cdots
```

Esta fórmula dice dos cosas importantes:

1. El error del trapecio tiene **solo potencias pares** de $h$:
   $`E = c_2 h^2 + c_4 h^4 + c_6 h^6 + \cdots`$, con coeficientes que
   no dependen de $h$.
2. Cada coeficiente depende solo de **las derivadas impares en los
   extremos**, $a$ y $b$: lo que pase con las derivadas en medio del
   intervalo no importa.

El primer término coincide con la fórmula de la sección anterior,
usando el truco $`(b-a) f''(\xi) \approx f'(b) - f'(a)`$. Usaremos el
punto 1 en la integración de Romberg y el punto 2 con las funciones
periódicas.

### Regla de Simpson

Con $q = 3$ (dos paneles, tres puntos) se ajusta una **parábola** por
$`x_i, x_{i+1}, x_{i+2}`$. Los polinomios cardinales son

```math
L_i(x) = \frac{(x - x_{i+1})(x - x_{i+2})}{(x_i - x_{i+1})(x_i - x_{i+2})}, \quad
L_{i+1}(x) = \frac{(x - x_i)(x - x_{i+2})}{(x_{i+1} - x_i)(x_{i+1} - x_{i+2})}, \quad
L_{i+2}(x) = \frac{(x - x_i)(x - x_{i+1})}{(x_{i+2} - x_i)(x_{i+2} - x_{i+1})}.
```

Para integrarlos de $`x_i`$ a $`x_{i+2}`$ conviene usar la variable
$`u = (x - x_{i+1})/h`$, medida desde el punto de **en medio**, que va
de $-1$ a $1$. Los denominadores son productos de $`\pm h`$ y $`\pm 2h`$,
y queda

```math
w_i = \frac{h}{2}\int_{-1}^{1} u(u - 1)\, du = \frac{h}{3}, \qquad
w_{i+1} = -h \int_{-1}^{1} (u + 1)(u - 1)\, du = \frac{4h}{3}, \qquad
w_{i+2} = \frac{h}{2}\int_{-1}^{1} (u + 1) u\, du = \frac{h}{3}.
```

La regla de Simpson para dos paneles es

```math
\int_{x_i}^{x_{i+2}} f(x)\, dx \approx \frac{h}{3}\left[f(x_i) + 4 f(x_{i+1}) + f(x_{i+2})\right].
```

Los pesos suman $(1 + 4 + 1)h/3 = 2h$, el ancho del intervalo
elemental. Para la fórmula compuesta se suman intervalos elementales
de dos paneles; cada punto "de unión" pertenece a dos de ellos:

```math
\int_a^b f(x)\, dx \approx \frac{h}{3} f(x_0) + \frac{4h}{3} f(x_1) + \frac{2h}{3} f(x_2) + \cdots
+ \frac{2h}{3} f(x_{n-3}) + \frac{4h}{3} f(x_{n-2}) + \frac{h}{3} f(x_{n-1}),
```

es decir, $`c_i = \frac{h}{3}\{1, 4, 2, 4, \ldots, 2, 4, 1\}`$: peso
$4h/3$ en los puntos con índice impar, $2h/3$ en los interiores con
índice par y $h/3$ en los extremos.

**Muy importante:** como cada parábola usa dos paneles, Simpson
necesita un **número par de paneles**, es decir, un **número impar de
puntos** $n$. Las otras reglas funcionan con cualquier $n$.

#### Error

Esta vez usamos Taylor. Desarrollamos $f$ alrededor del punto de en
medio, $`x_{i+1}`$, hasta cuarto orden:

```math
f(x) = f(x_{i+1}) + (x - x_{i+1}) f'(x_{i+1}) + \frac{1}{2}(x - x_{i+1})^2 f''(x_{i+1})
+ \frac{1}{6}(x - x_{i+1})^3 f'''(x_{i+1}) + \frac{1}{24}(x - x_{i+1})^4 f^{(4)}(\xi_{i+1}).
```

Integramos de $`x_i`$ a $`x_{i+2}`$ con $`u = (x - x_{i+1})/h`$:

```math
\int_{x_i}^{x_{i+2}} f(x)\, dx = h \int_{-1}^{1} \left[f(x_{i+1}) + h u f'(x_{i+1}) + \frac{h^2 u^2}{2} f''(x_{i+1})
+ \frac{h^3 u^3}{6} f'''(x_{i+1}) + \frac{h^4 u^4}{24} f^{(4)}(\xi_{i+1})\right] du
= 2h f(x_{i+1}) + \frac{h^3}{3} f''(x_{i+1}) + \frac{h^5}{60} f^{(4)}(\xi_{i+1}).
```

**Los términos con derivadas impares se cancelaron**, porque
$`u`$ y $`u^3`$ son impares y el intervalo es simétrico. Para que
aparezca la regla de Simpson sustituimos $`f''(x_{i+1})`$ por la
diferencia central para la segunda derivada de la unidad 08 (con paso
$`h`$):

```math
f''(x_{i+1}) = \frac{f(x_i) + f(x_{i+2}) - 2 f(x_{i+1})}{h^2} - \frac{h^2}{12} f^{(4)}(\xi_{i+1}).
```

(Los dos $`\xi_{i+1}`$ son en realidad puntos distintos; el resultado
final no cambia, así que no les ponemos nombres distintos.) Queda

```math
\int_{x_i}^{x_{i+2}} f(x)\, dx = 2h f(x_{i+1}) + \frac{h}{3}\left[f(x_i) + f(x_{i+2}) - 2 f(x_{i+1})\right]
- \frac{h^5}{36} f^{(4)}(\xi_{i+1}) + \frac{h^5}{60} f^{(4)}(\xi_{i+1})
= \frac{h}{3}\left[f(x_i) + 4 f(x_{i+1}) + f(x_{i+2})\right] - \frac{h^5}{90} f^{(4)}(\xi_{i+1}).
```

El error en dos paneles es entonces

```math
E_i = -\frac{1}{90} h^5 f^{(4)}(\xi_{i+1}),
```

y al sumar los $(n-1)/2$ intervalos elementales,

```math
E = -\frac{(n-1)/2}{90}\, h^5 f^{(4)}(\xi) = -\frac{b-a}{180}\, h^4 f^{(4)}(\xi).
```

El error contiene una **cuarta** derivada: Simpson es exacto para
polinomios de **grado 3**, aunque se dedujo con una parábola (de
grado 2). La razón es la cancelación del término de $`f'''`$. El
error $`O(h^4)`$ es mucho mejor que el de las reglas anteriores.

### Resumen de las reglas de Newton–Cotes

El proceso sigue: con una cúbica en tres paneles sale la regla de
**Simpson 3/8**, con un polinomio de grado 4 en cuatro paneles la de
**Boole**. (Su implementación es el problema 7.12 de [1].) La tabla
resume el intervalo elemental de cada regla; por eso las potencias de
$h$ del error son una más que las de las fórmulas compuestas.

| Regla       | Paneles | Polinomio   | Pesos                                       | Error en el intervalo elemental            |
|:------------|:-------:|:------------|:--------------------------------------------|:-------------------------------------------|
| Rectángulo  | 1       | constante   | $h$                                         | $`\frac{1}{2} h^2 f'(\xi)`$                |
| Trapecio    | 1       | recta       | $`\frac{h}{2}(1, 1)`$                       | $`-\frac{1}{12} h^3 f''(\xi)`$             |
| Simpson 1/3 | 2       | parábola    | $`\frac{h}{3}(1, 4, 1)`$                    | $`-\frac{1}{90} h^5 f^{(4)}(\xi)`$         |
| Simpson 3/8 | 3       | cúbica      | $`\frac{3h}{8}(1, 3, 3, 1)`$                | $`-\frac{3}{80} h^5 f^{(4)}(\xi)`$         |
| Boole       | 4       | cuártica    | $`\frac{2h}{45}(7, 32, 12, 32, 7)`$         | $`-\frac{8}{945} h^7 f^{(6)}(\xi)`$        |

Hay un patrón:

- Si el intervalo elemental tiene un número **par** de paneles, la
  regla es exacta para polinomios de un grado **más** que el número
  de paneles (Simpson: 2 paneles, exacta hasta grado 3; Boole: 4
  paneles, hasta grado 5).
- Si tiene un número **impar** de paneles, es exacta hasta el
  **mismo** grado que el número de paneles (trapecio: 1 panel, grado
  1; Simpson 3/8: 3 paneles, grado 3).

Además, las reglas cerradas tienen coeficiente de error negativo y las
abiertas o semiabiertas positivo.

El proceso no puede seguir para siempre: con polinomios de grado alto
en una malla equiespaciada la interpolación se porta mal, y aparecen
pesos negativos (con los problemas de cancelación que eso implica).

### Implementación

Las tres reglas están en
[`fiscomp/integrales.py`](../../fiscomp/integrales.py), como
`rectangulo`, `trapecio` y `simpson`. Todas reciben `(f, a, b, n)`:
la función, los límites y **el número de puntos** (no de paneles),
para poder intercambiarlas sin cambiar nada más. Por ejemplo, el
trapecio:

```python
def trapecio(f, a: float, b: float, n: int) -> float:
    h = (b - a) / (n - 1)
    suma = 0.5 * (f(a) + f(b))
    for i in range(1, n - 1):
        suma += f(a + i * h)
    return h * suma
```

Dos detalles:

- Los puntos se calculan como `a + i * h` y no sumando `x += h` en
  cada vuelta, porque así el error de redondeo de cada $`x_i`$ no se
  acumula (unidad 06).
- Se multiplica por `h` **una sola vez** al final, en lugar de
  multiplicar cada término.

`simpson` revisa que $n$ sea impar y mayor o igual que 3; si no,
levanta `ValueError`. (Si no lo revisara, con $n$ par daría un
resultado equivocado sin avisar.)

### Resultados

El script [`newton_cotes.py`](newton_cotes.py) integra el potencial de
la varilla. Con $n = 51$ puntos ($`h = 0.02`$):

| Regla      | Aproximación      | $E$ = exacto − aprox. |
|:-----------|:------------------|----------------------:|
| rectángulo | 0.884290734035744 | $`-2.9 \times 10^{-3}`$  |
| trapecio   | 0.881361801847610 | $`1.2 \times 10^{-5}`$   |
| Simpson    | 0.881373587255006 | $`-2.4 \times 10^{-10}`$ |

El rectángulo se equivoca en el tercer decimal, el trapecio en el
quinto y Simpson en el décimo. Con $h = 0.02$: el error del rectángulo
es $O(h)$; el del trapecio, $`O(h^2)`$ con $`h^2 = 4 \times 10^{-4}`$,
dos órdenes de magnitud mejor; el de Simpson, $`O(h^4)`$ con
$`h^4 = 1.6 \times 10^{-7}`$ y además un 180 en el denominador.

Las fórmulas de error predicen muy bien estos números. Con el truco
de cambiar $`(b-a) f^{(k)}(\xi)`$ por la diferencia de $`f^{(k-1)}`$ en
los extremos, y las derivadas

```math
f'(x) = -\frac{x}{(1 + x^2)^{3/2}}, \qquad f'''(x) = \frac{x(9 - 6x^2)}{(1 + x^2)^{7/2}},
```

las predicciones son $`-2.93 \times 10^{-3}`$, $`1.178511 \times 10^{-5}`$
y $`-2.357 \times 10^{-10}`$, contra los valores reales
$`-2.92 \times 10^{-3}`$, $`1.178517 \times 10^{-5}`$ y
$`-2.355 \times 10^{-10}`$. (La pequeña diferencia es el término
siguiente del error.)

El script también comprueba para qué polinomios es exacta cada regla
(integrando $`x^k`$ con 5 puntos): el rectángulo solo para constantes,
el trapecio hasta $x$ y Simpson hasta $`x^3`$; con $`x^4`$ Simpson ya
se equivoca ($`-5.2 \times 10^{-4}`$).

Finalmente, calcula el error para $`n = 3, 5, 9, \ldots, 2^{20} + 1`$
puntos (la figura de
[`graficar_newton_cotes.gp`](graficar_newton_cotes.gp), en escala
log-log):

| $n$       | rectángulo              | trapecio                 | Simpson                  |
|----------:|------------------------:|-------------------------:|-------------------------:|
| 5         | $`3.5 \times 10^{-2}`$  | $`1.8 \times 10^{-3}`$   | $`4.0 \times 10^{-6}`$   |
| 65        | $`2.3 \times 10^{-3}`$  | $`7.2 \times 10^{-6}`$   | $`8.8 \times 10^{-11}`$  |
| 1025      | $`1.4 \times 10^{-4}`$  | $`2.8 \times 10^{-8}`$   | $`3.6 \times 10^{-15}`$  |
| 16385     | $`8.9 \times 10^{-6}`$  | $`1.1 \times 10^{-10}`$  | $`2.0 \times 10^{-15}`$  |
| 1048577   | $`1.4 \times 10^{-7}`$  | $`3.4 \times 10^{-14}`$  | $`1.7 \times 10^{-14}`$  |

- Cada regla es una recta de pendiente $-p$ en la gráfica log-log.
  Al duplicar los paneles el error se divide entre 2, 4 y 16 (el
  script lo estima: $p = 1.00$, $2.00$ y $`4.00`$).
- El rectángulo es lentísimo: con un millón de puntos el error todavía
  es $`\approx 10^{-7}`$. Pero sus puntos están sobre una recta: solo
  vemos error de aproximación, no de redondeo.
- El trapecio llega a $`\approx 10^{-14}`$ con un millón de puntos y
  todavía no toca fondo. Compárenlo con la diferencia central de la
  unidad 08, que no bajaba de $`\approx 10^{-10}`$ por la cancelación
  catastrófica: **integrar es un problema mucho mejor condicionado que
  derivar**.
- Simpson llega al épsilon de la máquina con unos mil puntos. Después
  el error ya no baja y, con muchísimos puntos, **vuelve a subir**
  (hasta $`\approx 10^{-14}`$ con un millón): es el error de redondeo
  de sumar un millón de números uno por uno, que crece con el número
  de sumas. Es el mismo problema de las sumas largas de la unidad 06;
  con la suma compensada de Kahan (o con la suma por pares que usa
  NumPy) el error se quedaría cerca de $`10^{-16}`$.

## Integración adaptativa

Hasta aquí medimos el error comparando con la respuesta exacta. En la
práctica no la conocemos: lo normal es que queramos, por ejemplo, 10
cifras correctas, y no sepamos qué $n$ usar ni si podemos confiar en
el resultado. Se puede ir aumentando $n$ a mano y ver si el resultado
deja de cambiar, pero conviene automatizarlo: en la **integración
adaptativa** uno da la función, el intervalo y la tolerancia, y el
método escoge $n$ y regresa la integral junto con una estimación de
su error.

### Duplicar el número de paneles

Usamos el número de paneles $N$ y escribimos el ancho como
$`h_N = (b - a)/N`$. Si duplicamos los paneles, $N' = 2N$, el ancho se
reduce a la mitad: $`h_{N'} = h_N / 2`$.

Con Simpson, el error principal es $`E_N = c\,h_N^4`$. Suponiendo que
$c$ es constante (lo que vale para $h$ chica), la integral exacta
cumple las dos relaciones

```math
I = I_N + c\, h_N^4, \qquad I = I_{N'} + c\, h_{N'}^4.
```

Igualándolas y usando $`h_N = 2h_{N'}`$:

```math
I_{N'} - I_N = c\, h_N^4 - c\, h_{N'}^4 = 16 c\, h_{N'}^4 - c\, h_{N'}^4 = 15 c\, h_{N'}^4 = 15 E_{N'}.
```

Es decir,

```math
E_{N'} = \frac{1}{15}\left(I_{N'} - I_N\right).
```

**Con dos cálculos de la integral, $`I_N`$ e $`I_{N'}`$, estimamos el
error del mejor de ellos sin conocer la respuesta.** El mismo
argumento con el trapecio ($`E \propto h^2`$) y con el rectángulo
($`E \propto h`$) da (problema 7.11 de [1])

```math
E_{N'} = \frac{1}{3}\left(I_{N'} - I_N\right) \quad \text{(trapecio)}, \qquad
E_{N'} = I_{N'} - I_N \quad \text{(rectángulo)}.
```

El denominador es mayor cuanto más precisa es la regla, como debe
ser.

### Antes de programar

- Si el error con $N'$ no es suficientemente chico, se vuelve a
  duplicar, y así hasta alcanzar la tolerancia.
- Nuestras reglas reciben el número de **puntos**, no de paneles. Con
  $N = n - 1$ y $N' = n' - 1$, la relación $N' = 2N$ da

```math
n' = 2n - 1.
```

  (Si $n$ es impar, $n'$ también: bien para Simpson. Duplicar $n$ en
  lugar de $N$ sería un error, especialmente con Simpson.)
- Usamos el error **relativo**, $`|E_{N'}|/|I_{N'}|`$, para pedir un
  número de cifras correctas sin intentar lo imposible: no tiene
  sentido pedir un error absoluto de $`10^{-12}`$ si la integral vale
  $`10^{6}`$.

### Implementación

La función `adaptativa(f, a, b, regla, kmax=20, tol=1e-12)` de
[`fiscomp/integrales.py`](../../fiscomp/integrales.py) recibe **la
regla misma** como argumento (`rectangulo`, `trapecio` o `simpson`)
y escoge el denominador con un diccionario:

```python
DENOMINADORES = {rectangulo: 1, trapecio: 3, simpson: 15}
```

Las funciones de Python son objetos como cualquier otro: se pueden
pasar como argumentos y usar como llaves de un diccionario. Así el
resto del código es el mismo para las tres reglas, y no hace falta una
cascada de `if`/`elif` que repita lo mismo con distinto nombre (que
sería una invitación a errores si después se quiere agregar otra
regla). Empieza con $n = 3$ (dos paneles) y regresa `(valor, n)`, o
`(None, n)` si no alcanzó la tolerancia en `kmax` duplicaciones, como
los métodos de `fiscomp/raices.py`.

### Resultados

El script [`adaptativa_romberg.py`](adaptativa_romberg.py) primero
compara, para Simpson, el error estimado con el real en cada
duplicación:

| $n$ | $`I_{N'}`$        | $E$ estimado            | $E$ real                |
|----:|:------------------|------------------------:|------------------------:|
| 5   | 0.881377596980642 | $`3.8 \times 10^{-5}`$   | $`-4.0 \times 10^{-6}`$  |
| 9   | 0.881373932310656 | $`-2.4 \times 10^{-7}`$  | $`-3.5 \times 10^{-7}`$  |
| 17  | 0.881373609275108 | $`-2.15 \times 10^{-8}`$ | $`-2.23 \times 10^{-8}`$ |
| 65  | 0.881373587107295 | $`-8.758 \times 10^{-11}`$ | $`-8.775 \times 10^{-11}`$ |
| 257 | 0.881373587019886 | $`-3.4295 \times 10^{-13}`$ | $`-3.4317 \times 10^{-13}`$ |

Con pocos paneles la estimación es mala (con $n = 5$ ¡hasta el signo
está mal!): la hipótesis "$c$ constante" solo vale para $h$ chica. Con
más paneles la estimación es excelente. Y si la estimación es tan
buena, ¿por qué no sumársela al resultado, $`I_{N'} + E_{N'}`$? El
script lo hace: con $n = 65$ el error baja de $`8.8 \times 10^{-11}`$
a $`1.7 \times 10^{-13}`$. Esa es justamente la idea de la siguiente
sección.

Después usa `adaptativa` con tolerancia relativa $`10^{-12}`$:

| Regla      | Resultado         | $n$ final | Evaluaciones de $f$ | $`\lvert E \rvert`$ real |
|:-----------|:------------------|----------:|--------------------:|------------------------:|
| rectángulo | no convergió      | 2097153   | 4194302             |                         |
| trapecio   | 0.881373587019082 | 262145    | 524304              | $`4.6 \times 10^{-13}`$ |
| Simpson    | 0.881373587019886 | 257       | 518                 | $`3.4 \times 10^{-13}`$ |

El rectángulo no llega a la tolerancia ni con 20 duplicaciones; el
trapecio necesita más de un cuarto de millón de puntos; Simpson, 257.
Todo consistente con la figura de Newton–Cotes.

Esta versión desperdicia evaluaciones: cada duplicación recalcula todo
desde cero, aunque la mitad de los puntos nuevos ya se había evaluado
(por eso las evaluaciones son casi el doble de $`n`$). El problema 7.13
de [1] muestra cómo reutilizarlas. Otra variante de integración
adaptativa parte el intervalo en dos y pide la mitad de la tolerancia
en cada mitad, y así sucesivamente: conviene si la función cambia
mucho en una región y es "aburrida" en otra, porque solo se agregan
puntos donde hacen falta.

## Integración de Romberg

La integración de Romberg combina la regla del trapecio con la
**extrapolación de Richardson**, la idea del "Para pensar" de la
unidad 08 para las derivadas.

### Extrapolación de Richardson

Supongamos que queremos una cantidad $G$ y la aproximamos con $g(h)$,
cuyo error es una suma de potencias de $h$:

```math
G = g(h) + A h^p + B h^{p+q} + C h^{p+2q} + \cdots,
```

con $A, B, C$ constantes, $p$ el orden del término principal y $q$ el
salto entre un orden y el siguiente. Si escribimos lo mismo con paso
$h/2$,

```math
G = g(h/2) + A \frac{h^p}{2^p} + B \frac{h^{p+q}}{2^{p+q}} + \cdots,
```

multiplicamos esta por $`2^p`$, le restamos la anterior y despejamos
$G$, el término $`Ah^p`$ se cancela:

```math
G = \frac{2^p\, g(h/2) - g(h)}{2^p - 1} + O(h^{p+q}).
```

Con dos cálculos de orden $p$ obtenemos uno de orden $p + q$. Y el
truco se puede repetir: con dos cálculos de orden $p + q$ se obtiene
uno de orden $p + 2q$, etc.

En el lenguaje de las integrales, con $`h_{N'} = h_N/2`$:

```math
I = \frac{2^p I_{N'} - I_N}{2^p - 1} + O(h_N^{p+q}).
```

Para el trapecio, la fórmula de Euler–Maclaurin dice que
$`E = c_2 h^2 + c_4 h^4 + c_6 h^6 + \cdots`$: $p = 2$ y $q = 2$. Entonces

```math
I = \frac{4 I_{N'} - I_N}{3} + O(h^4), \qquad
I = \frac{16 I_{N'} - I_N}{15} + O(h^6), \qquad
I = \frac{64 I_{N'} - I_N}{63} + O(h^8),
```

donde la primera combina dos trapecios ($`O(h^2)`$), la segunda dos
resultados de orden $`O(h^4)`$ y la tercera dos de orden $`O(h^6)`$.
(La segunda es justo "sumarle a $`I_{N'}`$ su error estimado
$`(I_{N'} - I_N)/15`$" que hicimos con Simpson.)

### La receta

Se arma una tabla triangular $`R_{i,j}`$:

- La **columna 0** son trapecios con $`1, 2, 4, 8, \ldots`$ paneles:
  $`R_{0,0} = I_1`$, $`R_{1,0} = I_2`$, $`R_{2,0} = I_4`$, ...
  Tienen error $`O(h^2)`$.
- Cada elemento de la columna $j$ combina, con Richardson, el
  elemento de la izquierda (misma fila, columna $`j - 1`$) y el de
  arriba a la izquierda (fila anterior, columna $`j - 1`$). La columna 1
  tiene error $`O(h^4)`$, la 2 $`O(h^6)`$, y así.

```math
\begin{matrix}
R_{0,0} & & & \\
R_{1,0} & R_{1,1} & & \\
R_{2,0} & R_{2,1} & R_{2,2} & \\
R_{3,0} & R_{3,1} & R_{3,2} & R_{3,3}
\end{matrix}
```

En fórmulas (ec. 7.88 de [1]), usando $`2^{2j} = 4^j`$:

```math
R_{i,0} = I_N \quad (N = 2^i), \qquad
R_{i,j} = \frac{4^j R_{i,j-1} - R_{i-1,j-1}}{4^j - 1} \quad (j = 1, 2, \ldots, i).
```

Para hacer una fila nueva: (1) un trapecio nuevo con el doble de
paneles, en la columna 0, y (2) $i$ pasos de Richardson que usan la
fila anterior. El mejor valor de cada fila es el último, $`R_{i,i}`$;
el proceso termina cuando el último elemento de una fila y el de la
anterior difieren en menos que la tolerancia.

Un dato curioso: la columna 1 es exactamente la regla de Simpson con
$`2^i`$ paneles (problema 7.15 de [1]: escriban $`R_{i,1}`$ en
términos de los valores de $f$ y compárenlo con la fórmula compuesta
de Simpson). Simpson es "trapecio más un paso de Richardson".

Romberg funciona muy bien si $f$ y sus derivadas son suaves; si no, la
fórmula de Euler–Maclaurin no se cumple y los resultados decepcionan.

### Implementación

En [`fiscomp/integrales.py`](../../fiscomp/integrales.py),
`fila_richardson(fila_anterior, r_i0)` arma una fila nueva a partir de
la anterior y del trapecio nuevo, y `romberg(f, a, b, imax=20,
tol=1e-8)` repite el proceso. No hace falta guardar toda la tabla:
basta con la fila actual y la anterior, dos listas. Con
`imprimir=True` muestra la tabla completa.

### Resultados

[`adaptativa_romberg.py`](adaptativa_romberg.py) imprime la tabla para
el potencial de la varilla:

```
0.85355339059
0.87399029080 0.88080259086
0.87953077043 0.88137759698 0.88141593072
0.88091314184 0.88137393231 0.88137368800 0.88137301748
0.88125849242 0.88137360928 0.88137358774 0.88137358615 0.88137358838
0.88134481442 0.88137358842 0.88137358703 0.88137358702 0.88137358702 0.88137358702
```

La primera fila es el trapecio con un panel; la última usa el trapecio
con 32 paneles (33 puntos). El resultado final tiene un error de
$`2 \times 10^{-12}`$, aunque solo pedimos una tolerancia relativa de
$`10^{-8}`$. Como cada trapecio se calcula desde cero, en total se
evaluó $f$ $2 + 3 + 5 + 9 + 17 + 33 = 69$ veces; compárenlo con las
524304 evaluaciones del trapecio adaptativo para un error parecido. (El
problema 7.16 de [1] pide no desperdiciar las evaluaciones.)

El script también imprime el error de cada elemento:

```
  2.8e-02
  7.4e-03   5.7e-04
  1.8e-03   4.0e-06   4.2e-05
  4.6e-04   3.5e-07   1.0e-07   5.7e-07
  1.2e-04   2.2e-08   7.2e-10   8.7e-10   1.4e-09
  2.9e-05   1.4e-09   1.1e-11   1.0e-13   3.3e-12   2.0e-12
```

Hacia abajo el error siempre baja. Hacia la derecha casi siempre, pero
**no siempre**: $`R_{2,2}`$ es peor que $`R_{2,1}`$, $`R_{3,3}`$ peor
que $`R_{3,2}`$ y, en la última fila, el mejor es $`R_{5,3}`$, no
$`R_{5,5}`$. La razón: Richardson supone que los términos de orden
alto del error son más chicos que los de orden bajo. Eso es cierto
para $h$ suficientemente chica, pero los coeficientes de
Euler–Maclaurin contienen derivadas de orden cada vez más alto de $f$,
que aquí crecen rápido; con $h$ grande, el término "despreciable" no
lo es. Moraleja: extrapolar solo sirve en el régimen en el que la
serie del error se porta bien.

## Cuadratura gaussiana

Las reglas de Newton–Cotes fijan los nodos (equiespaciados) y escogen
los $n$ pesos para integrar exactamente un polinomio de grado bajo. La
cuadratura gaussiana da un paso más: **escoger también los nodos**.
Con $2n$ parámetros libres (los $n$ nodos y los $n$ pesos) se pueden
integrar exactamente **todos los polinomios de grado hasta $2n - 1$**.
Con solo $n = 5$ puntos, ¡exacta hasta grado 9!

Como la cuadratura gaussiana es tan precisa, se aplica directamente en
todo el intervalo, sin intervalos elementales ni fórmula compuesta. Se
trabaja en el intervalo estándar $[-1, 1]$ y al final se cambia a
$[a, b]$:

```math
\int_{-1}^{1} f(x)\, dx \approx \sum_{k=0}^{n-1} c_k\, f(x_k).
```

Todas las cuadraturas gaussianas son **abiertas**: los nodos nunca son
$`\pm 1`$.

### El caso de dos puntos

Con $n = 2$ queremos

```math
\int_{-1}^{1} f(x)\, dx = c_0 f(x_0) + c_1 f(x_1)
```

exacta para todos los polinomios de grado hasta $2n - 1 = 3$. Basta
pedirlo para los monomios $1, x, x^2, x^3$ (cualquier polinomio de
grado 3 es una combinación de ellos). Son cuatro ecuaciones para las
cuatro incógnitas:

```math
\int_{-1}^{1} 1\, dx = 2 = c_0 + c_1, \qquad
\int_{-1}^{1} x\, dx = 0 = c_0 x_0 + c_1 x_1,
```

```math
\int_{-1}^{1} x^2\, dx = \frac{2}{3} = c_0 x_0^2 + c_1 x_1^2, \qquad
\int_{-1}^{1} x^3\, dx = 0 = c_0 x_0^3 + c_1 x_1^3.
```

Es un sistema **no lineal**. De la segunda, $`c_0 x_0 = -c_1 x_1`$;
sustituyendo en la cuarta, $`c_0 x_0 (x_0^2 - x_1^2) = 0`$, así que
$`x_0^2 = x_1^2`$, y como los nodos son distintos, $`x_0 = -x_1`$. Con
la segunda, $`c_0 = c_1`$, y con la primera $`c_0 = c_1 = 1`$. La
tercera da $`2 x_0^2 = 2/3`$:

```math
c_0 = c_1 = 1, \qquad x_0 = -\frac{1}{\sqrt{3}}, \qquad x_1 = \frac{1}{\sqrt{3}},
```

```math
\int_{-1}^{1} f(x)\, dx \approx f\!\left(-\frac{1}{\sqrt{3}}\right) + f\!\left(\frac{1}{\sqrt{3}}\right).
```

Con dos puntos, exacta hasta grado 3; Simpson necesitaba tres puntos
para lo mismo. (Con $n = 1$ sale la regla del punto medio: problema
7.17 de [1].)

Para $n$ más grande este camino lleva a sistemas no lineales cada vez
peores (es el problema 5.22 de [1]). Hay una forma mucho mejor.

### El caso general: los nodos

En la unidad 11 encontramos las raíces de los **polinomios de
Legendre** $`P_n(x)`$. Ahora veremos por qué importan tanto. La
propiedad que necesitamos es su **ortogonalidad** en $[-1, 1]$ (ec.
7.110 de [1]):

```math
\int_{-1}^{1} P_n(x)\, P_m(x)\, dx = \frac{2}{2n + 1}\, \delta_{nm}.
```

Como $`P_0, P_1, \ldots, P_{n-1}`$ tienen grados $`0, 1, \ldots, n-1`$,
cualquier polinomio $Q(x)$ de grado menor que $n$ es una combinación
de ellos, y por lo tanto

```math
\int_{-1}^{1} Q(x)\, P_n(x)\, dx = 0 \qquad \text{si } Q \text{ tiene grado menor que } n.
```

El argumento (problema 7.22 de [1]; en la sección 7.5.2 de [1] se hace
de otra forma, con interpolación de Hermite) va así. Sea $f$ un
polinomio de grado hasta $2n - 1$. Lo dividimos entre $`P_n`$, como en
la deflación de la unidad 11:

```math
f(x) = Q(x)\, P_n(x) + R(x),
```

donde el cociente $Q$ y el residuo $R$ tienen grado hasta $n - 1$.
Integrando,

```math
\int_{-1}^{1} f(x)\, dx = \underbrace{\int_{-1}^{1} Q(x)\, P_n(x)\, dx}_{=\,0} + \int_{-1}^{1} R(x)\, dx = \int_{-1}^{1} R(x)\, dx.
```

Ahora tomamos $n$ nodos cualesquiera $`x_k`$ y los pesos
**interpolatorios**, como en Newton–Cotes,

```math
c_k = \int_{-1}^{1} L_k(x)\, dx,
```

con $`L_k`$ los polinomios cardinales de esos nodos. Como $R$ tiene
grado menor que $n$, su polinomio interpolante es él mismo y la regla
es exacta para él: $`\int R = \sum_k c_k R(x_k)`$. Hasta aquí no
ganamos nada. El truco: **si los nodos son las raíces de $`P_n`$**,

```math
f(x_k) = Q(x_k) \underbrace{P_n(x_k)}_{=\,0} + R(x_k) = R(x_k),
```

y entonces

```math
\int_{-1}^{1} f(x)\, dx = \int_{-1}^{1} R(x)\, dx = \sum_{k=0}^{n-1} c_k R(x_k) = \sum_{k=0}^{n-1} c_k f(x_k).
```

**Con los nodos en las $n$ raíces de $`P_n(x)`$, la regla es exacta
para todos los polinomios de grado hasta $2n - 1$.** Por eso se llama
cuadratura de **Gauss–Legendre**, y por eso se trabaja en $[-1, 1]$,
el intervalo de ortogonalidad de los polinomios de Legendre.

No se puede llegar a grado $2n$: el polinomio
$`f(x) = (x - x_0)^2 (x - x_1)^2 \cdots (x - x_{n-1})^2`$, de grado
$2n$, es positivo salvo en los nodos, así que su integral es positiva,
pero la regla da $`\sum_k c_k f(x_k) = 0`$.

Fíjense en cuántas cosas del curso se juntaron: los polinomios de
Legendre y su recurrencia, sus raíces con Newton (unidad 11), la
división de polinomios y la interpolación de Lagrange.

### Los pesos

La regla es exacta para el polinomio $`L_j(x)`$, de grado $n - 1$, y
como $`L_j(x_k) = \delta_{jk}`$,

```math
\int_{-1}^{1} L_j(x)\, dx = \sum_{k=0}^{n-1} c_k L_j(x_k) = c_j,
```

que es la misma fórmula de los pesos de Newton–Cotes, pero en todo el
intervalo. Calcular esa integral para $n$ general requiere más
trabajo (la identidad de Christoffel–Darboux, sección 7.5.2.2 de [1]),
y el resultado final es una fórmula muy sencilla:

```math
c_j = \frac{2}{(1 - x_j^2)\left[P_n'(x_j)\right]^2}.
```

Solo hace falta $`P_n'`$ en los nodos, y la función `legendre` de
[`fiscomp/polinomios.py`](../../fiscomp/polinomios.py) ya calcula
$`P_n`$ y $`P_n'`$.

Dos propiedades de los pesos:

- **Suman 2.** Aplicando la regla a $f(x) = 1$:
  $`\sum_k c_k = \int_{-1}^{1} dx = 2`$ (sería $b - a$ en $`[a, b]`$).
- **Son todos positivos.** $`L_j^2`$ tiene grado $`2n - 2 \le 2n - 1`$,
  así que la regla es exacta para él:
  $`0 < \int_{-1}^{1} L_j^2\, dx = \sum_k c_k L_j(x_k)^2 = c_j`$.
  En las reglas de Newton–Cotes de grado alto, en cambio, aparecen
  pesos negativos, con la cancelación que eso implica.

### El error

Sin demostración (sección 7.5.2.3 de [1]; sale de integrar el error de
la interpolación de Hermite), el error de Gauss–Legendre con $n$ puntos
en $[a, b]$ es

```math
E = \frac{(b - a)^{2n+1} (n!)^4}{(2n + 1)\left[(2n)!\right]^3}\, f^{(2n)}(\xi),
```

con $`\xi`$ en $(a, b)$. En [1] la fórmula está escrita para $[-1, 1]$,
es decir, con $b - a = 2$; ¡ojo!, en otro intervalo hay que usar el
$b - a$ que corresponda. La derivada $2n$-ésima confirma que la regla
es exacta hasta grado $2n - 1$.

Así escrita es difícil de interpretar. Con la fórmula de Stirling
para los factoriales queda, para $n$ grande,

```math
E \sim \frac{\pi}{4^n} \left(\frac{b - a}{2}\right)^{2n+1} \frac{f^{(2n)}(\xi)}{(2n)!}.
```

El cociente $`f^{(2n)}/(2n)!`$ es como el de un término de una serie
de Taylor, y muchas veces está acotado. Si es así, al pasar de $n$ a
$n + 1$ puntos el error se divide entre aproximadamente
$`4 \cdot 4/(b-a)^2`$ (entre 4 en $[-1, 1]$, entre 16 en $`[0, 1]`$).
**El error baja exponencialmente con $n$**, mientras que con Simpson
baja como una potencia, $`n^{-4}`$. Es la diferencia entre una ley de
potencias y una exponencial.

### De $[-1, 1]$ a $[a, b]$

Con el cambio de variable

```math
t = \frac{b + a}{2} + \frac{b - a}{2}\, x, \qquad dt = \frac{b - a}{2}\, dx,
```

que manda $x = -1$ a $t = a$ y $x = 1$ a $t = b$,

```math
\int_a^b f(t)\, dt = \frac{b - a}{2} \int_{-1}^{1} f\!\left(\frac{b + a}{2} + \frac{b - a}{2}\, x\right) dx
\approx \frac{b - a}{2} \sum_{k=0}^{n-1} c_k\, f\!\left(\frac{b + a}{2} + \frac{b - a}{2}\, x_k\right).
```

Se puede ver como una suma de rectángulos, cada uno con altura
$`f(t_k)`$ y ancho $`(b - a)c_k/2`$, todos distintos.

### Implementación

En [`fiscomp/integrales.py`](../../fiscomp/integrales.py):

- `gauss_legendre_parametros(n)` regresa los nodos (con
  `raices_legendre` de la unidad 11) y los pesos (con `legendre`).
- `gauss_legendre(f, a, b, n)` hace el cambio de intervalo y la suma.
  Tiene la misma interfaz `(f, a, b, n)` que las reglas de
  Newton–Cotes.

El código es muy corto porque el trabajo pesado (las raíces) ya estaba
hecho.

### Resultados

[`gauss_legendre.py`](gauss_legendre.py) comprueba primero la regla
de dos puntos con monomios (exacta hasta $`x^3`$; con $`x^4`$ da
$0.2222$ en lugar de $`0.4`$) e imprime los nodos y pesos. Por ejemplo,
para $n = 3$:

| $`x_k`$              | $`c_k`$            |
|:---------------------|:-------------------|
| $-0.7745966692414834$ | $0.5555555555555552$ |
| $0$                   | $0.8888888888888888$ |
| $0.7745966692414834$  | $0.5555555555555552$ |

(Son $`\pm\sqrt{3/5}`$ con peso $5/9$, y $0$ con peso $8/9$.) Los pesos
suman 2 hasta el redondeo y son positivos, aun con $n = 50$. También
comprueba que con $n$ puntos $`x^{2n-1}`$ se integra exactamente y
$`x^{2n}`$ ya no.

Con el potencial de la varilla:

| $n$ | Aproximación      | $`\lvert E \rvert`$    | $`\lvert E \rvert`$ anterior / $`\lvert E \rvert`$ |
|----:|:------------------|----------------------:|------:|
| 2   | 0.881789806444545 | $`4.2 \times 10^{-4}`$  | 31.4  |
| 3   | 0.881331201937916 | $`4.2 \times 10^{-5}`$  | 9.8   |
| 4   | 0.881375223072513 | $`1.6 \times 10^{-6}`$  | 25.9  |
| 5   | 0.881373570698726 | $`1.6 \times 10^{-8}`$  | 100.2 |
| 6   | 0.881373584914560 | $`2.1 \times 10^{-9}`$  | 7.8   |
| 7   | 0.881373587172144 | $`1.5 \times 10^{-10}`$ | 13.8  |
| 8   | 0.881373587014753 | $`4.8 \times 10^{-12}`$ | 31.9  |
| 9   | 0.881373587019520 | $`2.2 \times 10^{-14}`$ | 215.7 |

Con dos puntos ya hay tres decimales correctos, y con 9 el error es
del orden de $`10^{-14}`$. Para un error menor que $`10^{-11}`$ se
necesitan: Gauss, 8 puntos; Simpson, 129 puntos; Romberg, 69
evaluaciones; el trapecio, 65537 puntos. El error baja entre 8 y 216
veces por cada punto que se agrega; en promedio, unas 30 veces, algo
más que el 16 que predice la fórmula en $`[0, 1]`$ si
$`f^{(2n)}/(2n)!`$ está acotado. La figura de
[`graficar_gauss_legendre.gp`](graficar_gauss_legendre.gp) compara con
Simpson en escala semilogarítmica: Gauss es una recta (exponencial) y
Simpson una curva que se aplana (potencia).

Para comprobar la fórmula del error se necesita conocer
$`f^{(2n)}`$. Con $`f(x) = e^x`$ en $[0, 1]$, $`f^{(2n)}(\xi) = e^\xi`$
está entre 1 y $e$, así que el error debe estar entre $K$ y $eK$, con
$K$ el coeficiente de la fórmula:

| $n$ | $K$                      | $E$ real                 | $eK$                     | $K$ con $b - a = 2$      |
|----:|-------------------------:|-------------------------:|-------------------------:|-------------------------:|
| 2   | $`2.3 \times 10^{-4}`$   | $`3.9 \times 10^{-4}`$   | $`6.3 \times 10^{-4}`$   | $`7.4 \times 10^{-3}`$   |
| 3   | $`5.0 \times 10^{-7}`$   | $`8.2 \times 10^{-7}`$   | $`1.3 \times 10^{-6}`$   | $`6.3 \times 10^{-5}`$   |
| 4   | $`5.6 \times 10^{-10}`$  | $`9.3 \times 10^{-10}`$  | $`1.5 \times 10^{-9}`$   | $`2.9 \times 10^{-7}`$   |

Se cumple siempre. La última columna es lo que daría la fórmula
escrita para $[-1, 1]$: sobrestima el error por un factor
$`2^{2n+1}`$.

Una desventaja de Gauss: con cada $n$ los nodos son **todos
distintos**, así que al aumentar $n$ no se puede reutilizar ninguna
evaluación de $f$ (con el trapecio, al duplicar los paneles, sí). Hay
variantes que lo resuelven (la cuadratura de Gauss–Kronrod agrega
puntos nuevos a los de Gauss; la de Clenshaw–Curtis usa nodos de
Chebyshev, que sí se anidan; problema 7.24 de [1]). En la práctica,
se puede empezar con, digamos, $n = 10$ e ir aumentando $n$ para
comprobar la convergencia.

### Otras cuadraturas gaussianas

El mismo argumento funciona para integrales con una **función de
peso** $`w(x) \ge 0`$:

```math
\int_a^b w(x)\, f(x)\, dx \approx \sum_{k=0}^{n-1} c_k\, f(x_k).
```

La regla es exacta si $f$ es un polinomio de grado hasta $2n - 1$,
aunque el integrando completo $w f$ no sea un polinomio ($`w`$ puede ser
cualquier función integrable, incluso singular). Los nodos son las
raíces de los polinomios ortogonales con el producto
$`\int_a^b w\, p\, q\, dx`$:

| Método           | $w(x)$                          | Intervalo            |
|:-----------------|:--------------------------------|:---------------------|
| Gauss–Legendre   | $1$                             | $[-1, 1]$            |
| Gauss–Chebyshev  | $`1/\sqrt{1 - x^2}`$            | $[-1, 1]$            |
| Gauss–Laguerre   | $`x^\alpha e^{-x}`$             | $`[0, \infty)`$      |
| Gauss–Hermite    | $`e^{-x^2}`$                    | $`(-\infty, \infty)`$ |

(Gauss–Hermite usa los polinomios de Hermite, los del oscilador
armónico de la práctica 5; el "Hermite" de la interpolación de Hermite
es otra cosa.) Los nodos y pesos de estas cuadraturas están
calculados y tabulados.

## Complicaciones

Todo lo anterior supone que $f$ se aproxima bien, localmente, por un
polinomio: que su serie de Taylor se porta bien. Hay muchos casos
razonables en los que no; por ejemplo, como decía Forman Acton, los
polinomios no tienen asíntotas. Los ejemplos de esta sección están en
[`complicaciones.py`](complicaciones.py).

### Funciones periódicas

Con Simpson y Gauss disponibles, se diría que el trapecio, con su
error $`O(h^2)`$, no sirve para nada. Falso. La fórmula de
Euler–Maclaurin dice que cada término del error del trapecio es
proporcional a una **diferencia de derivadas impares en los
extremos**. Si $f$ es periódica y se integra sobre un periodo
completo, $`f'(a) = f'(b)`$, $`f'''(a) = f'''(b)`$, etc.: **todos los
términos son cero** y el error baja mucho más rápido que cualquier
potencia de $h$ (se dice que tiene precisión espectral).

Con $`\int_0^{2\pi} e^{\sin 2x}\, dx = 2\pi I_0(1)`$, con $`I_0`$ una
función de Bessel modificada:

| $n$ | $`\lvert E \rvert`$ trapecio | $`\lvert E \rvert`$ Simpson | $`\lvert E \rvert`$ Gauss |
|----:|------------------------:|------------------------:|------------------------:|
| 9   | $`3.4 \times 10^{-2}`$  | $`6.0 \times 10^{-1}`$  | $`2.0 \times 10^{-2}`$  |
| 17  | $`1.3 \times 10^{-6}`$  | $`1.2 \times 10^{-2}`$  | $`1.3 \times 10^{-4}`$  |
| 25  | $`6.5 \times 10^{-12}`$ | $`9.4 \times 10^{-5}`$  | $`3.4 \times 10^{-7}`$  |

y con $`\int_0^{2\pi} dx/(2 + \cos x) = 2\pi/\sqrt{3}`$ pasa lo mismo
(con 25 puntos: trapecio $`1.4 \times 10^{-13}`$, Simpson
$`3.3 \times 10^{-7}`$, Gauss $`6.7 \times 10^{-9}`$). El trapecio le
gana a Gauss, y Simpson es **peor** que el trapecio: como
$`S = (4T_{2N} - T_N)/3`$, Simpson arrastra el error del trapecio con
la mitad de paneles. Ver también el problema 7.27 de [1].

### Singularidades

Si el integrando (o una de sus derivadas) es singular en un punto
interior, se parte el intervalo para que la singularidad quede en un
extremo. Cinco ejemplos de los trucos que se usan:

**Singularidad en el extremo izquierdo.**

```math
I_A = \int_0^2 \frac{\sin x}{\sqrt{x}}\, dx.
```

Un método cerrado necesita evaluar en $x = 0$: el trapecio da
`ZeroDivisionError`. (El integrando tiene límite 0 en $x = 0$, pero
los `float` no saben de la regla de L'Hôpital.) Gauss, que es abierto,
sí funciona, pero lento: con 40 puntos el error todavía es
$`4 \times 10^{-6}`$. La solución es un cambio de variable,
$`u = \sqrt{x}`$ ($`x = u^2`$, $`dx = 2u\,du`$):

```math
I_A = \int_0^{\sqrt{2}} 2 \sin(u^2)\, du,
```

sin singularidades; Gauss con 10 puntos da un error de
$`10^{-14}`$.

**Derivada singular.**

```math
I_B = \int_0^2 \sqrt{x}\, \sin x\, dx.
```

El integrando no es singular, pero sus derivadas sí lo son en $x = 0$.
Las fórmulas de error de las reglas suponen derivadas acotadas, así
que el orden de convergencia puede empeorar. Tres soluciones:

1. El mismo cambio de variable, $`u = \sqrt{x}`$:
   $`I_B = \int_0^{\sqrt{2}} 2u^2 \sin(u^2)\, du`$, cuyo integrando
   tiene todas sus derivadas.
2. Partir el intervalo en $[0, 0.01]$ y $[0.01, 2]$: en el segundo no
   hay problema, y en el primero, como $x$ es chica, se puede
   desarrollar $`\sin x`$ en Taylor e integrar término a término
   analíticamente.
3. **Restar la singularidad**: sumar y restar una función que se
   integre analíticamente y tenga el mismo mal comportamiento.
   Aquí, cerca de 0, $`\sqrt{x}\sin x \approx \sqrt{x}\, x`$:

```math
I_B = \int_0^2 \sqrt{x}\,(\sin x - x)\, dx + \int_0^2 x^{3/2}\, dx
= \int_0^2 \sqrt{x}\,(\sin x - x)\, dx + \frac{8\sqrt{2}}{5}.
```

   El integrando que queda va como $`x^{7/2}`$ cerca de 0: sus
   primeras tres derivadas son continuas. (Para $x$ chica,
   $`\sin x - x`$ sufre cancelación; ver unidad 06. Aquí no importa
   porque esos valores son minúsculos, pero se puede usar Taylor.)

El script mide el orden de convergencia $p$ (al duplicar los paneles el
error se divide entre $`2^p`$):

| Forma                    | Trapecio | Simpson |
|:-------------------------|:--------:|:-------:|
| directa                  | 2.08     | 2.50    |
| $`u = \sqrt{x}`$         | 2.01     | 4.00    |
| restando la singularidad | 2.00     | 5.07    |

Directamente, el trapecio conserva su orden 2, pero Simpson baja de 4
a 2.5: la derivada singular estropea los términos de orden alto del
error, y una regla es tan buena como su peor término. En general, si
$`f \sim x^{k + 1/2}`$ cerca del extremo, aparece en el error un
término $`\sim h^{k + 3/2}`$. Con $`\sqrt{x}\cos x`$ (que va como
$`x^{1/2}`$) hasta el trapecio baja a orden 1.5 (problema 7.28 de [1]).

**Singularidad en el extremo derecho.**

```math
I_C = \int_0^1 \frac{\sin x}{\sqrt{1 - x}}\, dx.
```

Primero se lleva la singularidad al origen con $u = 1 - x$ (los signos
del diferencial y de los límites se cancelan), y después
$`v = \sqrt{u}`$:

```math
I_C = \int_0^1 \frac{\sin(1 - u)}{\sqrt{u}}\, du = \int_0^1 2 \sin(1 - v^2)\, dv.
```

Con 20 puntos de Gauss, la forma directa da $`1.151\ldots`$ (¡ni el
primer decimal está bien!) y la transformada $1.186984444779238$.

**Singularidades en los dos extremos.**

```math
I_D = \int_0^1 \frac{\sin x}{\sqrt{x(1 - x)}}\, dx.
```

Se parte a mano en $x = 1/2$ (o en cualquier otro punto). En la mitad
izquierda se usa $`u = \sqrt{x}`$ y en la derecha $u = 1 - x$ y luego
$`v = \sqrt{u}`$. Las dos mitades quedan

```math
I_D = \int_0^{1/\sqrt{2}} \frac{2\sin(u^2)}{\sqrt{1 - u^2}}\, du + \int_0^{1/\sqrt{2}} \frac{2\sin(1 - v^2)}{\sqrt{1 - v^2}}\, dv,
```

sin singularidades (el denominador ya no se anula), y Gauss con 20
puntos en cada mitad da $1.413485450277292$.

**Otra vez en los dos extremos.**

```math
I_E = \int_{-1}^{1} \frac{\sin x}{\sqrt{1 - x^2}}\, dx.
```

Se podrían hacer más cambios de variable, pero esta integral **ya
tiene una forma estándar**: es Gauss–Chebyshev con $`f(x) = \sin x`$.
Sus nodos y pesos son muy sencillos: $`x_k = \cos\frac{(2k + 1)\pi}{2n}`$
y $`c_k = \pi/n`$. Y aquí hay una lección más: el integrando es
**impar** en un intervalo simétrico, así que $`I_E = 0`$ sin hacer
ninguna cuenta (Gauss–Chebyshev con 5 puntos da $`10^{-15}`$). Con
$`\cos x`$ en lugar de $`\sin x`$ la integral vale $`\pi J_0(1)`$
(función de Bessel) y Gauss–Chebyshev llega al redondeo con 8 puntos.
**Antes de usar trucos, revisen si la integral tiene una forma
estándar o una simetría.**

### Intervalos infinitos

**Un infinito.**

```math
I_F = \int_1^\infty \frac{e^{-x}}{x + 1}\, dx.
```

Una opción es cortar el intervalo en algún $L$ grande. Pero ¿qué tan
grande? Y si se agranda $L$ hay que usar más puntos, la mayoría de los
cuales se desperdician en la cola, donde el integrando es minúsculo.
Con Simpson y 101 puntos, el error con $L = 5, 10, 20, 40$ es
$`9.8 \times 10^{-4}`$, $`3.5 \times 10^{-6}`$, $`6.2 \times 10^{-6}`$ y
$`1.0 \times 10^{-4}`$: primero baja (porque se corta menos cola) y
luego sube (porque los puntos se dispersan).

Mejor un cambio de variable, $u = 1/x$ ($`dx = -du/u^2`$):

```math
I_F = \int_0^1 \frac{e^{-1/u}}{u(u + 1)}\, du,
```

en un intervalo finito. En $u = 0$ la fórmula divide entre cero, pero
**no es una singularidad de verdad**: $`e^{-1/u}`$ tiende a cero más
rápido que cualquier potencia de $u$, así que el integrando tiende a 0
suavemente. Basta con definirlo como 0 en $u = 0$. Con 51 puntos,
Gauss da un error de $`4 \times 10^{-15}`$ contra el valor exacto
$`e\,E_1(2)`$ ($`E_1`$ es la integral exponencial).

**Otro infinito.** El truco $u = 1/x$ funcionó porque el otro extremo
no era cero. Con

```math
I_G = \int_0^\infty \frac{dx}{\sqrt{x^8 + x}}
```

seguiría quedando un extremo infinito. Se puede partir en $[0, 1]$ y
$`[1, \infty)`$ y usar un cambio distinto en cada parte, o usar una sola
transformación para todo el intervalo:

```math
u = \frac{1}{1 + x}, \qquad x = \frac{1 - u}{u}, \qquad dx = -\frac{du}{u^2},
```

que manda $x = 0$ a $u = 1$ y $`x = \infty`$ a $u = 0$. (No es la única:
$u = x/(1 + x)$ también sirve.) Con ella,

```math
I_G = \int_0^1 \frac{u^2}{\sqrt{(1 - u)^8 + u^7 (1 - u)}}\, du,
```

que ya no tiene el infinito, pero sí una singularidad en $u = 1$.
Quitarla con los trucos de la sección anterior se deja como ejercicio
(problema 7.29 de [1]).

**Dos infinitos.**

```math
I_H = \int_{-\infty}^{\infty} \frac{e^{-x^2}}{\sqrt{x^2 + 1}}\, dx.
```

Se parte en $`(-\infty, 0]`$ y $`[0, \infty)`$; como el integrando es par,
basta con calcular la mitad y multiplicar por 2. Con
$u = 1/(1 + x)$ la integral de 0 a infinito queda en $[0, 1]$ (el
integrando también tiende a 0 en $`u = 0`$), y Gauss converge a
$`1.524109385773\ldots`$ con unos 80 puntos. Pero esta integral también
tiene forma estándar: es Gauss–Hermite con
$`f(x) = 1/\sqrt{x^2 + 1}`$. En general: para integrales de
$`-\infty`$ a $`\infty`$ piensen en Gauss–Hermite, y de 0 a $`\infty`$ en
Gauss–Laguerre.

### Integrales en varias dimensiones

Una integral en dos dimensiones se reduce a integrales en una
dimensión (teorema de Fubini):

```math
I = \int_a^b \int_a^b f(x, y)\, dx\, dy = \int_a^b F(y)\, dy, \qquad F(y) = \int_a^b f(x, y)\, dx.
```

Con cualquier regla de la forma $`\sum c_i f(x_i)`$ en cada variable,

```math
I \approx \sum_{j=0}^{n-1} c_j F(y_j) \approx \sum_{i=0}^{n-1} \sum_{j=0}^{n-1} c_i c_j\, f(x_i, y_j).
```

En el script, `gauss_legendre_2d` lo hace pasándole a
`gauss_legendre` una función $F(y)$ que a su vez llama a
`gauss_legendre`. Con $`e^{-(x^2 + y^2)}`$ en $`[0, 1] \times [0, 1]`$
el error con 8 puntos por variable (64 evaluaciones) es de
$`10^{-14}`$. Funciona muy bien en dos o tres dimensiones.

El problema aparece al aumentar la dimensión $d$. Con $n$ puntos por
variable, el número total de evaluaciones es $`y = n^d`$, y en la
práctica **evaluar $f$ es lo más caro**. Si la regla tiene error
$`O(h^p) = O(n^{-p})`$ en una dimensión, en términos de las
evaluaciones totales el error es

```math
E = O\left(y^{-p/d}\right).
```

Al duplicar el trabajo ($`y \to 2y`$), el error se divide entre
$`2^{p/d}`$. Para Simpson ($`p = 4`$): entre 16 en una dimensión, 4 en
dos, 2.5 en tres, 1.32 en diez y 1.028 en cien. **En muchas
dimensiones, duplicar el esfuerzo casi no sirve de nada**: es la
**maldición de la dimensión**. (Problema 7.38 de [1]: una integral en
cinco dimensiones.)

El método de Monte Carlo, tema de la [unidad 14](../14_monte_carlo/), tiene un error
que baja como $`y^{-1/2}`$ **sin importar la dimensión**: al duplicar
$y$ el error se divide entre $`\sqrt{2} \approx 1.41`$, también en
cien dimensiones. Por eso en una o pocas dimensiones se usan los
métodos de esta unidad, y en muchas, Monte Carlo.

### ¿Qué método usar?

- No hay sustituto para **graficar el integrando** y pensar antes de
  integrar.
- Si un truco analítico elimina una singularidad (en la función o en
  sus derivadas) o un intervalo infinito, úsenlo antes.
- Si el integrando es periódico y se integra sobre periodos
  completos, el trapecio compuesto es excelente.
- Si la integral (propia o impropia) tiene la forma de una cuadratura
  gaussiana estándar, usen sus nodos y pesos tabulados. Y revisen las
  simetrías.
- Para integrandos suaves con alta precisión: Romberg o
  Gauss–Legendre.
- Si se necesita reutilizar las evaluaciones al aumentar $n$: una
  regla de Newton–Cotes (o Clenshaw–Curtis).
- Si no importa tanto la precisión pero sí tener un error confiable
  (siempre que el integrando sea suave), o si los puntos tienen que
  ser equiespaciados (por ejemplo, datos): Simpson adaptativo. Si hay
  un número par de puntos, se usa Simpson en todos menos el último
  panel y el trapecio en ese.
- En varias dimensiones: cuadratura gaussiana en pocas dimensiones,
  Monte Carlo en muchas.

## Contenido

- [`fiscomp/integrales.py`](../../fiscomp/integrales.py): las reglas
  de Newton–Cotes `rectangulo`, `trapecio` y `simpson`; la integración
  adaptativa `adaptativa` (con el diccionario `DENOMINADORES`); la
  integración de Romberg `romberg` y `fila_richardson`; la cuadratura
  de Gauss–Legendre `gauss_legendre_parametros` y `gauss_legendre`
  (que usan `raices_legendre` y `legendre` de
  [`fiscomp/polinomios.py`](../../fiscomp/polinomios.py)).
- [`newton_cotes.py`](newton_cotes.py): las tres reglas con el
  potencial de la varilla y $n = 51$; el error real contra el que
  predicen las fórmulas; para qué polinomios es exacta cada regla; y
  el error contra $n$ hasta un millón de puntos, con el orden
  estimado. Guarda en `datos/` los datos de la figura.
- [`graficar_newton_cotes.gp`](graficar_newton_cotes.gp): el error de
  las tres reglas contra $n$ en escala log-log (después de correr
  `newton_cotes.py`).
- [`adaptativa_romberg.py`](adaptativa_romberg.py): el error estimado
  de Simpson contra el real al duplicar los paneles; la integración
  adaptativa con las tres reglas, contando evaluaciones de $f$; la
  tabla de Romberg y el error de cada elemento; y la columna 1 de
  Romberg comparada con Simpson.
- [`gauss_legendre.py`](gauss_legendre.py): la regla de dos puntos;
  los nodos y pesos para $`n = 2, \ldots, 5`$ (y su suma y signo para
  $n$ grande); la exactitud hasta grado $2n - 1$; el potencial de la
  varilla con $`n = 1, \ldots, 12`$ comparado con Simpson; y la fórmula
  del error con $`e^x`$. Guarda en `datos/` los datos de la figura.
- [`graficar_gauss_legendre.gp`](graficar_gauss_legendre.gp): el
  error de Gauss–Legendre y de Simpson contra $n$ en escala
  semilogarítmica (después de correr `gauss_legendre.py`).
- [`complicaciones.py`](complicaciones.py): dos funciones periódicas
  con el trapecio, Simpson y Gauss; las integrales singulares
  $`I_A`$ a $`I_E`$ (con Gauss–Chebyshev); los intervalos infinitos
  $`I_F`$ e $`I_H`$; una integral doble con Gauss–Legendre en cada
  variable; y la maldición de la dimensión.

Se corren desde la raíz del repositorio (con el `.venv` activado), por
ejemplo `python3 unidades/12_integrales/newton_cotes.py`. Los `.gp` se
corren desde la carpeta de la unidad, por ejemplo
`gnuplot graficar_newton_cotes.gp`.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
