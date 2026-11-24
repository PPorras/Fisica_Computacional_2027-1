# Unidad 11 — Ceros y mínimos

## Temas
- **Física computacional:** ecuaciones no lineales; ejemplos de
  física (la ecuación de estado de van der Waals, el pozo cuadrado
  finito en mecánica cuántica, la fuerza gravitacional de dos masas en
  posiciones desconocidas); los problemas a resolver: los ceros de una
  función de una variable, los ceros de un polinomio, los sistemas de
  ecuaciones no lineales y la minimización de una función; la
  ecuación de ejemplo $`e^{x - \sqrt{x}} - x = 0`$; métodos con
  intervalo y métodos abiertos; el número de condición de una raíz;
  orden de convergencia y criterios de paro; la iteración de punto
  fijo, su convergencia y la relación entre el criterio de paro y el
  error real; el método de bisección, su convergencia y cuándo falla;
  el método de Newton, su convergencia cuadrática, raíces múltiples y
  otros problemas; el método de la secante y su orden de convergencia
  (la razón áurea); el método de Ridders; un resumen y comparación
  de los cinco métodos; los ceros de polinomios: su mal
  condicionamiento (raíces dobles y el polinomio de Wilkinson), la
  regla de Horner y el límite que impone el redondeo, las raíces de los
  polinomios de Legendre con Newton, Newton con deflación y raíces
  complejas, y todas las raíces a la vez con la matriz compañera.
- La mayor parte de este material se ha tomado de las secciones 5.1 a
  5.3 de [1].

## Notación

Igual que en las unidades anteriores, los índices van de $0$ a $n-1$,
como en Python, y los vectores se escriben en negritas minúsculas
($`\mathbf{x}`$, $`\mathbf{f}`$). Una raíz (un cero) de $f$ se denota con
$`x^*`$; "raíz" y "cero" se usan como sinónimos. Un superíndice entre
paréntesis es el número de iteración: $`x^{(k)}`$ es la aproximación
a la raíz en la iteración $k$.

## Motivación: ejemplos de física

Las ecuaciones no lineales aparecen por todos lados en física. Tres
ejemplos:

### La ecuación de estado de van der Waals

La "ley" del gas ideal clásico es

```math
Pv = RT,
```

con $P$ la presión, $v$ el volumen molar, $T$ la temperatura y
$`R = 0.08206\ \text{litro atm K}^{-1}\,\text{mol}^{-1}`$ la
constante de los gases. Esta ley ignora dos cosas: que las moléculas del gas tienen un
tamaño finito y que se atraen entre sí. Si se corrigen las dos "a
mano" (o con la mecánica estadística), se llega a la **ecuación de
estado de van der Waals**:

```math
\left(P + \frac{a}{v^2}\right)(v - b) = RT,
```

donde $a$ (la atracción) y $b$ (el volumen propio de las moléculas)
dependen del gas. Para el metano,
$`a = 2.253\ \text{litro}^2\,\text{atm mol}^{-2}`$ y
$`b = 0.04278\ \text{litro mol}^{-1}`$.

Si conocemos $P$ y $T$ y queremos el volumen molar $v$, con el gas
ideal basta despejar, $v = RT/P$. Con van der Waals ya no se puede
despejar tan fácil: multiplicando por $v^2$ y reordenando queda una
ecuación cúbica en $v$,

```math
P v^3 - (Pb + RT)\, v^2 + a\, v - ab = 0.
```

Las ecuaciones cúbicas sí se pueden resolver analíticamente (aunque
es engorroso). Pero van der Waals no es la última palabra: para
describir mejor un gas real se le pueden ir agregando términos (como
en la expansión del virial), y la ecuación que hay que resolver se
vuelve cada vez más complicada. Lo natural es escribirla como

```math
f(v) = \left(P + \frac{a}{v^2}\right)(v - b) - RT = 0
```

y buscar los valores de $v$ que la anulan.

Por ejemplo, a $T = 300$ K y $P = 50$ atm, el gas ideal da
$v = 0.4924$ litros/mol, mientras que la raíz de van der Waals está
entre $0.44$ y $0.45$ litros/mol: a esas condiciones domina la
atracción entre moléculas y el gas real ocupa menos volumen. Abajo de
la temperatura crítica, $T_c = 8a/(27Rb) \approx 190$ K para el
metano, la cúbica puede tener **tres** raíces reales: a $T = 150$ K y
$P = 10$ atm hay una cerca de $v \approx 0.07$ (el líquido), otra
cerca de $v \approx 1.07$ (el gas) y una intermedia que no tiene
sentido físico. Una ecuación no lineal puede tener varias raíces, y
decidir cuál nos interesa es parte del problema. Ambos casos están en
[`motivacion.py`](motivacion.py).

### Una partícula en un pozo cuadrado finito

Un ejemplo clásico de un primer curso de mecánica cuántica es una
partícula de masa $m$ en un pozo cuadrado finito en una dimensión: el
potencial vale $0$ dentro del pozo, $-a < x < a$, y $V_0$ fuera de
él, $|x| > a$. Para un estado ligado, con energía $0 < E < V_0$, la
ecuación de Schrödinger independiente del tiempo tiene soluciones
oscilatorias dentro del pozo y exponenciales decrecientes fuera,
caracterizadas por

```math
k = \frac{\sqrt{2mE}}{\hbar},
\qquad
\kappa = \frac{\sqrt{2m(V_0 - E)}}{\hbar}.
```

Pidiendo que la función de onda y su derivada sean continuas en
$x = \pm a$, los estados de paridad par cumplen la **ecuación
trascendente**

```math
k \tan(ka) = \kappa,
```

y $k$ y $\kappa$ están relacionadas por

```math
k^2 + \kappa^2 = \frac{2mV_0}{\hbar^2}.
```

(Los estados impares cumplen $-k\cot(ka) = \kappa$.) Conviene usar
variables sin dimensiones, $\xi = ka$ y $\eta = \kappa a$; entonces
las dos ecuaciones son

```math
\xi \tan \xi = \eta,
\qquad
\xi^2 + \eta^2 = R^2,
\qquad
R^2 = \frac{2 m V_0 a^2}{\hbar^2}.
```

En los cursos de mecánica cuántica se dice que estas ecuaciones se
resuelven "gráficamente": se dibujan las curvas $\eta = \xi\tan\xi$ y
la circunferencia de radio $R$, y se buscan las intersecciones. Pero,
¿qué quiere decir eso en realidad? ¿Y qué pasaría si el potencial
fuera un poco más complicado y las ecuaciones también? Conviene tener
principios y técnicas generales. Despejando $\eta$ de la
circunferencia, los estados pares son las raíces de **una** ecuación
en **una** incógnita:

```math
f(\xi) = \xi \tan \xi - \sqrt{R^2 - \xi^2} = 0,
\qquad
0 < \xi < R.
```

Resolver "gráficamente" es, en el fondo, evaluar $f$ en muchos puntos
y ver dónde cambia de signo. En [`motivacion.py`](motivacion.py) se
hace eso para $R^2 = 16$, y aparece una trampa: $f$ cambia de signo
tres veces entre $\xi = 0.25$ y $\xi = 3.75$, pero solo dos de esos
cambios son raíces ($`\xi^* \approx 1.25`$ y $`\xi^* \approx 3.60`$). El
tercero, entre $1.50$ y $1.75$, es el polo de $\tan\xi$ en
$\xi = \pi/2$, donde $f$ salta de $+\infty$ a $-\infty$ sin pasar por
cero. Al tabular con más puntos alrededor de cada cambio de signo, en
las raíces $|f|$ se hace cada vez más chico y en el polo cada vez más
grande.

### La fuerza gravitacional de dos masas

Los dos ejemplos anteriores son una (o dos) ecuaciones polinomiales o
trascendentes. Ahora veamos un caso con **varias** incógnitas y
ecuaciones no lineales acopladas.

Dos masas conocidas, $M_R$ y $M_S$, están en las posiciones
$\mathbf{R}$ y $\mathbf{S}$, que **no** conocemos: hay que determinar
las coordenadas de $\mathbf{R}$ y $\mathbf{S}$, es decir,
$2 \times 3 = 6$ números. Lo que sí podemos hacer es medir la fuerza
sobre una masa de prueba $m$ en posiciones que escogemos nosotros.
Una primera medición en $`\mathbf{r}_0`$ da

```math
\mathbf{F}_0 = -\frac{G M_R m}{|\mathbf{r}_0 - \mathbf{R}|^3}\,(\mathbf{r}_0 - \mathbf{R})
- \frac{G M_S m}{|\mathbf{r}_0 - \mathbf{S}|^3}\,(\mathbf{r}_0 - \mathbf{S}).
```

Es una relación entre vectores, así que son tres ecuaciones escalares;
pero tenemos seis incógnitas. Para completar, medimos otra vez la
fuerza en una segunda posición, $`\mathbf{r}_1`$:

```math
\mathbf{F}_1 = -\frac{G M_R m}{|\mathbf{r}_1 - \mathbf{R}|^3}\,(\mathbf{r}_1 - \mathbf{R})
- \frac{G M_S m}{|\mathbf{r}_1 - \mathbf{S}|^3}\,(\mathbf{r}_1 - \mathbf{S}).
```

Juntas, son seis ecuaciones escalares con seis incógnitas. Por la
forma de la fuerza de Newton ($`1/r^2`$, con la distancia dentro de una
raíz cuadrada), son ecuaciones **no lineales y acopladas**: no es un
problema que uno quiera resolver con lápiz y papel.

## Los problemas a resolver

### Una ecuación con una incógnita

En su forma más básica, el problema es: dada una función $f(x)$,
encontrar sus ceros, es decir, resolver

```math
f(x) = 0.
```

Las soluciones de esta ecuación se llaman **raíces** (o ceros) y las
denotamos con $`x^*`$. Como en los problemas principales de álgebra
lineal ([unidad 09](../09_algebra_lineal/)), la ecuación es muy fácil
de escribir. Si $f$ es lineal, el problema es trivial; si $f$ es no
lineal, encontrar una solución puede no serlo. La función $f$ puede
ser un polinomio, una función especial o hasta todo un programa (y
entonces cada evaluación de $f$ puede ser cara).

Un ejemplo sencillo: $f(x) = x^2 - 5 = 0$. Cualquiera la "resuelve":
$x^2 = 5$, así que $x = \pm\sqrt{5}$. Pero, ¿cuánto vale $\sqrt{5}$?
Se puede usar una calculadora o `math.sqrt`, pero ¿cómo saben ellas
qué número da 5 al elevarlo al cuadrado? Hace unos dos mil años,
Herón de Alejandría dio una receta: partiendo de una aproximación
$`x^{(0)}`$, repetir

```math
x^{(k+1)} = \frac{1}{2}\left(x^{(k)} + \frac{5}{x^{(k)}}\right).
```

La idea es que si $`x^{(k)}`$ es mayor que $\sqrt{5}$, entonces
$`5/x^{(k)}`$ es menor (y al revés), así que su promedio queda más
cerca. Ya la usamos sin darle nombre: es exactamente lo que hace
`raiz_cuadrada` en
[`fiscomp/funciones_especiales.py`](../../fiscomp/funciones_especiales.py).
En [`motivacion.py`](motivacion.py) se ve que, partiendo de
$`x^{(0)} = 1`$, en seis iteraciones se llega a $\sqrt{5}$ con todos
los dígitos, y que a partir de la tercera el número de dígitos
correctos más o menos se duplica en cada paso. Aquí no nos interesan
las raíces cuadradas en particular, sino cualquier ecuación no lineal;
veremos varios métodos de uso general para una ecuación con una
incógnita (y la receta de Herón resultará ser un caso particular de
uno de ellos).

### Los ceros de un polinomio

Un caso especial es cuando $f$ es un polinomio:

```math
c_0 + c_1 x + c_2 x^2 + c_3 x^3 + \cdots + c_{n-1} x^{n-1} = 0.
```

Es una sola ecuación, pero tiene $n-1$ raíces (contando
multiplicidades, y en general complejas), y casi siempre las queremos
todas. Este problema tiene sus propias dificultades.

### Sistemas de ecuaciones no lineales

Más complicado: $n$ ecuaciones no lineales simultáneas con $n$
incógnitas,

```math
\begin{aligned}
f_0(x_0, x_1, \ldots, x_{n-1}) &= 0, \\
f_1(x_0, x_1, \ldots, x_{n-1}) &= 0, \\
&\;\;\vdots \\
f_{n-1}(x_0, x_1, \ldots, x_{n-1}) &= 0,
\end{aligned}
```

que con la notación vectorial de la [unidad 09](../09_algebra_lineal/)
se escriben como

```math
\mathbf{f}(\mathbf{x}) = \mathbf{0}.
```

El problema de las dos masas es de este tipo, con $n = 6$. Veremos
que el método más burdo, pero más seguro, para una ecuación con una
incógnita (encerrar la raíz en un intervalo donde $f$ cambia de
signo, como hicimos arriba al tabular) no sirve cuando hay varias
ecuaciones simultáneas.

### Minimización

El último problema está relacionado, pero es distinto: en lugar de
buscar los ceros de una función, buscar los puntos donde la función
alcanza un **mínimo**:

```math
\min_{\mathbf{x}} \phi(\mathbf{x}),
```

donde $\mathbf{x}$ junta las variables $x_0, x_1, \ldots, x_{n-1}$,
pero $\phi$ da un escalar. Los máximos no son un problema aparte: el
máximo de $\phi$ es el mínimo de $-\phi$. En física, la
minimización aparece, por ejemplo, al buscar posiciones de equilibrio
(mínimos de la energía potencial) o, como en el proyecto de este
tema, al extremizar la acción en mecánica clásica.

Sobre cada uno de estos temas se han escrito libros enteros, así que
necesariamente seremos selectivos.

## Una ecuación no lineal en una variable

### La ecuación de ejemplo

El problema es muy fácil de escribir: $f(x) = 0$. Para que todo sea
concreto, vamos a resolver una misma ecuación con varios métodos:

```math
e^{x - \sqrt{x}} - x = 0,
```

es decir, $`f(x) = e^{x - \sqrt{x}} - x`$. Tiene una exponencial y una
raíz cuadrada, así que claramente es no lineal.

Una lección general: **antes** de aplicar cualquier método, hay que
conocer el problema. Lo más sencillo es graficar la función (la
primera figura de [`graficar_punto_fijo.gp`](graficar_punto_fijo.gp),
o la tabla de la parte 1 de [`punto_fijo.py`](punto_fijo.py)). Con
solo ver la gráfica sabemos que $f$ tiene dos ceros, uno cerca de
$`x^* \approx 1`$ y otro cerca de $`x^* \approx 2.5`$. De hecho, sustituyendo
se ve que el primero es exactamente $`x^* = 1`$:
$e^{1 - 1} - 1 = 0$. El segundo es $`x^* = 2.4909093169\ldots`$

También conviene graficar la derivada,

```math
f'(x) = e^{x - \sqrt{x}}\left(1 - \frac{1}{2\sqrt{x}}\right) - 1.
```

La derivada pasa de valores negativos a positivos, y el cambio ocurre
entre las dos raíces (ahí está el mínimo de $`f`$). Además, $|f'|$ es
grande para $x$ chica y para $x$ grande, y más pequeña para valores
intermedios.

Buscamos un método que encuentre **las dos** raíces, de preferencia
en tiempos comparables (aunque ya sabemos que una es $`x^* = 1`$,
vamos a tratar el problema como si no lo supiéramos).

Lo más ingenuo, después de graficar, es probar muchos valores (o una
malla muy fina) cerca de donde esperamos las raíces, como hicimos al
tabular en [`motivacion.py`](motivacion.py). No es buena idea, por
varias razones:

- Es un desperdicio: requiere muchísimas evaluaciones de $f$. Y si la
  malla no era lo bastante fina, hay que escoger una más fina y volver
  a empezar.
- Como vimos en la sección anterior, a veces evaluar $f$ una sola vez
  es caro, así que ni siquiera se puede graficar.
- Falla de inmediato en varias dimensiones: haría falta una malla
  multidimensional, con una evaluación cara en cada punto.

### Métodos con intervalo y métodos abiertos

Los métodos para encontrar raíces se dividen en dos grandes clases:

- **Métodos con intervalo** (*bracketing methods*): empiezan con dos
  valores $x_0$ y $x_1$ que **encierran** a la raíz, es decir, ya
  sabemos que $f(x_0)$ y $f(x_1)$ tienen signos opuestos. De los
  métodos que veremos, la bisección y el método de Ridders son de
  este tipo.
- **Métodos abiertos** (*non-bracketing* u *open-domain methods*):
  necesitan una o dos aproximaciones iniciales de la raíz, pero no
  hace falta que la encierren. La iteración de punto fijo, el método
  de Newton y el de la secante son de este tipo.

Esta distinción es importante y hay que tenerla siempre presente,
pero no veremos los métodos en ese orden: empezamos por los más
sencillos (que resultan muy lentos) y vamos subiendo de nivel.

## Condición

En la [unidad 09](../09_algebra_lineal/) nos preguntamos cuánto cambia
$\mathbf{x}$, en $A\mathbf{x} = \mathbf{b}$, cuando perturbamos un
poco $A$, y eso nos llevó al número de condición $\kappa(A)$. Ahora
hacemos algo análogo para $f(x) = 0$, con cambios **absolutos**, como
hicimos con $`\kappa^{ev}`$ para los eigenvalores en la
[unidad 10](../10_valores_y_vectores_propios/). Aquí las
perturbaciones del problema son perturbaciones del **valor** de la
función $f$.

Sea $`x^*`$ la raíz exacta y $`\tilde{x}^*`$ una aproximación. Haciendo
una expansión de Taylor de $`f(\tilde{x}^*)`$ alrededor de $`x^*`$:

```math
f(\tilde{x}^*) - f(x^*) = f(x^*) + f'(x^*)\,(\tilde{x}^* - x^*) + \cdots - f(x^*)
\approx f'(x^*)\,(\tilde{x}^* - x^*),
```

donde suponemos que $`\tilde{x}^* - x^*`$ es pequeño para quitar los
términos de orden superior. Lo que nos interesa es qué tan bien
podemos estimar $`x^*`$, así que despejamos:

```math
\tilde{x}^* - x^* \approx \frac{1}{f'(x^*)}\left[f(\tilde{x}^*) - f(x^*)\right].
```

Esto define un número de condición para el problema:

```math
\kappa_f = \frac{1}{|f'(x^*)|}.
```

Su tamaño nos dice si un cambio pequeño en el valor de $f$ cerca de
la raíz se amplifica al calcular la raíz misma:

- Si $f$ cruza el eje $x$ "rápido", $`|f'(x^*)|`$ es grande y
  $\kappa_f$ es chico: el problema está **bien condicionado**.
- Si $f$ es casi plana cerca de la raíz y cruza el eje $x$ "despacio",
  $`|f'(x^*)|`$ es chico y $\kappa_f$ es grande: el problema está **mal
  condicionado**.

Es fácil de entender: si conocemos $f$ solo con cierta incertidumbre
(una banda alrededor de la curva), y $f$ es casi plana cerca de la
raíz, la banda toca el eje $x$ en un intervalo ancho, y es difícil
distinguir la raíz de sus vecinos. Como antes, decidir qué es
"rápido" y qué es "despacio" es un poco arbitrario. El caso extremo es
una raíz doble: $f(x) = (x - 1)^2$ tiene $f'(1) = 0$ y
$\kappa_f = \infty$; si $f$ se mueve en $\delta$, la raíz de
$(x - 1)^2 = \delta$ se mueve en $\sqrt{\delta}$, que para
$\delta = 10^{-6}$ es mil veces más que $\delta$.

En nuestro ejemplo, $f'(1) = -0.5$ y $f'(2.4909) \approx 0.70$, así
que $\kappa_f = 2$ y $\kappa_f \approx 1.42$: las dos raíces están
bien condicionadas. En la parte 2 de [`punto_fijo.py`](punto_fijo.py)
se resuelve $f(x) = \delta$ y se ve que la raíz se mueve casi
exactamente $`\delta/f'(x^*)`$: para $\delta = 10^{-6}$, 
$`-2.0000 \times 10^{-6}`$ y $`1.4249 \times 10^{-6}`$.

## Orden de convergencia y criterios de paro

Salvo para polinomios de grado muy bajo, $f(x) = 0$ no tiene una
solución analítica con una fórmula cerrada: hay que usar métodos
**iterativos**. Como vimos con el método de Jacobi
([unidad 09](../09_algebra_lineal/)), un método iterativo empieza con
una propuesta y la va refinando hasta que deja de cambiar; el número
de iteraciones necesario no se conoce de antemano (y a veces el
método ni siquiera converge). La aproximación inicial es $`x^{(0)}`$ y
el método produce una sucesión 
$`x^{(0)}, x^{(1)}, x^{(2)}, \ldots, x^{(k)}`$ que, esperamos, se acerca a $`x^*`$.

### Orden de convergencia

Supongamos que el método converge y que $`x^{(k)}`$ ya está cerca de
$`x^*`$. Si existen una constante $m \neq 0$ y un número $p$ tales que

```math
|x^{(k)} - x^*| \le m\,|x^{(k-1)} - x^*|^p
```

para $k$ suficientemente grande, $m$ se llama la **constante
asintótica del error** y $p$ el **orden de convergencia**. Si $p = 1$
el método converge **linealmente**; si $p = 2$, **cuadráticamente**, y
así. Por ejemplo, la iteración de punto fijo resultará lineal y el
método de Newton cuadrático. $p$ no tiene que ser entero: el método de
la secante tiene $p \approx 1.618$ (problema 5.12 de [1]). Los métodos
con $p > 1$ se llaman **superlineales**.

¿Qué quiere decir esto en la práctica? Si el error es $10^{-2}$, un
método lineal con $m = 0.5$ lo reduce a $0.5 \times 10^{-2}$, luego a
$0.25 \times 10^{-2}$, ...: gana un dígito cada poco más de tres
iteraciones. Uno cuadrático con $m = 1$ lo lleva a $10^{-4}$, luego a
$10^{-8}$, luego a $10^{-16}$: **duplica** el número de dígitos
correctos en cada iteración, como la receta de Herón en
[`motivacion.py`](motivacion.py).

El orden de convergencia es un resultado formal de cada método, y no
siempre ayuda con un problema concreto: las cotas generales a veces
son demasiado pesimistas. Además, relaciona $`|x^{(k)} - x^*|`$
con $`|x^{(k-1)} - x^*|`$, y en la práctica **no conocemos** $`x^*`$: es
lo que estamos buscando. Lo único que tenemos son las iteraciones
$`x^{(0)}, x^{(1)}, \ldots, x^{(k)}`$.

### Criterios de paro

Una opción es parar cuando el valor de la función es muy chico:

```math
|f(x^{(k)})| \le \epsilon.
```

Pero es un criterio **absoluto**, que no toma en cuenta los valores
"típicos" de $f$. Si $f$ es muy empinada cerca de la raíz, un
$\epsilon = 10^{-8}$ puede ser demasiado exigente; si los valores
típicos de $f$ son del orden de $10^{15}$, ningún float cerca de la
raíz dará $|f| \le 10^{-8}$. Al revés, si $f$ es muy plana cerca de la
raíz (mal condicionada), o si sus valores son diminutos, digamos
$10^{-10}$, incluso lejos de la raíz, el criterio se cumple demasiado
pronto. Se podría dividir entre un valor "típico" de $f$, pero no
siempre es claro cuál es.

Vamos a hacer otra cosa: en lugar de ver qué tan chica es $f$, vemos si
las **iteraciones** convergen, comparando cada una con la anterior,
$`|x^{(k)} - x^{(k-1)}|`$. Para no depender de la escala, usamos un
criterio **relativo**:

```math
\frac{|x^{(k)} - x^{(k-1)}|}{|x^{(k)}|} \le \epsilon.
```

Es la versión de un solo número del criterio que usamos con Jacobi
([unidad 09](../09_algebra_lineal/)), donde los $`x^{(k)}`$ eran
vectores y había que combinar sus componentes. Si los números son
diminutos (o la raíz es $`x^* = 0`$), incluso este criterio puede fallar.
No nos preocuparemos por eso en nuestras implementaciones, pero una
forma de combinar los criterios absoluto y relativo es

```math
\frac{|x^{(k)} - x^{(k-1)}|}{1 + |x^{(k)}|} \le \epsilon:
```

si los $`x^{(k)}`$ son diminutos, el numerador es pequeño pero el
denominador es del orden de 1.

Pasar de $`|x^{(k)} - x^*|`$ (lo que queremos) a 
$`|x^{(k)} - x^{(k-1)}|`$ (lo que medimos) puede parecer un salto de fe. Para la
iteración de punto fijo lo justificamos abajo, en
[Criterio de paro y error real](#criterio-de-paro-y-error-real).

## Iteración de punto fijo

### El algoritmo

El primer método resuelve un problema muy parecido, pero no idéntico,
a $f(x) = 0$:

```math
x = g(x).
```

Un $`x^*`$ que cumple esta relación se llama **punto fijo** de $g$. Por
ejemplo, $g(x) = x^2 - 6$ tiene dos puntos fijos, porque $g(3) = 3$ y
$g(-2) = -2$; en cambio, $g(x) = x + 2$ no tiene ninguno, porque $x$
nunca es igual a $x + 2$.

Siempre podemos escribir $g(x) = x$ como $f(x) = g(x) - x = 0$, así que
parece que el problema es equivalente al original. (No del todo: hay
que seguir leyendo.) Para nuestro ejemplo, $`e^{x - \sqrt{x}} - x = 0`$
se reacomoda trivialmente como $x = g(x)$ con

```math
g(x) = e^{x - \sqrt{x}}.
```

En la segunda figura de [`graficar_punto_fijo.gp`](graficar_punto_fijo.gp)
están $y = x$ y $y = g(x)$: se cruzan en dos puntos, los dos puntos
fijos, en $`x^* = 1`$ y $`x^* \approx 2.49`$, igual que las raíces de $f$.
Al lado está $g'(x)$; todavía no es obvio por qué nos interesa (es
$f'(x)$ más 1).

Lo más sencillo es simplemente **iterar** la ecuación: empezar con
$`x^{(0)}`$, sustituirlo en el lado derecho y obtener
$`x^{(1)} = g(x^{(0)})`$; luego sustituir $`x^{(1)}`$ para obtener
$`x^{(2)}`$, y así. En la iteración $k$:

```math
x^{(k)} = g(x^{(k-1)}), \qquad k = 1, 2, \ldots
```

Si todo va bien, las iteraciones se acercan al punto fijo. Es muy
parecido al método de Jacobi, solo que con un número en vez de un
vector, y con un problema no lineal. En la gráfica, el proceso es una
"telaraña" (las líneas naranjas): desde $`x^{(0)}`$ se sube a la
curva $y = g(x)$, que da $`x^{(1)}`$; de ahí se va horizontalmente a
la recta $y = x$, para usar ese valor como nueva $x$; se sube (o
baja) otra vez a la curva, y así.

### Implementación

Hemos supuesto, con mucho optimismo, que "todo va bien". Para ver qué
quiere decir eso, lo programamos. En
[`fiscomp/raices.py`](../../fiscomp/raices.py):

```python
def cambio_relativo(x_viejo, x_nuevo):
    return abs((x_nuevo - x_viejo) / x_nuevo)


def punto_fijo(g, x0, kmax=200, tol=1e-8, imprimir=False):
    x_viejo = x0
    for k in range(1, kmax):
        x_nuevo = g(x_viejo)
        if imprimir:
            print(f"{k:3d} {x_nuevo:20.16f} {x_nuevo - x_viejo:23.16e}")
        if cambio_relativo(x_viejo, x_nuevo) < tol:
            break
        x_viejo = x_nuevo
    else:
        return None, kmax
    return x_nuevo, k
```

Es una versión más sencilla de `jacobi`:

- Recibe la función `g` como argumento, porque más adelante querremos
  resolver otros problemas con el mismo código. Recibe también la
  aproximación inicial `x0`, el número máximo de iteraciones `kmax`
  (para que termine aunque no converja) y la tolerancia relativa
  `tol`; como casi nunca cambiamos estos dos, tienen valores por
  omisión.
- Usa otra vez el `for` con `else`: si el ciclo se acaba sin pasar por
  el `break` (no convergió), regresa `(None, kmax)`. Para verlo en
  acción, la parte 3 de [`punto_fijo.py`](punto_fijo.py) lo corre con
  `kmax=10`.
- Con `imprimir=True` muestra, en cada iteración, $k$, $`x^{(k)}`$ y
  la diferencia $`x^{(k)} - x^{(k-1)}`$.
- La diferencia de `x_viejo = x_nuevo` con Jacobi es que aquí son
  números, no listas: no hay peligro de que los dos nombres apunten a
  la misma lista.

### Resultados

Las partes 3 y 4 de [`punto_fijo.py`](punto_fijo.py) prueban varias
aproximaciones iniciales. Con $`g(x) = e^{x - \sqrt{x}}`$:

- Desde $`x^{(0)} = 0.99`$, cerca del punto fijo de la izquierda,
  converge a $`x^* = 1`$ en 20 iteraciones. La diferencia
  $`|x^{(k)} - x^{(k-1)}|`$ se reduce más o menos a la mitad en cada
  paso. El número de iteraciones depende del punto de partida: desde
  $`x^{(0)} = 1.2`$ hacen falta 25.
- Desde $`x^{(0)} = 2.499`$, muy cerca del punto fijo de la derecha,
  **no** converge: la diferencia primero crece por un factor de
  alrededor de 1.7 en cada iteración y luego todavía más rápido, hasta que $e^x$ ya no cabe en un
  float y `exponencial` lanza un `OverflowError`. (Se podría evitar
  revisando si $`|x^{(k)} - x^{(k-1)}| \ge |x^{(k-1)} - x^{(k-2)}|`$,
  es decir, si vamos en la dirección equivocada.)
- Pensando que escogimos mal $`x^{(0)}`$, probamos con 2.49. Ahora no
  truena: la diferencia primero crece, pero en algún momento empieza a
  bajar y el método converge... al punto fijo de la **izquierda**, que
  ya teníamos.

Con otros valores de $`x^{(0)}`$ no aparece nada nuevo: o truena, o
converge al punto fijo de la izquierda. Pero la elección de $g$ no era
única. Si sacamos logaritmo natural en ambos lados de
$`e^{x - \sqrt{x}} = x`$, queda $`x - \sqrt{x} = \ln x`$, que también
tiene la forma $x = g(x)$, ahora con

```math
g(x) = \ln x + \sqrt{x}.
```

La tercera figura de [`graficar_punto_fijo.gp`](graficar_punto_fijo.gp)
muestra $y = x$ y la nueva $g$: otra vez se cruzan en $`x^* = 1`$ y
$`x^* \approx 2.49`$, aunque entre los dos puntos fijos las curvas
están más "pegadas" que antes. Su derivada,
$`g'(x) = 1/x + 1/(2\sqrt{x})`$, es muy distinta de las dos
anteriores. Con esta $g$:

- Desde $`x^{(0)} = 0.99`$ truena, ahora porque las iteraciones se
  van hacia la izquierda, pasan a valores negativos y `ln` lanza un
  `ValueError`.
- Desde $`x^{(0)} = 2.49`$ converge al punto fijo de la **derecha**,
  en 29 iteraciones; desde 2.499 también, en 36.
- Desde $`x^{(0)} = 1.2`$ también converge, ¡al de la derecha!,
  aunque empezamos muy cerca del de la izquierda (56 iteraciones).

En resumen: con la primera $g$, o truena o converge al punto fijo de la
izquierda; con la segunda, o truena o converge al de la derecha. No es
una forma muy confiable de resolver nuestro problema. Veamos por qué
pasa esto.

### Convergencia

Suponemos que $x = g(x)$ tiene un punto fijo $`x^*`$ y que trabajamos en
un intervalo donde es el único (en nuestro ejemplo, cerca de
$`x^* = 1`$ o cerca de $`x^* \approx 2.49`$). Partimos de la definición
del método y de que $`x^*`$ es punto fijo:

```math
x^{(k)} = g(x^{(k-1)}),
\qquad
x^* = g(x^*).
```

Restando:

```math
x^{(k)} - x^* = g(x^{(k-1)}) - g(x^*).
```

Ahora, como en la [unidad 08](../08_diferencias_finitas/), usamos una
expansión de Taylor, esta vez de $`g(x^*)`$ alrededor de $`x^{(k-1)}`$:

```math
g(x^*) = g(x^{(k-1)}) + (x^* - x^{(k-1)})\,g'(x^{(k-1)}) + \cdots
```

Si cortamos en primer orden, el resto se puede escribir exactamente
evaluando la derivada en otro punto:

```math
g(x^*) = g(x^{(k-1)}) + (x^* - x^{(k-1)})\,g'(\xi),
```

con $\xi$ algún punto entre $`x^*`$ y $`x^{(k-1)}`$. (El teorema de
Taylor cortado en un orden tan bajo es el **teorema del valor
medio**.) Sustituyendo en la resta:

```math
x^{(k)} - x^* = g'(\xi)\left(x^{(k-1)} - x^*\right).
```

(Fíjense en que el orden de $`x^*`$ y $`x^{(k-1)}`$ cambió.) Tomando
valor absoluto, es exactamente la definición del orden de convergencia
con $|g'(\xi)| \le m$ y $p = 1$: en cada iteración, la distancia a la
solución se **multiplica** por $|g'(\xi)|$. Si $|g'(\xi)| \le m < 1$,
y $`x^{(0)}`$ está suficientemente cerca de $`x^*`$,

```math
|x^{(k)} - x^*| \le m\,|x^{(k-1)} - x^*| \le m^2\,|x^{(k-2)} - x^*| \le \cdots \le m^k\,|x^{(0)} - x^*|,
```

y como $m < 1$, $`x^{(k)}`$ converge a $`x^*`$ **linealmente**. Cada
aplicación del teorema del valor medio tiene su propia $\xi$, pero no
importa mientras $|g'(\xi)| \le m$ para todas. En cambio:

- Si $|g'| > 1$ cerca de $`x^*`$, el error **crece** en cada paso y el
  método diverge.
- Si $|g'| < 1$ pero cercana a 1, converge muy lentamente.
- Si $`g'(x^*) = 0`$, el término de primer orden desaparece y la
  iteración converge **cuadráticamente**. (En el problema 5.8 de [1]
  se ve que el método de Newton se puede escribir como una iteración
  de punto fijo de este tipo.)

Ahora sí entendemos los resultados. Para $`g(x) = e^{x - \sqrt{x}}`$,
$g'(1) = 0.5$ y $g'(2.49) \approx 1.70$: converge al punto fijo de la
izquierda (con el error a la mitad en cada paso, como vimos) y no al
de la derecha. Para $g(x) = \ln x + \sqrt{x}$, $g'(1) = 1.5$ y
$g'(2.49) \approx 0.72$: al revés. Como $0.72$ está más cerca de 1
que $0.5$, tarda más en converger. La parte 5 de
[`punto_fijo.py`](punto_fijo.py) calcula
$`|x^{(k)} - x^*| / |x^{(k-1)} - x^*|`$ en cada iteración, y da
$0.5000$ y $0.7183$, justo $`|g'(x^*)|`$. En las figuras se ve lo mismo:
la recta $y = x$ tiene pendiente 1, y el método converge al punto
fijo donde la curva $y = g(x)$ cruza a la recta con pendiente menor
(en valor absoluto). Las líneas punteadas en las gráficas de $g'$
marcan $g' = \pm 1$.

### Criterio de paro y error real

Falta relacionar $`|x^{(k)} - x^*|`$, que aparece en la teoría, con
$`|x^{(k)} - x^{(k-1)}|`$, que aparece en nuestro criterio de paro.
Sumamos $`g'(\xi)\,x^* - g'(\xi)\,x^{(k)}`$ a ambos lados de
$`x^{(k)} - x^* = g'(\xi)(x^{(k-1)} - x^*)`$ y reacomodamos:

```math
\left[1 - g'(\xi)\right]\left(x^{(k)} - x^*\right) = g'(\xi)\left(x^{(k-1)} - x^{(k)}\right).
```

Tomando valor absoluto y usando $|g'(\xi)| \le m < 1$ (así que
$`|1 - g'(\xi)| \ge 1 - m`$):

```math
|x^{(k)} - x^*| \le \frac{m}{1 - m}\,|x^{(k)} - x^{(k-1)}|.
```

Entonces:

- Si $m < 0.5$, $m/(1 - m) < 1$ y el error real $`|x^{(k)} - x^*|`$
  es todavía más chico que la diferencia $`|x^{(k)} - x^{(k-1)}|`$
  que revisamos en el criterio de paro.
- Si $m > 0.5$, el criterio de paro puede no controlar bien el error
  real. En un caso extremo, con $m = 0.99$, $m/(1 - m) = 99$: las dos
  cantidades pueden diferir en dos órdenes de magnitud. (Es solo una
  cota: el error real puede ser mucho menor.)

En nuestro ejemplo (parte 5 de [`punto_fijo.py`](punto_fijo.py)),
con la primera $g$, $m = 0.5$ y el error final ($`9.4\times 10^{-9}`$)
es igual a la última diferencia. Con la segunda, $m \approx 0.72$,
$m/(1 - m) \approx 2.55$, y el error final ($`6.2\times 10^{-8}`$) es
2.55 veces la última diferencia ($`2.4\times 10^{-8}`$): pedimos
`tol=1e-8` pero el error relativo real es $`2.5 \times 10^{-8}`$. Aquí
la cota resulta casi exacta porque $g'$ casi no cambia cerca de $`x^*`$.

Por último, esta deducción no incluye errores de redondeo. Se puede
generalizar para incluirlos, y lo importante es que el error final
solo depende del error de redondeo de la **última** iteración: los
métodos iterativos se **corrigen solos**, y los problemas de las
primeras iteraciones no afectan la precisión final.

## Método de bisección

La iteración de punto fijo nos sirvió para estudiar con detalle un
método (incluyendo su convergencia), pero tiene dos problemas: pasar
de $f(x) = 0$ a $x = g(x)$ no es único, y si $|g'| > 1$ el método
diverge. Sería bueno tener un método que **siempre** funcione. Eso es
lo que hace el método de bisección (bueno, casi: hay que seguir
leyendo). Es lento y no se generaliza a varias dimensiones, pero es
seguro y sistemático.

### Algoritmo

El método de bisección supone que ya **encerramos** la raíz: tenemos
$x_0$ y $x_1$ tales que $f(x_0)$ y $f(x_1)$ tienen signos opuestos.
Por el **teorema de Bolzano** (un corolario del teorema del valor
intermedio), si una función continua tiene valores de signo opuesto en
los extremos de un intervalo, tiene una raíz dentro de él. El método
funciona así:

- Tomamos el intervalo $(x_0, x_1)$, con $`f(x_0)\,f(x_1) < 0`$, y
  calculamos su punto medio, $`x_2 = (x_0 + x_1)/2`$.

- Con esto partimos el intervalo a la mitad (por eso también se llama
  método de **partición a la mitad**) en dos subintervalos,
  $(x_0, x_2)$ y $(x_2, x_1)$. El signo de $f(x_2)$ nos dice en cuál
  de los dos está la raíz.
- Si $`f(x_0)\,f(x_2) < 0`$, la raíz está en $(x_0, x_2)$: renombramos
  $x_1 \leftarrow x_2$ y repetimos todo.
- Si $`f(x_0)\,f(x_2) > 0`$, la raíz está en $(x_2, x_1)$: renombramos
  $x_0 \leftarrow x_2$ y repetimos todo.
- Queda el caso extremo $f(x_2) = 0$. Con números de punto flotante
  es poco probable, pero si pasa, simplemente quiere decir que ya
  encontramos la raíz. (Veremos abajo que no hay que olvidarse de
  este caso.)

Ojo con la notación: aquí $x_0$ y $x_1$ (con subíndice) **no** son
iteraciones, como $`x^{(0)}`$ y $`x^{(1)}`$; nunca pensamos que $x_1$
esté más cerca de la respuesta que $x_0$. Ayuda pensar en el intervalo
inicial como $(a, b)$: $a$ y $b$ nunca cambian (son el intervalo
original), mientras que $x_0$ y $x_1$ son los extremos que se van
actualizando (y empiezan con $x_0 = a$ y $`x_1 = b`$).

La mejor estimación en cada paso es el punto medio $x_2$. Entonces,
con la notación de antes, $`x^{(0)}`$ es el primer $x_2$, $`x^{(1)}`$
es el siguiente $x_2$ (después de partir el intervalo a la mitad), y
así: $`x^{(k)}`$ es el punto medio más reciente. En
[`graficar_biseccion.gp`](graficar_biseccion.gp) se ven los
intervalos de las primeras iteraciones para la raíz derecha de
nuestro ejemplo, empezando en $(a, b) = (1.5, 3)$: cada intervalo es
la mitad del anterior y todos contienen a la raíz.

### Convergencia

Como siempre encerramos la raíz y el intervalo se parte a la mitad en
cada paso,

```math
|x^{(k)} - x^*| \le \frac{b - a}{2^{k+1}}.
```

En vez de creerlo, veamos de dónde sale. Para $k = 0$ calculamos el
primer punto medio, $(a + b)/2$, pero todavía no escogemos un
subintervalo. Lo más lejos que puede estar la raíz es en uno de los
extremos:

```math
\frac{a + b}{2} - a = \frac{b - a}{2}
\qquad \text{o} \qquad
b - \frac{a + b}{2} = \frac{b - a}{2},
```

que es lo mismo. Para $k = 1$ ya escogimos un subintervalo (digamos el
de la izquierda), de longitud $(b - a)/2$, y su punto medio está a
$(b - a)/4$ de sus extremos. Así sucesivamente: en cada paso la cota
se divide entre 2. Cuando $k$ crece, $`x^{(k)}`$ converge a $`x^*`$, y
como la cota se multiplica por $1/2$ en cada paso, en términos del
orden de convergencia tenemos $m = 1/2$ y $p = 1$: convergencia
**lineal**.

Un detalle: lo que se reduce exactamente a la mitad es la **cota**, no
el error. En la parte 2 de [`biseccion.py`](biseccion.py) se ve que el
error real nunca pasa la cota, pero no baja de manera uniforme: a
veces el punto medio cae muy cerca de $`x^*`$ por suerte, y en la
siguiente iteración el error vuelve a subir.

Muchos libros usan la longitud del intervalo como criterio de paro.
Aquí, en cambio, usamos en cada iteración un solo número, $`x^{(k)}`$
(el punto medio más reciente), y eso nos permite usar el mismo
criterio de siempre:

```math
\frac{|x^{(k)} - x^{(k-1)}|}{|x^{(k)}|} \le \epsilon,
```

con la misma advertencia para cuando los números son diminutos. Como
dos puntos medios sucesivos están a la mitad del intervalo anterior,
$`|x^{(k)} - x^{(k-1)}| = (b - a)/2^{k+1}`$, así que podemos saber
**de antemano** cuántas iteraciones hacen falta: el criterio se cumple
cuando

```math
2^{k+1} \ge \frac{b - a}{\epsilon\,|x^*|},
\qquad\text{es decir,}\qquad
k \ge \log_2 \frac{b - a}{\epsilon\,|x^*|} - 1.
```

Con $(a, b) = (1.5, 3)$, $\epsilon = 10^{-8}$ y $`x^* \approx 2.49`$,
esto da $k \ge 24.8$, o sea 25 iteraciones; con $(0, 1.5)$ y
$`x^* = 1`$, $k \ge 26.2$, o sea 27. Es justo lo que da el código.

### Implementación

En [`fiscomp/raices.py`](../../fiscomp/raices.py):

```python
def biseccion(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    f0 = f(x0)
    f1 = f(x1)
    if f0 * f1 > 0:
        raise ValueError(f"f({x0}) y f({x1}) tienen el mismo signo: "
                         "el intervalo no encierra una raíz")
    if f0 == 0:
        return x0, 0
    if f1 == 0:
        return x1, 0

    x2 = (x0 + x1) / 2
    for k in range(1, kmax):
        f2 = f(x2)
        if f2 == 0:
            return x2, k
        if f0 * f2 < 0:
            x1 = x2
        else:
            x0, f0 = x2, f2
        x2_nuevo = (x0 + x1) / 2
        if imprimir:
            print(f"{k:3d} {x2_nuevo:20.16f} {abs(x2_nuevo - x2):12.4e} "
                  f"{abs(f(x2_nuevo)):12.4e}")
        if cambio_relativo(x2, x2_nuevo) < tol:
            break
        x2 = x2_nuevo
    else:
        return None, kmax
    return x2_nuevo, k
```

Algunos detalles:

- La interfaz es la que uno esperaría: primero la función `f` (ahora
  es $f$, no $`g`$), luego los extremos del intervalo inicial, `x0` y
  `x1` (punto fijo recibía un solo valor inicial), y `kmax` y `tol`
  como antes.
- Para no desperdiciar evaluaciones de $f$ (que pueden ser caras),
  guardamos `f0` y `f2` y llamamos a `f` **una sola vez** por
  iteración. Por eso, cuando $x_2$ se vuelve el nuevo $x_0$, también
  `f2` se vuelve el nuevo `f0`. El nuevo punto medio de una iteración
  se reutiliza como `x2` en la siguiente.
- `f1` solo se usa al principio, para revisar el intervalo: dentro
  del ciclo basta comparar signos contra `f0`.
- Con `imprimir=True` muestra también $`|f(x^{(k)})|`$. Aunque ya
  dijimos que $|f|$ no es un buen criterio de paro, es información
  útil. Cuesta una evaluación extra de $f$ por iteración, pero solo
  cuando se imprime.
- El criterio de paro es el mismo `cambio_relativo` de siempre, ahora
  entre puntos medios sucesivos.
- Antes de empezar, revisamos que el intervalo sí encierre una raíz,
  y si no, lanzamos un `ValueError`
  ([unidad 05](../05_manejo_de_excepciones/)). Sin esta revisión, el
  método "convergería" de todos modos a algún punto que no es raíz.

**El caso $f(x_2) = 0$.** La versión de [1] no revisa este caso, y
pasa a la rama `else`: $x_0$ se vuelve el punto medio con
$f_0 = 0$. Desde ahí, $`f_0\,f_2 = 0`$ nunca es negativo, así que el
método siempre escoge el subintervalo de la derecha y se va hacia
$x_1$, alejándose de la raíz. Parece un caso que nunca pasa, pero con
nuestro ejemplo es muy fácil: con el intervalo $(0, 2)$, el primer
punto medio es $x = 1$, ¡y $f(1) = e^0 - 1 = 0$ exactamente! Sin la
revisión, el método termina en $x \approx 2$, con $f(2) \approx -0.20$
(parte 3 de [`biseccion.py`](biseccion.py)); con la revisión,
regresa $`x^* = 1`$ en la primera iteración.

### Resultados

En la parte 1 de [`biseccion.py`](biseccion.py) corremos `biseccion`
dos veces, una para cada raíz, con intervalos iniciales anchos,
escogidos de manera conservadora viendo la gráfica de $f$: $(0, 1.5)$
y $(1.5, 3)$. Encuentra **las dos raíces**: ya es mucho mejor que la
iteración de punto fijo. En cada caso necesita más de un par de
decenas de iteraciones (27 y 25), así que es lento, pero el éxito está
garantizado. En la salida:

- La primera columna es $k$, la segunda el punto medio $`x^{(k)}`$, la
  tercera la diferencia $`|x^{(k)} - x^{(k-1)}|`$ y la cuarta
  $`|f(x^{(k)})|`$.
- La diferencia entre puntos medios se reduce **exactamente** a la
  mitad de una iteración a la siguiente.
- $|f|$ en general baja, pero no en cada paso: en la raíz de la
  derecha sube y baja varias veces (igual que el error real).

### Cuándo no funciona

"Siempre funciona" tiene letras chiquitas (parte 4 de
[`biseccion.py`](biseccion.py)):

- **Hay que encerrar la raíz primero.** Si $f$ tiene el mismo signo en
  los dos extremos, el método no puede empezar; puede ser porque no
  hay raíces en el intervalo, o porque hay **dos** (en $(0.5, 3)$,
  $f > 0$ en ambos extremos y adentro están nuestras dos raíces). Si
  el intervalo encierra varias raíces (un número impar), el método
  encuentra una sola, y no sabemos cuál.
- **Raíces de multiplicidad par.** Una función como $(x - 1)^2$ toca
  el eje sin cruzarlo: no cambia de signo, así que bisección no la
  puede encerrar nunca (y, como vimos, son las raíces mal
  condicionadas).
- **Polos.** Bolzano pide que $f$ sea **continua**. En el pozo finito
  de [`motivacion.py`](motivacion.py), $`f(\xi) = \xi\tan\xi - \sqrt{16 - \xi^2}`$
  cambia de signo en $(1.5, 1.75)$ por el polo de
  $\tan\xi$ en $\pi/2$. Bisección converge felizmente a
  $\xi = 1.5707963\ldots = \pi/2$, con $|f| \approx 10^9$. Por eso
  siempre conviene revisar $|f|$ en el resultado.
- **Varias dimensiones.** Bisección depende de que, en una dimensión,
  dos puntos con signos opuestos encierren una raíz. En varias
  dimensiones no hay nada equivalente, como veremos con los sistemas
  de ecuaciones no lineales.

## Método de Newton

El método de Newton (también llamado de Newton-Raphson) es el método
rápido más sencillo para encontrar raíces, y además se generaliza a
varias dimensiones sin mucha dificultad. A cambio, pide más
información que los anteriores: además de evaluar $f(x)$, hay que
poder evaluar su derivada $f'(x)$. Para nuestro ejemplo es trivial,
porque conocemos $f$ analíticamente, pero puede no serlo si $f$ es una
rutina externa (y cara). Adelantando la conclusión: hay muchas
situaciones en las que Newton tiene problemas, así que siempre conviene
pensar en el problema concreto en vez de confiar ciegamente en una
rutina hecha. Aun así, si ya se tiene una idea razonable de dónde está
la raíz, Newton suele ser rápido y confiable.

### Algoritmo e interpretación

Suponemos que $f$ tiene primera y segunda derivadas continuas, y sea
$`x^{(k-1)}`$ el último iterado (o la aproximación inicial). Como en la
iteración de punto fijo, escribimos una expansión de Taylor de $f$
alrededor de $`x^{(k-1)}`$, ahora hasta un orden más:

```math
f(x) = f(x^{(k-1)}) + \left(x - x^{(k-1)}\right) f'(x^{(k-1)})
+ \frac{1}{2}\left(x - x^{(k-1)}\right)^2 f''(\xi),
```

con $\xi$ entre $x$ y $`x^{(k-1)}`$. Si tomamos $`x = x^*`$, el lado
izquierdo es $`f(x^*) = 0`$. Si además $f$ fuera lineal ($`f'' = 0`$):

```math
0 = f(x^{(k-1)}) + \left(x^* - x^{(k-1)}\right) f'(x^{(k-1)}),
```

y despejando,

```math
x^* = x^{(k-1)} - \frac{f(x^{(k-1)})}{f'(x^{(k-1)})}.
```

Es decir: para una función lineal, una aproximación cualquiera, junto
con los valores de la función y de su derivada en ella, da la raíz.

Esto motiva el método de Newton: si $f$ no es lineal, usamos la misma
fórmula, pero ahora no para obtener la raíz sino el **siguiente
iterado** (que esperamos esté más cerca de ella):

```math
x^{(k)} = x^{(k-1)} - \frac{f(x^{(k-1)})}{f'(x^{(k-1)})}, \qquad k = 1, 2, \ldots
```

Al hacer esto despreciamos el término de la segunda derivada. Pero si
de verdad estamos convergiendo, $`(x^{(k)} - x^{(k-1)})^2`$ es mucho
más chico que $`x^{(k)} - x^{(k-1)}`$, así que no hay problema.

La interpretación geométrica: aproximamos $f$ por su **recta
tangente** en el punto $`(x^{(k-1)}, f(x^{(k-1)}))`$, y el siguiente
iterado $`x^{(k)}`$ es donde esa tangente corta el eje $x$. (Si no es
claro, vean otra vez la ecuación de la recta de arriba.) La primera
figura de [`graficar_newton.gp`](graficar_newton.gp) muestra varios
pasos para nuestro ejemplo: desde $`x^{(0)} = 0.1`$ se traza la
tangente en $`(x^{(0)}, f(x^{(0)}))`$, donde corta el eje está
$`x^{(1)}`$, y se repite. En muy pocos pasos se llega muy cerca de la
raíz.

### Convergencia

Queremos relacionar $`x^{(k)} - x^*`$ con $`x^{(k-1)} - x^*`$, como
en la definición del orden de convergencia. Usamos la misma expansión
de Taylor con $`x = x^*`$, pero ahora **sin** suponer que la segunda
derivada se anula. Suponemos también que $`x^*`$ es una raíz **simple**,
con $`f'(x^*) \neq 0`$, así que $f' \neq 0$ también cerca de la raíz.
Entonces

```math
0 = f(x^{(k-1)}) + \left(x^* - x^{(k-1)}\right) f'(x^{(k-1)})
+ \frac{1}{2}\left(x^* - x^{(k-1)}\right)^2 f''(\xi).
```

Dividiendo entre $`f'(x^{(k-1)})`$ y reacomodando:

```math
-\frac{f(x^{(k-1)})}{f'(x^{(k-1)})} - x^* + x^{(k-1)}
= \frac{f''(\xi)}{2 f'(x^{(k-1)})}\left(x^* - x^{(k-1)}\right)^2.
```

El primer y el tercer término del lado izquierdo juntos son
justamente $`x^{(k)}`$, según la fórmula de Newton. Queda

```math
x^{(k)} - x^* = \left[\frac{f''(\xi)}{2 f'(x^{(k-1)})}\right]\left(x^{(k-1)} - x^*\right)^2.
```

Es lo que buscábamos. Tomando valor absoluto, es la definición del
orden de convergencia con

```math
\left|\frac{f''(\xi)}{2 f'(x^{(k-1)})}\right| \le m
```

y, como el error de la iteración anterior aparece **al cuadrado**,
$p = 2$: suficientemente cerca de la raíz, el método de Newton
converge **cuadráticamente**. (En el problema 5.8 de [1] se obtiene lo
mismo escribiendo Newton como una iteración de punto fijo con
$`g'(x^*) = 0`$.) Eso explica por qué en la figura llegamos tan rápido a
la raíz, aunque empezamos a propósito en un punto lejano.

En la parte 1 de [`newton.py`](newton.py) se ve en números: desde
$`x^{(0)} = 0.1`$, los errores son $`6.4\times 10^{-2}`$,
$`1.9\times 10^{-3}`$, $`1.8\times 10^{-6}`$, $`1.6\times 10^{-12}`$: el
número de dígitos correctos se **duplica** en cada iteración, y en 6
iteraciones se llega a la raíz con todos los dígitos (contra 20 de
punto fijo y 27 de bisección). El cociente
$`|x^{(k)} - x^*|/|x^{(k-1)} - x^*|^2`$ tiende a
$`|f''(x^*)/(2f'(x^*))|`$, que vale $0.5$ en $`x^* = 1`$ y $0.94$ en
$`x^* \approx 2.49`$. Y, a diferencia de punto fijo, Newton encuentra las
**dos** raíces (la de la derecha desde $`x^{(0)} = 3`$, también en 6
iteraciones).

### Implementación

[1] no da una implementación de la versión básica de Newton (más
adelante implementa versiones modificadas, para varias dimensiones).
La nuestra, en [`fiscomp/raices.py`](../../fiscomp/raices.py), sigue
el mismo patrón que `punto_fijo`:

```python
def newton(f, f_prima, x0, kmax=200, tol=1e-8, multiplicidad=1, imprimir=False):
    x_viejo = x0
    for k in range(1, kmax):
        x_nuevo = x_viejo - multiplicidad * f(x_viejo) / f_prima(x_viejo)
        if imprimir:
            print(f"{k:3d} {x_nuevo:20.16f} {x_nuevo - x_viejo:12.4e} "
                  f"{abs(f(x_nuevo)):12.4e}")
        if cambio_relativo(x_viejo, x_nuevo) < tol:
            break
        x_viejo = x_nuevo
    else:
        return None, kmax
    return x_nuevo, k
```

- Recibe **dos** funciones: `f` y su derivada `f_prima`, y una sola
  aproximación inicial `x0` (como punto fijo; bisección pedía dos).
- El parámetro `multiplicidad` es para las raíces múltiples (abajo).
  Con el valor por omisión, 1, es la fórmula de Newton normal.
- Si `f_prima` vale cero exactamente, Python lanza un
  `ZeroDivisionError`; no lo atrapamos, para que se vea qué pasó.

### Raíces múltiples y otros problemas

Como adelantamos, hay situaciones en las que Newton se porta mal.

**La aproximación inicial.** En la figura empezamos cerca de 0, pero no
en 0: $f'(x)$ tiene $\sqrt{x}$ en el denominador, así que
$`x^{(0)} = 0`$ da un `ZeroDivisionError` (parte 2 de
[`newton.py`](newton.py)). Se arregla fácil, escogiendo otro punto.
Otros problemas no dependen de la aproximación inicial sino de cómo es
$f$.

**Pasos enormes cerca de un extremo.** Como $f'$ está en el
denominador, si un iterado cae cerca de un extremo local (donde
$`f' \approx 0`$), el paso es enorme y nos aleja mucho de la raíz. No hace
falta caer **en** el extremo, basta con estar cerca. Dos ejemplos:

- Con nuestra $f$, desde $`x^{(0)} = 1.8`$ (cerca de su mínimo, donde
  $`f'(1.8) = -0.008`$), el primer paso lleva a $`x^{(1)} = -25.8`$, y
  ahí $\sqrt{x}$ ya no está definida: `ValueError`.
- Con $f(x) = x^3 - x^2 - 1$ (raíz en $`x^* \approx 1.47`$, máximo local
  en $x = 0$ y mínimo local en $`x = 2/3`$), desde $`x^{(0)} = -0.5`$ el
  primer paso cae en $`x^{(1)} = 0.29`$, cerca del máximo, y el
  siguiente salta a $`x^{(2)} = -2.96`$ (segunda figura de
  [`graficar_newton.gp`](graficar_newton.gp), izquierda). De ahí
  regresa poco a poco, vuelve a caer cerca del máximo y vuelve a
  saltar; en algún momento un iterado se pasa a la derecha de la raíz,
  y desde ahí converge sin problemas. Al final encuentra la raíz, pero
  en 31 iteraciones (parte 3).

**Ciclos.** Peor aún: con $f(x) = \mathrm{sign}(x)\sqrt{|x|}$, cuya
raíz es $`x^* = 0`$, desde $`x^{(0)} = 1`$ la tangente lleva a
$`x^{(1)} = -1`$, y la siguiente de regreso a $`x^{(2)} = 1`$: un ciclo
infinito que nunca se acerca a la raíz (segunda figura, derecha). De
hecho, para esta $f$, $f/f' = 2x$, así que
$`x^{(k)} = x^{(k-1)} - 2x^{(k-1)} = -x^{(k-1)}`$ para **cualquier**
$`x^{(0)} \neq 0`$. Es un ejemplo artificial (en un problema real $f$
difícilmente sería perfectamente simétrica), pero muestra que Newton
puede no converger aunque la raíz esté ahí. `newton` regresa
`(None, kmax)`.

**Raíces múltiples.** En la prueba de convergencia supusimos
$`f'(x^*) \neq 0`$. En una raíz **múltiple** eso no se cumple, y es un
problema no solo para la prueba sino para la fórmula misma, que tiene
a $f'$ en el denominador. Como ejemplo (tercera figura de
[`graficar_newton.gp`](graficar_newton.gp)):

```math
f(x) = x^4 - 9x^3 + 25x^2 - 24x + 4 = (x - 2)^2\left(x^2 - 5x + 1\right),
```

que tiene raíces simples en $`x^* \approx 0.21`$ y $`x^* \approx 4.79`$
(las raíces de $x^2 - 5x + 1$, $`(5 \pm \sqrt{21})/2`$) y una raíz
**doble** en $`x^* = 2`$. En la parte 4 de [`newton.py`](newton.py):

- **Bisección no sirve**: $f$ no cambia de signo en $x = 2$ (toca el
  eje sin cruzarlo), así que la raíz no se puede encerrar. Ningún
  método con intervalo puede encontrarla.
- **Newton sí la encuentra, pero lento**: desde $`x^{(0)} = 1.5`$
  tarda 29 iteraciones (las raíces simples, en cambio, en 5 y 7). El
  cociente $`|x^{(k)} - x^*|/|x^{(k-1)} - x^*|`$ tiende a $1/2$:
  converge **linealmente**, con $m = 1/2$ (problema 5.9 de [1]).
- Para que vuelva a converger cuadráticamente hay que usar la fórmula
  modificada $`x^{(k)} = x^{(k-1)} - 2 f(x^{(k-1)})/f'(x^{(k-1)})`$
  (el origen de ese 2 es el problema 5.9 de [1]). Es
  `newton(f, f_prima, x0, multiplicidad=2)`, que llega en 6
  iteraciones.

**¿De dónde sale el $1/2$?** Cerca de una raíz doble,
$`f(x) \approx c\,(x - x^*)^2`$ y $`f'(x) \approx 2c\,(x - x^*)`$, así que
el paso de Newton es

```math
x^{(k)} - x^* = \left(x^{(k-1)} - x^*\right) - \frac{c\,(x^{(k-1)} - x^*)^2}{2c\,(x^{(k-1)} - x^*)}
= \frac{1}{2}\left(x^{(k-1)} - x^*\right):
```

el error solo se reduce a la mitad. Con el factor 2, el paso es
exactamente el que hace falta para cancelar este término. En general,
para una raíz de multiplicidad $q$ el factor es $q$, y sin él el
método converge linealmente con $m = 1 - 1/q$.

El problema es que, en la práctica, no sabemos de antemano si la raíz
es doble (o triple, etc.), así que no podemos escoger el factor. Un
truco que funciona sin conocer la multiplicidad (problema 5.10 de [1])
es aplicar Newton no a $f$ sino a

```math
w(x) = \frac{f(x)}{f'(x)},
```

que tiene una raíz **simple** en $`x^*`$, sea cual sea la multiplicidad
de la raíz de $f$. (Con $`f \approx c\,(x - x^*)^q`$, $`w \approx (x - x^*)/q`$.)
Nada es gratis: para aplicar Newton a $w$ hace falta

```math
w'(x) = 1 - \frac{f(x)\, f''(x)}{f'(x)^2},
```

es decir, también la segunda derivada de $f$, y cerca de la raíz es un
cociente de números muy pequeños, con cancelaciones. En nuestro
ejemplo, Newton aplicado a $w$ llega en 5 iteraciones.

**Una raíz doble está mal condicionada.** Con cualquiera de las tres
versiones, la raíz doble no se obtiene con más de unos 8 o 9 dígitos:
con el factor 2, el error baja a $`1.4\times 10^{-8}`$ y después ya no
mejora (sube y baja). La razón es el número de condición:
$`\kappa_f = 1/|f'(x^*)| = \infty`$. Cerca de $x = 2$,
$`f \approx -5\,(x - 2)^2`$, y al evaluar el polinomio se comete un
error de redondeo de alrededor de $10^{-14}$ (los términos valen
decenas); para $|x - 2| \lesssim \sqrt{10^{-14}/5} \approx 5\times 10^{-8}$,
$f$ es más chica que su propio error de redondeo, y ningún método puede
distinguir esos puntos de la raíz. Es un problema de todos los métodos,
no solo de Newton.

**Un detalle de punto flotante.** Desde $`x^{(0)} = 1`$, el primer paso
de Newton cae **exactamente** en $x = 2$ ($`f(1) = -3`$, $`f'(1) = 3`$), y
ahí $f(2) = f'(2) = 0$: el siguiente paso es $0/0$ y Python lanza
`ZeroDivisionError`. Haber encontrado la raíz exacta, ¡y tronar!

Hay otras modificaciones del método de Newton, como el
*backtracking* (descartar un paso "malo" y dar uno más corto). Muchas
de estas ideas se pueden usar también con otros métodos.

## Método de la secante

El gran requisito nuevo de Newton es evaluar, además de $f(x)$, la
derivada $f'(x)$. A veces eso es demasiado caro, o imposible (por
ejemplo, si $f$ es un programa del que solo conocemos los valores que
regresa). Se podría aproximar la derivada con diferencias finitas
([unidad 08](../08_diferencias_finitas/)), pero eso pide al menos dos
evaluaciones de $f$ por paso, y además hay que escoger $h$. El método
que veremos ahora es mejor, y es la opción a la que recurriremos
cuando queramos evitar derivadas.

### Algoritmo e interpretación

El método de la secante cambia la evaluación de la derivada por **una
sola** evaluación de la función. Partimos de la fórmula de Newton,

```math
x^{(k)} = x^{(k-1)} - \frac{f(x^{(k-1)})}{f'(x^{(k-1)})},
```

y aproximamos la derivada con los dos últimos puntos y sus valores de
la función:

```math
f'(x^{(k-1)}) \approx \frac{f(x^{(k-1)}) - f(x^{(k-2)})}{x^{(k-1)} - x^{(k-2)}}.
```

Parece una diferencia finita hacia atrás, pero el espaciamiento $h$
no está en una malla ni se escoge a mano: es la distancia entre los
dos últimos iterados, y cambia en cada iteración. Juntando las dos
ecuaciones, la fórmula del método de la secante es

```math
x^{(k)} = x^{(k-1)} - f(x^{(k-1)})\,\frac{x^{(k-1)} - x^{(k-2)}}{f(x^{(k-1)}) - f(x^{(k-2)})},
\qquad k = 2, 3, \ldots
```

La iteración empieza en $k = 2$ porque hacen falta **dos**
aproximaciones iniciales, $`x^{(0)}`$ y $`x^{(1)}`$. Pero, una vez que
arranca, solo hay que evaluar $f$ una vez por iteración (el otro valor
ya lo teníamos de la iteración anterior), y la derivada no aparece por
ningún lado.

¿Por qué "secante"? Una secante es una recta que corta a una curva en
dos o más puntos (del latín *secare*, cortar). La recta que pasa por
los puntos $(x_0, y_0)$ y $(x_1, y_1)$ es

```math
y - y_0 = \frac{y_1 - y_0}{x_1 - x_0}\,(x - x_0).
```

Si calculamos dónde corta el eje $x$ (poniendo $y = 0$ y despejando
$`x`$), sale exactamente la fórmula de arriba. Es decir: en cada paso
trazamos la recta secante que pasa por $`(x^{(k-2)}, f(x^{(k-2)}))`$ y
$`(x^{(k-1)}, f(x^{(k-1)}))`$, y el punto donde corta el eje $x$ es el
siguiente iterado, $`x^{(k)}`$. (En Newton era la recta **tangente**
en un solo punto.)

Esto se ve en [`graficar_secante.gp`](graficar_secante.gp) para nuestro
ejemplo. Aunque empezamos, a propósito, con dos puntos lejos de la
raíz ($`x^{(0)} = 0`$ y $`x^{(1)} = 1.7`$), trazar la recta, encontrar
el corte y repetir con los dos últimos puntos se acerca rápidamente a
la raíz. Lo importante: **no** hace falta que las dos aproximaciones
iniciales encierren a la raíz. En este ejemplo $`x^{(0)}`$ y
$`x^{(1)}`$ sí la encierran, pero $`x^{(1)}`$ y $`x^{(2)}`$ ya no, y no
importa: solo estamos trazando una recta que pasa por dos puntos.

Desde el punto de vista numérico, la secante calcula el cociente
$`[x^{(k-1)} - x^{(k-2)}]/[f(x^{(k-1)}) - f(x^{(k-2)})]`$, y cerca de
la raíz tanto el numerador como el denominador son pequeños: el
cociente se calcula con poca precisión relativa (cancelación, como en
las diferencias finitas). Por suerte, lo que más pesa es el factor de
enfrente, $`f(x^{(k-1)})`$, que también es pequeño: un error relativo
grande en el cociente se traduce en un error pequeño en el paso.

En el problema 5.12 de [1] se demuestra que el orden de convergencia
de la secante es la **razón áurea**,

```math
p = \frac{1 + \sqrt{5}}{2} \approx 1.618.
```

Es convergencia **superlineal**: no tan rápida como Newton ($`p = 2`$),
pero como no hay que evaluar la derivada, el intercambio puede valer
la pena.

### Implementación

En [`fiscomp/raices.py`](../../fiscomp/raices.py):

```python
def secante(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    f0 = f(x0)
    for k in range(1, kmax):
        f1 = f(x1)
        cociente = (x1 - x0) / (f1 - f0)
        x2 = x1 - f1 * cociente
        if imprimir:
            print(f"{k + 1:3d} {x2:20.16f} {abs(x2 - x1):12.4e} {abs(f(x2)):12.4e}")
        if cambio_relativo(x1, x2) < tol:
            break
        x0, x1 = x1, x2
        f0 = f1
    else:
        return None, kmax
    return x2, k
```

- Los parámetros son los mismos que los de `biseccion`, pero aquí `x0`
  y `x1` **no** tienen que encerrar a la raíz. Y cambia lo que
  significan: en `biseccion`, `x0`, `x1` y `x2` eran los extremos y el
  punto medio del intervalo; aquí son $`x^{(k-2)}`$, $`x^{(k-1)}`$ y
  $`x^{(k)}`$, los tres últimos iterados.
- El código es más sencillo que el de bisección: no hay que distinguir
  entre el punto medio viejo y el nuevo. En cada iteración se calcula
  el cociente, el nuevo iterado y el criterio de paro, y luego se
  "recorren" los puntos: `x0, x1 = x1, x2` descarta el más viejo.
- Para no desperdiciar evaluaciones, `f1` se reutiliza como el nuevo
  `f0`: una sola llamada a `f` por iteración.
- Si $`f(x^{(k-1)}) = f(x^{(k-2)})`$, la secante es horizontal, no
  corta el eje $x$, y Python lanza `ZeroDivisionError`.
- Con `imprimir=True`, la primera columna es el índice del nuevo
  iterado: empieza en 2, porque $`x^{(0)}`$ y $`x^{(1)}`$ son los
  iniciales.

### Resultados

En la parte 1 de [`secante.py`](secante.py) usamos, para la primera
raíz, los puntos de la figura, $(0, 1.7)$, y para la segunda dos
valores cerca de donde esperamos la raíz, $(2, 2.1)$, como se suele
hacer en la práctica. En los dos casos bastan 8 iteraciones.

La parte 2 estima el orden de convergencia a partir de los errores
$`e_k = |x^{(k)} - x^*|`$: si $`e_k \approx m\,e_{k-1}^p`$, entonces
$`e_k/e_{k-1} \approx (e_{k-1}/e_{k-2})^p`$, y

```math
p \approx \frac{\ln(e_k/e_{k-1})}{\ln(e_{k-1}/e_{k-2})}.
```

Lejos de la raíz estos valores no significan nada (la teoría es
asintótica; uno negativo quiere decir que el error subió), pero en las
últimas iteraciones dan $1.64$, $1.62$, $1.62$: la razón áurea.

La parte 3 compara los cuatro métodos con la tolerancia de siempre,
$10^{-8}$, contando también **cuántas veces se evalúa la función**
(con una clase que envuelve a $f$ y cuenta sus llamadas, usando
`__call__`, [unidad 07](../07_programacion_orientada_a_objetos/)):

| método | iteraciones (izq. / der.) | evaluaciones (izq. / der.) |
|---|---|---|
| punto fijo | 20 / 29 (con $g$ distintas) | 20 / 29 |
| bisección | 27 / 25 | 29 / 27 |
| Newton | 6 / 6 | 12 / 12 ($`f`$ y $`f'`$) |
| secante | 8 / 8 | 9 / 9 |

Comparada con punto fijo, la secante es mucho más rápida y, sobre todo,
encuentra **las dos** raíces sin tener que manipular la ecuación (no
hay que escoger una $`g`$). Comparada con bisección, toma muchas menos
iteraciones. Y toma apenas un par más que Newton, pero sin evaluar
derivadas: contando evaluaciones, es la más barata. Lo que sí hizo
falta fue adivinar un poco al escoger las aproximaciones iniciales.

### Cuándo tiene problemas

La secante hereda casi todos los problemas de Newton (pasos enormes
cerca de un extremo, ciclos), y además (parte 4 de
[`secante.py`](secante.py)):

- **Secante horizontal.** Si los dos puntos tienen el mismo valor de
  $f$, la recta no corta el eje $x$. Con $f(x) = x^2 - 2$ desde
  $`x^{(0)} = -1`$ y $`x^{(1)} = 1`$, $f(-1) = f(1) = -1$ y hay un
  `ZeroDivisionError`. Con $(1, 2)$ no hay problema.
- **Raíces múltiples.** Con la raíz doble de
  $`(x-2)^2(x^2 - 5x + 1)`$, desde $(1.5, 1.6)$, la secante tarda 33
  iteraciones: también pierde su orden de convergencia y converge
  linealmente, ahora con $e_k/e_{k-1} \to 0.618 = 1/1.618$. Y, como
  con Newton, no puede ubicar la raíz doble con más de 8 o 9 dígitos.

## Método de Ridders

El método de Ridders (C. Ridders, 1979) es uno de los temas más
modernos del curso. Los dos últimos métodos (Newton y secante)
obtienen el siguiente iterado como el corte de una **recta** con el
eje $x$; solo difieren en cómo construyen esa recta. Ridders sigue la
misma idea, pero escoge la recta con un truco ingenioso, sin usar la
derivada. La deducción es un poco larga, pero la fórmula final es
sencilla y casi no requiere contabilidad.

### Algoritmo

Ridders es un método **con intervalo**: supone
$`f(x_0)\,f(x_1) < 0`$. La idea principal es multiplicar $f$ por una
exponencial que la convierta en una recta:

```math
R(x) = f(x)\, e^{Qx}.
```

Queremos que $R(x) = c_0 + c_1 x$. Hay tres parámetros por determinar
($`c_0`$, $c_1$ y $`Q`$), así que usamos tres puntos: los extremos del
intervalo, $x_0$ y $x_1$, y su punto medio, $x_2 = (x_0 + x_1)/2$. (Ojo:
con una sola $Q$ no se puede volver recta a cualquier función en
**todo** el intervalo; lo que pedimos es que los tres puntos
$`(x_i, R(x_i))`$ estén sobre una recta. La parte 1 de
[`ridders.py`](ridders.py) compara $R(x)$ con esa recta en otros
puntos: se parecen, pero no son iguales.) Usamos la notación
$`R_i \equiv R(x_i)`$ y $`f_i \equiv f(x_i)`$. Como $x_2$ es el punto
medio, si los tres puntos están sobre una recta,

```math
R_2 = \frac{R_0 + R_1}{2}.
```

Definimos también la mitad del intervalo,

```math
d = x_2 - x_0 = x_1 - x_2.
```

Sustituyendo $`R_i = f_i\, e^{Qx_i}`$ en la condición de la recta:

```math
f_0\, e^{Qx_0} + f_1\, e^{Qx_1} - 2 f_2\, e^{Qx_2} = 0.
```

Como $x_2 = x_0 + d$ y $x_1 = x_0 + 2d$, al sacar $`e^{Qx_0}`$ como
factor común queda

```math
f_1\, e^{2Qd} - 2 f_2\, e^{Qd} + f_0 = 0,
```

que es una ecuación **cuadrática** en $`e^{Qd}`$. Con la fórmula
general:

```math
e^{Qd} = \frac{f_2 - \mathrm{sign}(f_0)\sqrt{f_2^2 - f_0 f_1}}{f_1}.
```

Como $`f_0 f_1 < 0`$, el radicando $`f_2^2 - f_0 f_1`$ es positivo, y
la raíz cuadrada es mayor que $|f_2|$. El signo,
$`-\mathrm{sign}(f_0)`$, sale de pedir $`e^{Qd} > 0`$. Hay dos casos:

- $f_0 < 0$ y $f_1 > 0$: el denominador es positivo, así que el
  numerador también debe serlo. Si $f_2 > 0$, la raíz debe entrar con
  signo $+$; si $f_2 < 0$, el primer término es negativo y la raíz
  (que es mayor en magnitud) también debe entrar con $+$ para que el
  numerador sea positivo. En los dos casos el signo es $+$, que es
  $`-\mathrm{sign}(f_0)`$.
- $f_0 > 0$ y $f_1 < 0$: con el mismo razonamiento, el signo es $-$,
  que otra vez es $`-\mathrm{sign}(f_0)`$.

Con esto $Q$ queda determinada por $d$, $f_0$, $f_1$ y $f_2$, y con
ella $R(x)$. Como $R$ es (en los tres puntos) una recta, hacemos lo
mismo que en la secante: buscamos dónde corta el eje $x$. El nuevo
punto $x_3$ es el corte de la recta que pasa por $(x_1, R_1)$ y
$(x_2, R_2)$ (que también pasa por $`(x_0, R_0)`$). Con la fórmula de la
secante:

```math
x_3 = x_2 - R_2\,\frac{x_2 - x_1}{R_2 - R_1}
= x_2 + \frac{d}{1 - R_1/R_2}
= x_2 + \mathrm{sign}(f_0)\,\frac{f_2\, d}{\sqrt{f_2^2 - f_0 f_1}}.
```

En la segunda igualdad dividimos numerador y denominador entre $R_2$ y
usamos $x_2 - x_1 = -d$. En la tercera usamos

```math
\frac{R_1}{R_2} = \frac{f_1\, e^{Qx_1}}{f_2\, e^{Qx_2}} = \frac{f_1}{f_2}\, e^{Qd}
= 1 - \mathrm{sign}(f_0)\,\frac{\sqrt{f_2^2 - f_0 f_1}}{f_2},
```

con el valor de $`e^{Qd}`$ de arriba. Es decir: encontramos el corte de
$R(x)$ con el eje, y lo volvimos a escribir solo en términos de $f$,
que es como estaba planteado el problema. La fórmula final solo pide
evaluar $f$, nunca $Q$ ni $R$.

Siguiendo el artículo original de Ridders, se puede quitar el
$`\mathrm{sign}(f_0)`$ dividiendo numerador y denominador entre $f_0$:

```math
x_3 = x_2 + (x_1 - x_2)\,\frac{f_2/f_0}{\sqrt{(f_2/f_0)^2 - f_1/f_0}}.
```

Esta forma muestra una propiedad muy buena del método: como
$`f_0 f_1 < 0`$, el término $`-f_1/f_0`$ es positivo, así que el
denominador es mayor en magnitud que el numerador. Entonces
$|x_3 - x_2| < d$: **$x_3$ siempre queda dentro del intervalo**, y el
método siempre converge. (Desde el punto de vista numérico, esta
fórmula divide números que se hacen muy chicos cerca de la raíz y
luego resta cocientes; como en la secante, lo que pesa más es el
factor $f_2$, que también se hace chico.) En nuestra implementación
usamos la forma con $`\mathrm{sign}(f_0)`$, que es la misma cuenta.

En [`graficar_ridders.gp`](graficar_ridders.gp) está el primer paso
para nuestro ejemplo en $(0, 1.5)$ (parte 1 de [`ridders.py`](ridders.py)):
$f(x)$ y $R(x)$ son funciones muy distintas, $Q = 0.70$, y la recta
que pasa por $(x_0, R_0)$, $(x_2, R_2)$, $(x_1, R_1)$ corta el eje en
$x_3 = 0.984$: con **un solo** paso ya estamos muy cerca de la raíz
$`x^* = 1`$. El acercamiento de la derecha muestra que el corte de la
recta no es la raíz de $f$ (ni la de $R$, que tiene las mismas raíces
que $f$, porque $`e^{Qx} > 0`$).

**Las iteraciones.** Después de obtener $x_3$, Ridders forma un
intervalo nuevo con $x_3$ y uno de los $x_i$: revisa si
$`f_3 f_i < 0`$ para $i = 0, 1, 2$, para que la raíz siga encerrada
entre $x_3$ y ese $x_i$, renombra los dos extremos como $x_0$ y $x_1$
y repite todo. En nuestra implementación, si $x_2$ y $x_3$ encierran la
raíz usamos ese intervalo (es el más chico, porque los dos están
adentro); si no, $x_3$ y el extremo con el signo opuesto.

### Implementación

[1] deja la implementación como ejercicio. La nuestra, en
[`fiscomp/raices.py`](../../fiscomp/raices.py) (sin el `imprimir`):

```python
def ridders(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    f0 = f(x0)
    f1 = f(x1)
    if f0 * f1 > 0:
        raise ValueError(...)
    if f0 == 0:
        return x0, 0
    if f1 == 0:
        return x1, 0

    x3_anterior = None
    for k in range(1, kmax):
        x2 = (x0 + x1) / 2
        f2 = f(x2)
        if f2 == 0:
            return x2, k
        signo = 1.0 if f0 > 0 else -1.0
        x3 = x2 + signo * f2 * (x2 - x0) / raiz_cuadrada(f2**2 - f0 * f1)
        f3 = f(x3)
        if f3 == 0:
            return x3, k
        if x3_anterior is not None and cambio_relativo(x3_anterior, x3) < tol:
            break
        if f2 * f3 < 0:
            x0, f0, x1, f1 = x2, f2, x3, f3
        elif f0 * f3 < 0:
            x1, f1 = x3, f3
        else:
            x0, f0 = x3, f3
        x3_anterior = x3
    else:
        return None, kmax
    return x3, k
```

- Las revisiones del principio son las mismas de `biseccion`: que el
  intervalo encierre una raíz y que los extremos no sean ya la raíz.
  También revisamos $f_2 = 0$ y $f_3 = 0$, por la misma razón que en
  bisección.
- El criterio de paro compara dos estimaciones $x_3$ sucesivas (en la
  primera iteración todavía no hay con qué comparar).
- Cada iteración evalúa $f$ **dos** veces: en el punto medio $x_2$ y en
  la nueva estimación $x_3$.

### Resultados

En la parte 2 de [`ridders.py`](ridders.py), con los mismos intervalos
que usamos con bisección, $(0, 1.5)$ y $(1.5, 3)$, Ridders converge en
**5** iteraciones (bisección necesitaba 27 y 25). Los errores en la
raíz derecha son $`4.8\times 10^{-2}`$, $`2.6\times 10^{-4}`$,
$`2.6\times 10^{-7}`$, $`6.2\times 10^{-11}`$: el número de dígitos
correctos casi se duplica en cada iteración, convergencia
típicamente **cuadrática**. Esto es un poco engañoso, porque cada
iteración cuesta dos evaluaciones de $f$; por evaluación, el orden
efectivo es $\sqrt{2} \approx 1.41$. Aun así es superlineal, y mucho
más rápido que bisección.

Como todo método con intervalo, Ridders no puede con una raíz que no
se puede encerrar (la raíz doble da `ValueError`), y si el intervalo
encierra un polo en vez de una raíz, converge al polo: con el pozo
finito en $(1.5, 1.75)$ llega a $\pi/2$ con $|f| \approx 4\times 10^8$
(parte 4).

## Resumen de los métodos en una dimensión

Ya vimos cinco métodos para resolver ecuaciones no lineales:

- **Punto fijo:** método abierto; sencillo; no siempre converge.
- **Bisección:** método con intervalo; sencillo; siempre converge;
  convergencia lineal.
- **Newton:** método abierto; necesita la derivada; casi siempre
  convergencia cuadrática; a veces lento, o algo peor. (Hay quien dice
  que hay que evitarlo, pero es exagerar.)
- **Secante:** método abierto; parecido a Newton pero sin la derivada;
  casi siempre convergencia superlineal; a veces lento, o algo peor.
- **Ridders:** método con intervalo; convergencia superlineal; rara
  vez es lento.

Con nuestra ecuación de ejemplo y tolerancia $10^{-8}$ (parte 3 de
[`ridders.py`](ridders.py)):

| método | iteraciones (izq. / der.) | evaluaciones (izq. / der.) |
|---|---|---|
| punto fijo | 20 / 29 (con $g$ distintas) | 20 / 29 |
| bisección | 27 / 25 | 29 / 27 |
| Newton | 6 / 6 | 12 / 12 ($`f`$ y $`f'`$) |
| secante | 8 / 8 | 9 / 9 |
| Ridders | 5 / 5 | 12 / 12 |

Hay métodos todavía más rápidos y confiables. El más conocido es el
**método de Brent**: tiene intervalo, es tan confiable como bisección
y, para funciones que no son patológicas, tan rápido como Newton o la
secante. Pero su contabilidad es más complicada, así que no lo
veremos. Y para todos los métodos con intervalo vale la misma
advertencia: si la raíz no se puede encerrar (como la raíz doble), no
sirven.

Con todos estos pros y contras, en lo que sigue usaremos casi siempre
**Newton** (sobre todo al pasar a varias dimensiones) o la **secante**
(cuando no tengamos información de la derivada). Cuando se necesita la
rapidez de estos métodos y la confiabilidad de uno con intervalo, se
puede usar un método **híbrido**, que da pasos de Newton mientras se
queden dentro del intervalo y de bisección cuando no (problema 5.7 de
[1]).

## Ceros de polinomios

Un caso especial de una ecuación no lineal en una variable es una
ecuación **polinomial**:

```math
c_0 + c_1 x + c_2 x^2 + c_3 x^3 + \cdots + c_{n-1} x^{n-1} = 0.
```

Por el teorema fundamental del álgebra, un polinomio de grado $n - 1$
tiene $n - 1$ raíces (contando multiplicidades y raíces complejas). El
problema ya es distinto del de la sección anterior, donde buscábamos
una o dos raíces: aquí puede haber muchas, y queremos todas.

En [`fiscomp/polinomios.py`](../../fiscomp/polinomios.py) un polinomio
se guarda como la lista de sus coeficientes **empezando por el término
constante**, `c = [c0, c1, ..., cn]`, así que `c[k]` es el coeficiente
de $`x^k`$.

### Los retos

**Raíces múltiples.** Ya vimos (sección "Raíces múltiples y otros
problemas") que en una raíz múltiple $`f'(x^*) = 0`$, así que, con la
definición de la sección "Condición", el problema está **siempre** mal
condicionado: los métodos con intervalo pueden no servir y Newton se
vuelve lento. Por lo que vimos de álgebra lineal (unidad 09), ya sabemos
qué quiere decir "mal condicionado": si cambiamos un poco los
coeficientes del problema, la solución cambia mucho. Por ejemplo,

```math
x^2 - 4x + 4 = 0
```

tiene una raíz doble, $`x^* = 2`$, porque es $`(x - 2)^2 = 0`$. Si
cambiamos el último coeficiente en 0.25% (parte 1 de
[`polinomios_mal_condicionados.py`](polinomios_mal_condicionados.py)):

| ecuación | raíces | cambio en las raíces |
|---|---|---|
| $`x^2 - 4x + 4 = 0`$ | $2$, $2$ | |
| $`x^2 - 4x + 3.99 = 0`$ | $1.9$, $2.1$ | 5% |
| $`x^2 - 4x + 4.01 = 0`$ | $`2 - 0.1i`$, $`2 + 0.1i`$ | ¡ya no son reales! |

En el segundo caso las raíces se movieron veinte veces más que el
coeficiente. En el tercero, un cambio igual de pequeño convirtió la
raíz doble real en un par de raíces complejas conjugadas. (Python tiene
números complejos: `complex(2.0, 0.1)` o `2 + 0.1j`, con `j` como
unidad imaginaria.)

**El polinomio de Wilkinson.** No hace falta una raíz múltiple para que
haya problemas. El famoso polinomio de Wilkinson es

```math
W(x) = \prod_{k=1}^{20} (x - k) = (x - 1)(x - 2)\cdots(x - 20)
     = x^{20} - 210\,x^{19} + 20\,615\,x^{18} - \cdots + 2\,432\,902\,008\,176\,640\,000,
```

con las 20 raíces $`x^* = 1, 2, \ldots, 20`$, bien separadas. Uno
esperaría que un cambio pequeñísimo en los coeficientes casi no las
moviera. Wilkinson cambió el coeficiente de $`x^{19}`$ de $-210$ a

```math
-210 - 2^{-23} = -210.0000001192093,
```

un cambio relativo de $`5.7 \times 10^{-10}`$. El resultado (parte 4
del script y la figura de
[`graficar_wilkinson.gp`](graficar_wilkinson.gp), como la figura 5.12
de [1]) es dramático: diez raíces se vuelven complejas, en cinco
pares conjugados con partes imaginarias grandes:

| raíces originales | raíces con $`c_{19} = -210 - 2^{-23}`$ |
|---|---|
| 1, 2, 3, 4, 5 | 1, 2, 3, 4, 5 (a 6 cifras) |
| 6, 7, 8, 9 | 6.000006, 6.9997, 8.0072, 8.9175 |
| 10, 11 | $`10.0953 \pm 0.6431\,i`$ |
| 12, 13 | $`11.7936 \pm 1.6522\,i`$ |
| 14, 15 | $`13.9923 \pm 2.5188\,i`$ |
| 16, 17 | $`16.7307 \pm 2.8126\,i`$ |
| 18, 19 | $`19.5024 \pm 1.9403\,i`$ |
| 20 | 20.8469 |

(La tabla solo ordena las raíces por su parte real: no dice en cuál
se convirtió cada raíz original.) Según [1], las que más se mueven son
las que eran 15 y 16. Es importante
entender que **esto no es un error del método** para encontrar raíces:
son las raíces verdaderas del polinomio perturbado, que resultan muy
distintas de las del polinomio original. (Las obtuvimos con Newton y
deflación, que veremos más abajo; desde dos puntos iniciales distintos
coinciden a unas cuatro cifras.)

Hay algo todavía peor. Los coeficientes de $W$ llegan a
$`20! \approx 2.4 \times 10^{18}`$, más que $`2^{53} \approx 9.0 \times 10^{15}`$,
así que no todos caben exactos en un `float` (unidad 06). En Python
los `int` no tienen límite de tamaño, así que podemos calcularlos
exactos con `coeficientes_desde_raices(range(1, 21))`; al convertirlos
a `float`, 5 de los 21 cambian (los de $`x^3`$ a $`x^7`$), con un
cambio relativo de alrededor de $`10^{-16}`$ (parte 2). Es decir: ni
siquiera podemos escribir **exactamente** el polinomio de Wilkinson en
punto flotante, y ya vimos que cambios pequeños en los coeficientes
mueven mucho las raíces.

**La lección.** Encontrar las raíces a partir de los coeficientes puede
ser un problema muy mal condicionado, así que hay que evitarlo cuando
se pueda. El de Wilkinson es un ejemplo extremo, pero la idea general
es tener cuidado con los pasos matemáticos previos que llevan a un
problema polinomial: muchas veces el polinomio se puede evaluar sin
pasar por sus coeficientes (como haremos con los polinomios de
Legendre).

### Evaluar un polinomio: la regla de Horner

Antes de buscar raíces hay que saber evaluar el polinomio. Calcular
cada potencia $`x^k`$ por separado (multiplicando $x$ por sí misma) es
caro: $`1 + 2 + \cdots + (n - 1) = n(n-1)/2`$ multiplicaciones para un
polinomio de grado $n$. Es mejor agrupar así (**regla de Horner**,
problema 2.11 de [1]):

```math
p(x) = c_0 + x\Big(c_1 + x\big(c_2 + x(c_3 + \cdots + x(c_{n-1} + x\,c_n)\cdots)\big)\Big),
```

y evaluar de adentro hacia afuera, de derecha a izquierda en la lista
de coeficientes: se empieza con $p = c_n$ y en cada paso se hace
$`p \leftarrow p\,x + c_k`$. Son solo $n$ multiplicaciones y no se
calcula ninguna potencia. En el mismo recorrido se puede acumular la
derivada (problema 3.11 de [1]): antes de actualizar $p$, se hace
$`p' \leftarrow p'\,x + p`$. Así, `horner(c, x)` regresa
$`(p(x), p'(x))`$, justo lo que necesita Newton. Funciona igual con
$x$ real o complejo.

**¿Cuántas cifras se pueden obtener?** Cada suma de Horner redondea, y
el error al evaluar es del orden de

```math
\epsilon_m \sum_{k=0}^{n} |c_k|\,|x|^k,
```

que puede ser muchísimo mayor que $`|p(x)|`$ cuando los coeficientes
son grandes y de signos alternados (se cancelan al sumar, como en la
unidad 06). Cerca de una raíz, $`p(x) \approx p'(x^*)(x - x^*)`$,
así que **ningún** método que evalúe $p$ de esta forma puede
garantizar distinguir $x$ de $`x^*`$ si

```math
|x - x^*| \lesssim \frac{\epsilon_m \sum_k |c_k|\,|x^*|^k}{|p'(x^*)|}.
```

Es el mismo límite que vimos con la raíz doble de Newton. Para $W$
(parte 3 de
[`polinomios_mal_condicionados.py`](polinomios_mal_condicionados.py)):

| $`x^*`$ | $`\epsilon_m \sum_k \lvert c_k\rvert x^k`$ | $`\lvert W'(x^*)\rvert`$ | $`\lvert x - x^*\rvert`$ mínimo |
|---|---|---|---|
| 1 | $`1.1 \times 10^{4}`$ | $`1.2 \times 10^{17}`$ | $`9 \times 10^{-14}`$ |
| 5 | $`2.9 \times 10^{7}`$ | $`3.1 \times 10^{13}`$ | $`9 \times 10^{-7}`$ |
| 10 | $`1.6 \times 10^{10}`$ | $`1.3 \times 10^{12}`$ | $`1 \times 10^{-2}`$ |
| 15 | $`1.8 \times 10^{12}`$ | $`1.1 \times 10^{13}`$ | $`2 \times 10^{-1}`$ |
| 20 | $`7.5 \times 10^{13}`$ | $`1.2 \times 10^{17}`$ | $`6 \times 10^{-4}`$ |

Es una cota pesimista (supone que todos los errores de redondeo se
suman con el mismo signo), pero el orden de magnitud es correcto: al
buscar las raíces del $W$ sin perturbar con Newton y deflación desde
dos puntos iniciales distintos, las raíces mayores que 10 difieren
desde la segunda o tercera cifra decimal (por ejemplo, 14.99999 y
14.97611 para la raíz 15). Ese ruido no es un error de Newton: es todo
lo que se puede sacar de $W$ evaluado en punto flotante. Las raíces
del $W$ perturbado se mueven mucho más que eso, así que la figura sí es
confiable.

### Una raíz a la vez: Newton

La manera más fácil de encontrar los ceros de un polinomio es tratarlo
como cualquier otra ecuación no lineal y usar uno de los cinco métodos
de la sección anterior. Si tenemos la derivada y empezamos cerca de la
raíz, Newton es muy rápido. Pero para un polinomio de grado alto hay
que encontrar muchas raíces, una tras otra, y es crucial tener una
buena aproximación inicial para **cada** una. Si no, hay que adivinar,
por ejemplo con una malla de puntos iniciales, y muchos de ellos
acabarán encontrando la misma raíz otra vez (desperdiciando cómputo);
peor aún, para estar seguros de encontrar todas, quizá haya que repetir
todo con una malla más fina.

**Los polinomios de Legendre.** Veamos un caso concreto: las raíces de
los polinomios de Legendre $`P_n(x)`$, que aparecen en la expansión
multipolar del electromagnetismo y que obtuvimos (en la unidad 10) al
ortonormalizar los monomios con Gram-Schmidt. Las necesitaremos más
adelante, para la cuadratura gaussiana (capítulo 7 de [1]); aquí
preparamos el terreno. Para evaluarlos **no usamos sus coeficientes**,
sino la **recurrencia de Bonnet** (ec. 2.86 de [1]),

```math
P_0(x) = 1, \qquad P_1(x) = x, \qquad
P_{j+1}(x) = \frac{(2j + 1)\,x\,P_j(x) - j\,P_{j-1}(x)}{j + 1}, \quad j = 1, 2, \ldots, n - 1,
```

y la derivada a partir de los dos últimos (ec. 2.89 de [1]):

```math
P_n'(x) = \frac{n\left(P_{n-1}(x) - x\,P_n(x)\right)}{1 - x^2}.
```

Esto es la función `legendre(n, x)`, que regresa
$`(P_n(x), P_n'(x))`$. Como nunca construye los coeficientes, no tiene
los problemas de condición que acabamos de ver.

**Las aproximaciones iniciales.** Los polinomios de Legendre se han
estudiado muchísimo, y se sabe dónde están sus raíces. Si numeramos las
$n$ raíces de $`P_n`$ como $`x_i^*`$ con $`i = 0, 1, \ldots, n - 1`$
(contando desde la mayor), cumplen (ec. 5.67 de [1])

```math
\cos\left(\frac{2i + 2}{2n + 1}\pi\right) \le x_i^* \le \cos\left(\frac{2i + 1}{2n + 1}\pi\right).
```

(En [1] las cotas están escritas en el orden contrario; como el coseno
decrece en $`[0, \pi]`$, el orden correcto es este.) Tomamos como
aproximación inicial el punto medio de los ángulos (ec. 5.68 de [1]):

```math
x_i^{(0)} = \cos\left(\frac{4i + 3}{4n + 2}\pi\right).
```

**Simetría.** Las raíces de $`P_n`$ son simétricas alrededor de cero:
si $`x^*`$ es raíz, también lo es $`-x^*`$. Así que basta con buscar
las `n // 2` raíces positivas (la división entera sirve igual para $n$
par o impar); si $n$ es impar, la raíz que falta es $`x^* = 0`$.

**Implementación.** `raices_legendre(n)` hace justo eso: para cada
$`i < n/2`$, llama a `newton` (de `fiscomp/raices.py`) con
$`x_i^{(0)}`$ y guarda la raíz y su negativa. En [1] se escribe una
versión especial de Newton (`legnewton`) porque `legendre` regresa
$`P_n`$ y $`P_n'`$ juntos y `newton` los quiere como dos funciones
distintas. Aquí preferimos reutilizar `newton` con dos `lambda`:

```python
newton(lambda x: legendre(n, x)[0], lambda x: legendre(n, x)[1], x0)
```

El precio es que cada iteración calcula la recurrencia dos veces (una
para $`P_n`$ y otra para $`P_n'`$); para nosotros, la claridad vale más.

**Resultados.** Para $n = 9$ (parte 1 de
[`raices_polinomios.py`](raices_polinomios.py)) las raíces son

```
-0.96816024, -0.83603111, -0.61337143, -0.32425342, 0, 0.32425342, 0.61337143, 0.83603111, 0.96816024
```

iguales a las de [1]. Cada aproximación inicial queda dentro de sus
cotas, y Newton converge en 3 o 4 iteraciones, con
$`|P_9(x_i^*)| \lesssim 10^{-14}`$. Las raíces se amontonan cerca de
los extremos $\pm 1$ (figura de
[`graficar_legendre.gp`](graficar_legendre.gp)).

**¿Y si usáramos los coeficientes?** La parte 2 hace lo mismo pero
evaluando $`P_n`$ y $`P_n'`$ con `horner` y los coeficientes de
$`P_n`$ (calculados con la misma recurrencia, en
`coeficientes_legendre`). Como $`|P_n(x)| \le 1`$ en $`[-1, 1]`$, en
las raíces debería dar casi cero:

| $n$ | $`\max_k \lvert c_k\rvert`$ | $`\lvert P_n(x^*)\rvert`$, recurrencia | $`\lvert P_n(x^*)\rvert`$, coeficientes | error de las raíces | Newton no converge |
|---|---|---|---|---|---|
| 10 | $`4 \times 10^{2}`$ | $`2 \times 10^{-14}`$ | $`3 \times 10^{-14}`$ | $`3 \times 10^{-16}`$ | 0 de 5 |
| 20 | $`2 \times 10^{6}`$ | $`3 \times 10^{-14}`$ | $`1 \times 10^{-10}`$ | $`3 \times 10^{-12}`$ | 0 de 10 |
| 30 | $`7 \times 10^{9}`$ | $`4 \times 10^{-14}`$ | $`7 \times 10^{-7}`$ | $`6 \times 10^{-9}`$ | 0 de 15 |
| 40 | $`3 \times 10^{13}`$ | $`2 \times 10^{-14}`$ | $`2 \times 10^{-3}`$ | $`8 \times 10^{-7}`$ | 7 de 20 |
| 50 | $`2 \times 10^{17}`$ | $`5 \times 10^{-14}`$ | $35$ | $`6 \times 10^{-1}`$ | 11 de 25 |

Con la recurrencia, el resultado es igual de bueno para cualquier
$n$. Con los coeficientes, que crecen y alternan de signo, el error de
redondeo crece con $n$, hasta que con $n = 50$ "evaluar" $`P_{50}`$ en
sus raíces da 35 (¡cuando $`|P_{50}| \le 1`$!) y Newton ya no
encuentra las raíces.

**Newton con deflación.** Con los polinomios de Legendre teníamos
buenas aproximaciones iniciales. Con un polinomio cualquiera, como el
de Wilkinson perturbado, no; además, sus raíces pueden ser complejas.
Una salida (que no viene en [1], aunque se menciona en la nota 63 del
capítulo 5) es la **deflación**: en cuanto encontramos una raíz $r$,
dividimos el polinomio entre $(x - r)$ y seguimos buscando en el
cociente, que ya no tiene a $r$. Así nunca volvemos a encontrar la
misma raíz. La división, $`p(x) = (x - r)\,q(x) + \text{residuo}`$, se
hace igualando potencias de $x$ de la más alta a la más baja
(**división sintética**):

```math
q_{n-1} = c_n, \qquad q_{k-1} = c_k + r\,q_k \quad (k = n - 1, \ldots, 1).
```

Es la función `deflacion(c, r)`, y `raices_por_deflacion(c, x0)` repite
"Newton desde $`x^{(0)}`$, deflación" hasta que queda un polinomio de
grado 1, cuya raíz es $`-q_0/q_1`$. Dos detalles:

- $`x^{(0)}`$ es **complejo** (por omisión $0.5 + 0.5i$). Python hace
  aritmética compleja con los mismos `+`, `*` y `/`, así que `horner` y
  `newton` funcionan sin cambios. Desde un punto real, Newton nunca
  saldría del eje real y no podría llegar a una raíz compleja.
- Cada raíz se busca en un polinomio ya dividido varias veces, así que
  arrastra el error de las raíces anteriores. Conviene encontrar
  primero las raíces **chicas** (de menor valor absoluto), y por eso
  $`x^{(0)}`$ está cerca de cero.

Así se calcularon las raíces de Wilkinson de arriba.

### Todas las raíces a la vez: la matriz compañera

Con los polinomios de Legendre no tuvimos que pasar por los
coeficientes, pero supusimos que teníamos buenas aproximaciones
iniciales. ¿Y si se trata de un polinomio nuevo, que nadie ha
estudiado? Hay otra idea, que usa álgebra lineal para encontrar
**todas** las raíces a la vez. Advertencias desde el principio: este
método sí necesita los coeficientes (así que todo lo que dijimos de la
condición aplica), y es más caro que los métodos especiales para
polinomios, como el de Laguerre (que no veremos).

En la unidad 10 dijimos que **no** hay que calcular los eigenvalores de
una matriz resolviendo su polinomio característico; ahora sabemos por
qué: encontrar raíces de polinomios a partir de los coeficientes puede
estar mal condicionado. Pero nada impide ir en la dirección contraria:
convertir un polinomio en un problema de eigenvalores y usar los
métodos de eigenvalores que ya tenemos.

Tomemos un polinomio **mónico** (con coeficiente 1 en la potencia más
alta):

```math
p(x) = c_0 + c_1 x + c_2 x^2 + \cdots + c_{n-1} x^{n-1} + x^n.
```

Si el coeficiente de $`x^n`$ no es 1, se dividen todos los coeficientes
entre él; las raíces no cambian. Definimos la **matriz compañera**, de
$n \times n$ (ec. 5.70 de [1]):

```math
C = \begin{pmatrix}
0 & 1 & 0 & \cdots & 0 \\
0 & 0 & 1 & \cdots & 0 \\
\vdots & \vdots & \vdots & \ddots & \vdots \\
0 & 0 & 0 & \cdots & 1 \\
-c_0 & -c_1 & -c_2 & \cdots & -c_{n-1}
\end{pmatrix}.
```

Unos en la diagonal de arriba de la principal, los coeficientes con
signo menos en el último renglón, y ceros en todo lo demás. Su
propiedad notable: su polinomio característico,
$`\det(C - \lambda I)`$, es (salvo un signo) justo $p(\lambda)$. Por
lo tanto, **las raíces de $p$ son los eigenvalores de $C$**: un
problema no lineal con $n$ raíces se convierte en un problema de
eigenvalores de $n \times n$.

Probemos la segunda afirmación, que es la que nos interesa. Si $`x^*`$
es raíz de $p$, el eigenvector es la "torre" de potencias
$`\mathbf{v} = (1, x^*, (x^*)^2, \ldots, (x^*)^{n-1})^T`$. En efecto,
multiplicando:

```math
C \begin{pmatrix} 1 \\ x^* \\ \vdots \\ (x^*)^{n-2} \\ (x^*)^{n-1} \end{pmatrix}
= \begin{pmatrix} x^* \\ (x^*)^2 \\ \vdots \\ (x^*)^{n-1} \\ -c_0 - c_1 x^* - \cdots - c_{n-1}(x^*)^{n-1} \end{pmatrix}
= \begin{pmatrix} x^* \\ (x^*)^2 \\ \vdots \\ (x^*)^{n-1} \\ (x^*)^n \end{pmatrix}
= x^* \begin{pmatrix} 1 \\ x^* \\ \vdots \\ (x^*)^{n-2} \\ (x^*)^{n-1} \end{pmatrix}.
```

En la primera igualdad cada uno de los primeros $n - 1$ renglones de
$C$ "recorre" el vector un lugar hacia arriba, y el último es el
producto punto con los coeficientes. En la segunda usamos que
$`x^*`$ es raíz: $`p(x^*) = 0`$ quiere decir
$`(x^*)^n = -c_0 - c_1 x^* - \cdots - c_{n-1}(x^*)^{n-1}`$. En la
tercera sacamos $`x^*`$ como factor común. Así que $\mathbf{v}$ es
eigenvector de $C$ con eigenvalor $`x^*`$.

**Implementación.** `matriz_companera(c)` construye $C$ (dividiendo
entre $`c_n`$), y `raices_companera(c, desplazamiento=s)` le aplica
`metodo_qr` de la unidad 10. Recordemos sus condiciones: eigenvalores
reales, con valores absolutos distintos y ninguno cero. Por eso, como
en [`simulaciones/espines/`](../../simulaciones/espines/), se aplica a
$C - sI$ y al final se suma $s$ a cada eigenvalor.

**Resultados** (parte 3 de [`raices_polinomios.py`](raices_polinomios.py)),
con $`P_9`$:

- Con $`x^* = 0.96816024`$ y $`\mathbf{v} = (1, x^*, \ldots, (x^*)^8)`$,
  $`\|C\mathbf{v} - x^*\mathbf{v}\| / \|\mathbf{v}\| \approx 10^{-16}`$:
  la prueba de arriba funciona.
- **Sin desplazamiento**, `metodo_qr` falla de dos maneras. Con
  $`P_9`$, $`x^* = 0`$ es raíz, así que $C$ es singular y la
  descomposición QR divide entre cero (`ZeroDivisionError`). Con
  $`P_8`$, que no tiene la raíz cero, la diagonal de $`A^{(k)}`$ se
  queda en ceros: las raíces vienen en pares $`\pm x^*`$, del mismo
  valor absoluto, y el método QR no puede separarlas.
- **Con $s = -2$**, las raíces de $C - sI$ quedan entre 1 y 3, todas
  positivas y distintas, y los resultados coinciden con los de Newton
  a $`3 \times 10^{-14}`$ (con `kmax = 1000`; con 500 iteraciones, solo
  a $`4 \times 10^{-11}`$: las raíces desplazadas están juntas y el
  método QR converge despacio).

**Limitaciones.** Nuestro `metodo_qr` solo encuentra eigenvalores
reales, así que con este método no podríamos haber encontrado las
raíces complejas del Wilkinson perturbado. Y con el Wilkinson sin
perturbar tampoco funciona: el último renglón de $C$ va de 210 a
$`2.4 \times 10^{18}`$ en valor absoluto, y el método QR más sencillo
(con Gram-Schmidt clásico, que ya vimos que pierde la ortogonalidad)
da números sin sentido, como $`-1.2 \times 10^{8}`$ y
$`1.1 \times 10^{8}`$, en lugar de $1, 2, \ldots, 20$. Los programas
profesionales (por ejemplo, `numpy.roots`) usan este mismo método de la
matriz compañera, pero con un método QR mucho más cuidadoso.

**Para pensar.**

- La matriz compañera también sirve para cualquier otro polinomio: úsala
  para $`x^5 - 3x^4 + x^3 + 5x^2 - 6x + 2`$ (problema 5.19 de [1]).
  ¿Tiene raíces múltiples? ¿Qué le pasa a `metodo_qr`?
- La recurrencia de Bonnet se puede escribir como un problema de
  eigenvalores de una matriz **tridiagonal simétrica** (después de un
  cambio de escala), cuyos eigenvalores son las raíces de $`P_n`$, sin
  necesitar aproximaciones iniciales ni coeficientes (problema 5.20 de
  [1], parte del algoritmo de Golub-Welsch).
- En lugar de deflación, se puede aplicar Newton a
  $`u(x) = f(x)/(x - a)`$ para "suprimir" una raíz $a$ ya encontrada
  (problema 5.11 de [1]). Pruébalo con nuestra ecuación de ejemplo,
  suprimiendo $a = 1$.

## Contenido
- [`motivacion.py`](motivacion.py): la ecuación de van der Waals para
  el metano, con una raíz (comparada con el gas ideal) y con tres
  raíces (debajo de la temperatura crítica); la ecuación de los
  estados pares del pozo cuadrado finito, con un cambio de signo que
  no es raíz sino un polo de $\tan\xi$; y $\sqrt{5}$ con la receta de
  Herón. Todavía sin ningún método para encontrar raíces: solo se
  tabulan las funciones y se buscan cambios de signo.

- [`fiscomp/raices.py`](../../fiscomp/raices.py): el criterio de paro
  `cambio_relativo`, la iteración de punto fijo `punto_fijo`, el
  método de bisección `biseccion`, el método de Newton `newton`, el
  de la secante `secante` y el de Ridders `ridders`.
- [`fiscomp/polinomios.py`](../../fiscomp/polinomios.py): la regla de
  Horner `horner` (valor y derivada), `coeficientes_desde_raices`, la
  división sintética `deflacion` y `raices_por_deflacion` (Newton con
  números complejos); los polinomios de Legendre con la recurrencia
  (`legendre`), sus raíces con Newton (`raices_legendre`) y sus
  coeficientes (`coeficientes_legendre`); y la matriz compañera
  (`matriz_companera`, `raices_companera`).
- [`punto_fijo.py`](punto_fijo.py): la tabla de
  $`f(x) = e^{x - \sqrt{x}} - x`$ y de su derivada; el número de
  condición de las dos raíces, comparado con lo que se mueve la raíz
  al perturbar $f$; la iteración de punto fijo con
  $`g(x) = e^{x - \sqrt{x}}`$ y con $g(x) = \ln x + \sqrt{x}$ desde
  varios $`x^{(0)}`$ (cuándo converge, a cuál punto fijo, y cuándo
  truena); y la comprobación de la teoría: el cociente de errores
  sucesivos tiende a $`|g'(x^*)|`$, y el error final contra la cota
  $`m/(1-m)\,|x^{(k)} - x^{(k-1)}|`$. Guarda en `datos/` los datos de
  las figuras.
- [`graficar_punto_fijo.gp`](graficar_punto_fijo.gp): tres figuras
  (con gnuplot, desde esta carpeta, después de correr
  `punto_fijo.py`): $f$ y $f'$; y, para cada una de las dos formas de
  punto fijo, $y = x$ contra $y = g(x)$ con la telaraña de las
  iteraciones, y $g'(x)$.
- [`biseccion.py`](biseccion.py): las dos raíces de la ecuación de
  ejemplo con bisección, iteración por iteración; el error real contra
  la cota $`(b - a)/2^{k+1}`$; qué pasa si no se revisa el caso
  $`f(x_2) = 0`$ (con el intervalo $`(0, 2)`$); y dos casos en los que no
  sirve: un intervalo sin cambio de signo y un polo. Guarda en
  `datos/` los intervalos de las primeras iteraciones.
- [`graficar_biseccion.gp`](graficar_biseccion.gp): $f(x)$ y los
  intervalos de las primeras iteraciones de bisección para la raíz
  derecha (después de correr `biseccion.py`).
- [`newton.py`](newton.py): las dos raíces de la ecuación de ejemplo
  con Newton y la convergencia cuadrática; problemas con la
  aproximación inicial ($`x^{(0)} = 0`$ y cerca del mínimo de $`f`$); un
  paso enorme cerca de un extremo ($`x^3 - x^2 - 1`$) y un ciclo
  infinito ($`\mathrm{sign}(x)\sqrt{|x|}`$); y la raíz doble de
  $`(x-2)^2(x^2-5x+1)`$: bisección no sirve, Newton converge
  linealmente, y con el factor 2 o aplicado a $f/f'$ vuelve a ser
  cuadrático, hasta el límite que impone el mal condicionamiento.
  Guarda en `datos/` las trayectorias de las figuras.
- [`graficar_newton.gp`](graficar_newton.gp): las tangentes de Newton
  para la ecuación de ejemplo, para los dos casos problemáticos y para
  la raíz doble (después de correr `newton.py`).
- [`secante.py`](secante.py): las dos raíces de la ecuación de ejemplo
  con la secante; el orden de convergencia estimado a partir de los
  errores (tiende a 1.618); una tabla que compara iteraciones y
  evaluaciones de $f$ para punto fijo, bisección, Newton y secante; y
  dos casos con problemas (una secante horizontal y la raíz doble).
  Guarda en `datos/` las rectas secantes de la figura.
- [`graficar_secante.gp`](graficar_secante.gp): las primeras rectas
  secantes para la ecuación de ejemplo (después de correr
  `secante.py`).
- [`ridders.py`](ridders.py): el primer paso de Ridders a mano ($`Q`$,
  la función $`R(x) = f(x)e^{Qx}`$ comparada con la recta, y el corte
  $`x_3`$); las dos raíces de la ecuación de ejemplo con `ridders`; la
  tabla que compara los cinco métodos; y las limitaciones de los
  métodos con intervalo (raíz doble y polo). Guarda en `datos/` los
  datos de la figura.
- [`graficar_ridders.gp`](graficar_ridders.gp): $f(x)$, $R(x)$ y la
  recta del primer paso de Ridders, con un acercamiento cerca de la
  raíz (después de correr `ridders.py`).
- [`polinomios_mal_condicionados.py`](polinomios_mal_condicionados.py):
  la raíz doble de $`x^2 - 4x + 4`$ y dos perturbaciones (raíces que
  se separan o se vuelven complejas); el polinomio de Wilkinson con
  coeficientes enteros exactos y cuáles cambian al guardarlos como
  `float`; la cota del error al evaluar con Horner contra lo que da
  Newton con deflación; y las raíces (complejas) del polinomio
  perturbado. Guarda en `datos/` las raíces para la figura.
- [`graficar_wilkinson.gp`](graficar_wilkinson.gp): las raíces del
  polinomio de Wilkinson en el plano complejo, antes y después de la
  perturbación (después de correr `polinomios_mal_condicionados.py`).
- [`raices_polinomios.py`](raices_polinomios.py): las raíces de
  $`P_9(x)`$ con Newton, con sus cotas y aproximaciones iniciales; la
  comparación entre evaluar $`P_n`$ con la recurrencia o con los
  coeficientes, para $n$ hasta 50; y la matriz compañera de $`P_9`$:
  el eigenvector $`(1, x^*, \ldots, (x^*)^8)`$, el método QR sin
  desplazamiento (falla) y con desplazamiento (funciona), y el
  polinomio de Wilkinson (no funciona). Guarda en `datos/` los datos
  de la figura.
- [`graficar_legendre.gp`](graficar_legendre.gp): $`P_9(x)`$ y sus
  raíces (después de correr `raices_polinomios.py`).

Se corren desde la raíz del repositorio (con el `.venv` activado), por
ejemplo `python3 unidades/11_ceros_y_minimos/motivacion.py`.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
