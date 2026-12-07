# Unidad 13 — Ecuaciones diferenciales: problemas de valor inicial

## Temas
- **Física computacional:** ecuaciones diferenciales ordinarias;
  ejemplos de física (la estructura de una estrella con correcciones
  relativistas, un proyectil con fricción del aire, la ecuación de
  Schrödinger); los problemas a resolver: de valor inicial, de valores
  en la frontera y de eigenvalores; el método de Euler hacia adelante;
  el error local y el error global; la estabilidad y la ecuación de
  prueba; el método de Euler hacia atrás; métodos explícitos e
  implícitos; los métodos de Runge–Kutta de segundo orden (punto medio
  y trapecio explícitos) y su conexión con la cuadratura; el método de
  Runge–Kutta de cuarto orden (RK4); la rigidez; el paso adaptativo
  (global y local); los sistemas de ecuaciones diferenciales y las
  ecuaciones de orden superior; la estabilidad y la rigidez en
  sistemas.
- **Programación:** funciones que reciben funciones (un solo
  "integrador" para todos los métodos de un paso); el mismo código
  para un número y para un vector gracias a los operadores de
  `VectorND` (unidad 07).
- La mayor parte de este material se ha tomado de las secciones 8.1 y
  8.2 de [1]. Los problemas de valores en la frontera, los de
  eigenvalores y las ecuaciones diferenciales parciales (secciones 8.3
  a 8.5 de [1]) quedan para la siguiente unidad.

## Notación

Igual que en las unidades anteriores, los índices van de $0$ a $n-1$,
como en Python. En esta unidad:

- $x$ es la **variable independiente** y $y$ la **variable
  dependiente**, la función que buscamos. $x$ no tiene que ser una
  posición: muchas veces es el tiempo.
- $`y' = dy/dx`$.
- $`y(x_j)`$ es la solución **exacta** en el punto $`x_j`$ de la malla
  y $`y_j`$ es la **aproximación** que da un método. La meta de todo
  lo que sigue es que $`y_j`$ se parezca a $`y(x_j)`$.
- $h$ es el tamaño del paso, la distancia entre dos puntos de la
  malla.
- El error es, igual que en la unidad 12, "exacto menos aproximado".

## Motivación: ejemplos de física

Las ecuaciones diferenciales son el corazón de la física: la segunda
ley de Newton, las ecuaciones de Maxwell, la ecuación de Schrödinger.
Junto con el álgebra lineal, son la parte más grande del análisis
numérico. Casi ninguna se puede resolver con lápiz y papel, así que
hay que aproximar su solución. Tres ejemplos:

### La estructura de una estrella

Dada una ecuación de estado $`P(\rho)`$, que relaciona la presión $P$
con la densidad de masa $`\rho`$ de un fluido, queremos saber cómo se
distribuye la materia desde el centro de una estrella hasta su
superficie. En relatividad general, para una estrella esférica y
estática, el equilibrio hidrostático da la ecuación de
Tolman–Oppenheimer–Volkoff (TOV):

```math
\frac{dP}{dr} = -\frac{G m(r) \rho(r)}{r^2}
\left[1 + \frac{P(r)}{\rho(r) c^2}\right]
\left[1 + \frac{4\pi r^3 P(r)}{m(r) c^2}\right]
\left[1 - \frac{2 G m(r)}{c^2 r}\right]^{-1},
```

donde $c$ es la velocidad de la luz, $G$ la constante de la gravitación
y $`m(r)`$ la masa dentro de una esfera de radio $r$, que cumple

```math
\frac{dm}{dr} = 4\pi r^2 \rho(r).
```

(El límite newtoniano es $`c^2 \to \infty`$: los tres corchetes valen
1.) $P$, $`\rho`$ y $m$ dependen solo de $r$, así que son dos
**ecuaciones diferenciales ordinarias**. Como la ecuación de estado
da $P$ en términos de $`\rho`$, son dos ecuaciones para $`\rho(r)`$ y
$`m(r)`$, y no se pueden resolver por separado: las dos tienen a $m$ y
a $`\rho`$. Se dice que son **ecuaciones simultáneas** (o acopladas).

Se empieza en el centro, con $`\rho(0) = \rho_c`$ y $`m(0) = 0`$, y se
integra hacia afuera. La estrella termina donde la presión se anula,
$`P(R) = 0`$: ahí se leen su radio $R$ y su masa $`M = m(R)`$. Es un
**problema de valor inicial**, aunque no haya tiempo de por medio:
"inicial" quiere decir que conocemos todos los valores en el punto de
partida.

### Un proyectil con fricción del aire

Un proyectil de masa $m$ en dos dimensiones obedece la segunda ley de
Newton. A velocidades grandes, la fricción del aire es opuesta a la
velocidad y proporcional a su cuadrado,
$`\mathbf{F}_d = -k m v^2 \, \mathbf{v}/|\mathbf{v}|`$, con $k$ una
constante. Con la gravedad, la segunda ley queda

```math
\frac{d^2 x}{dt^2} = -k \frac{dx}{dt}\sqrt{\left(\frac{dx}{dt}\right)^2 + \left(\frac{dy}{dt}\right)^2},
\qquad
\frac{d^2 y}{dt^2} = -g - k \frac{dy}{dt}\sqrt{\left(\frac{dx}{dt}\right)^2 + \left(\frac{dy}{dt}\right)^2}.
```

Son dos ecuaciones de **segundo orden** acopladas: las dos tienen a
$`dx/dt`$ y a $`dy/dt`$. Para resolverlas hacen falta cuatro números:
las posiciones iniciales $`x(0)`$, $`y(0)`$ y las velocidades
iniciales $`v_x(0)`$, $`v_y(0)`$. Otra vez es un problema de valor
inicial.

Pero ¿qué pasa si en vez de $`v_y(0)`$ conocemos el tiempo $`\tau`$
que tarda en caer, es decir, $`y(\tau) = 0`$? Siguen siendo cuatro
números, pero uno de ellos está al final. Ya no es un problema de
valor inicial sino un **problema de valores en la frontera**: hay que
usar el dato del final para encontrar el $`v_y(0)`$ que falta.

### La ecuación de Schrödinger

Una partícula sin espín de masa $m$ en una dimensión se describe con
su función de onda $`\Psi(x, t)`$, que cumple la ecuación de
Schrödinger dependiente del tiempo:

```math
i\hbar \frac{\partial \Psi(x, t)}{\partial t} = \left[-\frac{\hbar^2}{2m}\frac{\partial^2}{\partial x^2} + V(x, t)\right]\Psi(x, t).
```

Es una **ecuación diferencial parcial** (con derivadas respecto a $x$
y a $t$) y es dinámica: dice cómo cambia $`\Psi`$ con el tiempo, así
que es un problema de valor inicial. Si el potencial no depende del
tiempo, $`\Psi(x, t) = \psi(x) e^{-iEt/\hbar}`$, con $`\psi`$
solución de la ecuación independiente del tiempo:

```math
\left[-\frac{\hbar^2}{2m}\frac{d^2}{dx^2} + V(x)\right]\psi(x) = E\,\psi(x).
```

Esta ya es una ecuación ordinaria, pero no es un problema de valor
inicial: tiene soluciones aceptables solo para ciertos valores de la
energía $E$. Es un **problema de eigenvalores**, como el de los espines
de la unidad 10, pero sin matrices (todavía).

## Los problemas a resolver

En casi toda esta unidad vamos a resolver el problema de valor inicial
para **una ecuación de primer orden**:

```math
y'(x) = f(x, y(x)), \qquad y(a) = c.
```

Aquí $`f(x, y)`$ es una función **conocida** (en general no lineal),
por ejemplo $`f(x, y) = 3x^5 - y^3`$; lo que buscamos es $y$. Conocemos
el valor de $y$ en $x = a$ y queremos llegar hasta $x = b$. (Si $f$
depende de $x$ solo a través de $y$, es decir, $`f(y)`$, se dice que la
ecuación es **autónoma**.)

¿Por qué primer orden, si la física está llena de ecuaciones de
segundo orden? Porque, como veremos al final, una ecuación de orden
$`\nu`$ se puede escribir como $`\nu`$ ecuaciones de primer orden, y
todo lo que aprendamos para una ecuación funciona igual para muchas.

Si integramos los dos lados de la ecuación desde $a$,

```math
y(x) = c + \int_a^x f(z, y(z))\,dz.
```

Si $f$ no dependiera de $y$, esto sería exactamente una integral como
las de la unidad 12. Por eso van a reaparecer el rectángulo, el punto
medio, el trapecio y Simpson. Pero hay dos diferencias: queremos toda
la función $`y(x)`$, no solo un número, y $f$ casi siempre depende de
$y$, que es lo que no conocemos.

Para comparar, los otros problemas de esta unidad y la siguiente son:

- **De valor inicial de segundo orden:** $`y'' = f(x, y, y')`$, con
  $`y(a) = c`$ y $`y'(a) = d`$. Los dos datos están en el mismo punto.
- **De valores en la frontera:** $`y'' = f(x, y, y')`$, con
  $`y(a) = c`$ y $`y(b) = d`$. Los datos están en dos puntos distintos
  y no conocemos $`y'(a)`$. Puede no tener solución o tener infinitas.
- **De eigenvalores:** $`y'' = f(x, y, y'; s)`$, con $`y(a) = c`$ y
  $`y(b) = d`$, donde $f$ depende de un parámetro $s$. Solo hay
  soluciones distintas de cero para algunos valores de $s$, que también
  hay que encontrar.
- **Ecuaciones diferenciales parciales:** la función depende de más de
  una variable, como $`\phi(x, y)`$ en la ecuación de Poisson
  $`\partial^2\phi/\partial x^2 + \partial^2\phi/\partial y^2 = f(x, y)`$.
  ¡Cuidado! Ahí $y$ es una variable independiente, no la función que
  buscamos.

### La malla

Igual que con Newton–Cotes (unidad 12), usamos $n$ puntos igualmente
espaciados de $a$ a $b$:

```math
x_j = a + j h, \qquad j = 0, 1, \ldots, n - 1, \qquad h = \frac{b - a}{n - 1}.
```

Se pueden usar pasos de distinto tamaño en distintas regiones (lo
haremos en la sección de paso adaptativo), pero casi siempre usaremos
$h$ fijo. Cada método da una regla para calcular $`y_{j+1}`$ a partir
de lo que ya se conoce: una **recurrencia** (también llamada
**ecuación en diferencias**).

## Método de Euler

### Euler hacia adelante

Empezamos con la fórmula de diferencias hacia adelante de la unidad
08, escrita con la notación de ahora:

```math
y'(x_j) = \frac{y(x_{j+1}) - y(x_j)}{h} - \frac{h}{2} y''(\xi_j),
```

con $`\xi_j`$ algún punto entre $`x_j`$ y $`x_{j+1}`$. Como $`y(x_j)`$
es la solución exacta, cumple la ecuación diferencial:
$`y'(x_j) = f(x_j, y(x_j))`$. Sustituyendo y despejando,

```math
y(x_{j+1}) = y(x_j) + h f(x_j, y(x_j)) + \frac{h^2}{2} y''(\xi_j).
```

Hasta aquí no hemos aproximado nada. Ahora sí: si $h$ es pequeño, el
último término es pequeño y lo tiramos. Eso da el **método de Euler
hacia adelante**:

```math
y_{j+1} = y_j + h f(x_j, y_j), \qquad j = 0, 1, \ldots, n - 2, \qquad y_0 = c.
```

Su interpretación geométrica es sencilla: $`f(x_j, y_j)`$ es (una
aproximación a) la pendiente de la tangente a la solución en $`x_j`$,
así que avanzamos un paso $h$ sobre la recta tangente. Fíjate en que
usamos $`f(x_j, y_j)`$ y no la pendiente verdadera $`f(x_j, y(x_j))`$:
no nos queda de otra, porque en el paso $j$ solo conocemos $`y_j`$, que
ya trae los errores de los pasos anteriores.

### Error local y error global

El **error local de truncamiento** es el error de un solo paso
suponiendo que empezamos en la solución exacta:

```math
t_j = y(x_{j+1}) - y(x_j) - h f(x_j, y(x_j)) = \frac{h^2}{2} y''(\xi_j).
```

Es decir, el error local de Euler es $`O(h^2)`$, igual que el de un
panel de la regla del rectángulo en la unidad 12. (Algunos libros
dividen el error local entre $h$; aquí seguimos la convención de la
unidad 12, donde el error local es un orden más alto que el global.)

Pero aquí la analogía con la regla compuesta falla: los pasos no son
independientes. En el paso $j$ no partimos de $`y(x_j)`$ sino de
$`y_j`$, que ya tiene un error, y ese error se arrastra. Lo que nos
interesa es el **error global** en $x = b$:

```math
E = y(b) - y_{n-1}.
```

Para estimarlo, definimos el error en cada punto,
$`e_j = y(x_j) - y_j`$ (con $`e_{n-1} = E`$). Restando la fórmula de
Euler a la expresión exacta de $`y(x_{j+1})`$:

```math
e_{j+1} = e_j + h\left[f(x_j, y(x_j)) - f(x_j, y_j)\right] + t_j.
```

Tomamos valor absoluto y usamos la desigualdad del triángulo. Para el
corchete suponemos que $f$ es **continua de Lipschitz**: existe una
constante $L$ tal que $`|f(x, y) - f(x, \tilde{y})| \le L|y - \tilde{y}|`$
(basta, por ejemplo, con que $`\partial f/\partial y`$ esté acotada
por $L$). Si además $`|y''| \le M`$, entonces

```math
|e_{j+1}| \le (1 + Lh)|e_j| + \frac{M h^2}{2}.
```

Como $`e_0 = 0`$, aplicando esto paso por paso:

```math
|e_1| \le \frac{Mh^2}{2}, \qquad
|e_2| \le \left[1 + (1 + Lh)\right]\frac{Mh^2}{2}, \qquad
|e_3| \le \left[1 + (1 + Lh) + (1 + Lh)^2\right]\frac{Mh^2}{2}, \qquad \ldots
```

Al final queda una serie geométrica:

```math
|E| \le \frac{(1 + Lh)^{n-1} - 1}{Lh}\,\frac{Mh^2}{2}.
```

Por último, como $`e^z \ge 1 + z`$ (de la serie de Taylor de $`e^z`$),
$`(1 + Lh)^{n-1} \le e^{(n-1)Lh} = e^{L(b-a)}`$, y entonces

```math
|E| \le h\,\frac{M}{2L}\left(e^{L(b-a)} - 1\right).
```

Aunque haya que leer la deducción dos veces, la conclusión es clara:
el error global de Euler es $`O(h)`$, un orden menos que el local
(perdemos un orden porque sumamos $`n - 1 \sim 1/h`$ errores locales,
como en la unidad 12). Como el error tiende a cero cuando $`h \to 0`$
(sin contar el redondeo), se dice que el método es **convergente**.

En `euler.py` (partes 1 y 2) se comprueban las dos cosas con
$`y' = y`$, $`y(0) = 1`$, cuya solución es $`e^x`$. El error local de
un paso desde $x = 0$ es $`e^h - 1 - h`$, y $`t/h^2`$ tiende a $1/2$.
Para el error global en $x = 1$, con $L = 1$ y $M = e$, la cota es
$`|E| \le 2.335\,h`$:

| $n$ | $h$ | $E$ | $E/h$ | cota |
|---:|---:|---:|---:|---:|
| 11 | 0.1 | 0.1245 | 1.245 | 0.234 |
| 41 | 0.025 | 0.0332 | 1.329 | 0.058 |
| 161 | 0.00625 | 0.00845 | 1.351 | 0.0146 |
| 641 | 0.00156 | 0.00212 | 1.357 | 0.0036 |

$E/h$ tiende a $e/2 = 1.359$: el error es $`O(h)`$, y la cota se
cumple, aunque es pesimista por un factor de $`e - 1 \approx 1.7`$. Con
otras ecuaciones la cota es mucho peor: para $`y' = -20y`$ en $[0, 1]$
el factor $`e^{L(b-a)} = e^{20}`$ la vuelve inútil en la práctica,
aunque siga siendo cierta.

### Estabilidad: la ecuación de prueba

Hasta ahora vimos qué pasa cuando $`h \to 0`$. Ahora veamos qué pasa con
un $h$ fijo, y vamos a encontrar problemas serios. Usamos la
**ecuación de prueba**:

```math
y'(x) = \mu\, y(x), \qquad y(0) = 1,
```

con $`\mu`$ una constante real. La solución exacta es $`y = e^{\mu x}`$.
Es la ecuación más sencilla posible, pero su comportamiento es
representativo del de ecuaciones más generales (cerca de una
solución, cualquier ecuación se parece a esta, con
$`\mu = \partial f/\partial y`$; es el problema 8.2 de [1]).

Con Euler hacia adelante, $`y_{j+1} = y_j + h\mu y_j`$, es decir,

```math
y_{j+1} = (1 + \mu h)\,y_j \qquad \Longrightarrow \qquad y_{n-1} = (1 + \mu h)^{n-1}.
```

Cada paso multiplica por el mismo **factor** $`1 + \mu h`$. Si
$`\mu > 0`$, la solución exacta crece y la aproximación también: no hay
problema. El caso interesante es $`\mu < 0`$: la solución exacta decae,
pero $`(1 + \mu h)^{n-1}`$ decae solo si $`|1 + \mu h| < 1`$. Como
$`\mu h < 0`$, esto pide $`\mu h > -2`$, es decir, la **condición de
estabilidad**

```math
h < \frac{2}{|\mu|}.
```

Si no se cumple, Euler hacia adelante es **inestable**: la
aproximación crece sin límite aunque la solución exacta se vaya a cero.

En `euler.py` (partes 3 y 5) se aplica a $`y' = -20y`$ en $[0, 1]$,
donde el umbral es $h < 0.1$:

- Con $n = 12$ ($h = 0.091$), el factor es $-0.818$: la aproximación
  decae, pero **cambia de signo en cada paso**, mientras que la
  solución exacta es siempre positiva. Para que no oscile hace falta
  además $`1 + \mu h > 0`$, es decir, $`h < 1/|\mu| = 0.05`$.
- Con $n = 11$ ($h = 0.1$ exactamente), el factor es $-1$ y la
  aproximación es $`y_j = (-1)^j`$: ni crece ni decae.
- Con $n = 10$ ($h = 0.111$), el factor es $-1.222$ y la aproximación
  oscila y crece: en $x = 1$ vale $-6.09$, contra
  $`e^{-20} = 2\times 10^{-9}`$. Con $n = 8$ ya vale $-76$.

Es decir, al pasar de $n = 12$ a $n = 10$ el comportamiento cambia por
completo, mucho más de lo que diría un error $`O(h)`$. La lección: el
error global es $`O(h)`$ **solo si el método es estable**; la
exactitud y la estabilidad son dos requisitos distintos.
`graficar_euler.gp` dibuja los dos casos (la figura 8.2 de [1]).

### Euler hacia atrás

Si en vez de diferencias hacia adelante usamos diferencias hacia atrás
(unidad 08) alrededor de $`x_{j+1}`$,

```math
y'(x_{j+1}) = \frac{y(x_{j+1}) - y(x_j)}{h} + \frac{h}{2} y''(\xi_j),
```

y sustituimos $`y'(x_{j+1}) = f(x_{j+1}, y(x_{j+1}))`$, al tirar el
término de orden $`h^2`$ obtenemos el **método de Euler hacia atrás**:

```math
y_{j+1} = y_j + h f(x_{j+1}, y_{j+1}), \qquad j = 0, 1, \ldots, n - 2, \qquad y_0 = c.
```

Su error local es casi igual al de Euler hacia adelante, con el signo
contrario. Pero la fórmula parece inofensiva y no lo es: $`y_{j+1}`$
aparece **en los dos lados**. En Euler hacia adelante, el lado derecho
solo tiene cosas que ya conocemos; un método así se llama
**explícito**. En Euler hacia atrás, como $f$ en general no es lineal,
en cada paso hay que resolver la ecuación

```math
z = y_j + h f(x_{j+1}, z)
```

para $`z = y_{j+1}`$: un problema de búsqueda de raíces como los de la
unidad 11. Un método así se llama **implícito**. Cada paso cuesta
mucho más, así que la pregunta es por qué alguien lo usaría.

### Estabilidad de Euler hacia atrás

Con la ecuación de prueba, $`y_{j+1} = y_j + h\mu y_{j+1}`$, que en este
caso sí se puede despejar:

```math
y_{j+1} = \frac{1}{1 - \mu h}\, y_j.
```

Si $`\mu < 0`$, el denominador es mayor que 1 para **cualquier**
$h > 0$, así que $`|y_{j+1}| < |y_j|`$ siempre: la aproximación decae,
como la solución exacta, y además nunca cambia de signo. Se dice que
Euler hacia atrás es **incondicionalmente estable**. Esta es una
propiedad general: los métodos implícitos suelen ser más estables.
En la práctica se combinan: los explícitos son más rápidos y, cuando
se meten en problemas, los implícitos los rescatan.

En `euler.py` (partes 4 y 5) se ve con la misma ecuación: con $n = 12$
el factor es $0.355$ y con $n = 10$ es $0.310$; las dos aproximaciones
decaen sin oscilar. No son muy exactas (en $x = 0.09$ dan $0.35$ contra
$0.16$ exacto: el error sigue siendo $`O(h)`$), pero tienen el
comportamiento correcto.

### Implementación

Los métodos viven en [`fiscomp/edos.py`](../../fiscomp/edos.py). La
idea central es que todos los métodos de esta unidad son **de un
paso**: dan $`y_{j+1}`$ a partir de $`x_j`$, $`y_j`$ y $h$. Así que cada
método es una función `paso(f, x, y, h)`, y una sola función,
`resolver_edo(paso, f, a, b, n, y0)`, hace el ciclo:

```python
xs = malla(a, b, n)
h = (b - a) / (n - 1)
ys = [y0]
for j in range(n - 1):
    ys.append(paso(f, xs[j], ys[j], h))
return xs, ys
```

Por ejemplo, `paso_euler` es una línea, `return y + h * f(x, y)`, y
`euler(f, a, b, n, y0)` es `resolver_edo(paso_euler, f, a, b, n, y0)`.
Todos los métodos regresan `(xs, ys)`: las listas de los $`x_j`$ y de
los $`y_j`$. (El ciclo da exactamente $n - 1$ pasos; el de [1] da uno de
más, que calcula un valor después de $b$ que no se usa.)

Para Euler hacia atrás, `paso_euler_implicito` resuelve
$`g(z) = z - y_j - h f(x_{j+1}, z) = 0`$ con el método de la secante de
`fiscomp/raices.py` (unidad 11), empezando con $`z = y_j`$ y con el
paso de Euler hacia adelante, que ya están cerca de la raíz. Si $f$ es
lineal en $y$, como en la ecuación de prueba, $g$ es una recta y la
secante da la raíz exacta en la primera iteración. En [1] no hay
código para este método: es el problema 8.4.

## Métodos de Runge–Kutta de segundo orden

Euler sale de cortar una serie de Taylor muy pronto. Para mejorarlo
podríamos quedarnos con más términos, pero esos términos tienen
derivadas de orden más alto de $f$, que suelen ser difíciles o caras
de calcular. Los métodos de **Runge–Kutta** toman otro camino: evalúan
$f$ (no sus derivadas) en varios puntos dentro del paso y combinan los
resultados de modo que la serie de Taylor del método coincida con la
de la solución exacta hasta cierto orden.

### Derivación

Primero, la serie de Taylor de la solución exacta alrededor de
$`x_j`$, usando que $`y' = f`$:

```math
y(x_{j+1}) = y(x_j) + h f + \frac{h^2}{2} f' + \frac{h^3}{6} f'' + O(h^4),
```

donde $f$ y sus derivadas se evalúan en $`(x_j, y(x_j))`$. Al derivar
$f$ hay que tomar en cuenta que depende de $x$ directamente y también a
través de $y$ (regla de la cadena):

```math
f' = \frac{\partial f}{\partial x} + \frac{\partial f}{\partial y}\frac{dy}{dx} = \frac{\partial f}{\partial x} + f\frac{\partial f}{\partial y}.
```

Entonces

```math
y(x_{j+1}) = y(x_j) + h f + \frac{h^2}{2}\left(\frac{\partial f}{\partial x} + f\frac{\partial f}{\partial y}\right) + O(h^3).
```

(El término de $`h^3`$, con $`f''`$, tiene seis combinaciones de
derivadas parciales; está completo en la ec. 8.44 de [1].)

Ahora, la propuesta de Runge–Kutta de segundo orden:

```math
y_{j+1} = y_j + c_0 h f(x_j, y_j) + c_1 h f\big(x_j + c_2 h,\; y_j + c_2 h f(x_j, y_j)\big),
```

con tres constantes $`c_0`$, $`c_1`$, $`c_2`$ por determinar. Parece
que tiene tres evaluaciones de $f$, pero $`f(x_j, y_j)`$ aparece dos
veces y se calcula una sola: son dos evaluaciones por paso. Y es
**explícito**: si conocemos $`x_j`$ y $`y_j`$, todo el lado derecho se
puede calcular.

Desarrollamos el último término con la serie de Taylor en dos
variables, alrededor de $`(x_j, y_j)`$:

```math
f\big(x_j + c_2 h,\; y_j + c_2 h f\big) = f + c_2 h \frac{\partial f}{\partial x} + c_2 h f \frac{\partial f}{\partial y} + O(h^2).
```

Sustituyendo en la propuesta y juntando por potencias de $h$:

```math
y_{j+1} = y_j + (c_0 + c_1) h f + c_1 c_2 h^2 \left(\frac{\partial f}{\partial x} + f\frac{\partial f}{\partial y}\right) + O(h^3).
```

Comparando con la serie de la solución exacta, los términos de $h$ y
de $`h^2`$ coinciden si

```math
c_0 + c_1 = 1, \qquad c_1 c_2 = \frac{1}{2}.
```

El término de $`h^3`$ ya no se puede igualar: el de la solución
exacta tiene más combinaciones de derivadas que el de la propuesta.
Así que el error local es $`O(h^3)`$ y el global $`O(h^2)`$: por eso se
llaman métodos de **segundo orden**. Son un orden mejor que Euler, a
cambio de dos evaluaciones de $f$ por paso en vez de una.

### Punto medio y trapecio explícitos

Son dos ecuaciones con tres incógnitas, así que hay muchas soluciones.
Dos son las más usadas.

Con $`c_0 = 0`$, $`c_1 = 1`$, $`c_2 = 1/2`$ queda el **método del punto
medio explícito** (también llamado de Euler modificado):

```math
k_0 = h f(x_j, y_j), \qquad
y_{j+1} = y_j + h f\left(x_j + \frac{h}{2},\; y_j + \frac{k_0}{2}\right).
```

Primero damos medio paso de Euler para estimar $y$ en el punto medio
del intervalo; ahí evaluamos la pendiente, y con esa pendiente damos
el paso completo desde $`(x_j, y_j)`$.

Con $`c_0 = c_1 = 1/2`$, $`c_2 = 1`$ queda el **método del trapecio
explícito** (también llamado de Heun):

```math
k_0 = h f(x_j, y_j), \qquad
y_{j+1} = y_j + \frac{h}{2}\left[f(x_j, y_j) + f(x_{j+1}, y_j + k_0)\right].
```

Promedia la pendiente al principio del paso con la pendiente al final,
estimada con un paso de Euler. En `fiscomp/edos.py` son
`punto_medio_explicito` y `trapecio_explicito` (en [1] no hay código:
es el problema 8.3).

### La conexión con la cuadratura

Integrando la ecuación diferencial sobre un paso,

```math
y(x_{j+1}) - y(x_j) = \int_{x_j}^{x_{j+1}} f(x, y(x))\,dx,
```

y cada regla de la unidad 12 para esta integral da un método:

- La regla del rectángulo con el extremo izquierdo da
  $`y_{j+1} = y_j + h f(x_j, y_j)`$: **Euler hacia adelante**.
- La del rectángulo con el extremo derecho da
  $`y_{j+1} = y_j + h f(x_{j+1}, y_{j+1})`$: **Euler hacia atrás**.
- La del punto medio necesita $`y(x_j + h/2)`$, que no está en la malla
  (y nunca lo conoceremos). Si lo aproximamos con el promedio
  $`(y_j + y_{j+1})/2`$, queda el **método del punto medio implícito**.
  Si además aproximamos el $`y_{j+1}`$ del lado derecho con un paso de
  Euler, recuperamos el punto medio explícito, y ahora se ve por qué
  se llama así.
- La del trapecio da el **método del trapecio implícito**,
  $`y_{j+1} = y_j + \frac{h}{2}\left[f(x_j, y_j) + f(x_{j+1}, y_{j+1})\right]`$.
  Si aproximamos el $`y_{j+1}`$ del lado derecho con un paso de Euler,
  recuperamos el trapecio explícito.

Así tenemos seis métodos: Euler, punto medio y trapecio, cada uno
explícito e implícito.

## Runge–Kutta de cuarto orden

### La receta

Con más evaluaciones de $f$ por paso se pueden igualar más términos de
la serie de Taylor, pero las cuentas se vuelven muy pesadas (es el
problema 8.6 de [1]). El resultado más famoso es el método de
**Runge–Kutta de cuarto orden**, o **RK4**:

```math
\begin{aligned}
k_0 &= h f(x_j, y_j), \\
k_1 &= h f\left(x_j + \frac{h}{2},\; y_j + \frac{k_0}{2}\right), \\
k_2 &= h f\left(x_j + \frac{h}{2},\; y_j + \frac{k_1}{2}\right), \\
k_3 &= h f\left(x_j + h,\; y_j + k_2\right), \\
y_{j+1} &= y_j + \frac{1}{6}\left(k_0 + 2k_1 + 2k_2 + k_3\right).
\end{aligned}
```

Necesita cuatro evaluaciones de $f$ por paso, es explícito y no usa
derivadas. Su error local es $`O(h^5)`$, dos órdenes mejor que todo lo
anterior, así que su error global es $`O(h^4)`$. Los $`k_i`$ son
aproximaciones a la pendiente (por $h$) al principio, en medio (dos
veces) y al final del paso. Hay muchos otros métodos (Runge–Kutta de
orden más alto, métodos de varios pasos, extrapolación de Richardson),
pero para casi todo RK4 es una herramienta eficiente y confiable.

En vez de la deducción completa, veamos los dos casos extremos: $f$ que
no depende de $y$ y $f$ que no depende de $x$.

### Primer caso: cuadratura

Si $f$ depende solo de $x$, el paso es exactamente una integral,
$`y(x_{j+1}) - y(x_j) = \int_{x_j}^{x_{j+1}} f(x)\,dx`$. Con la regla
de Simpson sobre los dos medios paneles del paso,

```math
y_{j+1} = y_j + \frac{h}{6}\left[f(x_j) + 4 f\left(x_j + \frac{h}{2}\right) + f(x_{j+1})\right].
```

Y en RK4, si $f$ no depende de $y$, $`k_1 = k_2 = h f(x_j + h/2)`$, así
que $`(k_0 + 2k_1 + 2k_2 + k_3)/6`$ es justo lo de arriba: **RK4 es la
regla de Simpson**. Como el error de un panel de Simpson es $`O(h^5)`$,
el error local de RK4 también lo es.

En `runge_kutta.py` (parte 4) se comprueba con
$`y' = 1/\sqrt{x^2 + 1}`$, $y(0) = 0$, cuya solución en $x = 1$ es el
potencial de la varilla de la unidad 12, $`\ln(1 + \sqrt{2})`$. RK4 con
$n$ puntos evalúa $f$ en los extremos y en los puntos medios de $n - 1$
paneles, así que debe dar lo mismo que `simpson` con $2n - 1$ puntos.
La diferencia es de $`10^{-16}`$ o cero: son la misma suma, hecha en
otro orden.

### Segundo caso: la ecuación de prueba

Si $f$ no depende de $x$, tomamos la ecuación de prueba,
$`f(y) = \mu y`$. Llamando $`z = \mu h`$, cada $`k_i`$ se calcula a mano:

```math
\begin{aligned}
k_0 &= z\, y_j, \\
k_1 &= \left(z + \frac{z^2}{2}\right) y_j, \\
k_2 &= \left(z + \frac{z^2}{2} + \frac{z^3}{4}\right) y_j, \\
k_3 &= \left(z + z^2 + \frac{z^3}{2} + \frac{z^4}{4}\right) y_j, \\
y_{j+1} &= \left(1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}\right) y_j.
\end{aligned}
```

La solución exacta cumple $`y(x_{j+1})/y(x_j) = e^{\mu h} = e^z`$, y la
serie de $`e^z`$ es $`1 + z + z^2/2 + z^3/6 + z^4/24 + z^5/120 + \cdots`$.
El factor de RK4 coincide con ella hasta $`z^4`$ y le falta
$`z^5/120`$: el error local es $`O(h^5)`$. En `runge_kutta.py`
(parte 5): con $z = 0.1$, $`e^z`$ menos el factor de RK4 es
$`8.47\times 10^{-8}`$, y $`z^5/120 = 8.33\times 10^{-8}`$.

### Implementación: una ecuación de Riccati

Para ver que la no linealidad no es un problema para estos métodos,
resolvemos la **ecuación de Riccati**

```math
y'(x) = -\frac{30}{1 - x^2} + \frac{2x}{1 - x^2}\,y(x) - y^2(x), \qquad y(0.05) = 19.53,
```

de $a = 0.05$ a $b = 0.49$. La no linealidad viene de $`y^2`$, no de
la dependencia en $x$. Esta ecuación tiene truco (lo veremos en la
sección de sistemas): su solución exacta es

```math
y(x) = \frac{P_5'(x)}{P_5(x)},
```

con $`P_5`$ el polinomio de Legendre de grado 5 de la unidad 11
(`legendre(5, x)` en `fiscomp/polinomios.py`). En [1] el valor inicial
se "saca de la manga", pero en realidad es
$`P_5'(0.05)/P_5(0.05) = 19.52996\ldots`$ redondeado. $`P_5`$ se anula en $x = 0$ y en
$`x \approx \pm 0.538`$, así que $y$ se va a infinito cerca de los dos
extremos del intervalo: ahí la solución cambia rápido y es donde los
métodos sufren.

En `fiscomp/edos.py`, `rk4` es `resolver_edo(paso_rk4, ...)` y
`paso_rk4` copia la receta línea por línea. En `runge_kutta.py`
(parte 1) se resuelve la ecuación con los cuatro métodos y solo
$n = 12$ puntos (la figura 8.4 de [1], con `graficar_riccati.gp`):

| $`x_j`$ | exacta | Euler | punto medio | trapecio | RK4 |
|---:|---:|---:|---:|---:|---:|
| 0.050 | 19.530 | 19.530 | 19.530 | 19.530 | 19.530 |
| 0.090 | 10.251 | 3.148 | 13.245 | 10.548 | 10.168 |
| 0.170 | 4.151 | 0.263 | 5.827 | 4.340 | 4.119 |
| 0.290 | $-0.156$ | $-3.819$ | 0.910 | $-0.061$ | $-0.178$ |
| 0.410 | $-5.546$ | $-13.378$ | $-3.659$ | $-5.358$ | $-5.589$ |
| 0.490 | $-19.305$ | $-45.292$ | $-10.633$ | $-16.800$ | $-19.503$ |

RK4 sigue a la solución exacta muy bien aun con una malla tan gruesa.
Euler se separa desde el primer paso: en $x = 0.05$ la solución baja
muy rápido y luego se curva, y la tangente en el punto izquierdo no
sabe nada de esa curvatura. Los dos de segundo orden quedan en medio.

### Resultados

En `runge_kutta.py` (parte 2) se mide el error en $x = 0.49$ (ahora con
el valor inicial exacto) duplicando el número de paneles,
$`n \to 2n - 1`$, y se estima el orden como
$`p = \log_2(E_\text{viejo}/E_\text{nuevo})`$, como en la unidad 12.
`graficar_convergencia.gp` lo dibuja en escala log-log:

| $n$ | Euler | punto medio | trapecio | RK4 |
|---:|---:|---:|---:|---:|
| 12 | 26.0 | $-8.67$ | $-2.51$ | 0.198 |
| 45 | $-0.174$ | $-0.755$ | $-0.370$ | $`-3.9\times 10^{-4}`$ |
| 177 | $-0.160$ | $-0.0491$ | $-0.0243$ | $`-1.7\times 10^{-6}`$ |
| 705 | $-0.0487$ | $`-3.1\times 10^{-3}`$ | $`-1.5\times 10^{-3}`$ | $`-6.7\times 10^{-9}`$ |
| 2817 | $-0.0127$ | $`-1.9\times 10^{-4}`$ | $`-9.5\times 10^{-5}`$ | $`-2.6\times 10^{-11}`$ |
| 11265 | $`-3.2\times 10^{-3}`$ | $`-1.2\times 10^{-5}`$ | $`-6.0\times 10^{-6}`$ | $`-5.7\times 10^{-14}`$ |
| $p$ final | 1.00 | 2.00 | 2.00 | 4.00 |

Cosas que observar:

- Cada método llega a su orden: 1, 2, 2 y 4. Pero hace falta llegar
  al **régimen asintótico**. Euler, con pocos puntos, ni siquiera tiene
  el signo bien definido (el error pasa por cero entre $n = 23$ y
  $n = 45$), y solo se ve $`p \approx 1`$ a partir de $`n \approx 700`$.
- RK4 llega al error de redondeo hacia $`n \approx 10^4`$, igual que
  Simpson en la unidad 12.
- Lo que importa en la práctica es cuántas veces hay que evaluar $f$
  (parte 3). Para tener $`|E| < 10^{-3}`$, el punto medio y el
  trapecio necesitan $n = 1409$ puntos, es decir, 2816 evaluaciones;
  RK4, $n = 45$ y 176 evaluaciones, 16 veces menos. Euler no llega ni
  con 22 529 puntos.

### Rigidez

RK4 es robusto. Con la ecuación de prueba $`y' = -20y`$, donde Euler
hacia adelante se volvía inestable, RK4 se comporta bien tanto con
$n = 10$ como con $n = 12$ (`rigidez.py`, parte 1; panel izquierdo de
`graficar_rigidez.gp`). Con $n = 10$ es un poco peor que Euler hacia
atrás, pero cualitativamente correcto. Uno podría concluir que la
discusión sobre estabilidad y métodos implícitos sobraba: basta un
método explícito de orden alto.

No es así. En la unidad 09 distinguimos entre la **estabilidad de un
método** y el **mal condicionamiento de un problema**. Hay problemas
bien condicionados que algunos métodos (inestables) no resuelven y
otros (estables) sí, y hay problemas mal condicionados que ningún
método resuelve bien. En medio hay problemas "un poco mal
condicionados", difíciles aun para métodos en general estables. El mal
condicionamiento de una ecuación diferencial se llama **rigidez**
(*stiffness*): una ecuación **rígida** hace inestables a muchos
métodos.

Primero, ¿qué tan estable es RK4? Con la ecuación de prueba, cada
paso multiplica por $`R(z) = 1 + z + z^2/2 + z^3/6 + z^4/24`$, con
$`z = \mu h`$. Para $`\mu < 0`$ necesitamos $`|R(z)| \le 1`$. $R(z) = 1$
da $z = 0$ o $`z^3 + 4z^2 + 12z + 24 = 0`$, cuya raíz real, con
bisección (`rigidez.py`, parte 2), es $z = -2.7853$. Así que RK4 es
estable si

```math
h < \frac{2.7853}{|\mu|},
```

un poco mejor que el $`2/|\mu|`$ de Euler hacia adelante, pero también
con límite.

Ahora un ejemplo escogido para causar problemas:

```math
y'(x) = 501 e^x - 500\, y(x), \qquad y(0) = 0,
```

cuya solución exacta es $`y(x) = e^x - e^{-500x}`$. Tiene dos escalas
muy distintas: una exponencial que crece con $x$ y una que decae con
$-500x$. Después de $`x \approx 0.01`$, la segunda ya no importa para
nada en la solución; pero el método la sigue "viendo", porque
$`\partial f/\partial y = -500`$, y la estabilidad pide
$`h < 2.7853/500 = 0.00557`$ **en todo el intervalo**. Esa es la marca
de una ecuación rígida: dos (o más) escalas muy distintas, donde la
más rápida dicta el tamaño del paso aunque ya no contribuya a la
solución.

En `rigidez.py` (partes 3 y 4; panel derecho de la figura), en
$[0, 0.15]$:

| $n$ | $h$ | $R(-500h)$ | $E$ de RK4 en $x = 0.15$ | $E$ de Euler hacia atrás |
|---:|---:|---:|---:|---:|
| 20 | 0.00789 | 4.71 | $`6.1\times 10^{12}`$ | $`-9.1\times 10^{-6}`$ |
| 26 | 0.00600 | 1.375 | $`2.9\times 10^{3}`$ | $`-6.9\times 10^{-6}`$ |
| 28 | 0.00556 | 0.989 | 0.736 | $`-6.4\times 10^{-6}`$ |
| 30 | 0.00517 | 0.739 | $`1.3\times 10^{-4}`$ | $`-6.0\times 10^{-6}`$ |
| 60 | 0.00254 | 0.303 | $`-2.3\times 10^{-7}`$ | $`-2.9\times 10^{-6}`$ |
| 240 | 0.00063 | 0.731 | $`-5.5\times 10^{-10}`$ | $`-7.3\times 10^{-7}`$ |

Euler hacia atrás, con error $`O(h)`$, da una aproximación razonable
con cualquier $n$. RK4 da basura hasta que $h$ cruza el umbral, y
después converge rapidísimo. El caso $n = 28$ merece atención: en [1]
se presenta como un caso en que RK4 ya es inestable, pero $h = 0.005556$
está **justo dentro** de la región de estabilidad, con
$R = 0.989$. El problema es que la parte $`e^{-500x}`$, que debería
multiplicarse por $`e^{-2.78} = 0.06`$ en cada paso, solo se multiplica
por $0.989$: casi no decae, y en $x = 0.15$ la aproximación vale $0.43$
contra $1.16$. Estable no quiere decir exacto. Con $`n \le 27`$ sí es
inestable y crece sin límite.

La lección: con una ecuación rígida, además de la exactitud, hay que
cuidar la estabilidad. Si la ecuación es barata de evaluar, basta
"echarle más puntos"; pero si cada evaluación de $f$ es cara (porque
$f$ misma sale de otro cálculo), conviene un método implícito. Y
muchas veces no sabemos de antemano que la ecuación es rígida. A veces
un cambio de variable quita el problema (el problema 8.9 de [1] hace
$`u = y + e^{-500x}`$).

### Paso adaptativo

¿Cuántos puntos usar? Hasta ahora probamos a mano varios $n$, con el
mismo $h$ en todo el intervalo. Sería mejor que el programa decidiera
solo cuántos puntos usar y, todavía mejor, que pusiera más puntos donde
la solución cambia rápido y menos donde no pasa nada. En [1] no hay
código para esto (es el problema 8.12); en `fiscomp/edos.py` están
`rk4_adaptativo_global` y `rk4_adaptativo_local`.

#### Ajuste global

Es la misma idea que la integración adaptativa de la unidad 12. Con
$n$ puntos y con $n' = 2n - 1$ puntos (el doble de paneles), el error
global de RK4 en $b$ es $`c\,h^4`$ en los dos casos, con $h$ y $h/2$:

```math
y(b) = y_{n-1} + c\,h^4 = y_{n'-1} + c\left(\frac{h}{2}\right)^4.
```

Eliminando $c$, el error del resultado con más puntos es

```math
E = \frac{1}{15}\left(y_{n'-1} - y_{n-1}\right),
```

con el 15 que sale de $`2^4 - 1`$, como para Simpson. Se duplica $n$
hasta que $|E|$ sea menor que una tolerancia relativa.

En `paso_adaptativo.py` (parte 1), desde $n = 12$:

| $n$ | $E$ estimado | $E$ real |
|---:|---:|---:|
| 23 | $`1.3\times 10^{-2}`$ | $`-3.1\times 10^{-3}`$ |
| 45 | $`-1.8\times 10^{-4}`$ | $`-3.9\times 10^{-4}`$ |
| 89 | $`-2.44\times 10^{-5}`$ | $`-2.71\times 10^{-5}`$ |
| 177 | $`-1.694\times 10^{-6}`$ | $`-1.724\times 10^{-6}`$ |

La estimación es buena solo cuando ya estamos en el régimen asintótico
(como pasaba con Romberg en la unidad 12): con $n = 23$ ni el signo es
correcto. Es un método desperdiciado: pone los puntos igualmente
espaciados aunque la solución tenga casi toda su estructura en los
extremos, y cada duplicación tira el cálculo anterior.

#### Ajuste local

Ahora ajustamos $h$ en cada paso. Desde $`(x_j, y_j)`$ calculamos dos
estimaciones de $`y(x_j + h)`$: $`\tilde{y}_{j+1}`$, con un paso de RK4
de tamaño $h$, y $`\tilde{\tilde{y}}_{j+1}`$, con dos pasos de tamaño
$h/2$. El error local de RK4 es $`\kappa h^5`$, así que

```math
y(x_j + h) = \tilde{y}_{j+1} + \kappa h^5 + O(h^6), \qquad
y(x_j + h) = \tilde{\tilde{y}}_{j+1} + 2\kappa\left(\frac{h}{2}\right)^5 + O(h^6),
```

donde el 2 es porque con dos medios pasos se cometen dos errores
locales (suponemos que $`\kappa`$ casi no cambia dentro del paso).
Restando,

```math
\tilde{\tilde{y}}_{j+1} - \tilde{y}_{j+1} = \frac{15}{16}\,\kappa h^5,
```

y entonces

```math
y(x_j + h) = \tilde{\tilde{y}}_{j+1} + \frac{1}{15}\left(\tilde{\tilde{y}}_{j+1} - \tilde{y}_{j+1}\right) + O(h^6).
```

Aparece otra vez el 15, pero por otra razón: aquí es un error local,
$`O(h^5)`$, y los dos valores son estimaciones de $y$ en el mismo
punto $`x_j + h`$, no en $b$.

Lo útil es que la diferencia escala como $`h^5`$. Si queremos que la
diferencia sea igual a una tolerancia absoluta $`\Delta`$, el paso
$`\bar{h}`$ que hay que usar cumple
$`|\tilde{\tilde{y}}_{j+1} - \tilde{y}_{j+1}|/\Delta = (h/\bar{h})^5`$,
es decir,

```math
\bar{h} = \alpha\, h \left(\frac{\Delta}{|\tilde{\tilde{y}}_{j+1} - \tilde{y}_{j+1}|}\right)^{1/5},
```

con un **factor de seguridad** $`\alpha < 1`$ (típicamente 0.8 o 0.9)
para quedarnos un poco cortos. El algoritmo:

- Si la diferencia es mayor que $`\Delta`$, el paso se **rechaza** y
  se repite desde $`x_j`$ con $`\bar{h}`$, que es más chico.
- Si es menor o igual, el paso se **acepta**: avanzamos a
  $`x_j + h`$ con $`\tilde{\tilde{y}}_{j+1}`$ (el mejor de los dos), y
  $`\bar{h}`$, que ahora es más grande, se usa en el siguiente paso.
  Para evitar saltos enormes, $`\bar{h}`$ nunca crece más de 5 veces.

El primer $h$ casi no importa: si es demasiado grande, se rechaza y se
achica hasta que pase. El último paso se recorta para caer
exactamente en $b$.

#### Resultados

En `paso_adaptativo.py` (partes 2 y 3; `graficar_paso_adaptativo.gp`
es la figura 8.6 de [1]):

- El ajuste global con tolerancia relativa $`2\times 10^{-5}`$ se
  detiene en $n = 45$ puntos, con error real de $`-3.9\times 10^{-4}`$
  en $b$ y 308 evaluaciones de $f$.
- El ajuste local con $`\Delta = 10^{-6}`$ usa 44 puntos, con error
  real de $`8.9\times 10^{-7}`$ en $b$. $h$ va de $0.0028$ cerca de los
  extremos, donde la solución cambia rápido, a $0.0205$ en medio: un
  factor de 7.4.

Con (casi) el mismo número de puntos, el error máximo en la malla es
$`4.3\times 10^{-4}`$ con $h$ fijo y $`8.9\times 10^{-7}`$ con $h$
local, unas 500 veces menos. Pero ojo: el ajuste local evaluó $f$ 684 veces,
porque cada paso aceptado cuesta un paso de $h$ y dos de $h/2$, y hay
pasos rechazados. La comparación justa es con el mismo número de
evaluaciones: RK4 con $h$ fijo y 684 evaluaciones ($n = 172$) tiene
error máximo de $`1.9\times 10^{-6}`$, apenas el doble que el ajuste
local. En este problema la ganancia no es enorme; crece cuando la
solución tiene regiones muy distintas (como la ecuación rígida de la
sección anterior, con sus dos exponenciales casi sin traslape). Y hay
otra ventaja que no se ve en la tabla: el ajuste local controla el
error **solo**, sin que tengamos que probar varios $n$.

Hay maneras más baratas de estimar el error local: en vez de un paso y
dos medios pasos, los métodos de Runge–Kutta–Fehlberg comparan un
método de cuarto orden con uno de quinto que reutiliza las mismas
evaluaciones de $f$ (problema 8.13 de [1]).

## Ecuaciones diferenciales simultáneas

Todo lo anterior fue para una ecuación de primer orden. Ahora veremos
que funciona, casi sin cambios, para varias ecuaciones acopladas y para
ecuaciones de orden más alto.

### Dos ecuaciones

Con dos funciones desconocidas, $`y_0(x)`$ y $`y_1(x)`$ (aquí no hay
nada discretizado: los subíndices numeran funciones, no puntos de la
malla), el problema general es

```math
y_0'(x) = f_0(x, y_0(x), y_1(x)), \qquad
y_1'(x) = f_1(x, y_0(x), y_1(x)), \qquad
y_0(a) = c_0, \quad y_1(a) = c_1.
```

Dos funciones, dos ecuaciones, dos lados derechos y dos valores
iniciales. Las ecuaciones TOV del principio son de esta forma.

### Una ecuación de segundo orden es un sistema

El problema de valor inicial de segundo orden

```math
w'' = f(x, w, w'), \qquad w(a) = c, \qquad w'(a) = d
```

se convierte en dos ecuaciones de primer orden con dos definiciones:
$`y_0(x) = w(x)`$ y $`y_1(x) = w'(x)`$. La primera ecuación dice que
la derivada de $`y_0`$ es $`y_1`$, y la segunda es la ecuación original:

```math
y_0'(x) = y_1(x), \qquad
y_1'(x) = f(x, y_0(x), y_1(x)), \qquad
y_0(a) = c, \quad y_1(a) = d.
```

Es exactamente de la forma anterior, con $`f_0 = y_1`$ muy sencilla y
$`f_1 = f`$. Por eso en toda la unidad bastó estudiar ecuaciones de
primer orden. Por ejemplo, para el proyectil del principio hay cuatro
funciones: $x$, $`v_x`$, $y$, $`v_y`$.

### El caso general

Con $`\nu`$ ecuaciones acopladas (o una ecuación de orden $`\nu`$):

```math
y_i'(x) = f_i(x, y_0(x), y_1(x), \ldots, y_{\nu-1}(x)), \qquad y_i(a) = c_i, \qquad i = 0, 1, \ldots, \nu - 1.
```

Esto pide a gritos notación vectorial:

```math
\mathbf{y}'(x) = \mathbf{f}(x, \mathbf{y}(x)), \qquad \mathbf{y}(a) = \mathbf{c},
```

donde $`\mathbf{y}`$ junta las $`\nu`$ funciones, $`\mathbf{f}`$ los
$`\nu`$ lados derechos y $`\mathbf{c}`$ los $`\nu`$ valores iniciales.
$x$, $a$ y $b$ siguen siendo números, no vectores.

Y ahora la buena noticia: **todos los métodos se generalizan solo con
poner negritas**. Euler hacia adelante es
$`\mathbf{y}_{j+1} = \mathbf{y}_j + h\,\mathbf{f}(x_j, \mathbf{y}_j)`$,
y RK4 es

```math
\begin{aligned}
\mathbf{k}_0 &= h \mathbf{f}(x_j, \mathbf{y}_j), \\
\mathbf{k}_1 &= h \mathbf{f}\left(x_j + \frac{h}{2},\; \mathbf{y}_j + \frac{\mathbf{k}_0}{2}\right), \\
\mathbf{k}_2 &= h \mathbf{f}\left(x_j + \frac{h}{2},\; \mathbf{y}_j + \frac{\mathbf{k}_1}{2}\right), \\
\mathbf{k}_3 &= h \mathbf{f}\left(x_j + h,\; \mathbf{y}_j + \mathbf{k}_2\right), \\
\mathbf{y}_{j+1} &= \mathbf{y}_j + \frac{1}{6}\left(\mathbf{k}_0 + 2\mathbf{k}_1 + 2\mathbf{k}_2 + \mathbf{k}_3\right).
\end{aligned}
```

¡Cuidado con los dos índices! En $`\mathbf{y}_j`$, $j$ es el punto de
la malla y el vector tiene los valores de las $`\nu`$ funciones en
$`x_j`$; la componente $i$ de $`\mathbf{y}_j`$ es la aproximación a
$`y_i(x_j)`$. $n$ dice cuántos puntos hay en la malla y $`\nu`$
cuántas ecuaciones.

### Implementación con `VectorND`

Aquí aparece la recompensa de la unidad 07. Las fórmulas de los
métodos solo suman vectores y los multiplican o dividen entre números.
La clase `VectorND` de `fiscomp/vectores.py` sabe hacer eso con los
operadores `+`, `-`, `*` y `/` (los métodos `__add__`, `__mul__`,
`__rmul__`, `__truediv__`). Así que `paso_rk4`, que dice

```python
k0 = h * f(x, y)
k1 = h * f(x + h / 2, y + k0 / 2)
k2 = h * f(x + h / 2, y + k1 / 2)
k3 = h * f(x + h, y + k2)
return y + (k0 + 2 * k1 + 2 * k2 + k3) / 6
```

funciona **sin cambiar nada** si `y` es un `float` o si es un
`VectorND`: Python escoge qué `+` usar según el tipo de `y`. Lo único
que cambia es el lado derecho, que tiene que recibir y regresar un
`VectorND`. Además, como las operaciones de `VectorND` regresan
vectores nuevos (no modifican los que reciben), cada elemento de la
lista `ys` es un vector distinto; con arreglos de NumPy, en cambio, hay
que copiarlos a mano para no modificar el valor inicial.

Para probarlo usamos el truco de la ecuación de Riccati. Con el cambio
de variable $`y = w'/w`$,

```math
y' = \frac{w''}{w} - \left(\frac{w'}{w}\right)^2 = \frac{w''}{w} - y^2,
```

y el término $`-y^2`$ se cancela con el de la ecuación. Lo que queda,
multiplicado por $w$, es

```math
w''(x) = -\frac{30}{1 - x^2}\,w(x) + \frac{2x}{1 - x^2}\,w'(x),
```

que es **lineal** y de segundo orden: es la ecuación de Legendre,
$`(1 - x^2)w'' - 2xw' + \ell(\ell + 1)w = 0`$, con
$`\ell(\ell + 1) = 30`$, es decir, $`\ell = 5`$. Su solución con
$`w(0.05) = P_5(0.05)`$ y $`w'(0.05) = P_5'(0.05)`$ es $`P_5`$, y por
eso la solución de la ecuación de Riccati es $`P_5'/P_5`$. Como
sistema:

```math
y_0' = y_1, \qquad
y_1' = -\frac{30}{1 - x^2}\,y_0 + \frac{2x}{1 - x^2}\,y_1, \qquad
y_0(0.05) = 0.0926587109375, \quad y_1(0.05) = 1.80962109375.
```

En `sistemas.py` el lado derecho es

```python
def f_legendre(x, y):
    y0, y1 = y[0], y[1]
    f0 = y1
    f1 = -30 / (1 - x**2) * y0 + 2 * x / (1 - x**2) * y1
    return VectorND([f0, f1])
```

y se resuelve con `rk4(f_legendre, 0.05, 0.49, 12, VectorND([p, p_prima]))`.
Con $n = 12$ el error máximo de $`w_j`$ contra `legendre(5, x)` es
$`1.4\times 10^{-5}`$ y el de $`w'_j`$ contra $`P_5'`$ es
$`1.1\times 10^{-4}`$; al duplicar los paneles, el orden estimado
tiende a 4 (parte 2). Es la misma función `rk4` de antes.

### Estabilidad y rigidez en sistemas

La **estabilidad** es una propiedad del método; la **rigidez**, del
problema (que a su vez decide qué métodos son estables). Para un
sistema, la generalización natural de la ecuación de prueba es

```math
\mathbf{y}'(x) = A\,\mathbf{y}(x), \qquad \mathbf{y}(0) = \mathbf{c},
```

con $A$ una matriz real de $`\nu \times \nu`$: un sistema lineal y
acoplado. Sería más fácil si cada ecuación tuviera solo su propia
función, es decir, si $A$ fuera diagonal. Con la descomposición en
eigenvalores de la unidad 10, $`A = V \Lambda V^{-1}`$ ($`\Lambda`$
diagonal con los eigenvalores $`\lambda_i`$, $V$ con los
eigenvectores en sus columnas), y el cambio de variable
$`\mathbf{z} = V^{-1}\mathbf{y}`$, el sistema queda

```math
z_i'(x) = \lambda_i z_i(x), \qquad i = 0, 1, \ldots, \nu - 1:
```

$`\nu`$ ecuaciones de prueba independientes, con soluciones
$`z_i = e^{\lambda_i x} z_i(0)`$. Si todos los eigenvalores son
negativos (solo consideramos eigenvalores reales), todas las $`z_i`$
decaen, y también $`\mathbf{y} = V\mathbf{z}`$.

Hasta aquí no hay ningún método: es la ecuación. Con Euler hacia
adelante,

```math
\mathbf{y}_{j+1} = \mathbf{y}_j + hA\,\mathbf{y}_j = (I + hA)\,\mathbf{y}_j
\qquad \Longrightarrow \qquad
\mathbf{y}_{n-1} = (I + hA)^{n-1}\mathbf{y}_0.
```

Para que esto decaiga, todos los eigenvalores de $I + hA$ deben tener
valor absoluto menor que 1; es lo que vimos con el método de la
potencia en la unidad 10, solo que allá era un efecto indeseado y aquí
es lo que queremos. Los eigenvalores de $I + hA$ son
$`1 + h\lambda_i`$ (si $`A\mathbf{v} = \lambda\mathbf{v}`$, entonces
$`(I + hA)\mathbf{v} = (1 + h\lambda)\mathbf{v}`$), así que la
condición es $`|1 + h\lambda_i| < 1`$ para todo $i$. El que manda es
el eigenvalor dominante $`\lambda_0`$, el de mayor valor absoluto:

```math
h < \frac{2}{|\lambda_0|}.
```

Un **sistema rígido** es uno con eigenvalores de órdenes de magnitud
muy distintos: el más grande obliga a usar un paso diminuto aunque su
contribución a la solución desaparezca enseguida. El ejemplo de la
ec. 8.102 de [1]:

```math
\mathbf{y}'(x) = \begin{pmatrix} 98 & 198 \\ -99 & -199 \end{pmatrix}\mathbf{y}(x), \qquad
\mathbf{y}(0) = \begin{pmatrix} 1 \\ 0 \end{pmatrix},
```

con solución exacta $`y_0 = 2e^{-x} - e^{-100x}`$,
$`y_1 = -e^{-x} + e^{-100x}`$. En `sistemas.py` (parte 3), el método
QR de la unidad 10 (`metodo_qr`) da los eigenvalores $-100$ y $-1$,
justo los exponentes de la solución. La parte $`e^{-100x}`$ es
despreciable después de $`x \approx 0.1`$, pero Euler hacia adelante
necesita $h < 2/100 = 0.02$ en todo el intervalo. En $[0, 2]$
(parte 4), comparando con $`y_0(2) = 0.270671`$:

| $n$ | $h$ | $`1 + h\lambda_0`$ | $`y_0`$ en $x = 2$ |
|---:|---:|---:|---:|
| 51 | 0.04 | $-3.000$ | $`-7.2\times 10^{23}`$ |
| 96 | 0.02105 | $-1.105$ | $`1.3\times 10^{4}`$ |
| 101 | 0.02 | $-1.000$ | $-0.735$ |
| 106 | 0.01905 | $-0.905$ | 0.2655 |
| 2001 | 0.001 | 0.900 | 0.2704 |

Otra vez, los métodos implícitos lo hacen mucho mejor con sistemas
rígidos. Euler hacia atrás para $`\mathbf{y}' = A\mathbf{y}`$ es
$`(I - hA)\,\mathbf{y}_{j+1} = \mathbf{y}_j`$: en cada paso hay que
resolver un sistema de ecuaciones lineales (unidad 09). Queda para
pensar (problema 8.16 de [1]).

## Para pensar

- Implementa el método del trapecio implícito,
  $`y_{j+1} = y_j + \frac{h}{2}[f(x_j, y_j) + f(x_{j+1}, y_{j+1})]`$,
  con la secante en cada paso, como `paso_euler_implicito`.
  Comprueba con la ecuación de Riccati que su error global es
  $`O(h^2)`$ y, con la ecuación de prueba, que su factor por paso es
  $`(1 + z/2)/(1 - z/2)`$, de valor absoluto menor que 1 para todo
  $z < 0$ (problemas 8.4 y 8.5 de [1]).
- Implementa el método de Adams–Bashforth de dos pasos,
  $`y_{j+1} = y_j + \frac{h}{2}[3f(x_j, y_j) - f(x_{j-1}, y_{j-1})]`$.
  No es de un paso, así que no cabe en `resolver_edo`: necesita
  $`y_1`$ para arrancar (puedes darlo con un paso de RK4). ¿Cuál es su
  orden? (Problema 8.7 de [1].)
- Resuelve la ecuación rígida $`y' = 501e^x - 500y`$ con el cambio de
  variable $`u = y + e^{-500x}`$. ¿Qué ecuación cumple $u$? ¿Sigue
  siendo rígida? (Problema 8.9 de [1].)
- En el ajuste local, en vez de avanzar con $`\tilde{\tilde{y}}_{j+1}`$,
  avanza con el valor corregido
  $`\tilde{\tilde{y}}_{j+1} + (\tilde{\tilde{y}}_{j+1} - \tilde{y}_{j+1})/15`$
  (es extrapolación de Richardson, como en la unidad 12). ¿Cuánto
  mejora el error con la misma tolerancia?
- Generaliza el análisis de estabilidad a Euler hacia atrás con
  $`\mathbf{y}' = A\mathbf{y}`$: ¿cuáles son los eigenvalores de
  $`(I - hA)^{-1}`$? Implementa el método con `descomposicion_lu` y
  `resolver_lu` de `fiscomp/algebra_lineal.py` (la matriz $I - hA$ no
  cambia de paso a paso, así que basta factorizarla una vez) y
  aplícalo al sistema rígido con $h = 0.1$ (problema 8.16 de [1]).

## Contenido

- [`fiscomp/edos.py`](../../fiscomp/edos.py): `malla`, `magnitud`,
  `resolver_edo` (el ciclo común), y los métodos con su función de un
  paso: `euler`, `euler_implicito`, `punto_medio_explicito`,
  `trapecio_explicito` y `rk4`; además `rk4_adaptativo_global` y
  `rk4_adaptativo_local`.
- [`euler.py`](euler.py): el error local y global de Euler con
  $`y' = y`$ (y la cota del error global); Euler hacia adelante y
  hacia atrás con la ecuación de prueba $`y' = -20y`$, alrededor del
  umbral de estabilidad. Guarda en `datos/` los datos de la figura.
- [`graficar_euler.gp`](graficar_euler.gp): Euler hacia adelante y
  hacia atrás con la ecuación de prueba, $n = 10$ y $n = 12$ (después
  de correr `euler.py`).
- [`runge_kutta.py`](runge_kutta.py): la ecuación de Riccati con
  Euler, punto medio, trapecio y RK4; el orden de cada método; las
  evaluaciones de $f$ para un error dado; RK4 como regla de Simpson; y
  el factor por paso de RK4 contra $`e^z`$. Guarda en `datos/` los
  datos de las figuras.
- [`graficar_riccati.gp`](graficar_riccati.gp): la ecuación de Riccati
  con los cuatro métodos y $n = 12$ (después de correr
  `runge_kutta.py`).
- [`graficar_convergencia.gp`](graficar_convergencia.gp): el error de
  los cuatro métodos contra $n$ en escala log-log (después de correr
  `runge_kutta.py`).
- [`rigidez.py`](rigidez.py): RK4 y Euler hacia atrás con la ecuación
  de prueba; el umbral de estabilidad de RK4; la ecuación rígida
  $`y' = 501e^x - 500y`$ con $n = 28$ y $n = 30$; y el error contra $n$.
  Guarda en `datos/` los datos de la figura.
- [`graficar_rigidez.gp`](graficar_rigidez.gp): la ecuación de prueba y
  la ecuación rígida con RK4 y Euler hacia atrás (después de correr
  `rigidez.py`).
- [`paso_adaptativo.py`](paso_adaptativo.py): el ajuste global (error
  estimado contra real) y el local (cómo cambia $h$) con la ecuación de
  Riccati, y su comparación con $h$ fijo con los mismos puntos y con
  las mismas evaluaciones de $f$. Guarda en `datos/` los datos de la
  figura.
- [`graficar_paso_adaptativo.gp`](graficar_paso_adaptativo.gp): los
  puntos de los dos ajustes y el tamaño del paso del ajuste local
  (después de correr `paso_adaptativo.py`).
- [`sistemas.py`](sistemas.py): la ecuación de Legendre como sistema,
  con `VectorND` y RK4, comparada con `legendre(5, x)`, y su orden; los
  eigenvalores del sistema rígido con el método QR; y Euler hacia
  adelante con el sistema rígido alrededor del umbral $h = 0.02$.

Se corren desde la raíz del repositorio (con el `.venv` activado), por
ejemplo `python3 unidades/13_problemas_de_valor_inicial/euler.py`. Los
`.gp` se corren desde la carpeta de la unidad, por ejemplo
`gnuplot graficar_euler.gp`.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
