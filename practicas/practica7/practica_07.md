# Práctica 7 — Ecuaciones diferenciales en física

Cubre [las notas de la unidad 13](../../unidades/13_problemas_de_valor_inicial/):
el método de Euler, los métodos de Runge–Kutta, la estabilidad, la
rigidez y los sistemas de ecuaciones diferenciales.

## Contexto

En las notas probamos los métodos sobre todo con la ecuación de prueba
y con una ecuación de Riccati, porque conocíamos su solución. En esta
práctica los usamos con tres sistemas físicos clásicos:

1. **Osciladores armónicos**: libre, amortiguado y forzado, y dos
   osciladores acoplados.
2. El **péndulo no lineal**, ahora resolviendo la ecuación de
   movimiento (en la práctica 6 calculamos su período con una integral).
3. Un modelo de **depredador y presa** (Lotka–Volterra).

En los tres hay una cantidad que la física dice que se conserva, o una
frecuencia que conocemos, y que sirve para juzgar a los métodos. La
parte importante de la práctica es ver que un método puede tener un
error pequeño en un paso y aun así dar una física equivocada a tiempos
largos.

Todo va en un solo archivo nuevo,
`unidades/13_problemas_de_valor_inicial/edos_fisica.py`, con las
funciones que se piden abajo (con los nombres y argumentos **exactos**,
porque las pruebas los usan) y un bloque

```python
if __name__ == "__main__":
    ...
```

al final, que imprima las tablas que se piden en cada ejercicio. Las
respuestas a las preguntas van en comentarios al final del archivo.
Usen lo que ya está en `fiscomp`: `euler`, `rk4`, `resolver_edo` y
`euler_implicito` de `fiscomp/edos.py`, `VectorND` de
`fiscomp/vectores.py`, `metodo_qr` de `fiscomp/algebra_lineal.py` y
`seno`, `coseno`, `exponencial`, `ln`, `raiz_cuadrada` y `PI` de
`fiscomp/funciones_especiales.py`. Como siempre, sin NumPy.

**Un detalle de programación.** Los métodos de `fiscomp/edos.py`
esperan un lado derecho de la forma `f(t, y)`, pero aquí los lados
derechos tienen parámetros, como `f_oscilador(t, y, omega)`. Para
fijar el parámetro, pásenle a `rk4` una función anónima (`lambda`):

```python
ts, ys = rk4(lambda t, y: f_oscilador(t, y, 2.0), 0.0, 10.0, 1001, VectorND([1.0, 0.0]))
```

`lambda t, y: f_oscilador(t, y, 2.0)` es una función de `(t, y)` que
llama a `f_oscilador` con `omega = 2.0`. En todos los sistemas, `y` es
un `VectorND` y el lado derecho regresa otro `VectorND`, como
`f_legendre` en
[`sistemas.py`](../../unidades/13_problemas_de_valor_inicial/sistemas.py).

## Herramienta común — El período

Para los tres ejercicios hace falta medir el período de una oscilación
a partir de una tabla de tiempos $`t_j`$ y valores $`x_j`$.

Escriban `periodo(ts, xs, nivel=0.0)`, que encuentre todos los
**cruces hacia arriba** de $x$ por el valor `nivel`, es decir, los $j$
con $`x_j < \text{nivel} \le x_{j+1}`$, ubique cada cruce con
interpolación lineal entre $`t_j`$ y $`t_{j+1}`$, y regrese el
promedio del tiempo entre cruces consecutivos: si los cruces son
$`c_0, c_1, \ldots, c_m`$, el período es $`(c_m - c_0)/m`$. Si hay
menos de dos cruces, que levante `ValueError`.

## Ejercicio 1 — Osciladores armónicos

### 1a. El oscilador libre

El oscilador armónico $`x'' = -\omega^2 x`$ se escribe como un
sistema para $`\mathbf{y} = (x, v)`$: $`x' = v`$, $`v' = -\omega^2 x`$.
Su energía por unidad de masa, $`E = (v^2 + \omega^2 x^2)/2`$, se
conserva.

Escriban `f_oscilador(t, y, omega)` y `energia_oscilador(y, omega)`.

En el bloque principal, con $`\omega = 2`$, $`x(0) = 1`$, $`v(0) = 0`$
(solución exacta $`x = \cos 2t`$), integren hasta $`t = 10\pi`$ (diez
períodos) con Euler y con RK4, con
$`n = 101, 201, 401, 801, 1601, 3201`$ puntos, e impriman en una tabla: el error en $x$ al final para
cada método, y $`E_\text{final}/E_0`$ para cada método. Con RK4 y
$n = 1601$, midan el período con `periodo`.

**Antes de programar**, hagan esta cuenta a mano. Un paso de Euler
es $`x_{j+1} = x_j + h v_j`$, $`v_{j+1} = v_j - h\omega^2 x_j`$.
Demuestren que

```math
v_{j+1}^2 + \omega^2 x_{j+1}^2 = \left(1 + \omega^2 h^2\right)\left(v_j^2 + \omega^2 x_j^2\right),
```

es decir, que la energía se multiplica **exactamente** por
$`1 + \omega^2 h^2`$ en cada paso. Agreguen a la tabla la predicción
$`(1 + \omega^2 h^2)^{n-1}`$. Para RK4 se puede demostrar lo mismo con el
factor $`1 - (\omega h)^6/72 + (\omega h)^8/576`$; agreguen también esa
predicción.

### 1b. El oscilador amortiguado y forzado

```math
x'' + \gamma x' + \omega_0^2 x = F_0 \cos(\omega t).
```

Escriban `f_amortiguado(t, y, omega0, gamma, F0=0.0, omega=1.0)`.

**Sin forzamiento** ($`F_0 = 0`$), la solución exacta depende del
régimen. Con $`\omega_d = \sqrt{\omega_0^2 - \gamma^2/4}`$:

- **Subamortiguado** ($`\gamma < 2\omega_0`$):
  $`x = e^{-\gamma t/2}\left[x_0 \cos\omega_d t + B \sin\omega_d t\right]`$.
- **Crítico** ($`\gamma = 2\omega_0`$):
  $`x = e^{-\gamma t/2}\left[x_0 + C t\right]`$.
- **Sobreamortiguado** ($`\gamma > 2\omega_0`$):
  $`x = c_1 e^{r_1 t} + c_2 e^{r_2 t}`$, con
  $`r_{1,2} = -\gamma/2 \pm \sqrt{\gamma^2/4 - \omega_0^2}`$.

Encuentren a mano $B$, $C$, $`c_1`$ y $`c_2`$ en términos de
$`x_0 = x(0)`$ y $`v_0 = x'(0)`$, y escriban
`x_amortiguado_exacto(t, x0, v0, omega0, gamma)`, que use el régimen
que corresponda. (Para el caso crítico basta comparar
`gamma == 2 * omega0`: en esta práctica siempre se llama con números
que lo cumplen exactamente.) En el bloque principal, con
$`\omega_0 = 1`$, $`x_0 = 1`$, $`v_0 = 0`$ y $`\gamma = 0.5, 2, 5`$,
integren con RK4 y $h = 0.01$ hasta $t = 10$ e impriman el error máximo
contra la solución exacta.

**Con forzamiento**, después de que el transitorio decae, el
oscilador vibra con la frecuencia $`\omega`$ de la fuerza y amplitud

```math
A(\omega) = \frac{F_0}{\sqrt{(\omega_0^2 - \omega^2)^2 + \gamma^2\omega^2}}.
```

Escriban `amplitud_teorica(omega0, gamma, F0, omega)` y
`amplitud_estacionaria(omega0, gamma, F0, omega, pasos_por_periodo=100)`,
que mida la amplitud en la simulación así:

1. El transitorio va como $`e^{-\gamma t/2}`$, así que se reduce por un
   factor $`10^6`$ en $`t_\text{trans} = 2\ln(10^6)/\gamma`$. Sea $M$ el
   menor entero tal que $`M \cdot 2\pi/\omega \ge t_\text{trans}`$.
2. Integren con RK4 desde $`x = v = 0`$ durante $M + 1$ períodos de la
   fuerza, $`0 \le t \le (M + 1)\,2\pi/\omega`$, con
   `pasos_por_periodo` pasos por período (es decir,
   `n = (M + 1) * pasos_por_periodo + 1` puntos).
3. Regresen el máximo de $|x|$ en el último período: los últimos
   `pasos_por_periodo + 1` puntos.

En el bloque principal, con $`\omega_0 = 1`$, $`F_0 = 1`$ y
$`\gamma = 0.1`$ y $0.5$, impriman la **curva de resonancia**: la
amplitud numérica y la teórica para $`\omega = 0.50, 0.55, \ldots,
1.50`$. Impriman también $`A(\omega_0 - \gamma/2)/A_\text{max}`$ y
$`A(\omega_0 + \gamma/2)/A_\text{max}`$ para $`\gamma = 0.05, 0.1, 0.5`$,
con $`A_\text{max}`$ la amplitud teórica en
$`\omega_r = \sqrt{\omega_0^2 - \gamma^2/2}`$, donde está el máximo.

### 1c. Dos osciladores acoplados

Dos masas iguales, cada una sujeta a una pared por un resorte y unidas
entre sí por un tercer resorte, más débil:

```math
x_1'' = -\omega_0^2 x_1 - \kappa(x_1 - x_2), \qquad
x_2'' = -\omega_0^2 x_2 - \kappa(x_2 - x_1).
```

Escriban `f_acoplados(t, y, omega0, kappa)`, con
$`\mathbf{y} = (x_1, x_2, v_1, v_2)`$: un sistema de cuatro ecuaciones.

Los **modos normales** son los movimientos en que las dos masas oscilan
con la misma frecuencia: en fase ($`x_1 = x_2`$, frecuencia
$`\omega_1 = \omega_0`$, el resorte de en medio ni se estira) y en
contrafase ($`x_1 = -x_2`$, frecuencia
$`\omega_2 = \sqrt{\omega_0^2 + 2\kappa}`$).

En el bloque principal, con $`\omega_0 = 1`$ y $`\kappa = 0.05`$:

- Integren con RK4 ($h = 0.01$, hasta $t = 100$) desde
  $`(x_1, x_2) = (1, 1)`$ y desde $`(1, -1)`$, con velocidades cero, y
  midan la frecuencia de cada modo con `periodo`.
- **Pulsaciones.** Suelten solo la primera masa: $`(x_1, x_2) = (1, 0)`$.
  Integren hasta $t = 140$ e impriman cada 10 unidades de tiempo las
  energías $`E_1 = (v_1^2 + \omega_0^2 x_1^2)/2`$ y
  $`E_2 = (v_2^2 + \omega_0^2 x_2^2)/2`$. Encuentren el tiempo en que
  $`E_2`$ es máxima en $`0 \le t \le 70`$ y compárenlo con
  $`\pi/(\omega_2 - \omega_1)`$.
- Las frecuencias de los modos también son las raíces cuadradas de los
  eigenvalores de la matriz
  $`\begin{pmatrix} \omega_0^2 + \kappa & -\kappa \\ -\kappa & \omega_0^2 + \kappa \end{pmatrix}`$.
  Calcúlenlas con `metodo_qr` (unidad 10).

**Preguntas.**

1. Según su tabla de 1a, ¿Euler hacia adelante es estable con el
   oscilador libre para algún $h$? Relaciónenlo con la ecuación de
   prueba de las notas: ¿qué $`\mu`$ le corresponde al oscilador?
   (Pista: en términos de $`u = \omega x + i v`$, el sistema es una
   sola ecuación $`u' = \mu u`$ con $`\mu`$ imaginario.) ¿Y RK4: gana o
   pierde energía? ¿Cómo cambia la pérdida al dividir $h$ entre 2?
2. ¿De qué orden es el error en $x$ de cada método en 1a? ¿Por qué el
   error de Euler con $n = 101$ es tan grande? El de RK4 parece bajar
   más rápido de lo que dicen las notas: compárenlo con
   $`(1 - E_\text{final}/E_0)/2`$. (Pista: el error de RK4 tiene una
   parte de amplitud y una de fase. ¿Cuánto vale $`\cos(20\pi + \delta)`$
   para $`\delta`$ chica, y por qué importa que $`t = 10\pi`$ sea un
   número entero de períodos?)
3. ¿Dónde está el máximo de la curva de resonancia, y cuánto vale?
   ¿Cómo cambian la altura y el ancho del pico con $`\gamma`$? ¿Por qué
   el máximo de su tabla con $`\gamma = 0.1`$ no es exactamente
   $`1/(\gamma\sqrt{1 - \gamma^2/4})`$?
4. ¿Por qué en las pulsaciones la energía pasa de una masa a la otra?
   (Escriban la solución exacta con $`(x_1, x_2) = (1, 0)`$ como
   combinación de los dos modos.) ¿Por qué $`E_1 + E_2`$ no se
   conserva exactamente?

## Ejercicio 2 — El péndulo no lineal

La ecuación del péndulo, con $g/L = 1$ (es decir, midiendo el tiempo en
unidades de $`\sqrt{L/g}`$), es

```math
\theta'' = -\sin\theta,
```

con energía (por unidad de $`mL^2`$) $`E = \omega^2/2 + 1 - \cos\theta`$,
donde $`\omega = \theta'`$. Para oscilaciones pequeñas, $`\sin\theta
\approx \theta`$ y el período es $`T_0 = 2\pi`$.

Escriban `f_pendulo(t, y)`, con $`\mathbf{y} = (\theta, \omega)`$, y
`energia_pendulo(y)`.

### 2a. Verlet de velocidades

Euler y RK4 no respetan la conservación de la energía. Hay métodos
diseñados para respetarla mejor, llamados **simplécticos**. El más
usado en física (en dinámica molecular, por ejemplo) es **Verlet de
velocidades**. Para un sistema $`x' = v`$, $`v' = a(t, x)`$, en el que
la aceleración no depende de la velocidad:

```math
x_{j+1} = x_j + h v_j + \frac{h^2}{2} a(t_j, x_j), \qquad
v_{j+1} = v_j + \frac{h}{2}\left[a(t_j, x_j) + a(t_{j+1}, x_{j+1})\right].
```

Escriban `paso_verlet(f, t, y, h)`, con $`\mathbf{y} = (x, v)`$ y
$`f(t, \mathbf{y}) = (v, a)`$, de modo que se pueda usar con
`resolver_edo(paso_verlet, f, a, b, n, y0)` de `fiscomp/edos.py`. La
aceleración es la componente 1 de lo que regresa `f`. Para calcular
$`a(t_{j+1}, x_{j+1})`$, evalúen `f` en
`VectorND([x_nueva, v])`: como $a$ no depende de la velocidad, da igual
qué velocidad se ponga ahí.

En el bloque principal, con $`\theta_0 = 60^\circ`$ y
$`\omega(0) = 0`$, impriman el cambio relativo de la energía,
$`(E - E_0)/E_0`$, al final de la integración con Euler, RK4 y Verlet,
para $h = 0.1$ y $0.05$ y tiempos finales $t = 10, 100, 1000$. Para
Verlet con $h = 0.1$ hasta $t = 1000$, impriman también el mínimo y el
máximo de $`(E - E_0)/E_0`$ en toda la trayectoria.

### 2b. El período contra la amplitud

Escriban `periodo_numerico(theta0, h=0.01)`, que regrese $`T/T_0`$
del péndulo soltado desde el reposo en $`\theta_0`$ (en radianes):
integren con RK4 de $t = 0$ a $`t = 20\pi`$ con
$`n = \text{round}(20\pi/h) + 1`$ puntos y usen `periodo` con los
valores de $`\theta`$.

En el bloque principal, impriman una tabla para
$`\theta_0 = 10^\circ, 60^\circ, 90^\circ, 120^\circ, 150^\circ, 170^\circ, 179^\circ`$
y compárenla con los valores de la práctica 6, calculados con la
integral elíptica:

| $`\theta_0`$ | 10° | 60° | 90° | 120° | 150° | 170° | 179° |
|---|---|---|---|---|---|---|---|
| $`T/T_0`$ | 1.0019071881 | 1.0731820071 | 1.1803405990 | 1.3728805006 | 1.7622037295 | 2.4393627090 | 3.9010718082 |

**Preguntas.**

1. ¿Qué le pasa físicamente al péndulo con Euler y $h = 0.1$ cuando
   $`(E - E_0)/E_0`$ llega a 10 o a 100? (Pista: ¿cuánta energía hace
   falta para que dé la vuelta completa?)
2. Describan cómo cambia el error de la energía con el tiempo en cada
   método (crece sin límite, crece poco a poco, se queda acotado). RK4
   tiene un error mucho menor que Verlet hasta $t = 1000$; con su
   tabla, y sin correrlo, estimen quién tendría el error menor con
   $h = 0.1$ a $`t = 10^5`$. ¿De qué orden en $h$ es el error de la
   energía de cada método?
3. ¿Por qué el período con $`179^\circ`$ es el que peor coincide con la
   práctica 6? (Piensen qué pasa cerca de $`\theta = 180^\circ`$.)
4. ¿Por qué no se puede usar `paso_verlet` con el oscilador amortiguado
   de 1b?

## Ejercicio 3 — Depredador y presa

El modelo de Lotka–Volterra describe una población de presas $x$
(conejos) y una de depredadores $y$ (zorros):

```math
x' = \alpha x - \beta x y, \qquad y' = \delta x y - \gamma y.
```

Los conejos se reproducen con tasa $`\alpha`$ y son cazados a una tasa
proporcional a los encuentros $xy$; los zorros mueren con tasa
$`\gamma`$ y se reproducen en proporción a lo que comen. La cantidad

```math
V = \delta x - \gamma \ln x + \beta y - \alpha \ln y
```

se conserva, así que las órbitas en el plano $(x, y)$ son curvas
cerradas: las poblaciones oscilan periódicamente.

Escriban `f_lotka_volterra(t, y, alfa, beta, gamma, delta)` y
`cantidad_conservada(y, alfa, beta, gamma, delta)`. ¡Cuidado con los
nombres! El argumento `y` es el vector $`(x, y)`$ de las dos
poblaciones; dentro de la función conviene llamar a sus componentes de
otra manera.

Usen $`\alpha = 1`$, $`\beta = 0.1`$, $`\gamma = 1.5`$,
$`\delta = 0.075`$ (el punto de equilibrio es $`x^* = \gamma/\delta = 20`$,
$`y^* = \alpha/\beta = 10`$). En el bloque principal:

- Con $`(x_0, y_0) = (10, 5)`$, integren hasta $t = 50$ con Euler
  ($h = 0.01$ y $0.001$) y con RK4 ($h = 0.1$ y $0.01$), e impriman
  $`(V - V_0)/V_0`$ al final y el mínimo y el máximo de $x$.
- Con Euler y $h = 0.1$, impriman el primer tiempo en que alguna
  población se vuelve menor o igual a cero, y su valor.
- Con RK4 y $h = 0.01$ hasta $t = 60$, midan el período con
  `periodo(ts, xs, nivel=20.0)` para las condiciones iniciales
  $`(20.5, 10)`$, $`(22, 10)`$, $`(15, 8)`$, $`(10, 5)`$ y $`(5, 3)`$, y
  compárenlo con el período de oscilaciones pequeñas alrededor del
  equilibrio, $`2\pi/\sqrt{\alpha\gamma}`$.

**Preguntas.**

1. ¿Qué hace Euler con las órbitas: se cierran, se abren hacia afuera
   o se cierran hacia adentro? ¿Cómo se ve eso en $V$ y en el mínimo y
   el máximo de $x$?
2. Con Euler y $h = 0.1$, ¿qué pasaría si llamaran a
   `cantidad_conservada` después de que una población se vuelve
   negativa? ¿Tiene sentido físico una población negativa? ¿Puede la
   solución exacta llegar a $x = 0$? (Pista: ¿cuánto vale $V$ si
   $x \to 0$?)
3. ¿El período depende de la amplitud de la oscilación, como en el
   péndulo? ¿Por qué se mide con `nivel=20.0` y no con `nivel=0.0`?
4. Linealicen las ecuaciones alrededor del equilibrio
   ($`x = 20 + \xi`$, $`y = 10 + \eta`$, quedándose con los términos
   lineales en $`\xi`$ y $`\eta`$) y demuestren que el período de las
   oscilaciones pequeñas es $`2\pi/\sqrt{\alpha\gamma}`$.

## Ejercicio 4 (opcional) — El trapecio implícito

El método del trapecio implícito de las notas es

```math
y_{j+1} = y_j + \frac{h}{2}\left[f(x_j, y_j) + f(x_{j+1}, y_{j+1})\right].
```

Escriban `paso_trapecio_implicito(f, x, y, h)`, para una sola ecuación,
resolviendo para $`y_{j+1}`$ con `secante` de `fiscomp/raices.py`,
igual que `paso_euler_implicito` en `fiscomp/edos.py` (léanla: si
$`f(x_j, y_j) = 0`$, los dos puntos iniciales de la secante serían
iguales y hay que cambiar el segundo), y
`trapecio_implicito(f, a, b, n, y0)`, que use `resolver_edo`.

En el bloque principal, con la ecuación rígida de las notas,
$`y' = 501e^x - 500y`$, $y(0) = 0$, en $[0, 0.15]$, impriman el error
en $x = 0.15$ con el trapecio implícito, Euler hacia atrás y RK4 para
$n = 11, 21, 41, 81, 161, 321$, y el orden estimado del trapecio. Con
$n = 11$, impriman los primeros seis puntos del trapecio y de Euler
hacia atrás junto a la solución exacta.

**Preguntas.**

1. ¿De qué orden es el trapecio implícito? ¿Es estable con todos los
   $n$ de la tabla? ¿Y RK4?
2. Con la ecuación de prueba, demuestren que el factor por paso del
   trapecio implícito es $`(1 + z/2)/(1 - z/2)`$, con $`z = \mu h`$.
   ¿Cuánto vale con $n = 11$ en la ecuación rígida ($`\mu = -500`$)? ¿A
   qué tiende cuando $`z \to -\infty`$, y qué tiene que ver eso con lo
   que se ve en los primeros puntos? ¿Y el de Euler hacia atrás?

## Cómo revisar su trabajo

Hay un script de pruebas en
[`pruebas_practica_07.py`](pruebas_practica_07.py). Córranlo desde la
raíz del repositorio, con el entorno virtual activado:

```bash
python3 practicas/practica7/pruebas_practica_07.py
```

Revisa:

- **Herramienta común:** `periodo` con una oscilación conocida, con
  `nivel` distinto de cero y el `ValueError`.
- **Ejercicio 1:** `f_oscilador`, `energia_oscilador`, `f_amortiguado`,
  `x_amortiguado_exacto` en los tres regímenes, `amplitud_teorica`,
  `amplitud_estacionaria` y `f_acoplados` (que con RK4 dé las
  frecuencias de los modos normales).
- **Ejercicio 2:** `f_pendulo`, `energia_pendulo`, `paso_verlet` (un
  paso con el oscilador armónico, y que con `resolver_edo` la energía
  del péndulo se quede acotada) y `periodo_numerico`.
- **Ejercicio 3:** `f_lotka_volterra` y `cantidad_conservada`.
- **Ejercicio 4:** `paso_trapecio_implicito` y `trapecio_implicito`.
- Que `edos_fisica.py` corra completo sin errores.

Mientras el archivo o una función no existan, sus pruebas aparecen como
`skipped`, con un mensaje que dice qué falta. Como en las prácticas
anteriores, los mensajes no dicen el valor esperado ni el obtenido.

No revisa las tablas que imprime el bloque principal ni las respuestas
a las preguntas: esas partes se revisan a mano.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
