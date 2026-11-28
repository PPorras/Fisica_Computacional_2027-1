# Práctica 6 — Integrales en física

Cubre [las notas de la unidad 12](../../unidades/12_integrales/): las
reglas de Newton–Cotes y su error, la integración adaptativa, la
cuadratura de Gauss–Legendre y las complicaciones (singularidades,
intervalos infinitos, funciones periódicas y varias dimensiones).

## Contexto

En las notas integramos casi siempre la misma función, el potencial de
una varilla, porque conocíamos la respuesta. En esta práctica usamos
los mismos métodos con tres problemas de física en los que la
respuesta no es tan fácil de obtener:

1. El **período de un péndulo** con amplitud grande.
2. La **capacidad calorífica de un sólido** en el modelo de Debye.
3. El **potencial eléctrico de una placa cuadrada** con carga uniforme.

En cada uno hay algo que sale mal si se integra "a lo bruto": una
singularidad, un 0/0, un número que no cabe en un `float`, un intervalo
demasiado largo o una cancelación. Encontrarlo y arreglarlo es la
parte importante de la práctica.

Todo va en un solo archivo nuevo,
`unidades/12_integrales/integrales_fisica.py`, con las funciones que se
piden abajo (con los nombres y argumentos **exactos**, porque las
pruebas los usan) y un bloque

```python
if __name__ == "__main__":
    ...
```

al final, que imprima las tablas que se piden en cada ejercicio. Las
respuestas a las preguntas van en comentarios al final del archivo.
Usen lo que ya está en `fiscomp` (`trapecio`, `adaptativa`,
`gauss_legendre`, `seno`, `coseno`, `exponencial`, `ln`,
`raiz_cuadrada`, `PI`). Como siempre, sin NumPy. Para contar cuántas
veces se evalúa una función pueden copiar la clase
`ContarEvaluaciones` de
[`adaptativa_romberg.py`](../../unidades/12_integrales/adaptativa_romberg.py).

## Ejercicio 1 — El período del péndulo

Un péndulo simple de longitud $L$ que se suelta desde el reposo con
amplitud $`\theta_0`$ tiene período

```math
T = 4\sqrt{\frac{L}{2g}} \int_0^{\theta_0} \frac{d\theta}{\sqrt{\cos\theta - \cos\theta_0}}
```

(sale de la conservación de la energía). Para oscilaciones pequeñas,
$`T_0 = 2\pi\sqrt{L/g}`$. Con el cambio de variable
$`\sin(\theta/2) = A\sin\varphi`$, con $`A = \sin(\theta_0/2)`$, el
cociente queda

```math
\frac{T}{T_0} = \frac{\sqrt{2}}{\pi} \int_0^{\theta_0} \frac{d\theta}{\sqrt{\cos\theta - \cos\theta_0}}
= \frac{2}{\pi} K(A), \qquad
K(A) = \int_0^{\pi/2} \frac{d\varphi}{\sqrt{1 - A^2 \sin^2\varphi}},
```

donde $`K(A)`$ es la integral elíptica completa de primera especie.

**1a.** Escriban `punto_medio(f, a, b, n)`, la regla del punto medio
compuesta con la misma convención que las reglas de `fiscomp`: $n$ es
el número de puntos de la malla $`x_i = a + ih`$, $`h = (b-a)/(n-1)`$,
y se evalúa $f$ en el centro de cada uno de los $n - 1$ paneles. Si
$n < 2$, que levante `ValueError`. En el bloque principal, comparen su
error con el del trapecio para el potencial de la varilla,
$`\int_0^1 dx/\sqrt{x^2+1} = \ln(1+\sqrt{2})`$, con $n = 11, 51, 101$:
impriman los dos errores y su cociente.

**1b.** La función `adaptativa` de las notas recalcula todo cada vez
que duplica los paneles. Escriban `trapecio_adaptativo(f, a, b,
kmax=20, tol=1e-12)`, que haga lo mismo que `adaptativa(f, a, b,
trapecio, kmax, tol)` (empezar con $n = 3$, duplicar los paneles, el
mismo error estimado y el mismo criterio de paro, y regresar
`(valor, n)` o `(None, n)`), pero **sin desperdiciar evaluaciones**:
usen que (problema 7.13 de [1])

```math
I_{N'} = \frac{1}{2} I_N + h_{N'} \sum_{k = 1, 3, 5, \ldots}^{N' - 1} f(a + k\, h_{N'}), \qquad N' = 2N,
```

es decir, al duplicar solo hay que evaluar $f$ en los puntos nuevos,
los de índice impar. (Antes de programarla, comprueben la fórmula a
mano con $`I_1`$, $`I_2`$ e $`I_4`$.) Con la clase `ContarEvaluaciones`,
impriman para el potencial de la varilla y para $`K(\sin 30^\circ)`$:
el resultado, el $n$ final y el número de evaluaciones de $f$ con
`adaptativa` y con `trapecio_adaptativo`.

**1c.** Escriban `periodo_pendulo(theta0, n=20)`, que regrese
$`T/T_0`$ calculando $`K(A)`$ con `gauss_legendre` de $n$ puntos
($`\theta_0`$ en radianes). En el bloque principal impriman una tabla
de $`T/T_0`$ para $`\theta_0 = 10^\circ, 30^\circ, 60^\circ, 90^\circ,
120^\circ, 150^\circ, 170^\circ, 179^\circ`$, con $n = 10$ y $n = 40$, y
la aproximación de oscilaciones pequeñas

```math
\frac{T}{T_0} \approx 1 + \frac{\theta_0^2}{16} + \frac{11\,\theta_0^4}{3072}.
```

**1d.** Escriban `periodo_directo(theta0, n)`, que calcule $`T/T_0`$
con la **primera** forma de la integral (la que va de 0 a
$`\theta_0`$), usando `punto_medio`. Para $`\theta_0 = 60^\circ`$,
impriman el error (comparando con `periodo_pendulo(theta0, 40)`) con
$n = 11, 101, 1001, 10001, 100001$, y estimen el orden de convergencia.

**Preguntas.**

1. ¿Cuánto vale el cociente de los errores del trapecio y del punto
   medio? ¿Qué dicen las fórmulas de error de las notas? ¿Qué regla
   sale de combinarlos de modo que el término $`h^2`$ se cancele?
2. ¿Cuántas evaluaciones se ahorran con `trapecio_adaptativo`? ¿Por
   qué para $K$ el trapecio necesita tan pocos puntos? (Pista: la
   sección de funciones periódicas de las notas, y la simetría de
   $`\sin^2\varphi`$ alrededor de $0$ y de $`\pi/2`$.)
3. ¿Hasta qué amplitud sirve la aproximación de oscilaciones pequeñas
   (digamos, con un error menor al 1 %)? ¿Qué le pasa a $T$ cuando
   $`\theta_0 \to 180^\circ`$, y por qué $n = 10$ y $n = 40$ ya no
   coinciden con $`179^\circ`$? (Grafiquen o tabulen el integrando de
   $K$ para $`A`$ cercana a 1.)
4. ¿Por qué no se puede usar `trapecio` en 1d? ¿De qué orden es el
   error del punto medio en 1d, y por qué es tan malo? ¿Qué hace el
   cambio de variable con la singularidad?

## Ejercicio 2 — La capacidad calorífica de Debye

En el modelo de Debye, la capacidad calorífica de un sólido de $N$
átomos a temperatura $T$ es

```math
\frac{C_V}{3 N k_B} = 3 t^3 \int_0^{1/t} \frac{x^4 e^x}{(e^x - 1)^2}\, dx, \qquad t = \frac{T}{\Theta_D},
```

donde $`\Theta_D`$ es la temperatura de Debye del material (343 K para
el cobre, 2230 K para el diamante).

**2a.** Escriban `integrando_debye(x)`. Antes, prueben la fórmula tal
cual en $x = 0$, en $`x = 10^{-8}`$ y en $x = 800$ con `exponencial`,
y vean qué pasa. Reescríbanla para que funcione con cualquier
$x \ge 0$ (pista: multipliquen arriba y abajo por $`e^{-2x}`$, y
calculen a mano el límite en $x = 0$).

**2b.** La integral hasta infinito se conoce:
$`\int_0^\infty \frac{x^4 e^x}{(e^x-1)^2}\, dx = \frac{4\pi^4}{15}`$.
Escriban `integral_debye_infinita(n)`, que la calcule con
`gauss_legendre` de $n$ puntos después del cambio de variable
$u = 1/(1+x)$ de las notas. Impriman el error con $n = 10, 20, 40,
80$. ¿Qué pasa en $u = 0$, y en los $u$ muy chicos?

**2c.** Escriban `capacidad_debye(t, n=40)`, que regrese
$`C_V/(3Nk_B)`$ con `gauss_legendre` de $n$ puntos en $[0, 1/t]$. En el
bloque principal impriman una tabla para
$t = 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 3$, con $n = 20$ y $n = 80$,
junto con la ley de bajas temperaturas
$`C_V/(3Nk_B) \approx \frac{4\pi^4}{5} t^3`$. Para $t = 0.01$
calcúlenla también con `integral_debye_infinita`.

**Preguntas.**

1. ¿Qué problemas tenía la fórmula original en 2a, y cómo los
   resolvieron?
2. ¿A qué tiende $`C_V`$ a temperatura alta? ¿Hasta qué $t$ sirve la
   ley $`t^3`$ (con un error menor al 1 %)? Expliquen por qué, con
   $t$ chica, se puede cambiar $1/t$ por $\infty$ en el límite
   superior, y estimen el error que eso introduce.
3. Con $t = 0.01$ y $n = 20$, ¿por qué `capacidad_debye` es menos
   precisa que `integral_debye_infinita` con los mismos puntos?
   (Piensen dónde caen los nodos de Gauss en $[0, 100]$ y dónde está
   casi todo el integrando.)

## Ejercicio 3 — El potencial de una placa cargada

Una placa cuadrada $[-1, 1] \times [-1, 1]$ en el plano $z = 0$, con
densidad de carga uniforme $\sigma$, produce en un punto del eje,
a altura $z$, el potencial

```math
\frac{V(z)}{k\sigma} = \int_{-1}^{1}\int_{-1}^{1} \frac{dx\, dy}{\sqrt{x^2 + y^2 + z^2}}.
```

**3a.** Escriban `gauss_legendre_2d(f, a, b, c, d, n)`, que integre
$f(x, y)$ en $[a, b] \times [c, d]$ con $n$ puntos de Gauss–Legendre en
cada variable (como en la sección de integrales en varias dimensiones
de las notas, pero con un rectángulo cualquiera), y
`potencial_placa(z, n=20)`, que regrese $`V(z)/k\sigma`$.

**3b.** Lejos de la placa debería verse como una carga puntual
$Q = 4\sigma$: $`V \approx 4/z`$. Desarrollando
$`1/\sqrt{r^2 + z^2}`$ para $z \gg r$, encuentren a mano el término
siguiente, de la forma $`V \approx 4/z + C/z^3`$. Impriman una tabla
con $z = 0.1, 0.5, 1, 2, 5, 10, 100, 10^4, 10^5, 10^6$: $V(z)$, $4/z$ y
$`z^3(V - 4/z)`$, que debería tender a $C$.

**3c.** En el centro de la placa, $z = 0$, el integrando es infinito en
$(0, 0)$, pero la integral existe:
$`V(0)/k\sigma = 8\ln(1 + \sqrt{2})`$. (¡El mismo número que el
potencial de la varilla!) Primero prueben `potencial_placa(0.0, n)`
con $n = 4, 5, 8, 16, 32, 64$. Después escriban
`potencial_placa_centro(n)`, que calcule $V(0)$ en **coordenadas
polares**: por simetría, la placa son 8 triángulos iguales con
$`0 \le \theta \le \pi/4`$ y $`0 \le r \le 1/\cos\theta`$. Calculen las dos
integrales (en $r$ y en $\theta$) con `gauss_legendre` de $n$ puntos y
comparen los errores de las dos formas.

**Preguntas.**

1. ¿Cuánto vale $C$? ¿Por qué $`z^3(V - 4/z)`$ se aleja de $C$ para
   $z$ muy grande, si la integral está bien calculada? (Unidad 06.)
2. ¿Qué pasa con `potencial_placa(0.0, n)` cuando $n$ es impar, y por
   qué no pasa cuando $n$ es par? ¿Cómo baja el error con $n$ en
   coordenadas cartesianas?
3. ¿Por qué en coordenadas polares el integrando deja de ser singular?
   ¿Qué integral en $\theta$ queda, y por qué da $`\ln(1+\sqrt{2})`$?

## Cómo revisar su trabajo

Hay un script de pruebas en
[`pruebas_practica_06.py`](pruebas_practica_06.py). Córranlo desde la
raíz del repositorio, con el entorno virtual activado:

```bash
python3 practicas/practica6/pruebas_practica_06.py
```

Revisa:

- **Ejercicio 1:** `punto_medio` (exacta para rectas, el valor con la
  varilla y el `ValueError`); que `trapecio_adaptativo` dé lo mismo que
  `adaptativa` con el trapecio, con el mismo $n$ y evaluando $f$
  exactamente $n$ veces; `periodo_pendulo` para varias amplitudes; y
  que `periodo_directo` se acerque al valor correcto.
- **Ejercicio 2:** `integrando_debye` en $x = 0$, $x = 1$ y
  $x = 800$; `integral_debye_infinita`; y `capacidad_debye` para varias
  temperaturas.
- **Ejercicio 3:** `gauss_legendre_2d` con un polinomio,
  `potencial_placa` para varias alturas y `potencial_placa_centro`.
- Que `integrales_fisica.py` corra completo sin errores.

Mientras el archivo o una función no existan, sus pruebas aparecen como
`skipped`, con un mensaje que dice qué falta. Como en las prácticas
anteriores, los mensajes no dicen el valor esperado ni el obtenido.

No revisa las tablas que imprime el bloque principal ni las respuestas
a las preguntas: esas partes se revisan a mano.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
