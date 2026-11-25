# Práctica 5 — Ceros de polinomios en física

Cubre la sección "Ceros de polinomios" de
[las notas de la unidad 11](../../unidades/11_ceros_y_minimos/): el mal
condicionamiento de las raíces de un polinomio, evaluar sin pasar por
los coeficientes, Newton con deflación y la matriz compañera.

## Contexto

En las notas vimos tres maneras de encontrar las raíces de un
polinomio, todas en
[`fiscomp/polinomios.py`](../../fiscomp/polinomios.py):

- **Una por una**, con buenas aproximaciones iniciales y evaluando el
  polinomio con una recurrencia, sin coeficientes (`raices_legendre`).
- **Una por una, sin aproximaciones iniciales**, con Newton en números
  complejos y deflación (`raices_por_deflacion`).
- **Todas a la vez**, como eigenvalores de la matriz compañera
  (`raices_companera`), que solo sirve si las raíces son reales y,
  después del desplazamiento, de valores absolutos distintos.

En esta práctica las aplicamos a cuatro problemas de física: los nodos
del oscilador armónico cuántico, los volúmenes de un gas de van der
Waals, el punto de Lagrange L1 y los modos normales de una cadena de
masas y resortes. En cada uno hay que escoger el método adecuado, y
en cada uno hay algo que sale mal si no se escoge bien.

Todo va en un solo archivo nuevo,
`unidades/11_ceros_y_minimos/polinomios_fisica.py`, con las funciones
que se piden abajo (con los nombres y argumentos **exactos**, porque
las pruebas los usan) y un bloque

```python
if __name__ == "__main__":
    ...
```

al final, que imprima las tablas que se piden en cada ejercicio. Las
respuestas a las preguntas van en comentarios al final del archivo.
Usen lo que ya está en `fiscomp` (`newton`, `ridders`, `horner`,
`raices_por_deflacion`, `raices_companera`, `metodo_qr`, `Matrix`,
`coseno`, `raiz_cuadrada`, `PI`): no hace falta reescribir ningún
método. Como siempre, sin NumPy.

## Ejercicio 1 — Los nodos del oscilador armónico cuántico

Las eigenfunciones del oscilador armónico cuántico, en unidades
adimensionales ($`x`$ en unidades de $`\sqrt{\hbar/m\omega}`$), son

```math
\psi_n(x) \propto H_n(x)\, e^{-x^2/2},
```

donde $`H_n`$ es el polinomio de Hermite de grado $n$. Como la
exponencial nunca vale cero, los **nodos** de $`\psi_n`$ (los puntos
donde la probabilidad de encontrar a la partícula es cero) son las
raíces de $`H_n`$. Los polinomios de Hermite cumplen la recurrencia

```math
H_0(x) = 1, \qquad H_1(x) = 2x, \qquad H_{j+1}(x) = 2x\,H_j(x) - 2j\,H_{j-1}(x),
```

y su derivada es $`H_n'(x) = 2n\,H_{n-1}(x)`$.

**1a.** Escriban `hermite(n, x)`, que regrese la tupla
$`(H_n(x), H_n'(x))`$ usando la recurrencia (sin coeficientes), igual
que `legendre` en `fiscomp/polinomios.py`.

**1b.** Como con Legendre, las raíces son simétricas alrededor de cero
(y si $n$ es impar, $x = 0$ es raíz). Para las `n // 2` raíces
positivas, numeradas de la menor a la mayor con
$`i = 0, 1, \ldots`$, se sabe que (ec. 5.147 de [1])

```math
\frac{\pi\,(4i + 3 - (-1)^n)}{4\sqrt{2n + 1}} \le x_i^* \le \frac{4i + 6 - (-1)^n}{\sqrt{2n + 1}}.
```

Escriban `cotas_hermite(n)`, que regrese la tupla `(inferiores,
superiores)` con las dos listas de cotas.

**1c.** Primero intenten lo obvio: Newton desde el punto medio de cada
par de cotas, para $n = 10$. Impriman a qué raíz llega cada uno. ¿Qué
pasa? Comparen las cotas de raíces vecinas: ¿por qué falla?

**1d.** Escriban `raices_hermite(n)`, que regrese las $n$ raíces en
orden creciente. Ahora usen un método con intervalo: la raíz $i$ está
entre su cota inferior y **la cota inferior de la siguiente raíz**
(para la última raíz, su propia cota superior). Usen `ridders` en esos
intervalos. Si algún intervalo no tiene cambio de signo, `ridders`
levanta `ValueError`: déjenlo pasar (no lo atrapen dentro de
`raices_hermite`).

En el bloque principal, impriman para $n = 1, 2, 5, 10, 20$ la mayor
raíz y el borde de la región clásicamente permitida,
$`\sqrt{2n + 1}`$ (donde la energía $`E_n = n + 1/2`$ es igual al
potencial $`x^2/2`$). Luego prueben con $n$ cada vez mayor, atrapando
el `ValueError` en el bloque principal, hasta encontrar dónde deja de
funcionar.

**1e.** Escriban `coeficientes_hermite(n)`, que regrese
`[c0, c1, ..., cn]` (la misma recurrencia, aplicada a listas, como
`coeficientes_legendre`), y comparen, para $n = 6$, las raíces de
`raices_hermite` con las de `raices_companera`. Tienen que escoger el
desplazamiento.

**Preguntas.**

1. ¿Hasta qué $n$ funciona `raices_hermite`? ¿Qué falla después?
   (Revisen cuál intervalo no tiene cambio de signo y dónde está la
   raíz que debería tener.)
2. ¿Todos los nodos quedan dentro de la región clásicamente permitida?
   ¿Tiene sentido físicamente?
3. ¿Qué desplazamiento usaron en 1e y por qué funciona? ¿Qué pasa sin
   desplazamiento con $n = 5$ y con $n = 6$?

## Ejercicio 2 — Van der Waals: líquido y gas del metano

En la motivación de la unidad 11
([`motivacion.py`](../../unidades/11_ceros_y_minimos/motivacion.py))
buscamos el volumen molar $v$ del metano en la ecuación de van der Waals,
$`(P + a/v^2)(v - b) = RT`$, tabulando y buscando cambios de signo.
Multiplicando por $`v^2`$ se vuelve una cúbica:

```math
P v^3 - (P b + R T)\, v^2 + a\, v - a b = 0.
```

Usen las mismas constantes que `motivacion.py` ($R$, $a$ y $b$, con
$P$ en atm, $T$ en K y $v$ en litros/mol).

**2a.** Escriban `coeficientes_van_der_waals(P, T)`, que regrese
`[c0, c1, c2, c3]`, y `volumenes_van_der_waals(P, T)`, que regrese
**solo las raíces reales**, en orden creciente. Usen
`raices_por_deflacion` y descarten las raíces con parte imaginaria no
despreciable (piensen qué quiere decir "despreciable": comparen
con el valor absoluto de la raíz).

**2b.** Impriman las raíces a $T = 150$ K y $P = 10$ atm, y a
$T = 300$ K y $P = 10$ atm (comparen esta última con el gas ideal,
$v = RT/P$). Luego, para los mismos dos casos, impriman lo que da
`raices_companera` con los mismos coeficientes.

**2c.** Escriban `punto_critico()`, que regrese la tupla
$`(T_c, P_c, v_c)`$ con

```math
T_c = \frac{8a}{27Rb}, \qquad P_c = \frac{a}{27b^2}, \qquad v_c = 3b.
```

En el punto crítico, la cúbica tiene una **raíz triple** en
$`v = v_c`$. A $`T = T_c`$, cambien la presión a
$`P = P_c(1 + \delta)`$ con $`\delta = 10^{-9}, \pm 10^{-6}, 10^{-3}`$, y
para cada una impriman cuánto se alejan las raíces (todas, también las
complejas) de $`v_c`$, en relación con $`v_c`$, junto a
$`|\delta|^{1/3}`$. Hagan lo mismo con $\delta = 0$.

**Preguntas.**

1. A 150 K, ¿cuál raíz corresponde al líquido y cuál al gas? La de en
   medio no es un estado físico: ¿por qué? (Piensen en el signo de
   $`\partial P / \partial v`$.)
2. A 300 K, ¿qué regresó `raices_companera`? ¿Les avisó que algo
   estaba mal? Expliquen qué pasó usando las condiciones de
   `metodo_qr`. Moraleja: ¿cuándo se puede usar la matriz compañera?
3. En el punto crítico, ¿cómo se compara el cambio en las raíces con
   $`|\delta|^{1/3}`$? Expliquen por qué, con un argumento como el de
   las notas para la raíz doble de $`x^2 - 4x + 4`$ (aquí,
   $`p(v) \approx P_c (v - v_c)^3`$ cerca de $`v_c`$). ¿Por qué con
   $\delta = 0$ las raíces tampoco salen exactamente en $`v_c`$, y por
   qué el error es del orden de $`\epsilon_m^{1/3}`$?

## Ejercicio 3 — El punto de Lagrange L1

Dos cuerpos de masas $`M_1 > M_2`$ giran uno alrededor del otro,
separados por una distancia $D$. Entre los dos hay un punto, L1, en el
que un tercer cuerpo pequeño (una nave) gira junto con ellos sin
acercarse ni alejarse de ninguno: las dos atracciones gravitacionales
y la fuerza centrífuga se cancelan en el marco que gira. Si
$`\mu = M_2/(M_1 + M_2)`$ y $`x = r/D`$, donde $r$ es la distancia de
L1 al cuerpo menor, $x$ es raíz de la **quíntica de Euler**:

```math
x^5 - (3 - \mu)\,x^4 + (3 - 2\mu)\,x^3 - \mu\,x^2 + 2\mu\,x - \mu = 0.
```

**3a.** Escriban `coeficientes_l1(mu)`, que regrese
`[c0, c1, ..., c5]`, y `distancia_l1(mu)`, que regrese la única raíz
real entre 0 y 1, usando `raices_por_deflacion`.

**3b.** En el bloque principal, impriman las cinco raíces y la
distancia a L1, en km, para:

- Tierra-Luna: $`\mu = 0.01215`$, $`D = 384\,400`$ km;
- Sol-Tierra: $`\mu = 3.003 \times 10^{-6}`$, $`D = 1.496 \times 10^{8}`$ km.

Comparen con la aproximación de Hill, $`x \approx (\mu/3)^{1/3}`$, e
impriman su error relativo.

**3c (opcional).** Deduzcan la quíntica. Pongan el origen en el centro
de masa, con el cuerpo mayor en $`-\mu D`$ y el menor en
$`(1 - \mu)D`$, escriban el equilibrio de fuerzas en el marco que gira
con $`\omega^2 = G(M_1 + M_2)/D^3`$ para un punto entre los dos, y
multipliquen por los denominadores.

**Preguntas.**

1. ¿Por qué aquí no sirve `raices_companera`?
2. ¿Por qué la aproximación de Hill es mucho mejor para Sol-Tierra que
   para Tierra-Luna? (Piensen en qué se supone chico.)
3. ¿Las otras cuatro raíces tienen algún significado físico?

## Ejercicio 4 — Modos normales de una cadena de masas y resortes

$N$ masas iguales $m$ están unidas en línea por $N + 1$ resortes
iguales de constante $k$, con los extremos fijos a dos paredes. Si
$`u_i`$ es el desplazamiento de la masa $i$, las ecuaciones de
movimiento son $`m\ddot{u}_i = k(u_{i+1} - 2u_i + u_{i-1})`$ (con
$`u_{-1} = u_N = 0`$). Buscando soluciones
$`u_i = A_i \cos(\omega t)`$ se llega al problema de eigenvalores

```math
K\mathbf{A} = \lambda\mathbf{A}, \qquad \lambda = \frac{m\omega^2}{k},
```

donde $K$ es la matriz de $N \times N$ con 2 en la diagonal, $-1$
arriba y abajo de ella, y ceros en lo demás. Las frecuencias de los
modos normales son $`\omega = \sqrt{k\lambda/m}`$, y el resultado
exacto es

```math
\lambda_j = 2 - 2\cos\left(\frac{j\pi}{N + 1}\right), \qquad j = 1, 2, \ldots, N.
```

En las notas convertimos un polinomio en un problema de eigenvalores
(la matriz compañera). Aquí hacemos lo contrario: el polinomio
característico $`D_N(\lambda) = \det(K - \lambda I)`$ cumple (desarrollando
el determinante por el último renglón) la recurrencia

```math
D_0 = 1, \qquad D_1 = 2 - \lambda, \qquad D_j = (2 - \lambda)\, D_{j-1} - D_{j-2},
```

así que se puede **evaluar** sin coeficientes, como Legendre.

**4a.** Escriban `polinomio_cadena(N, lam)`, que regrese
$`D_N(\lambda)`$ con la recurrencia, y `matriz_cadena(N)`, que regrese
$K$ como `Matrix`.

**4b.** Escriban `eigenvalores_cadena(N)`, que regrese las $N$ raíces
de $`D_N`$ en orden creciente. Todas están en $(0, 4)$: búsquenlas con
una malla de cambios de signo (como `tabular` en `motivacion.py`) y
`ridders` en cada intervalo. Dos cuidados:

- Las raíces de los extremos están separadas por
  $`\approx \pi^2/(N + 1)^2`$, así que la malla tiene que ser más fina
  que eso.
- Si $N$ es impar, $\lambda = 2$ es raíz exacta. ¿Qué pasa si la malla
  cae exactamente ahí? Prueben con $N = 9$ y con una malla de 400
  pasos, y arréglenlo.

En el bloque principal, para $N = 10$ y $N = 25$, comparen con la
fórmula exacta y con `metodo_qr(matriz_cadena(N))` (con suficientes
iteraciones: ¿cuántas?).

**4c.** Escriban `coeficientes_cadena(N)`, que regrese
`[c0, c1, ..., cN]` de $`D_N(\lambda)`$ (la recurrencia aplicada a
listas). Para $N = 10, 20, 40$, impriman el coeficiente más grande en
valor absoluto, el mayor $`|D_N(\lambda_j)|`$ en los eigenvalores
exactos evaluado con la recurrencia y con `horner` y los coeficientes,
y cuántos cambios de signo encuentra la malla de 4b si se usa `horner`.

**Preguntas.**

1. ¿Cuál es la frecuencia más baja, $`\omega_1`$, para $N$ grande?
   Comparen con $`\lambda_1 \approx (\pi/(N+1))^2`$ y relaciónenlo con
   una cuerda continua de longitud $`L = (N+1)\,a`$.
2. ¿Qué método fue más preciso para $N = 25$: la recurrencia con
   Ridders o `metodo_qr`? ¿Cuál fue más rápido? ¿Por qué `metodo_qr`
   necesita tantas iteraciones?
3. ¿Desde qué $N$ deja de servir evaluar con coeficientes? Relaciónenlo
   con el tamaño de los coeficientes y con lo que vimos para Legendre.

## Cómo revisar su trabajo

Hay un script de pruebas en
[`pruebas_practica_05.py`](pruebas_practica_05.py). Córranlo desde la
raíz del repositorio, con el entorno virtual activado:

```bash
python3 practicas/practica5/pruebas_practica_05.py
```

Revisa:

- **Ejercicio 1:** `hermite` contra $`H_3`$ y $`H_4`$ escritos a mano;
  que las cotas contengan a las raíces; las raíces de `raices_hermite`
  para $n = 1, 5, 6, 20, 21$ (ordenadas); que con $n = 25$ se levante
  `ValueError`; y `coeficientes_hermite`.
- **Ejercicio 2:** los coeficientes de la cúbica, los volúmenes en un
  caso con tres raíces reales y en dos con una sola, y el punto
  crítico.
- **Ejercicio 3:** los coeficientes de la quíntica y la distancia a L1
  para Tierra-Luna y Sol-Tierra.
- **Ejercicio 4:** `polinomio_cadena` contra $`D_1`$ y $`D_3`$,
  `matriz_cadena`, `eigenvalores_cadena` para $N$ par e impar, y
  `coeficientes_cadena`.
- Que `polinomios_fisica.py` corra completo sin errores.

Mientras el archivo o una función no existan, sus pruebas aparecen como
`skipped`, con un mensaje que dice qué falta. Como en las prácticas
anteriores, los mensajes no dicen el valor esperado ni el obtenido.

No revisa las tablas que imprime el bloque principal, las respuestas a
las preguntas, ni el 3c: esas partes se revisan a mano.

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
