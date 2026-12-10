# Monte Carlo cuántico variacional

Este proyecto se basa en la sección 7.8 de [1] (códigos 7.6 y 7.7 y
problemas 7.45 a 7.52). Calcula una cota superior de la energía del
estado base de cuatro partículas que interactúan, evaluando integrales
en 12 dimensiones con el algoritmo de Metropolis de la
[unidad 14](../../unidades/14_monte_carlo/), sin NumPy. Reutiliza la
idea de energía local del proyecto
[`energia_cinetica_local`](../energia_cinetica_local/).

## La física

### El hamiltoniano

Tenemos $`n_p`$ partículas de masa $m$ en $`n_d`$ dimensiones (aquí
$`n_p = 4`$, $`n_d = 3`$), en un oscilador armónico **anisotrópico**
(con frecuencias $`\omega_x`$, $`\omega_y`$, $`\omega_z`$ distintas) y
con una interacción gaussiana entre cada par:

```math
\hat{H} = -\frac{\hbar^2}{2m}\sum_{j=0}^{3}\nabla_j^2
+ \frac{1}{2} m \sum_{j=0}^{3}\left(\omega_x^2 x_j^2 + \omega_y^2 y_j^2 + \omega_z^2 z_j^2\right)
+ g\sum_{j<k} e^{-|\mathbf{r}_j - \mathbf{r}_k|^2}.
```

El primer término es la energía cinética; el segundo, la trampa
armónica que siente cada partícula por separado; el tercero, la
interacción entre pares. Con $g > 0$ las partículas se **repelen**, y
más entre más cerca están. La condición $j < k$ evita contar dos veces
cada par. Usamos $\hbar = m = 1$, $`\omega_x = 1`$, $`\omega_y = 2`$,
$`\omega_z = 3`$ (las energías quedan en unidades de
$`\hbar\omega_x`$) y una interacción fuerte, $g = 3$.

Sin interacción ($`g = 0`$) son cuatro osciladores independientes y
cada dirección aporta $`\frac{1}{2}\hbar\omega`$ en el estado base:
cada partícula tiene $`\frac{1}{2}(1 + 2 + 3) = 3`$ y el total es
$`E_0 = 12`$. Con $g = 3$ no hay solución analítica.

### La función de onda de prueba

Las partículas no tienen espín (son bosones, o partículas
distinguibles), así que todas pueden estar en el mismo estado de una
partícula. Inspirados en el caso $g = 0$, usamos el estado base del
oscilador en cada dirección, con un **parámetro variacional** $\alpha$
en el exponente:

```math
\psi_T(\mathbf{x}) = \prod_{j=0}^{3}\ \prod_{l \in \{x,y,z\}} e^{-\alpha\omega_l (r_j)_l^2/2}
= \exp\left(-\frac{\alpha}{2}\sum_{j=0}^{3}\sum_{l} \omega_l (r_j)_l^2\right).
```

Con $\alpha = 1$ es la solución exacta sin interacción. La repulsión
tiende a separar a las partículas, así que esperamos que el mejor
$\alpha$ sea menor que 1 (una gaussiana más ancha).

Las 12 coordenadas se juntan en un solo vector, el **caminante**
(ec. 7.223 de [1]):

```math
\mathbf{x} = \left(x_0, y_0, z_0, x_1, y_1, z_1, \ldots, z_3\right).
```

### La energía local

Como en el proyecto `energia_cinetica_local`, se define la **energía
local**

```math
E_L(\mathbf{x}) = \frac{\hat{H}\psi_T(\mathbf{x})}{\psi_T(\mathbf{x})}
= -\frac{\hbar^2}{2m}\sum_{i} \frac{1}{\psi_T}\frac{\partial^2 \psi_T}{\partial x_i^2} + V(\mathbf{x}),
```

donde la suma es sobre las 12 coordenadas. La parte potencial es
simplemente $V(\mathbf{x})$, porque $V$ multiplica a $`\psi_T`$ y se
cancela. Es "local" porque depende de dónde están las partículas. Si
$`\psi_T`$ fuera una eigenfunción, $`E_L`$ sería la misma constante en
todas partes (la energía); como no lo es, fluctúa.

### El principio variacional

Si $`|u_n\rangle`$ son los eigenestados (desconocidos) de $\hat{H}$,
con energías $`E_0 \le E_1 \le \cdots`$, cualquier estado se puede
escribir como $`|\psi_T\rangle = \sum_n \gamma_n |u_n\rangle`$, y
entonces la **energía variacional** es

```math
E_V = \frac{\langle\psi_T|\hat{H}|\psi_T\rangle}{\langle\psi_T|\psi_T\rangle}
= \frac{\sum_n |\gamma_n|^2 E_n}{\sum_n |\gamma_n|^2}
= E_0 + \frac{\sum_{n \ge 1} |\gamma_n|^2 (E_n - E_0)}{\sum_n |\gamma_n|^2} \ge E_0.
```

Este es el **principio de Rayleigh–Ritz**: el valor esperado de
$\hat{H}$ con cualquier función de prueba es una **cota superior** de la
energía del estado base. (Es el mismo cociente de Rayleigh de la
unidad 10, ahora en un espacio de funciones.) Así que la estrategia es
calcular $`E_V(\alpha)`$ y buscar el $\alpha$ que la minimiza: entre
más baja, mejor.

### Monte Carlo variacional

Escribiendo los productos internos como integrales,

```math
E_V = \frac{\int |\psi_T(\mathbf{x})|^2\, E_L(\mathbf{x})\, d^{12}x}{\int |\psi_T(\mathbf{x}')|^2\, d^{12}x'}
= \int w(\mathbf{x})\, E_L(\mathbf{x})\, d^{12}x,
\qquad
w(\mathbf{x}) = \frac{|\psi_T(\mathbf{x})|^2}{\int |\psi_T(\mathbf{x}')|^2\, d^{12}x'}.
```

Es exactamente la forma $`\int w f\, d^d x`$ de la unidad 14, con
$`f = E_L`$. Entonces

```math
E_V \approx \frac{1}{y}\sum_{i=0}^{y-1} E_L(\mathbf{X}_i) \pm \sqrt{\frac{\overline{E_L^2} - \overline{E_L}^2}{y-1}},
```

con los $`\mathbf{X}_i`$ distribuidos según $`|\psi_T|^2`$, que se
producen con el algoritmo de Metropolis. Y Metropolis solo necesita el
cociente $`|\psi_T(\mathbf{Y})|^2 / |\psi_T(\mathbf{X})|^2`$: la
normalización (otra integral en 12 dimensiones) **nunca hace falta**.
A esto se le llama **Monte Carlo variacional** (VMC).

## La programación

### `energia_local.py`

El caminante es una lista de 12 floats; la componente $l$ de la
partícula $j$ es `x[j * n_d + l]`, con `n_d = len(omegas)`.

- `psi(alfa, omegas, x)` y `densidad(alfa, omegas, x)` calculan
  $`\psi_T`$ y $`|\psi_T|^2`$ (con una sola exponencial cada una).
- `energia_cinetica(alfa, omegas, x, h)` aproxima cada segunda derivada
  con `diff2_central` de `fiscomp/derivadas.py`, como en el proyecto
  `energia_cinetica_local`, con un adaptador `psi_de_xi(t)` que cambia
  solo la coordenada `i`. **No usa la forma de `psi`**: si se cambia la
  función de onda, sigue funcionando. Usa `h = 0.02`, porque
  `diff2_central` evalúa en $x \pm h/2$: equivale al paso $\pm 0.01$
  del código 7.6 de [1].
- `energia_cinetica_exacta(alfa, omegas, x)` es la fórmula analítica
  para la gaussiana (problema 7.49 de [1]):
  $`T_L = \sum_i \frac{1}{2}\alpha\omega_i(1 - \alpha\omega_i x_i^2)`$.
  Sirve para comprobar la otra.
- `energia_potencial(omegas, x, intensidad)` suma el oscilador y la
  interacción entre pares (con los dos ciclos `k = 1, ..., n_p - 1`,
  `j = 0, ..., k - 1`, que recorren cada par $j < k$ una vez). No
  depende de $\alpha$.
- `energia_local(alfa, omegas, x, intensidad)` es la suma.

Corriéndolo solo, evalúa la configuración de prueba de [1]
(coordenadas $1, 1/2, \ldots, 1/12$, sin ningún significado físico):

```
Cinética local (diferencias finitas): 6.5208149652
Cinética local (exacta):              6.5210261174
Potencial local:                      14.4631715792
```

y, sin interacción y con $\alpha = 1$, $`E_L = 11.9994839168`$ (el
valor de [1]), en vez de 12: la diferencia es el error de truncamiento
de la segunda derivada, $`O(h^2)`$.

### `vmc.py`

`vmc(n_particulas, omegas, alfa, theta, n_medidas, cada, intensidad,
semilla)` es corta porque todo el trabajo lo hace `metropolis` de
`fiscomp/montecarlo.py`: solo define las funciones `w(x)` y `e_l(x)`
(que "fijan" $\alpha$, las frecuencias y $`g`$), elige una configuración
inicial al azar en $`[-1, 1)^{12}`$ y llama a

```python
metropolis(e_l, w, x0, theta, n_medidas, cada, semilla)
```

Los valores por defecto son los de [1]: $`y = 10^4`$ medidas, una cada
$`n_m = 100`$ pasos (un millón de pasos en total) y $\theta = 0.8$.
En Python puro tarda unos 10 segundos por valor de $\alpha$.

Cada paso mueve **las cuatro partículas a la vez** (las 12
coordenadas). Otra opción es mover una partícula por paso; en sistemas
grandes suele ser más eficiente.

## Resultados

**Sin interacción, $\alpha = 1$.** $`E_V = 11.999823 \pm 6 \times 10^{-6}`$:
la barra es casi cero, porque con la función de onda exacta la energía
local es la misma en todas partes. Es la mejor prueba de que todo está
bien conectado.

**Con interacción, $\alpha = 0.6$.** $`E_V = 17.250 \pm 0.024`$, con
22.7% de pasos aceptados. En [1] el resultado es $17.30 \pm 0.02$.
¿Hay un error? Corriendo con otras semillas se obtiene 17.248, 17.262,
17.223 y 17.236 (y el código de [1], con NumPy, da 17.265, 17.246 y
17.201 con otras tres semillas): el 17.30 de [1] es simplemente una
fluctuación de dos barras hacia arriba. Así es Monte Carlo: **dos
cálculos con semillas distintas no dan lo mismo, y no tienen por qué**;
lo que debe coincidir es el resultado dentro de sus barras.

**Correlaciones.** La figura de la izquierda de `graficar_vmc.gp`
muestra 1000 energías locales consecutivas (midiendo en cada paso): se
ven "escalones" de puntos casi iguales, porque el caminante cambia
poco de un paso al siguiente (o no cambia, si el paso se rechaza). Por
eso se mide cada 100 pasos.

**El barrido en $\alpha$** (figura de la derecha). Se ajusta
$`\theta = 0.8\sqrt{0.6/\alpha}`$, porque el ancho de
$`|\psi_T|^2`$ va como $`1/\sqrt{\alpha}`$; así la aceptación se queda
en 22.7% para todos los $\alpha$:

| $\alpha$ | $`E_V`$ |
|---------:|--------:|
| 0.4  | $`19.894 \pm 0.049`$ |
| 0.5  | $`18.040 \pm 0.033`$ |
| 0.6  | $`17.232 \pm 0.024`$ |
| 0.7  | $`16.956 \pm 0.019`$ |
| 0.75 | $`16.993 \pm 0.019`$ |
| 0.8  | $`17.032 \pm 0.019`$ |
| 0.9  | $`17.296 \pm 0.022`$ |
| 1.0  | $`17.676 \pm 0.025`$ |
| 1.1  | $`18.243 \pm 0.029`$ |
| 1.2  | $`18.754 \pm 0.033`$ |

El mínimo está cerca de $\alpha \approx 0.7$–$0.75$, con
$`E_V \approx 16.96`$: unas 0.7 unidades menos que con la gaussiana del
oscilador ($`\alpha = 1`$). Como dijimos, la repulsión ensancha la
función de onda. Por el principio variacional, **la energía del estado
base es a lo más 16.96**: es una cota, no el valor exacto. Para
mejorarla hay que mejorar la función de prueba.

Lo notable: es un problema de cuatro partículas que interactúan
fuertemente, que no se resuelve a mano, y lo atacamos con integrales en
12 dimensiones, donde cualquier malla sería imposible (con solo 10
puntos por variable serían $`10^{12}`$ evaluaciones).

## Archivos

- [`energia_local.py`](energia_local.py): `psi`, `densidad`,
  `energia_cinetica`, `energia_cinetica_exacta`, `energia_potencial` y
  `energia_local`. Corriéndolo solo, evalúa la configuración de prueba.
- [`vmc.py`](vmc.py): `vmc` y el programa principal (la prueba sin
  interacción, $\alpha = 0.6$, las energías consecutivas y el barrido
  en $\alpha$, que guarda los datos en `datos/`). Tarda un minuto y
  medio.
- [`graficar_vmc.gp`](graficar_vmc.gp): las dos gráficas de la Fig. 7.8
  de [1].

## Cómo correrlo

Con el entorno virtual activado (ver
[`recursos/notas_entorno_virtual.md`](../../recursos/notas_entorno_virtual.md)),
desde esta carpeta:

```bash
python3 energia_local.py
python3 vmc.py
gnuplot graficar_vmc.gp
```

## Para explorar

1. **¿Cuánto aporta cada término?** Modifiquen `vmc` para promediar
   por separado la energía cinética, la del oscilador y la de la
   interacción (problema 7.48 de [1]). ¿Cuál cambia más con $\alpha$?
   ¿Por qué al bajar $\alpha$ baja la interacción pero sube la del
   oscilador?
2. **Derivadas exactas.** Cambien `energia_cinetica` por
   `energia_cinetica_exacta` en `energia_local` (problema 7.49 de [1]).
   ¿Cuánto más rápido corre? ¿Cambia $`E_V`$ más que su barra?
3. **El tamaño del paso.** Con $\alpha = 0.7$, prueben
   $\theta = 0.1, 0.3, 0.8, 2, 5$. ¿Cómo cambia la aceptación? ¿Y la
   barra? Midan en cada paso y calculen el tiempo de autocorrelación
   $\tau$ de $`E_L`$ como en la unidad 14 (problema 7.46 de [1]).
   ¿Bastan 100 pasos entre medidas?
4. **Mejor función de prueba.** Usen un parámetro distinto en cada
   dirección, $`\alpha_x`$, $`\alpha_y`$, $`\alpha_z`$ (problema 7.52
   de [1]). ¿Baja el mínimo de $`E_V`$? Para buscar el mínimo de una
   función con ruido no basta comparar valores: hay que tomar en cuenta
   las barras.
5. **Otros sistemas.** El código no supone nada sobre $`n_p`$ ni
   $`n_d`$. Prueben con 11 partículas en 2 dimensiones, o con $g < 0$
   (atracción). ¿Qué esperan para el $\alpha$ óptimo con atracción?
6. **El caso exacto.** Comprueben que con $g = 0$ el mínimo de
   $`E_V(\alpha)`$ está en $\alpha = 1$ y que solo ahí la barra es cero
   (problema 7.45 de [1]: si $`E_V = E_0`$, la función de prueba es la
   del estado base).

## Referencias

[1] A. Gezerlis, *Numerical Methods in Physics with Python*, vol. 1.
Cambridge University Press, Cambridge, UK, 2023.
