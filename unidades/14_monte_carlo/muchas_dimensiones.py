#!/usr/bin/env python3
"""Monte Carlo en muchas dimensiones y el algoritmo de Metropolis.

Ver README.md, sección "Monte Carlo en muchas dimensiones". Las
funciones viven en fiscomp/montecarlo.py. Este script:

1. Calcula el volumen de la esfera unitaria en d = 2, ..., 10
   dimensiones con ~10^5 evaluaciones: con una malla de puntos medios
   y con Monte Carlo uniforme.
2. Muestrea w(x) = e^(-x) (x >= 0) con una caminata de Metropolis que
   empieza lejos, en x0 = 30: guarda en datos/ los primeros pasos
   (termalización) y un histograma de las posiciones para compararlo
   con w (ver graficar_metropolis.gp).
3. Calcula la integral de x^2 e^(-x) de 0 a infinito (= 2) con
   Metropolis para varios tamaños de paso theta, midiendo cada 100
   pasos (problema 7.40 de [1]).
4. Calcula la función de autocorrelación C(k) de la caminata para tres
   valores de theta, el tiempo de autocorrelación T y la barra de error
   corregida; guarda C(k) en datos/ (ver graficar_autocorrelacion.gp).
"""

import itertools
from pathlib import Path

from fiscomp.funciones_especiales import PI, exponencial, raiz_cuadrada
from fiscomp.montecarlo import caminata_metropolis, media_y_error, metropolis, montecarlo_multidimensional

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"

###############################################
# 1. El volumen de la esfera en d dimensiones
###############################################


def dentro_de_la_esfera(x):
    """1 si el punto x (lista de d floats) está dentro de la esfera
    unitaria, 0 si no: integrarla sobre [-1, 1]^d da el volumen."""
    suma = 0.0
    for xi in x:
        suma += xi * xi
    return 1.0 if suma <= 1.0 else 0.0


def volumen_esfera(d: int) -> float:
    """Volumen exacto de la esfera unitaria en d dimensiones, con la
    recurrencia V_d = (2 pi / d) V_(d-2), V_0 = 1, V_1 = 2."""
    if d == 0:
        return 1.0
    if d == 1:
        return 2.0
    return 2 * PI / d * volumen_esfera(d - 2)


def punto_medio_multidimensional(f, a: float, b: float, d: int, n: int) -> float:
    """Regla del punto medio en [a, b]^d con n puntos por variable
    (n^d evaluaciones de f en total).

    itertools.product(puntos, repeat=d) recorre todas las listas de d
    elementos tomados de `puntos`: (p0, p0, ..., p0), (p0, ..., p0, p1),
    ... Es lo mismo que d ciclos for anidados, pero con d variable.
    """
    h = (b - a) / n
    puntos = [a + (i + 0.5) * h for i in range(n)]
    suma = 0.0
    for x in itertools.product(puntos, repeat=d):
        suma += f(list(x))
    return suma * h**d


print("--- 1. Volumen de la esfera unitaria con ~10^5 evaluaciones ---")
evaluaciones = 10**5
print(f"{'d':>2} {'n^d':>7} {'exacto':>8} {'malla':>8} {'error rel.':>10}"
      f" {'Monte Carlo':>18} {'error rel.':>10} {'barra rel.':>10}")
for d in range(2, 11):
    n = round(evaluaciones ** (1 / d))  # puntos por variable
    exacto = volumen_esfera(d)
    malla = punto_medio_multidimensional(dentro_de_la_esfera, -1.0, 1.0, d, n)
    valor, barra = montecarlo_multidimensional(dentro_de_la_esfera, -1.0, 1.0, d, evaluaciones)
    print(f"{d:2d} {n:3d}^{d:<2d}  {exacto:8.5f} {malla:8.5f} {abs(malla - exacto) / exacto:10.1e}"
          f" {valor:8.5f} +- {barra:6.4f} {abs(valor - exacto) / exacto:10.1e} {barra / exacto:10.1e}")
print("La malla se derrumba desde d ~ 4 (con d = 8 solo caben 4 puntos por variable);")
print("Monte Carlo sigue funcionando. Su barra relativa crece con d porque la esfera")
print("ocupa una fracción cada vez menor del cubo, pero no por la dimensión en sí.")

###############################################
# 2. Metropolis muestrea w(x) = e^(-x)
###############################################


def w_exponencial(x):
    """e^(-x) para x >= 0 y 0 para x < 0 (x es una lista de 1 float)."""
    if x[0] < 0.0:
        return 0.0
    return exponencial(-x[0])


def posicion(x):
    return x[0]


print("\n--- 2. Caminata de Metropolis con w(x) = e^(-x), desde x0 = 30 ---")
CARPETA_DATOS.mkdir(exist_ok=True)
posiciones, aceptacion = caminata_metropolis(posicion, w_exponencial, [30.0], 3.0, 300, 1)
with open(CARPETA_DATOS / "termalizacion.dat", "w") as archivo:
    archivo.write("# paso  x\n")
    for paso, x in enumerate(posiciones):
        archivo.write(f"{paso:4d} {x:.6f}\n")
print(f"Primeras posiciones: {[round(x, 2) for x in posiciones[:8]]}")
print(f"Datos guardados en {CARPETA_DATOS.name}/termalizacion.dat")

n_medidas = 10**5
posiciones, aceptacion = caminata_metropolis(posicion, w_exponencial, [30.0], 3.0, n_medidas, 10)
posiciones = posiciones[100:]  # se descartan las primeras 1000 (100 medidas): termalización
ancho, cajas = 0.25, 40  # histograma en [0, 10)
conteos = [0] * cajas
for x in posiciones:
    if x < ancho * cajas:
        conteos[int(x / ancho)] += 1
with open(CARPETA_DATOS / "histograma_metropolis.dat", "w") as archivo:
    archivo.write("# centro_de_la_caja  densidad_estimada  e^(-x)\n")
    for j in range(cajas):
        centro = (j + 0.5) * ancho
        densidad = conteos[j] / (len(posiciones) * ancho)  # área total = 1
        archivo.write(f"{centro:6.3f} {densidad:.6f} {exponencial(-centro):.6f}\n")
media, barra = media_y_error(posiciones)
print(f"Aceptación: {100 * aceptacion:.1f}%; promedio de x = {media:.4f} (exacto: 1)")
print(f"Datos guardados en {CARPETA_DATOS.name}/histograma_metropolis.dat")

###############################################
# 3. La integral de x^2 e^(-x) contra theta
###############################################


def x_cuadrada(x):
    return x[0] ** 2


print("\n--- 3. Integral de x^2 e^(-x) de 0 a infinito (exacta: 2), midiendo cada 100 pasos ---")
print(f"{'theta':>6} {'aceptación':>11} {'integral':>10} {'barra':>8} {'|error|/barra':>13}")
for theta in (0.1, 0.5, 1.0, 3.0, 10.0, 30.0):
    valor, barra, aceptacion = metropolis(x_cuadrada, w_exponencial, [1.0], theta, 10**4, 100)
    print(f"{theta:6.1f} {100 * aceptacion:10.1f}% {valor:10.5f} {barra:8.5f} {abs(valor - 2) / barra:13.1f}")
print("Con theta = 0.1 casi todo se acepta, pero la caminata apenas se mueve: las")
print("medidas siguen correlacionadas y la barra de error es falsamente pequeña.")

###############################################
# 4. Autocorrelación
###############################################


def autocorrelacion(medidas: list, k_max: int) -> list:
    """C(k) para k = 0, ..., k_max (ec. 7.267 de [1]):

        C(k) = (promedio de f_i f_(i+k) - media^2) / (promedio de f^2 - media^2).
    """
    n = len(medidas)
    media = sum(medidas) / n
    varianza = sum(f * f for f in medidas) / n - media * media
    correlaciones = []
    for k in range(k_max + 1):
        suma = 0.0
        for i in range(n - k):
            suma += medidas[i] * medidas[i + k]
        correlaciones.append((suma / (n - k) - media * media) / varianza)
    return correlaciones


print("\n--- 4. Autocorrelación de x^2 midiendo en cada paso (10^5 pasos) ---")
k_max = 100
thetas = (0.3, 3.0, 30.0)
tabla = []
print(f"{'theta':>6} {'aceptación':>11} {'C(1)':>6} {'C(10)':>6} {'C(100)':>7} {'T':>6}"
      f" {'integral':>9} {'barra':>7} {'barra x sqrt(T)':>15}")
for theta in thetas:
    medidas, aceptacion = caminata_metropolis(x_cuadrada, w_exponencial, [1.0], theta, 10**5, 1)
    correlaciones = autocorrelacion(medidas, k_max)
    tabla.append(correlaciones)
    tiempo = 1 + 2 * sum(correlaciones[1:])
    valor, barra = media_y_error(medidas)
    print(f"{theta:6.1f} {100 * aceptacion:10.1f}% {correlaciones[1]:6.3f} {correlaciones[10]:6.3f}"
          f" {correlaciones[100]:7.3f} {tiempo:6.1f} {valor:9.4f} {barra:7.4f} {barra * raiz_cuadrada(tiempo):15.4f}")
with open(CARPETA_DATOS / "autocorrelacion.dat", "w") as archivo:
    archivo.write("# k  " + "  ".join(f"C(k)_theta={theta}" for theta in thetas) + "\n")
    for k in range(k_max + 1):
        archivo.write(f"{k:4d} " + " ".join(f"{c[k]:9.5f}" for c in tabla) + "\n")
print(f"Datos guardados en {CARPETA_DATOS.name}/autocorrelacion.dat")
print("T = 1 + 2 [C(1) + ... + C(100)]: las n medidas correlacionadas valen lo que n/T")
print("independientes, y la barra real es ~sqrt(T) veces la ingenua. Con theta = 0.3,")
print("C(100) todavía es grande: T está subestimado y medir cada 100 pasos no basta.")
