#!/usr/bin/env python3
"""Euler, los dos Runge-Kutta de segundo orden y RK4 con la ecuación de
Riccati (ec. 8.71 de [1]):

    y'(x) = -30/(1 - x^2) + 2x/(1 - x^2) y(x) - y(x)^2,   y(0.05) = 19.53

cuya solución exacta es y(x) = P5'(x)/P5(x), con P5 el polinomio de
Legendre de grado 5 (ver README.md, sección "Implementación: una
ecuación de Riccati").

Ver README.md, secciones "Métodos de Runge-Kutta de segundo orden" y
"Runge-Kutta de cuarto orden". Los métodos viven en fiscomp/edos.py.
Este script:

1. Resuelve la ecuación con los cuatro métodos y n = 12 puntos, y
   guarda los datos de la figura en datos/ (ver graficar_riccati.gp).
2. Mide el error en x = 0.49 contra n, estima el orden de cada método
   y guarda los datos (ver graficar_convergencia.gp).
3. Compara cuántas evaluaciones de f necesita cada método para un
   error dado.
4. Comprueba que, si f no depende de y, RK4 es la regla de Simpson.
5. Compara el factor por paso de RK4 con e^(mu h) en la ecuación de
   prueba.
"""

from pathlib import Path

from fiscomp.edos import euler, punto_medio_explicito, rk4, trapecio_explicito
from fiscomp.funciones_especiales import exponencial, ln, raiz_cuadrada
from fiscomp.integrales import simpson
from fiscomp.polinomios import legendre

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"
A, B = 0.05, 0.49


def f(x, y):
    """El lado derecho de la ecuación de Riccati (ec. 8.71 de [1])."""
    return -30 / (1 - x**2) + 2 * x / (1 - x**2) * y - y**2


def exacta(x):
    """La solución exacta, y(x) = P5'(x) / P5(x)."""
    p, p_prima = legendre(5, x)
    return p_prima / p


METODOS = (euler, punto_medio_explicito, trapecio_explicito, rk4)
# Evaluaciones de f por paso de cada método.
EVALUACIONES_POR_PASO = {euler: 1, punto_medio_explicito: 2, trapecio_explicito: 2, rk4: 4}
NOMBRES = {euler: "Euler", punto_medio_explicito: "punto medio",
           trapecio_explicito: "trapecio", rk4: "RK4"}

###############################################
# 1. Los cuatro métodos con n = 12
###############################################

print("--- 1. La ecuación de Riccati con n = 12 puntos ---")
print(f"El valor inicial de [1], 19.53, es y(0.05) = {exacta(A):.10f} redondeado.")
n = 12
resultados = {metodo: metodo(f, A, B, n, 19.53) for metodo in METODOS}
xs = resultados[euler][0]
print(f"{'x_j':>6} {'exacta':>11}" + "".join(f" {NOMBRES[m]:>11}" for m in METODOS))
for j, x in enumerate(xs):
    renglon = f"{x:6.3f} {exacta(x):11.5f}"
    for metodo in METODOS:
        renglon += f" {resultados[metodo][1][j]:11.5f}"
    print(renglon)

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "riccati.dat", "w") as archivo:
    archivo.write("# exacta: x  y\n")
    for j in range(441):
        x = A + j * (B - A) / 440
        archivo.write(f"{x:.6f} {exacta(x):.10e}\n")
    for metodo in METODOS:
        archivo.write(f"\n\n# {NOMBRES[metodo]}, n = {n}: x  y\n")
        for x, y in zip(*resultados[metodo]):
            archivo.write(f"{x:.6f} {y:.10e}\n")
print(f"Datos de la figura guardados en {CARPETA_DATOS.name}/riccati.dat")

###############################################
# 2. El error en x = b contra n
###############################################

print("\n--- 2. Error en x = 0.49 contra n (valor inicial exacto) ---")
print("Al duplicar los paneles (n -> 2n - 1), el orden se estima como")
print("p = log2(E_viejo / E_nuevo).")
y_a = exacta(A)
y_b = exacta(B)
lista_n = [12]
while lista_n[-1] < 12000:
    lista_n.append(2 * lista_n[-1] - 1)

errores = {metodo: [] for metodo in METODOS}
for metodo in METODOS:
    for n in lista_n:
        xs, ys = metodo(f, A, B, n, y_a)
        errores[metodo].append(y_b - ys[-1])

for metodo in METODOS:
    print(f"\n{NOMBRES[metodo]}:")
    print(f"{'n':>7} {'E':>14} {'p':>7}")
    for i, n in enumerate(lista_n):
        renglon = f"{n:7d} {errores[metodo][i]:14.6e}"
        if i > 0:
            p = ln(abs(errores[metodo][i - 1] / errores[metodo][i])) / ln(2.0)
            renglon += f" {p:7.3f}"
        print(renglon)

with open(CARPETA_DATOS / "convergencia_riccati.dat", "w") as archivo:
    archivo.write("# n  h  |E| Euler  |E| punto medio  |E| trapecio  |E| RK4\n")
    for i, n in enumerate(lista_n):
        h = (B - A) / (n - 1)
        renglon = f"{n:7d} {h:.6e}"
        for metodo in METODOS:
            renglon += f" {abs(errores[metodo][i]):.6e}"
        archivo.write(renglon + "\n")
print(f"\nDatos guardados en {CARPETA_DATOS.name}/convergencia_riccati.dat")

###############################################
# 3. ¿Cuánto cuesta un error dado?
###############################################

print("\n--- 3. Evaluaciones de f para llegar a |E| < 1e-3 ---")
for metodo in METODOS:
    for i, n in enumerate(lista_n):
        if abs(errores[metodo][i]) < 1e-3:
            evaluaciones = EVALUACIONES_POR_PASO[metodo] * (n - 1)
            print(f"{NOMBRES[metodo]:<12} n = {n:6d}   evaluaciones = {evaluaciones:6d}"
                  f"   |E| = {abs(errores[metodo][i]):.2e}")
            break
    else:
        # El for terminó sin break: ninguna n alcanzó.
        print(f"{NOMBRES[metodo]:<12} no llega ni con n = {lista_n[-1]}"
              f" (|E| = {abs(errores[metodo][-1]):.2e})")

###############################################
# 4. Si f no depende de y, RK4 es Simpson
###############################################

print("\n--- 4. y' = 1/sqrt(x^2 + 1), y(0) = 0: y(1) = ln(1 + sqrt(2)) ---")
print("RK4 con n puntos evalúa f en los extremos y en los puntos medios de")
print("n - 1 paneles: es Simpson con 2n - 1 puntos.")


def g(x):
    """El integrando del potencial de la varilla (unidad 12)."""
    return 1 / raiz_cuadrada(x**2 + 1)


exacto = ln(1 + raiz_cuadrada(2.0))
print(f"{'n':>4} {'RK4':>20} {'Simpson (2n - 1)':>20} {'diferencia':>11} {'E de RK4':>11}")
for n in (2, 3, 5, 11, 21):
    valor_rk4 = rk4(lambda x, y: g(x), 0.0, 1.0, n, 0.0)[1][-1]
    valor_simpson = simpson(g, 0.0, 1.0, 2 * n - 1)
    print(f"{n:4d} {valor_rk4:20.16f} {valor_simpson:20.16f}"
          f" {valor_rk4 - valor_simpson:11.1e} {exacto - valor_rk4:11.2e}")

###############################################
# 5. RK4 con la ecuación de prueba
###############################################

print("\n--- 5. Factor por paso y_{j+1}/y_j de RK4 con y' = mu y ---")
print("Debe ser 1 + z + z^2/2 + z^3/6 + z^4/24, con z = mu h; la diferencia")
print("con e^z debe ser ~ z^5/120 (error local O(h^5)).")
print(f"{'z':>6} {'factor RK4':>18} {'e^z':>18} {'e^z - factor':>13} {'z^5/120':>11}")
for z in (0.4, 0.2, 0.1, 0.05, -0.1):
    # Un solo paso de RK4 desde y = 1, con mu = z y h = 1.
    factor = rk4(lambda x, y: z * y, 0.0, 1.0, 2, 1.0)[1][-1]
    print(f"{z:6.2f} {factor:18.15f} {exponencial(z):18.15f}"
          f" {exponencial(z) - factor:13.4e} {z**5 / 120:11.4e}")
