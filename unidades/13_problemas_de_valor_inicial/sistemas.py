#!/usr/bin/env python3
"""Sistemas de ecuaciones diferenciales con VectorND.

Ver README.md, sección "Ecuaciones diferenciales simultáneas". Los
métodos viven en fiscomp/edos.py y funcionan igual con un float que con
un VectorND (fiscomp/vectores.py). Este script:

1. Resuelve con RK4 la ecuación de Legendre de grado 5, una ecuación de
   segundo orden escrita como un sistema de dos de primer orden
   (ec. 8.92 de [1]), y la compara con P5 y P5' de
   fiscomp/polinomios.py.
2. Mide el orden de RK4 con el sistema.
3. Calcula los eigenvalores de la matriz del sistema rígido de la
   ec. 8.102 de [1] con el método QR (unidad 10).
4. Aplica Euler hacia adelante a ese sistema con h justo debajo y justo
   arriba del umbral de estabilidad h = 2/100.
"""

from fiscomp.algebra_lineal import metodo_qr
from fiscomp.edos import euler, rk4
from fiscomp.funciones_especiales import exponencial, ln
from fiscomp.matrices import Matrix
from fiscomp.polinomios import legendre
from fiscomp.vectores import VectorND

###############################################
# 1. La ecuación de Legendre como sistema
###############################################


def f_legendre(x, y):
    """El sistema de la ec. 8.92 de [1]: y = (w, w'), con

        w'' = -30/(1 - x^2) w + 2x/(1 - x^2) w'

    escrito como y0' = y1, y1' = -30/(1 - x^2) y0 + 2x/(1 - x^2) y1.
    Recibe y regresa un VectorND de dos componentes.
    """
    y0, y1 = y[0], y[1]
    f0 = y1
    f1 = -30 / (1 - x**2) * y0 + 2 * x / (1 - x**2) * y1
    return VectorND([f0, f1])


A, B = 0.05, 0.49
p_a, p_prima_a = legendre(5, A)
print("--- 1. La ecuación de Legendre (l = 5) como sistema, con RK4 ---")
print(f"Valores iniciales: w(0.05) = P5(0.05) = {p_a}, w'(0.05) = P5'(0.05) = {p_prima_a}")
n = 12
xs, ys = rk4(f_legendre, A, B, n, VectorND([p_a, p_prima_a]))
print(f"\nn = {n}:")
print(f"{'x_j':>6} {'w_j':>12} {'P5(x_j)':>12} {'error':>10} {'w_j prima':>12} {'P5prima(x_j)':>13} {'error':>10}")
for x, y in zip(xs, ys):
    p, p_prima = legendre(5, x)
    print(f"{x:6.3f} {y[0]:12.8f} {p:12.8f} {p - y[0]:10.2e}"
          f" {y[1]:12.8f} {p_prima:13.8f} {p_prima - y[1]:10.2e}")

###############################################
# 2. El orden de RK4 con el sistema
###############################################

print("\n--- 2. Error máximo de w_j en la malla contra n ---")
print(f"{'n':>6} {'error':>12} {'p':>7}")
error_anterior = None
for n in (12, 23, 45, 89, 177, 353):
    xs, ys = rk4(f_legendre, A, B, n, VectorND([p_a, p_prima_a]))
    error = max(abs(legendre(5, x)[0] - y[0]) for x, y in zip(xs, ys))
    renglon = f"{n:6d} {error:12.4e}"
    if error_anterior is not None:
        renglon += f" {ln(error_anterior / error) / ln(2.0):7.3f}"
    print(renglon)
    error_anterior = error

###############################################
# 3. Un sistema rígido: los eigenvalores
###############################################

print("\n--- 3. El sistema y' = M y de la ec. 8.102 de [1] ---")
M = Matrix([[98.0, 198.0], [-99.0, -199.0]])
print("M =")
print(M)
eigenvalores = metodo_qr(M, kmax=50)
print("Eigenvalores con el método QR:", [round(lam, 10) for lam in eigenvalores])
print("(los exactos son -100 y -1: la solución tiene e^(-100x) y e^(-x))")


def f_rigido(x, y):
    """y' = M y, con M la matriz de la ec. 8.102 de [1]."""
    return VectorND([98 * y[0] + 198 * y[1], -99 * y[0] - 199 * y[1]])


def exacta_rigido(x):
    """La solución exacta con y(0) = (1, 0) (ec. 8.103 de [1])."""
    return VectorND([2 * exponencial(-x) - exponencial(-100 * x),
                     -exponencial(-x) + exponencial(-100 * x)])


###############################################
# 4. Euler hacia adelante alrededor del umbral
###############################################

print("\n--- 4. Euler hacia adelante con el sistema rígido, en [0, 2] ---")
print("Umbral: h < 2/|lambda_0| = 2/100 = 0.02, aunque e^(-100x) ya no")
print("importa después de x ~ 0.1.")
print(f"{'n':>5} {'h':>9} {'1 + h lambda_0':>15} {'y0 en x = 2':>14} {'exacto':>10}")
exacto = exacta_rigido(2.0)
for n in (21, 51, 96, 101, 106, 201, 2001):
    h = 2.0 / (n - 1)
    xs, ys = euler(f_rigido, 0.0, 2.0, n, VectorND([1.0, 0.0]))
    print(f"{n:5d} {h:9.5f} {1 - 100 * h:15.3f} {ys[-1][0]:14.6e} {exacto[0]:10.6f}")
print("Con h > 0.02 la componente e^(-100x) crece en vez de decaer.")
