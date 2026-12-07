#!/usr/bin/env python3
"""Estabilidad de RK4 y ecuaciones rígidas.

Ver README.md, sección "Rigidez". Los métodos viven en fiscomp/edos.py.
Este script:

1. Aplica RK4 y Euler hacia atrás a la ecuación de prueba y' = -20 y
   con n = 10 y n = 12 puntos.
2. Calcula el umbral de estabilidad de RK4: el z = mu h < 0 más
   negativo con |1 + z + z^2/2 + z^3/6 + z^4/24| <= 1.
3. Aplica RK4 y Euler hacia atrás a la ecuación rígida (ec. 8.72 de [1])

       y'(x) = 501 e^x - 500 y(x),   y(0) = 0

   cuya solución exacta es y(x) = e^x - e^(-500 x), con n = 28 y
   n = 30 puntos en [0, 0.15].
4. Barre n para la ecuación rígida: RK4 no sirve hasta que h cruza el
   umbral, y después converge como O(h^4).
5. Guarda los datos de la figura en datos/ (ver graficar_rigidez.gp).
"""

from pathlib import Path

from fiscomp.edos import euler_implicito, rk4
from fiscomp.funciones_especiales import exponencial
from fiscomp.raices import biseccion

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"
MU = -20.0


def f_prueba(x, y):
    """La ecuación de prueba y' = mu y, con mu = -20."""
    return MU * y


def factor_rk4(z):
    """El factor por paso de RK4 con la ecuación de prueba, z = mu h
    (ec. 8.68 de [1])."""
    return 1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24


###############################################
# 1. La ecuación de prueba con RK4 y Euler hacia atrás
###############################################

print(f"--- 1. y' = {MU:g} y, y(0) = 1, en [0, 1] ---")
for n in (10, 12):
    h = 1 / (n - 1)
    xs, ys_rk4 = rk4(f_prueba, 0.0, 1.0, n, 1.0)
    xs, ys_atras = euler_implicito(f_prueba, 0.0, 1.0, n, 1.0)
    print(f"\nn = {n}, h = {h:.4f}: factor por paso de RK4 = {factor_rk4(MU * h):.4f},"
          f" de Euler hacia atrás = {1 / (1 - MU * h):.4f}, exacto e^(mu h) = {exponencial(MU * h):.4f}")
    print(f"{'x_j':>7} {'RK4':>12} {'atrás':>12} {'exacto':>12}")
    for x, y1, y2 in zip(xs, ys_rk4, ys_atras):
        print(f"{x:7.4f} {y1:12.4e} {y2:12.4e} {exponencial(MU * x):12.4e}")

###############################################
# 2. El umbral de estabilidad de RK4
###############################################

print("\n--- 2. Umbral de estabilidad de RK4 ---")
# factor_rk4(z) = 1 da z = 0 o z^3 + 4 z^2 + 12 z + 24 = 0; para z menor
# que la raíz real de la cúbica, factor_rk4(z) > 1.
z_limite, k = biseccion(lambda z: z**3 + 4 * z**2 + 12 * z + 24, -3.0, -2.0, tol=1e-12)
print(f"factor_rk4(z) = 1 en z = {z_limite:.10f}")
print(f"{'z':>7} {'factor RK4':>11} {'1 + z (Euler)':>14}")
for z in (-0.5, -1.0, -1.5, -2.0, -2.5, -2.7, -2.78, -2.79, -3.0):
    print(f"{z:7.2f} {factor_rk4(z):11.5f} {1 + z:14.5f}")
print(f"RK4 es estable si h < {abs(z_limite):.4f}/|mu|; Euler, si h < 2/|mu|.")

###############################################
# 3. Una ecuación rígida
###############################################


def f_rigida(x, y):
    """La ecuación rígida y' = 501 e^x - 500 y (ec. 8.72 de [1])."""
    return 501 * exponencial(x) - 500 * y


def exacta_rigida(x):
    """La solución exacta, e^x - e^(-500 x)."""
    return exponencial(x) - exponencial(-500 * x)


B = 0.15
print(f"\n--- 3. y' = 501 e^x - 500 y, y(0) = 0, en [0, {B}] ---")
print(f"Con mu = -500, RK4 necesita h < {abs(z_limite) / 500:.6f}.")
for n in (28, 30):
    h = B / (n - 1)
    xs, ys_rk4 = rk4(f_rigida, 0.0, B, n, 0.0)
    xs, ys_atras = euler_implicito(f_rigida, 0.0, B, n, 0.0)
    print(f"\nn = {n}, h = {h:.6f}, z = -500 h = {-500 * h:.4f},"
          f" factor RK4 = {factor_rk4(-500 * h):.4f}")
    print(f"{'x_j':>8} {'RK4':>10} {'atrás':>10} {'exacto':>10}")
    for j in list(range(0, n - 1, 3)) + [n - 1]:
        print(f"{xs[j]:8.5f} {ys_rk4[j]:10.5f} {ys_atras[j]:10.5f} {exacta_rigida(xs[j]):10.5f}")

###############################################
# 4. Barrido en n
###############################################

print(f"\n--- 4. Error en x = {B} contra n ---")
print(f"{'n':>5} {'h':>10} {'factor RK4':>11} {'E RK4':>12} {'E atrás':>12}")
for n in (20, 24, 26, 27, 28, 29, 30, 35, 40, 60, 120, 240):
    h = B / (n - 1)
    exacto = exacta_rigida(B)
    e_rk4 = exacto - rk4(f_rigida, 0.0, B, n, 0.0)[1][-1]
    e_atras = exacto - euler_implicito(f_rigida, 0.0, B, n, 0.0)[1][-1]
    print(f"{n:5d} {h:10.6f} {factor_rk4(-500 * h):11.4f} {e_rk4:12.4e} {e_atras:12.4e}")

###############################################
# 5. Datos de la figura
###############################################

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "rigidez.dat", "w") as archivo:
    # Bloques 0 a 4: la ecuación de prueba (exacta, RK4 n = 10 y 12,
    # Euler hacia atrás n = 10 y 12).
    archivo.write("# prueba, exacta: x  y\n")
    for j in range(201):
        x = j / 200
        archivo.write(f"{x:.6f} {exponencial(MU * x):.10e}\n")
    for metodo in (rk4, euler_implicito):
        for n in (10, 12):
            xs, ys = metodo(f_prueba, 0.0, 1.0, n, 1.0)
            archivo.write(f"\n\n# prueba, {metodo.__name__}, n = {n}: x  y\n")
            for x, y in zip(xs, ys):
                archivo.write(f"{x:.6f} {y:.10e}\n")
    # Bloques 5 a 8: la ecuación rígida (exacta, RK4 n = 28 y 30, Euler
    # hacia atrás n = 28).
    archivo.write("\n\n# rigida, exacta: x  y\n")
    for j in range(301):
        x = j * B / 300
        archivo.write(f"{x:.6f} {exacta_rigida(x):.10e}\n")
    for metodo, n in ((rk4, 28), (rk4, 30), (euler_implicito, 28)):
        xs, ys = metodo(f_rigida, 0.0, B, n, 0.0)
        archivo.write(f"\n\n# rigida, {metodo.__name__}, n = {n}: x  y\n")
        for x, y in zip(xs, ys):
            archivo.write(f"{x:.6f} {y:.10e}\n")
print(f"\nDatos de la figura guardados en {CARPETA_DATOS.name}/rigidez.dat")
