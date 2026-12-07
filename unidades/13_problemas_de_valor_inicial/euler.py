#!/usr/bin/env python3
"""El método de Euler: su error local y global, y su estabilidad con la
ecuación de prueba y' = mu y.

Ver README.md, sección "Método de Euler". Los métodos viven en
fiscomp/edos.py. Este script:

1. Mide el error local de un paso de Euler con y' = y y comprueba que
   es O(h^2).
2. Mide el error global en x = 1 con y' = y, comprueba que es O(h) y lo
   compara con la cota de la ec. 8.32 de [1].
3. Aplica Euler hacia adelante a la ecuación de prueba y' = -20 y con
   n = 12 y n = 10 puntos (estable e inestable).
4. Aplica Euler hacia atrás a la misma ecuación.
5. Barre el número de puntos alrededor del umbral de estabilidad
   h = 2/|mu| = 0.1, y guarda los datos de la figura en datos/ (ver
   graficar_euler.gp).
"""

from pathlib import Path

from fiscomp.edos import euler, euler_implicito
from fiscomp.funciones_especiales import exponencial

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"
E = exponencial(1.0)

###############################################
# 1. El error local
###############################################

print("--- 1. Error local de un paso de Euler, y' = y, y(0) = 1 ---")
print("t = y(h) - [y(0) + h f(0, y(0))] = e^h - 1 - h, que debe ser ~ h^2/2")
print(f"{'h':>8} {'t':>14} {'t / h^2':>10}")
for h in (0.1, 0.05, 0.025, 0.0125, 0.00625):
    t = exponencial(h) - 1 - h
    print(f"{h:8.5f} {t:14.6e} {t / h**2:10.6f}")

###############################################
# 2. El error global y su cota
###############################################


def f_crece(x, y):
    """y' = y: la solución con y(0) = 1 es e^x."""
    return y


print("\n--- 2. Error global en x = 1 con y' = y, y(0) = 1 (exacto: e) ---")
# Con L = 1 (|df/dy| = 1) y M = e (|y''| = e^x <= e en [0, 1]), la
# cota de la ec. 8.32 de [1] es |E| <= h M (e^L - 1) / (2 L).
print("Cota: |E| <= h e (e - 1) / 2 = 2.335 h")
print(f"{'n':>6} {'h':>9} {'E = exacto - aprox.':>20} {'E / h':>8} {'cota':>12}")
for n in (11, 21, 41, 81, 161, 321, 641):
    h = 1 / (n - 1)
    xs, ys = euler(f_crece, 0.0, 1.0, n, 1.0)
    error = E - ys[-1]
    cota = h * E * (E - 1) / 2
    print(f"{n:6d} {h:9.6f} {error:20.6e} {error / h:8.4f} {cota:12.4e}")
print("E / h tiende a e/2 = 1.3591: el error es O(h) y la cota es correcta,")
print("aunque pesimista (por un factor (e - 1) = 1.7).")

###############################################
# 3. Euler hacia adelante con la ecuación de prueba
###############################################

MU = -20.0


def f_prueba(x, y):
    """La ecuación de prueba y' = mu y, con mu = -20 (ec. 8.33 de [1])."""
    return MU * y


print(f"\n--- 3. Euler hacia adelante con y' = {MU:g} y, y(0) = 1, en [0, 1] ---")
print(f"Umbral de estabilidad: h < 2/|mu| = {2 / abs(MU)}")
for n in (12, 10):
    h = 1 / (n - 1)
    xs, ys = euler(f_prueba, 0.0, 1.0, n, 1.0)
    print(f"\nn = {n}, h = {h:.4f}, factor por paso 1 + mu h = {1 + MU * h:.4f}")
    print(f"{'x_j':>7} {'y_j':>12} {'exacto':>12}")
    for x, y in zip(xs, ys):
        print(f"{x:7.4f} {y:12.6f} {exponencial(MU * x):12.6f}")

###############################################
# 4. Euler hacia atrás con la ecuación de prueba
###############################################

print(f"\n--- 4. Euler hacia atrás con y' = {MU:g} y ---")
for n in (12, 10):
    h = 1 / (n - 1)
    xs, ys = euler_implicito(f_prueba, 0.0, 1.0, n, 1.0)
    print(f"\nn = {n}, h = {h:.4f}, factor por paso 1/(1 - mu h) = {1 / (1 - MU * h):.4f}")
    print(f"{'x_j':>7} {'y_j':>12} {'exacto':>12}")
    for x, y in zip(xs, ys):
        print(f"{x:7.4f} {y:12.6f} {exponencial(MU * x):12.6f}")

###############################################
# 5. Alrededor del umbral, y los datos de la figura
###############################################

print("\n--- 5. y en x = 1 contra n (exacto: e^-20 = 2.06e-9) ---")
print(f"{'n':>4} {'h':>8} {'1 + mu h':>9} {'adelante':>14} {'atrás':>14}")
for n in range(8, 16):
    h = 1 / (n - 1)
    adelante = euler(f_prueba, 0.0, 1.0, n, 1.0)[1][-1]
    atras = euler_implicito(f_prueba, 0.0, 1.0, n, 1.0)[1][-1]
    print(f"{n:4d} {h:8.5f} {1 + MU * h:9.4f} {adelante:14.6e} {atras:14.6e}")

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "euler_prueba.dat", "w") as archivo:
    # Bloque 0: la solución exacta en una malla fina.
    archivo.write("# exacta: x  y\n")
    for j in range(201):
        x = j / 200
        archivo.write(f"{x:.6f} {exponencial(MU * x):.10e}\n")
    # Bloques 1 a 4: Euler hacia adelante y hacia atrás con n = 12 y 10.
    for metodo in (euler, euler_implicito):
        for n in (12, 10):
            xs, ys = metodo(f_prueba, 0.0, 1.0, n, 1.0)
            archivo.write(f"\n\n# {metodo.__name__}, n = {n}: x  y\n")
            for x, y in zip(xs, ys):
                archivo.write(f"{x:.6f} {y:.10e}\n")
print(f"\nDatos de la figura guardados en {CARPETA_DATOS.name}/euler_prueba.dat")
