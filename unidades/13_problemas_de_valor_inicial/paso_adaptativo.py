#!/usr/bin/env python3
"""RK4 con paso adaptativo, global y local, para la ecuación de Riccati
de runge_kutta.py (ec. 8.71 de [1]).

Ver README.md, sección "Paso adaptativo". Los métodos viven en
fiscomp/edos.py. Este script:

1. Usa el ajuste global (duplicar los paneles) y compara el error
   estimado con el real.
2. Usa el ajuste local (un h distinto en cada paso) y muestra cómo
   cambia h a lo largo del intervalo.
3. Compara los dos ajustes con (casi) el mismo número de puntos y
   cuenta las evaluaciones de f.
4. Guarda los datos de la figura en datos/ (ver
   graficar_paso_adaptativo.gp).
"""

from pathlib import Path

from fiscomp.edos import rk4, rk4_adaptativo_global, rk4_adaptativo_local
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


class ContarEvaluaciones:
    """Envuelve una función f(x, y) y cuenta cuántas veces se llama (como
    en unidades/11_ceros_y_minimos/secante.py, pero con dos
    argumentos)."""

    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x, y):
        self.evaluaciones += 1
        return self.funcion(x, y)


Y_A = exacta(A)
Y_B = exacta(B)

###############################################
# 1. Ajuste global
###############################################

print("--- 1. Ajuste global: duplicar los paneles desde n = 12 ---")
print("Error estimado (y_{n'-1} - y_{n-1}) / 15 contra el real:")
print(f"{'n':>6} {'y(b) aprox.':>16} {'E estimado':>12} {'E real':>12}")
n = 12
y_viejo = rk4(f, A, B, n, Y_A)[1][-1]
for k in range(5):
    n = 2 * n - 1
    y_nuevo = rk4(f, A, B, n, Y_A)[1][-1]
    print(f"{n:6d} {y_nuevo:16.10f} {(y_nuevo - y_viejo) / 15:12.4e} {Y_B - y_nuevo:12.4e}")
    y_viejo = y_nuevo

contar_global = ContarEvaluaciones(f)
xs_global, ys_global = rk4_adaptativo_global(contar_global, A, B, Y_A, n=12, tol=2e-5)
print(f"\nCon tol = 2e-5 (relativa): n = {len(xs_global)} puntos,"
      f" error real en b = {Y_B - ys_global[-1]:.3e},"
      f" evaluaciones de f = {contar_global.evaluaciones}")

###############################################
# 2. Ajuste local
###############################################

print("\n--- 2. Ajuste local: un h distinto en cada paso ---")
contar_local = ContarEvaluaciones(f)
xs_local, ys_local, hs = rk4_adaptativo_local(contar_local, A, B, Y_A, h=0.01, tol=1e-6)
print(f"Con tol = 1e-6 (absoluta, por paso): {len(xs_local)} puntos,"
      f" error real en b = {Y_B - ys_local[-1]:.3e},"
      f" evaluaciones de f = {contar_local.evaluaciones}")
print(f"h va de {min(hs):.5f} a {max(hs):.5f} (un factor de {max(hs) / min(hs):.1f})")
print(f"\n{'x_j':>9} {'h usado':>9} {'y_j':>12} {'error':>11}")
for j in range(1, len(xs_local), 4):
    print(f"{xs_local[j]:9.5f} {hs[j - 1]:9.5f} {ys_local[j]:12.6f} {exacta(xs_local[j]) - ys_local[j]:11.2e}")

###############################################
# 3. Mismo número de puntos
###############################################

print("\n--- 3. Comparación con (casi) el mismo número de puntos ---")
n = len(xs_local)
xs_fijo, ys_fijo = rk4(f, A, B, n, Y_A)
error_fijo = max(abs(exacta(x) - y) for x, y in zip(xs_fijo, ys_fijo))
error_local = max(abs(exacta(x) - y) for x, y in zip(xs_local, ys_local))
print(f"RK4 con h fijo, n = {n}: error máximo en la malla = {error_fijo:.3e}")
print(f"RK4 con h local, n = {n}: error máximo en la malla = {error_local:.3e}")
print("Pero el ajuste local evalúa f unas 3 veces más por paso: cada paso")
print("aceptado cuesta un paso de h y dos de h/2, y hay pasos rechazados.")
print("Comparación justa, con el mismo número de evaluaciones de f:")
n_igual = contar_local.evaluaciones // 4 + 1
xs_fijo, ys_fijo = rk4(f, A, B, n_igual, Y_A)
error_fijo = max(abs(exacta(x) - y) for x, y in zip(xs_fijo, ys_fijo))
print(f"RK4 con h fijo, n = {n_igual} ({4 * (n_igual - 1)} evaluaciones):"
      f" error máximo = {error_fijo:.3e}")
print(f"RK4 con h local, n = {n} ({contar_local.evaluaciones} evaluaciones):"
      f" error máximo = {error_local:.3e}")

###############################################
# 4. Datos de la figura
###############################################

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "paso_adaptativo.dat", "w") as archivo:
    archivo.write("# exacta: x  y\n")
    for j in range(441):
        x = A + j * (B - A) / 440
        archivo.write(f"{x:.6f} {exacta(x):.10e}\n")
    archivo.write(f"\n\n# ajuste global, n = {len(xs_global)}: x  y\n")
    for x, y in zip(xs_global, ys_global):
        archivo.write(f"{x:.6f} {y:.10e}\n")
    archivo.write(f"\n\n# ajuste local, n = {len(xs_local)}: x  y  h\n")
    archivo.write(f"{xs_local[0]:.6f} {ys_local[0]:.10e} NaN\n")
    for x, y, h in zip(xs_local[1:], ys_local[1:], hs):
        archivo.write(f"{x:.6f} {y:.10e} {h:.6e}\n")
print(f"\nDatos de la figura guardados en {CARPETA_DATOS.name}/paso_adaptativo.dat")
