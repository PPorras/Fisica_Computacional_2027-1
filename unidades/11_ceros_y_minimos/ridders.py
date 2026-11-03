#!/usr/bin/env python3
"""El método de Ridders con la ecuación de ejemplo
e^(x - sqrt(x)) - x = 0, y el resumen de los cinco métodos.

Ver README.md, secciones "Método de Ridders" y "Resumen de los métodos
en una dimensión". Las funciones de los cinco métodos viven en
fiscomp/raices.py. Este script:

1. Hace a mano el primer paso de Ridders en (0, 1.5): Q, la recta
   R(x) = f(x) e^(Qx) y su corte x3; guarda f y R en datos/ (ver
   graficar_ridders.gp).
2. Encuentra las dos raíces con ridders, iteración por iteración, y
   estima el orden de convergencia.
3. Compara los cinco métodos: iteraciones y evaluaciones de f.
4. Muestra que, como todo método con intervalo, Ridders no sirve con
   una raíz doble y converge a un polo si lo encierra.
"""

from pathlib import Path

from fiscomp.funciones_especiales import exponencial, ln, raiz_cuadrada, tangente, PI
from fiscomp.raices import biseccion, newton, punto_fijo, ridders, secante

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """La ecuación de ejemplo (ec. 5.12 de [1]): e^(x - sqrt(x)) - x."""
    return exponencial(x - raiz_cuadrada(x)) - x


def f_prima(x):
    """f'(x) = e^(x - sqrt(x)) (1 - 1/(2 sqrt(x))) - 1."""
    return exponencial(x - raiz_cuadrada(x)) * (1 - 0.5 / raiz_cuadrada(x)) - 1


def g1(x):
    return exponencial(x - raiz_cuadrada(x))


def g2(x):
    return ln(x) + raiz_cuadrada(x)


class ContarEvaluaciones:
    """Envuelve una función y cuenta cuántas veces se llama (ver
    secante.py)."""

    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x):
        self.evaluaciones += 1
        return self.funcion(x)


###############################################
# 1. El primer paso, a mano
###############################################

print("--- 1. El primer paso de Ridders en (0, 1.5) ---")
x0, x1 = 0.0, 1.5
x2 = (x0 + x1) / 2
d = x2 - x0
f0, f1, f2 = f(x0), f(x1), f(x2)
signo = 1.0 if f0 > 0 else -1.0
e_Qd = (f2 - signo * raiz_cuadrada(f2**2 - f0 * f1)) / f1
Q = ln(e_Qd) / d
print(f"x0 = {x0}, x2 = {x2}, x1 = {x1};  f0 = {f0:.6f}, f2 = {f2:.6f}, f1 = {f1:.6f}")
print(f"e^(Qd) = {e_Qd:.6f}, Q = {Q:.6f}")


def R(x):
    """La recta R(x) = f(x) e^(Qx) del primer paso."""
    return f(x) * exponencial(Q * x)


R0, R1, R2 = R(x0), R(x1), R(x2)
print(f"R0 = {R0:.6f}, R2 = {R2:.6f}, R1 = {R1:.6f};  (R0 + R1)/2 = {(R0 + R1) / 2:.6f}")
print("R en x = 0.25, 0.5, 1.0, 1.25 contra la recta que pasa por R0 y R1:")
for x in (0.25, 0.5, 1.0, 1.25):
    recta = R0 + (R1 - R0) * (x - x0) / (x1 - x0)
    print(f"  x = {x:4}: R(x) = {R(x):10.6f}, recta = {recta:10.6f}")
print("(R es una recta solo en los tres puntos x0, x2, x1: e^(Qx) no puede")
print(" volver recta a cualquier f, pero sí la hace casi recta en el intervalo.)")
x3 = x2 + signo * f2 * d / raiz_cuadrada(f2**2 - f0 * f1)
print(f"Corte de la recta con el eje x: x3 = {x3:.10f}  (la raíz es x* = 1)")

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "ridders.dat", "w") as archivo:
    archivo.write("# x  f(x)  R(x) = f(x) e^(Qx)  recta por (x0, R0) y (x1, R1)\n")
    for i in range(151):
        x = x0 + (x1 - x0) * i / 150
        recta = R0 + (R1 - R0) * (x - x0) / (x1 - x0)
        archivo.write(f"{x:.6f} {f(x):.10e} {R(x):.10e} {recta:.10e}\n")
with open(CARPETA_DATOS / "ridders_puntos.dat", "w") as archivo:
    archivo.write("# x  f(x)  R(x): los puntos x0, x2, x1 y el corte x3\n")
    for x in (x0, x2, x1, x3):
        archivo.write(f"{x:.10f} {f(x):.10e} {R(x):.10e}\n")
print(f"Datos de la figura guardados en {CARPETA_DATOS.name}/")

###############################################
# 2. Las dos raíces
###############################################

print("\n--- 2. Ridders con f(x) = e^(x - sqrt(x)) - x ---")
print("k, x3, |x3 - x3 anterior|, |f(x3)|")
for a, b in ((0.0, 1.5), (1.5, 3.0)):
    print(f"\nIntervalo inicial ({a}, {b}):")
    x, k = ridders(f, a, b, imprimir=True)
    print(f"Resultado: x* = {x}, en {k} iteraciones")
print("\nCompárese con bisección en los mismos intervalos: 27 y 25 iteraciones.")

###############################################
# 3. Comparación de los cinco métodos
###############################################

print("\n--- 3. Comparación de los cinco métodos ---")
print(f"{'método':<26} {'raíz':>14} {'iteraciones':>12} {'evaluaciones':>13}")
for nombre_raiz, casos in (
    ("izquierda", (("punto fijo, g1", punto_fijo, (g1, 0.99)),
                   ("bisección, (0, 1.5)", biseccion, (f, 0.0, 1.5)),
                   ("Newton, x0 = 0.1", newton, (f, f_prima, 0.1)),
                   ("secante, (0, 1.7)", secante, (f, 0.0, 1.7)),
                   ("Ridders, (0, 1.5)", ridders, (f, 0.0, 1.5)))),
    ("derecha", (("punto fijo, g2", punto_fijo, (g2, 2.49)),
                 ("bisección, (1.5, 3)", biseccion, (f, 1.5, 3.0)),
                 ("Newton, x0 = 3", newton, (f, f_prima, 3.0)),
                 ("secante, (2, 2.1)", secante, (f, 2.0, 2.1)),
                 ("Ridders, (1.5, 3)", ridders, (f, 1.5, 3.0)))),
):
    print(f"Raíz {nombre_raiz}:")
    for nombre, metodo, argumentos in casos:
        contadores = [ContarEvaluaciones(a) if callable(a) else a for a in argumentos]
        x, k = metodo(*contadores)
        evaluaciones = sum(c.evaluaciones for c in contadores
                           if isinstance(c, ContarEvaluaciones))
        print(f"  {nombre:<24} {x:14.10f} {k:12d} {evaluaciones:13d}")
print("Para Newton se cuentan las evaluaciones de f y de f' juntas.")

###############################################
# 4. Limitaciones de los métodos con intervalo
###############################################

print("\n--- 4. Limitaciones de los métodos con intervalo ---")


def polinomio(x):
    """(x - 2)^2 (x^2 - 5x + 1): raíz doble en x* = 2."""
    return x**4 - 9 * x**3 + 25 * x**2 - 24 * x + 4


try:
    ridders(polinomio, 1.5, 2.5)
except ValueError as error:
    print(f"Raíz doble, (1.5, 2.5): ValueError: {error}")


def pozo_par(xi):
    """El pozo finito de motivacion.py, con R^2 = 16."""
    return xi * tangente(xi) - raiz_cuadrada(16.0 - xi**2)


xi, k = ridders(pozo_par, 1.5, 1.75)
print(f"Pozo finito en (1.5, 1.75): xi = {xi:.10f} (pi/2 = {PI / 2:.10f}) "
      f"en {k} iteraciones, con |f(xi)| = {abs(pozo_par(xi)):.3e}: es el polo.")
