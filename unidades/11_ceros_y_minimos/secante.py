#!/usr/bin/env python3
"""El método de la secante con la ecuación de ejemplo
e^(x - sqrt(x)) - x = 0, y una comparación de los cuatro métodos.

Ver README.md, sección "Método de la secante". Las funciones
punto_fijo, biseccion, newton y secante viven en fiscomp/raices.py.
Este script:

1. Encuentra las dos raíces con la secante, iteración por iteración.
2. Estima el orden de convergencia p a partir de los errores
   (debería tender a la razón áurea, 1.618).
3. Compara los cuatro métodos: iteraciones y evaluaciones de f (y de
   f', para Newton).
4. Muestra dos casos con problemas: una secante horizontal y una raíz
   doble.
5. Guarda en datos/ las rectas secantes para la figura (ver
   graficar_secante.gp).
"""

from pathlib import Path

from fiscomp.funciones_especiales import exponencial, ln, raiz_cuadrada
from fiscomp.raices import biseccion, newton, punto_fijo, secante

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """La ecuación de ejemplo (ec. 5.12 de [1]): e^(x - sqrt(x)) - x."""
    return exponencial(x - raiz_cuadrada(x)) - x


def f_prima(x):
    """f'(x) = e^(x - sqrt(x)) (1 - 1/(2 sqrt(x))) - 1."""
    return exponencial(x - raiz_cuadrada(x)) * (1 - 0.5 / raiz_cuadrada(x)) - 1


class ContarEvaluaciones:
    """Envuelve una función y cuenta cuántas veces se llama.

    Se usa igual que la función original, contar(x), gracias a
    __call__ (unidad 07); el número de llamadas queda en
    contar.evaluaciones.
    """

    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x):
        self.evaluaciones += 1
        return self.funcion(x)


def iteraciones_secante(f, x0, x1, n):
    """Los iterados x^(0), x^(1), ..., x^(n+1) de la secante, sin
    criterio de paro (para la tabla de errores y la figura)."""
    iterados = [x0, x1]
    for _ in range(n):
        x0, x1 = iterados[-2], iterados[-1]
        f0, f1 = f(x0), f(x1)
        if f1 == f0:
            break
        iterados.append(x1 - f1 * (x1 - x0) / (f1 - f0))
    return iterados


###############################################
# 1. Las dos raíces
###############################################

print("--- 1. Secante con f(x) = e^(x - sqrt(x)) - x ---")
print("k, x^(k), |x^(k) - x^(k-1)|, |f(x^(k))|  (x^(0) y x^(1) son los iniciales)")
for x0, x1 in ((0.0, 1.7), (2.0, 2.1)):
    print(f"\nDesde x^(0) = {x0}, x^(1) = {x1}:")
    x, k = secante(f, x0, x1, imprimir=True)
    print(f"Resultado: x* = {x}, en {k} iteraciones")
print("\n(0, 1.7) encierra la raíz x* = 1, pero eso no importa: ya el")
print("siguiente par de puntos no la encierra, y converge igual.")

###############################################
# 2. Orden de convergencia
###############################################

print("\n--- 2. Orden de convergencia: p_k = ln(e_k / e_(k-1)) / ln(e_(k-1) / e_(k-2)) ---")
x_der, _ = newton(f, f_prima, 3.0, tol=1e-15)
for x_raiz, x0, x1 in ((1.0, 0.0, 1.7), (x_der, 2.0, 2.1)):
    print(f"\nRaíz x* = {x_raiz:.10f}, desde ({x0}, {x1}):")
    print(f"{'k':>3} {'x^(k)':>20} {'e_k = |x^(k) - x*|':>19} {'p_k':>7}")
    errores = []
    for k, x in enumerate(iteraciones_secante(f, x0, x1, 7)):
        errores.append(abs(x - x_raiz))
        p_k = ""
        if k >= 2 and errores[-1] > 0 and errores[-2] > 0 and errores[-3] > 0:
            p = ln(errores[-1] / errores[-2]) / ln(errores[-2] / errores[-3])
            p_k = f"{p:7.3f}"
        print(f"{k:3d} {x:20.16f} {errores[-1]:19.4e} {p_k}")
print(f"\nLa razón áurea es (1 + sqrt(5))/2 = {(1 + raiz_cuadrada(5.0)) / 2:.4f}.")
print("Las primeras p_k no significan nada: lejos de la raíz la teoría")
print("asintótica no aplica (y una p_k negativa quiere decir que el error")
print("subió). Cerca de la raíz, p_k se acerca a 1.618.")

###############################################
# 3. Comparación de los cuatro métodos
###############################################

print("\n--- 3. Comparación: raíz izquierda (x* = 1) y raíz derecha ---")


def g1(x):
    return exponencial(x - raiz_cuadrada(x))


def g2(x):
    return ln(x) + raiz_cuadrada(x)


print(f"{'método':<26} {'raíz':>14} {'iteraciones':>12} {'evaluaciones':>13}")
for nombre_raiz, casos in (
    ("izquierda", (("punto fijo, g1", punto_fijo, (g1, 0.99)),
                   ("bisección, (0, 1.5)", biseccion, (f, 0.0, 1.5)),
                   ("Newton, x0 = 0.1", newton, (f, f_prima, 0.1)),
                   ("secante, (0, 1.7)", secante, (f, 0.0, 1.7)))),
    ("derecha", (("punto fijo, g2", punto_fijo, (g2, 2.49)),
                 ("bisección, (1.5, 3)", biseccion, (f, 1.5, 3.0)),
                 ("Newton, x0 = 3", newton, (f, f_prima, 3.0)),
                 ("secante, (2, 2.1)", secante, (f, 2.0, 2.1)))),
):
    print(f"Raíz {nombre_raiz}:")
    for nombre, metodo, argumentos in casos:
        # Envolvemos cada función (f, f' o g) para contar sus llamadas.
        contadores = [ContarEvaluaciones(a) if callable(a) else a for a in argumentos]
        x, k = metodo(*contadores)
        evaluaciones = sum(c.evaluaciones for c in contadores
                           if isinstance(c, ContarEvaluaciones))
        print(f"  {nombre:<24} {x:14.10f} {k:12d} {evaluaciones:13d}")
print("Para Newton se cuentan las evaluaciones de f y de f' juntas.")

###############################################
# 4. Casos con problemas
###############################################

print("\n--- 4. Casos con problemas ---")
print("a) f(x) = x^2 - 2 desde x^(0) = -1, x^(1) = 1: f(-1) = f(1), la")
print("   secante es horizontal y nunca cruza el eje x:")
try:
    secante(lambda x: x**2 - 2, -1.0, 1.0)
except ZeroDivisionError as error:
    print(f"   ZeroDivisionError: {error}")
print("   Con x^(0) = 1, x^(1) = 2 no hay problema:", secante(lambda x: x**2 - 2, 1.0, 2.0))


def polinomio(x):
    """(x - 2)^2 (x^2 - 5x + 1): raíz doble en x* = 2."""
    return x**4 - 9 * x**3 + 25 * x**2 - 24 * x + 4


print("b) La raíz doble de (x - 2)^2 (x^2 - 5x + 1), desde (1.5, 1.6):")
x, k = secante(polinomio, 1.5, 1.6)
print(f"   x = {x:.12f} en {k} iteraciones (Newton tardaba 29: con raíces")
print("   múltiples la secante también pierde su orden de convergencia)")
iterados = iteraciones_secante(polinomio, 1.5, 1.6, 20)
print("   cociente e_k / e_(k-1) en las iteraciones 16 a 20:",
      ", ".join(f"{abs(iterados[k] - 2) / abs(iterados[k - 1] - 2):.3f}"
                for k in range(16, 21)))
print("   El cociente tiende a 0.618 = 1/1.618: converge linealmente.")

###############################################
# 5. Datos para la figura
###############################################

# Cada bloque (separado por dos líneas en blanco, que para gnuplot
# separan "index" distintos) es una
# iteración: la secante desde (x^(k-2), f) y (x^(k-1), f) hasta el corte
# con el eje x en x^(k), y de ahí la vertical hasta (x^(k), f(x^(k))).
CARPETA_DATOS.mkdir(exist_ok=True)
iterados = iteraciones_secante(f, 0.0, 1.7, 3)
with open(CARPETA_DATOS / "secante.dat", "w") as archivo:
    archivo.write("# x  y\n")
    for k in range(2, len(iterados)):
        for x in (iterados[k - 2], iterados[k - 1]):
            archivo.write(f"{x:.10e} {f(x):.10e}\n")
        archivo.write(f"{iterados[k]:.10e} 0.0\n")
        archivo.write(f"{iterados[k]:.10e} {f(iterados[k]):.10e}\n\n\n")
print(f"\nRectas secantes guardadas en {CARPETA_DATOS.name}/secante.dat")
