#!/usr/bin/env python3
"""El método de Newton: la ecuación de ejemplo, convergencia cuadrática
y los casos en los que tiene problemas.

Ver README.md, sección "Método de Newton". La función newton vive en
fiscomp/raices.py. Este script:

1. Encuentra las dos raíces de f(x) = e^(x - sqrt(x)) - x y comprueba
   la convergencia cuadrática: |x^(k) - x*| / |x^(k-1) - x*|^2 tiende a
   |f''(x*) / (2 f'(x*))|.
2. Muestra problemas con la aproximación inicial: x^(0) = 0 (f' tiene
   sqrt(x) en el denominador) y x^(0) cerca del mínimo de f.
3. Los dos casos de la figura 5.8 de [1]: un paso enorme cerca de un
   extremo local y un ciclo infinito.
4. La raíz doble de f(x) = (x - 2)^2 (x^2 - 5x + 1): Newton converge
   linealmente; con el factor 2, o aplicado a w(x) = f(x)/f'(x),
   vuelve a converger cuadráticamente. Bisección no sirve.
5. Guarda en datos/ las trayectorias de Newton para las figuras (ver
   graficar_newton.gp).
"""

from pathlib import Path

from fiscomp.funciones_especiales import exponencial, raiz_cuadrada
from fiscomp.raices import biseccion, newton

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """La ecuación de ejemplo (ec. 5.12 de [1]): e^(x - sqrt(x)) - x."""
    return exponencial(x - raiz_cuadrada(x)) - x


def f_prima(x):
    """f'(x) = e^(x - sqrt(x)) (1 - 1/(2 sqrt(x))) - 1."""
    return exponencial(x - raiz_cuadrada(x)) * (1 - 0.5 / raiz_cuadrada(x)) - 1


def f_segunda(x):
    """f''(x) = e^(x - sqrt(x)) [(1 - 1/(2 sqrt(x)))^2 + 1/(4 x^(3/2))]."""
    a = 1 - 0.5 / raiz_cuadrada(x)
    return exponencial(x - raiz_cuadrada(x)) * (a**2 + 0.25 / (x * raiz_cuadrada(x)))


def cubica(x):
    """Figura 5.8 (izquierda): x^3 - x^2 - 1, con un máximo local en
    x = 0, un mínimo local en x = 2/3 y una raíz en x* = 1.4656."""
    return x**3 - x**2 - 1


def cubica_prima(x):
    return 3 * x**2 - 2 * x


def raiz_con_signo(x):
    """Figura 5.8 (derecha): sign(x) sqrt(|x|), con raíz en x* = 0."""
    if x >= 0:
        return raiz_cuadrada(x)
    return -raiz_cuadrada(-x)


def raiz_con_signo_prima(x):
    return 0.5 / raiz_cuadrada(abs(x))


def polinomio(x):
    """Ec. 5.45 de [1]: x^4 - 9x^3 + 25x^2 - 24x + 4
    = (x - 2)^2 (x^2 - 5x + 1). Raíz doble en x* = 2."""
    return x**4 - 9 * x**3 + 25 * x**2 - 24 * x + 4


def polinomio_prima(x):
    return 4 * x**3 - 27 * x**2 + 50 * x - 24


def polinomio_segunda(x):
    return 12 * x**2 - 54 * x + 50


def w(x):
    """w(x) = f(x)/f'(x) para el polinomio: tiene raíz simple en 2."""
    return polinomio(x) / polinomio_prima(x)


def w_prima(x):
    """w'(x) = 1 - f(x) f''(x) / f'(x)^2."""
    return 1 - polinomio(x) * polinomio_segunda(x) / polinomio_prima(x) ** 2


def iteraciones_newton(f, f_prima, x0, n, multiplicidad=1):
    """Los primeros n + 1 iterados de Newton, x^(0), ..., x^(n), sin
    criterio de paro (para las tablas y las figuras)."""
    iterados = [x0]
    x = x0
    for _ in range(n):
        x = x - multiplicidad * f(x) / f_prima(x)
        iterados.append(x)
    return iterados


def tabla_errores(iterados, x_raiz, p):
    """Imprime k, x^(k), |x^(k) - x*| y |x^(k) - x*| / |x^(k-1) - x*|^p."""
    print(f"{'k':>3} {'x^(k)':>20} {'|x^(k) - x*|':>14} {'cociente':>10}")
    error_anterior = None
    for k, x in enumerate(iterados):
        error = abs(x - x_raiz)
        cociente = ""
        if error_anterior and error > 0:
            cociente = f"{error / error_anterior**p:10.4f}"
        print(f"{k:3d} {x:20.16f} {error:14.4e} {cociente}")
        error_anterior = error


def guardar_tangentes(nombre, f, iterados):
    """Guarda la trayectoria (x^(0), 0) -> (x^(0), f(x^(0))) ->
    (x^(1), 0) -> ... : cada segmento diagonal es una recta tangente."""
    with open(CARPETA_DATOS / nombre, "w") as archivo:
        archivo.write("# x  y\n")
        for x in iterados:
            archivo.write(f"{x:.10e} 0.0\n")
            archivo.write(f"{x:.10e} {f(x):.10e}\n")


###############################################
# 1. La ecuación de ejemplo: convergencia cuadrática
###############################################

print("--- 1. Newton con f(x) = e^(x - sqrt(x)) - x ---")
print("k, x^(k), x^(k) - x^(k-1), |f(x^(k))|")
for x0 in (0.1, 3.0):
    print(f"\nDesde x^(0) = {x0}:")
    x, k = newton(f, f_prima, x0, imprimir=True)
    print(f"Resultado: x* = {x}, en {k} iteraciones")
print("\n(Punto fijo necesitó 20 iteraciones para la raíz izquierda, y")
print(" bisección 27 y 25; además Newton encuentra las dos raíces.)")

x_der, _ = newton(f, f_prima, 3.0, tol=1e-15)
for x_raiz, x0 in ((1.0, 0.1), (x_der, 3.0)):
    m = abs(f_segunda(x_raiz) / (2 * f_prima(x_raiz)))
    print(f"\nRaíz x* = {x_raiz:.10f}: |f''(x*) / (2 f'(x*))| = {m:.4f}")
    print("cociente = |x^(k) - x*| / |x^(k-1) - x*|^2:")
    tabla_errores(iteraciones_newton(f, f_prima, x0, 5), x_raiz, 2)
print("El número de dígitos correctos se duplica en cada iteración; al")
print("final el error es de redondeo y el cociente ya no significa nada.")

###############################################
# 2. Problemas con la aproximación inicial
###############################################

print("\n--- 2. Problemas con la aproximación inicial ---")
try:
    newton(f, f_prima, 0.0)
except ZeroDivisionError as error:
    print(f"x^(0) = 0: ZeroDivisionError ({error}): f' tiene sqrt(x) en el denominador")
x0 = 1.8
x1 = x0 - f(x0) / f_prima(x0)
print(f"x^(0) = {x0}, cerca del mínimo de f (f'({x0}) = {f_prima(x0):.4f}):")
print(f"  el primer paso lleva a x^(1) = {x1:.4f}")
try:
    newton(f, f_prima, x0)
except ValueError as error:
    print(f"  y ahí truena: ValueError: {error}")

###############################################
# 3. Un paso enorme cerca de un extremo y un ciclo infinito
###############################################

print("\n--- 3a. f(x) = x^3 - x^2 - 1 desde x^(0) = -0.5 ---")
iterados = iteraciones_newton(cubica, cubica_prima, -0.5, 8)
for k, x in enumerate(iterados):
    print(f"  x^({k}) = {x:9.4f}   f'(x^({k})) = {cubica_prima(x):9.4f}")
x, k = newton(cubica, cubica_prima, -0.5)
print(f"x^(1) cae cerca del máximo local en x = 0 (f' chica): el paso es enorme.")
print(f"Después regresa poco a poco, se pasa a la derecha de la raíz y")
print(f"converge: x* = {x:.10f}, pero en {k} iteraciones.")

print("\n--- 3b. f(x) = sign(x) sqrt(|x|) desde x^(0) = 1 ---")
iterados = iteraciones_newton(raiz_con_signo, raiz_con_signo_prima, 1.0, 6)
print("  " + ", ".join(f"{x:g}" for x in iterados))
print("  newton(..., kmax=50) =", newton(raiz_con_signo, raiz_con_signo_prima, 1.0, kmax=50))
print("Para esta f, x - f/f' = x - 2x = -x: cicla para CUALQUIER x^(0) != 0.")

###############################################
# 4. Raíz doble
###############################################

print("\n--- 4. Raíz doble: f(x) = (x - 2)^2 (x^2 - 5x + 1) ---")
try:
    biseccion(polinomio, 1.5, 2.5)
except ValueError as error:
    print(f"Bisección en (1.5, 2.5): ValueError: {error}")

print("\nNewton normal desde x^(0) = 1.5, cociente = |e_k| / |e_(k-1)|:")
tabla_errores(iteraciones_newton(polinomio, polinomio_prima, 1.5, 12), 2.0, 1)
x, k = newton(polinomio, polinomio_prima, 1.5)
print(f"Converge LINEALMENTE, con m = 1/2: x = {x:.12f} en {k} iteraciones")

print("\nCon el factor 2 (multiplicidad=2), cociente = |e_k| / |e_(k-1)|^2:")
tabla_errores(iteraciones_newton(polinomio, polinomio_prima, 1.5, 5, 2), 2.0, 2)
x, k = newton(polinomio, polinomio_prima, 1.5, multiplicidad=2)
print(f"Cuadrática otra vez: x = {x:.12f} en {k} iteraciones")
print("Después de k = 3 el error ya no baja: cerca de x = 2, f ~ -5 (x - 2)^2")
print("es del tamaño del error de redondeo al evaluar el polinomio (~1e-14),")
print("así que la raíz no se puede ubicar mejor que ~sqrt(1e-14 / 5) ~ 5e-8:")
print("una raíz doble está mal condicionada, con cualquier método.")

print("\nNewton aplicado a w(x) = f(x)/f'(x), sin saber la multiplicidad:")
x, k = newton(w, w_prima, 1.5)
print(f"x = {x:.12f} en {k} iteraciones")

print("\nOjo: desde x^(0) = 1 el primer paso cae EXACTAMENTE en x = 2,")
print(f"donde f(2) = {polinomio(2.0)} y f'(2) = {polinomio_prima(2.0)}:")
try:
    newton(polinomio, polinomio_prima, 1.0)
except ZeroDivisionError as error:
    print(f"  ZeroDivisionError: {error}")

print("\nLas raíces simples sí convergen cuadráticamente:")
for x0 in (0.0, 6.0):
    x, k = newton(polinomio, polinomio_prima, x0)
    print(f"  desde x^(0) = {x0}: x* = {x:.12f} en {k} iteraciones")

###############################################
# 5. Datos para las figuras
###############################################

CARPETA_DATOS.mkdir(exist_ok=True)
guardar_tangentes("newton_ejemplo.dat", f, iteraciones_newton(f, f_prima, 0.1, 4))
guardar_tangentes("newton_cubica.dat", cubica, iteraciones_newton(cubica, cubica_prima, -0.5, 3))
guardar_tangentes("newton_ciclo.dat", raiz_con_signo,
                  iteraciones_newton(raiz_con_signo, raiz_con_signo_prima, 1.0, 2))
guardar_tangentes("newton_doble.dat", polinomio,
                  iteraciones_newton(polinomio, polinomio_prima, 1.5, 4))
print(f"\nTrayectorias guardadas en {CARPETA_DATOS.name}/ (ver graficar_newton.gp)")
