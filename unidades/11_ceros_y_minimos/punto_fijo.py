#!/usr/bin/env python3
"""La ecuación de ejemplo e^(x - sqrt(x)) - x = 0 y el método de punto
fijo.

Ver README.md, secciones "Una ecuación no lineal en una variable",
"Condición", "Orden de convergencia y criterios de paro" e "Iteración
de punto fijo". Las funciones cambio_relativo y punto_fijo viven en
fiscomp/raices.py. Este script:

1. Tabula f(x) = e^(x - sqrt(x)) - x y su derivada, para conocer el
   problema antes de resolverlo, y guarda los datos de las gráficas
   en datos/ (ver graficar_punto_fijo.gp).
2. Calcula el número de condición kappa_f = 1/|f'(x*)| en las dos
   raíces y lo compara con lo que se mueve la raíz al perturbar f.
3. Itera x = g(x) con g(x) = e^(x - sqrt(x)): converge a la raíz de la
   izquierda o truena, según x^(0).
4. Itera x = g(x) con g(x) = ln(x) + sqrt(x): converge a la raíz de la
   derecha o truena.
5. Comprueba la teoría de convergencia: el error se multiplica por
   |g'(x*)| en cada paso, y |x^(k) - x*| <= m/(1 - m) |x^(k) - x^(k-1)|.
"""

from pathlib import Path

from fiscomp.funciones_especiales import exponencial, ln, raiz_cuadrada
from fiscomp.raices import punto_fijo

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """La ecuación de ejemplo (ec. 5.12 de [1]): e^(x - sqrt(x)) - x."""
    return exponencial(x - raiz_cuadrada(x)) - x


def f_prima(x):
    """f'(x) = e^(x - sqrt(x)) (1 - 1/(2 sqrt(x))) - 1."""
    return exponencial(x - raiz_cuadrada(x)) * (1 - 0.5 / raiz_cuadrada(x)) - 1


def g1(x):
    """Primera forma de punto fijo: x = e^(x - sqrt(x))."""
    return exponencial(x - raiz_cuadrada(x))


def g1_prima(x):
    """g1'(x) = f'(x) + 1."""
    return f_prima(x) + 1


def g2(x):
    """Segunda forma de punto fijo: x = ln(x) + sqrt(x)."""
    return ln(x) + raiz_cuadrada(x)


def g2_prima(x):
    """g2'(x) = 1/x + 1/(2 sqrt(x))."""
    return 1 / x + 0.5 / raiz_cuadrada(x)


def telarana(g, x0, n):
    """Puntos (x, y) de la "telaraña" de n pasos de punto fijo:
    (x0, 0) -> (x0, g(x0)) -> (g(x0), g(x0)) -> ... para graficar
    cómo se va de la curva y = g(x) a la recta y = x y de regreso.
    """
    puntos = [(x0, 0.0)]
    x = x0
    for _ in range(n):
        y = g(x)
        puntos.append((x, y))
        puntos.append((y, y))
        x = y
    return puntos


def intentar(g, x0):
    """Corre punto_fijo(g, x0) e imprime el resultado, o el error si
    la iteración truena."""
    try:
        x, k = punto_fijo(g, x0)
    except (OverflowError, ValueError) as error:
        print(f"  x^(0) = {x0:5}: truena, {type(error).__name__}: {error}")
        return
    if x is None:
        print(f"  x^(0) = {x0:5}: no convergió en {k} iteraciones")
    else:
        print(f"  x^(0) = {x0:5}: x* = {x:.10f} en {k:3d} iteraciones")


###############################################
# 1. Conocer el problema
###############################################

print("--- 1. f(x) = e^(x - sqrt(x)) - x y su derivada ---")
print(f"{'x':>6} {'f(x)':>12} {'f´(x)':>12}")
for i in range(1, 13):
    x = 0.25 * i
    print(f"{x:6.2f} {f(x):12.6f} {f_prima(x):12.6f}")
print("f cambia de signo cerca de x = 1 (ahí f(1) = 0 exactamente) y")
print("entre 2.25 y 2.5; f' pasa de negativa a positiva entre las raíces.")

# Datos para las figuras (graficar_punto_fijo.gp)
CARPETA_DATOS.mkdir(exist_ok=True)
ruta = CARPETA_DATOS / "ecuacion_ejemplo.dat"
with open(ruta, "w") as archivo:
    archivo.write("# x  f(x)  f'(x)  g1(x)  g1'(x)  g2(x)  g2'(x)\n")
    for i in range(1, 301):
        x = 0.01 * i
        archivo.write(f"{x:.4f} {f(x):.10e} {f_prima(x):.10e} {g1(x):.10e} "
                      f"{g1_prima(x):.10e} {g2(x):.10e} {g2_prima(x):.10e}\n")
for nombre, g, x0, n in (("telarana_g1.dat", g1, 2.3, 12),
                         ("telarana_g2.dat", g2, 1.2, 12)):
    with open(CARPETA_DATOS / nombre, "w") as archivo:
        archivo.write("# x  y\n")
        for x, y in telarana(g, x0, n):
            archivo.write(f"{x:.10e} {y:.10e}\n")
print(f"Datos de las gráficas guardados en {CARPETA_DATOS.name}/")

# Las dos raíces, como referencia para el resto del script: la de la
# izquierda es exacta; la de la derecha, con una tolerancia muy chica.
x_izq = 1.0
x_der, _ = punto_fijo(g2, 2.49, kmax=1000, tol=1e-14)
print(f"Raíces: x* = {x_izq} y x* = {x_der:.12f}")

###############################################
# 2. Condición
###############################################

print("\n--- 2. Número de condición kappa_f = 1/|f'(x*)| ---")
for x_raiz in (x_izq, x_der):
    print(f"  x* = {x_raiz:.6f}: f'(x*) = {f_prima(x_raiz):9.6f}, "
          f"kappa_f = {1 / abs(f_prima(x_raiz)):.6f}")
print("Si f se mueve en delta (resolvemos f(x) = delta), la raíz se")
print("mueve en ~ delta / f'(x*):")
print(f"{'delta':>8} {'raíz':>10} {'movimiento':>12} {'delta/f´(x*)':>13}")
for delta in (1e-2, 1e-4, 1e-6):
    # f(x) = delta, escrita como x = g1(x) - delta (raíz izquierda) y
    # como x = ln(x + delta) + sqrt(x) (raíz derecha).
    x_nueva, _ = punto_fijo(lambda x: g1(x) - delta, 0.99, tol=1e-14)
    print(f"{delta:8.0e} {'izq.':>10} {x_nueva - x_izq:12.4e} "
          f"{delta / f_prima(x_izq):13.4e}")
    x_nueva, _ = punto_fijo(lambda x: ln(x + delta) + raiz_cuadrada(x),
                            2.49, kmax=1000, tol=1e-14)
    print(f"{delta:8.0e} {'der.':>10} {x_nueva - x_der:12.4e} "
          f"{delta / f_prima(x_der):13.4e}")

###############################################
# 3. Punto fijo con g(x) = e^(x - sqrt(x))
###############################################

print("\n--- 3. Punto fijo con g(x) = e^(x - sqrt(x)) ---")
print("Iteraciones desde x^(0) = 0.99 (k, x^(k), x^(k) - x^(k-1)):")
x, k = punto_fijo(g1, 0.99, imprimir=True)
print(f"Resultado: x* = {x}, en {k} iteraciones")
print("La diferencia entre iteraciones se reduce a la mitad en cada paso.")
print("Con kmax = 10, el for se acaba sin break y entra al else:")
print("  punto_fijo(g1, 0.99, kmax=10) =", punto_fijo(g1, 0.99, kmax=10))
print("Otros valores iniciales:")
for x0 in (1.2, 2.499, 2.49):
    intentar(g1, x0)
print("Desde 2.49 converge, pero a la raíz de la IZQUIERDA.")

###############################################
# 4. Punto fijo con g(x) = ln(x) + sqrt(x)
###############################################

print("\n--- 4. Punto fijo con g(x) = ln(x) + sqrt(x) ---")
for x0 in (0.99, 2.49, 2.499, 1.2):
    intentar(g2, x0)
print("Ahora la de la izquierda es la que no se puede encontrar, y desde")
print("1.2 (muy cerca de x* = 1) converge a la de la DERECHA.")

###############################################
# 5. Convergencia: el error se multiplica por |g'(x*)|
###############################################

print("\n--- 5. Convergencia lineal: |x^(k) - x*| / |x^(k-1) - x*| -> |g'(x*)| ---")
print(f"g1'(1)       = {g1_prima(x_izq):.6f}   g2'(1)       = {g2_prima(x_izq):.6f}")
print(f"g1'({x_der:.4f}) = {g1_prima(x_der):.6f}   "
      f"g2'({x_der:.4f}) = {g2_prima(x_der):.6f}")
for nombre, g, x0, x_raiz in (("g1", g1, 0.99, x_izq), ("g2", g2, 2.49, x_der)):
    print(f"\n{nombre}, desde x^(0) = {x0}:")
    print(f"{'k':>3} {'|x^(k) - x*|':>14} {'cociente':>9}")
    x = x0
    error_anterior = abs(x - x_raiz)
    for k in range(1, 11):
        x = g(x)
        error = abs(x - x_raiz)
        print(f"{k:3d} {error:14.4e} {error / error_anterior:9.4f}")
        error_anterior = error

print("\nCriterio de paro contra error real, |x^(k) - x*| <= m/(1 - m) |x^(k) - x^(k-1)|:")
for nombre, g, g_prima, x0, x_raiz in (("g1", g1, g1_prima, 0.99, x_izq),
                                       ("g2", g2, g2_prima, 2.49, x_der)):
    x, k = punto_fijo(g, x0)
    m = abs(g_prima(x_raiz))
    # Repetimos la última iteración para tener x^(k-1).
    x_anterior = x0
    for _ in range(k - 1):
        x_anterior = g(x_anterior)
    diferencia = abs(x - x_anterior)
    print(f"  {nombre}: m = {m:.4f}, m/(1-m) = {m / (1 - m):.4f}, "
          f"|x^(k) - x^(k-1)| = {diferencia:.3e}, "
          f"cota = {m / (1 - m) * diferencia:.3e}, "
          f"error real = {abs(x - x_raiz):.3e}")
print("Aquí la cota es casi exacta porque g' casi no cambia cerca de x*.")
print("Con m > 0.5 (g2), el error real es mayor que la última diferencia:")
print("el criterio de paro no garantiza los dígitos que parece.")
