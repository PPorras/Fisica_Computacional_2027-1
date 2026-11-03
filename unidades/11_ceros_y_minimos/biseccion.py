#!/usr/bin/env python3
"""El método de bisección con la ecuación de ejemplo
e^(x - sqrt(x)) - x = 0.

Ver README.md, sección "Método de bisección". La función biseccion
vive en fiscomp/raices.py. Este script:

1. Encuentra las dos raíces con intervalos iniciales anchos,
   iteración por iteración, y guarda los intervalos de la raíz
   derecha en datos/ (ver graficar_biseccion.gp).
2. Compara el error real |x^(k) - x*| con la cota (b - a)/2^(k+1).
3. Muestra por qué hay que revisar el caso f(x2) = 0: con el
   intervalo (0, 2), el primer punto medio es exactamente la raíz.
4. Muestra dos casos en los que bisección no sirve: un intervalo que
   no encierra una raíz y un polo (tan en pi/2) en el intervalo.
"""

from pathlib import Path

from fiscomp.funciones_especiales import exponencial, raiz_cuadrada, tangente, PI
from fiscomp.raices import biseccion, cambio_relativo

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """La ecuación de ejemplo (ec. 5.12 de [1]): e^(x - sqrt(x)) - x."""
    return exponencial(x - raiz_cuadrada(x)) - x


def biseccion_sin_revisar_cero(f, x0, x1, kmax=200, tol=1e-8):
    """Bisección SIN el caso f(x2) == 0, como en [1] (bisection). Solo
    para la parte 3: no la usen."""
    f0 = f(x0)
    x2 = (x0 + x1) / 2
    for k in range(1, kmax):
        f2 = f(x2)
        if f0 * f2 < 0:
            x1 = x2
        else:
            x0, f0 = x2, f2
        x2_nuevo = (x0 + x1) / 2
        if cambio_relativo(x2, x2_nuevo) < tol:
            break
        x2 = x2_nuevo
    else:
        return None, kmax
    return x2_nuevo, k


def intervalos_biseccion(f, a, b, n):
    """Los primeros n intervalos (x0, x1) y puntos medios x2 de la
    bisección en (a, b), para graficarlos."""
    x0, x1 = a, b
    f0 = f(x0)
    renglones = []
    for k in range(n):
        x2 = (x0 + x1) / 2
        renglones.append((k, x0, x1, x2))
        f2 = f(x2)
        if f0 * f2 < 0:
            x1 = x2
        else:
            x0, f0 = x2, f2
    return renglones


###############################################
# 1. Las dos raíces
###############################################

print("--- 1. Bisección con f(x) = e^(x - sqrt(x)) - x ---")
print("k, x^(k), |x^(k) - x^(k-1)|, |f(x^(k))|")
for a, b in ((0.0, 1.5), (1.5, 3.0)):
    print(f"\nIntervalo inicial ({a}, {b}):")
    x, k = biseccion(f, a, b, imprimir=True)
    print(f"Resultado: x* = {x}, en {k} iteraciones")
print("\nLa diferencia entre puntos medios se reduce EXACTAMENTE a la mitad")
print("en cada paso. |f| baja en general, pero no en cada paso: en la raíz")
print("derecha sube y baja (k = 4 a 5, 7 a 8, 10 a 11, ...).")

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "biseccion.dat", "w") as archivo:
    archivo.write("# k  x0  x1  x2 (punto medio = x^(k))\n")
    for k, x0, x1, x2 in intervalos_biseccion(f, 1.5, 3.0, 6):
        archivo.write(f"{k} {x0:.10f} {x1:.10f} {x2:.10f}\n")
print(f"Intervalos guardados en {CARPETA_DATOS.name}/biseccion.dat")

###############################################
# 2. Error real contra la cota (b - a)/2^(k+1)
###############################################

print("\n--- 2. Error real contra la cota (b - a)/2^(k+1), intervalo (1.5, 3) ---")
# Raíz de referencia: bisección hasta que el intervalo ya no se puede
# partir (tol muy chica).
x_der, _ = biseccion(f, 1.5, 3.0, tol=1e-15)
a, b = 1.5, 3.0
print(f"{'k':>3} {'x^(k)':>14} {'|x^(k) - x*|':>14} {'cota':>12}")
for k, x0, x1, x2 in intervalos_biseccion(f, a, b, 12):
    cota = (b - a) / 2 ** (k + 1)
    print(f"{k:3d} {x2:14.10f} {abs(x2 - x_der):14.4e} {cota:12.4e}")
print("El error real nunca pasa la cota, pero no baja a la mitad en cada")
print("paso: a veces el punto medio cae muy cerca de x* por suerte.")

###############################################
# 3. El caso f(x2) = 0
###############################################

print("\n--- 3. Intervalo (0, 2): el primer punto medio es x = 1, la raíz ---")
print(f"f(1) = {f(1.0)}  (exactamente cero)")
x, k = biseccion_sin_revisar_cero(f, 0.0, 2.0)
print(f"Sin revisar f(x2) == 0: x = {x:.10f}, f(x) = {f(x):.6f}  <-- ¡no es raíz!")
x, k = biseccion(f, 0.0, 2.0)
print(f"Con fiscomp.raices.biseccion: x = {x}, en {k} iteración")

###############################################
# 4. Cuándo bisección no sirve
###############################################

print("\n--- 4. Cuándo bisección no sirve ---")
print("a) Un intervalo que no encierra una raíz, (0.5, 3) (f > 0 en los dos extremos):")
try:
    biseccion(f, 0.5, 3.0)
except ValueError as error:
    print(f"   ValueError: {error}")
print("   (con (1.2, 2.2), f < 0 en ambos extremos y hay 0 raíces adentro;")
print("    con (0.5, 3), f > 0 en ambos extremos y hay 2 raíces adentro)")

print("b) El pozo finito de motivacion.py, f(xi) = xi tan(xi) - sqrt(16 - xi^2),")
print("   en (1.5, 1.75), donde f cambia de signo por el polo de tan en pi/2:")


def pozo_par(xi):
    return xi * tangente(xi) - raiz_cuadrada(16.0 - xi**2)


xi, k = biseccion(pozo_par, 1.5, 1.75)
print(f"   bisección da xi = {xi:.10f} (pi/2 = {PI / 2:.10f}), "
      f"con |f(xi)| = {abs(pozo_par(xi)):.3e}")
xi, k = biseccion(pozo_par, 1.0, 1.5)
print(f"   la raíz de verdad, en (1, 1.5): xi = {xi:.10f}, "
      f"|f(xi)| = {abs(pozo_par(xi)):.3e}")
