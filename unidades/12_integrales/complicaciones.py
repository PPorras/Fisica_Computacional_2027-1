#!/usr/bin/env python3
"""Integrales que no se portan como polinomios: funciones periódicas,
singularidades, intervalos infinitos e integrales en dos dimensiones.

Ver README.md, sección "Complicaciones". Las reglas viven en
fiscomp/integrales.py. Este script:

1. Integra dos funciones periódicas sobre un periodo con el trapecio,
   Simpson y Gauss-Legendre.
2. Singularidades: I_A (singular en x = 0), I_B (derivada singular en
   x = 0), I_C, I_D (singulares en uno y en los dos extremos) e I_E
   (Gauss-Chebyshev).
3. Intervalos infinitos: I_F (cortar el intervalo contra u = 1/x) e
   I_H (de menos infinito a infinito, con u = 1/(1 + x)).
4. Una integral doble con Gauss-Legendre en cada variable, y la
   "maldición de la dimensión".
"""

from fiscomp.funciones_especiales import (PI, coseno, exponencial, factorial, ln,
                                          raiz_cuadrada, seno)
from fiscomp.integrales import gauss_legendre, simpson, trapecio


def serie(termino, kmax=40):
    """Suma termino(k) para k = 0, 1, ..., kmax - 1 (para los valores
    exactos de abajo, que son series que convergen muy rápido)."""
    return sum(termino(k) for k in range(kmax))


def orden(regla, g, a, b, exacto):
    """Orden p estimado de una regla con el integrando g: |E| con 51 y
    101 puntos, y p = log2(|E(51)| / |E(101)|). (Con más puntos el error
    de Simpson ya es tan chico que el redondeo estropea la estimación.)"""
    e1 = abs(exacto - regla(g, a, b, 51))
    e2 = abs(exacto - regla(g, a, b, 101))
    return ln(e1 / e2) / ln(2.0)


###############################################
# 1. Funciones periódicas
###############################################

print("--- 1. Funciones periódicas, integradas sobre un periodo ---")
# Integral de 0 a 2 pi de e^(sin 2x) = 2 pi I_0(1), con la función de
# Bessel modificada I_0(1) = suma_k (1/4)^k / (k!)^2.
exacta_1 = 2 * PI * serie(lambda k: 0.25**k / factorial(k) ** 2)
# Integral de 0 a 2 pi de 1/(2 + cos x) = 2 pi / sqrt(3).
exacta_2 = 2 * PI / raiz_cuadrada(3.0)
for nombre, g, exacta in (("e^(sin 2x)", lambda x: exponencial(seno(2 * x)), exacta_1),
                          ("1/(2 + cos x)", lambda x: 1 / (2 + coseno(x)), exacta_2)):
    print(f"\n{nombre} en [0, 2 pi], exacta = {exacta:.15f}")
    print(f"{'n':>4} {'|E| trapecio':>13} {'|E| Simpson':>13} {'|E| Gauss':>13}")
    for n in (5, 9, 13, 17, 21, 25):
        errores = [abs(exacta - regla(g, 0.0, 2 * PI, n))
                   for regla in (trapecio, simpson, gauss_legendre)]
        print(f"{n:4d} " + " ".join(f"{e:13.2e}" for e in errores))

###############################################
# 2. Singularidades
###############################################

print("\n--- 2. Singularidades ---")

# I_A: integral de 0 a 2 de sin(x)/sqrt(x); con u = sqrt(x), de 0 a sqrt(2)
# de 2 sin(u^2).
print("\nI_A = integral de 0 a 2 de sin(x)/sqrt(x) dx")
try:
    trapecio(lambda x: seno(x) / raiz_cuadrada(x), 0.0, 2.0, 11)
except ZeroDivisionError as error:
    print(f"  Trapecio directo: ZeroDivisionError: {error}")
exacta_A = gauss_legendre(lambda u: 2 * seno(u**2), 0.0, raiz_cuadrada(2.0), 30)
print(f"  Con u = sqrt(x), Gauss con 30 puntos: {exacta_A:.15f}")
print(f"  {'n':>4} {'|E| Gauss directo':>18} {'|E| Gauss con u':>16} {'|E| trapecio con u':>19}")
for n in (5, 10, 20, 40):
    directo = gauss_legendre(lambda x: seno(x) / raiz_cuadrada(x), 0.0, 2.0, n)
    con_u = gauss_legendre(lambda u: 2 * seno(u**2), 0.0, raiz_cuadrada(2.0), n)
    trap_u = trapecio(lambda u: 2 * seno(u**2), 0.0, raiz_cuadrada(2.0), n)
    print(f"  {n:4d} {abs(exacta_A - directo):18.2e} {abs(exacta_A - con_u):16.2e} "
          f"{abs(exacta_A - trap_u):19.2e}")
print("  Gauss (abierto) no evalúa en x = 0 y sí funciona directo, pero converge lento.")

# I_B: integral de 0 a 2 de sqrt(x) sin(x).
print("\nI_B = integral de 0 a 2 de sqrt(x) sin(x) dx (derivada singular en 0)")


def g_B(x):
    return raiz_cuadrada(x) * seno(x)


def g_B_u(u):
    """Con u = sqrt(x): 2 u^2 sin(u^2), de 0 a sqrt(2)."""
    return 2 * u**2 * seno(u**2)


def g_B_resta(x):
    """sqrt(x) (sin x - x): lo que queda al restar la singularidad."""
    return raiz_cuadrada(x) * (seno(x) - x)


RESTA = 8 * raiz_cuadrada(2.0) / 5  # integral de 0 a 2 de sqrt(x) x
exacta_B = gauss_legendre(g_B_u, 0.0, raiz_cuadrada(2.0), 30)
print(f"  Con u = sqrt(x), Gauss con 30 puntos: {exacta_B:.15f}")
print(f"  {'forma':<28} {'orden trapecio':>15} {'orden Simpson':>14}")
for nombre, g, b, extra in (("directa", g_B, 2.0, 0.0),
                            ("u = sqrt(x)", g_B_u, raiz_cuadrada(2.0), 0.0),
                            ("restando la singularidad", g_B_resta, 2.0, RESTA)):
    p_trap = orden(trapecio, g, 0.0, b, exacta_B - extra)
    p_simp = orden(simpson, g, 0.0, b, exacta_B - extra)
    print(f"  {nombre:<28} {p_trap:15.2f} {p_simp:14.2f}")
print("  Directa: el trapecio conserva su orden 2, pero Simpson baja de 4 a 2.5.")

# I_C: integral de 0 a 1 de sin(x)/sqrt(1 - x); con u = 1 - x y v = sqrt(u),
# de 0 a 1 de 2 sin(1 - v^2).
print("\nI_C = integral de 0 a 1 de sin(x)/sqrt(1 - x) dx")
for n in (5, 10, 20):
    print(f"  Gauss, n = {n:2d}: directo = {gauss_legendre(lambda x: seno(x) / raiz_cuadrada(1 - x), 0.0, 1.0, n):.12f}"
          f",  con v = sqrt(1 - x): {gauss_legendre(lambda v: 2 * seno(1 - v**2), 0.0, 1.0, n):.15f}")

# I_D: integral de 0 a 1 de sin(x)/sqrt(x(1 - x)), partida en x = 1/2.
print("\nI_D = integral de 0 a 1 de sin(x)/sqrt(x (1 - x)) dx, partida en x = 1/2")
c = 1 / raiz_cuadrada(2.0)
for n in (5, 10, 20):
    izquierda = gauss_legendre(lambda u: 2 * seno(u**2) / raiz_cuadrada(1 - u**2), 0.0, c, n)
    derecha = gauss_legendre(lambda v: 2 * seno(1 - v**2) / raiz_cuadrada(1 - v**2), 0.0, c, n)
    print(f"  Gauss, n = {n:2d} en cada mitad: {izquierda + derecha:.15f}")

# I_E: Gauss-Chebyshev, nodos x_k = cos((2k + 1) pi / (2n)) y pesos pi/n.
print("\nI_E = integral de -1 a 1 de sin(x)/sqrt(1 - x^2) dx, con Gauss-Chebyshev")


def gauss_chebyshev(g, n):
    """Integral de -1 a 1 de g(x)/sqrt(1 - x^2) con n puntos."""
    return PI / n * sum(g(coseno((2 * k + 1) * PI / (2 * n))) for k in range(n))


print(f"  n = 5: {gauss_chebyshev(seno, 5):.3e}  (el integrando es impar: I_E = 0)")
# Con cos x en lugar de sin x: pi J_0(1), J_0(1) = suma_k (-1/4)^k / (k!)^2.
exacta_E = PI * serie(lambda k: (-0.25) ** k / factorial(k) ** 2)
for n in (2, 3, 5, 8):
    print(f"  Con cos x en lugar de sin x, n = {n}: |E| = {abs(exacta_E - gauss_chebyshev(coseno, n)):.2e}")

###############################################
# 3. Intervalos infinitos
###############################################

print("\n--- 3. Intervalos infinitos ---")

# I_F: integral de 1 a infinito de e^(-x)/(x + 1) = e E_1(2), con
# E_1(x) = -gamma - ln x - suma_{k>=1} (-x)^k / (k k!).
GAMMA = 0.5772156649015329  # constante de Euler-Mascheroni
e1_de_2 = -GAMMA - ln(2.0) - serie(lambda k: (-2.0) ** (k + 1) / ((k + 1) * factorial(k + 1)), 60)
exacta_F = exponencial(1.0) * e1_de_2
print(f"\nI_F = integral de 1 a infinito de e^(-x)/(x + 1) dx = e E_1(2) = {exacta_F:.15f}")


def g_F(x):
    return exponencial(-x) / (x + 1)


print("  Cortando el intervalo en L, Simpson con 101 puntos:")
for L in (5.0, 10.0, 20.0, 40.0):
    print(f"    L = {L:4.0f}: |E| = {abs(exacta_F - simpson(g_F, 1.0, L, 101)):.2e}")


def g_F_u(u):
    """Con u = 1/x: e^(-1/u) / (u (u + 1)), de 0 a 1. En u = 0 vale 0 (el
    límite), aunque evaluar la fórmula ahí divide entre cero."""
    if u == 0:
        return 0.0
    return exponencial(-1 / u) / (u * (u + 1))


print("  Con u = 1/x (el integrando tiende a 0 en u = 0):")
for n in (11, 51, 101):
    print(f"    n = {n:3d}: |E| Simpson = {abs(exacta_F - simpson(g_F_u, 0.0, 1.0, n)):.2e}, "
          f"|E| Gauss = {abs(exacta_F - gauss_legendre(g_F_u, 0.0, 1.0, n)):.2e}")

# I_H: integral de -infinito a infinito de e^(-x^2)/sqrt(x^2 + 1) = 2 veces
# la de 0 a infinito; con u = 1/(1 + x), x = (1 - u)/u y dx = -du/u^2.
print("\nI_H = integral de -infinito a infinito de e^(-x^2)/sqrt(x^2 + 1) dx")


def g_H_u(u):
    """2 e^(-x^2) / (sqrt(x^2 + 1) u^2) con x = (1 - u)/u; vale 0 en u = 0."""
    if u == 0:
        return 0.0
    x = (1 - u) / u
    return 2 * exponencial(-x**2) / (raiz_cuadrada(x**2 + 1) * u**2)


for n in (10, 20, 40, 80):
    print(f"  n = {n:2d}: Gauss = {gauss_legendre(g_H_u, 0.0, 1.0, n):.15f}, "
          f"Simpson = {simpson(g_H_u, 0.0, 1.0, n + 1):.15f}")

###############################################
# 4. Varias dimensiones
###############################################

print("\n--- 4. Integral doble de e^(-(x^2 + y^2)) en [0, 1] x [0, 1] ---")
# Se factoriza: (integral de 0 a 1 de e^(-x^2))^2, y esa integral es
# suma_k (-1)^k / (k! (2k + 1)).
exacta_2d = serie(lambda k: (-1) ** k / (factorial(k) * (2 * k + 1))) ** 2
print(f"Exacta: {exacta_2d:.15f}")


def g_2d(x, y):
    return exponencial(-(x**2 + y**2))


def gauss_legendre_2d(g, a, b, n):
    """Integral doble de g(x, y) en [a, b] x [a, b] con n puntos de
    Gauss-Legendre en cada variable (teorema de Fubini): primero
    F(y) = integral de g(x, y) dx, luego la integral de F(y) dy."""
    def F(y):
        return gauss_legendre(lambda x: g(x, y), a, b, n)
    return gauss_legendre(F, a, b, n)


print(f"{'n':>3} {'evaluaciones n^2':>17} {'|E|':>10}")
for n in range(2, 9):
    print(f"{n:3d} {n**2:17d} {abs(exacta_2d - gauss_legendre_2d(g_2d, 0.0, 1.0, n)):10.2e}")

print("\nMaldición de la dimensión: si el error es O(h^p) en una dimensión, en")
print("d dimensiones es O(y^(-p/d)) con y = n^d evaluaciones. Al duplicar y,")
print("el error se divide entre 2^(p/d). Para Simpson (p = 4):")
for d in (1, 2, 3, 10, 100):
    print(f"  d = {d:3d}: entre {2 ** (4 / d):.3f}")
print(f"Monte Carlo (unidad siguiente): entre sqrt(2) = {raiz_cuadrada(2.0):.3f} para cualquier d.")
