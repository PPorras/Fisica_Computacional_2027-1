#!/usr/bin/env python3
"""La cuadratura de Gauss-Legendre: el caso n = 2, los nodos y los
pesos, su exactitud para polinomios, su convergencia con el potencial
de la varilla y su fórmula de error.

Ver README.md, sección "Cuadratura gaussiana". Las funciones viven en
fiscomp/integrales.py (y usan raices_legendre y legendre de
fiscomp/polinomios.py). Este script:

1. Comprueba la regla de dos puntos x = -1/sqrt(3), 1/sqrt(3) con
   monomios.
2. Imprime los nodos y los pesos para n = 2, ..., 5, y revisa que los
   pesos sean positivos y sumen 2.
3. Comprueba que n puntos integran exactamente x^k hasta k = 2n - 1, y
   ya no x^(2n).
4. Integra el potencial de la varilla con n = 1, ..., 12 puntos y lo
   compara con Simpson; guarda los datos en datos/ (ver
   graficar_gauss_legendre.gp).
5. Comprueba la fórmula del error con e^x en [0, 1], cuya derivada
   2n-ésima está entre 1 y e.
"""

from pathlib import Path

from fiscomp.funciones_especiales import exponencial, factorial, ln, raiz_cuadrada
from fiscomp.integrales import gauss_legendre, gauss_legendre_parametros, simpson

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """El integrando del potencial de la varilla (ec. 7.2 de [1])."""
    return 1 / raiz_cuadrada(x**2 + 1)


EXACTO = ln(1 + raiz_cuadrada(2.0))

###############################################
# 1. El caso n = 2, a mano
###############################################

print("--- 1. Dos puntos: c0 = c1 = 1, x0 = -1/sqrt(3), x1 = 1/sqrt(3) ---")
x1 = 1 / raiz_cuadrada(3.0)
print(f"{'k':>3} {'exacta':>10} {'f(x0) + f(x1)':>15}")
for k in range(6):
    exacta = (1 - (-1) ** (k + 1)) / (k + 1)  # integral de -1 a 1 de x^k
    print(f"{k:3d} {exacta:10.6f} {(-x1) ** k + x1**k:15.6f}")
print("Exacta hasta x^3 con solo dos puntos (Simpson necesita tres).")

###############################################
# 2. Nodos y pesos
###############################################

print("\n--- 2. Nodos y pesos en [-1, 1] ---")
for n in range(2, 6):
    nodos, pesos = gauss_legendre_parametros(n)
    print(f"n = {n}:")
    for x, c in zip(nodos, pesos):
        print(f"   x = {x:19.16f}   c = {c:18.16f}")
    print(f"   suma de los pesos - 2 = {sum(pesos) - 2:.1e}")
for n in (20, 50):
    nodos, pesos = gauss_legendre_parametros(n)
    print(f"n = {n}: peso mínimo = {min(pesos):.4e} (en x = {nodos[0]:.6f}), "
          f"suma - 2 = {sum(pesos) - 2:.1e}")

###############################################
# 3. Exacta hasta grado 2n - 1
###############################################

print("\n--- 3. Error al integrar x^k en [-1, 1] con n puntos ---")
for n in (3, 4, 5):
    nodos, pesos = gauss_legendre_parametros(n)
    for k in (2 * n - 1, 2 * n):
        exacta = (1 - (-1) ** (k + 1)) / (k + 1)
        aproximada = sum(c * x**k for x, c in zip(nodos, pesos))
        print(f"n = {n}, x^{k:<2d}: exacta - aproximada = {exacta - aproximada:10.2e}")

###############################################
# 4. El potencial de la varilla
###############################################

print("\n--- 4. Potencial de la varilla con Gauss-Legendre ---")
print(f"{'n':>3} {'aproximación':>18} {'|E|':>10} {'|E| anterior / |E|':>19}")
anterior = None
CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "errores_gauss.dat", "w") as archivo:
    archivo.write("# n  |E| Gauss-Legendre  |E| Simpson (con n puntos, n impar)\n")
    for n in range(1, 13):
        valor = gauss_legendre(f, 0.0, 1.0, n)
        error = abs(EXACTO - valor)
        razon = f"{anterior / error:19.1f}" if anterior and error > 0 else ""
        print(f"{n:3d} {valor:18.15f} {error:10.2e} {razon}")
        anterior = error
        error_simpson = abs(EXACTO - simpson(f, 0.0, 1.0, n)) if n % 2 == 1 and n >= 3 else -1
        archivo.write(f"{n} {error:.6e} {error_simpson:.6e}\n")
    # Simpson con más puntos, para la figura
    for n in range(13, 130, 2):
        archivo.write(f"{n} -1 {abs(EXACTO - simpson(f, 0.0, 1.0, n)):.6e}\n")
print(f"Datos guardados en {CARPETA_DATOS.name}/errores_gauss.dat")
print("Para |E| < 1e-11: Gauss con 8 puntos, Simpson con 129 puntos,")
print("Romberg con 69 evaluaciones y el trapecio con 65537 puntos.")

###############################################
# 5. La fórmula del error
###############################################

print("\n--- 5. Fórmula del error con f(x) = e^x en [0, 1] ---")
print("E = K f^(2n)(xi) con K = (b - a)^(2n+1) (n!)^4 / ((2n + 1) [(2n)!]^3);")
print("como 1 <= e^xi <= e, debe cumplirse K <= E <= e K.")
exacta = exponencial(1.0) - 1
print(f"{'n':>3} {'K':>11} {'E real':>11} {'e K':>11} {'K en [-1, 1]':>13}")
for n in range(1, 7):
    K = factorial(n) ** 4 / ((2 * n + 1) * factorial(2 * n) ** 3)  # (b - a) = 1
    K_estandar = 2 ** (2 * n + 1) * K  # la misma fórmula con b - a = 2
    error = exacta - gauss_legendre(exponencial, 0.0, 1.0, n)
    print(f"{n:3d} {K:11.3e} {error:11.3e} {exponencial(1.0) * K:11.3e} {K_estandar:13.3e}")
print("La fórmula para [-1, 1] sobrestima el error en [0, 1] por un factor 2^(2n+1).")
