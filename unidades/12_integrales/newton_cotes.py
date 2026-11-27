#!/usr/bin/env python3
"""Las reglas del rectángulo, del trapecio y de Simpson con el
potencial de una varilla cargada, Phi = integral de 0 a 1 de
dx / sqrt(x^2 + 1) = ln(1 + sqrt(2)).

Ver README.md, sección "Reglas de Newton-Cotes". Las reglas viven en
fiscomp/integrales.py. Este script:

1. Compara las tres reglas con n = 51 puntos.
2. Compara el error real con el que predicen las fórmulas de error
   (usando que (b - a) f^(k)(xi) es la integral de f^(k), es decir, una
   diferencia de f^(k-1) en los extremos).
3. Comprueba para qué grado de polinomio es exacta cada regla.
4. Calcula el error de las tres reglas para n = 3, 5, 9, ...,
   2^20 + 1 puntos, estima el orden y guarda los datos en datos/ (ver
   graficar_newton_cotes.gp).
"""

from pathlib import Path

from fiscomp.funciones_especiales import ln, raiz_cuadrada
from fiscomp.integrales import rectangulo, simpson, trapecio

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def f(x):
    """El integrando del potencial de la varilla (ec. 7.2 de [1])."""
    return 1 / raiz_cuadrada(x**2 + 1)


def f_prima(x):
    """f'(x) = -x / (1 + x^2)^(3/2)."""
    return -x / (1 + x**2) ** 1.5


def f_tercera(x):
    """f'''(x) = x (9 - 6 x^2) / (1 + x^2)^(7/2)."""
    return x * (9 - 6 * x**2) / (1 + x**2) ** 3.5


EXACTO = ln(1 + raiz_cuadrada(2.0))
A, B = 0.0, 1.0
REGLAS = (rectangulo, trapecio, simpson)

###############################################
# 1. Las tres reglas con n = 51
###############################################

print("--- 1. Las tres reglas con n = 51 puntos (h = 0.02) ---")
print(f"Valor exacto: ln(1 + sqrt(2)) = {EXACTO:.15f}")
n = 51
print(f"{'regla':<12} {'aproximación':>18} {'E = exacto - aprox.':>20}")
for regla in REGLAS:
    valor = regla(f, A, B, n)
    print(f"{regla.__name__:<12} {valor:18.15f} {EXACTO - valor:20.4e}")

###############################################
# 2. El error predicho por las fórmulas
###############################################

print("\n--- 2. Error real contra error predicho (n = 51) ---")
h = (B - A) / (n - 1)
# (b - a) f'(xi) = f(b) - f(a), y lo mismo con las demás derivadas.
predicciones = {
    rectangulo: h / 2 * (f(B) - f(A)),
    trapecio: -h**2 / 12 * (f_prima(B) - f_prima(A)),
    simpson: -h**4 / 180 * (f_tercera(B) - f_tercera(A)),
}
print(f"{'regla':<12} {'E real':>14} {'E predicho':>14}")
for regla in REGLAS:
    real = EXACTO - regla(f, A, B, n)
    print(f"{regla.__name__:<12} {real:14.6e} {predicciones[regla]:14.6e}")

###############################################
# 3. ¿Para qué polinomios es exacta cada regla?
###############################################

print("\n--- 3. Integral de x^k en [0, 1] con n = 5 puntos ---")
print("(el valor exacto es 1/(k + 1); se muestra exacto - aproximado)")
print(f"{'k':>3} {'rectangulo':>14} {'trapecio':>14} {'simpson':>14}")
for k in range(6):
    def monomio(x):
        return x**k
    errores = [1 / (k + 1) - regla(monomio, 0.0, 1.0, 5) for regla in REGLAS]
    print(f"{k:3d} " + " ".join(f"{e:14.3e}" for e in errores))
print("El rectángulo es exacto solo para constantes, el trapecio hasta")
print("grado 1 y Simpson hasta grado 3 (¡no solo 2!).")

###############################################
# 4. El error contra el número de puntos
###############################################

print("\n--- 4. |E| contra el número de puntos n = 2^k + 1 ---")
print(f"{'n':>9} {'rectangulo':>12} {'trapecio':>12} {'simpson':>12}")
CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "errores_newton_cotes.dat", "w") as archivo:
    archivo.write("# n  h  |E| rectangulo  |E| trapecio  |E| simpson\n")
    for k in range(1, 21):
        n = 2**k + 1
        errores = [abs(EXACTO - regla(f, A, B, n)) for regla in REGLAS]
        archivo.write(f"{n} {1 / (n - 1):.6e} " + " ".join(f"{e:.6e}" for e in errores) + "\n")
        if k % 2 == 0:
            print(f"{n:9d} " + " ".join(f"{e:12.3e}" for e in errores))
print(f"Datos guardados en {CARPETA_DATOS.name}/errores_newton_cotes.dat")

print("\nOrden estimado p (al duplicar los paneles, |E| se divide entre 2^p):")
for regla, orden_teorico in zip(REGLAS, (1, 2, 4)):
    e1 = abs(EXACTO - regla(f, A, B, 65))
    e2 = abs(EXACTO - regla(f, A, B, 129))
    print(f"  {regla.__name__:<12} |E(65)| / |E(129)| = {e1 / e2:7.2f}  "
          f"-> p = {ln(e1 / e2) / ln(2.0):.2f}  (teórico: {orden_teorico})")
