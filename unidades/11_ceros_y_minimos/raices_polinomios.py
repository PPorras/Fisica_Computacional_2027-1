#!/usr/bin/env python3
"""Las raíces de los polinomios de Legendre: una por una con Newton y
todas a la vez con la matriz compañera.

Ver README.md, sección "Ceros de polinomios". Las funciones viven en
fiscomp/polinomios.py. Este script:

1. Encuentra las 9 raíces de P_9(x) con Newton (raices_legendre),
   evaluando P_9 con la recurrencia de Bonnet, sin coeficientes; las
   compara con las cotas de la ec. 5.67 de [1] y con lo que da [1].
2. Evalúa P_n con sus coeficientes (Horner) en lugar de la recurrencia
   y busca las raíces con Newton, para n = 10, 20, ..., 50: con n
   grande, el redondeo al evaluar destruye las raíces.
3. Construye la matriz compañera de P_9, comprueba que el vector
   (1, x*, x*^2, ..., x*^8) es eigenvector con eigenvalor x*, y busca
   todas las raíces con el método QR: sin desplazamiento falla (hay
   una raíz cero y pares +-x*), con desplazamiento funciona. Con el
   polinomio de Wilkinson, en cambio, no da nada útil.
4. Guarda P_9(x) y sus raíces en datos/ (ver graficar_legendre.gp).
"""

from pathlib import Path

from fiscomp.algebra_lineal import metodo_qr, residuo_eigen
from fiscomp.funciones_especiales import PI, coseno
from fiscomp.polinomios import (coeficientes_desde_raices, coeficientes_legendre, horner,
                                legendre, matriz_companera, raices_companera,
                                raices_legendre)
from fiscomp.raices import newton

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"

###############################################
# 1. Una raíz a la vez: Newton
###############################################

print("--- 1. Las raíces de P_9(x) con Newton ---")
n = 9
raices = raices_legendre(n)
print(f"{'i':>2} {'cota inferior':>14} {'x_i^(0)':>12} {'cota superior':>14} "
      f"{'x_i* (Newton)':>20} {'|P_9(x_i*)|':>12}")
for i in range(n // 2):
    # La i-ésima raíz desde la derecha: raices[n - 1 - i].
    cota_inferior = coseno(PI * (2 * i + 2) / (2 * n + 1))
    cota_superior = coseno(PI * (2 * i + 1) / (2 * n + 1))
    x0 = coseno(PI * (4 * i + 3) / (4 * n + 2))
    raiz = raices[n - 1 - i]
    print(f"{i:2d} {cota_inferior:14.8f} {x0:12.8f} {cota_superior:14.8f} "
          f"{raiz:20.16f} {abs(legendre(n, raiz)[0]):12.2e}")
print("(La ec. 5.67 de [1] escribe las cotas en el otro orden: el coseno decrece.)")
print("Todas las raíces, de menor a mayor:")
print("  " + ", ".join(f"{x:.8f}" for x in raices))
print("Lo que da [1]: -0.96816024 -0.83603111 -0.61337143 -0.32425342 0. 0.32425342")
print("               0.61337143 0.83603111 0.96816024")

print("\nIteraciones de Newton para la mayor raíz, desde x^(0) = "
      f"{coseno(PI * 3 / (4 * n + 2)):.8f}:")
newton(lambda x: legendre(n, x)[0], lambda x: legendre(n, x)[1],
       coseno(PI * 3 / (4 * n + 2)), imprimir=True)

###############################################
# 2. Lo mismo, pero con los coeficientes
###############################################

print("\n--- 2. Evaluar P_n con sus coeficientes en lugar de la recurrencia ---")
print("Para cada n: el coeficiente más grande de P_n, el peor |P_n(x*)| en las raíces")
print("de raices_legendre (evaluado de las dos formas), y el peor error de las raíces")
print("que da Newton si P_n y P_n' se evalúan con horner y los coeficientes.")
print(f"{'n':>3} {'max |ck|':>10} {'|P_n| recurrencia':>18} {'|P_n| coeficientes':>19} "
      f"{'error raíz':>11} {'no convergió':>13}")
for n in (10, 20, 30, 40, 50):
    c = coeficientes_legendre(n)
    raices_n = raices_legendre(n)
    peor_recurrencia = max(abs(legendre(n, x)[0]) for x in raices_n)
    peor_coeficientes = max(abs(horner(c, x)[0]) for x in raices_n)
    peor_error = 0.0
    sin_converger = 0
    for i in range(n // 2):
        x0 = coseno(PI * (4 * i + 3) / (4 * n + 2))
        x, k = newton(lambda x: horner(c, x)[0], lambda x: horner(c, x)[1], x0)
        if x is None:
            sin_converger += 1
        else:
            peor_error = max(peor_error, abs(x - raices_n[n - 1 - i]))
    print(f"{n:3d} {max(abs(ck) for ck in c):10.2e} {peor_recurrencia:18.2e} "
          f"{peor_coeficientes:19.2e} {peor_error:11.2e} {sin_converger:7d} de {n // 2}")
print("|P_n(x)| <= 1 en [-1, 1], pero con n = 50 la evaluación con coeficientes da")
print("valores mucho mayores en las raíces: es puro error de redondeo, porque los")
print("coeficientes son enormes y de signos alternados (se cancelan al sumar).")

###############################################
# 3. Todas las raíces a la vez: la matriz compañera
###############################################

print("\n--- 3. La matriz compañera de P_9 ---")
n = 9
c = coeficientes_legendre(n)
print("Coeficientes de P_9 (c0, ..., c9):")
print("  " + ", ".join(f"{ck:g}" for ck in c))
C = matriz_companera(c)
print("Matriz compañera (renglón de abajo: -ck/c9):")
for renglon in C.data:
    print("  " + " ".join(f"{a:7.3f}" for a in renglon))

raiz = raices[-1]
v = [raiz**k for k in range(n)]
print(f"\nCon x* = {raiz:.8f} (la mayor raíz) y v = (1, x*, ..., x*^8):")
print(f"  ||C v - x* v|| / ||v|| = {residuo_eigen(C, raiz, v):.2e}")

print("\nMétodo QR sobre C, sin desplazamiento:")
try:
    metodo_qr(C)
except ZeroDivisionError as error:
    print(f"  ZeroDivisionError: {error}  (x* = 0 es raíz: C es singular)")
c8 = coeficientes_legendre(8)
print("Con P_8 (sin raíz cero), la diagonal de A^(k) después de 100 iteraciones:")
print("  " + ", ".join(f"{a:.3g}" for a in metodo_qr(matriz_companera(c8))))
print("  (no se mueve de cero: las raíces vienen en pares +-x*, del mismo valor absoluto)")

print("\nCon desplazamiento s = -2 (las raíces de C - sI quedan entre 1 y 3):")
raices_qr = raices_companera(c, desplazamiento=-2.0)
print(f"{'Newton':>20} {'matriz compañera':>20} {'diferencia':>11}")
for x_newton, x_qr in zip(raices, raices_qr):
    print(f"{x_newton:20.16f} {x_qr:20.16f} {abs(x_newton - x_qr):11.2e}")
print("(Con kmax = 1000 iteraciones del método QR; con 500 la diferencia es ~4e-11:")
print(" las raíces desplazadas están juntas, entre 1 y 3, y QR converge despacio.)")

print("\nLa matriz compañera del polinomio de Wilkinson (sin perturbar), cuyo renglón")
print("de abajo va de 210 a 2.4e18 en valor absoluto:")
W = [float(ck) for ck in coeficientes_desde_raices(range(1, 21))]
raices_W = raices_companera(W)
print("  " + ", ".join(f"{x:.3g}" for x in raices_W))
print("  (deberían ser 1, 2, ..., 20: este método QR, el más sencillo, no sirve aquí)")

###############################################
# 4. Datos para la figura
###############################################

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "legendre.dat", "w") as archivo:
    archivo.write("# x  P_9(x)  P_9'(x)\n")
    for j in range(1, 400):
        x = -1.0 + 2.0 * j / 400
        p, dp = legendre(n, x)
        archivo.write(f"{x:.6f} {p:.10e} {dp:.10e}\n")
with open(CARPETA_DATOS / "legendre_raices.dat", "w") as archivo:
    archivo.write("# raíces de P_9 con Newton\n")
    for x in raices:
        archivo.write(f"{x:.16f} 0.0\n")
print(f"\nDatos de la figura guardados en {CARPETA_DATOS.name}/")
