#!/usr/bin/env python3
"""Integración de Monte Carlo en una dimensión: muestreo uniforme,
muestreo por transformada inversa y muestreo por importancia.

Ver README.md, secciones "Cuadratura de Monte Carlo" y "Más allá de la
distribución uniforme". Las funciones viven en fiscomp/montecarlo.py.
Este script:

1. Integra el potencial de la varilla, 1/sqrt(x^2 + 1) de 0 a 1, con
   muestreo uniforme y con muestreo por importancia (w lineal), para
   n = 10^2, ..., 10^6, y compara el error real con la barra de error.
2. Repite 2000 veces el cálculo uniforme con n = 100 (cada vez con otra
   semilla) para ver qué significa la barra de error: ¿en qué fracción
   de las veces el valor exacto cae dentro de +-1 y +-2 barras?
3. Integra e^(-x) sen x de 1 a 3 con muestreo uniforme y con muestreo
   exponencial (transformada inversa), hasta n = 10^5.
4. Guarda en datos/ la barra de error contra n (de 10 a 10^5) de los
   cuatro cálculos anteriores (ver graficar_montecarlo.gp).
5. Compara con Simpson y Gauss-Legendre (unidad 12).
"""

from pathlib import Path

from fiscomp.funciones_especiales import coseno, exponencial, ln, raiz_cuadrada, seno
from fiscomp.integrales import gauss_legendre, simpson
from fiscomp.montecarlo import montecarlo, montecarlo_importancia

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"

###############################################
# Las dos integrales y sus funciones de peso
###############################################


def f_varilla(x):
    """El integrando del potencial de la varilla (ec. 7.202 de [1])."""
    return 1 / raiz_cuadrada(x**2 + 1)


EXACTO_VARILLA = ln(1 + raiz_cuadrada(2.0))

# Peso lineal w(x) = c0 + c1 x en [0, 1], con f(0)/w(0) = f(1)/w(1) e
# integral de w igual a 1 (ec. 7.204 de [1]).
C0 = 4 - 2 * raiz_cuadrada(2.0)
C1 = -6 + 4 * raiz_cuadrada(2.0)


def w_lineal(x):
    return C0 + C1 * x


def g_inversa_lineal(u):
    """Inversa de g(x) = c0 x + c1 x^2 / 2 (la raíz que va de 0 a 1), ec. 7.206 de [1]."""
    return (-C0 + raiz_cuadrada(2 * C1 * u + C0**2)) / C1


def f_seno(x):
    """e^(-x) sen x, el integrando de la ec. 7.197 de [1]."""
    return exponencial(-x) * seno(x)


def primitiva_seno(x):
    return -exponencial(-x) * (seno(x) + coseno(x)) / 2


EXACTO_SENO = primitiva_seno(3.0) - primitiva_seno(1.0)

# Peso exponencial w(x) = e^(-x) / Z en [1, 3], normalizado a 1 con
# Z = e^(-1) - e^(-3). Su acumulada es g(x) = (e^(-1) - e^(-x)) / Z, que
# se invierte a mano: x = -ln(e^(-1) - Z u).
Z_EXP = exponencial(-1.0) - exponencial(-3.0)


def w_exponencial(x):
    return exponencial(-x) / Z_EXP


def g_inversa_exponencial(u):
    return -ln(exponencial(-1.0) - Z_EXP * u)


###############################################
# 1. La varilla: uniforme contra importancia
###############################################

print("--- 1. Integral de 1/sqrt(x^2 + 1) de 0 a 1 ---")
print(f"Exacta: ln(1 + sqrt 2) = {EXACTO_VARILLA:.11f}")
print(f"w(x) = c0 + c1 x con c0 = {C0:.6f}, c1 = {C1:.6f}; f/w varía entre "
      f"{f_varilla(0) / w_lineal(0):.4f} y {f_varilla(0.5) / w_lineal(0.5):.4f}")
print(f"{'n':>8} {'uniforme':>12} {'barra':>11} {'|error|/barra':>13}"
      f" {'importancia':>12} {'barra':>11} {'|error|/barra':>13}")
for k in range(2, 7):
    n = 10**k
    valor_u, barra_u = montecarlo(f_varilla, 0.0, 1.0, n)
    valor_i, barra_i = montecarlo_importancia(f_varilla, w_lineal, g_inversa_lineal, n)
    print(f"{n:8d} {valor_u:12.9f} {barra_u:11.9f} {abs(valor_u - EXACTO_VARILLA) / barra_u:13.2f}"
          f" {valor_i:12.9f} {barra_i:11.9f} {abs(valor_i - EXACTO_VARILLA) / barra_i:13.2f}")
print("La barra baja ~ 3.16 = sqrt(10) por renglón; con importancia es ~7 veces menor.")

###############################################
# 2. ¿Qué significa la barra de error?
###############################################

repeticiones, n = 2000, 100
print(f"\n--- 2. {repeticiones} cálculos independientes con n = {n} (uniforme) ---")
dentro_1, dentro_2 = 0, 0
valores, barras = [], []
for semilla in range(repeticiones):
    valor, barra = montecarlo(f_varilla, 0.0, 1.0, n, semilla)
    valores.append(valor)
    barras.append(barra)
    if abs(valor - EXACTO_VARILLA) <= barra:
        dentro_1 += 1
    if abs(valor - EXACTO_VARILLA) <= 2 * barra:
        dentro_2 += 1
promedio = sum(valores) / repeticiones
dispersion = raiz_cuadrada(sum((v - promedio) ** 2 for v in valores) / (repeticiones - 1))
print(f"El exacto cae dentro de +-1 barra el {100 * dentro_1 / repeticiones:.1f}% de las veces (gaussiana: 68.3%)")
print(f"y dentro de +-2 barras el {100 * dentro_2 / repeticiones:.1f}% (gaussiana: 95.4%).")
print(f"Desviación estándar de los {repeticiones} resultados: {dispersion:.6f};"
      f" barra promedio: {sum(barras) / repeticiones:.6f}.")
print(f"Promedio de los {repeticiones} resultados: {promedio:.6f} +- {dispersion / raiz_cuadrada(repeticiones):.6f}"
      f" (exacto {EXACTO_VARILLA:.6f}): no hay sesgo.")

###############################################
# 3. e^(-x) sen x: muestreo por transformada inversa
###############################################

print("\n--- 3. Integral de e^(-x) sen x de 1 a 3 ---")
print(f"Exacta: {EXACTO_SENO:.11f}")
print(f"{'n':>8} {'uniforme':>12} {'barra':>11} {'exponencial':>12} {'barra':>11}")
for k in range(2, 6):  # hasta 10^5: seno y exponencial de fiscomp son lentos
    n = 10**k
    valor_u, barra_u = montecarlo(f_seno, 1.0, 3.0, n)
    valor_e, barra_e = montecarlo_importancia(f_seno, w_exponencial, g_inversa_exponencial, n)
    print(f"{n:8d} {valor_u:12.9f} {barra_u:11.9f} {valor_e:12.9f} {barra_e:11.9f}")
print("Con muestras exponenciales, f/w = Z sen x varía menos que e^(-x) sen x.")

###############################################
# 4. Datos para la gráfica
###############################################

print("\n--- 4. Barra de error contra n (ver graficar_montecarlo.gp) ---")
CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "montecarlo_1d.dat", "w") as archivo:
    archivo.write("# n  barra_varilla_uniforme  barra_varilla_importancia"
                  "  barra_seno_uniforme  barra_seno_exponencial\n")
    for j in range(4, 21):
        n = int(round(10 ** (j / 4)))  # 4 valores por década, de 10 a 10^5
        barras = [
            montecarlo(f_varilla, 0.0, 1.0, n)[1],
            montecarlo_importancia(f_varilla, w_lineal, g_inversa_lineal, n)[1],
            montecarlo(f_seno, 1.0, 3.0, n)[1],
            montecarlo_importancia(f_seno, w_exponencial, g_inversa_exponencial, n)[1],
        ]
        archivo.write(f"{n:8d} " + " ".join(f"{b:.6e}" for b in barras) + "\n")
print(f"Datos guardados en {CARPETA_DATOS.name}/montecarlo_1d.dat")

###############################################
# 5. Contra los métodos de la unidad 12
###############################################

print("\n--- 5. La varilla con los métodos de la unidad 12 ---")
for n in (5, 11, 21):
    print(f"Simpson con n = {n:2d}:         error = {EXACTO_VARILLA - simpson(f_varilla, 0.0, 1.0, n):9.2e}")
for n in (5, 10):
    print(f"Gauss-Legendre con n = {n:2d}:  error = {EXACTO_VARILLA - gauss_legendre(f_varilla, 0.0, 1.0, n):9.2e}")
print("Monte Carlo necesita un millón de puntos para un error de 1e-4 (1e-5 con")
print("importancia): en una dimensión no compite. Su terreno son muchas dimensiones.")
