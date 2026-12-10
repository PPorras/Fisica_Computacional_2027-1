#!/usr/bin/env python3
"""Números (pseudo)aleatorios: generadores lineales congruenciales,
pruebas de calidad y el módulo random de Python.

Ver README.md, sección "Números aleatorios". La clase GeneradorLCG
vive en fiscomp/montecarlo.py. Este script:

1. Genera a mano la sucesión del ejemplo p = 4, c = 1, m = 15, con
   semilla 5, en enteros y en floats.
2. Mide el periodo de varios generadores con m = 16.
3. Guarda en datos/ pares (r_(i-1), r_i) de un generador "malo", uno
   "bueno" y el de Python (ver graficar_pares.gp).
4. Aplica la prueba de equidistribución (chi cuadrada) a los tres
   generadores, con números sueltos y con pares de números seguidos.
5. Usa el módulo random de Python: semillas, random(), uniform() y
   generadores independientes con random.Random(semilla).
"""

import random
from pathlib import Path

from fiscomp.funciones_especiales import raiz_cuadrada
from fiscomp.montecarlo import GeneradorLCG

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"
SEMILLA = 314159


def periodo(generador) -> tuple:
    """Periodo de un GeneradorLCG: cuántos enteros distintos produce
    antes de empezar a repetirse.

    Guarda en un diccionario el paso en el que apareció cada entero; en
    cuanto sale uno repetido, el periodo es la distancia entre las dos
    apariciones. Regresa (periodo, inicio), donde inicio es el paso en
    el que empieza el ciclo (si no es 0, los primeros números ya no
    vuelven a salir).
    """
    vistos = {generador.u: 0}
    paso = 0
    while True:
        paso += 1
        u = generador.entero()
        if u in vistos:
            return paso - vistos[u], vistos[u]
        vistos[u] = paso


def malo():
    """El generador "malo" de la ec. 7.173 de [1]."""
    return GeneradorLCG(2**18 + 1, 7, 2**32, SEMILLA)


def bueno():
    """Casi el mismo generador, con otro p (ver [1], después de la ec. 7.173)."""
    return GeneradorLCG(1812433253, 7, 2**32, SEMILLA)


def chi_cuadrada(generador, n: int, cajas: int) -> float:
    """Prueba de equidistribución (problema 7.32 de [1]): reparte n
    números de [0, 1) en `cajas` cajas iguales y calcula

        chi^2 = suma_j (n_j - n/cajas)^2 / (n/cajas),

    que para un buen generador vale cajas - 1 +- sqrt(2 (cajas - 1)).
    """
    conteos = [0] * cajas
    for _ in range(n):
        conteos[int(generador.random() * cajas)] += 1
    esperado = n / cajas
    return sum((n_j - esperado) ** 2 for n_j in conteos) / esperado


def chi_cuadrada_pares(generador, n: int, cajas: int) -> float:
    """Prueba serial: igual que chi_cuadrada, pero con los n pares
    (r_(i-1), r_i) repartidos en cajas x cajas cuadritos de [0, 1)^2.
    Un buen generador da cajas^2 - 1 +- sqrt(2 (cajas^2 - 1)).
    """
    conteos = [0] * (cajas * cajas)
    r_anterior = generador.random()
    for _ in range(n):
        r = generador.random()
        conteos[int(r_anterior * cajas) * cajas + int(r * cajas)] += 1
        r_anterior = r
    esperado = n / cajas**2
    return sum((n_j - esperado) ** 2 for n_j in conteos) / esperado


###############################################
# 1. Un LCG a mano
###############################################

print("--- 1. LCG con p = 4, c = 1, m = 15 y semilla u_0 = 5 ---")
lcg = GeneradorLCG(4, 1, 15, 5)
enteros = [lcg.u] + [lcg.entero() for _ in range(7)]
print("Enteros u_i:     ", enteros)
lcg = GeneradorLCG(4, 1, 15, 5)
floats = [lcg.u / lcg.m] + [lcg.random() for _ in range(7)]
print("Floats r_i = u_i/m:", [round(r, 4) for r in floats])
print("Después de 6 números se repite el 5: el periodo es 6 (con m = 15).")

###############################################
# 2. Periodos con m = 16
###############################################

print("\n--- 2. Periodo de u_i = (p u_(i-1) + c) mod m ---")
print(f"{'p':>3} {'c':>3} {'m':>3} {'semilla':>8} {'periodo':>8} {'inicio del ciclo':>17}")
for p, c, m, semilla in [(4, 1, 15, 5), (5, 3, 16, 0), (5, 3, 16, 7), (5, 0, 16, 1), (3, 0, 16, 1), (4, 1, 16, 0)]:
    largo, inicio = periodo(GeneradorLCG(p, c, m, semilla))
    print(f"{p:3d} {c:3d} {m:3d} {semilla:8d} {largo:8d} {inicio:17d}")
print("(5, 3, 16) alcanza el periodo máximo, m = 16, con cualquier semilla.")
print("(4, 1, 16) desde 0 da 0, 1, 5, 5, 5, ...: se queda atorado en 5.")

###############################################
# 3. Pares (r_(i-1), r_i)
###############################################

print("\n--- 3. Pares de números consecutivos (ver graficar_pares.gp) ---")
CARPETA_DATOS.mkdir(exist_ok=True)
generadores = {"malo": malo(), "bueno": bueno(), "python": random.Random(SEMILLA)}
for nombre, generador in generadores.items():
    with open(CARPETA_DATOS / f"pares_{nombre}.dat", "w") as archivo:
        archivo.write("# r_(i-1)  r_i\n")
        r_anterior = generador.random()
        for _ in range(1000):
            r = generador.random()
            archivo.write(f"{r_anterior:.10f} {r:.10f}\n")
            r_anterior = r
    print(f"Datos guardados en {CARPETA_DATOS.name}/pares_{nombre}.dat")

###############################################
# 4. Pruebas de chi cuadrada
###############################################

n, cajas = 10**5, 10
print(f"\n--- 4. Prueba de equidistribución: n = {n}, {cajas} cajas ---")
print(f"Un buen generador da chi^2 = {cajas - 1} +- {raiz_cuadrada(2 * (cajas - 1)):.1f} (números sueltos)")
print(f"y chi^2 = {cajas**2 - 1} +- {raiz_cuadrada(2 * (cajas**2 - 1)):.1f} (pares, {cajas}x{cajas} cuadritos).")
print(f"{'generador':>10} {'sueltos':>10} {'pares':>10}")
for nombre, crear in [("malo", malo), ("bueno", bueno), ("python", lambda: random.Random(SEMILLA))]:
    sueltos = chi_cuadrada(crear(), n, cajas)
    pares = chi_cuadrada_pares(crear(), n, cajas)
    print(f"{nombre:>10} {sueltos:10.2f} {pares:10.2f}")
print("El malo da un chi^2 demasiado PEQUEÑO con números sueltos (es 'demasiado")
print("uniforme') y uno demasiado grande con pares: sus pares no son independientes.")

###############################################
# 5. El módulo random de Python
###############################################

print("\n--- 5. El módulo random de Python (Mersenne Twister) ---")
random.seed(SEMILLA)
print(f"random.seed({SEMILLA}); random.random() dos veces:")
print(f"   {random.random()!r}")
print(f"   {random.random()!r}")
random.seed(SEMILLA)
print(f"Otra vez con la misma semilla: {random.random()!r} (el mismo)")
print(f"random.uniform(-1, 1) = {random.uniform(-1, 1)!r}")

# Un generador "privado": no le afecta que otra parte del programa use
# random.random() o cambie la semilla global.
generador_a = random.Random(SEMILLA)
generador_b = random.Random(SEMILLA)
a = [generador_a.random() for _ in range(3)]
random.seed(1)
random.random()
b = [generador_b.random() for _ in range(3)]
print("Dos random.Random(314159) dan la misma sucesión aunque en medio se")
print(f"use la semilla global: {a == b}")
