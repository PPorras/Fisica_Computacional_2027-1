#!/usr/bin/env python3
"""Monte Carlo variacional (VMC) para cuatro bosones en un oscilador
armónico anisotrópico en 3D con interacción gaussiana repulsiva (ver
README.md).

La energía variacional

    E_V(alfa) = integral de w(x) E_L(x) d^12 x,   w = |psi_T|^2 / (integral de |psi_T|^2),

es una integral en 12 dimensiones: se calcula con el algoritmo de
Metropolis de fiscomp/montecarlo.py, con la función de onda y la
energía local de energia_local.py. Por el principio variacional,
E_V(alfa) >= E_0 para todo alfa.

Este script:

1. Comprueba el caso sin interacción con alfa = 1, donde E_L = 12 en
   cualquier configuración.
2. Calcula E_V con alfa = 0.6, con los parámetros de [1].
3. Guarda en datos/ 1000 energías locales consecutivas (midiendo en
   cada paso), para ver la correlación (ver graficar_vmc.gp).
4. Barre alfa de 0.4 a 1.2 y guarda E_V(alfa) en datos/ (tarda un par
   de minutos).

Unidades: hbar = m = omega_x = 1.

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

import random
from pathlib import Path

from energia_local import INTENSIDAD, densidad, energia_local
from fiscomp.funciones_especiales import raiz_cuadrada
from fiscomp.montecarlo import caminata_metropolis, metropolis

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def configuracion_inicial(n_coordenadas: int, semilla: int) -> list:
    """Configuración inicial X_0: coordenadas uniformes en [-1, 1)."""
    generador = random.Random(semilla)
    return [generador.uniform(-1.0, 1.0) for _ in range(n_coordenadas)]


def vmc(n_particulas: int, omegas: list, alfa: float, theta: float = 0.8, n_medidas: int = 10**4,
        cada: int = 100, intensidad: float = INTENSIDAD, semilla: int = 8735) -> tuple:
    """Energía variacional E_V(alfa) con el algoritmo de Metropolis (vmc),
    ec. 7.237 de [1].

    n_particulas: número de partículas n_p.
    omegas: frecuencias del oscilador, una por dimensión (n_d = len(omegas)).
    alfa: parámetro variacional de la función de onda.
    theta: tamaño del paso de Metropolis (en cada coordenada).
    n_medidas: número de evaluaciones de la energía local (y en [1]).
    cada: pasos de Metropolis entre dos medidas (n_m en [1]).
    intensidad: g, la intensidad de la interacción entre pares.
    semilla: semilla de la caminata (la configuración inicial usa
        semilla + 1).

    Regresa (energia, error, aceptacion).
    """

    # metropolis() espera funciones de x sola: estas dos "fijan" alfa,
    # omegas e intensidad (como psi_de_x en energia_cinetica_local).
    def w(x):
        return densidad(alfa, omegas, x)

    def e_l(x):
        return energia_local(alfa, omegas, x, intensidad)

    x0 = configuracion_inicial(n_particulas * len(omegas), semilla + 1)
    return metropolis(e_l, w, x0, theta, n_medidas, cada, semilla)


if __name__ == "__main__":
    n_particulas = 4
    omegas = [1.0, 2.0, 3.0]

    print("--- 1. Sin interacción (g = 0), alfa = 1: E_L = 12 en todas partes ---")
    energia, error, aceptacion = vmc(n_particulas, omegas, 1.0, n_medidas=1000, cada=10, intensidad=0.0)
    print(f"E_V = {energia:.6f} +- {error:.1e} (aceptación {100 * aceptacion:.1f}%)")
    print("La barra es casi cero: con la psi exacta, la energía local no fluctúa")
    print("(lo poco que queda es el error de la segunda derivada).")

    print("\n--- 2. Con interacción (g = 3), alfa = 0.6 ---")
    energia, error, aceptacion = vmc(n_particulas, omegas, 0.6)
    print(f"E_V = {energia:.4f} +- {error:.4f} (aceptación {100 * aceptacion:.1f}%)")

    print("\n--- 3. Energías locales consecutivas, alfa = 0.6 (ver graficar_vmc.gp) ---")
    CARPETA_DATOS.mkdir(exist_ok=True)
    x0 = configuracion_inicial(n_particulas * len(omegas), 8736)
    energias, aceptacion = caminata_metropolis(
        lambda x: energia_local(0.6, omegas, x), lambda x: densidad(0.6, omegas, x), x0, 0.8, 1000, 1, 8735
    )
    with open(CARPETA_DATOS / "energias_consecutivas.dat", "w") as archivo:
        archivo.write("# paso  E_L\n")
        for paso, e_l in enumerate(energias):
            archivo.write(f"{paso:4d} {e_l:.6f}\n")
    print(f"Datos guardados en {CARPETA_DATOS.name}/energias_consecutivas.dat")

    print("\n--- 4. E_V contra alfa (cada valor tarda unos segundos) ---")
    print(f"{'alfa':>5} {'theta':>6} {'aceptación':>11} {'E_V':>9} {'barra':>7}")
    with open(CARPETA_DATOS / "energia_variacional.dat", "w") as archivo:
        archivo.write("# alfa  E_V  barra  aceptacion\n")
        for j, alfa in enumerate([0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1, 1.2]):
            # El ancho de |psi_T|^2 va como 1/sqrt(alfa): se ajusta theta
            # para que la aceptación no cambie mucho.
            theta = 0.8 * raiz_cuadrada(0.6 / alfa)
            energia, error, aceptacion = vmc(n_particulas, omegas, alfa, theta, semilla=8735 + 10 * j)
            archivo.write(f"{alfa:5.2f} {energia:.6f} {error:.6f} {aceptacion:.4f}\n")
            print(f"{alfa:5.2f} {theta:6.3f} {100 * aceptacion:10.1f}% {energia:9.4f} {error:7.4f}")
    print(f"Datos guardados en {CARPETA_DATOS.name}/energia_variacional.dat")
