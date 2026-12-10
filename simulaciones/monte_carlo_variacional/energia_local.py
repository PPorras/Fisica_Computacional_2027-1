#!/usr/bin/env python3
"""Función de onda de prueba y energía local de n_p partículas en un
oscilador armónico anisotrópico con una interacción gaussiana entre
pares (ver README.md).

La configuración de las partículas ("el caminante") es una sola lista
x con las n_p * n_d coordenadas, ec. 7.223 de [1]:

    x = [(r_0)_x, (r_0)_y, (r_0)_z, (r_1)_x, ..., (r_(n_p - 1))_z],

así que la componente l de la partícula j es x[j * n_d + l]. El número
de dimensiones n_d es el número de frecuencias (len(omegas)), y el de
partículas, n_p = len(x) // n_d.

Unidades: hbar = m = 1 (las energías quedan en unidades de hbar omega_x
si omega_x = 1).

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

from fiscomp.derivadas import diff2_central
from fiscomp.funciones_especiales import exponencial

# hbar^2 / m, en unidades con hbar = m = 1.
HBAR2_SOBRE_M = 1.0

# Intensidad de la interacción entre pares (g en la ec. 7.224 de [1]):
# grande, para que el problema no tenga solución conocida.
INTENSIDAD = 3.0

# Paso de la segunda derivada. diff2_central evalúa en x +- h/2, así que
# h = 0.02 equivale a desplazar cada coordenada +-0.01.
H_LAPLACIANO = 0.02


def exponente(alfa: float, omegas: list, x: list) -> float:
    """La suma alfa * suma_j suma_l omega_l [(r_j)_l]^2 que aparece en el
    exponente de la función de onda."""
    n_d = len(omegas)
    suma = 0.0
    for i, xi in enumerate(x):
        suma += omegas[i % n_d] * xi * xi
    return alfa * suma


def psi(alfa: float, omegas: list, x: list) -> float:
    """Función de onda de prueba (psi), ecs. 7.225 a 7.227 de [1]:

        psi_T(x) = producto_j producto_l exp(-alfa omega_l [(r_j)_l]^2 / 2)
                 = exp(-(1/2) alfa suma_j suma_l omega_l [(r_j)_l]^2).

    Todas las partículas en el mismo estado (bosones), sin normalizar.

    alfa: parámetro variacional (alfa = 1 es el estado base sin
          interacción).
    omegas: frecuencias [omega_x, omega_y, ...], una por dimensión.
    x: configuración (lista de n_p * n_d coordenadas).
    """
    return exponencial(-0.5 * exponente(alfa, omegas, x))


def densidad(alfa: float, omegas: list, x: list) -> float:
    """|psi_T(x)|^2, la densidad que muestrea Metropolis (sin normalizar)."""
    return exponencial(-exponente(alfa, omegas, x))


def energia_cinetica(alfa: float, omegas: list, x: list, h: float = H_LAPLACIANO) -> float:
    """Energía cinética local (ekin), ec. 7.228 de [1] con solo la parte
    cinética del hamiltoniano:

        T_L(x) = -(hbar^2 / 2m) suma_i [d^2 psi / d x_i^2] / psi,

    con cada segunda derivada aproximada por diff2_central (unidad 08),
    igual que en el proyecto energia_cinetica_local. No usa la forma de
    psi: funciona con cualquier función de onda.

    Modifica x temporalmente (una coordenada a la vez) y la deja como
    estaba.
    """
    psi_x = psi(alfa, omegas, x)
    cinetica = 0.0
    for i in range(len(x)):
        original = x[i]

        # psi como función de la coordenada i sola: es el adaptador
        # que necesita diff2_central (que espera una f de una variable).
        def psi_de_xi(t):
            x[i] = t
            return psi(alfa, omegas, x)

        segunda_derivada = diff2_central(psi_de_xi, original, h)
        x[i] = original
        cinetica += -0.5 * HBAR2_SOBRE_M * segunda_derivada / psi_x
    return cinetica


def energia_cinetica_exacta(alfa: float, omegas: list, x: list) -> float:
    """T_L exacta para la psi gaussiana (problema 7.49 de [1]): como
    psi'' / psi = (alfa omega x)^2 - alfa omega en cada coordenada,

        T_L(x) = suma_i (alfa omega_i / 2) [1 - alfa omega_i x_i^2]

    (con hbar = m = 1). Sirve para comprobar energia_cinetica.
    """
    n_d = len(omegas)
    cinetica = 0.0
    for i, xi in enumerate(x):
        alfa_omega = alfa * omegas[i % n_d]
        cinetica += 0.5 * alfa_omega * (1 - alfa_omega * xi * xi)
    return cinetica


def energia_potencial(omegas: list, x: list, intensidad: float = INTENSIDAD) -> float:
    """Energía potencial local (epot), ec. 7.224 de [1] con m = q = 1:

        V(x) = (1/2) suma_j suma_l omega_l^2 [(r_j)_l]^2
               + g suma_(j < k) exp(-|r_j - r_k|^2).

    Para un potencial local, V psi / psi = V: no depende de psi.
    """
    n_d = len(omegas)
    n_p = len(x) // n_d
    potencial = 0.0
    for i, xi in enumerate(x):  # oscilador: un término por coordenada
        omega = omegas[i % n_d]
        potencial += 0.5 * omega * omega * xi * xi
    for k in range(1, n_p):  # pares j < k
        for j in range(k):
            distancia2 = 0.0
            for l in range(n_d):
                diferencia = x[j * n_d + l] - x[k * n_d + l]
                distancia2 += diferencia * diferencia
            potencial += intensidad * exponencial(-distancia2)
    return potencial


def energia_local(alfa: float, omegas: list, x: list, intensidad: float = INTENSIDAD) -> float:
    """Energía local E_L(x) = H psi_T(x) / psi_T(x), ec. 7.228 de [1]."""
    return energia_cinetica(alfa, omegas, x) + energia_potencial(omegas, x, intensidad)


if __name__ == "__main__":
    # La configuración de prueba de [1]: 4 partículas en 3 dimensiones,
    # con coordenadas 1, 1/2, 1/3, ..., 1/12 (no tiene ningún
    # significado físico: solo sirve para probar las funciones).
    n_particulas, alfa = 4, 0.6
    omegas = [1.0, 2.0, 3.0]
    x = [1 / k for k in range(1, 1 + n_particulas * len(omegas))]

    print("--- Configuración de prueba, alfa = 0.6, g = 3 ---")
    print(f"Cinética local (diferencias finitas): {energia_cinetica(alfa, omegas, x):.10f}")
    print(f"Cinética local (exacta):              {energia_cinetica_exacta(alfa, omegas, x):.10f}")
    print(f"Potencial local:                      {energia_potencial(omegas, x):.10f}")

    print("\n--- Sin interacción (g = 0) y alfa = 1 ---")
    e_l = energia_local(1.0, omegas, x, intensidad=0.0)
    print(f"Energía local: {e_l:.10f}")
    print("Exacta: 4 partículas x (1/2)(1 + 2 + 3) = 12, en cualquier configuración;")
    print("la diferencia es el error de truncamiento de la segunda derivada.")
