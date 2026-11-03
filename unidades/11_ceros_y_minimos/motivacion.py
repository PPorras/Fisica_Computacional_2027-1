#!/usr/bin/env python3
"""Motivación: ecuaciones no lineales en física.

Ver README.md, sección "Motivación: ejemplos de física" y "Los
problemas a resolver". Todavía no tenemos ningún método para encontrar
raíces: este script solo **tabula** las funciones y busca dónde
cambian de signo, que es lo que en realidad quiere decir resolver una
ecuación "gráficamente". Este script:

1. Escribe la ecuación de van der Waals para el metano como
   f(v) = 0 y localiza su raíz, comparada con el gas ideal.
2. Muestra que, debajo de la temperatura crítica, la misma ecuación
   tiene tres raíces.
3. Tabula la ecuación de los estados pares del pozo cuadrado finito y
   muestra un cambio de signo que NO es una raíz (un polo de tan).
4. Calcula sqrt(5) con la receta de Herón de Alejandría.
"""

from fiscomp.funciones_especiales import tangente, raiz_cuadrada, PI

# Constante de los gases y parámetros de van der Waals del metano
R = 0.08206   # litro atm / (K mol)
A_VDW = 2.253     # litro^2 atm / mol^2
B_VDW = 0.04278   # litro / mol


def van_der_waals(v, P, T):
    """f(v) = (P + a/v^2)(v - b) - RT, para el metano.

    v es el volumen molar (litros/mol), P la presión (atm) y T la
    temperatura (K). Las raíces de f son los volúmenes molares que
    cumplen la ecuación de estado de van der Waals.
    """
    return (P + A_VDW / v**2) * (v - B_VDW) - R * T


def tabular(f, x_inicial, x_final, n, imprimir=True):
    """Evalúa f en n + 1 puntos igualmente espaciados entre x_inicial y
    x_final, imprime la tabla (si imprimir es True) y regresa la lista
    de intervalos [x_i, x_(i+1)] donde f cambia de signo.
    """
    h = (x_final - x_inicial) / n
    cambios = []
    x_anterior = x_inicial
    f_anterior = f(x_inicial)
    if imprimir:
        print(f"{x_anterior:10.4f} {f_anterior:14.6f}")
    for i in range(1, n + 1):
        x = x_inicial + i * h
        f_x = f(x)
        marca = ""
        if f_anterior * f_x < 0:
            cambios.append((x_anterior, x))
            marca = "  <-- cambio de signo"
        if imprimir:
            print(f"{x:10.4f} {f_x:14.6f}{marca}")
        x_anterior, f_anterior = x, f_x
    return cambios


###############################################
# 1. Van der Waals: una raíz
###############################################

print("--- 1. Van der Waals para el metano, T = 300 K, P = 50 atm ---")
T, P = 300.0, 50.0
v_ideal = R * T / P
print(f"Gas ideal: v = RT/P = {v_ideal:.6f} litros/mol\n")
print(f"{'v':>10} {'f(v)':>14}")
cambios = tabular(lambda v: van_der_waals(v, P, T), 0.40, 0.50, 10)
for v_izq, v_der in cambios:
    print(f"La raíz de van der Waals está entre v = {v_izq:.2f} y v = {v_der:.2f}")
print("(el gas real ocupa menos volumen que el ideal: domina la atracción)")

###############################################
# 2. Van der Waals: tres raíces
###############################################

print("\n--- 2. Van der Waals, T = 150 K, P = 10 atm (debajo de T_c) ---")
T_c = 8 * A_VDW / (27 * R * B_VDW)
print(f"Temperatura crítica del metano según van der Waals: {T_c:.1f} K\n")
T, P = 150.0, 10.0
print(f"{'v':>10} {'f(v)':>14}")
cambios = tabular(lambda v: van_der_waals(v, P, T), 0.05, 1.25, 24)
print(f"Hay {len(cambios)} intervalos con cambio de signo:")
for v_izq, v_der in cambios:
    print(f"  [{v_izq:.2f}, {v_der:.2f}]")
print("(líquido, una solución sin sentido físico y gas)")

###############################################
# 3. Pozo cuadrado finito: estados pares
###############################################

print("\n--- 3. Pozo finito, estados pares, R^2 = 2 m V0 a^2 / hbar^2 = 16 ---")
R2 = 16.0


def pozo_par(xi):
    """f(xi) = xi tan(xi) - sqrt(R^2 - xi^2), con xi = k a."""
    return xi * tangente(xi) - raiz_cuadrada(R2 - xi**2)


print(f"{'xi':>10} {'f(xi)':>14}")
cambios = tabular(pozo_par, 0.25, 3.75, 14)
print(f"pi/2 = {PI / 2:.4f}: ahí tan(xi) tiene un polo.")
print("Un cambio de signo no siempre es una raíz. Tabulando otra vez")
print("cada intervalo con 1000 puntos, el nuevo intervalo es 1000 veces")
print("más chico; en una raíz |f| baja, en un polo |f| crece:")
print(f"{'intervalo':>14} {'nuevo intervalo':>24} {'|f| en sus extremos':>26}")
for xi_izq, xi_der in cambios:
    nuevo_izq, nuevo_der = tabular(pozo_par, xi_izq, xi_der, 1000, imprimir=False)[0]
    print(f"  [{xi_izq:.2f}, {xi_der:.2f}]  [{nuevo_izq:.6f}, {nuevo_der:.6f}]"
          f"  {abs(pozo_par(nuevo_izq)):11.3e} {abs(pozo_par(nuevo_der)):11.3e}")

###############################################
# 4. La receta de Herón para sqrt(5)
###############################################

print("\n--- 4. sqrt(5) con la receta de Herón: x <- (x + 5/x) / 2 ---")
exacto = raiz_cuadrada(5.0)
x = 1.0
print(f"{'k':>3} {'x_k':>20} {'error absoluto':>15}")
print(f"{0:3d} {x:20.16f} {abs(x - exacto):15.2e}")
for k in range(1, 7):
    x = (x + 5.0 / x) / 2
    print(f"{k:3d} {x:20.16f} {abs(x - exacto):15.2e}")
print("(el número de dígitos correctos se duplica, más o menos, en cada paso)")
