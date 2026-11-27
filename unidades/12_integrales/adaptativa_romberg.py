#!/usr/bin/env python3
"""Integración adaptativa y de Romberg con el potencial de la varilla,
Phi = integral de 0 a 1 de dx / sqrt(x^2 + 1) = ln(1 + sqrt(2)).

Ver README.md, secciones "Integración adaptativa" e "Integración de
Romberg". Las funciones viven en fiscomp/integrales.py. Este script:

1. Muestra, paso por paso para Simpson, que el error estimado
   (I_N' - I_N) / 15 coincide con el error real, y que sumárselo al
   resultado lo mejora.
2. Usa la integración adaptativa con las tres reglas y cuenta cuántas
   veces se evalúa f.
3. Imprime la tabla de Romberg, el error de cada elemento y el número
   de evaluaciones de f.
4. Comprueba que la columna 1 de la tabla de Romberg es la regla de
   Simpson.
"""

from fiscomp.funciones_especiales import ln, raiz_cuadrada
from fiscomp.integrales import adaptativa, fila_richardson, rectangulo, romberg, simpson, trapecio


def f(x):
    """El integrando del potencial de la varilla (ec. 7.2 de [1])."""
    return 1 / raiz_cuadrada(x**2 + 1)


class ContarEvaluaciones:
    """Envuelve una función y cuenta cuántas veces se llama (ver
    unidades/11_ceros_y_minimos/secante.py)."""

    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x):
        self.evaluaciones += 1
        return self.funcion(x)


EXACTO = ln(1 + raiz_cuadrada(2.0))
A, B = 0.0, 1.0

###############################################
# 1. El error estimado contra el error real
###############################################

print("--- 1. Simpson al duplicar los paneles ---")
print("E estimado = (I_N' - I_N)/15;  E real = exacto - I_N';")
print("'corregido' = I_N' + E estimado")
print(f"{'n':>5} {'I_N':>18} {'E estimado':>12} {'E real':>12} {'|E| corregido':>14}")
n = 3
valor = simpson(f, A, B, n)
print(f"{n:5d} {valor:18.15f}")
for k in range(7):
    n = 2 * n - 1
    valor_nuevo = simpson(f, A, B, n)
    estimado = (valor_nuevo - valor) / 15
    real = EXACTO - valor_nuevo
    corregido = valor_nuevo + estimado
    print(f"{n:5d} {valor_nuevo:18.15f} {estimado:12.4e} {real:12.4e} {abs(EXACTO - corregido):14.4e}")
    valor = valor_nuevo

###############################################
# 2. Integración adaptativa con las tres reglas
###############################################

print("\n--- 2. Integración adaptativa, tolerancia relativa 1e-12 ---")
print(f"{'regla':<12} {'resultado':>18} {'n final':>9} {'evaluaciones':>13} {'|E| real':>10}")
for regla in (rectangulo, trapecio, simpson):
    contador = ContarEvaluaciones(f)
    valor, n = adaptativa(contador, A, B, regla)
    if valor is None:
        print(f"{regla.__name__:<12} {'no convergió':>18} {n:9d} {contador.evaluaciones:13d}")
    else:
        print(f"{regla.__name__:<12} {valor:18.15f} {n:9d} {contador.evaluaciones:13d} "
              f"{abs(EXACTO - valor):10.2e}")
print("(Cada duplicación recalcula todo desde cero: casi la mitad de las")
print(" evaluaciones se repiten; ver el problema 7.13 de [1].)")

###############################################
# 3. La tabla de Romberg
###############################################

print("\n--- 3. La tabla de Romberg (tolerancia relativa 1e-8) ---")
contador = ContarEvaluaciones(f)
valor, n = romberg(contador, A, B, imprimir=True)
print(f"Resultado: {valor:.15f}, |E| = {abs(EXACTO - valor):.2e}")
print(f"Último trapecio con n = {n} puntos; evaluaciones de f en total: {contador.evaluaciones}")

print("\nError |E| de cada elemento R_ij de la tabla:")
fila = [trapecio(f, A, B, 2)]
print(" ".join(f"{abs(EXACTO - r):9.1e}" for r in fila))
n = 2
for i in range(1, 6):
    n = 2 * n - 1
    fila = fila_richardson(fila, trapecio(f, A, B, n))
    print(" ".join(f"{abs(EXACTO - r):9.1e}" for r in fila))
print("Hacia abajo (más paneles) el error siempre baja. Hacia la derecha (más")
print("extrapolaciones) casi siempre, pero no siempre: R_22 es peor que R_21,")
print("R_33 peor que R_32 y, en la última fila, R_53 es el mejor de todos.")

###############################################
# 4. La columna 1 es Simpson
###############################################

print("\n--- 4. La columna 1 de la tabla de Romberg es Simpson ---")
fila = [trapecio(f, A, B, 2)]
n = 2
for i in range(1, 5):
    n = 2 * n - 1
    fila = fila_richardson(fila, trapecio(f, A, B, n))
    print(f"R_{i}1 = {fila[1]:.15f}   simpson con {n:2d} puntos = {simpson(f, A, B, n):.15f}")
