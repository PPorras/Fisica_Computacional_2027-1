#!/usr/bin/env python3
"""Por qué encontrar las raíces de un polinomio a partir de sus
coeficientes puede ser un problema mal condicionado.

Ver README.md, sección "Ceros de polinomios", subsección "Los retos".
Las funciones de polinomios viven en fiscomp/polinomios.py. Este
script:

1. Resuelve x^2 - 4x + c = 0 con c = 4 (raíz doble), c = 3.99 y
   c = 4.01: un cambio de 0.25% en c mueve las raíces 5%, o las vuelve
   complejas.
2. Construye el polinomio de Wilkinson W(x) = (x - 1)(x - 2)...(x - 20)
   con coeficientes enteros exactos y muestra que al guardarlos como
   float ya cambian algunos.
3. Estima cuántas cifras de las raíces de W se pueden obtener al
   evaluar W con sus coeficientes en punto flotante, y lo compara con
   lo que da Newton con deflación desde dos puntos iniciales.
4. Cambia el coeficiente de x^19 de -210 a -210 - 2^(-23) (la
   perturbación de Wilkinson) y encuentra las 20 raíces, la mitad
   complejas. Guarda las raíces en datos/ (ver graficar_wilkinson.gp).
"""

from pathlib import Path

from fiscomp.funciones_especiales import raiz_cuadrada
from fiscomp.polinomios import coeficientes_desde_raices, horner, raices_por_deflacion
from fiscomp.precision_numerica import EPS

CARPETA_DATOS = Path(__file__).resolve().parent / "datos"


def formato_complejo(z):
    """Un número complejo como texto, con 6 decimales en cada parte."""
    return f"{z.real:10.6f} {z.imag:+10.6f} i"


###############################################
# 1. Una raíz doble y dos perturbaciones
###############################################

print("--- 1. x^2 - 4x + c = 0 ---")
print("Raíces: x = 2 +- sqrt(4 - c). Con 4 - c < 0, la raíz cuadrada es imaginaria.")
for c in (4.0, 3.99, 4.01):
    discriminante = 4.0 - c
    if discriminante >= 0:
        d = raiz_cuadrada(discriminante)
        raiz_1, raiz_2 = 2.0 - d, 2.0 + d
    else:
        d = raiz_cuadrada(-discriminante)
        raiz_1, raiz_2 = complex(2.0, -d), complex(2.0, d)
    cambio_c = abs(c - 4.0) / 4.0 * 100
    print(f"c = {c:5.2f} (cambio de {cambio_c:4.2f}% en c): "
          f"x* = {formato_complejo(complex(raiz_1))},  {formato_complejo(complex(raiz_2))}")

###############################################
# 2. El polinomio de Wilkinson
###############################################

print("\n--- 2. El polinomio de Wilkinson W(x) = (x - 1)(x - 2)...(x - 20) ---")
W_exacto = coeficientes_desde_raices(range(1, 21))  # lista de int, exactos
print("Coeficientes exactos (int de Python, sin límite de tamaño):")
for k in (20, 19, 18, 1, 0):
    print(f"  c{k:<2} = {W_exacto[k]:>26,d}")
print("El mayor es 20! = 2,432,902,008,176,640,000 ~ 2.4e18, más que 2^53 ~ 9.0e15:")
print("ya no todos los enteros de ese tamaño caben exactos en un float.")

W = [float(ck) for ck in W_exacto]
cambiaron = [k for k in range(21) if W[k] != W_exacto[k]]
print(f"Al guardarlos como float cambian {len(cambiaron)} de 21 coeficientes "
      f"(los de x^{', x^'.join(str(k) for k in cambiaron)}):")
for k in cambiaron:
    diferencia = int(W[k]) - W_exacto[k]
    print(f"  c{k:<2}: cambia en {diferencia:+d}, un cambio relativo de "
          f"{abs(diferencia / W_exacto[k]):.1e}")

###############################################
# 3. ¿Cuántas cifras se pueden obtener?
###############################################

print("\n--- 3. El límite que impone el punto flotante ---")
print("Al evaluar W(x) con Horner, cada suma redondea; el error al evaluar es del")
print("orden de EPS * sum_k |ck| |x|^k. Cerca de una raíz, W(x) ~ W'(x*) (x - x*),")
print("así que no se puede garantizar distinguir x de x* si |x - x*| < error / |W'(x*)|.")
print("(Es una cota pesimista: supone que todos los errores se suman con el mismo signo.)")
print(f"{'x*':>4} {'EPS sum|ck| x^k':>16} {'|W(x*)| prima':>14} {'|x - x*| mínimo':>16}")
valores_absolutos = [abs(ck) for ck in W]
for raiz in (1, 5, 10, 15, 20):
    error_al_evaluar = EPS * horner(valores_absolutos, raiz)[0]
    derivada = abs(horner(W, raiz)[1])
    print(f"{raiz:4d} {error_al_evaluar:16.2e} {derivada:14.2e} "
          f"{error_al_evaluar / derivada:16.2e}")

print("\nNewton con deflación, desde dos puntos iniciales distintos:")
raices_a = sorted(raices_por_deflacion(W, x0=0.5 + 0.5j), key=lambda z: z.real)
raices_b = sorted(raices_por_deflacion(W, x0=1j), key=lambda z: z.real)
print(f"{'x*':>4} {'desde 0.5 + 0.5i':>18} {'desde i':>18}")
for raiz, za, zb in zip(range(1, 21), raices_a, raices_b):
    print(f"{raiz:4d} {za.real:18.10f} {zb.real:18.10f}")
imaginaria_maxima = max(abs(z.imag) for z in raices_a + raices_b)
print(f"(La parte imaginaria más grande es {imaginaria_maxima:.1e}.) Desde x* = 10 las dos")
print("listas difieren en la segunda o tercera cifra decimal: es el ruido que")
print("estima la tabla anterior, no un error de Newton.")

###############################################
# 4. La perturbación de Wilkinson
###############################################

print("\n--- 4. El coeficiente de x^19: de -210 a -210 - 2^(-23) ---")
W_perturbado = W[:]
W_perturbado[19] = W[19] - 2.0**(-23)
print(f"c19 = {W_perturbado[19]!r}: un cambio relativo de "
      f"{2.0**(-23) / 210:.1e}")
raices = sorted(raices_por_deflacion(W_perturbado), key=lambda z: (z.real, -z.imag))
otras = sorted(raices_por_deflacion(W_perturbado, x0=1j), key=lambda z: (z.real, -z.imag))
print(f"{'desde 0.5 + 0.5i':>24} {'desde i':>24}")
for z, w in zip(raices, otras):
    print(f"  {formato_complejo(z)}  {formato_complejo(w)}")
diferencia = max(abs(z - w) for z, w in zip(raices, otras))
print(f"Diferencia máxima entre las dos listas: {diferencia:.1e}.")
print("Las que tienen +-0.000000 i son reales (su parte imaginaria se redondea a cero).")
print("Diez raíces se volvieron complejas (cinco pares conjugados), con partes")
print("imaginarias de hasta 2.8. Esto no es el ruido de la parte 3, que es mucho")
print("menor: son las raíces verdaderas del polinomio perturbado.")

CARPETA_DATOS.mkdir(exist_ok=True)
with open(CARPETA_DATOS / "wilkinson.dat", "w") as archivo:
    archivo.write("# Raíces de W(x) con c19 = -210 - 2^(-23): parte real, parte imaginaria\n")
    for z in raices:
        archivo.write(f"{z.real:.10f} {z.imag:.10f}\n")
print(f"Raíces guardadas en {CARPETA_DATOS.name}/wilkinson.dat")
