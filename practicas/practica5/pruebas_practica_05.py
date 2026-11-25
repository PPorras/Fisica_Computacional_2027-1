#!/usr/bin/env python3
"""Pruebas para la Práctica 5 (ver practica_05.md), con `unittest`.

Se corre desde la raíz del repositorio con

    python3 practicas/practica5/pruebas_practica_05.py

con el entorno virtual activado (`source .venv/bin/activate`) y
`fiscomp` instalado en modo editable (`pip install -e .`; ver
README.md).

Mientras el módulo o alguna función no exista todavía, las pruebas que
la usan aparecen como `skipped` con un mensaje que dice qué falta: no
es un error, es la señal de que esa parte no está hecha. Como en las
prácticas anteriores, los mensajes no dicen el valor esperado ni el
obtenido: esa parte les toca investigarla a ustedes.

Qué se revisa (todo en unidades/11_ceros_y_minimos/polinomios_fisica.py):

- Ejercicio 1: hermite, cotas_hermite, raices_hermite (n hasta 21, y
  que n = 25 levante ValueError) y coeficientes_hermite.
- Ejercicio 2: coeficientes_van_der_waals, volumenes_van_der_waals
  (tres raíces reales, una sola) y punto_critico.
- Ejercicio 3: coeficientes_l1 y distancia_l1 (Tierra-Luna y Sol-Tierra).
- Ejercicio 4: polinomio_cadena, matriz_cadena, eigenvalores_cadena
  (N par e impar) y coeficientes_cadena.
- Que el script completo corra sin errores.

Los valores de referencia de las raíces se calcularon con NumPy, de
forma independiente. No revisa las respuestas a las preguntas ni los
docstrings: eso se revisa a mano.
"""

import importlib
import math
import subprocess
import sys
import unittest
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent.parent
CARPETA_UNIDAD = RAIZ / "unidades" / "11_ceros_y_minimos"
RUTA_SCRIPT = CARPETA_UNIDAD / "polinomios_fisica.py"

sys.path.insert(0, str(CARPETA_UNIDAD))
try:
    modulo = importlib.import_module("polinomios_fisica")
except ImportError:
    modulo = None

TOL = 1e-9

# Raíces positivas de H_n (NumPy, hermgauss).
HERMITE_POSITIVAS = {
    5: [0.958572464614, 2.020182870456],
    6: [0.436077411928, 1.335849074014, 2.350604973674],
    20: [0.245340708301, 0.737473728545, 1.234076215395, 1.738537712117,
         2.254974002089, 2.788806058428, 3.347854567383, 3.944764040116,
         4.603682449551, 5.387480890011],
    21: [0.479450707079, 0.961499634418, 1.448934250651, 1.944962949186,
         2.453552124513, 2.979991207705, 3.531972877138, 4.121995547492,
         4.773992343411, 5.550351873265],
}


def requiere(prueba, *nombres):
    if modulo is None:
        prueba.skipTest("todavía no existe unidades/11_ceros_y_minimos/polinomios_fisica.py")
    for nombre in nombres:
        if not hasattr(modulo, nombre):
            prueba.skipTest(f"todavía no existe la función {nombre} en polinomios_fisica.py")


def cerca(a, b, tol=TOL):
    return abs(a - b) <= tol * max(1.0, abs(b))


###############################################
# Ejercicio 1
###############################################


class TestHermite(unittest.TestCase):
    def test_hermite_valores(self):
        requiere(self, "hermite")
        self.assertTrue(cerca(modulo.hermite(0, 0.3)[0], 1.0), "H_0 incorrecto")
        self.assertTrue(cerca(modulo.hermite(0, 0.3)[1], 0.0), "H_0' incorrecto")
        self.assertTrue(cerca(modulo.hermite(1, 0.3)[0], 0.6), "H_1 incorrecto")
        self.assertTrue(cerca(modulo.hermite(1, 0.3)[1], 2.0), "H_1' incorrecto")
        for x in (-1.1, 0.7, 1.3):
            h, dh = modulo.hermite(3, x)
            self.assertTrue(cerca(h, 8 * x**3 - 12 * x), "H_3 incorrecto")
            self.assertTrue(cerca(dh, 24 * x**2 - 12), "H_3' incorrecto")
            h, dh = modulo.hermite(4, x)
            self.assertTrue(cerca(h, 16 * x**4 - 48 * x**2 + 12), "H_4 incorrecto")
            self.assertTrue(cerca(dh, 64 * x**3 - 96 * x), "H_4' incorrecto")

    def test_cotas_contienen_las_raices(self):
        requiere(self, "cotas_hermite")
        for n, positivas in HERMITE_POSITIVAS.items():
            inferiores, superiores = modulo.cotas_hermite(n)
            self.assertEqual(len(inferiores), n // 2, "número de cotas incorrecto")
            self.assertEqual(len(superiores), n // 2, "número de cotas incorrecto")
            for a, x, b in zip(inferiores, positivas, superiores):
                self.assertTrue(a <= x <= b, f"una raíz de H_{n} queda fuera de sus cotas")

    def test_raices_hermite(self):
        requiere(self, "raices_hermite")
        self.assertEqual(len(modulo.raices_hermite(1)), 1, "H_1 tiene una raíz")
        self.assertTrue(cerca(modulo.raices_hermite(1)[0], 0.0), "raíz de H_1 incorrecta")
        for n, positivas in HERMITE_POSITIVAS.items():
            raices = modulo.raices_hermite(n)
            self.assertEqual(len(raices), n, f"H_{n} debe tener {n} raíces")
            centro = [0.0] if n % 2 == 1 else []
            esperadas = [-x for x in reversed(positivas)] + centro + positivas
            for x, y in zip(raices, esperadas):
                self.assertTrue(cerca(x, y), f"raíces de H_{n} incorrectas o desordenadas")

    def test_raices_hermite_n_grande_falla(self):
        requiere(self, "raices_hermite")
        with self.assertRaises(ValueError, msg="con n = 25 se esperaba ValueError"):
            modulo.raices_hermite(25)

    def test_coeficientes_hermite(self):
        requiere(self, "coeficientes_hermite")
        for n, esperados in ((0, [1]), (1, [0, 2]), (3, [0, -12, 0, 8]),
                             (4, [12, 0, -48, 0, 16])):
            c = modulo.coeficientes_hermite(n)
            self.assertEqual(len(c), n + 1, f"H_{n} debe tener {n + 1} coeficientes")
            for a, b in zip(c, esperados):
                self.assertTrue(cerca(a, b), f"coeficientes de H_{n} incorrectos")


###############################################
# Ejercicio 2
###############################################


class TestVanDerWaals(unittest.TestCase):
    def test_coeficientes(self):
        requiere(self, "coeficientes_van_der_waals")
        R, a, b = 0.08206, 2.253, 0.04278
        P, T = 10.0, 150.0
        esperados = [-a * b, a, -(P * b + R * T), P]
        c = modulo.coeficientes_van_der_waals(P, T)
        self.assertEqual(len(c), 4, "la cúbica tiene 4 coeficientes")
        for x, y in zip(c, esperados):
            self.assertTrue(cerca(x, y), "coeficientes incorrectos (¿orden c0, c1, c2, c3?)")

    def test_tres_raices(self):
        requiere(self, "volumenes_van_der_waals")
        v = modulo.volumenes_van_der_waals(10.0, 150.0)
        esperados = [0.066418211957, 0.135384777601, 1.071877010442]
        self.assertEqual(len(v), 3, "a 150 K y 10 atm hay tres raíces reales")
        for x, y in zip(v, esperados):
            self.assertTrue(cerca(x, y), "volúmenes incorrectos o desordenados")

    def test_una_raiz(self):
        requiere(self, "volumenes_van_der_waals")
        for P, T, esperado in ((10.0, 300.0, 2.412860898689), (50.0, 250.0, 0.336067710075)):
            v = modulo.volumenes_van_der_waals(P, T)
            self.assertEqual(len(v), 1, f"a {T} K y {P} atm hay una sola raíz real")
            self.assertTrue(cerca(v[0], esperado), "volumen incorrecto")

    def test_punto_critico(self):
        requiere(self, "punto_critico")
        R, a, b = 0.08206, 2.253, 0.04278
        Tc, Pc, vc = modulo.punto_critico()
        self.assertTrue(cerca(Tc, 8 * a / (27 * R * b)), "T_c incorrecta")
        self.assertTrue(cerca(Pc, a / (27 * b**2)), "P_c incorrecta")
        self.assertTrue(cerca(vc, 3 * b), "v_c incorrecto")


###############################################
# Ejercicio 3
###############################################


class TestLagrange(unittest.TestCase):
    def test_coeficientes(self):
        requiere(self, "coeficientes_l1")
        mu = 0.01215
        esperados = [-mu, 2 * mu, -mu, 3 - 2 * mu, -(3 - mu), 1.0]
        c = modulo.coeficientes_l1(mu)
        self.assertEqual(len(c), 6, "la quíntica tiene 6 coeficientes")
        for x, y in zip(c, esperados):
            self.assertTrue(cerca(x, y), "coeficientes incorrectos (¿orden c0, ..., c5?)")

    def test_distancia(self):
        requiere(self, "distancia_l1")
        for mu, esperado in ((0.01215, 0.150931992683), (3.003e-6, 0.009969872614)):
            self.assertTrue(cerca(modulo.distancia_l1(mu), esperado, 1e-8),
                            "distancia a L1 incorrecta")


###############################################
# Ejercicio 4
###############################################


def exactos_cadena(N):
    return [2.0 - 2.0 * math.cos(k * math.pi / (N + 1)) for k in range(1, N + 1)]


class TestCadena(unittest.TestCase):
    def test_polinomio(self):
        requiere(self, "polinomio_cadena")
        for lam in (0.0, 1.0, 2.5, 5.0):
            self.assertTrue(cerca(modulo.polinomio_cadena(1, lam), 2 - lam), "D_1 incorrecto")
            self.assertTrue(cerca(modulo.polinomio_cadena(3, lam),
                                  -lam**3 + 6 * lam**2 - 10 * lam + 4), "D_3 incorrecto")

    def test_matriz(self):
        requiere(self, "matriz_cadena")
        K = modulo.matriz_cadena(4)
        esperada = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]
        self.assertEqual((K.rows, K.cols), (4, 4), "la matriz debe ser de 4 x 4")
        for i in range(4):
            for j in range(4):
                self.assertTrue(cerca(K[i][j], esperada[i][j]), "matriz incorrecta")

    def test_eigenvalores(self):
        requiere(self, "eigenvalores_cadena")
        for N in (1, 2, 9, 10, 25):
            lam = modulo.eigenvalores_cadena(N)
            self.assertEqual(len(lam), N, f"con N = {N} deben salir {N} eigenvalores")
            for x, y in zip(lam, exactos_cadena(N)):
                self.assertTrue(cerca(x, y, 1e-8), f"eigenvalores incorrectos con N = {N}")

    def test_coeficientes(self):
        requiere(self, "coeficientes_cadena")
        for N, esperados in ((1, [2, -1]), (3, [4, -10, 6, -1])):
            c = modulo.coeficientes_cadena(N)
            self.assertEqual(len(c), N + 1, f"D_{N} debe tener {N + 1} coeficientes")
            for a, b in zip(c, esperados):
                self.assertTrue(cerca(a, b), f"coeficientes de D_{N} incorrectos")


###############################################
# El script completo
###############################################


class TestScript(unittest.TestCase):
    def test_corre(self):
        if not RUTA_SCRIPT.exists():
            self.skipTest("todavía no existe unidades/11_ceros_y_minimos/polinomios_fisica.py")
        resultado = subprocess.run([sys.executable, str(RUTA_SCRIPT)], cwd=RAIZ,
                                   capture_output=True, text=True, timeout=600)
        self.assertEqual(resultado.returncode, 0,
                         "el script termina con un error; córranlo para ver cuál")


if __name__ == "__main__":
    unittest.main(verbosity=2)
