#!/usr/bin/env python3
"""Pruebas para la Práctica 6 (ver practica_06.md), con `unittest`.

Se corre desde la raíz del repositorio con

    python3 practicas/practica6/pruebas_practica_06.py

con el entorno virtual activado (`source .venv/bin/activate`) y
`fiscomp` instalado en modo editable (`pip install -e .`; ver
README.md).

Mientras el módulo o alguna función no exista todavía, las pruebas que
la usan aparecen como `skipped` con un mensaje que dice qué falta: no
es un error, es la señal de que esa parte no está hecha. Como en las
prácticas anteriores, los mensajes no dicen el valor esperado ni el
obtenido: esa parte les toca investigarla a ustedes.

Qué se revisa (todo en unidades/12_integrales/integrales_fisica.py):

- Ejercicio 1: punto_medio, trapecio_adaptativo (mismo resultado y
  mismo n que adaptativa, evaluando f exactamente n veces),
  periodo_pendulo y periodo_directo.
- Ejercicio 2: integrando_debye, integral_debye_infinita y
  capacidad_debye.
- Ejercicio 3: gauss_legendre_2d, potencial_placa y
  potencial_placa_centro.
- Que el script completo corra sin errores.

Los valores de referencia se calcularon de forma independiente: el
período con la media aritmético-geométrica (K(A) = pi / (2 AGM(1,
sqrt(1 - A^2)))) y las demás integrales con NumPy y 400 puntos de
Gauss-Legendre. No revisa las respuestas a las preguntas ni los
docstrings: eso se revisa a mano.
"""

import importlib
import math
import subprocess
import sys
import unittest
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent.parent
CARPETA_UNIDAD = RAIZ / "unidades" / "12_integrales"
RUTA_SCRIPT = CARPETA_UNIDAD / "integrales_fisica.py"

sys.path.insert(0, str(CARPETA_UNIDAD))
try:
    modulo = importlib.import_module("integrales_fisica")
except ImportError:
    modulo = None

try:
    from fiscomp.integrales import adaptativa, trapecio
except ImportError:
    adaptativa = trapecio = None

TOL = 1e-9

# T/T0 con la media aritmético-geométrica (theta0 en grados).
PERIODOS = {10: 1.0019071881432167, 60: 1.0731820071493645,
            120: 1.3728805006183504, 150: 1.7622037295037567}
# C_V / 3Nk con t = T / Theta_D.
DEBYE = {0.5: 0.8254080384124971, 1.0: 0.9517321357032699, 2.0: 0.9876107520997267}
# V(z) / k sigma de la placa [-1, 1] x [-1, 1].
PLACA = {0.5: 4.583161213733238, 1.0: 3.1734364853060955, 2.0: 1.85719553963962}


def requiere(prueba, *nombres):
    if modulo is None:
        prueba.skipTest("todavía no existe unidades/12_integrales/integrales_fisica.py")
    for nombre in nombres:
        if not hasattr(modulo, nombre):
            prueba.skipTest(f"todavía no existe la función {nombre} en integrales_fisica.py")


def cerca(a, b, tol=TOL):
    return abs(a - b) <= tol * max(1.0, abs(b))


class Contador:
    """Cuenta las evaluaciones de una función."""

    def __init__(self, funcion):
        self.funcion = funcion
        self.evaluaciones = 0

    def __call__(self, x):
        self.evaluaciones += 1
        return self.funcion(x)


def varilla(x):
    return 1 / math.sqrt(x**2 + 1)


###############################################
# Ejercicio 1
###############################################


class TestPendulo(unittest.TestCase):
    def test_punto_medio(self):
        requiere(self, "punto_medio")
        recta = lambda x: 3 * x - 1
        self.assertTrue(cerca(modulo.punto_medio(recta, 0.0, 2.0, 2), 4.0),
                        "punto_medio debe ser exacta para una recta")
        self.assertTrue(cerca(modulo.punto_medio(recta, -1.0, 3.0, 7), 8.0),
                        "punto_medio debe ser exacta para una recta")
        self.assertTrue(cerca(modulo.punto_medio(varilla, 0.0, 1.0, 11), 0.8815209329763756),
                        "punto_medio incorrecta con la varilla y n = 11")
        self.assertTrue(cerca(modulo.punto_medio(varilla, 0.0, 1.0, 51), 0.8813794796276012),
                        "punto_medio incorrecta con la varilla y n = 51")
        with self.assertRaises(ValueError, msg="con n = 1 se esperaba ValueError"):
            modulo.punto_medio(varilla, 0.0, 1.0, 1)

    def test_trapecio_adaptativo(self):
        requiere(self, "trapecio_adaptativo")
        if adaptativa is None:
            self.skipTest("no se pudo importar fiscomp.integrales")
        A = math.sin(math.pi / 6)
        k_integrando = lambda phi: 1 / math.sqrt(1 - A**2 * math.sin(phi) ** 2)
        for f, b, tol in ((varilla, 1.0, 1e-8), (k_integrando, math.pi / 2, 1e-12),
                          (math.exp, 2.0, 1e-10)):
            esperado, n_esperado = adaptativa(f, 0.0, b, trapecio, tol=tol)
            contador = Contador(f)
            valor, n = modulo.trapecio_adaptativo(contador, 0.0, b, tol=tol)
            self.assertIsNotNone(valor, "trapecio_adaptativo no convergió")
            self.assertEqual(n, n_esperado, "trapecio_adaptativo debe parar con el mismo n que adaptativa")
            self.assertTrue(cerca(valor, esperado, 1e-12), "trapecio_adaptativo da otro resultado")
            self.assertEqual(contador.evaluaciones, n,
                             "trapecio_adaptativo debe evaluar f exactamente n veces")

    def test_trapecio_adaptativo_no_converge(self):
        requiere(self, "trapecio_adaptativo")
        valor, n = modulo.trapecio_adaptativo(varilla, 0.0, 1.0, kmax=3, tol=1e-14)
        self.assertIsNone(valor, "si no alcanza la tolerancia debe regresar (None, n)")

    def test_periodo_pendulo(self):
        requiere(self, "periodo_pendulo")
        for grados, esperado in PERIODOS.items():
            valor = modulo.periodo_pendulo(math.radians(grados), 40)
            self.assertTrue(cerca(valor, esperado), f"periodo_pendulo incorrecto con {grados}°")
        self.assertTrue(cerca(modulo.periodo_pendulo(1e-6), 1.0),
                        "con amplitud muy chica T/T0 debe ser 1")

    def test_periodo_directo(self):
        requiere(self, "periodo_directo")
        valor = modulo.periodo_directo(math.radians(60), 10001)
        self.assertTrue(abs(valor - PERIODOS[60]) < 1e-2,
                        "periodo_directo con n = 10001 está demasiado lejos")
        self.assertTrue(valor < PERIODOS[60], "periodo_directo debe quedar por debajo del valor exacto")


###############################################
# Ejercicio 2
###############################################


class TestDebye(unittest.TestCase):
    def test_integrando(self):
        requiere(self, "integrando_debye")
        self.assertTrue(cerca(modulo.integrando_debye(0.0), 0.0), "el integrando en x = 0 debe ser 0")
        self.assertTrue(cerca(modulo.integrando_debye(1.0), math.e / (math.e - 1) ** 2),
                        "integrando incorrecto en x = 1")
        self.assertTrue(abs(modulo.integrando_debye(1e-8) - 1e-16) < 1e-20,
                        "integrando incorrecto en x = 1e-8 (cerca de x^2)")
        self.assertTrue(cerca(modulo.integrando_debye(800.0), 0.0),
                        "el integrando debe funcionar (y ser ~0) en x = 800")

    def test_integral_infinita(self):
        requiere(self, "integral_debye_infinita")
        self.assertTrue(cerca(modulo.integral_debye_infinita(80), 4 * math.pi**4 / 15),
                        "integral_debye_infinita incorrecta con n = 80")

    def test_capacidad(self):
        requiere(self, "capacidad_debye")
        for t, esperado in DEBYE.items():
            self.assertTrue(cerca(modulo.capacidad_debye(t, 40), esperado),
                            f"capacidad_debye incorrecta con t = {t}")
        self.assertTrue(abs(modulo.capacidad_debye(50.0) - 1.0) < 1e-3,
                        "a temperatura alta C_V / 3Nk debe tender a 1")


###############################################
# Ejercicio 3
###############################################


class TestPlaca(unittest.TestCase):
    def test_gauss_2d(self):
        requiere(self, "gauss_legendre_2d")
        # x^3 y^2 en [0, 2] x [-1, 3]: (16/4) (28/3)
        valor = modulo.gauss_legendre_2d(lambda x, y: x**3 * y**2, 0.0, 2.0, -1.0, 3.0, 3)
        self.assertTrue(cerca(valor, 4 * 28 / 3), "gauss_legendre_2d incorrecta con un polinomio")
        valor = modulo.gauss_legendre_2d(lambda x, y: x * math.exp(y), 1.0, 2.0, 0.0, 1.0, 10)
        self.assertTrue(cerca(valor, 1.5 * (math.e - 1)), "gauss_legendre_2d incorrecta con x e^y")

    def test_potencial(self):
        requiere(self, "potencial_placa")
        for z, esperado in PLACA.items():
            self.assertTrue(cerca(modulo.potencial_placa(z, 40), esperado),
                            f"potencial_placa incorrecto con z = {z}")
        self.assertTrue(abs(modulo.potencial_placa(1000.0) * 1000.0 - 4.0) < 1e-5,
                        "lejos de la placa V debe parecerse a 4/z")

    def test_centro(self):
        requiere(self, "potencial_placa_centro")
        self.assertTrue(cerca(modulo.potencial_placa_centro(16), 8 * math.log(1 + math.sqrt(2))),
                        "potencial_placa_centro incorrecto con n = 16")


###############################################
# El script completo
###############################################


class TestScript(unittest.TestCase):
    def test_corre(self):
        if not RUTA_SCRIPT.exists():
            self.skipTest("todavía no existe unidades/12_integrales/integrales_fisica.py")
        resultado = subprocess.run([sys.executable, str(RUTA_SCRIPT)], cwd=RAIZ,
                                   capture_output=True, text=True, timeout=600)
        self.assertEqual(resultado.returncode, 0,
                         "el script termina con un error; córranlo para ver cuál")


if __name__ == "__main__":
    unittest.main(verbosity=2)
