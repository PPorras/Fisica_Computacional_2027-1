#!/usr/bin/env python3
"""Pruebas para la Práctica 7 (ver practica_07.md), con `unittest`.

Se corre desde la raíz del repositorio con

    python3 practicas/practica7/pruebas_practica_07.py

con el entorno virtual activado (`source .venv/bin/activate`) y
`fiscomp` instalado en modo editable (`pip install -e .`; ver
README.md).

Mientras el módulo o alguna función no exista todavía, las pruebas que
la usan aparecen como `skipped` con un mensaje que dice qué falta: no
es un error, es la señal de que esa parte no está hecha. Como en las
prácticas anteriores, los mensajes no dicen el valor esperado ni el
obtenido: esa parte les toca investigarla a ustedes.

Qué se revisa (todo en unidades/13_problemas_de_valor_inicial/edos_fisica.py):

- Herramienta común: periodo.
- Ejercicio 1: f_oscilador, energia_oscilador, f_amortiguado,
  x_amortiguado_exacto, amplitud_teorica, amplitud_estacionaria y
  f_acoplados.
- Ejercicio 2: f_pendulo, energia_pendulo, paso_verlet y
  periodo_numerico.
- Ejercicio 3: f_lotka_volterra y cantidad_conservada.
- Ejercicio 4 (opcional): paso_trapecio_implicito y trapecio_implicito.
- Que el script completo corra sin errores.

Los valores de referencia se calcularon de forma independiente: las
soluciones exactas con el módulo math, y el período del péndulo con la
media aritmético-geométrica (K(A) = pi / (2 AGM(1, sqrt(1 - A^2)))). No
revisa las respuestas a las preguntas ni los docstrings: eso se revisa
a mano.
"""

import importlib
import math
import subprocess
import sys
import unittest
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent.parent
CARPETA_UNIDAD = RAIZ / "unidades" / "13_problemas_de_valor_inicial"
RUTA_SCRIPT = CARPETA_UNIDAD / "edos_fisica.py"

sys.path.insert(0, str(CARPETA_UNIDAD))
try:
    modulo = importlib.import_module("edos_fisica")
except ImportError:
    modulo = None

try:
    from fiscomp.edos import resolver_edo, rk4
    from fiscomp.vectores import VectorND
except ImportError:
    resolver_edo = rk4 = VectorND = None

TOL = 1e-9

# T/T0 del péndulo con la media aritmético-geométrica (theta0 en grados).
PERIODOS = {60: 1.0731820071493645, 150: 1.7622037295037567}


def requiere(prueba, *nombres):
    if modulo is None:
        prueba.skipTest("todavía no existe unidades/13_problemas_de_valor_inicial/edos_fisica.py")
    if VectorND is None:
        prueba.skipTest("no se pudo importar fiscomp")
    for nombre in nombres:
        if not hasattr(modulo, nombre):
            prueba.skipTest(f"todavía no existe la función {nombre} en edos_fisica.py")


def cerca(a, b, tol=TOL):
    return abs(a - b) <= tol * max(1.0, abs(b))


def componentes(v):
    """Las componentes de un VectorND (o de una lista) como lista."""
    return [v[i] for i in range(len(v))]


def vectores_cerca(prueba, obtenido, esperado, mensaje, tol=TOL):
    prueba.assertEqual(len(obtenido), len(esperado), mensaje + " (número de componentes)")
    for a, b in zip(componentes(obtenido), esperado):
        prueba.assertTrue(cerca(a, b, tol), mensaje)


###############################################
# Herramienta común
###############################################


class TestPeriodo(unittest.TestCase):
    def test_coseno(self):
        requiere(self, "periodo")
        ts = [0.01 * j for j in range(2001)]
        xs = [math.cos(3.0 * t) for t in ts]
        self.assertTrue(abs(modulo.periodo(ts, xs) - 2 * math.pi / 3) < 1e-6,
                        "periodo incorrecto con cos(3t)")

    def test_nivel(self):
        requiere(self, "periodo")
        ts = [0.01 * j for j in range(2001)]
        xs = [5.0 + 2.0 * math.sin(2.0 * t + 0.3) for t in ts]
        self.assertTrue(abs(modulo.periodo(ts, xs, nivel=5.0) - math.pi) < 1e-6,
                        "periodo incorrecto con nivel distinto de cero")

    def test_pocos_cruces(self):
        requiere(self, "periodo")
        ts = [0.1 * j for j in range(63)]
        xs = [math.sin(t - 1.0) for t in ts]  # un solo cruce hacia arriba, en t = 1
        with self.assertRaises(ValueError, msg="con menos de dos cruces se esperaba ValueError"):
            modulo.periodo(ts, xs)


###############################################
# Ejercicio 1
###############################################


class TestOsciladores(unittest.TestCase):
    def test_oscilador(self):
        requiere(self, "f_oscilador", "energia_oscilador")
        vectores_cerca(self, modulo.f_oscilador(0.3, VectorND([1.5, -2.0]), 2.0), [-2.0, -6.0],
                       "f_oscilador incorrecta")
        self.assertTrue(cerca(modulo.energia_oscilador(VectorND([1.5, -2.0]), 2.0), 6.5),
                        "energia_oscilador incorrecta")

    def test_energia_euler(self):
        requiere(self, "f_oscilador", "energia_oscilador")
        from fiscomp.edos import euler
        omega, n, b = 2.0, 51, 3.0
        h = b / (n - 1)
        ts, ys = euler(lambda t, y: modulo.f_oscilador(t, y, omega), 0.0, b, n, VectorND([1.0, 0.0]))
        cociente = modulo.energia_oscilador(ys[-1], omega) / modulo.energia_oscilador(ys[0], omega)
        self.assertTrue(cerca(cociente, (1 + omega**2 * h**2) ** (n - 1), 1e-10),
                        "con Euler la energía del oscilador debe multiplicarse por 1 + omega^2 h^2 en cada paso")

    def test_amortiguado(self):
        requiere(self, "f_amortiguado")
        y = VectorND([0.5, -1.0])
        vectores_cerca(self, modulo.f_amortiguado(0.0, y, 2.0, 0.3), [-1.0, 0.3 - 2.0],
                       "f_amortiguado incorrecta sin forzamiento")
        valor = modulo.f_amortiguado(1.2, y, 2.0, 0.3, 0.7, 1.5)
        vectores_cerca(self, valor, [-1.0, 0.3 - 2.0 + 0.7 * math.cos(1.8)],
                       "f_amortiguado incorrecta con forzamiento")

    def test_amortiguado_exacto(self):
        requiere(self, "x_amortiguado_exacto")
        x0, v0, w0 = 1.2, -0.4, 1.0
        # Subamortiguado.
        g = 0.6
        wd = math.sqrt(w0**2 - g**2 / 4)
        for t in (0.0, 0.7, 3.1):
            esperado = math.exp(-g * t / 2) * (x0 * math.cos(wd * t) + (v0 + g * x0 / 2) / wd * math.sin(wd * t))
            self.assertTrue(cerca(modulo.x_amortiguado_exacto(t, x0, v0, w0, g), esperado),
                            "x_amortiguado_exacto incorrecta en el régimen subamortiguado")
        # Crítico.
        g = 2.0
        for t in (0.0, 0.7, 3.1):
            esperado = math.exp(-t) * (x0 + (v0 + x0) * t)
            self.assertTrue(cerca(modulo.x_amortiguado_exacto(t, x0, v0, w0, g), esperado),
                            "x_amortiguado_exacto incorrecta en el régimen crítico")
        # Sobreamortiguado.
        g = 5.0
        r1 = -g / 2 + math.sqrt(g**2 / 4 - w0**2)
        r2 = -g / 2 - math.sqrt(g**2 / 4 - w0**2)
        c1 = (v0 - r2 * x0) / (r1 - r2)
        for t in (0.0, 0.7, 3.1):
            esperado = c1 * math.exp(r1 * t) + (x0 - c1) * math.exp(r2 * t)
            self.assertTrue(cerca(modulo.x_amortiguado_exacto(t, x0, v0, w0, g), esperado),
                            "x_amortiguado_exacto incorrecta en el régimen sobreamortiguado")

    def test_amplitud_teorica(self):
        requiere(self, "amplitud_teorica")
        self.assertTrue(cerca(modulo.amplitud_teorica(1.0, 0.5, 1.0, 1.0), 2.0),
                        "amplitud_teorica incorrecta en omega = omega0")
        esperado = 2.0 / math.sqrt((1.0 - 0.49) ** 2 + 0.01 * 0.49)
        self.assertTrue(cerca(modulo.amplitud_teorica(1.0, 0.1, 2.0, 0.7), esperado),
                        "amplitud_teorica incorrecta")

    def test_amplitud_estacionaria(self):
        requiere(self, "amplitud_estacionaria")
        for gamma, omega in ((0.5, 1.0), (0.5, 0.7), (1.0, 1.3)):
            esperado = 1.0 / math.sqrt((1.0 - omega**2) ** 2 + gamma**2 * omega**2)
            valor = modulo.amplitud_estacionaria(1.0, gamma, 1.0, omega)
            self.assertTrue(abs(valor - esperado) < 2e-3 * esperado,
                            f"amplitud_estacionaria lejos de la teórica con gamma = {gamma}, omega = {omega}")

    def test_acoplados(self):
        requiere(self, "f_acoplados")
        y = VectorND([0.3, -0.2, 1.0, 2.0])
        vectores_cerca(self, modulo.f_acoplados(0.0, y, 1.5, 0.1),
                       [1.0, 2.0, -2.25 * 0.3 - 0.1 * 0.5, 2.25 * 0.2 - 0.1 * (-0.5)],
                       "f_acoplados incorrecta")

    def test_modos_normales(self):
        requiere(self, "f_acoplados", "periodo")
        w0, kappa = 1.0, 0.2
        f = lambda t, y: modulo.f_acoplados(t, y, w0, kappa)
        ts, ys = rk4(f, 0.0, 40.0, 4001, VectorND([1.0, -1.0, 0.0, 0.0]))
        w = 2 * math.pi / modulo.periodo(ts, [y[0] for y in ys])
        self.assertTrue(abs(w - math.sqrt(w0**2 + 2 * kappa)) < 1e-6,
                        "el modo en contrafase no tiene la frecuencia esperada")


###############################################
# Ejercicio 2
###############################################


class TestPendulo(unittest.TestCase):
    def test_pendulo(self):
        requiere(self, "f_pendulo", "energia_pendulo")
        vectores_cerca(self, modulo.f_pendulo(0.0, VectorND([1.0, 0.5])), [0.5, -math.sin(1.0)],
                       "f_pendulo incorrecta")
        self.assertTrue(cerca(modulo.energia_pendulo(VectorND([1.0, 0.5])), 0.125 + 1 - math.cos(1.0)),
                        "energia_pendulo incorrecta")

    def test_verlet_un_paso(self):
        requiere(self, "paso_verlet")
        w, h, x, v = 2.0, 0.1, 0.8, -0.3
        f = lambda t, y: VectorND([y[1], -w**2 * y[0]])
        x1 = x + h * v - h**2 / 2 * w**2 * x
        v1 = v - h / 2 * w**2 * (x + x1)
        vectores_cerca(self, modulo.paso_verlet(f, 0.0, VectorND([x, v]), h), [x1, v1],
                       "paso_verlet incorrecto con el oscilador armónico")

    def test_verlet_energia(self):
        requiere(self, "paso_verlet", "f_pendulo", "energia_pendulo")
        y0 = VectorND([math.pi / 3, 0.0])
        e0 = modulo.energia_pendulo(y0)
        ts, ys = resolver_edo(modulo.paso_verlet, modulo.f_pendulo, 0.0, 300.0, 3001, y0)
        peor = max(abs(modulo.energia_pendulo(y) - e0) / e0 for y in ys)
        self.assertTrue(peor < 5e-3, "con Verlet la energía del péndulo debería quedarse acotada")

    def test_periodo_numerico(self):
        requiere(self, "periodo_numerico")
        for grados, esperado in PERIODOS.items():
            valor = modulo.periodo_numerico(math.radians(grados))
            self.assertTrue(abs(valor - esperado) < 1e-7, f"periodo_numerico incorrecto con {grados}°")


###############################################
# Ejercicio 3
###############################################


class TestLotkaVolterra(unittest.TestCase):
    def test_lado_derecho(self):
        requiere(self, "f_lotka_volterra")
        vectores_cerca(self, modulo.f_lotka_volterra(0.0, VectorND([10.0, 5.0]), 1.0, 0.1, 1.5, 0.075),
                       [10.0 - 5.0, 0.075 * 50.0 - 7.5], "f_lotka_volterra incorrecta")

    def test_equilibrio(self):
        requiere(self, "f_lotka_volterra")
        vectores_cerca(self, modulo.f_lotka_volterra(0.0, VectorND([20.0, 10.0]), 1.0, 0.1, 1.5, 0.075),
                       [0.0, 0.0], "en el equilibrio las derivadas deben ser cero")

    def test_cantidad_conservada(self):
        requiere(self, "cantidad_conservada")
        esperado = 0.075 * 10.0 - 1.5 * math.log(10.0) + 0.1 * 5.0 - math.log(5.0)
        self.assertTrue(cerca(modulo.cantidad_conservada(VectorND([10.0, 5.0]), 1.0, 0.1, 1.5, 0.075),
                              esperado), "cantidad_conservada incorrecta")


###############################################
# Ejercicio 4 (opcional)
###############################################


class TestTrapecioImplicito(unittest.TestCase):
    def test_paso_lineal(self):
        requiere(self, "paso_trapecio_implicito")
        # y' = mu y: el factor por paso es (1 + z/2) / (1 - z/2), z = mu h.
        # (Se evita z = -2, donde la raíz es exactamente cero y el
        # criterio relativo de la secante divide entre cero.)
        for mu, h in ((-20.0, 0.05), (-500.0, 0.015), (3.0, 0.2)):
            z = mu * h
            valor = modulo.paso_trapecio_implicito(lambda x, y: mu * y, 0.0, 1.0, h)
            self.assertTrue(cerca(valor, (1 + z / 2) / (1 - z / 2), 1e-10),
                            "paso_trapecio_implicito incorrecto con la ecuación de prueba")

    def test_orden(self):
        requiere(self, "trapecio_implicito")
        f = lambda x, y: -y + math.cos(x)
        exacto = 0.5 * (math.cos(1.0) + math.sin(1.0)) + 0.5 * math.exp(-1.0)  # y(0) = 1
        e1 = exacto - modulo.trapecio_implicito(f, 0.0, 1.0, 21, 1.0)[1][-1]
        e2 = exacto - modulo.trapecio_implicito(f, 0.0, 1.0, 41, 1.0)[1][-1]
        self.assertTrue(3.8 < e1 / e2 < 4.2, "el trapecio implícito debe tener error O(h^2)")


###############################################
# El script completo
###############################################


class TestScript(unittest.TestCase):
    def test_corre(self):
        if not RUTA_SCRIPT.exists():
            self.skipTest("todavía no existe unidades/13_problemas_de_valor_inicial/edos_fisica.py")
        resultado = subprocess.run([sys.executable, str(RUTA_SCRIPT)], cwd=RAIZ,
                                   capture_output=True, text=True, timeout=600)
        self.assertEqual(resultado.returncode, 0,
                         "el script termina con un error; córranlo para ver cuál")


if __name__ == "__main__":
    unittest.main(verbosity=2)
