"""Números aleatorios e integración de Monte Carlo, escritos desde cero.

Ver unidades/14_monte_carlo/README.md para la teoría: generadores
lineales congruenciales, la media muestral y su varianza, el muestreo
por transformada inversa, el muestreo por importancia, Monte Carlo en
muchas dimensiones y el algoritmo de Metropolis.

Convenciones:

- Todas las funciones de integración regresan (valor, error): la
  estimación de la integral y la desviación estándar de esa estimación
  (la "barra de error" de un resultado de Monte Carlo).
- Todas reciben una `semilla` (entera) y crean con ella su propio
  generador, random.Random(semilla). Así, con la misma semilla el
  resultado es exactamente el mismo cada vez que se corre (se puede
  depurar y comparar), y una función no altera los números aleatorios
  que usa otra.
- Un punto de d dimensiones es una lista de d floats.

Entre paréntesis, en cada docstring, el nombre de la función
equivalente en [1], cuando la hay.

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

import random

from fiscomp.funciones_especiales import raiz_cuadrada

# Semilla por defecto (la misma que se usa en [1]).
SEMILLA = 314159

###############################################
# Generador lineal congruencial
###############################################


class GeneradorLCG:
    """Generador lineal congruencial (LCG), ec. 7.164 de [1]:

        u_i = (p u_(i-1) + c) mod m.

    Produce enteros de 0 a m - 1; al dividirlos entre m da floats en
    [0, 1). Tiene los métodos random() y uniform(a, b) con los mismos
    nombres que random.Random, así que se puede usar en su lugar.

    p, c, m: enteros que definen el generador.
    semilla: el entero u_0 con el que empieza la sucesión.
    """

    def __init__(self, p: int, c: int, m: int, semilla: int):
        self.p = p
        self.c = c
        self.m = m
        self.u = semilla % m

    def __repr__(self):
        return f"GeneradorLCG(p={self.p}, c={self.c}, m={self.m}, u={self.u})"

    def entero(self) -> int:
        """Avanza la sucesión un paso y regresa el nuevo entero u_i."""
        self.u = (self.p * self.u + self.c) % self.m
        return self.u

    def random(self) -> float:
        """Float uniforme en [0, 1): r_i = u_i / m (ec. 7.168 de [1])."""
        return self.entero() / self.m

    def uniform(self, a: float, b: float) -> float:
        """Float uniforme en [a, b): x_i = a + (b - a) r_i (ec. 7.170 de [1])."""
        return a + (b - a) * self.random()


###############################################
# Estadística de una muestra
###############################################


def media_y_error(valores: list) -> tuple:
    """Media muestral y desviación estándar de la media muestral
    (stats), ecs. 7.178 y 7.184 de [1]:

        media = (1/n) suma f_i,
        error = sqrt( (media de f^2 - media^2) / (n - 1) ).

    valores: lista de n >= 2 números f_0, ..., f_(n-1).

    Regresa (media, error). Si por redondeo la varianza sale negativa
    (todos los valores iguales, o casi), el error es 0.
    """
    n = len(valores)
    if n < 2:
        raise ValueError(f"se necesitan al menos 2 valores (n = {n})")
    suma = 0.0
    suma_cuadrados = 0.0
    for f in valores:
        suma += f
        suma_cuadrados += f * f
    media = suma / n
    media_cuadrados = suma_cuadrados / n
    varianza_media = (media_cuadrados - media * media) / (n - 1)
    if varianza_media <= 0.0:
        return media, 0.0
    return media, raiz_cuadrada(varianza_media)


###############################################
# Monte Carlo en una dimensión
###############################################


def montecarlo(f, a: float, b: float, n: int, semilla: int = SEMILLA) -> tuple:
    """Integral de f de a a b con muestreo uniforme (montecarlo con
    option="uniform"), ec. 7.188 de [1]:

        integral ~ (b - a) media(f(X_i))  +-  (b - a) error,

    con X_0, ..., X_(n-1) uniformes en [a, b).

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración; n: número de muestras (n >= 2).
    semilla: semilla del generador.

    Regresa (valor, error). Misma interfaz (f, a, b, n) que las reglas
    de fiscomp/integrales.py.
    """
    generador = random.Random(semilla)
    valores = [f(generador.uniform(a, b)) for _ in range(n)]
    media, error = media_y_error(valores)
    return (b - a) * media, (b - a) * error


def montecarlo_importancia(f, w, g_inversa, n: int, semilla: int = SEMILLA) -> tuple:
    """Integral de f con muestreo por importancia (montecarlo con
    option="is"), ec. 7.201 de [1], con w normalizada a 1:

        integral de a a b de f(x) dx = integral de w(x) [f(x) / w(x)] dx
                                     ~ media(f(X_i) / w(X_i)),

    con X_i = g_inversa(U_i) y U_i uniformes en [0, 1). Los X_i quedan
    distribuidos según w (muestreo por transformada inversa).

    f: función a integrar (de una variable).
    w: densidad de probabilidad en [a, b]: positiva, con integral 1.
    g_inversa: la inversa de g(x) = integral de a a x de w; manda
        [0, 1) en [a, b). Los límites a, b están "escondidos" en ella.
    n: número de muestras (n >= 2); semilla: semilla del generador.

    Regresa (valor, error).
    """
    generador = random.Random(semilla)
    valores = []
    for _ in range(n):
        x = g_inversa(generador.random())
        valores.append(f(x) / w(x))
    return media_y_error(valores)


###############################################
# Monte Carlo en muchas dimensiones
###############################################


def montecarlo_multidimensional(f, a: float, b: float, d: int, n: int, semilla: int = SEMILLA) -> tuple:
    """Integral de f sobre el hipercubo [a, b]^d con muestreo uniforme,
    ec. 7.210 de [1]:

        integral ~ V media(f(X_i))  +-  V error,   V = (b - a)^d,

    donde cada X_i es una lista de d números uniformes en [a, b).

    f: función de d variables: recibe una lista x de d floats y regresa
       un float.
    a, b: límites de integración (iguales en todas las variables).
    d: dimensión; n: número de muestras (n >= 2).
    semilla: semilla del generador.

    Regresa (valor, error).
    """
    generador = random.Random(semilla)
    volumen = (b - a) ** d
    valores = []
    for _ in range(n):
        x = [generador.uniform(a, b) for _ in range(d)]
        valores.append(f(x))
    media, error = media_y_error(valores)
    return volumen * media, volumen * error


def caminata_metropolis(f, w, x0: list, theta: float, n_medidas: int, cada: int, semilla: int = SEMILLA) -> tuple:
    """Caminata aleatoria de Metropolis, ecs. 7.220 a 7.222 de [1]: una
    cadena de Markov X_0, X_1, ... cuyos puntos acaban distribuidos
    según w. En cada paso:

    1. se propone Y = X + theta U, con U una lista de d números
       uniformes en [-1, 1);
    2. se acepta (X <- Y) con probabilidad min(1, w(Y) / w(X)); si no,
       X se queda donde estaba;
    3. cada `cada` pasos se "mide" f(X) (empezando por el paso 0).

    Solo importan los cocientes de w, así que w no necesita estar
    normalizada. Si w(Y) = 0, el paso siempre se rechaza: así se impone
    un dominio (por ejemplo, x >= 0).

    f: función de d variables (recibe una lista de d floats).
    w: densidad (no negativa) de d variables, con w(x0) > 0.
    x0: punto inicial (lista de d floats).
    theta: tamaño máximo del paso en cada coordenada.
    n_medidas: número de medidas; en total se dan n_medidas * cada
        pasos.
    cada: número de pasos entre dos medidas (n_m en [1]).
    semilla: semilla del generador.

    Regresa (medidas, aceptacion): la lista de los n_medidas valores
    f(X_i) medidos y la fracción de pasos propuestos que se aceptaron.
    """
    generador = random.Random(semilla)
    x = list(x0)
    w_x = w(x)
    if w_x <= 0.0:
        raise ValueError(f"w(x0) debe ser positiva (w(x0) = {w_x})")
    aceptados = 0
    medidas = []
    for paso in range(n_medidas * cada):
        y = [xj + theta * generador.uniform(-1.0, 1.0) for xj in x]
        w_y = w(y)
        # Con w_y = 0 el cociente es 0 y "<" nunca acepta (con "<=" se
        # aceptaría si el generador diera exactamente 0.0).
        if generador.random() < w_y / w_x:
            x = y
            w_x = w_y
            aceptados += 1
        if paso % cada == 0:
            medidas.append(f(x))
    return medidas, aceptados / (n_medidas * cada)


def metropolis(f, w, x0: list, theta: float, n_medidas: int, cada: int, semilla: int = SEMILLA) -> tuple:
    """Integral de w(x) f(x) sobre todo el espacio con el algoritmo de
    Metropolis, ec. 7.211 de [1] (sin el volumen V):

        integral de w(x) f(x) d^d x ~ media(f(X_i))  +-  error,

    donde los X_i son las medidas de caminata_metropolis (ver ahí el
    significado de los argumentos). Aquí w sí debe estar normalizada
    (integral de w = 1) para que el resultado sea la integral; si no lo
    está, el resultado es el promedio de f pesado con w.

    n_medidas debe ser >= 2.

    Regresa (valor, error, aceptacion).
    """
    medidas, aceptacion = caminata_metropolis(f, w, x0, theta, n_medidas, cada, semilla)
    valor, error = media_y_error(medidas)
    return valor, error, aceptacion
