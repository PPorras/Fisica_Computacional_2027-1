"""Integrales definidas (cuadratura), escritas desde cero.

Ver unidades/12_integrales/README.md para la teoría: las reglas de
Newton-Cotes (rectángulo, trapecio y Simpson) y su error, la
integración adaptativa, la integración de Romberg y la cuadratura de
Gauss-Legendre.

Convenciones:

- Todas las reglas reciben (f, a, b, n): la función a integrar, los
  límites de integración y el número de puntos n (no el número de
  paneles, que es N = n - 1). Así se pueden intercambiar unas por
  otras sin cambiar nada más.
- Las reglas de Newton-Cotes usan la malla de puntos igualmente
  espaciados x_i = a + i h, con h = (b - a) / (n - 1) e
  i = 0, 1, ..., n - 1.
- Los métodos iterativos (adaptativa, romberg) regresan (valor, n): la
  integral y el número de puntos de la última regla que se usó, o
  (None, n) si no alcanzaron la tolerancia, como los métodos de
  fiscomp/raices.py.

Entre paréntesis, en cada docstring, el nombre de la función
equivalente en [1].

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

from fiscomp.polinomios import legendre, raices_legendre

###############################################
# Reglas de Newton-Cotes
###############################################


def rectangulo(f, a: float, b: float, n: int) -> float:
    """Regla del rectángulo compuesta (rectangle), ec. 7.11 de [1]:

        integral de a a b de f(x) dx  ~  h [f(x_0) + f(x_1) + ... + f(x_{n-2})]

    La altura de cada rectángulo es el valor de f en el extremo
    izquierdo del panel, así que el último punto (x_{n-1} = b) no se usa:
    la regla es semiabierta. Error O(h).

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración; n: número de puntos (entero >= 2).
    """
    if n < 2:
        raise ValueError(f"la regla del rectángulo necesita n >= 2 puntos (n = {n})")
    h = (b - a) / (n - 1)
    suma = 0.0
    for i in range(n - 1):
        suma += f(a + i * h)
    return h * suma


def trapecio(f, a: float, b: float, n: int) -> float:
    """Regla del trapecio compuesta (trapezoid), ec. 7.31 de [1]:

        integral  ~  h [f(x_0)/2 + f(x_1) + ... + f(x_{n-2}) + f(x_{n-1})/2]

    Es decir, los pesos son h en los puntos interiores y h/2 en los dos
    extremos. Error O(h^2).

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración; n: número de puntos (entero >= 2).
    """
    if n < 2:
        raise ValueError(f"la regla del trapecio necesita n >= 2 puntos (n = {n})")
    h = (b - a) / (n - 1)
    suma = 0.5 * (f(a) + f(b))
    for i in range(1, n - 1):
        suma += f(a + i * h)
    return h * suma


def simpson(f, a: float, b: float, n: int) -> float:
    """Regla de Simpson (1/3) compuesta (simpson), ec. 7.46 de [1]:

        integral  ~  (h/3) [f(x_0) + 4 f(x_1) + 2 f(x_2) + 4 f(x_3) + ...
                            + 2 f(x_{n-3}) + 4 f(x_{n-2}) + f(x_{n-1})]

    Los puntos con índice impar llevan peso 4h/3, los interiores con
    índice par 2h/3 y los dos extremos h/3. Cada parábola usa dos
    paneles, así que el número de paneles debe ser par, es decir, n debe
    ser impar. Error O(h^4).

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración; n: número de puntos (entero impar >= 3).
    Si n es par o menor que 3, levanta ValueError (en [1] no se revisa y
    la regla da un resultado equivocado sin avisar).
    """
    if n < 3 or n % 2 == 0:
        raise ValueError(f"la regla de Simpson necesita un número impar de puntos n >= 3 (n = {n})")
    h = (b - a) / (n - 1)
    suma = f(a) + f(b)
    for i in range(1, n - 1):
        peso = 4 if i % 2 == 1 else 2
        suma += peso * f(a + i * h)
    return h / 3 * suma


###############################################
# Integración adaptativa
###############################################

# Al duplicar el número de paneles, el error de la regla con N' = 2N
# paneles se estima como (I_N' - I_N) / denominador (ecs. 7.62 a 7.64
# de [1]). Las funciones son objetos como cualquier otro, así que
# pueden ser las llaves de un diccionario.
DENOMINADORES = {rectangulo: 1, trapecio: 3, simpson: 15}


def adaptativa(f, a: float, b: float, regla, kmax: int = 20, tol: float = 1e-12,
               imprimir: bool = False):
    """Integración adaptativa duplicando el número de paneles (adaptive).

    Calcula la integral con la regla dada y n puntos, luego con
    n' = 2n - 1 puntos (el doble de paneles), y estima el error
    relativo del resultado nuevo como

        |I_N' - I_N| / (denominador |I_N'|),

    con denominador 1, 3 o 15 para el rectángulo, el trapecio o Simpson
    (ver DENOMINADORES). Si el error estimado es menor que tol, termina;
    si no, vuelve a duplicar. Empieza con n = 3 (dos paneles), para que
    Simpson siempre reciba un número impar de puntos.

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración.
    regla: rectangulo, trapecio o simpson (la función misma, no su
           nombre).
    kmax: número máximo de duplicaciones (entero); tol: tolerancia del
          error relativo estimado.
    imprimir: si es True, imprime en cada paso n', I_N' y el error
              estimado.
    Regresa (valor, n): la integral y el número de puntos de la última
    regla, o (None, n) si no alcanzó la tolerancia. Si regla no está en
    DENOMINADORES, levanta ValueError; si la integral vale cero
    exactamente, el error relativo no está definido y se levanta
    ZeroDivisionError.
    """
    if regla not in DENOMINADORES:
        raise ValueError("regla debe ser rectangulo, trapecio o simpson")
    denominador = DENOMINADORES[regla]

    n = 3
    valor = regla(f, a, b, n)
    for k in range(kmax):
        n_nuevo = 2 * n - 1
        valor_nuevo = regla(f, a, b, n_nuevo)
        error = abs(valor_nuevo - valor) / denominador / abs(valor_nuevo)
        if imprimir:
            print(f"{n_nuevo:9d} {valor_nuevo:20.16f} {error:12.4e}")
        if error < tol:
            return valor_nuevo, n_nuevo
        n, valor = n_nuevo, valor_nuevo
    return None, n


###############################################
# Integración de Romberg
###############################################


def fila_richardson(fila_anterior, r_i0: float):
    """Una fila nueva de la tabla de Romberg (richardson), ec. 7.88 de [1].

    fila_anterior: la fila i - 1 de la tabla, [R_{i-1,0}, ..., R_{i-1,i-1}]
                   (lista con i elementos).
    r_i0: el primer elemento de la fila nueva, R_{i,0}: el trapecio con
          el doble de paneles que en la fila anterior.
    Regresa la fila i completa, [R_{i,0}, R_{i,1}, ..., R_{i,i}], con

        R_{i,j} = (4^j R_{i,j-1} - R_{i-1,j-1}) / (4^j - 1).
    """
    fila = [r_i0]
    for j in range(1, len(fila_anterior) + 1):
        fila.append((4**j * fila[j - 1] - fila_anterior[j - 1]) / (4**j - 1))
    return fila


def romberg(f, a: float, b: float, imax: int = 20, tol: float = 1e-8,
            imprimir: bool = False):
    """Integración de Romberg (romberg): la regla del trapecio con 1, 2,
    4, 8, ... paneles más extrapolación de Richardson repetida.

    La fila i de la tabla empieza con R_{i,0}, el trapecio con 2^i
    paneles, y los demás elementos salen de fila_richardson. El mejor
    valor de cada fila es el último, R_{i,i}; el proceso termina cuando
    el cambio relativo entre los últimos elementos de dos filas
    seguidas es menor que tol.

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración.
    imax: número máximo de filas (entero); tol: tolerancia del cambio
          relativo.
    imprimir: si es True, imprime cada fila de la tabla.
    Regresa (valor, n): la integral y el número de puntos del último
    trapecio, o (None, n) si no alcanzó la tolerancia. Como cada
    trapecio se calcula desde cero, en total se evalúa f
    2 + 3 + 5 + ... + n veces (ver el problema 7.16 de [1] para no
    desperdiciar evaluaciones).
    """
    n = 2
    fila_anterior = [trapecio(f, a, b, n)]
    if imprimir:
        print(" ".join(f"{r:.11f}" for r in fila_anterior))
    for i in range(1, imax):
        n = 2 * n - 1
        fila = fila_richardson(fila_anterior, trapecio(f, a, b, n))
        if imprimir:
            print(" ".join(f"{r:.11f}" for r in fila))
        error = abs(fila[-1] - fila_anterior[-1]) / abs(fila[-1])
        if error < tol:
            return fila[-1], n
        fila_anterior = fila
    return None, n


###############################################
# Cuadratura de Gauss-Legendre
###############################################


def gauss_legendre_parametros(n: int):
    """Nodos y pesos de Gauss-Legendre con n puntos en [-1, 1]
    (gauleg_params).

    Los nodos x_k son las n raíces del polinomio de Legendre P_n(x)
    (raices_legendre en fiscomp/polinomios.py) y los pesos son
    (ec. 7.117 de [1])

        c_k = 2 / ((1 - x_k^2) [P_n'(x_k)]^2).

    n: número de puntos (entero >= 1).
    Regresa (nodos, pesos), dos listas con n elementos; los nodos en
    orden creciente.
    """
    nodos = raices_legendre(n)
    pesos = [2 / ((1 - x**2) * legendre(n, x)[1] ** 2) for x in nodos]
    return nodos, pesos


def gauss_legendre(f, a: float, b: float, n: int) -> float:
    """Cuadratura de Gauss-Legendre con n puntos en [a, b] (gauleg),
    ec. 7.128 de [1]:

        integral de a a b de f(t) dt  ~  (b - a)/2  suma_k  c_k f(t_k),

        t_k = (b + a)/2 + (b - a)/2 x_k,

    con x_k y c_k los nodos y pesos en [-1, 1]. Es exacta para
    polinomios de grado hasta 2n - 1.

    f: función de una variable (recibe y regresa un float).
    a, b: límites de integración; n: número de puntos (entero >= 1).
    """
    nodos, pesos = gauss_legendre_parametros(n)
    centro = 0.5 * (b + a)
    mitad = 0.5 * (b - a)
    suma = 0.0
    for x, c in zip(nodos, pesos):
        suma += c * f(centro + mitad * x)
    return mitad * suma
