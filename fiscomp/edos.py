"""Ecuaciones diferenciales ordinarias (EDOs): problemas de valor
inicial, escritos desde cero.

Ver unidades/13_problemas_de_valor_inicial/README.md para la teoría: el
método de Euler (hacia adelante y hacia atrás), su error y su
estabilidad, los métodos de Runge-Kutta de segundo orden (punto medio y
trapecio explícitos), el de cuarto orden (RK4), la rigidez, el paso
adaptativo y los sistemas de ecuaciones.

Convenciones:

- El problema es y'(x) = f(x, y), y(a) = y0, desde x = a hasta x = b.
  f es una función de dos argumentos, f(x, y), que regresa la derivada.
- Se usa la malla de n puntos igualmente espaciados x_j = a + j h, con
  h = (b - a) / (n - 1) y j = 0, 1, ..., n - 1, como en
  fiscomp/integrales.py.
- Los métodos de paso fijo reciben (f, a, b, n, y0) y regresan
  (xs, ys): la lista de los x_j y la de las aproximaciones y_j.
- y puede ser un float (una sola ecuación) o un VectorND de
  fiscomp/vectores.py (un sistema de ecuaciones). Las fórmulas solo
  suman vectores y los multiplican o dividen entre números, y VectorND
  sabe hacer eso con los operadores +, -, * y / (unidad 07). Así, el
  mismo código sirve para los dos casos. Si y es un VectorND, f tiene
  que regresar también un VectorND.

Entre paréntesis, en cada docstring, el nombre de la función
equivalente en [1].

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

from fiscomp.raices import secante
from fiscomp.vectores import VectorND

###############################################
# Herramientas
###############################################


def malla(a: float, b: float, n: int):
    """Los n puntos x_j = a + j h, con h = (b - a) / (n - 1)
    (ec. 8.15 de [1]). Regresa una lista de floats; el último es b
    (salvo redondeo)."""
    if n < 2:
        raise ValueError(f"la malla necesita n >= 2 puntos (n = {n})")
    h = (b - a) / (n - 1)
    return [a + j * h for j in range(n)]


def magnitud(y) -> float:
    """El tamaño de y: su valor absoluto si es un número, o la mayor de
    las componentes en valor absoluto (la norma infinito) si es un
    VectorND. Sirve para comparar dos aproximaciones con el mismo código
    en los dos casos."""
    if isinstance(y, VectorND):
        return max(abs(c) for c in y.coords)
    return abs(y)


def resolver_edo(paso, f, a: float, b: float, n: int, y0):
    """Aplica n - 1 veces un método de un paso, desde x_0 = a hasta
    x_{n-1} = b:

        y_{j+1} = paso(f, x_j, y_j, h),   j = 0, 1, ..., n - 2

    paso: función paso(f, x, y, h) que regresa la aproximación en x + h
          a partir de la de x (paso_euler, paso_rk4, ...).
    f: lado derecho de la EDO, f(x, y).
    a, b: extremos; n: número de puntos (entero >= 2); y0: y(a).
    Regresa (xs, ys), dos listas de n elementos.
    """
    xs = malla(a, b, n)
    h = (b - a) / (n - 1)
    ys = [y0]
    for j in range(n - 1):
        ys.append(paso(f, xs[j], ys[j], h))
    return xs, ys


###############################################
# Método de Euler
###############################################


def paso_euler(f, x: float, y, h: float):
    """Un paso de Euler hacia adelante (ec. 8.20 de [1]):

        y_{j+1} = y_j + h f(x_j, y_j)

    Es explícito: todo lo del lado derecho ya se conoce."""
    return y + h * f(x, y)


def euler(f, a: float, b: float, n: int, y0):
    """Método de Euler hacia adelante (euler). Error global O(h).

    f: lado derecho de la EDO, f(x, y); a, b: extremos; n: número de
    puntos; y0: y(a), un float o un VectorND.
    Regresa (xs, ys).
    """
    return resolver_edo(paso_euler, f, a, b, n, y0)


def paso_euler_implicito(f, x: float, y: float, h: float, kmax: int = 50,
                         tol: float = 1e-12) -> float:
    """Un paso de Euler hacia atrás (ec. 8.40 de [1]):

        y_{j+1} = y_j + h f(x_{j+1}, y_{j+1})

    y_{j+1} aparece en los dos lados, así que es un método implícito:
    en cada paso hay que resolver la ecuación (ec. 8.41 de [1])

        g(z) = z - y_j - h f(x_{j+1}, z) = 0

    para z = y_{j+1}. Aquí se usa el método de la secante
    (fiscomp/raices.py), empezando con z = y_j y con el paso de Euler
    hacia adelante, que ya están cerca de la raíz (si f(x_j, y_j) = 0,
    los dos son iguales y el segundo se cambia por y_j + h, porque la
    secante necesita dos puntos distintos). Solo funciona para una
    ecuación (y es un float). Si la raíz es exactamente cero, la
    secante levanta ZeroDivisionError (por su criterio de paro
    relativo).

    kmax, tol: los de secante. Si la secante no converge, levanta
    ArithmeticError.
    """
    x_nueva = x + h

    def g(z):
        return z - y - h * f(x_nueva, z)

    z0 = y
    z1 = y + h * f(x, y)
    if z1 == z0:
        z1 = z0 + h
    if g(z1) == 0.0:
        # El paso explícito ya es la raíz (por ejemplo, si f = 0).
        return z1
    z, k = secante(g, z0, z1, kmax, tol)
    if z is None:
        raise ArithmeticError(f"el paso implícito en x = {x_nueva} no convergió en {kmax} iteraciones")
    return z


def euler_implicito(f, a: float, b: float, n: int, y0: float):
    """Método de Euler hacia atrás (implícito). Error global O(h), pero
    con mucho mejor estabilidad que Euler hacia adelante. En [1] no hay
    código: es el problema 8.4.

    f: lado derecho de la EDO, f(x, y); a, b: extremos; n: número de
    puntos; y0: y(a), un float (solo una ecuación).
    Regresa (xs, ys).
    """
    return resolver_edo(paso_euler_implicito, f, a, b, n, y0)


###############################################
# Runge-Kutta de segundo orden
###############################################


def paso_punto_medio(f, x: float, y, h: float):
    """Un paso del método del punto medio explícito (ec. 8.54 de [1]):

        k0 = h f(x_j, y_j)
        y_{j+1} = y_j + h f(x_j + h/2, y_j + k0/2)

    Usa la pendiente en el punto medio, estimada con medio paso de
    Euler."""
    k0 = h * f(x, y)
    return y + h * f(x + h / 2, y + k0 / 2)


def punto_medio_explicito(f, a: float, b: float, n: int, y0):
    """Método del punto medio explícito, o de Euler modificado
    (Runge-Kutta de segundo orden). Error global O(h^2). En [1] no hay
    código: es el problema 8.3.

    Mismos argumentos y resultado que euler.
    """
    return resolver_edo(paso_punto_medio, f, a, b, n, y0)


def paso_trapecio(f, x: float, y, h: float):
    """Un paso del método del trapecio explícito (ec. 8.57 de [1]):

        k0 = h f(x_j, y_j)
        y_{j+1} = y_j + (h/2) [f(x_j, y_j) + f(x_{j+1}, y_j + k0)]

    Promedia la pendiente al principio y (una estimación de) la
    pendiente al final del paso."""
    pendiente_0 = f(x, y)
    pendiente_1 = f(x + h, y + h * pendiente_0)
    return y + h / 2 * (pendiente_0 + pendiente_1)


def trapecio_explicito(f, a: float, b: float, n: int, y0):
    """Método del trapecio explícito, o de Heun (Runge-Kutta de segundo
    orden). Error global O(h^2). En [1] no hay código: es el
    problema 8.3.

    Mismos argumentos y resultado que euler.
    """
    return resolver_edo(paso_trapecio, f, a, b, n, y0)


###############################################
# Runge-Kutta de cuarto orden
###############################################


def paso_rk4(f, x: float, y, h: float):
    """Un paso de Runge-Kutta de cuarto orden, RK4 (ec. 8.64 de [1]):

        k0 = h f(x_j, y_j)
        k1 = h f(x_j + h/2, y_j + k0/2)
        k2 = h f(x_j + h/2, y_j + k1/2)
        k3 = h f(x_j + h, y_j + k2)
        y_{j+1} = y_j + (k0 + 2 k1 + 2 k2 + k3) / 6
    """
    k0 = h * f(x, y)
    k1 = h * f(x + h / 2, y + k0 / 2)
    k2 = h * f(x + h / 2, y + k1 / 2)
    k3 = h * f(x + h, y + k2)
    return y + (k0 + 2 * k1 + 2 * k2 + k3) / 6


def rk4(f, a: float, b: float, n: int, y0):
    """Método de Runge-Kutta de cuarto orden (rk4 y rk4_gen). Error
    global O(h^4).

    Mismos argumentos y resultado que euler: y0 puede ser un float (una
    ecuación) o un VectorND (un sistema).
    """
    return resolver_edo(paso_rk4, f, a, b, n, y0)


###############################################
# Paso adaptativo
###############################################


def rk4_adaptativo_global(f, a: float, b: float, y0, n: int = 3, kmax: int = 20,
                          tol: float = 1e-8, imprimir: bool = False):
    """RK4 duplicando el número de paneles hasta que el error estimado en
    y(b) sea pequeño. En [1] no hay código: es el problema 8.12.

    Con n puntos y con n' = 2n - 1 puntos (el doble de paneles), el error
    global de RK4 en b se estima como (ec. 8.74 de [1])

        E ~ (y_{n'-1} - y_{n-1}) / 15

    y se para cuando magnitud(E) <= tol * magnitud(y_{n'-1}), es decir,
    tol es una tolerancia para el error relativo, como en
    fiscomp.integrales.adaptativa.

    n: número de puntos con el que se empieza (entero >= 2); kmax:
    número máximo de duplicaciones; imprimir: si es True, imprime n' y
    el error estimado en cada duplicación.
    Regresa (xs, ys) con la última malla, o (None, None) si no se
    alcanzó la tolerancia.
    """
    xs, ys = rk4(f, a, b, n, y0)
    for k in range(kmax):
        n = 2 * n - 1
        xs_nuevos, ys_nuevos = rk4(f, a, b, n, y0)
        error = magnitud(ys_nuevos[-1] - ys[-1]) / 15
        if imprimir:
            print(f"n = {n:7d}   error estimado = {error:.3e}")
        if error <= tol * magnitud(ys_nuevos[-1]):
            return xs_nuevos, ys_nuevos
        xs, ys = xs_nuevos, ys_nuevos
    return None, None


def rk4_adaptativo_local(f, a: float, b: float, y0, h: float = 0.1, tol: float = 1e-6,
                         alfa: float = 0.9, aumento_maximo: float = 5.0,
                         pasos_maximos: int = 100000):
    """RK4 con un tamaño de paso h distinto en cada paso. En [1] no hay
    código: es el problema 8.12.

    En cada paso, desde (x, y), se calculan dos estimaciones de y(x + h):
    y1 con un paso de RK4 de tamaño h, y y2 con dos pasos de tamaño h/2.
    Su diferencia es proporcional a h^5 (ec. 8.78 de [1]), así que el
    paso que haría que la diferencia fuera igual a tol es
    (ec. 8.81 de [1])

        h_nuevo = alfa h (tol / |y2 - y1|)^(1/5)

    con un factor de seguridad alfa < 1. Si |y2 - y1| <= tol, el paso se
    acepta (se avanza a x + h con y2) y h_nuevo se usa para el siguiente
    paso; si no, se rechaza y se repite desde x con h_nuevo, que es más
    chico. h_nuevo nunca es más de aumento_maximo veces h.

    f: lado derecho de la EDO; a, b: extremos (a < b); y0: y(a), un
    float o un VectorND; h: el primer paso que se intenta; tol:
    tolerancia absoluta para |y2 - y1| en cada paso; pasos_maximos:
    número máximo de intentos (aceptados o rechazados).
    Regresa (xs, ys, hs): los puntos, las aproximaciones y el tamaño del
    paso con el que se llegó a cada punto (hs tiene un elemento menos:
    x_0 = a no se alcanza con ningún paso). Si se agotan los intentos,
    levanta ArithmeticError.
    """
    xs, ys, hs = [a], [y0], []
    x, y = a, y0
    for intento in range(pasos_maximos):
        ultimo = x + h >= b
        if ultimo:
            h = b - x  # no hay que pasarse de b
        y1 = paso_rk4(f, x, y, h)
        y_medio = paso_rk4(f, x, y, h / 2)
        y2 = paso_rk4(f, x + h / 2, y_medio, h / 2)
        diferencia = magnitud(y2 - y1)

        if diferencia == 0.0:
            factor = aumento_maximo
        else:
            factor = min(alfa * (tol / diferencia) ** 0.2, aumento_maximo)

        if diferencia <= tol:
            # Paso aceptado.
            x = b if ultimo else x + h
            y = y2
            xs.append(x)
            ys.append(y)
            hs.append(h)
            if ultimo:
                return xs, ys, hs
        h = factor * h
    raise ArithmeticError(f"no se llegó a x = {b} en {pasos_maximos} intentos (se llegó a x = {x})")
