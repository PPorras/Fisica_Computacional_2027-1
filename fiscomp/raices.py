"""Ceros de funciones de una variable, escritos desde cero.

Ver unidades/11_ceros_y_minimos/README.md para la teoría: número de
condición, orden de convergencia, criterios de paro, el método de
punto fijo, el de bisección, el de Newton, el de la secante y el de
Ridders.

Convenciones:

- Las funciones reciben la función de la que se busca la raíz (o el
  punto fijo) como argumento, para poder usarlas con cualquier
  problema.
- Los métodos iterativos regresan (x, k): la raíz y el número de
  iteraciones que tomó, o (None, kmax) si no convergieron en kmax
  iteraciones, como jacobi en fiscomp/algebra_lineal.py.

Entre paréntesis, en cada docstring, el nombre de la función
equivalente en [1].

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

from fiscomp.funciones_especiales import raiz_cuadrada


def cambio_relativo(x_viejo, x_nuevo):
    """Criterio de paro para una variable (ec. 5.18 de [1]):

        |x_nuevo - x_viejo| / |x_nuevo|

    Es la versión de un solo número de cambio_relativo en
    fiscomp/algebra_lineal.py. Si x_nuevo vale cero exactamente,
    levanta ZeroDivisionError.
    """
    return abs((x_nuevo - x_viejo) / x_nuevo)


def punto_fijo(g, x0, kmax=200, tol=1e-8, imprimir=False):
    """Resuelve x = g(x) con la iteración de punto fijo (fixedpoint):

        x^(k) = g(x^(k-1)),   k = 1, 2, ...

    g: función de una variable (recibe y regresa un float).
    x0: aproximación inicial x^(0).
    kmax: número máximo de iteraciones (entero); tol: tolerancia para
          cambio_relativo.
    imprimir: si es True, imprime en cada iteración k, x^(k) y
              x^(k) - x^(k-1).
    Regresa (x, k): el punto fijo y el número de iteraciones que tomó,
    o (None, kmax) si no convergió.

    Converge si |g'| < 1 cerca del punto fijo; si |g'| > 1 se aleja de
    él, y puede terminar en un OverflowError o en un ValueError (por
    ejemplo, si g calcula el logaritmo de un número negativo).
    """
    x_viejo = x0
    for k in range(1, kmax):
        x_nuevo = g(x_viejo)
        if imprimir:
            print(f"{k:3d} {x_nuevo:20.16f} {x_nuevo - x_viejo:23.16e}")
        if cambio_relativo(x_viejo, x_nuevo) < tol:
            break
        x_viejo = x_nuevo
    else:
        # Solo llega aquí si el for terminó sin break: no convergió.
        return None, kmax
    return x_nuevo, k


def biseccion(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    """Encuentra una raíz de f en el intervalo (x0, x1) con el método de
    bisección (bisection).

    f: función de una variable (recibe y regresa un float), continua
       en el intervalo.
    x0, x1: extremos de un intervalo que encierra a la raíz: f(x0) y
            f(x1) deben tener signos opuestos.
    kmax: número máximo de iteraciones (entero); tol: tolerancia para
          cambio_relativo entre dos puntos medios sucesivos.
    imprimir: si es True, imprime en cada iteración k, el punto medio
              x^(k), |x^(k) - x^(k-1)| y |f(x^(k))| (esto último cuesta
              una evaluación extra de f, solo para mostrarla).
    Regresa (x, k): la raíz y el número de iteraciones que tomó, o
    (None, kmax) si no convergió. Si f(x0) y f(x1) tienen el mismo
    signo, levanta ValueError.

    Si f tiene un polo en el intervalo (como tan(x) en pi/2), f también
    cambia de signo ahí, y el método converge al polo: hay que revisar
    |f| en el resultado.
    """
    f0 = f(x0)
    f1 = f(x1)
    if f0 * f1 > 0:
        raise ValueError(f"f({x0}) y f({x1}) tienen el mismo signo: "
                         "el intervalo no encierra una raíz")
    # Casos extremos: uno de los extremos ya es la raíz.
    if f0 == 0:
        return x0, 0
    if f1 == 0:
        return x1, 0

    x2 = (x0 + x1) / 2  # x^(0), el primer punto medio
    for k in range(1, kmax):
        f2 = f(x2)
        if f2 == 0:
            # Caímos exactamente en la raíz. Sin este caso, el else de
            # abajo movería x0 al punto medio con f0 = 0, y desde ahí
            # f0 * f2 nunca sería negativo: el método se iría hacia x1.
            return x2, k
        if f0 * f2 < 0:
            x1 = x2  # la raíz está en (x0, x2)
        else:
            x0, f0 = x2, f2  # la raíz está en (x2, x1)
        x2_nuevo = (x0 + x1) / 2
        if imprimir:
            print(f"{k:3d} {x2_nuevo:20.16f} {abs(x2_nuevo - x2):12.4e} "
                  f"{abs(f(x2_nuevo)):12.4e}")
        if cambio_relativo(x2, x2_nuevo) < tol:
            break
        x2 = x2_nuevo
    else:
        # Solo llega aquí si el for terminó sin break: no convergió.
        return None, kmax
    return x2_nuevo, k


def newton(f, f_prima, x0, kmax=200, tol=1e-8, multiplicidad=1, imprimir=False):
    """Resuelve f(x) = 0 con el método de Newton (o Newton-Raphson):

        x^(k) = x^(k-1) - multiplicidad * f(x^(k-1)) / f'(x^(k-1))

    f, f_prima: la función y su primera derivada (cada una recibe y
                regresa un float).
    x0: aproximación inicial x^(0).
    kmax: número máximo de iteraciones (entero); tol: tolerancia para
          cambio_relativo.
    multiplicidad: multiplicidad de la raíz, si se conoce (entero). Con
                   el valor por omisión, 1, es el método de Newton
                   normal; con 2, la versión para raíces dobles (ec.
                   5.47 de [1]), que vuelve a converger cuadráticamente.
    imprimir: si es True, imprime en cada iteración k, x^(k),
              x^(k) - x^(k-1) y |f(x^(k))| (esto último cuesta una
              evaluación extra de f, solo para mostrarla).
    Regresa (x, k): la raíz y el número de iteraciones que tomó, o
    (None, kmax) si no convergió.

    Si f'(x^(k-1)) vale cero exactamente, levanta ZeroDivisionError;
    si es solo pequeña, el paso es enorme y puede alejarse de la raíz.
    """
    x_viejo = x0
    for k in range(1, kmax):
        x_nuevo = x_viejo - multiplicidad * f(x_viejo) / f_prima(x_viejo)
        if imprimir:
            print(f"{k:3d} {x_nuevo:20.16f} {x_nuevo - x_viejo:12.4e} "
                  f"{abs(f(x_nuevo)):12.4e}")
        if cambio_relativo(x_viejo, x_nuevo) < tol:
            break
        x_viejo = x_nuevo
    else:
        # Solo llega aquí si el for terminó sin break: no convergió.
        return None, kmax
    return x_nuevo, k


def secante(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    """Resuelve f(x) = 0 con el método de la secante (secant):

        x^(k) = x^(k-1) - f(x^(k-1)) (x^(k-1) - x^(k-2)) / (f(x^(k-1)) - f(x^(k-2)))

    Es Newton con la derivada aproximada por la pendiente de la recta
    que pasa por los dos últimos puntos: no necesita f'.

    f: función de una variable (recibe y regresa un float).
    x0, x1: las dos aproximaciones iniciales x^(0) y x^(1). A diferencia
            de bisección, NO tienen que encerrar a la raíz.
    kmax: número máximo de iteraciones (entero); tol: tolerancia para
          cambio_relativo.
    imprimir: si es True, imprime en cada iteración el índice j del
              nuevo iterado (j = 2, 3, ...: x^(0) y x^(1) son los
              iniciales), x^(j), |x^(j) - x^(j-1)| y |f(x^(j))| (esto
              último cuesta una evaluación extra de f, solo para
              mostrarla).
    Regresa (x, k): la raíz y el número de iteraciones que tomó (el
    último iterado es x^(k+1)), o (None, kmax) si no convergió.

    Si f(x^(k-1)) = f(x^(k-2)) (la secante es horizontal y nunca cruza
    el eje x), levanta ZeroDivisionError.
    """
    f0 = f(x0)
    for k in range(1, kmax):
        f1 = f(x1)
        cociente = (x1 - x0) / (f1 - f0)
        x2 = x1 - f1 * cociente
        if imprimir:
            print(f"{k + 1:3d} {x2:20.16f} {abs(x2 - x1):12.4e} {abs(f(x2)):12.4e}")
        if cambio_relativo(x1, x2) < tol:
            break
        # Recorremos los puntos: el más viejo se descarta. f1 se
        # reutiliza como f0, para evaluar f una sola vez por iteración.
        x0, x1 = x1, x2
        f0 = f1
    else:
        # Solo llega aquí si el for terminó sin break: no convergió.
        return None, kmax
    return x2, k


def ridders(f, x0, x1, kmax=200, tol=1e-8, imprimir=False):
    """Encuentra una raíz de f en el intervalo (x0, x1) con el método de
    Ridders.

    En cada iteración se evalúa f en el punto medio x2 y se escoge Q de
    modo que R(x) = f(x) e^(Qx) sea una recta en x0, x2, x1. El corte de
    esa recta con el eje x es la nueva estimación de la raíz (ec. 5.59
    de [1]):

        x3 = x2 + sign(f0) f2 d / sqrt(f2^2 - f0 f1),   d = x2 - x0,

    que siempre queda dentro del intervalo. Después se forma un
    intervalo nuevo, más chico, con x3 y el punto (x0, x1 o x2) en el
    que f tiene el signo opuesto.

    f: función de una variable (recibe y regresa un float), continua
       en el intervalo.
    x0, x1: extremos de un intervalo que encierra a la raíz: f(x0) y
            f(x1) deben tener signos opuestos.
    kmax: número máximo de iteraciones (entero); tol: tolerancia para
          cambio_relativo entre dos estimaciones x3 sucesivas.
    imprimir: si es True, imprime en cada iteración k, x3,
              |x3 - x3_anterior| y |f(x3)|.
    Regresa (x, k): la raíz y el número de iteraciones que tomó, o
    (None, kmax) si no convergió. Cada iteración evalúa f dos veces (en
    x2 y en x3). Si f(x0) y f(x1) tienen el mismo signo, levanta
    ValueError.
    """
    f0 = f(x0)
    f1 = f(x1)
    if f0 * f1 > 0:
        raise ValueError(f"f({x0}) y f({x1}) tienen el mismo signo: "
                         "el intervalo no encierra una raíz")
    if f0 == 0:
        return x0, 0
    if f1 == 0:
        return x1, 0

    x3_anterior = None
    for k in range(1, kmax):
        x2 = (x0 + x1) / 2
        f2 = f(x2)
        if f2 == 0:
            return x2, k
        signo = 1.0 if f0 > 0 else -1.0
        x3 = x2 + signo * f2 * (x2 - x0) / raiz_cuadrada(f2**2 - f0 * f1)
        f3 = f(x3)
        if f3 == 0:
            return x3, k
        if imprimir:
            diferencia = abs(x3 - x3_anterior) if x3_anterior is not None else abs(x3 - x2)
            print(f"{k:3d} {x3:20.16f} {diferencia:12.4e} {abs(f3):12.4e}")
        if x3_anterior is not None and cambio_relativo(x3_anterior, x3) < tol:
            break
        # El intervalo nuevo: x3 y el punto con f de signo opuesto. Si
        # es x2, el intervalo (x2, x3) es el más chico de los posibles.
        if f2 * f3 < 0:
            x0, f0, x1, f1 = x2, f2, x3, f3
        elif f0 * f3 < 0:
            x1, f1 = x3, f3
        else:
            x0, f0 = x3, f3
        x3_anterior = x3
    else:
        # Solo llega aquí si el for terminó sin break: no convergió.
        return None, kmax
    return x3, k
