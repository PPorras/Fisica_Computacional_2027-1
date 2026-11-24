"""Polinomios y sus ceros, escritos desde cero.

Ver unidades/11_ceros_y_minimos/README.md, sección "Ceros de
polinomios", para la teoría: por qué encontrar las raíces a partir de
los coeficientes puede ser un problema mal condicionado, el método de
Newton para los polinomios de Legendre y la matriz compañera.

Convenciones:

- Un polinomio de grado n se guarda como la lista de sus n + 1
  coeficientes, empezando por el término constante:

      c = [c0, c1, ..., cn]   <->   p(x) = c0 + c1 x + ... + cn x^n

  (el mismo orden que en la ec. 5.62 de [1]). Así c[k] es el
  coeficiente de x^k.
- Las funciones que evalúan polinomios aceptan x real o complejo
  (Python tiene el tipo complex: 2 + 3j). Las que buscan raíces con la
  matriz compañera solo encuentran raíces reales.

Entre paréntesis, en cada docstring, el nombre de la función
equivalente en [1], si la hay.

[1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
    Cambridge University Press, Cambridge, UK, 2023.
"""

from fiscomp.algebra_lineal import menos_lambda_identidad, metodo_qr
from fiscomp.funciones_especiales import PI, coseno
from fiscomp.matrices import Matrix
from fiscomp.raices import newton

###############################################
# Evaluar un polinomio a partir de sus coeficientes
###############################################


def horner(c, x):
    """Evalúa p(x) y p'(x) con la regla de Horner (problemas 2.11 y
    3.11 de [1]):

        p(x) = c0 + x (c1 + x (c2 + ... + x (c_{n-1} + x cn) ... ))

    Se recorren los coeficientes de derecha a izquierda; cada paso
    hace p <- p x + ck, sin calcular ninguna potencia de x. La
    derivada se acumula en el mismo recorrido: dp <- dp x + p (antes
    de actualizar p).

    c: lista de coeficientes [c0, c1, ..., cn].
    x: número real o complejo.
    Regresa (p(x), p'(x)).
    """
    p = 0.0
    dp = 0.0
    for ck in reversed(c):
        dp = dp * x + p
        p = p * x + ck
    return p, dp


def coeficientes_desde_raices(raices):
    """Coeficientes del polinomio mónico (x - r0)(x - r1)...(x - r_{n-1}).

    Multiplica por (x - r) un factor a la vez: si q(x) tiene
    coeficientes q, entonces (x - r) q(x) tiene coeficientes
    [0] + q (multiplicar por x recorre todo un lugar) menos r q.
    Si las raíces son enteros (int), los coeficientes también lo son
    y son exactos: Python no tiene límite de tamaño para los int.
    Regresa la lista [c0, c1, ..., cn], con cn = 1.
    """
    c = [1]
    for r in raices:
        c = [0] + c
        for k in range(len(c) - 1):
            c[k] = c[k] - r * c[k + 1]
    return c


###############################################
# Deflación: quitar una raíz ya encontrada
###############################################


def deflacion(c, a):
    """Divide p(x) entre (x - a) con división sintética:

        p(x) = (x - a) q(x) + residuo

    Si a es raíz de p, el residuo es cero (o casi) y q(x) tiene las
    demás raíces de p. Los coeficientes de q salen de igualar potencias
    de x, de la más alta a la más baja:

        q_{n-1} = c_n,    q_{k-1} = c_k + a q_k   (k = n-1, ..., 1)

    c: coeficientes de p, de grado n >= 1; a: real o complejo.
    Regresa la lista de los n coeficientes de q (el residuo se
    descarta).
    """
    n = len(c) - 1
    q = [0.0] * n
    q[n - 1] = c[n]
    for k in range(n - 1, 0, -1):
        q[k - 1] = c[k] + a * q[k]
    return q


def raices_por_deflacion(c, x0=0.5 + 0.5j, kmax=200, tol=1e-8):
    """Todas las raíces (reales o complejas) de un polinomio, una por
    una, con Newton y deflación:

    1. Se busca una raíz r de q(x) (al principio q = p) con Newton,
       empezando en x0. Como x0 es complejo, Newton puede llegar a
       raíces complejas.
    2. Se divide q entre (x - r) con deflacion y se repite con el
       cociente, que ya no tiene a r.
    3. Cuando q es de grado 1, q0 + q1 x, la última raíz es -q0/q1.

    No viene en [1] (se menciona en la nota 63 del capítulo 5). Cada
    raíz se encuentra en un polinomio ya dividido varias veces, así que
    arrastra los errores de las raíces anteriores; para que estos sean
    pequeños conviene encontrar primero las raíces de menor valor
    absoluto, y por eso x0 está cerca del cero.

    c: coeficientes [c0, ..., cn] con n >= 1 y cn distinto de cero.
    kmax, tol: como en fiscomp.raices.newton.
    Regresa la lista de las n raíces, en el orden en que se
    encontraron. Si Newton no converge para alguna, levanta
    ArithmeticError.
    """
    raices = []
    q = c[:]
    while len(q) > 2:
        # Se congela q en el valor por omisión del lambda: si no, el
        # lambda usaría la q de la siguiente vuelta del while.
        r, k = newton(lambda x, q=q: horner(q, x)[0],
                      lambda x, q=q: horner(q, x)[1], x0, kmax=kmax, tol=tol)
        if r is None:
            raise ArithmeticError(f"Newton no convergió en {kmax} iteraciones "
                                  f"(faltaban {len(q) - 1} raíces)")
        raices.append(r)
        q = deflacion(q, r)
    raices.append(-q[0] / q[1])
    return raices


###############################################
# Polinomios de Legendre
###############################################


def legendre(n, x):
    """P_n(x) y P_n'(x) (legendre en [1]), sin usar los coeficientes,
    con la recurrencia de Bonnet (ec. 2.86 de [1]):

        P_0 = 1,   P_1 = x,
        P_{j+1}(x) = ((2j + 1) x P_j(x) - j P_{j-1}(x)) / (j + 1)

    y la derivada a partir de los dos últimos (ec. 2.89 de [1]):

        P_n'(x) = n (P_{n-1}(x) - x P_n(x)) / (1 - x^2)

    n: grado (entero >= 0); x: número real con |x| < 1 si n >= 2 (en
    x = +-1 la fórmula de la derivada divide entre cero).
    Regresa (P_n(x), P_n'(x)).
    """
    if n == 0:
        return 1.0, 0.0
    if n == 1:
        return x, 1.0
    p_anterior, p_actual = 1.0, x  # P_{j-1}, P_j
    for j in range(1, n):
        p_siguiente = ((2 * j + 1) * x * p_actual - j * p_anterior) / (j + 1)
        p_anterior, p_actual = p_actual, p_siguiente
    derivada = n * (p_anterior - x * p_actual) / (1.0 - x**2)
    return p_actual, derivada


def raices_legendre(n, kmax=200, tol=1e-8):
    """Las n raíces de P_n(x) (legroots en [1]) con el método de
    Newton, una por una, empezando en (ec. 5.68 de [1])

        x_i^(0) = cos(pi (4i + 3) / (4n + 2)),   i = 0, 1, ..., n-1.

    Las raíces son simétricas alrededor de cero, así que solo se buscan
    las n//2 positivas; las negativas se obtienen cambiando el signo,
    y si n es impar falta la raíz x = 0.

    A diferencia de legnewton en [1], aquí se reutiliza
    fiscomp.raices.newton; el precio es que cada iteración llama dos
    veces a legendre (una para P_n y otra para P_n').

    n: grado (entero >= 1).
    Regresa la lista de las n raíces en orden creciente. Si Newton no
    converge para alguna, levanta ArithmeticError.
    """
    raices = [0.0] * n
    for i in range(n // 2):
        x0 = coseno(PI * (4 * i + 3) / (4 * n + 2))
        raiz, k = newton(lambda x: legendre(n, x)[0], lambda x: legendre(n, x)[1],
                         x0, kmax=kmax, tol=tol)
        if raiz is None:
            raise ArithmeticError(f"Newton no convergió para la raíz {i} de P_{n}")
        # x0 es la i-ésima raíz contando desde la derecha (la mayor).
        raices[i] = -raiz
        raices[n - 1 - i] = raiz
    return raices


def coeficientes_legendre(n):
    """Coeficientes [c0, ..., cn] de P_n(x), con la misma recurrencia
    de Bonnet que legendre, pero aplicada a las listas de coeficientes:
    multiplicar por x recorre la lista un lugar.

    Solo se usa para comparar con raices_legendre, que no los
    necesita; los coeficientes crecen y alternan de signo, así que
    buscar las raíces a partir de ellos está mal condicionado.
    """
    p_anterior, p_actual = [1.0], [0.0, 1.0]
    if n == 0:
        return p_anterior
    for j in range(1, n):
        x_por_p = [0.0] + p_actual  # x P_j(x)
        p_anterior_largo = p_anterior + [0.0, 0.0]  # mismo largo que x_por_p
        p_siguiente = [((2 * j + 1) * a - j * b) / (j + 1)
                       for a, b in zip(x_por_p, p_anterior_largo)]
        p_anterior, p_actual = p_actual, p_siguiente
    return p_actual


###############################################
# Todas las raíces a la vez: la matriz compañera
###############################################


def matriz_companera(c):
    """Matriz compañera de n x n (ec. 5.70 de [1]) del polinomio con
    coeficientes c = [c0, ..., cn]:

        | 0     1     0   ...    0       |
        | 0     0     1   ...    0       |
        | ...                  ...       |
        | 0     0     0   ...    1       |
        | -c0' -c1'  ...  -c_{n-2}' -c_{n-1}' |

    con ck' = ck / cn (se divide entre cn para que el polinomio sea
    mónico; las raíces no cambian). Sus eigenvalores son las raíces
    del polinomio.
    Regresa una Matrix.
    """
    n = len(c) - 1
    C = [[0.0] * n for _ in range(n)]
    for i in range(n - 1):
        C[i][i + 1] = 1.0
    for j in range(n):
        # 0.0 - ... y no -...: así un cj = 0 da 0.0 y no -0.0 al imprimir.
        C[n - 1][j] = 0.0 - c[j] / c[n]
    return Matrix(C)


def raices_companera(c, desplazamiento=0.0, kmax=1000):
    """Todas las raíces de un polinomio a la vez: los eigenvalores de
    su matriz compañera con el método QR (problema 5.19 de [1]).

    Como metodo_qr, solo sirve si las raíces son reales y, después de
    restarles el desplazamiento s, tienen valores absolutos distintos y
    ninguna es cero. Por eso se aplica a C - s I y al final se suma s
    a cada eigenvalor. (Con raíces complejas el método no converge: la
    diagonal no se estabiliza.)

    c: coeficientes [c0, ..., cn]; desplazamiento: s (float);
    kmax: como en metodo_qr.
    Regresa la lista de las n raíces en orden creciente.
    """
    C = matriz_companera(c)
    s = desplazamiento
    eigenvalores = metodo_qr(menos_lambda_identidad(C, s), kmax=kmax)
    return sorted(lam + s for lam in eigenvalores)
