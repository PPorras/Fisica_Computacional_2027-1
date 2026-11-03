#!/usr/bin/env gnuplot
# Ilustracion del metodo de biseccion para la raiz derecha de la
# ecuacion de ejemplo f(x) = e^(x - sqrt(x)) - x (ver README.md):
# la curva f(x) y, debajo, los intervalos (x0, x1) de las primeras
# iteraciones, cada uno con su punto medio x^(k). Cada intervalo es la
# mitad del anterior, y todos encierran a la raiz.
#
# Uso (despues de correr biseccion.py, que genera el .dat que se lee
# aqui), desde esta carpeta:
#
#   gnuplot graficar_biseccion.gp

archivo = "datos/biseccion.dat"

# La funcion se puede evaluar directamente en gnuplot.
f(x) = exp(x - sqrt(x)) - x

# Altura a la que se dibuja el intervalo de la iteracion k.
altura(k) = -0.3 - 0.08 * k

set title "Metodo de biseccion, f(x) = e^{x - sqrt(x)} - x, intervalo inicial (1.5, 3)"
set xlabel "x"
set grid
set key top left opaque
set xrange [1.4:3.1]
set yrange [-0.8:0.6]

# Linea punteada vertical en la raiz.
raiz = 2.4909093169
set arrow from raiz, graph 0 to raiz, graph 1 nohead lc rgb "gray40" dt 2
set label "x*" at raiz, graph 0.95 offset 0.5,0
set samples 400

# Columnas: k  x0  x1  x2
plot f(x) with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle, \
     archivo using 2:(altura($1)):($3 - $2):(0) with vectors nohead lw 2 \
         lc rgb "dark-orange" title "intervalo (x_0, x_1) de cada iteracion", \
     archivo using 4:(altura($1)) with points pt 7 ps 1 lc rgb "red" \
         title "punto medio x^{(k)}", \
     archivo using 3:(altura($1)):(sprintf("k = %d", $1)) with labels \
         left offset 1,0 font ",9" notitle

pause -1 "Presiona Enter para cerrar..."
