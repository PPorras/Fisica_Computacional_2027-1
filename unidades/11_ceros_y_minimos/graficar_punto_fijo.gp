#!/usr/bin/env gnuplot
# Graficas de la ecuacion de ejemplo f(x) = e^(x - sqrt(x)) - x y de
# sus dos formas de punto fijo (ver README.md):
#
#   1. f(x) y f'(x).
#   2. y = x contra g(x) = e^(x - sqrt(x)), con la "telarana" de la
#      iteracion desde x^(0) = 2.3, y g'(x).
#   3. y = x contra g(x) = ln(x) + sqrt(x), con la telarana desde
#      x^(0) = 1.2, y g'(x).
#
# En las graficas de g'(x), las lineas punteadas en g' = 1 y g' = -1
# marcan la zona |g'| < 1 en la que el punto fijo converge.
#
# Uso (despues de correr punto_fijo.py, que genera los .dat que se
# leen aqui), desde esta carpeta:
#
#   gnuplot graficar_punto_fijo.gp

archivo = "datos/ecuacion_ejemplo.dat"
telarana_g1 = "datos/telarana_g1.dat"
telarana_g2 = "datos/telarana_g2.dat"

set grid
set key top left opaque
set xlabel "x"
set xrange [0:3]

###############################################
# 1. f(x) y f'(x)
###############################################

set multiplot layout 1,2 title "f(x) = e^{x - sqrt(x)} - x"

set title "f(x)"
set yrange [-0.5:1.5]
# Columnas: x  f  f'  g1  g1'  g2  g2'
plot archivo using 1:2 with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle

set title "f'(x)"
set yrange [-2:2]
plot archivo using 1:3 with lines lw 2 lc rgb "red" title "f'(x)", \
     0 with lines lc rgb "black" notitle

unset multiplot
pause -1 "Presiona Enter para ver g(x) = e^(x - sqrt(x))..."

###############################################
# 2. g(x) = e^(x - sqrt(x))
###############################################

set multiplot layout 1,2 title "Punto fijo con g(x) = e^{x - sqrt(x)}"

set title "y = x  y  y = g(x)"
set yrange [0:3]
plot archivo using 1:4 with lines lw 2 lc rgb "blue" title "g(x)", \
     x with lines lw 2 lc rgb "black" title "y = x", \
     telarana_g1 using 1:2 with linespoints lc rgb "dark-orange" pt 7 ps 0.4 \
         title "iteraciones desde 2.3"

set title "g'(x)"
set yrange [-1:3]
plot archivo using 1:5 with lines lw 2 lc rgb "red" title "g'(x)", \
     1 with lines lc rgb "black" dt 2 notitle, \
     -1 with lines lc rgb "black" dt 2 notitle

unset multiplot
pause -1 "Presiona Enter para ver g(x) = ln(x) + sqrt(x)..."

###############################################
# 3. g(x) = ln(x) + sqrt(x)
###############################################

set multiplot layout 1,2 title "Punto fijo con g(x) = ln(x) + sqrt(x)"

set title "y = x  y  y = g(x)"
set yrange [0:3]
plot archivo using 1:6 with lines lw 2 lc rgb "blue" title "g(x)", \
     x with lines lw 2 lc rgb "black" title "y = x", \
     telarana_g2 using 1:2 with linespoints lc rgb "dark-orange" pt 7 ps 0.4 \
         title "iteraciones desde 1.2"

set title "g'(x)"
set yrange [-1:3]
plot archivo using 1:7 with lines lw 2 lc rgb "red" title "g'(x)", \
     1 with lines lc rgb "black" dt 2 notitle, \
     -1 with lines lc rgb "black" dt 2 notitle

unset multiplot
pause -1 "Presiona Enter para cerrar..."
