#!/usr/bin/env gnuplot
# Graficas del metodo de Newton (ver README.md):
#
#   1. La ecuacion de ejemplo f(x) = e^(x - sqrt(x)) - x, con las
#      tangentes de Newton desde x^(0) = 0.1.
#   2. Dos casos en los que Newton tiene problemas: x^3 - x^2 - 1 desde
#      x^(0) = -0.5 (un paso enorme cerca del maximo local) y
#      sign(x) sqrt(|x|) desde x^(0) = 1 (un ciclo infinito).
#   3. El polinomio (x - 2)^2 (x^2 - 5x + 1), con una raiz doble en
#      x = 2, y las primeras iteraciones de Newton desde x^(0) = 1.5.
#
# En cada trayectoria, el segmento vertical va de (x^(k), 0) a
# (x^(k), f(x^(k))) y el diagonal es la tangente en ese punto, que
# corta el eje x en x^(k+1).
#
# Uso (despues de correr newton.py, que genera los .dat que se leen
# aqui), desde esta carpeta:
#
#   gnuplot graficar_newton.gp

set grid
set key top left opaque
set xlabel "x"
set samples 500

###############################################
# 1. La ecuacion de ejemplo
###############################################

f(x) = exp(x - sqrt(x)) - x

set title "Metodo de Newton, f(x) = e^{x - sqrt(x)} - x, desde x^{(0)} = 0.1"
set xrange [0:3]
set yrange [-0.4:1.0]
plot f(x) with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle, \
     "datos/newton_ejemplo.dat" using 1:2 with linespoints lw 1.5 \
         lc rgb "dark-orange" pt 7 ps 0.6 title "tangentes de Newton"

pause -1 "Presiona Enter para ver los casos con problemas..."

###############################################
# 2. Casos en los que Newton tiene problemas
###############################################

cubica(x) = x**3 - x**2 - 1
raiz_con_signo(x) = x >= 0 ? sqrt(x) : -sqrt(-x)

set multiplot layout 1,2 title "Casos en los que Newton tiene problemas"

set title "x^3 - x^2 - 1, desde x^{(0)} = -0.5"
set key bottom right opaque
set xrange [-3.5:2]
set yrange [-45:5]
plot cubica(x) with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle, \
     "datos/newton_cubica.dat" using 1:2 with linespoints lw 1.5 \
         lc rgb "dark-orange" pt 7 ps 0.6 title "tangentes de Newton"

set title "sign(x) sqrt(|x|), desde x^{(0)} = 1"
set key top left opaque
set xrange [-2:2]
set yrange [-1.5:1.5]
plot raiz_con_signo(x) with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle, \
     "datos/newton_ciclo.dat" using 1:2 with linespoints lw 1.5 \
         lc rgb "dark-orange" pt 7 ps 0.6 title "tangentes de Newton"

unset multiplot
pause -1 "Presiona Enter para ver la raiz doble..."

###############################################
# 3. Raiz doble
###############################################

polinomio(x) = x**4 - 9*x**3 + 25*x**2 - 24*x + 4

set title "Raiz doble: (x - 2)^2 (x^2 - 5x + 1), Newton desde x^{(0)} = 1.5"
set xrange [0:5.2]
set yrange [-12:6]
plot polinomio(x) with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle, \
     "datos/newton_doble.dat" using 1:2 with linespoints lw 1.5 \
         lc rgb "dark-orange" pt 7 ps 0.6 title "tangentes de Newton"

pause -1 "Presiona Enter para cerrar..."
