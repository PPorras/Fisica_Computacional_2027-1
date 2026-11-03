#!/usr/bin/env gnuplot
# Ilustracion del primer paso del metodo de Ridders para la ecuacion de
# ejemplo f(x) = e^(x - sqrt(x)) - x en el intervalo (0, 1.5) (ver
# README.md): la funcion f(x), la funcion R(x) = f(x) e^(Qx) con la Q
# que la vuelve "recta" en x0, x2 y x1, y la recta que pasa por esos
# tres puntos. Su corte con el eje x es la estimacion x3. A la
# derecha, un acercamiento cerca de la raiz x* = 1: el corte de la
# recta (x3) no es el de f (ni el de R, que tiene la misma raiz que f).
#
# Uso (despues de correr ridders.py, que genera los .dat que se leen
# aqui), desde esta carpeta:
#
#   gnuplot graficar_ridders.gp

archivo = "datos/ridders.dat"
puntos = "datos/ridders_puntos.dat"

set grid
set xlabel "x"
set key top right opaque

set multiplot layout 1,2 title "Primer paso del metodo de Ridders en (0, 1.5)"

set title "f(x), R(x) = f(x) e^{Qx} y la recta"
set xrange [0:1.5]
set yrange [-0.7:1.1]
# Columnas de ridders.dat: x  f  R  recta
# Columnas de ridders_puntos.dat: x  f  R (x0, x2, x1 y x3)
plot archivo using 1:2 with lines lw 2 lc rgb "blue" title "f(x)", \
     archivo using 1:3 with lines lw 2 lc rgb "red" title "R(x)", \
     archivo using 1:4 with lines lw 1.5 dt 2 lc rgb "black" title "recta por x_0, x_2, x_1", \
     0 with lines lc rgb "black" notitle, \
     puntos every ::0::2 using 1:3 with points pt 7 ps 1 lc rgb "red" notitle, \
     puntos every ::3::3 using 1:(0) with points pt 9 ps 1.5 lc rgb "dark-green" title "x_3"

set title "Acercamiento cerca de la raiz"
set xrange [0.95:1.02]
set yrange [-0.04:0.04]
plot archivo using 1:2 with lines lw 2 lc rgb "blue" title "f(x)", \
     archivo using 1:3 with lines lw 2 lc rgb "red" title "R(x)", \
     archivo using 1:4 with lines lw 1.5 dt 2 lc rgb "black" title "recta", \
     0 with lines lc rgb "black" notitle, \
     puntos every ::3::3 using 1:(0) with points pt 9 ps 1.5 lc rgb "dark-green" title "x_3"

unset multiplot
pause -1 "Presiona Enter para cerrar..."
