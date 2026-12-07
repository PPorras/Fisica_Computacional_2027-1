#!/usr/bin/env gnuplot
# Error en x = 0.49 de Euler, los dos Runge-Kutta de segundo orden y RK4
# con la ecuacion de Riccati, contra el numero de puntos n (ver
# README.md, seccion "Resultados"). En escala log-log cada metodo
# termina en una recta de pendiente -p, con p su orden (1, 2, 2 y 4);
# RK4 llega al error de redondeo hacia n ~ 10^4. Las lineas punteadas
# son rectas de referencia de pendiente -1, -2 y -4.
#
# Uso (despues de correr runge_kutta.py, que genera el .dat que se lee
# aqui), desde esta carpeta:
#
#   gnuplot graficar_convergencia.gp

archivo = "datos/convergencia_riccati.dat"

set logscale xy
set format x "10^{%L}"
set format y "10^{%L}"
set grid
set xlabel "n (numero de puntos)"
set ylabel "|E|"
set xrange [10:3e4]
set yrange [1e-15:1e2]
set key bottom left opaque
set title "Convergencia con la ecuacion de Riccati"

# Columnas: n  h  |E| Euler  |E| punto medio  |E| trapecio  |E| RK4
plot archivo using 1:3 with linespoints pt 5 lc rgb "red" title "Euler", \
     archivo using 1:4 with linespoints pt 9 lc rgb "dark-orange" title "punto medio", \
     archivo using 1:5 with linespoints pt 11 lc rgb "purple" title "trapecio", \
     archivo using 1:6 with linespoints pt 7 lc rgb "blue" title "RK4", \
     30/x with lines dt 2 lc rgb "red" title "pendiente -1", \
     3e3/x**2 with lines dt 2 lc rgb "dark-orange" title "pendiente -2", \
     1e3/x**4 with lines dt 2 lc rgb "blue" title "pendiente -4"

pause -1 "Presiona Enter para cerrar..."
