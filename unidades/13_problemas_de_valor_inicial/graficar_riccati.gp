#!/usr/bin/env gnuplot
# La ecuacion de Riccati y' = -30/(1 - x^2) + 2x/(1 - x^2) y - y^2,
# y(0.05) = 19.53, resuelta con n = 12 puntos con Euler, los dos
# Runge-Kutta de segundo orden y RK4 (ver README.md, seccion
# "Implementacion: una ecuacion de Riccati"). La solucion exacta es
# P5'(x)/P5(x).
#
# Uso (despues de correr runge_kutta.py, que genera el .dat que se lee
# aqui), desde esta carpeta:
#
#   gnuplot graficar_riccati.gp

archivo = "datos/riccati.dat"

set title "Ecuacion de Riccati con n = 12 puntos"
set xlabel "x"
set ylabel "y"
set grid
set key top right opaque
set xrange [0.05:0.49]

# Bloques: 0 exacta, 1 Euler, 2 punto medio, 3 trapecio, 4 RK4.
plot archivo index 0 using 1:2 with lines lw 2 lc rgb "black" title "exacta", \
     archivo index 1 using 1:2 with linespoints pt 5 lc rgb "red" title "Euler", \
     archivo index 2 using 1:2 with linespoints pt 9 lc rgb "dark-orange" title "punto medio", \
     archivo index 3 using 1:2 with linespoints pt 11 lc rgb "purple" title "trapecio", \
     archivo index 4 using 1:2 with points pt 7 ps 1.3 lc rgb "blue" title "RK4"

pause -1 "Presiona Enter para cerrar..."
