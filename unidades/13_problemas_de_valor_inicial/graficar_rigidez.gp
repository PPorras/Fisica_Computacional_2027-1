#!/usr/bin/env gnuplot
# RK4 y Euler hacia atras con la ecuacion de prueba y' = -20 y
# (izquierda) y con la ecuacion rigida y' = 501 e^x - 500 y, y(0) = 0
# (derecha); ver README.md, seccion "Rigidez". Con la ecuacion rigida,
# RK4 con n = 28 puntos esta justo en el borde de su region de
# estabilidad: la parte e^(-500x) casi no decae y la solucion se queda
# muy lejos de la exacta.
#
# Uso (despues de correr rigidez.py, que genera el .dat que se lee
# aqui), desde esta carpeta:
#
#   gnuplot graficar_rigidez.gp

archivo = "datos/rigidez.dat"

set multiplot layout 1, 2
set grid
set xlabel "x"
set ylabel "y"
set key top right opaque

# Bloques 0 a 4: prueba (exacta, RK4 n = 10, RK4 n = 12, atras n = 10,
# atras n = 12).
set title "y' = -20 y"
set xrange [0:1]
set yrange [0:1]
plot archivo index 0 using 1:2 with lines lw 2 lc rgb "black" title "exacta", \
     archivo index 1 using 1:2 with linespoints pt 5 lc rgb "red" title "RK4, n = 10", \
     archivo index 2 using 1:2 with linespoints pt 7 lc rgb "blue" title "RK4, n = 12", \
     archivo index 3 using 1:2 with linespoints pt 4 dt 2 lc rgb "purple" title "atras, n = 10", \
     archivo index 4 using 1:2 with linespoints pt 6 dt 2 lc rgb "dark-green" title "atras, n = 12"

# Bloques 5 a 8: rigida (exacta, RK4 n = 28, RK4 n = 30, atras n = 28).
set title "y' = 501 e^x - 500 y"
set xrange [0:0.15]
set yrange [0:1.3]
set key right center opaque
plot archivo index 5 using 1:2 with lines lw 2 lc rgb "black" title "exacta", \
     archivo index 6 using 1:2 with linespoints pt 5 lc rgb "red" title "RK4, n = 28", \
     archivo index 7 using 1:2 with linespoints pt 7 lc rgb "blue" title "RK4, n = 30", \
     archivo index 8 using 1:2 with linespoints pt 6 dt 2 lc rgb "dark-green" title "atras, n = 28"

unset multiplot
pause -1 "Presiona Enter para cerrar..."
