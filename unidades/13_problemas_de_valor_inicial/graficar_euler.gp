#!/usr/bin/env gnuplot
# Euler hacia adelante y hacia atras con la ecuacion de prueba
# y' = -20 y, y(0) = 1, en [0, 1] (ver README.md, seccion "Metodo de
# Euler"). Con n = 12 puntos (h = 0.091 < 0.1) Euler hacia adelante
# oscila pero decae; con n = 10 (h = 0.111 > 0.1) oscila y crece: es
# inestable. Euler hacia atras decae siempre.
#
# Uso (despues de correr euler.py, que genera el .dat que se lee aqui),
# desde esta carpeta:
#
#   gnuplot graficar_euler.gp

archivo = "datos/euler_prueba.dat"

set title "Ecuacion de prueba y' = -20 y: Euler hacia adelante y hacia atras"
set xlabel "x"
set ylabel "y"
set grid
set key top right opaque
set xrange [0:1]
set yrange [-2.5:2.5]

# Bloques: 0 exacta, 1 adelante n = 12, 2 adelante n = 10,
# 3 atras n = 12, 4 atras n = 10.
plot archivo index 0 using 1:2 with lines lw 2 lc rgb "black" title "exacta", \
     archivo index 1 using 1:2 with linespoints pt 7 lc rgb "blue" title "adelante, n = 12", \
     archivo index 2 using 1:2 with linespoints pt 5 lc rgb "red" title "adelante, n = 10", \
     archivo index 3 using 1:2 with linespoints pt 6 dt 2 lc rgb "dark-green" title "atras, n = 12", \
     archivo index 4 using 1:2 with linespoints pt 4 dt 2 lc rgb "purple" title "atras, n = 10"

pause -1 "Presiona Enter para cerrar..."
