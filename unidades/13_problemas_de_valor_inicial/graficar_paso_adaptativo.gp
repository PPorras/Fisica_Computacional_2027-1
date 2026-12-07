#!/usr/bin/env gnuplot
# RK4 con paso adaptativo para la ecuacion de Riccati (ver README.md,
# seccion "Paso adaptativo"). Izquierda: los puntos del ajuste global
# (igualmente espaciados) y los del ajuste local (recorridos 3 unidades
# hacia arriba para que no se encimen). Derecha: el tamano de paso h con
# el que el ajuste local llego a cada punto.
#
# Uso (despues de correr paso_adaptativo.py, que genera el .dat que se
# lee aqui), desde esta carpeta:
#
#   gnuplot graficar_paso_adaptativo.gp

archivo = "datos/paso_adaptativo.dat"

set multiplot layout 1, 2
set grid
set xlabel "x"
set xrange [0.05:0.49]

# Bloques: 0 exacta, 1 ajuste global, 2 ajuste local (x, y, h).
set title "Ajuste global y local (este, recorrido +3)"
set ylabel "y"
set key top right opaque
plot archivo index 0 using 1:2 with lines lw 1.5 lc rgb "black" title "exacta", \
     archivo index 0 using 1:($2 + 3) with lines lw 1.5 dt 2 lc rgb "black" notitle, \
     archivo index 1 using 1:2 with points pt 12 ps 1.2 lc rgb "red" title "global", \
     archivo index 2 using 1:($2 + 3) with points pt 6 ps 1.2 lc rgb "blue" title "local"

set title "Tamano del paso en el ajuste local"
set ylabel "h"
set yrange [0:*]
unset key
plot archivo index 2 using 1:3 with linespoints pt 6 lc rgb "blue"

unset multiplot
pause -1 "Presiona Enter para cerrar..."
