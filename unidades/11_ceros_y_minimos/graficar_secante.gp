#!/usr/bin/env gnuplot
# Ilustracion del metodo de la secante para la ecuacion de ejemplo
# f(x) = e^(x - sqrt(x)) - x (ver README.md), desde x^(0) = 0 y
# x^(1) = 1.7: cada recta pasa por los dos ultimos puntos de la curva
# y corta el eje x en el siguiente iterado; de ahi, la linea vertical
# sube (o baja) a la curva.
#
# Uso (despues de correr secante.py, que genera el .dat que se lee
# aqui), desde esta carpeta:
#
#   gnuplot graficar_secante.gp

archivo = "datos/secante.dat"

f(x) = exp(x - sqrt(x)) - x

set title "Metodo de la secante, f(x) = e^{x - sqrt(x)} - x, desde x^{(0)} = 0 y x^{(1)} = 1.7"
set xlabel "x"
set grid
set key top right opaque
set xrange [0:2]
set yrange [-0.4:1.0]
set samples 400

# Cada bloque del .dat (separado por dos lineas en blanco) es una
# iteracion; "index" escoge el bloque, para darle un color a cada una.
plot f(x) with lines lw 2 lc rgb "blue" title "f(x)", \
     0 with lines lc rgb "black" notitle, \
     archivo index 0 using 1:2 with linespoints lw 1.5 lc rgb "dark-orange" pt 7 ps 0.6 \
         title "secante por x^{(0)}, x^{(1)}: da x^{(2)}", \
     archivo index 1 using 1:2 with linespoints lw 1.5 lc rgb "dark-green" pt 7 ps 0.6 \
         title "secante por x^{(1)}, x^{(2)}: da x^{(3)}", \
     archivo index 2 using 1:2 with linespoints lw 1.5 lc rgb "purple" pt 7 ps 0.6 \
         title "secante por x^{(2)}, x^{(3)}: da x^{(4)}"

pause -1 "Presiona Enter para cerrar..."
