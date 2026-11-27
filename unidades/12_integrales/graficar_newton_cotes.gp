#!/usr/bin/env gnuplot
# Error absoluto de las reglas del rectangulo, del trapecio y de Simpson
# contra el numero de puntos n, para la integral del potencial de la
# varilla, ln(1 + sqrt(2)) (ver README.md). En escala log-log cada regla
# es una recta de pendiente -p, con p el orden del error (1, 2 y 4),
# hasta que el error de redondeo domina. Las lineas punteadas son
# rectas de referencia de pendiente -1, -2 y -4.
#
# Uso (despues de correr newton_cotes.py, que genera el .dat que se lee
# aqui), desde esta carpeta:
#
#   gnuplot graficar_newton_cotes.gp

archivo = "datos/errores_newton_cotes.dat"

set logscale xy
set format x "10^{%L}"
set format y "10^{%L}"
set grid
set xlabel "n (numero de puntos)"
set ylabel "|E|"
set xrange [2:2e6]
set yrange [1e-17:1]
set key bottom left opaque
set title "Reglas de Newton-Cotes para el potencial de la varilla"

# Columnas: n  h  |E| rectangulo  |E| trapecio  |E| simpson
plot archivo using 1:3 with linespoints pt 7 lc rgb "blue" title "rectangulo", \
     archivo using 1:4 with linespoints pt 5 lc rgb "red" title "trapecio", \
     archivo using 1:5 with linespoints pt 9 lc rgb "dark-green" title "Simpson", \
     0.15/x with lines dt 2 lc rgb "blue" title "pendiente -1", \
     0.03/x**2 with lines dt 2 lc rgb "red" title "pendiente -2", \
     0.0015/x**4 with lines dt 2 lc rgb "dark-green" title "pendiente -4"

pause -1 "Presiona Enter para cerrar..."
