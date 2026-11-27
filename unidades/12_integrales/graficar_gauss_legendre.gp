#!/usr/bin/env gnuplot
# Error absoluto de Gauss-Legendre y de Simpson contra el numero de
# puntos n, para la integral del potencial de la varilla,
# ln(1 + sqrt(2)) (ver README.md). El eje y es logaritmico y el eje x
# lineal: una recta en esta grafica es un error que baja
# exponencialmente con n (Gauss-Legendre); una potencia de n, como el
# n^{-4} de Simpson, se ve como una curva que se aplana.
#
# Uso (despues de correr gauss_legendre.py, que genera el .dat que se
# lee aqui), desde esta carpeta:
#
#   gnuplot graficar_gauss_legendre.gp

archivo = "datos/errores_gauss.dat"

set logscale y
set format y "10^{%L}"
set grid
set xlabel "n (numero de puntos)"
set ylabel "|E|"
set xrange [0:130]
set yrange [1e-16:1]
set key top right opaque
set title "Gauss-Legendre contra Simpson para el potencial de la varilla"

# Columnas: n  |E| Gauss  |E| Simpson  (-1 donde no aplica)
plot archivo using 1:($2 > 0 ? $2 : 1/0) with linespoints pt 7 lc rgb "red" title "Gauss-Legendre", \
     archivo using 1:($3 > 0 ? $3 : 1/0) with linespoints pt 9 ps 0.7 lc rgb "dark-green" title "Simpson"

pause -1 "Presiona Enter para cerrar..."
