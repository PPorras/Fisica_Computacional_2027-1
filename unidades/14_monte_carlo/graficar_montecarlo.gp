#!/usr/bin/env gnuplot
# Barra de error (desviacion estandar de la media muestral) contra el
# numero de muestras n, en escala log-log, para dos integrales en una
# dimension (Fig. 7.7 de [1], panel derecho, y problema 7.36):
#
# - el potencial de la varilla, 1/sqrt(x^2 + 1) de 0 a 1, con muestreo
#   uniforme y con muestreo por importancia (peso lineal);
# - e^(-x) sen x de 1 a 3, con muestreo uniforme y con muestras
#   exponenciales (transformada inversa).
#
# Las cuatro son rectas de pendiente -1/2: la barra baja como n^(-1/2).
# El muestreo por importancia baja la recta, no cambia su pendiente.
#
# Uso (despues de correr montecarlo_una_dimension.py, que genera el
# .dat), desde esta carpeta:
#
#   gnuplot graficar_montecarlo.gp
#
# [1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
#     Cambridge University Press, Cambridge, UK, 2023.

archivo = "datos/montecarlo_1d.dat"

set logscale xy
set format x "10^{%L}"
set format y "10^{%L}"
set grid
set xlabel "n (numero de muestras)"
set ylabel "barra de error"
set key bottom left opaque
set title "Monte Carlo en una dimension: la barra de error baja como n^{-1/2}"

# Columnas: n  varilla_uniforme  varilla_importancia  seno_uniforme  seno_exponencial
plot archivo using 1:2 with linespoints pt 7 lc rgb "red"         title "varilla, uniforme", \
     archivo using 1:3 with linespoints pt 5 lc rgb "dark-red"    title "varilla, importancia", \
     archivo using 1:4 with linespoints pt 9 lc rgb "blue"        title "e^{-x} sen x, uniforme", \
     archivo using 1:5 with linespoints pt 11 lc rgb "dark-green" title "e^{-x} sen x, exponencial", \
     0.3 / sqrt(x) with lines dt 2 lc rgb "black" title "pendiente -1/2"

pause -1 "Presiona Enter para cerrar..."
