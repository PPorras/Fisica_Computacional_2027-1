#!/usr/bin/env gnuplot
# Monte Carlo variacional (Fig. 7.8 de [1]), cuatro bosones en un
# oscilador anisotropico en 3D con interaccion gaussiana (g = 3):
#
# - izquierda: 1000 energias locales consecutivas de la caminata de
#   Metropolis con alfa = 0.6 (midiendo en cada paso). Los valores
#   seguidos se parecen: estan correlacionados. Por eso vmc() mide solo
#   cada 100 pasos.
# - derecha: la energia variacional E_V(alfa) con su barra de error.
#   El minimo esta cerca de alfa = 0.7-0.75, no en alfa = 1 (la
#   gaussiana del oscilador sin interaccion): la repulsion "ensancha"
#   la funcion de onda.
#
# Uso (despues de correr vmc.py, que genera los .dat), desde esta
# carpeta:
#
#   gnuplot graficar_vmc.gp
#
# [1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
#     Cambridge University Press, Cambridge, UK, 2023.

set multiplot layout 1, 2 title "Monte Carlo variacional: 4 bosones, g = 3"
set grid

set title "Energias locales consecutivas (alfa = 0.6)"
set xlabel "paso de Metropolis"
set ylabel "E_L / (hbar omega_x)"
unset key
plot "datos/energias_consecutivas.dat" using 1:2 with points pt 6 ps 0.5 lc rgb "blue"

set title "Energia variacional"
set xlabel "alfa"
set ylabel "E_V / (hbar omega_x)"
set xrange [0.35:1.25]
# Columnas: alfa  E_V  barra  aceptacion
plot "datos/energia_variacional.dat" using 1:2:3 with yerrorbars pt 7 lc rgb "red"

unset multiplot

pause -1 "Presiona Enter para cerrar..."
