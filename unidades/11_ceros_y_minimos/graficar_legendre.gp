#!/usr/bin/env gnuplot
# El polinomio de Legendre P_9(x) y sus 9 raices, encontradas con
# Newton (ver README.md, seccion "Ceros de polinomios").
#
# Uso (despues de correr raices_polinomios.py, que genera los .dat que
# se leen aqui), desde esta carpeta:
#
#   gnuplot graficar_legendre.gp

set title "P_9(x) y sus raices (Newton)"
set xlabel "x"
set grid
set key bottom center opaque
set xrange [-1:1]
set yrange [-1.05:1.05]

# Las raices se amontonan cerca de los extremos x = -1 y x = 1.
plot "datos/legendre.dat" using 1:2 with lines lw 2 lc rgb "blue" title "P_9(x)", \
     0 with lines lc rgb "black" notitle, \
     "datos/legendre_raices.dat" using 1:2 with points pt 7 ps 1.2 lc rgb "red" \
         title "raices"

pause -1 "Presiona Enter para cerrar..."
