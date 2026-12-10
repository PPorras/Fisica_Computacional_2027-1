#!/usr/bin/env gnuplot
# Pares de numeros aleatorios consecutivos (r_(i-1), r_i), 1000 puntos,
# para tres generadores (Fig. 7.5 de [1] y problema 7.31):
#
# - malo:   u_i = [(2^18 + 1) u_(i-1) + 7] mod 2^32 (ec. 7.173 de [1])
# - bueno:  el mismo, con p = 1812433253
# - python: random.Random(314159) (Mersenne Twister)
#
# Si los pares muestran un patron (bandas, rectas), los numeros
# consecutivos no son independientes.
#
# Uso (despues de correr numeros_aleatorios.py, que genera los .dat),
# desde esta carpeta:
#
#   gnuplot graficar_pares.gp
#
# [1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
#     Cambridge University Press, Cambridge, UK, 2023.

set multiplot layout 1, 3 title "Pares (r_{i-1}, r_i) de tres generadores"
set size ratio -1
set xrange [0:1]
set yrange [0:1]
set xtics 0.5
set ytics 0.5
set xlabel "r_{i-1}"
set ylabel "r_i"
unset key

set title "malo: p = 2^{18} + 1"
plot "datos/pares_malo.dat" using 1:2 with points pt 7 ps 0.3 lc rgb "red"

set title "bueno: p = 1812433253"
plot "datos/pares_bueno.dat" using 1:2 with points pt 7 ps 0.3 lc rgb "blue"

set title "random de Python"
plot "datos/pares_python.dat" using 1:2 with points pt 7 ps 0.3 lc rgb "dark-green"

unset multiplot

pause -1 "Presiona Enter para cerrar..."
