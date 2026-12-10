#!/usr/bin/env gnuplot
# Funcion de autocorrelacion C(k) de f = x^2 a lo largo de una caminata
# de Metropolis con w(x) = e^(-x), midiendo en cada paso, para tres
# tamanos de paso theta (problema 7.46 de [1]). C(k) dice que tan
# parecida es la medida i a la medida i + k: cuando C(k) ~ 0, las dos
# ya son practicamente independientes.
#
# - theta = 0.3: casi todo se acepta, pero con pasos tan cortos la
#   caminata tarda mucho en "olvidar" donde estaba.
# - theta = 30: casi todo se rechaza, asi que la caminata se queda
#   quieta muchos pasos seguidos.
# - theta = 3 (aceptacion ~30%): C(k) cae mas rapido.
#
# Uso (despues de correr muchas_dimensiones.py), desde esta carpeta:
#
#   gnuplot graficar_autocorrelacion.gp
#
# [1] A. Gezerlis, Numerical Methods in Physics with Python, vol. 1.
#     Cambridge University Press, Cambridge, UK, 2023.

archivo = "datos/autocorrelacion.dat"

set grid
set xlabel "k (pasos de separacion)"
set ylabel "C(k)"
set yrange [-0.1:1.05]
set key top right
set title "Autocorrelacion de una caminata de Metropolis"

# Columnas: k  C(k) con theta = 0.3, 3 y 30
plot archivo using 1:2 with lines lw 2 lc rgb "red"        title "theta = 0.3 (86% aceptados)", \
     archivo using 1:3 with lines lw 2 lc rgb "dark-green" title "theta = 3 (32% aceptados)", \
     archivo using 1:4 with lines lw 2 lc rgb "blue"       title "theta = 30 (3% aceptados)"

pause -1 "Presiona Enter para cerrar..."
