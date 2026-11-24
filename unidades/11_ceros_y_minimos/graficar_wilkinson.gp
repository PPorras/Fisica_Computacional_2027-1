#!/usr/bin/env gnuplot
# Raices del polinomio de Wilkinson W(x) = (x - 1)(x - 2)...(x - 20) en
# el plano complejo, antes y despues de cambiar el coeficiente de x^19
# de -210 a -210 - 2^(-23) (figura 5.12 de [1], ver README.md).
#
# Uso (despues de correr polinomios_mal_condicionados.py, que genera el
# .dat que se lee aqui), desde esta carpeta:
#
#   gnuplot graficar_wilkinson.gp

archivo = "datos/wilkinson.dat"

set title "Raices del polinomio de Wilkinson en el plano complejo"
set xlabel "parte real"
set ylabel "parte imaginaria"
set grid
set key top left opaque
set xrange [0:22]
set yrange [-3.5:3.5]
set size ratio -1

# Las raices originales, x* = 1, 2, ..., 20, se generan aqui mismo con
# el pseudo-archivo "+" (k va de 1 a 20).
set samples 20
plot "+" using ($0 + 1):(0) with points pt 6 ps 1.5 lc rgb "blue" \
         title "originales: 1, 2, ..., 20", \
     archivo using 1:2 with points pt 7 ps 1.2 lc rgb "red" \
         title "c_{19} = -210 - 2^{-23}"

pause -1 "Presiona Enter para cerrar..."
