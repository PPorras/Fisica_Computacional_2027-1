#!/usr/bin/env gnuplot
# Caminata de Metropolis con w(x) = e^(-x) (x >= 0) y theta = 3:
#
# - izquierda: los primeros 300 pasos, empezando lejos (x0 = 30). La
#   caminata tarda unas decenas de pasos en llegar a la region donde w
#   es grande (termalizacion); esos primeros pasos se descartan.
# - derecha: histograma normalizado (area 1) de las posiciones,
#   midiendo cada 10 pasos, comparado con w(x) = e^(-x).
#
# Uso (despues de correr muchas_dimensiones.py, que genera los .dat),
# desde esta carpeta:
#
#   gnuplot graficar_metropolis.gp

set multiplot layout 1, 2 title "Metropolis con w(x) = e^{-x}"
set grid

set title "Termalizacion: los primeros pasos"
set xlabel "paso"
set ylabel "x"
unset key
plot "datos/termalizacion.dat" using 1:2 with lines lc rgb "blue"

set title "Histograma de las posiciones"
set xlabel "x"
set ylabel "densidad"
set key top right
# Columnas: centro_de_la_caja  densidad_estimada  e^(-x)
plot "datos/histograma_metropolis.dat" using 1:2 with boxes fs solid 0.4 lc rgb "blue" title "Metropolis", \
     exp(-x) with lines lw 2 lc rgb "red" title "e^{-x}"

unset multiplot

pause -1 "Presiona Enter para cerrar..."
