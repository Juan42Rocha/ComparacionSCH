set term wxt persist


load "../../LazzyWalker/fig/mystyles.gp"


N = 18

f = "../data/w1/Is_SCHvar_N".str(N).".dat"
set title "N = ".str(N)

set multiplot

set ylabel "Desviacion estandar"
set xlabel "Mts"

set size 1,1
set origin 0,0

unset logscale xy

set xrange[0:60]
set yrange[0:5.1]

set key l
 p f u ($0/1):1  w l ls 13 t "S Ising" , \
 "" u  ($0/1):2  w l ls 14 t "C Ising",\
 "" u ($0/1):3  w l ls 15  t "H Ising"

set size 0.6,0.6
set origin 0.4,0.1

set logscale xy
unset title 
unset key

set xrange[1:60]
set yrange[0.8:5.1]


 p f u ($0/1):1  w l ls 13 t "S Ising" , \
 "" u  ($0/1):2  w l ls 14 t "C Ising",\
 "" u ($0/1):3  w l ls 15  t "H Ising"


unset multiplot