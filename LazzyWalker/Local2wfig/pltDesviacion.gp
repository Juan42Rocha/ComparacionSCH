set term  wxt size 1200,700

load "../../LazzyWalker/fig/mystyles.gp"

N=40
val = sqrt(N**2-1)/sqrt(12)
flI(N)="../../IsingAndWaker/data/w1/Is_SCHvar_N".str(N).".dat"

flw(N,Mts) =  "../2wdata/Des/SCH_N".str(N)."_Mts".str(Mts).".dat"

set multiplot
set origin 0,0
    set size 1,1


set title  "N = ".str(N)
set yrange[1e-32:val*1.05]
set xrange[-0.05:362]
set k l b  offset 4,1
set ylabel "Des.Est." offset 0,0
set xlabel "Mcts"  offset 0,0.3
unset logscale xy

p flw(N,360) u 0:1 every N w p ls 10 t "S Walkers",\
  flw(N,360) u 0:2 every N w p ls 11 t "C Walkers",\
  flw(N,360) u 0:3 every N w p ls 12 t "H Walkers"  ,\
  val w l lw 3 dt 7 t "uniform"


# p ,\# flI(N) u ($0):1 w l ls 13 t "S Ising" ,\
#   flw(N,360) u 0:1 every N w p ls 10 t "S Walkers",\
#   #flI(N) u ($0):2 w l ls 14 t "C Ising" ,\
#   flw(N,360) u 0:2 every N w p ls 11 t "C Walkers",\
#   #flI(N) u ($0):3 w l ls 15 t "H Ising" ,\
#   flw(N,360) u 0:3 every N w p ls 12 t "H Walkers"  ,\
#   val w l lw 3 dt 7 t "uniform"

# p flI(N) u ($0/N):1 w l ls 13 t "S Ising" ,\
#   flw(N,120) u 0:1 every N w p ls 10 t "S Walkers",\
#   flI(N) u ($0/N):2 w l ls 14 t "C Ising" ,\
#   flw(N,120) u 0:2 every N w p ls 11 t "C Walkers",\
#   flI(N) u ($0/N):3 w l ls 15 t "H Ising" ,\
#   flw(N,120) u 0:3 every N w p ls 12 t "H Walkers"  ,\
#   val w l lw 3 dt 7 t "uniform"

set origin 0.45,0.1
set size 0.54,0.5

set yrange[8e-1:val*1.5]
set xrange[1:362]
set ylabel "Des.Est." offset 1,0
set xlabel "Mcts" offset 0,1

set logscale xy

unset title
unset key


p flw(N,360) u ($0*2):1 every N*2 w p ls 10 t "S Walkers",\
  flw(N,360) u ($0*2):2 every N*2 w p ls 11 t "C Walkers",\
  flw(N,360) u ($0*2):3 every N*2 w p ls 12 t "H Walkers"  ,\
  val w l lw 3 dt 7 t "uniform"  


unset multiplot