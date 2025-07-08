set term  wxt size 1200,700

load "../../LazzyWalker/fig/mystyles.gp"


N=10

#flI(HS,N,t)="../../unravel_ndm/data/MI".HS."20_".str(N)."_000000000111111111_".t.".000_10000.dat"
flI(HS,N,Mts)="../../IsingAndWaker/data/N".str(N)."/".HS."_N".str(N)."_Mts".Mts."_0000011111.ou"

flw(HS,N,Mts) =  "../Local2wdata/".HS."/ProbEqN".str(N)."_Mts".str(Mts).".dat"

set multiplot
set origin 0,0
set size 1,1

set title  "N = ".str(N)
set yrange[1e-32:1.01]
set xrange[-0.05:60]
set k l 
set ylabel "Prob. Eq"
set xlabel "Mcts" 
unset logscale xy

# p  flw("S",N,360) u 1:2 every N w p ls 10 t "S Walkers",\
#   flw("C",N,360) u 1:2 every N w p ls 11 t "C Walkers",\
#   flw("H",N,360) u 1:2 every N w p ls 12 t "H Walkers"


p flI("S",N,60) u ($0/N):3 w l ls 13 t "S Ising" ,\
  flw("S",N,120) u 1:2 every N w p ls 10 t "S Walkers",\
  flI("C",N,60) u ($0/N):3 w l ls 14 t "C Ising" ,\
  flw("C",N,120) u 1:2 every N w p ls 11 t "C Walkers",\
  flI("H",N,60) u ($0/N):3 w l ls 15 t "H Ising" ,\
  flw("H",N,120) u 1:2 every N w p ls 12 t "H Walkers"

set origin 0.4,0.1
set size 0.55,0.5

set yrange[5e-4:1.01]
set xrange[-0.05:60]
set ylabel "1- Prob. Eq"
set xlabel "Mcts" offset 0,0.5

set logscale y

unset title
unset key

# p  flw("S",N,360) u 1:(1-$2) every 2*N w p ls 10 t "S Walkers",\
#   flw("C",N,360) u 1:(1-$2) every 2*N w p ls 11 t "C Walkers",\
#   flw("H",N,360) u 1:(1-$2) every 2*N w p ls 12 t "H Walkers"

p flI("S",N,60) u ($0/N):(1-$3) w l ls 13 t "S Ising" ,\
  flw("S",N,120) u 1:(1-$2) every 2*N w p ls 10 t "S Walkers",\
  flI("C",N,60) u ($0/N):(1-$3) w l ls 14 t "C Ising" ,\
  flw("C",N,120) u 1:(1-$2) every 2*N w p ls 11 t "C Walkers",\
  flI("H",N,60) u ($0/N):(1-$3) w l ls 15 t "H Ising" ,\
  flw("H",N,120) u 1:(1-$2) every 2*N w p ls 12 t "H Walkers"



unset multiplot