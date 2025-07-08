set term  wxt size 1200,700

load "../../LazzyWalker/fig/mystyles.gp"


N=16 

#flI(HS,N,t)="../../unravel_ndm/data/MI".HS."20_".str(N)."_000000000111111111_".t.".000_10000.dat"
flI(HS,N,t)="../../unravel_ndm/data/MI".HS."00_".str(N)."_".t.".000_10k.dat"
#MIH00_10_0.000_40k
#flI(HS,N,Mts)="../../IsingAndWaker/data/N".str(N)."/".HS."_N".str(N)."_Mts".Mts."_0000011111.ou"

flw(HS,N,Mts) =  "../Local2wdata/".HS."/ProbEqN".str(N)."_Mts".str(Mts)."Is.dat"
flwad(HS,N,Mts) =  "../Local2wdata/".HS."/ProbEqN".str(N)."_Mts".str(Mts)."allPos.dat"

set multiplot
set origin 0,0
set size 1,1

set title  "N = ".str(N)
set yrange[1e-32:1.01]
set xrange[-0.05:120]
set k l 
set ylabel "Prob. Eq"
set xlabel "Mcts" 
unset logscale xy

# p  flw("S",N,360) u 1:2 every N w p ls 10 t "S Walkers",\
#   flw("C",N,360) u 1:2 every N w p ls 11 t "C Walkers",\
#   flw("H",N,360) u 1:2 every N w p ls 12 t "H Walkers"


pl flI("S",N,"0") u ($1*1):4  w l ls 13 t "S Ising" ,\
  flw("S",N,120) u ($1+2):2 every N w p ls 10 t "S Walkers",\
  flI("C",N,str(N)) u ($1*1):4 w l ls 14 t "C Ising" ,\
  flw("C",N,120) u ($1+2):2 every N w p ls 11 t "C Walkers",\
  flI("H",N,"0") u ($1):4 w l ls 15 t "H Ising" ,\
  flw("H",N,120) u ($1+2):2 every N  ls 12 t "H Walkers"

# pl  flw("S",N,360) u 1:2 every N*5 w p ls 10 t "w  S",\
#   flw("C",N,360) u 1:2 every N*5 w p ls 11 t "w C",\
#   flw("H",N,360) u 1:2 every N*5 w p ls 12 t "w H", [0:250] 0.5 w l lc "black" ,  flwad("S",N,360) u 1:2 every N w l ls 13 t "w all pos  S" ,  flwad("C",N,360) u 1:2 every N w l ls 14 t "w all pos C",   flwad("H",N,360) u 1:2 every N w l ls 15 t "w all pos H"

 set origin 0.4,0.08
 set size 0.55,0.5

 set yrange[2e-2:1.01]
 set xrange[-0.05:120]
 set ylabel "1- Prob. Eq"
 set xlabel "Mcts" offset 0,0.5

 set logscale y

 unset title
 unset key

# p  flw("S",N,360) u 1:(1-$2) every 2*N w p ls 10 t "S Walkers",\
#   flw("C",N,360) u 1:(1-$2) every 2*N w p ls 11 t "C Walkers",\
#   flw("H",N,360) u 1:(1-$2) every 2*N w p ls 12 t "H Walkers"


 p flI("S",N,"0") u 1:(1-$4) w l ls 13 t "S Ising" ,\
   flw("S",N,120) u ($1+2):(1-$2) every 2*N w p ls 10 t "S Walkers",\
   flI("C",N,str(N)) u 1:(1-$4) w l ls 14 t "C Ising" ,\
   flw("C",N,120) u ($1+2):(1-$2) every 2*N w p ls 11 t "C Walkers",\
   flI("H",N,"0") u 1:(1-$4) w l ls 15 t "H Ising" ,\
   flw("H",N,120) u ($1+2):(1-$2) every 2*N w p ls 12 t "H Walkers"

# pl  flw("S",N,360) u 1:(1-$2) every N*10 w p ls 10 t " w S  ",\
#   flw("C",N,360) u 1:(1-$2) every N*10 w p ls 11 t "w C ",\
#   flw("H",N,360) u 1:(1-$2) every N*10 w p ls 12 t "w H ", \
#   flwad("S",N,360) u 1:(1-$2) every N w l ls 13 t "w all pos  S",\
#   flwad("C",N,360) u 1:(1-$2) every N w l ls 14 t "w all pos C",\
#   flwad("H",N,360) u 1:(1-$2)  every N w l ls 15 t "w all pos H"


 unset multiplot