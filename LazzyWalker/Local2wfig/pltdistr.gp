set term  wxt size 1200,800

load "../../LazzyWalker/fig/mystyles.gp"


N=40
cl = 1
mtsI = 60
mtsW = 360

flI(HS,N,Mts)="../../IsingAndWaker/data/N".str(N)."/Pv_w1".HS."_N".str(N)."_Mts".Mts."_00000001111111.ou"
#Pv_w1C_N10_Mts60_000011111.ou

flw(HS,N,Mts) =  "../2wdata/".HS."/ProbN".str(N)."_Mts".str(Mts).".dat"
#../2wdata/H/ProbN30_Mts180.dat


set multiplot
# ====fig1============================================================
set size 0.52,1
set origin 0,0

set title "N=".str(N)."  t=".str(cl)." Mcts" 
set yrange[-0.01:0.6]
set xrange[-N/2-1+4:N/2+1-4]
set k l
set xlabel "Posiciones"
set ylabel "Prob"
unset logscale y

p  flw("S",N,mtsW) u 1:(column(cl*N+2)) w p ls 10 t "S Walkers",\
  flw("C",N,mtsW) u 1:(column(cl*N+2)) w p ls 11 t "C Walkers",\
  flw("H",N,mtsW) u 1:(column(cl*N+2)) w p ls 12 t "H Walkers"


# p flI("S",N,mtsI) u ($0-N/2):(column(cl+1)) w l ls 13 t "S Ising" ,\
#   flw("S",N,mtsW) u 1:(column(cl*N+2)) w p ls 10 t "S Walkers",\
#   flI("C",N,mtsI) u ($0-N/2):(column(cl+1)) w lp ls 14 t "C Ising" ,\
#   flw("C",N,mtsW) u 1:(column(cl*N+2)) w p ls 11 t "C Walkers",\
#   flI("H",N,mtsI) u ($0-N/2):(column(cl+1  )) w l ls 15 t "H Ising" ,\
#   flw("H",N,mtsW) u 1:(column(cl*N+2)) w p ls 12 t "H Walkers"

# p flI("S",N,mtsI) u ($0-N/2):(column(cl)) w l ls 13 t "S Ising" ,\
#   flw("S",N,mtsW) u 1:(column(cl+1)) w p ls 10 t "S Walkers",\
#   flI("C",N,mtsI) u ($0-N/2):(column(cl)) w l ls 14 t "C Ising" ,\
#   flw("C",N,mtsW) u 1:(column(cl+1)) w p ls 11 t "C Walkers",\
#   flI("H",N,mtsI) u ($0-N/2):(column(cl)) w l ls 15 t "H Ising" ,\
#   flw("H",N,mtsW) u 1:(column(cl+1)) w p ls 12 t "H Walkers"

# =====fig2=====================================================
set size  0.5,0.5
set origin 0.5,0.5

cl = 30
set title "t=".str(cl)." Mcst"
set yrange[-0.01:0.20]
set xrange[-N/2-1:N/2+1]
unset key
set ylabel "Prob"
unset logscale y
 
p flI("S",N,mtsI) u ($0-N/2):(column(cl+1)) w l ls 13 t "S Ising" ,\
  flw("S",N,mtsW) u 1:(column(cl*N+2)) w p ls 10 t "S Walkers",\
  flI("C",N,mtsI) u ($0-N/2):(column(cl+1)) w lp ls 14 t "C Ising" ,\
  flw("C",N,mtsW) u 1:(column(cl*N+2)) w p ls 11 t "C Walkers",\
  flI("H",N,mtsI) u ($0-N/2):(column(cl+1  )) w l ls 15 t "H Ising" ,\
  flw("H",N,mtsW) u 1:(column(cl*N+2)) w p ls 12 t "H Walkers"
# p flI("S",N,mtsI) u ($0-N/2):(column(cl)) w l ls 13 t "S Ising" ,\
#   flw("S",N,mtsW) u 1:(column(cl+1)) w p ls 10 t "S Walkers",\
#   flI("C",N,mtsI) u ($0-N/2):(column(cl)) w l ls 14 t "C Ising" ,\
#   flw("C",N,mtsW) u 1:(column(cl+1)) w p ls 11 t "C Walkers",\
#   flI("H",N,mtsI) u ($0-N/2):(column(cl)) w l ls 15 t "H Ising" ,\
#   flw("H",N,mtsW) u 1:(column(cl+1)) w p ls 12 t "H Walkers"

# ===fig3============================================================

set size 0.5,0.5
set origin 0.5,0.0

#set size 1,1
#set origin 0,0.0


cl = 60
   set title "t=".str(cl)." Mcst"
set yrange[-0.01:0.12]
set xrange[-N/2-1:N/2+1]
unset key
set xlabel "Posiciones"
set ylabel "Prob"


p  flw("S",N,mtsW) u 1:(column(cl*N+2)) w p ls 10 t "S Walkers",\
  flw("C",N,mtsW) u 1:(column(cl*N+2)) w p ls 11 t "C Walkers",\
  flw("H",N,mtsW) u 1:(column(cl*N+2)) w p ls 12 t "H Walkers"

unset multiplot



