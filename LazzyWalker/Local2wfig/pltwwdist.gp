set term wxt size 1800,600


str(N,fm) = gprintf("%".fm,N)
file(H,N,mts) = "../Local2wdata/".H."/ProbWWN".gprintf("%G",N)."_Mts".gprintf("%g",mts).".dat"
fx(x,N) = x - N/2
fy(y,N) = y>N/2 ? y-N : y
fp(p) =  p == 0 ? 1/0: p
fcol(p) =  p == 0 ? 0  : 1/0

N = 18
mts = 120
fS = file("S",N,mts)
fC = file("C",N,mts)
fH = file("H",N,mts)


k = 18*0.
#do for [k=1:18:1] {


stats fC using k+3 nooutput
max = STATS_max
set title gprintf("g",k/18)

set xr[-N/2-1:N/2+1]
set yr[-N/2-1:N/2+1]
set log cb

set multiplot layout 1,3


set cbrange[1e-5:max]
#set cbrange[-4:-11]
#set palette rgb 0,0,-10
unset key
set title " "
set xlabel "Pos w_1"
set ylabel "pos w_2"

set palette defined (0 'white', 1 'blue')
pl fS u (fx($1,N)):(fy($2,N)):(fp(column(k+3))) w p pt 5 ps 3 lc palette

set title "N = ".str(N,"g")."  t = ".str(k/N,".3f")." Mcts" 
set palette rgb 10,10,10
pl fC u (fx($1,N)):(fy($2,N)):(fp(column(k+3))) w p pt 5 ps 3 lc palette 

set title " " 
#set palette rgb 10,0,0
set palette defined (0 'white', 1 'red')
pl fH u (cos(fx($1,N)/pi)):(sin(fx($1,N)/pi)):(fy($2,N)):(fp(column(k+3))) w p pt 5 ps 3 lc palette


unset multiplot

#}