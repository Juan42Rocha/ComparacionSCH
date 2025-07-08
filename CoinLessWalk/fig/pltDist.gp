#set term wxt size 1200,850
set terminal epslatex color colortext size 5.,4.  font ",12"   standalone
set output  "ProbSCH40.tex"

fc = "../data/DPC.dat"
fh = "../data/DPH.dat"
fs = "../data/DPS.dat"

str(s,n) = gprintf(s,n)
cld(y) = abs(y)<1e-40 ? 1/0 : y

t = 20

set yl "Probability"
set xl "Position"
set k l
set title "Time = ".str("%g",t*2)
set xr[-2*t-3:2*t+3]

set lt  1 pt  7 lc "blue"
set lt  2 pt  7 lc "blac2"
set lt  3 pt  7 lc "red"


pl fs u 1:(cld(column(t+2))) w p lt 1  t "S",\
   fc u 1:(cld(column(2*t+2))) w p lt 2 t "C"  ,\
   fh u 1:(cld(column(t+2))) w p lt 3 t "H" 



unset output
exit
