#set term wxt size 1200,850
reset
set terminal epslatex color colortext size 6.2,5  font ",12"   standalone
set output  "ProbSCH100.tex"

#fc = "../data/DPC.dat"
#fh = "../data/DPH.dat"
#fs = "../data/DPS.dat"
fc = "../Generaldata/DProbC.dat"
fh = "../Generaldata/DProbQ0pi8.dat"
fs = "../Generaldata/DProbQ8pi8.dat"

str(s,n) = gprintf(s,n)
cld(y) = abs(y)<1e-40 ? 1/0 : y

t = 100

set multiplot layout 2,1  margins 0.18,0.97,0.1,0.9 spacing 0.03
set yl "Probability"
set k l offset -2,0
set title "Time = ".str("%g",t*2)
set xr[-t-3:t+3]
set format x "" 
set label 1 "a)" at 90,0.14    


set lt  1 pt  7 lc "blue"  lw 3
set lt  2 pt  7 lc "black" lw 3
set lt  3 pt  7 lc "red"   lw 3

pl fs u 1:(cld(column(t+2)))   every 2 w l lt 1 t "SyH ($\\theta = \\pi$)",\
   fc u 1:(cld(column(2*t+2))) every 2 w l lt 2 t "Classical"  ,\
   fh u 1:(cld(column(t+2)))   every 2 w l lt 3 t "H ($\\theta = 0$)" 


set logscale y
set xtics   25
set xl "Position"
set format y "$10^{%L}$"
set format x "%g"
set yr [1e-10:1]
unset title
unset k
unset label 1
set label 2 "b)" at 90,0.14    

pl fs u 1:(cld(column(t+2)))   every 2 w l lt 1 t "SyH ($\\theta = \\pi$)",\
   fc u 1:(cld(column(2*t+2))) every 2 w l lt 2 t "Classical"  ,\
   fh u 1:(cld(column(t+2)))   every 2 w l lt 3 t "H ($\\theta = 0$)" 

unset multiplot

unset output
#exit
