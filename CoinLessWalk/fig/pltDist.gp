set term wxt size 1200,850
reset
#set terminal epslatex color colortext size 7.2,6  font ",12"   standalone
#set output  "ProbSCH100.tex"

#fc = "../data/DPC.dat"
#fh = "../data/DPH.dat"
#fs = "../data/DPS.dat"
fc = "../Generaldata/DProbC.dat"
fh = "../Generaldata/DProbQ0pi8.dat"
fs = "../Generaldata/DProbQ8pi8.dat"

str(s,n) = gprintf(s,n)
cld(y) = abs(y)<1e-40 ? 1/0 : y
fe(x,a,b,c)= a*exp(-b*abs(x)**c)

t = 100

set multiplot layout 2,1  margins 0.11,0.98,0.09,0.93 spacing 0.02
set yl "Probability"
set k l offset -2,0
set title "Time = ".str("%g",t*2)
set xr[-t/2-3:t/2+3]
set xtics  5
set format x "" 
set label 1 "a)" at 90,0.14    


set lt  1 pt  7 lc "blue"  lw 3
set lt  2 pt  7 lc "black" lw 3
set lt  3 pt  7 lc "red"   lw 3

a1=0.1 ; b1=0.03; c1= 1.3
a2=0.05 ; b2=0.06; c2= 1.2

fit [4:46] fe(x,a1,b1,c1) fh every 4 u 1:(column(t+2)) via a1,b1,c1  
fit [6:48] fe(x,a2,b2,c2) fh every 4::2 u 1:(column(t+2)) via a2,b2,c2  



pl fs u 1:(cld(column(t+2)))   every 2 w l lt 1 t "SyH ($\\theta = \\pi$)",\
   fc u 1:(cld(column(2*t+2))) every 2 w l lt 2 t "Classical"  ,\
   fh u 1:(cld(column(t+2)))   every 2 w l lt 3 t "H ($\\theta = 0$)" ,\
   fe(x,a1,b1,c1) w l dt (2,3) lw 2 lc "red" ,\
   fe(x,a2,b2,c2) w l dt (2,3) lw 2 lc "red"


set logscale y
set xl "Position"
set format y "$10^{%L}$"
set format x "%g"
set yr [1e-5:0.5]
unset title
unset k
unset label 1
set label 2 "b)" at 90,0.14    

pl fs u 1:(cld(column(t+2)))   every 2 w l lt 1 t "SyH ($\\theta = \\pi$)",\
   fc u 1:(cld(column(2*t+2))) every 2 w l lt 2 t "Classical"  ,\
   fh u 1:(cld(column(t+2)))   every 2 w l lt 3 t "H ($\\theta = 0$)" ,\
   fe(x,a1,b1,c1) w l dt (2,3) lw 2 lc "red" ,\
   fe(x,a2,b2,c2) w l dt (2,3) lw 2 lc "red"

unset multiplot

#unset output
#exit
