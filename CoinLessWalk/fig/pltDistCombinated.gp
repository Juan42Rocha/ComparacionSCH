#set term wxt persist size 1200,850
reset
set terminal epslatex color colortext size 7.2,6  font ",12"   standalone
set output  "ProbSCH100Cmb.tex"

#fc = "../data/DPC.dat"
fh0 = "../data/DPH.dat"
fs0 = "../data/DPS.dat"
fc = "../Combinateddata/DProbC.dat"
fs(k) = gprintf("../Combinateddata/DProbQSm%g.dat",k)
pack(r,g,b) = 2**16*r+2**8*g+b
str(s,n) = gprintf(s,n)
cld(y) = abs(y)<1e-40 ? 1/0 : y

t = 100

set multiplot layout 2,1  margins 0.11,0.98,0.09,0.93 spacing 0.02
set yl "Probability"
set k r offset 0,0 font "5"
set title "Time = ".str("%g",t*2)
set xr[-t*0.5-3:t*0.5+3]
set xtics   5
set format x "" 
set label 1 "a)" at -50,0.055    


set lt  1 pt  7   lw 4
set lt  2 pt  7 lc rgb pack(0,0,0) lw 3
set lt  3 pt  7 lc "red"   lw 3

c = 9
pl  fs(0) u 1:(column(t+2)) every 2 w l lt 1 lc rgb pack(200-0*250/c,0,150) t gprintf("%g blocks",0) ,\
for [k=1:c:1] fs(k) u 1:(column(t+2)) every 2 w l lt 1 lc rgb pack(200-k*200/c,0,200) t gprintf("-%g blocks",k) ,\
 fs0 u 1:(column(t+2)) every 2 w l lt 2 lc "blue" t "All SyH"  #,\
# fh0 u 1:(column(t+2)) every 2 w l lt 2 lc "red" t "All H" 

set logscale y
set xl "Position"
set format y "$10^{%L}$"
set format x "%g"
set yr [1e-3:1.08e-1]
unset title
unset k
unset label 1
set label 2 "b)" at -50,0.075    

pl for [k=0:c:1] fs(k) u 1:(column(t+2)) every 2 w l lt 1 lc rgb pack(200-k*200/c,0,200) t gprintf("Center minus %g blocks",k) ,\
 fs0 u 1:(column(t+2)) every 2 w l lt 2 lc "blue"  #,\
 #fh0 u 1:(column(t+2)) every 2 w l lt 2 lc "red" 

unset multiplot

unset output
#exit
