reset
#set term wxt size 1200,850
set terminal epslatex color colortext size 7.2 ,6.  font ",12"   standalone
set output  "VarSCHcmb.tex"

f = "../data/varSCH.dat"
f8 = "../Generaldata/m2kpi8.dat"

fp(x,a,b) = a*x**b
m1s(k) = "../Combinateddata/m1".gprintf("Sm%g.dat",k)
m2s(k) = "../Combinateddata/m2".gprintf("Sm%g.dat",k)
pack(r,g,b) = 2**16*r+2**8*g+b
str(s,n) = gprintf(s,n)

as = 1 ;bs = 0.5
ac = 1 ;bc = 0.5
ah = 1 ;bh = 0.5

#fit [11:201] fp(x,as,bs) f u 1:2 via as,bs
#fit [11:201] fp(x,ac,bc) f u 1:3 via ac,bc
#fit [11:201] fp(x,ah,bh) f u 1:4 via ah,bh


set lt  1 pt  7 lc "blue"  lw 3
set lt  2 pt  7 lc "black" lw 3
set lt  3 pt  7 lc "red"   lw 3


set multiplot layout 2,1  margins 0.08,0.98,0.09,0.98 spacing 0.02
set k l t offset -2.2,-1 
set xr[0:200]
set yr[0-0.1:7]
set xtics   10
set format x "" 
set yl "Mean position"
set label 1 "a)" at 175,6.5

c= 9
 pl   m1s(0) u 1:3 every 2 w l lw 3 lc rgb pack(200-0*200/c,0,150) t gprintf("%g blocks",0) ,\
 for [k=1:c] m1s(k) u 1:3 every 2 w l lw 3 lc rgb pack(200-k*200/c,0,200) t gprintf("-%g blocks",k) ,\
 m0s(0)  u 1:($3*0) every 2 w l ls 1  t "All SyH" ,\
 m1s(0)  u 1:($3*0) every 2 w l ls 2  t "Classical" 

#set logscale y
set yl "$\\sigma$"
#set format y "$10^{%l}$"
set format x "%g"
set xl "Time[steps]"
set yr[0-0.1:20]
unset title
unset k
unset label 1
set label 2 "b)" at 175,19  

 pl  m1s(0) u 1:3 every 2 w l lw 3 lc rgb pack(200-0*200/c,0,150) t gprintf("%g blocks",0) ,\
 for [k=1:c] m2s(k) u 1:3 every 2 w l lw 3 lc rgb pack(200-k*200/c,0,200) ,\
f  u 1:2 every 2 w l ls 1 ,\
f  u 1:3 every 2 w l ls 2 #,\
#f  u 1:4 every 2 w l ls 3   

unset multiplot

unset output
exit
