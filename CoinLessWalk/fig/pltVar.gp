reset
#set term wxt size 1200,850
set terminal epslatex color colortext size 7.2,6.  font ",12"   standalone
set output  "VarSCH.tex"

f = "../data/varSCH.dat"
f8 = "../Generaldata/m2kpi8.dat"

fp(x,a,b) = a*x**b
str(s,n) = gprintf(s,n)

as = 1 ;bs = 0.5
ac = 1 ;bc = 0.5
ah = 1 ;bh = 0.5

fit [11:201] fp(x,as,bs) f u 1:2 via as,bs
fit [11:201] fp(x,ac,bc) f u 1:3 via ac,bc
fit [11:201] fp(x,ah,bh) f u 1:4 via ah,bh


set yl "$\\sigma$"
set xl "Time[steps]"
set k l t offset -3.2,0
set xr [-2:205]
set xtics 10

set lt  1 pt  7 lc "blue"
set lt  2 pt  7 lc "black"
set lt  3 pt  7 lc "red"

pl f u 1:2 every 4 w p lt 1  t "SyH ($\\theta=\\pi$)",\
 fp(x,as,bs) w l lw 3 lc "blue"  t str("$%.2f",as)." t^{".str("%.3f",bs)."}$" ,\
f8 u 1:(sqrt($10)) every 2 w l dt (6,2) lw 3 lc "blue" t "$\\theta=7\\pi/8$"  ,\
 f8 u 1:(sqrt($9)) every 2 w l dt (6,4) lw 3 lc "blue" t "$\\theta=3\\pi/4$" ,\
 f8 u 1:(sqrt($8)) every 2 w l dt (6,8) lw 3 lc "blue" t "$\\theta=5\\pi/8$" ,\
 f u  1:3 every 4 w p lt 2 t "Classic"  ,\
 fp(x,ac,bc) w l lw 3 lc "black"  t str("$%.2f",ac)." t^{".str("%.3f",bc)."}$" ,\
 f8 u 1:(sqrt($7)) every 2 w l dt (6,8) lw 3 lc "red" t "$\\theta=\\pi/2$" ,\
 f8 u 1:(sqrt($6)) every 2 w l dt (6,6) lw 3 lc "red" t "$\\theta=3\\pi/8$" ,\
 f8 u 1:(sqrt($5)) every 2 w l dt (6,4) lw 3 lc "red" t "$\\theta=\\pi/4$" ,\
 f8 u 1:(sqrt($4)) every 2 w l dt (6,2) lw 3 lc "red" t "$\\theta=\\pi/8$" ,\
 f u 1:4 every 4 w p lt 3 t "H ($\\theta=0$)" ,\
 [0:205] fp(x,ah,bh) w l lw 3 lc "red"  t str("$%.2f",ah)." t^{".str("%.3f",bh)."}$"


unset output
exit
