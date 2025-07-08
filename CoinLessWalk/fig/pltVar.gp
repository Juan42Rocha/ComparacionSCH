#set term wxt size 1200,850
set terminal epslatex color colortext size 5. ,4.  font ",12"   standalone
set output  "VarSCH.tex"

f = "../data/varSCH.dat"

fp(x,a,b) = a*x**b
str(s,n) = gprintf(s,n)

as = 1 ;bs = 0.5
ac = 1 ;bc = 0.5
ah = 1 ;bh = 0.5

fit [11:201] fp(x,as,bs) f u 1:2 via as,bs
fit [11:201] fp(x,ac,bc) f u 1:3 via ac,bc
fit [11:201] fp(x,ah,bh) f u 1:4 via ah,bh

set yl "$var^{1/2}$"
set xl "t[steps]"
set k l

set lt  1 pt  7 lc "blue"
set lt  2 pt  7 lc "black"
set lt  3 pt  7 lc "red"

pl f u 1:2 every 4 w p lt 1  t "S",\
 fp(x,as,bs) w l lw 3 lc "blue"  t str("$%.2f",as)." t^{".str("%.3f",bs)."}$" ,\
 f u  1:3 every 4 w p lt 2 t "C"  ,\
 fp(x,ac,bc) w l lw 3 lc "black"  t str("$%.2f",ac)." t^{".str("%.3f",bc)."}$" ,\
 f u 1:4 every 4 w p lt 3 t "H" ,\
 fp(x,ah,bh) w l lw 3 lc "red"  t str("$%.2f",ah)." t^{".str("%.3f",bh)."}$" 



unset output
exit
