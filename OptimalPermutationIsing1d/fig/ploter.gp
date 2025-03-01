set term wxt persist enhanced
#set term pngcairo
#set output "N8O1Hamming.png"

N= 12

f = "../data/N".gprintf("%g",N)."/"

fs = f.gprintf("O1S_N%g_Mts30mag0mix3.ou",N)
fh = f.gprintf("O1H_N%g_Mts30mag0mix3.ou",N)

fs2 = f.gprintf("O2S_N%g_Mts30mag0mix3.ou",N)
fh2 = f.gprintf("O2H_N%g_Mts30mag0mix3.ou",N)

fs3 = f.gprintf("O3S_N%g_Mts30mag0mix3.ou",N)
fh3 = f.gprintf("O3H_N%g_Mts30mag0mix3.ou",N)

fc = f.gprintf("C_N%g_Mts30mag0mix3.ou",N)

qhg = "../../ExtensionCompleta/data/N12/IS_mixture_nqb_12_H.dat"
qsg = "../../ExtensionCompleta/data/N12/IS_mixture_nqb_12_S.dat"
qh = gprintf("../../ExtensionCompleta/data/N%g/H_N%g_Mts30mag0mix.ou",N)
qs = gprintf("../../ExtensionCompleta/data/N%g/S_N%g_Mts30mag0mix.ou",N)


set multiplot

 set origin 0,0
 set size 1,1


cx= 0
cy = 3   # 1-tr, 2-dom,3-PE, 4-Mag,5-Hammin,6-purity,7-cohe
a=0
b=1     # a +	 b*cy
c= N  # cx/c

set key inside  t l
set title gprintf("N = %g",N)
set xlabel "MCs"
#set ylabel "Hamming D."
set ylabel "Prob. Eq." font ",12"
set xrange [-0.5:31]
set yrange [0:1]
unset logscale y

pl fs u  (column(cx)):(a+b*column(cy)) w p pt 7 ps 1  lc "blue" t "orden 1 S" , \
 fh  u (column(cx)):(a+b*column(cy)) w p pt 7 ps 1 lc "red" t "orden 1 H",\
 fc  u (column(cx)):(a+b*column(cy)) w l  lw 2 lc "black"   t "clasico" , \
 # qhg  u (column(cx)/c):(a+b*column(6)) w l  lw 2   lc "red" t "H" , \
 # qsg  u (column(cx)/c):(a+b*column(6)) w l  lw 2   lc "blue" t "S" ,\
 # fs2 u  (column(cx)):(a+b*column(cy)) w l lt 3 dt "." lw 2 lc "blue" t "orden 2 S" ,\
 # fh2  u (column(cx)):(a+b*column(cy)) w l lt 3 dt "." lw 2 lc "red" t "orden 2 H" ,\
 # fs3 u  (column(cx)):(a+b*column(cy)) w l lt 2 dt "-" lw 2 lc "blue" t "orden 3 S" ,\
 # fh3  u (column(cx)):(a+b*column(cy)) w l lt 2 dt "-" lw 2 lc "red" t "orden 3 H"


set origin 0.55,0.08
set size   0.45,0.45

cx= 0
cy = 3   # 1-tr, 2-dom,3-PE, 4-Mag,5-Hammin,6-purity,7-cohe
a=1
b=-1     # a - b*cy
c= N  # cx/c

unset key # inside  b l
unset  title # gprintf("N = %g",N)
set xlabel "MCs"
#set ylabel "Hamming D."
set ylabel "1 - Prob. Eq.
set xrange [-1:32]
set yrange [0.05:1]
set logscale y

pl fs u  (column(cx)):(a+b*column(cy)) w p pt 7 ps 1  lc "blue" t "orden 1 S" , \
 fh  u (column(cx)):(a+b*column(cy)) w p pt 7 ps 1 lc "red" t "orden 1 H",\
 fc  u (column(cx)):(a+b*column(cy)) w l  lw 2 lc "black"   t "clasico" , \
 # qhg  u (column(cx)/c):(a+b*column(6)) w l  lw 2   lc "red" t "H" , \
 # qsg  u (column(cx)/c):(a+b*column(6)) w l  lw 2   lc "blue" t "S" ,\
 # fs2 u  (column(cx)):(a+b*column(cy)) w l lt 3 dt "." lw 2 lc "blue" t "orden 2 S" ,\
 # fh2  u (column(cx)):(a+b*column(cy)) w l lt 3 dt "." lw 2 lc "red" t "orden 2 H" ,\
 # fs3 u  (column(cx)):(a+b*column(cy)) w l lt 2 dt "-" lw 2 lc "blue" t "orden 3 S" ,\
 # fh3  u (column(cx)):(a+b*column(cy)) w l lt 2 dt "-" lw 2 lc "red" t "orden 3 H"



unset multiplot
unset output