set term wxt persist  size 1200,800 
#set term gif animate delay 20 loop 1 
#set output "N245_Nqb20.gif"

load "mystyles.gp"

f2 = "../data/Des/SCH_N500_Nqb2.dat"
f10 = "../data/Des/SCH_N200_pnm0.9_Nqb10.dat"
f12 = "../data/Des/SCH_N200_pnm0.9166667_Nqb12.dat"
f14 = "../data/Des/SCH_N200_pnm0.9285714_Nqb14.dat"
f16 = "../data/Des/SCH_N500_pnm0.9375_Nqb16.dat "
f20 = "../data/Des/SCH_N500_pnm0.95_Nqb20.dat"
f24 = "../data/Des/SCH_N500_pnm0.9583333_Nqb24.dat"
f28 = "../data/Des/SCH_N500_pnm0.9642857_Nqb28.dat"
f50 = "../data/Des/SCH_N200_pnm0.98_Nqb50.dat"

f10a = "../data/Des/SCH_N500_Nqb10.dat"
f12a = "../data/Des/SCH_N500_Nqb12.dat"
f14a = "../data/Des/SCH_N500_Nqb14.dat"


k = 247

f(x,a,b)= a*x**b
  # as=0.3136
  # ac=0.2886
  # ah=0.246
  # bs=0.5413
  # bc=0.5
  # bh=0.47985

a=1
b=0.5
set key l	
set ylabel "Desviación"
set xlabel "Tiempo (pasos elementales)"
set title "N = 10"
  # set xrange[-10:10]

 fit [200:250]  f(x,as,bs) f10a u 0:1 via as,bs
 fit [200:250]  f(x,ac,bc) f10a u 0:2 via ac,bc
 fit [200:250]  f(x,ah,bh) f10a u 0:3 via ah,bh
p f10a u 0:1 w l ls 13 t "S" , "" u 0:2 w l ls 14 t "C", "" u 0:3 w l ls 15 t "H"
rep f(x,as,bs) w l dt 9 lw 4 lc "green" t str(as)."x**".str(bs)."  S"
rep f(x,ac,bc) w l dt 7 lw 4 lc "green" t str(ac)."x**".str(bc)."  C"
rep f(x,ah,bh) w l dt 8 lw 4 lc "green" t str(bh)."x**".str(bh)."  H"


#unset output