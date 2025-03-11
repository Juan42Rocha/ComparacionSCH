set term qt persist  size 1200,800 
#set term gif animate delay 20 loop 1 
#set output "N245_Nqb20.gif"

load "mystyles.gp"

Mts = 50
Nqb = 40

k = Mts*Nqb +2

fln(HS,Mts,Nqb) = "../data/".HS."/ProbMts".str(Mts)."_Nqb".str(Nqb).".dat"
fh = fln("H",Mts,Nqb)
fs = fln("S",Mts,Nqb)
fc = fln("C",Mts,Nqb)

#fh = "../data/H/ProbN500_pnm0.95_Nqb20.dat"#fs = "../data/S/ProbN500_pnm0.95_Nqb20.dat"#fc = "../data/C/ProbN500_pnm0.95_Nqb20.dat"
#fh = "../data/H/ProbN500_Nqb4.dat"#fs = "../data/S/ProbN500_Nqb4.dat"#fc = "../data/C/ProbN500_Nqb4.dat"

fg(x,a,b,c)= a*exp(-b*abs(x)**c)

set ylabel "Probabiliad"
set xlabel "Posiciones"

#do for [k=2:250-1:5]{
   set title "N = ".str(Nqb).", t  = ".str(k)
   set xrange[-Nqb:Nqb]
   
pl fs u (($1)):(((column(k)))) w l ls 13 t "S" , \
   fc u 1:((column(k))) w l ls 14 t "C", \
   fh u 1:((column(k))) w l ls 15 t "H"
#}

#unset output
