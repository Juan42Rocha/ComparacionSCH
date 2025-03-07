set term wxt persist size 1200,800 



set style line 10  linecolor rgb "blue"  linewidth 2 dashtype solid pointtype 10 pointsize default
set style line 11  linecolor rgb "black"  linewidth 2. dashtype solid pointtype 11 pointsize default
set style line 12  linecolor rgb "red"  linewidth 2.  dashtype solid pointtype 12 pointsize default
set style line 13  linecolor rgb "blue"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.500
set style line 14  linecolor rgb "black"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.500
set style line 15  linecolor rgb "red"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.500

set title "pnm = 0.9 ,  Nqb = 10" 
set key inside right


set xlabel "pos" 
set xrange [ -5.00000 : 5.00000 ]
set ylabel "prob" 

fh = "../data/H/ProbN200_pnm0.9_Nqb10.dat"
fs = "../data/S/ProbN200_pnm0.9_Nqb10.dat"
fc = "../data/C/ProbN200_pnm0.9_Nqb10.dat"
ifs = "../../IsingAndWaker/data/N10/Pv_w1S_N10_Mts60_0000011111.ou"
ifc = "../../IsingAndWaker/data/N10/Pv_w1C_N10_Mts60_0000011111.ou"
ifh = "../../IsingAndWaker/data/N10/Pv_w1H_N10_Mts60_0000011111.ou"




pl fs u 1:7 w p pt 7 ps 1.3 lc "blue " t "Gloabl W S" , fc u 1:7 w p pt 7  ps 1.3 lc "black" t "Global W C" , fh u 1:7 w p ps 1.3 pt 7 lc "red"  t "Gloabl W H", ifs u ($0-5):6 w l ls 10  t "Ising S" , ifc u ($0-5):6 w l  ls 11 t  "Ising C" , ifh u ($0-5):6 w l ls 12 t "Ising H"

