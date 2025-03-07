#    
#    	G N U P L O T
#    	Version 5.4 patchlevel 8    last modified 2023-06-01
#    
#    	Copyright (C) 1986-1993, 1998, 2004, 2007-2023
#    	Thomas Williams, Colin Kelley and many others
#    
#    	gnuplot home:     http://www.gnuplot.info
#    	faq, bugs, etc:   type "help FAQ"
#    	immediate help:   type "help"  (plot window: hit 'h')
# set terminal wxt 0 enhanced
# set output
unset clip points
set clip one
unset clip two
unset clip radial
set errorbars front 1.000000 
set border 31 front lt black linewidth 1.000 dashtype solid
set zdata 
set ydata 
set xdata 
set y2data 
set x2data 
set boxwidth
set boxdepth 0
set style fill  empty border
set style rectangle back fc  bgnd fillstyle   solid 1.00 border lt -1
set style circle radius graph 0.02 
set style ellipse size graph 0.05, 0.03 angle 0 units xy
set dummy x, y
set format x "% h" 
set format y "% h" 
set format x2 "% h" 
set format y2 "% h" 
set format z "% h" 
set format cb "% h" 
set format r "% h" 
set ttics format "% h"
set timefmt "%d/%m/%y,%H:%M"
set angles radians
set tics back
unset grid
unset raxis
set theta counterclockwise right
set style parallel front  lt black linewidth 2.000 dashtype solid
set key notitle
set key fixed right top vertical Right noreverse enhanced autotitle nobox
set key noinvert samplen 4 spacing 1 width 0 height 0
set key maxcolumns 0 maxrows 0
set key noopaque
unset label
unset arrow
unset style line
set style line 10  linecolor rgb "blue"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.100
set style line 11  linecolor rgb "black"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.100
set style line 12  linecolor rgb "red"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.100
set style line 13  linecolor rgb "blue"  linewidth 2.000 dashtype solid pointtype 1 pointsize default
set style line 14  linecolor rgb "black"  linewidth 2.000 dashtype solid pointtype 1 pointsize default
set style line 15  linecolor rgb "red"  linewidth 2.000 dashtype solid pointtype 1 pointsize default
unset style arrow
set style histogram clustered gap 2 title textcolor lt -1
unset object
unset walls
set style textbox  transparent margins  1.0,  1.0 border  lt -1 linewidth  1.0
set offsets 0, 0, 0, 0
set pointsize 1
set pointintervalbox 1
set encoding cp1252
unset polar
unset parametric
unset spiderplot
unset decimalsign
unset micro
unset minussign
set view 60, 30, 1, 1
set view azimuth 0
set rgbmax 255
set samples 100, 100
set isosamples 10, 10
set surface implicit
set surface
unset contour
set cntrlabel  format '%8.3g' font '' start 5 interval 20
set mapping cartesian
set datafile separator whitespace
set datafile nocolumnheaders
unset hidden3d
set cntrparam order 4
set cntrparam linear
set cntrparam levels 5
set cntrparam levels auto
set cntrparam firstlinetype 0 unsorted
set cntrparam points 5
set size ratio 0 1,1
set origin 0,0
set style data points
set style function lines
unset xzeroaxis
unset yzeroaxis
unset zzeroaxis
unset x2zeroaxis
unset y2zeroaxis
set xyplane relative 0.5
set tics scale  1, 0.5, 1, 1, 1
set mxtics default
set mytics default
set mztics default
set mx2tics default
set my2tics default
set mcbtics default
set mrtics default
set nomttics
set xtics border in scale 1,0.5 mirror norotate  autojustify
set xtics  norangelimit autofreq 
set ytics border in scale 1,0.5 mirror norotate  autojustify
set ytics  norangelimit autofreq 
set ztics border in scale 1,0.5 nomirror norotate  autojustify
set ztics  norangelimit autofreq 
unset x2tics
unset y2tics
set cbtics border in scale 1,0.5 mirror norotate  autojustify
set cbtics  norangelimit autofreq 
set rtics axis in scale 1,0.5 nomirror norotate  autojustify
set rtics  norangelimit autofreq 
unset ttics
set title "Expoentes de la desviación estandar" 
set title  font "" textcolor lt -1 norotate
set timestamp bottom 
set timestamp "" 
set timestamp  font "" textcolor lt -1 norotate
set trange [ * : * ] noreverse nowriteback
set urange [ * : * ] noreverse nowriteback
set vrange [ * : * ] noreverse nowriteback
set xlabel "Nqb" 
set xlabel  font "" textcolor lt -1 norotate
set x2label "" 
set x2label  font "" textcolor lt -1 norotate
set xrange [ * : * ] noreverse writeback
set x2range [ * : * ] noreverse writeback
set ylabel "b" 
set ylabel  font "" textcolor lt -1 rotate
set y2label "" 
set y2label  font "" textcolor lt -1 rotate
set yrange [ * : * ] noreverse writeback
set y2range [ * : * ] noreverse writeback
set zlabel "" 
set zlabel  font "" textcolor lt -1 norotate
set zrange [ * : * ] noreverse writeback
set cblabel "" 
set cblabel  font "" textcolor lt -1 rotate
set cbrange [ * : * ] noreverse writeback
set rlabel "" 
set rlabel  font "" textcolor lt -1 norotate
set rrange [ * : * ] noreverse writeback
unset logscale
set logscale x2 10
unset jitter
set zero 1e-08
set lmargin  -1
set bmargin  -1
set rmargin  -1
set tmargin  -1
set locale "Spanish_Mexico.1252"
set pm3d explicit at s
set pm3d scansautomatic
set pm3d interpolate 1,1 flush begin noftriangles noborder corners2color mean
set pm3d clip z 
set pm3d nolighting
set palette positive nops_allcF maxcolors 0 gamma 1.5 color model RGB 
set palette rgbformulae 7, 5, 15
set colorbox default
set colorbox vertical origin screen 0.9, 0.2 size screen 0.05, 0.6 front  noinvert bdefault
set style boxplot candles range  1.50 outliers pt 7 separation 1 labels auto unsorted
set loadpath 
set fontpath
set psdir
set fit brief errorvariables nocovariancevariables errorscaling prescale nowrap v5
fg(x,a,b,c)= a*exp(-b*abs(x)**c)
str(num) = gprintf("%G",num)
fg2(x,a,b,c,d) = a*exp(-b*abs(x)-c*abs(x)**2+d*abs(x)**3)
f(x,a,b)= a*x**b
GNUTERM = "qt"
I = {0.0, 1.0}
VoxelDistance = 0.0
fh = "../data/H/ProbN500_pnm0.95_Nqb20.dat"
fs = "../data/S/ProbN500_pnm0.95_Nqb20.dat"
fc = "../data/C/ProbN500_pnm0.95_Nqb20.dat"
k = 247
STATS_records = 500
STATS_invalid = 0
STATS_headers = 0
STATS_blank = 0
STATS_blocks = 1
STATS_outofrange = 0
STATS_columns = 251
STATS_mean = 0.00199999994629632
STATS_stddev = 0.0060535792696071
STATS_ssd = 0.00605964194440609
STATS_skewness = 3.26633183170809
STATS_kurtosis = 12.6637851052908
STATS_adev = 0.00340768854953332
STATS_mean_err = 0.0002707242950805
STATS_stddev_err = 0.000191430984883369
STATS_skewness_err = 0.109544511501033
STATS_kurtosis_err = 0.219089023002066
STATS_sum = 0.99999997314816
STATS_sumsq = 0.0203229108793009
STATS_min = 0.0
STATS_max = 0.02976182
STATS_median = 2.373709e-24
STATS_lo_quartile = 2.098064325e-92
STATS_up_quartile = 7.3176825e-07
STATS_index_min = 0
STATS_index_max = 249
a = 1
b = 0.5
c = 0.0028427119406237
FIT_CONVERGED = 1
d = 1.004006004001e-30
e = 2.71828182845905
FIT_NDF = 18
FIT_STDFIT = 8.2773284919059e-05
FIT_WSSR = 1.23325500533251e-07
FIT_P = 1.0
FIT_NITER = 6
a_err = 0.000106102789721544
b_err = 2.10258111572014e-05
c_err = 0.0625987953821148
e_err = 0.0307996534863531
d_err = 125.013048581505
f2 = "../data/Des/SCH_N500_Nqb2.dat"
f10 = "../data/Des/SCH_N200_pnm0.9_Nqb10.dat"
f12 = "../data/Des/SCH_N200_pnm0.9166667_Nqb12.dat"
f14 = "../data/Des/SCH_N200_pnm0.9285714_Nqb14.dat"
f16 = "../data/Des/SCH_N500_pnm0.9375_Nqb16.dat "
f20 = "../data/Des/SCH_N500_pnm0.95_Nqb20.dat"
f24 = "../data/Des/SCH_N500_pnm0.9583333_Nqb24.dat"
f28 = "../data/Des/SCH_N500_pnm0.9642857_Nqb28.dat"
f50 = "../data/Des/SCH_N200_pnm0.98_Nqb50.dat"
as = 0.121223629098306
ac = 0.141420832992233
ah = 0.157530176125097
bs = 0.57570093441167
bc = 0.500000832070176
bh = 0.433582016545402
as_err = 6.66313961022937e-05
bs_err = 0.000122058279530526
ac_err = 3.84902563326418e-07
bc_err = 6.04571320018108e-07
ah_err = 0.000183903050061868
bh_err = 0.000259390097363748
## Last datafile plotted: "../data/fitsN-b.dat"
pl "../data/fitsN-b.dat" i 0 u 1:2   ls 10 t "S" , "" i 0  u 1:3 ls 11 t "C" , "" i 0 u 1:4  ls 12 t "H"
## fit [80:100]  f(x,ah,bh) f50 u 0:3 via ah,bh
#    EOF
