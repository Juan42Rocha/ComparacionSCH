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
# set terminal wxt 15 enhanced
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
set grid nopolar
set grid xtics nomxtics ytics nomytics noztics nomztics nortics nomrtics \
 nox2tics nomx2tics noy2tics nomy2tics nocbtics nomcbtics
set grid layerdefault   lt 0 linecolor 0 linewidth 0.500,  lt 0 linecolor 0 linewidth 0.500
unset raxis
set theta counterclockwise right
set style parallel front  lt black linewidth 2.000 dashtype solid
set key notitle
set key outside center top vertical Right noreverse enhanced autotitle nobox
set key noinvert samplen 4 spacing 1 width 0 height 0
set key maxcolumns 0 maxrows 0
set key noopaque
unset label
unset arrow
unset style line
set style line 10  linecolor rgb "blue"  linewidth 2.000 dashtype solid pointtype 10 pointsize default
set style line 11  linecolor rgb "black"  linewidth 2.000 dashtype solid pointtype 11 pointsize default
set style line 12  linecolor rgb "red"  linewidth 2.000 dashtype solid pointtype 12 pointsize default
set style line 13  linecolor rgb "blue"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.500
set style line 14  linecolor rgb "black"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.500
set style line 15  linecolor rgb "red"  linewidth 1.000 dashtype solid pointtype 7 pointsize 1.500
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
set title "pnm = 0.9 ,  Nqb = 10" 
set title  font "" textcolor lt -1 norotate
set timestamp bottom 
set timestamp "" 
set timestamp  font "" textcolor lt -1 norotate
set trange [ * : * ] noreverse nowriteback
set urange [ * : * ] noreverse nowriteback
set vrange [ * : * ] noreverse nowriteback
set xlabel "pos" 
set xlabel  font "" textcolor lt -1 norotate
set x2label "" 
set x2label  font "" textcolor lt -1 norotate
set xrange [ -5.00000 : 5.00000 ] noreverse writeback
set x2range [ * : * ] noreverse writeback
set ylabel "prob" 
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
GNUTERM = "qt"
I = {0.0, 1.0}
VoxelDistance = 0.0
x = 0.0
STATS_records = 200
STATS_invalid = 0
STATS_headers = 0
STATS_blank = 0
STATS_blocks = 1
STATS_outofrange = 0
STATS_columns = 101
STATS_mean = 0.005
STATS_stddev = 0.0373617242308221
STATS_ssd = 0.0374554802734201
STATS_skewness = 8.25199652137553
STATS_kurtosis = 71.7730493590897
STATS_adev = 0.00964999999999995
STATS_mean_err = 0.0026418728560436
STATS_stddev_err = 0.0018680862115411
STATS_skewness_err = 0.173205080756888
STATS_kurtosis_err = 0.346410161513775
STATS_sum = 1.0
STATS_sumsq = 0.2841796875
STATS_min = 0.0
STATS_max = 0.375
STATS_median = 0.0
STATS_lo_quartile = 0.0
STATS_up_quartile = 0.0
STATS_index_min = 0
STATS_index_max = 99
fh = "H/ProbN200_pnm0.9_Nqb10.dat"
fs = "S/ProbN200_pnm0.9_Nqb10.dat"
fc = "C/ProbN200_pnm0.9_Nqb10.dat"
ifs = "../../IsingAndWaker/data/N10/Pv_w1S_N10_Mts1_0000011111.ou"
ifc = "../../IsingAndWaker/data/N10/Pv_w1C_N10_Mts1_0000011111.ou"
ifh = "../../IsingAndWaker/data/N10/Pv_w1H_N10_Mts1_0000011111.ou"
## Last datafile plotted: "../../IsingAndWaker/data/N10/Pv_w1H_N10_Mts1_0000011111.ou"
pl fs u 1:7 w p pt 7 ps 1.3 lc "blue " t "Gloabl W S" , fc u 1:7 w p pt 7  ps 1.3 lc "black" t "Global W C" , fh u 1:7 w p ps 1.3 pt 7 lc "red"  t "Gloabl W H", ifs u ($0-5):6 w l ls 10  t "Ising S" , ifc u ($0-5):6 w l  ls 11 t  "Ising C" , ifh u ($0-5):6 w l ls 12 t "Ising H"
#    EOF
