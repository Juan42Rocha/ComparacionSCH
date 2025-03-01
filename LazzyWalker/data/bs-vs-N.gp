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
set grid layerdefault   lt 0 linecolor 0 linewidth 0.500 dashtype solid,  lt 0 linecolor 0 linewidth 0.500 dashtype solid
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
set xrange [ 9.00000 : 15.0000 ] noreverse writeback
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
f(x,a,b) = a*x**b
fs(x,as,bs) = as*x**bs
fh(x,ah,bh) = ah*x**bh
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
ifs = "../../IsingAndWaker/data/N10/Pv_IS_N10_Mts60_0000011111.ou"
ifc = "../../IsingAndWaker/data/N10/Pv_IC_N10_Mts60_0000011111.ou"
ifh = "../../IsingAndWaker/data/N10/Pv_IH_N10_Mts60_0000011111.ou"
a = 0.316227792224438
b = 0.499999983261309
FIT_CONVERGED = 1
FIT_NDF = 98
FIT_STDFIT = 0.00890624276703293
FIT_WSSR = 0.00777347370208198
FIT_P = 1.0
FIT_NITER = 7
a_err = 2.85650724738845e-08
b_err = 2.18459548498704e-08
as = 0.324967748627674
bs = 0.555990170964428
bh = 0.459295404105207
ah = 0.294076704664981
as_err = 0.0012936945137856
bs_err = 0.000957286748141644
ah_err = 0.00174191057834211
bh_err = 0.0014390598250533
as12 = 0.289627635996225
ac12 = 0.28867514368582
ah12 = 0.275336402813663
bs12 = 0.55972185045643
bc12 = 0.499999988111598
bh12 = 0.454358211663505
as12_err = 0.0010514059544944
bs12_err = 0.000872618062859755
ac12_err = 2.92918497045672e-08
bc12_err = 2.45399200627282e-08
ah12_err = 0.00155852846985749
bh12_err = 0.00137599038037163
as14 = 0.262740130280771
ac14 = 0.267261222677675
ah14 = 0.260660928876974
bh14 = 0.450119898892856
bc14 = 0.500000020701412
bs14 = 0.562758199856769
ah14_err = 0.00139124501097908
bh14_err = 0.00129810288496229
ac14_err = 2.92825482621384e-08
bc14_err = 2.64977289041167e-08
as14_err = 0.000863624455342789
bs14_err = 0.000789887909942579
## Last datafile plotted: "fitsN-b.dat"
pl "fitsN-b.dat"  u 1:2 w p pt 7 lc "blue" , ""  u 1:3  w p pt 7  lc "black" , "" u 1:4 w p pt 7 lc "red"
## fit fs(x,as14,bs14)  "des/SCH_N200_pnm0.9285714_Nqb14.dat"  u 0:1 via as14,bs14 
#    EOF
