
#!/usr/bin/gnuplot 
#
# Adapted from: https://www.sciencetronics.com/greenphotons/?p=570
#

mpl_top    = 0.5 #inch  outer top margin, title goes here
mpl_bot    = 0.7 #inch  outer bottom margin, x label goes here
mpl_left   = 0.7 #inch  outer left margin, y label goes here
mpl_right  = 0.5 #inch  outer right margin, y2 label goes here
mpl_height = 2.0 #inch  height of individual plots
mpl_width  = 2.4 #inch  width of individual plots
mpl_dx     = 0.7 #inch  inter-plot horizontal spacing
mpl_dy     = 1.0 #inch  inter-plot vertical spacing
mpl_ny     = 2   #number of rows
mpl_nx     = 2   #number of columns

# calculate full dimensions
# =============================================================================
xsize = mpl_left + mpl_right + (mpl_width  * mpl_nx) + (mpl_nx-1) * mpl_dx
ysize = mpl_top  + mpl_bot   + (mpl_height * mpl_ny) + (mpl_ny-1) * mpl_dy

# placement functions
# =============================================================================
#   rows are numbered from bottom to top
# -----------------------------------------------------------------------------
bot(n) =     ( mpl_bot + (n-1)*mpl_height + (n-1)*mpl_dy )   / ysize
top(n) = 1 - ( (mpl_top + (mpl_ny-n)*(mpl_height + mpl_dy) ) / ysize )

#   columns are numbered from left to right
# -----------------------------------------------------------------------------
left (n) =     ( mpl_left + (n-1)*mpl_width + (n-1)*mpl_dx )    / xsize
right(n) = 1 - ( (mpl_right + (mpl_nx-n)*(mpl_width + mpl_dx) ) / xsize )


# Output file
# =============================================================================
 # set terminal epslatex color colortext size xsize*100,ysize*100 standalone 
 set term wxt size xsize*150,ysize*120	  
# set encoding iso_8859_1
  set tics scale 1.5
  set xtics 25
  set ytics 0.1
#  set output 'TwoAtoms.tex' 

# =============================================================================
  set offsets
  set autoscale fix
  set size 1,1
  set nokey

# set border 3
# set tics nomirror out

# Manual data
# -----------------------------------------------------------------------------

# load data files 
# -----------------------------------------------------------------------------

load "../../LazzyWalker/fig/mystyles.gp"

flw(HS,N,Mts) =  "../Local2wdata/".HS."/ProbEqN".str(N)."_Mts".str(Mts).".dat"



#                                                       start multiplot section
  set multiplot # =============================================================

# First row
# subplot 1-2
# -----------------------------------------------------------------------------
# set horizontal margins for first column (left)
  set lmargin at screen left (1)
  set rmargin at screen right(1)

# set horizontal margins for third row (top)
  set tmargin at screen top(2)
  set bmargin at screen bot(2)

  set title "S"
  set xlabel "Mcts"
  set ylabel "Prob"
  set xr[0:150]
  set yr[0:1.05]

  pl flw("S",10,120)  u 1:2 every N w p ps 1. lc "blue" t "N = 10
 repl flw("S",20,120) u 1:2 every N*2 w p ps 1. lc "blue" t "S 20"
 repl flw("S",30,180) u 1:2 every N*4 w p ps 1. lc "blue" t "S 30"
 repl flw("S",40,360) u 1:2 every N*8 w p ps 1. lc "blue" t "S 40", 0.5 w l lc "black" 



# subplot 2-2
# -----------------------------------------------------------------------------
# set horizontal margins for first column (left)
  set lmargin at screen left (2)
  set rmargin at screen right(2)

# set horizontal margins for third row (top)
  set tmargin at screen top(2)
  set bmargin at screen bot(2)


  set title "Clasico"
  set xlabel "Mcts"
  set ylabel "Prob"
  set xr[0:200]
  #set xtics 40

 pl flw("C",10,120)  u 1:2 every N w p ps 1. lc "black"  t "N = 10
 repl flw("C",20,120) u 1:2 every N*2 w p ps 1. lc "black" t "S 20"
 repl flw("C",30,180) u 1:2 every N*4 w p ps 1. lc "black" t "S 30"
 repl flw("C",40,360) u 1:2 every N*8 w p ps 1. lc "black" t "S 40", 0.5 w l lc "black" 


# Second row
# subplot 1-1
# -----------------------------------------------------------------------------
# set horizontal margins for first column (left)
  set lmargin at screen left (1)
  set rmargin at screen right(1)

# set horizontal margins for third row (top)
  set tmargin at screen top(1)
  set bmargin at screen bot(1)


  set title "Hadamard"
  set xlabel "Mcts"
  set ylabel "Prob"
  set xr[0:250]
  #set xtics 50
  set key r t 

  pl flw("H",10,120)  u 1:2 every N w p ps 1. lc "red"  t "N = 10"	
 repl flw("H",20,120) u 1:2 every N*2 w p ps 1. lc "red"  t "N = 20"
 repl flw("H",30,180) u 1:2 every N*4 w p ps 1. lc "red" t "N = 30"
 repl flw("H",40,360) u 1:2 every N*8 w p ps 1. lc "red" t "N = 40", 0.5 w l lc "black" 



# First row
# subplot 2-2
# -----------------------------------------------------------------------------
# set horizontal margins for first column (left)
  set lmargin at screen left (2)
  set rmargin at screen right(2)

# set horizontal margins for third row (top)
  set tmargin at screen top(1)
  set bmargin at screen bot(1)

  set xlabel "N"
  set ylabel  "Mcts"
  set title "Tiempos medios"
  set log xy

  set xr[8:50]
  set yr[5:280]

  set xtics 10 nologscale 
  set ytics 10 

  set k l t
  f= "../Local2wdata/Halftime.dat"

pl f u 1:($2/$1**0) w p ps 1.  pt 7  lc "blue" t "S" 
repl f u 1:($3/$1**0) w p ps 1. pt 7 lc "black" t "Clasico" 
repl f u 1:($4/$1**0) w p ps 1. pt 7 lc "red" t "H" 
  unset multiplot
