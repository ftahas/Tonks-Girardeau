set terminal epslatex size 4,2.47 standalone color colortext 10
set output "interpol.tex"
set key left Left
#set key at 70,1.1

#set yrange [-0.8:1.2]
set multiplot

set xlabel '$j$'
set ylabel '$\mu_j$' rotate by 0


#set title '$\alpha=1, \, \beta = 2$'


#plot '../data/g2sp_t0_b1.dat' using 1:2 w l lw 1 dt 1 lc 1 title '$t = 0$',\
#'../data/g2sp_t01_b1.dat' using 1:2 w l lw 1 dt 1 lc 2 title '$t = 0.1$',\
#'../data/g2sp_t05_b1.dat' using 1:2 w l lw 1 dt 1 lc 3 title '$t = 0.5$',\
#'../data/g2sp_t1_b1.dat' using 1:2 w l lw 1 dt 1 lc 4 title '$t = 1$'

plot '../data/interpol.txt' using 1:2 w p lw 5 dt 2 lc 1 title 'data',\
'../data/interpol.txt' using 1:2  w l lw 5 dt 1 lc 2 title 'interpolation'


#set nokey
#unset xlabel
#unset ylabel
#unset title

#set logscale y
#set origin 0.35, 0.3
#set size 0.6, 0.4
#set xrange [0:120]
#set yrange [-1:1]
#set xtics 5
#set ytics 100
#replot

#unset multiplot


# instruction to generate .pdf file from epslatex terminal: 
# gnuplot file.gnu
# pdflatex file.tex
