set terminal epslatex size 4,2.47 standalone color colortext 10
set output "rho_x.tex"
set key right Right

set multiplot

set xlabel '$x$'
set ylabel '$g(x,0)$'

set xrange [0:5]

#set title '$\alpha=1, \, \beta = 2$'


plot '../data/rho_x.dat' using 1:2 w l lw 5 dt 1 lc 1 title '$\beta = 1$'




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
