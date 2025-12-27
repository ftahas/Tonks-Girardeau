set terminal epslatex size 4,2.47 standalone color colortext 10
set output "rhovsg2sp_x_t0.tex"
set key right Right
#set key at 70,1.1


set yrange [0:1.5]
set multiplot

set xlabel '$x$'
set ylabel '$\mathcal{G}$' rotate by 0


#set title '$\alpha=1, \, \beta = 2$'


#plot '../data/g2sp_t0_b1.dat' using 1:2 w l lw 1 dt 1 lc 1 title '$t = 0$',\
#'../data/g2sp_t01_b1.dat' using 1:2 w l lw 1 dt 1 lc 2 title '$t = 0.1$',\
#'../data/g2sp_t05_b1.dat' using 1:2 w l lw 1 dt 1 lc 3 title '$t = 0.5$',\
#'../data/g2sp_t1_b1.dat' using 1:2 w l lw 1 dt 1 lc 4 title '$t = 1$'

plot '../data/rho_x_t0_b1.dat' using 1:4 w l lw 1 dt 1 lc 1 title '$\mathcal{G}, \beta = 1$',\
'../data/g2sp_t0_b1.dat' using 1:4  w l lw 5 dt 2 lc 2 title '$\mathcal{G}_{2\mathrm{sp}}, \beta = 1$',\
'../data/g2spph_t0_b1.dat' using 1:4  w l lw 5 dt 5 lc 5 title '$\mathcal{G}_{2\mathrm{sp}+2\mathrm{ph}}, \beta = 1$',\
'../data/rho_x_t0_b10.dat' using 1:4  w l lw 5 dt 3 lc 3 title '$\mathcal{G}, \beta = 10$',\
'../data/g2sp_t0_b10.dat' using 1:4  w l lw 5 dt 4 lc 4 title '$\mathcal{G}_{2\mathrm{sp}}, \beta = 10$',\
'../data/g2spph_t0_b10.dat' using 1:4  w l lw 5 dt 6 lc 6 title '$\mathcal{G}_{2\mathrm{sp}+2\mathrm{ph}}, \beta = 10$'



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
