# This gnuplot script plots the output trajectories of Hysplit and
# MetTraj_F from the script check_traj.sh.

set terminal pngcairo font 'sans,12' size 854,603
set origin 0, .10
set size 0.85, 0.9
set ylabel 'Lon'
set xlabel 'Lat'
set output 'Traj_Hysplit.png'
set title "`head -1 title.txt`"

set style line 1  linewidth 2 linecolor rgb "#ff0000" dt 1 pointtype 7 pointsize 1.5
set style line 2  linewidth 2 linecolor rgb "#00ff00" dt 1 pointtype 7 pointsize 1.5
set style line 3  linewidth 2 linecolor rgb "#0000ff" dt 1 pointtype 7 pointsize 1.5
set style line 4  linewidth 2 linecolor rgb "#ff00ff" dt 1 pointtype 7 pointsize 1.5
set style line 5  linewidth 2 linecolor rgb "#00ffff" dt 1 pointtype 7 pointsize 1.5
set style line 6  linewidth 2 linecolor rgb "#ffff00" dt 1 pointtype 7 pointsize 1.5
set style line 7  linewidth 2 linecolor rgb "#000000" dt 1 pointtype 7 pointsize 1.5

set style line 8  linewidth 2 linecolor rgb "#ff0000" dt 2 pointtype 6 pointsize 1.5
set style line 9  linewidth 2 linecolor rgb "#00ff00" dt 2 pointtype 6 pointsize 1.5
set style line 10 linewidth 2 linecolor rgb "#0000ff" dt 2 pointtype 6 pointsize 1.5
set style line 11 linewidth 2 linecolor rgb "#ff00ff" dt 2 pointtype 6 pointsize 1.5
set style line 12 linewidth 2 linecolor rgb "#00ffff" dt 2 pointtype 6 pointsize 1.5
set style line 13 linewidth 2 linecolor rgb "#ffff00" dt 2 pointtype 6 pointsize 1.5
set style line 14 linewidth 2 linecolor rgb "#000000" dt 2 pointtype 6 pointsize 1.5


plot 'htraj1.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  1 title "Hy 5k",  \
     'htraj2.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  2 title "Hy 10k", \
     'htraj3.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  3 title "Hy 15k", \
     'htraj4.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  4 title "Hy 20k", \
     'htraj5.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  5 title "Hy 30k", \
     'htraj6.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  6 title "Hy 40k", \
     'htraj7.dat' using ($1 < 0 ? $1 + 360 : $1):2 with linespoints ls  7 title "Hy 50k", \
     'ftraj1.dat' using 1:2                        with linespoints ls  8 title "Trj 5k",  \
     'ftraj2.dat' using 1:2                        with linespoints ls  9 title "Trj 10k", \
     'ftraj3.dat' using 1:2                        with linespoints ls 10 title "Trj 15k", \
     'ftraj4.dat' using 1:2                        with linespoints ls 11 title "Trj 20k", \
     'ftraj5.dat' using 1:2                        with linespoints ls 12 title "Trj 30k", \
     'ftraj6.dat' using 1:2                        with linespoints ls 13 title "Trj 40k", \
     'ftraj7.dat' using 1:2                        with linespoints ls 14 title "Trj 50k"

