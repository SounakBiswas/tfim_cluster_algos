job=L#LX#j#J#t#T#h#H#s#NUM#
gcc -O2 -fcommon -o  $job.out link_list.c set_constant_values.c make_lattice.c do_initialisation.c mt19937ar.c nrutil.c do_updates.c bin.c measure_min.c  main.c autocorr.c -lm -g
