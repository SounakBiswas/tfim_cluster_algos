job=L2j1.0000t0.6000h0.8000s1
gcc -O2 -o $job.out link_list.c set_constant_values.c make_lattice.c do_initialisation.c mt19937ar.c nrutil.c do_updates.c bin.c bin_alt.c measure_min.c  main.c autocorr.c can.c make_splits.c wolff2.c -lm -g
