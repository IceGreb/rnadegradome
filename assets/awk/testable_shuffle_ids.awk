# Real-site window tables (CLEAVAGE_WINDOW, header line) -> shuffled record IDs of every sRNA with >= 1 site: <sRNA>_shuffled_<j>, j = 0 .. n_shuffles - 1
# gawk; -v n_shuffles=<n>
BEGIN { FS = "\t"; if (n_shuffles == "") { print "testable_shuffle_ids.awk: n_shuffles not set" > "/dev/stderr"; exit 1 } }
FNR == 1 { next }
!($1 in seen) { seen[$1]; ids[++n] = $1 }
END { m = asort(ids); for (i = 1; i <= m; i++) for (j = 0; j < n_shuffles; j++) print ids[i] "_shuffled_" j }
