# TSO motif hits (BED6) -> masked 5' end positions of one strand (-v strand=+|-), BED3 (DL-005)
# + strand: the nt after the motif; - strand: the nt before it (position -1 skipped)
BEGIN { FS = OFS = "\t" }
$6 == strand && strand == "+" { print $1, $3, $3 + 1 }
$6 == strand && strand == "-" && $2 > 0 { print $1, $2 - 1, $2 }
