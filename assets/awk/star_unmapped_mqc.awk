# STAR Log.final.out files -> MultiQC general-stats columns: % unmapped too short / too many mismatches (DL-082)
BEGIN {
    FS = "|"; OFS = "\t"
    print "# id: 'star_unmapped'"
    print "# section_name: 'STAR unmapped reads'"
    print "# plot_type: 'generalstats'"
    print "# headers:"
    print "#     star_too_short_pct:"
    print "#         title: '% too short'"
    print "#         description: 'STAR: % of reads unmapped, too short (warning level in multiqc_config.yml)'"
    print "#         max: 100"
    print "#         min: 0"
    print "#         suffix: '%'"
    print "#     star_mismatches_pct:"
    print "#         title: '% mismatches'"
    print "#         description: 'STAR: % of reads unmapped, too many mismatches (warning level in multiqc_config.yml)'"
    print "#         max: 100"
    print "#         min: 0"
    print "#         suffix: '%'"
    print "Sample", "star_too_short_pct", "star_mismatches_pct"
}
FNR == 1 { if (s != "") print s, ts, mm; s = FILENAME; sub(/^.*\//, "", s); sub(/\.Log\.final\.out$/, "", s); ts = "NA"; mm = "NA" }
/% of reads unmapped: too short/ { v = $2; gsub(/[ \t%]/, "", v); ts = v }
/% of reads unmapped: too many mismatches/ { v = $2; gsub(/[ \t%]/, "", v); mm = v }
END { if (s != "") print s, ts, mm }
