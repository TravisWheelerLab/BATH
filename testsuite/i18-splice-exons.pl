#! /usr/bin/perl

# Regression test of the per-exon table (--exontblout) from a spliced
# bathsearch. Every column of the table is checked against values from
# a manually checked run, for a two-exon hit, a four-exon hit and ten
# single-exon hits on both strands.
# This catches errors in exon scoring that leave the whole-hit
# score and E-value untouched: each exon is scored from the
# alignment's path through it, so a wrong assignment of trace states
# or rows to exons gives wrong exon P-values.
#
# Usage:    ./i18-splice-exons.pl <builddir> <srcdir> <tmpfile prefix>
# Example:  ./i18-splice-exons.pl ..         ..        tmpfoo

BEGIN {
    $builddir = shift;
    $srcdir   = shift;
    $tmppfx   = shift;
}
use lib "$srcdir/testsuite";
use h3;

$bathsearch = "$builddir/src/bathsearch";
if (! -x $bathsearch) { die "FAIL: didn't find bathsearch binary in $builddir/src\n"; }

# Columns of each expected exon: hit ID, target name, target accession, query
# name, query accession, hmm len, seq len, full-hit E-value, score, bias,
# exon number, number of exons, hmm from, hmm to, ali from, ali to,
# exon P-value, exon PID, splice signal.
#
# Floating point columns (E-values, scores, biases, P-values) are compared with a
# tolerance, because they are printed to only two or three digits and the last
# digit can differ between platforms. Everything else must match exactly.
$tmem = [
  [ 1, "test_splice", "-", "tmem-258", "-",  81,  545, "4.9e-52", "162.4", "4.2", 1, 2,   1,  42,   1, 126, "2.2e-29", "100.00", "gtag" ],
  [ 1, "test_splice", "-", "tmem-258", "-",  81,  545, "4.9e-52", "162.4", "4.2", 2, 2,  43,  81, 245, 361, "3.3e-27", "100.00", "----" ],
];

$pthr = [
  [ 1, "seq1", "-", "PTHR37536", "-", 279, 1300, "2.8e-28", "87.9", "5.2", 1, 4,  11, 135, 119,  491, "6e-14", "30.16", "gtag" ],
  [ 1, "seq1", "-", "PTHR37536", "-", 279, 1300, "2.8e-28", "87.9", "5.2", 2, 4, 136, 143, 577,  600, "0.88", "12.50", "gtag" ],
  [ 1, "seq1", "-", "PTHR37536", "-", 279, 1300, "2.8e-28", "87.9", "5.2", 3, 4, 144, 180, 687,  798, "0.005", "26.32", "gtag" ],
  [ 1, "seq1", "-", "PTHR37536", "-", 279, 1300, "2.8e-28", "87.9", "5.2", 4, 4, 181, 251, 952, 1159, "7.4e-06", "34.72", "----" ],
];

$og = [
  [  1, "A3PDM8_PROM0/83-181", "-", "2OG-FeII_Oxy_3", "-", 90,  294, "7.1e-34", "105.5", "0.0", 1, 1,   1,  89,    1,  291, "1.9e-36", "45.36", "----" ],
  [  2, "A3UEN4_9RHOB/82-175", "-", "2OG-FeII_Oxy_3", "-", 90,  282, "1e-33", "105.1", "0.0", 1, 1,   2,  89,    4,  279, "6.9e-36", "53.26", "----" ],
  [  3, "B6AWC6_9RHOB/85-177", "-", "2OG-FeII_Oxy_3", "-", 90,  279, "1.5e-32", "101.4", "0.1", 1, 1,   2,  90,    4,  279, "4e-34", "40.22", "----" ],
  [  4, "B5IIA4_9CHRO/84-173", "-", "2OG-FeII_Oxy_3", "-", 90,  270, "9.9e-32", "98.7", "0.0", 1, 1,   3,  90,    7,  270, "1.5e-34", "50.00", "----" ],
  [  5, "A0YXT8_LYNSP/263-350", "-", "2OG-FeII_Oxy_3", "-", 90,  264, "1e-31", "98.7", "0.0", 1, 1,   2,  89,  261,    4, "7e-34", "39.77", "----" ],
  [  6, "Q2T4K0_BURTA/2-92", "-", "2OG-FeII_Oxy_3", "-", 90,  273, "4.2e-31", "96.7", "0.2", 1, 1,   2,  89,    4,  270, "4.2e-33", "42.86", "----" ],
  [  7, "Q2JP29_SYNJB/187-294", "-", "2OG-FeII_Oxy_3", "-", 90,  324, "4.3e-31", "96.6", "0.0", 1, 1,   1,  89,  324,    4, "3.8e-31", "32.73", "----" ],
  [  8, "A0YIP7_LYNSP/191-297", "-", "2OG-FeII_Oxy_3", "-", 90,  321, "2.7e-30", "94.1", "0.0", 1, 1,   1,  89,  321,    4, "2.3e-32", "32.11", "----" ],
  [  9, "Q82QN7_STRAW/100-210", "-", "2OG-FeII_Oxy_3", "-", 90,  333, "1.1e-28", "88.9", "0.0", 1, 1,   2,  90,  330,    1, "2.9e-28", "31.53", "----" ],
  [ 10, "A4BRM0_9GAMM/355-458", "-", "2OG-FeII_Oxy_3", "-", 90,  312, "2.2e-26", "81.5", "0.0", 1, 1,   1,  90,  312,    1, "1.6e-28", "36.70", "----" ],
];

# spliced search of $hmm against $seqdb; check every column of the exon table
sub check_exons {
    my ($label, $hmm, $seqdb, $expected) = @_;

    system("$bathsearch --splice --exontblout $tmppfx.extbl -o $tmppfx.out $hmm $seqdb > $tmppfx.log 2>&1");
    if ($? != 0) { die "FAIL: bathsearch --splice failed on $label\n"; }
    &h3::ParseExonTbl("$tmppfx.extbl");

    if ($h3::nex != scalar(@$expected)) { printf("FAIL: %s: expected %d exons in table; saw %d\n", $label, scalar(@$expected), $h3::nex); exit 1; }

    for ($i = 0; $i < $h3::nex; $i++) {
        @got = ($h3::exhit[$i],   $h3::extname[$i],    $h3::extacc[$i],   $h3::exqname[$i],   $h3::exqacc[$i],
                $h3::exhmmlen[$i], $h3::exseqlen[$i],  $h3::exfullE[$i],  $h3::exfullsc[$i], $h3::exfullbias[$i],
                $h3::exnum[$i],   $h3::exof[$i],       $h3::exhmmfrom[$i], $h3::exhmmto[$i],  $h3::exalifrom[$i],
                $h3::exalito[$i], $h3::exP[$i],        $h3::expid[$i],    $h3::exsplice[$i]);
        @want = @{$expected->[$i]};

        # column index => [ column name, tolerance type ]
        %fuzzy = ( 7 => ["full-hit E-value", "rel"], 8 => ["full-hit score", "abs"], 9 => ["full-hit bias", "abs"], 16 => ["exon P-value", "rel"] );

        for ($c = 0; $c < scalar(@want); $c++) {
            if (exists $fuzzy{$c}) {
                ($name, $type) = @{$fuzzy{$c}};
                if ($type eq "rel") { $ok = (abs($got[$c] - $want[$c]) <= 0.1 * abs($want[$c])); }
                else                { $ok = (abs($got[$c] - $want[$c]) <= 0.2); }
            }
            else {
                $name = ("hit ID", "target name", "target accession", "query name", "query accession", "hmm len", "seq len",
                         "", "", "", "exon number", "number of exons", "exon hmm from", "exon hmm to", "exon ali from",
                         "exon ali to", "", "exon PID", "splice signal")[$c];
                $ok = ($got[$c] eq $want[$c]);
            }
            if (! $ok) { printf("FAIL: %s: exon %d: expected %s of %s; saw %s\n", $label, $i+1, $name, $want[$c], $got[$c]); exit 1; }
        }
    }
}

&check_exons("tmem-258",  "$srcdir/testsuite/tmem-258.bhmm", "$srcdir/testsuite/tmem-258.fa", $tmem);
&check_exons("PTHR37536", "$srcdir/testsuite/PTHR37536.bhmm", "$srcdir/testsuite/PTHR37536-nt.fa", $pthr);
&check_exons("2OG-FeII_Oxy_3", "$srcdir/testsuite/2OG-FeII_Oxy_3.bhmm", "$srcdir/testsuite/2OG-FeII_Oxy_3-nt.fa", $og);

print "ok\n";
unlink "$tmppfx.extbl";
unlink "$tmppfx.out";
unlink "$tmppfx.log";
exit 0;
