#!/usr/bin/env perl

use warnings;
use strict;
use IO::File;
my %transcripts;

#file with transcript ids to keep in first column
my $inFh = IO::File->new( $ARGV[0] ) || die "can't open file\n";
while( my $line = $inFh->getline )
{
    chomp($line);
    my @F = split("\t",$line);
    $transcripts{$F[0]} = 1;
}
close($inFh);

#file with transcripts to match in first column (possibly csv in first col)
$inFh = IO::File->new( $ARGV[1] ) || die "can't open file\n";
while( my $line = $inFh->getline )
{
    chomp($line);
    my @F = split("\t",$line);
    my @G = split(",",$F[0]);
    for(my $i=0;$i<@G;$i++){
        if($transcripts{$G[$i]}){
            print $line . "\n";
            last;
       }
    }
}
close($inFh);
