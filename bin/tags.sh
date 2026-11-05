#!/usr/bin/env bash
# Build Vim-compatible Fortran tags with procedure-first module aliases.
# Requires Perl only; no ctags installation needed.
set -euo pipefail
perl - "${1:-tags}" <<'PERL'
use strict;
use warnings;
my $output = shift @ARGV;
my @files = sort grep { -f $_ } glob('*.F90 *.f90 *.F *.f');
my @tags;
my %real_names;
my @aliases;
for my $file (@files) {
    open my $fh, '<', $file or die "Cannot open $file: $!\n";
    my ($pending, $start_line, $line_no) = ('', 0, 0);
    while (my $line = <$fh>) {
        ++$line_no;
        $line =~ s/\r?\n$//;
        next if $line =~ /^\s*#/;
        # Strip comments outside Fortran strings.
        my ($clean, $quote) = ('', '');
        for (my $i=0; $i<length($line); ++$i) {
            my $c = substr($line,$i,1);
            if ($quote) {
                if ($c eq $quote) {
                    if (substr($line,$i+1,1) eq $quote) { $clean .= $c.$c; ++$i; next; }
                    $quote = '';
                }
            } elsif ($c eq q{'} || $c eq q{"}) { $quote = $c; }
            elsif ($c eq '!') { last; }
            $clean .= $c;
        }
        $start_line = $line_no unless length $pending;
        $clean =~ s/^\s*&\s*// if length $pending;
        my $cont = ($clean =~ s/&\s*$//);
        $pending .= ' ' . $clean;
        next if $cont;
        for my $stmt (split /;/, $pending) {
            $stmt =~ s/^\s+|\s+$//g;
            next if $stmt =~ /^end\s*(?:module|subroutine|function|interface|type)\b/i;
            my ($name, $kind);
            if ($stmt =~ /^module\s+(?!procedure\b|function\b|subroutine\b)([a-z]\w*)\b/i) {
                ($name, $kind) = ($1, 'm');
            } elsif ($stmt =~ /^(?:(?:pure|elemental|impure|recursive|non_recursive|module)\s+)*(?:[a-z][\w\s(),=*:\-]*?\s+)?\b(subroutine|function)\s+([a-z]\w*)\s*(?:\(|$)/i) {
                ($name, $kind) = ($2, lc(substr($1,0,1)));
            } elsif ($stmt =~ /^(?:type\s*(?:,\s*[^:]*)?\s*::\s*)([a-z]\w*)\b/i) {
                ($name, $kind) = ($1, 't');
            } else { next; }
            push @tags, [$name, $file, $start_line, $kind];
            $real_names{lc $name} = 1;
            if ($kind eq 'm' && $name =~ /^(?:m_|mod_)(.+)$/i) {
                push @aliases, [$1, $file, $start_line, 'a'];
            }
        }
        $pending = '';
    }
    close $fh;
}
# Alias only if no real procedure/module/type has the same name.
push @tags, grep { !$real_names{lc $_->[0]} } @aliases;
my %seen;
@tags = grep { !$seen{join "\0", map { lc $_ } @$_}++ } @tags;
@tags = sort { lc($a->[0]) cmp lc($b->[0]) || $a->[1] cmp $b->[1] || $a->[2] <=> $b->[2] } @tags;
open my $out, '>', $output or die "Cannot write $output: $!\n";
print $out "!_TAG_FILE_FORMAT\t2\t/extended format/\n";
print $out "!_TAG_FILE_SORTED\t1\t/0=unsorted, 1=sorted/\n";
for my $t (@tags) {
    print $out join("\t", $t->[0], $t->[1], $t->[2].';"', $t->[3]), "\n";
}
close $out;
print STDERR "Wrote ", scalar(@tags), " tags to $output\n";
PERL
