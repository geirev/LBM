#!/usr/bin/env perl
use strict;
use warnings;

# Generate Makefile object dependencies for local Fortran modules.
# Usage: perl mkdepend.pl > dependencies.mk
# Source preprocessing is not performed: conditional USEs may appear.
my @files = sort grep { -f $_ } glob('../src/*.F90 ../src/*.f90 ../src/*.F ../src/*.f');
my (%provides, %uses, %includes);

sub statements {
    my ($file) = @_;
    open my $fh, '<', $file or die "Cannot open $file: $!\n";
    my @out;
    my $pending = '';
    while (my $line = <$fh>) {
        $line =~ s/\r?\n$//;
        next if $line =~ /^\s*#/;  # CPP directives
        # Remove comments, respecting simple quoted strings.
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
        $clean =~ s/^\s*&\s*// if length $pending;
        my $continued = ($clean =~ s/&\s*$//);
        $pending .= ' ' . $clean;
        if (!$continued) {
            push @out, grep { /\S/ } split /;/, $pending;
            $pending = '';
        }
    }
    push @out, $pending if $pending =~ /\S/;
    close $fh;
    return @out;
}

for my $file (@files) {
    (my $obj = $file) =~ s{^.*/}{};
    $obj =~ s/\.[^.]+$/.o/;
    for my $s (statements($file)) {
        if ($s =~ /^\s*module\s+(?!procedure\b|function\b|subroutine\b)([a-z]\w*)\b/i) {
            my $mod = lc $1;
            die "Module $mod defined in both $provides{$mod} and $obj\n"
                if exists $provides{$mod} && $provides{$mod} ne $obj;
            $provides{$mod} = $obj;
        }
        if ($s =~ /^\s*use\b\s*(?:,\s*(intrinsic|non_intrinsic)\s*::\s*|::\s*)?([a-z]\w*)\b/i) {
            my ($nature, $mod) = (lc($1 // ''), lc($2));
            $uses{$obj}{$mod} = 1 unless $nature eq 'intrinsic';
        }
        if ($s =~ /^\s*include\s*['"]([^'"]+)['"]/i) {
            $includes{$obj}{$1} = 1 if -f $1;
        }
    }
}

for my $file (@files) {
    (my $obj = $file) =~ s{^.*/}{};
    $obj =~ s/\.[^.]+$/.o/;
    my %deps;
    for my $mod (keys %{ $uses{$obj} // {} }) {
        next unless exists $provides{$mod}; # External/compiler-provided modules
        $deps{$provides{$mod}} = 1 if $provides{$mod} ne $obj;
    }
    $deps{$_} = 1 for keys %{ $includes{$obj} // {} };
    $deps{'makefile'} = 1 if -f 'makefile';
    $deps{'Makefile'} = 1 if -f 'Makefile';
    print "$obj: ", join(' ', sort keys %deps), "\n" if %deps;
}
