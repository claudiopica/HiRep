#!/usr/bin/env perl
# Writes to stdout a macOS-compilable copy of LibHR/Geometry/hr_sendrecv.c (the original is never touched).
#   1. prepends the pthread_barrier compat header (Apple libc has no pthread_barrier_t)
#   2. renames the file's own `void signal()` (clashes with <signal.h>'s signal(int, handler)) to hr_comms_signal()
# usage: patch_hr_sendrecv.pl <hr_sendrecv.c> <compat header (absolute path)>
use strict; use warnings;
my ($src, $hdr) = @ARGV;
die "usage: $0 <hr_sendrecv.c> <header>\n" unless defined $hdr;
open(my $fh, '<', $src) or die "$src: $!\n";
print "#include \"$hdr\"\n";
my $renamed = 0;
while (<$fh>) { $renamed += s/\bsignal\(\)/hr_comms_signal()/g; print; }
die "patch_hr_sendrecv.pl: no 'signal()' found in $src - upstream changed, revisit this shim\n" unless $renamed;
