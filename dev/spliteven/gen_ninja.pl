#!/usr/bin/env perl
# Writes to stdout the standard HiRep ninja manifest (Make/build.pl, unmodified) with ONE change on macOS:
# the object for LibHR/Geometry/hr_sendrecv.c is built from a generated, patched copy (see patch_hr_sendrecv.pl),
# because the original does not compile on Apple libc. On other platforms the manifest is emitted unchanged.
# Reads Make/MkFlags.ini through build.pl; writes nothing in the source tree (build.pl itself refreshes .vscode/).
use strict; use warnings;
use Cwd qw(abs_path);
use File::Basename qw(dirname);

my $here = dirname(abs_path($0));
my $root = abs_path("$here/../..");
my $manifest = `$root/Make/build.pl`;
die "Make/build.pl failed\n" if $? != 0;

if ($^O eq 'darwin' && $manifest =~ /-DWITH_MPI\b/) {
    my $orig  = "$root/LibHR/Geometry/hr_sendrecv.c";
    my $patched = "$root/build/spliteven/hr_sendrecv_macos.c";
    my $n = ($manifest =~ s{^(build \$builddir/LibHR/Geometry/hr_sendrecv\.o: cc )\S+( \|\| generated_files)$}{$1$patched$2}m);
    die "gen_ninja.pl: hr_sendrecv.o edge not found in manifest - Make/build.pl changed, revisit this shim\n" unless $n;
    $manifest .= <<EOT;

# ---- added by dev/spliteven/gen_ninja.pl (macOS + MPI only) ----
rule hr_sendrecv_macos
  command = perl $here/patch_hr_sendrecv.pl \$in $here/macos_pthread_barrier.h > \$out
  description = \$setbg PATCH (macOS) \$setnorm \$out
build $patched: hr_sendrecv_macos $orig | $here/patch_hr_sendrecv.pl $here/macos_pthread_barrier.h
EOT
}
print $manifest;
