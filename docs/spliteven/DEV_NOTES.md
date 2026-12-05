# DEV_NOTES

## Mac build recipe (T0, verified 2026-12-05)
Clang 21 (`cc`); the autosun C++ generator needs the wrapper of D2:
```
SH=<scratch>/shim            # contains prelude.h and an executable `g++` (sh script, see below)
export PATH=$SH:$PATH
perl Make/write_mkflags.pl -f Make/MkFlags.ini -n 2 -r FUND -t A --no-mpi --clover --cc cc   # Wilson: drop --clover; SU(4): -n 4 -r 2A
rm -rf build && cd TestProgram/Disconnected && ../../Make/nj check_disc_2
rm -f out_0 err_0 && ./check_disc_2 -i check_disc_2.in ; echo $?       # -> 0, ~7 s
```
`g++` wrapper: `exec /usr/bin/clang++ -isystem /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1 -include $SH/prelude.h "$@"`
`prelude.h`: `#include <cmath> <cstdlib> <cstring> <fstream> <iomanip> <iostream> <sstream> <complex>` then `#define complex autosun_complex`.
Full rebuild: SU(2) 16 s wall, SU(4) 2AS 32 s wall.
