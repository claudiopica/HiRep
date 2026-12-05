# CHECKPOINT 0 (end of stage 1)

- Build (Mac, Apple clang 21, serial): `perl Make/write_mkflags.pl -f Make/MkFlags.ini -n 2 -r FUND -t A --no-mpi --clover --cc cc; rm -rf build; cd TestProgram/Disconnected; ../../Make/nj check_disc_2` with a `g++` wrapper on PATH (needed, see DECISIONS D2 / DEV_NOTES): stock `g++` on this Mac fails on HiRep's autosun generator (`<iostream>` not found, then `complex` ambiguity). No repo file was edited for this.
- T0: SU(2) clover builds; `check_disc_2` returns 0 (7 s). SU(4) 2AS clover toolchain builds (compiled `zz_verify_se`, 32 s); the new library's SU(4) compile is checked in stage 2.
- Appendix A reproduced in SU(2) clover: calc_propagator vs CG 2.2e-13; contract_4sp vs HiRep 9e-16; `int(G^T)` <= 1.8e-13 all 16 ig (sink-smeared <= 5e-14); `proto4sp` 3e-4..5e-3 off (ig 0,4,9,10,11), `int(G)` wrong for ig 4,10, source-smeared prototype wrong everywhere. Same numbers as the spec to 3 digits. Log: `docs/spliteven/logs/appendixA_su2_clover_out.txt`. Scratch program deleted.
- Facts re-verified: P2, P4, P5 (err2 = 0.5*acc, squared residual), P6 (clover: no multishift), P7 (`source1` freed unconditionally, loop_tools.c:741), P9 (`represent_smeared_field` undeclared in headers), D6 (git-ignore of `Disconnected/*`).
- Differences from spec: base is `4b32c0cb` not `d55ca86` (D1); `Make/MkFlags.ini.bak` is written by write_mkflags.pl (removed at end).
- Open: Wilson build not yet exercised (stage 2 does it).
- Next: stage 2 (library, T3/T4/T5). Restart with "Continue".
