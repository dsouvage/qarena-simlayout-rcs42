# Optimal RCS42 schedules on Frontier and JUPITER

[Replay guide](proof/START-HERE.md) · [Frontier exchange](proof/frontier-complete/proof.md) · [Frontier total](proof/frontier-complete/total-proof.md) · [JUPITER exchange](proof/jupiter-complete/proof.md) · [JUPITER total](proof/jupiter-complete/total-proof.md)

These schedules minimize the model cost of simulating a 6 × 7 random circuit over 20 cycles. Exchange time counts communication. Total time adds computation. Both objectives use kernel time to break ties. The proofs cover all initial layouts and gate reorderings admitted by QArena. The times below are rounded predictions from the benchmark model.

| QArena instance | Proved optimum | Construction | Verified (UTC) |
|---|---|---|---|
| [sl-rcs42-F](https://qarena.ai/b/simlayout/leaderboard?i=sl-rcs42-F) | 8.42213 model s | [dsouvage #84](https://qarena.ai/b/simlayout/s/84) | 2026-12-31 |
| [sl-rcs42-F-total](https://qarena.ai/b/simlayout/leaderboard?i=sl-rcs42-F-total) | 11.48059 model s | [dsouvage #86](https://qarena.ai/b/simlayout/s/86) | 2026-12-31 |
| [sl-rcs42-J](https://qarena.ai/b/simlayout/leaderboard?i=sl-rcs42-J) | 8.34507 model s | [dsouvage #88](https://qarena.ai/b/simlayout/s/88) | 2027-01-01 |
| [sl-rcs42-J-total](https://qarena.ai/b/simlayout/leaderboard?i=sl-rcs42-J-total) | 10.64134 model s | [dsouvage #85](https://qarena.ai/b/simlayout/s/85) | 2026-12-31 |

These schedules extend [clearspring3 #76](https://qarena.ai/b/simlayout/s/76), [dsouvage #80](https://qarena.ai/b/simlayout/s/80) and [dsouvage #83](https://qarena.ai/b/simlayout/s/83). The included QArena verifier copies retain their original licenses and notices.

## Reproduce the result

The proof uses exact rational costs, clique bounds and branch-and-bound certificates. The JUPITER computation checks 6,243 trees. The minimum kernel times at the stated optima are 4,578,131,763,293 / 1,496,875,000,000 model seconds on Frontier and 2,403,911,453,191 / 1,046,875,000,000 on JUPITER. All three ZIP parts are included together under proof/. Start the Python and NumPy replays in a fresh working copy.

The [proof directory](proof/) preserves all 765 files from QArena. The archived text includes the original submission notes. [QArena’s profile](https://qarena.ai/u/dsouvage) lists the verified credits.

[QArena part 1](https://qarena.ai/proofs/simlayout/sl-rcs42-F/rcs42-dsouvage-1-of-3.zip) · [QArena part 2](https://qarena.ai/proofs/simlayout/sl-rcs42-F/rcs42-dsouvage-2-of-3.zip) · [QArena part 3](https://qarena.ai/proofs/simlayout/sl-rcs42-F/rcs42-dsouvage-3-of-3.zip)

Run python verify_files.py to check the extracted files. To compare them with independent downloads, put the original ZIP files in this directory and run

~~~sh
python verify_files.py rcs42-dsouvage-1-of-3.zip rcs42-dsouvage-2-of-3.zip rcs42-dsouvage-3-of-3.zip
~~~

The integrity check compares files and hashes. The replay instructions above cover the mathematical checks.

## Attribution

Dylan Souvage ([@dsouvage](https://github.com/dsouvage)) prepared the proofs and constructions with AI assistance. The archived materials identify the prior work and methods. See the [license notes](LICENSE.md) for attribution and reuse.
