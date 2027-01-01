# JUPITER communication, kernel tie break and total time

The same [schedule](jupiter-optimum.json) serves both pinned 42-wire SimLayout instances. The exchange result covers minimum communication and then minimum kernel time among all communication minimizers. The total-time result allows arbitrary communication costs and also minimizes kernel time among schedules tied at the optimum.

| QArena objective | Exact model seconds | Decimal approximation |
|---|---:|---:|
| `sl-rcs42-J` communication | 3259791969 / 390625000 | 8.345067440640 |
| `sl-rcs42-J` kernel tie break | 2403911453191 / 1046875000000 | 2.296273626929 |
| `sl-rcs42-J-total` minimum | 11140153930111 / 1046875000000 | 10.641341067569 |
| `sl-rcs42-J-total` kernel tie break | 2403911453191 / 1046875000000 | 2.296273626929 |

The schedule uses 65 sweeps and three exchanges. Its SHA-256 is `e9e819e5fbcede1268354d2274c512a2711a5fd9700904c3b3f6c9270d16bcc1`. The official scorer has accepted this schedule locally for both instances. At the December 30 review, entry numbers were pending until the next submission window on December 31, 2026 at 00:00 UTC.

## Complete replay

Extract the entire archive. From the directory containing this file, run the following with 64-bit Python and NumPy installed. The test environment uses Python 3.12.10 and NumPy 2.6.0 on Windows. Keep assertions enabled.

```text
python -I -B verify_total.py
```

The command checks the file manifest, both official scores, the communication lower bound and tie break, then the separate total-time lower bound. The final line must report `PASS JUPITER global total-time optimum`. No solver or network access is needed. This is a computer-assisted proof using integer and rational arithmetic. Decimal output and elapsed times serve only for reporting. The proof has no proof-assistant formalization.

## Shorter checks

| Command | Scope |
|---|---|
| `python -I -B verify.py --witness` | Manifest, official scores and reconstruction |
| `python -I -B verify.py` | Full exchange objective |
| `python -I -B verify_total.py --extension` | Total-time extension assuming the exchange proof |
| `python -I -B verify_total.py --full-exchanges` | The last lemma covering three complete exchanges |
| `python -I -B total_tie.py` | Kernel tie break conditional on the reduction to three exchanges |
| `python -I -B proof_audit.py` | Optional direct replay of all middle blocker choices, bit arithmetic and scalar checks on prices and branching |

The full verifier also accepts `--verbose`. An exception, interruption or exhausted limit is an incomplete replay.

See [construction and provenance](exchange.md), the [exchange argument](proof.md) and the [total-time argument](total-proof.md). The circuit and scorer come from the pinned public [QArena SimLayout bundle](https://qarena.ai/b/simlayout). The earlier communication proof in [simlayout/syndrome/jupiter](simlayout/syndrome/jupiter) is retained for its graph and fee arguments. Its discussion of open questions predates the new results.
