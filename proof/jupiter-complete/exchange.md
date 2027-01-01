# JUPITER exchange optimum on the 42-wire RCS circuit

The included schedule attains the least possible communication time and the least possible kernel time among schedules with that communication time on `sl-rcs42-J`. Both values use the pinned QArena machine model. The same schedule is accepted on `sl-rcs42-J-total`. The [separate extension](total-proof.md) checks global total-time optimality.

| Quantity | Exact model seconds | Decimal approximation |
|---|---:|---:|
| Minimum communication | 3259791969 / 390625000 | 8.34506744064 |
| Minimum kernel time at this communication | 2403911453191 / 1046875000000 | 2.296273626929 |
| Attained total | 11140153930111 / 1046875000000 | 10.641341067569 |

The plan uses 65 kernels and three exchanges. It has four width-four, 59 width-five and two width-six kernels. The artifact is [jupiter-optimum.json](jupiter-optimum.json), SHA-256 `e9e819e5fbcede1268354d2274c512a2711a5fd9700904c3b3f6c9270d16bcc1`. The artifact and proof are locally verified. No new entry number is assumed.

## Reproduction

Extract the complete archive. Run these commands in the directory containing this file with 64-bit Python and NumPy available. The first checks the manifest, reconstruction and official scores only. The second performs the entire proof, including those checks.

```text
python -I -B verify.py --witness
python -I -B verify.py
```

Use `--verbose` for individual stage searches. Keep assertions enabled. Allow about five minutes on the test machine with Python 3.12.10 and NumPy 2.6.0 for Windows. The exact replay needs no solver or network access. It uses Python integers and fractions for arithmetic and NumPy integer arrays for batching. Decimal output and timings play no role in comparisons. The checker is a computer-assisted proof with a written reduction and a finite exhaustive calculation, without proof-assistant certification.

See [proof.md](proof.md) for the argument, intermediate counts and an index of the code. The final line reporting the total-time scope follows the `PASS JUPITER minimum communication and globally minimal kernel at that communication` message. An exception, interrupted job or exhausted search limit is an incomplete replay.

## Provenance

The circuit SHA-256 is `3f24ce351b867e5c9c33defe2ce3c669b34ce70ac4d6e8708f678f85e96b6da7`. The archive contains an unmodified subset of the public [QArena SimLayout](https://qarena.ai/b/simlayout) bundle under [simlayout/qarena-simlayout](simlayout/qarena-simlayout), with its [license](simlayout/qarena-simlayout/LICENSE) and [notice](simlayout/qarena-simlayout/NOTICE). The earlier communication proof, retained in [simlayout/syndrome/jupiter](simlayout/syndrome/jupiter), predates the kernel tie-break result above. Its descriptions of open objectives and example command refer to that earlier version.

The starting benchmark was [dsouvage #83](https://qarena.ai/b/simlayout/s/83), following [dsouvage #80](https://qarena.ai/b/simlayout/s/80) and [clearspring3 #76](https://qarena.ai/b/simlayout/s/76). The cited submissions are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The new schedule was constructed by searching the fSim stage assignments and kernel partitions, then reinserting single-wire gates in circuit order. The lower bound is independent of the earlier submissions' reported scores.
