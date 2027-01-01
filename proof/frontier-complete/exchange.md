# Frontier exchange optimum on the 42-wire RCS circuit

The [included schedule](frontier-optimum.json) has the least possible communication price and the least possible kernel price among schedules with that communication price on `sl-rcs42-F`. It is also accepted on `sl-rcs42-F-total`. The global optimum for the total-time objective is a separate question.

| Quantity | Exact model seconds | Decimal approximation |
|---|---:|---:|
| Minimum communication | 3289893879 / 390625000 | 8.42212833024 |
| Minimum kernel at that communication | 4578131763293 / 1496875000000 | 3.058459633098 |
| Attained total | 17185005107621 / 1496875000000 | 11.480587963338 |

The artifact has SHA-256 `667f859fe8f3d66e46188e17165eec4721b4f92e6fbae22826d82b33586bb733`. It uses three exchanges, six width-four kernels and 61 width-five kernels. It reduces the kernel price by 0.04295467424 model seconds from [dsouvage #80](https://qarena.ai/b/simlayout/s/80). No public entry number is assumed for the new result.

## Replay

Extract the whole archive. In this directory with 64-bit Python and NumPy installed, the first command checks only the file manifest, the plan's reconstruction and both official scores. The second completes the entire proof.

```text
python -I -B verify.py --witness
python -I -B verify.py
```

Keep assertions enabled. Allow about two minutes on the test machine with Python 3.12.10 and NumPy 2.6.0 for Windows. The checker uses integer or exact rational comparisons and requires no external solver or network access. Timings and decimal displays are informational. Look for the final `PASS Frontier minimum communication and least kernel at that price` message.

See [proof.md](proof.md) for the mathematical reduction and code guide. The proof is computer-assisted, without proof-assistant formalization.

## Provenance

This is the public QArena RCS circuit with SHA-256 `3f24ce351b867e5c9c33defe2ce3c669b34ce70ac4d6e8708f678f85e96b6da7`. The archive contains an unmodified subset of the [QArena SimLayout](https://qarena.ai/b/simlayout) bundle under [simlayout/qarena-simlayout](simlayout/qarena-simlayout), with its [license](simlayout/qarena-simlayout/LICENSE) and [notice](simlayout/qarena-simlayout/NOTICE). The earlier communication proof in [simlayout/syndrome/jupiter](simlayout/syndrome/jupiter) predates the kernel result here. Its discussion of open objectives and example run refer to that earlier work.

The starting Frontier benchmark was [dsouvage #80](https://qarena.ai/b/simlayout/s/80), adapted from [clearspring3 #76](https://qarena.ai/b/simlayout/s/76). The search also used a new local JUPITER solution built during the review of [dsouvage #83](https://qarena.ai/b/simlayout/s/83). The three cited public submissions are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Frontier search selected stage assignments and kernel partitions under the Frontier prices. It then restored the single-wire gates in circuit order. The lower bound uses only the pinned circuit, machine model and verified integer certificates.
